module implicit_solve_module

 ! data types
 use nrtype                              ! variable types, etc.
 use work_types, only: fuse_work         ! fuse work structure
 use multi_flux_types, only: fluxes
 use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

 ! modules
 use xtry_2_str_module                   ! puts state vector into FUSE state structure
 use str_2_xtry_module                   ! puts FUSE state structure into state vector

 ! global data
 use model_defn, only: nState            ! number of state variables
 use soil_integration_module

 implicit none

 private
 public :: implicit_solve, solve_implicit_trial, solve_refined_trial, diff_max_iterations
 integer(i4b), parameter :: diff_max_iterations = 100 ! existing Newton iteration limit

 contains

 ! Keep the native solver's evaluation counts local to this adapter.
 subroutine dx_dt(base, stats, fuseStruct, x_try, g_x, J_g)
 use soil_evaluate_module, only: evaluate_soil
 type(fuse_work), intent(in) :: base
 type(soil_diagnostics), intent(inout) :: stats
 type(fuse_work), intent(inout) :: fuseStruct
 real(wp), intent(in) :: x_try(:)
 real(wp), intent(out) :: g_x(:)
 real(wp), intent(out), optional :: J_g(:,:)

 call reset_soil_trial(base,fuseStruct)
 call evaluate_soil(fuseStruct, x_try, g_x, J_g)
 if (present(J_g)) stats%jac_calls = stats%jac_calls + 1
 stats%rhs_calls = stats%rhs_calls + 1
 end subroutine dx_dt

 ! ----- calculate the Jacobian of g(x) -------------------------------------------------
 SUBROUTINE jac_flux(base, stats, fuseStruct, x_try, g_x, lower, upper, Jac)
 IMPLICIT NONE
 ! input-output
 type(fuse_work), intent(in) :: base
 type(soil_diagnostics), intent(inout) :: stats
 type(fuse_work) , intent(in) :: fuseStruct            ! fuse work structure
 REAL(WP), DIMENSION(:), INTENT(IN) :: g_x, lower, upper
 REAL(WP), DIMENSION(:), INTENT(IN) :: x_try
 REAL(WP), DIMENSION(:,:), INTENT(OUT) :: Jac
 ! locals
 type(fuse_work) :: fuseStruct_local
 real(wp), parameter :: eps_rel = 1e-4_wp
 real(wp), parameter :: eps_abs = 1e-6_wp   ! or smaller, but NOT 1e-9 scale
 real(wp), parameter :: h_min = 1e-8_wp 
 INTEGER(I4B) :: j,n
 REAL(WP), DIMENSION(size(x_try)) :: x, xsav, g_ph
 real(wp) :: h_try, h_act

 ! preliminaries
 n = size(x)
 fuseStruct_local = fuseStruct
 x    = x_try
 xsav = x

 ! loop through columns
 do j=1,n

  ! propose one-sided step (NOTE: negative)
  h_try = -max(eps_rel*abs(xsav(j)), eps_abs)

  ! flip sign if necessary
  if(xsav(j) + h_try < lower(j)) h_try = -h_try

  ! compute function from the perturbed vector
  x(j)  = xsav(j) + h_try
  call dx_dt(base, stats, fuseStruct_local, x, g_ph)
  h_act = x(j) - xsav(j)

  ! compute column in the Jacobian
  Jac(:,j) = (g_ph - g_x) / h_act

  ! safety: save full vector and data structure
  fuseStruct_local = fuseStruct ! restores consistency after finite differencing
  x = xsav

 end do ! looping through Jacobian columns

 stats%jac_calls = stats%jac_calls + 1   ! keep track of the number of iterations
 end SUBROUTINE jac_flux

 ! ----- acceptance criterion shared by the initial and updated residual -----
 pure logical function residual_closed(x0,x,increment,res,phi,func_tol,dry_tol)
 real(wp), intent(in) :: x0(:),x(:),increment(:),res(:),phi,func_tol,dry_tol
 real(wp) :: scale(size(x))
 scale=max(abs(x0),abs(x),abs(increment))
 residual_closed=phi < func_tol .and. all(scale >= 1._wp .or. abs(res) <= dry_tol*scale)
 end function residual_closed

 ! Compatibility entry point for callers with separate state vectors.
 subroutine implicit_solve(fuseStruct, solver, dt, x0, x1, nx, ierr, message, isVerbose)
 use info_types, only: differentiable_solver_config
 type(fuse_work), intent(inout) :: fuseStruct
 type(differentiable_solver_config), intent(in) :: solver
 real(wp), intent(in) :: dt, x0(:)
 real(wp), intent(out) :: x1(:)
 integer(i4b), intent(in) :: nx
 integer(i4b), intent(out) :: ierr
 character(*), intent(out) :: message
 logical(lgt), intent(in), optional :: isVerbose
 type(soil_result) :: result

 if (size(x1)/=nx.or.size(x0)/=nx) then
   x1=0._wp
   result%stats%nonconverged=1
   result%message='implicit_solve/invalid state dimension'
 else
   call solve_implicit_trial(fuseStruct,solver,dt,x0,result)
   if (result%status==soil_failed) then
     x1=x0
     if (nx/=nState.or.nx<=0) x1=0._wp
   else
     call commit_soil_result(fuseStruct,result)
     call STR_2_XTRY(result%state1,x1)
   endif
 endif
 call publish_soil_diagnostics(result%stats)
 ierr=merge(1,0,result%status==soil_failed)
 message=result%message
 end subroutine implicit_solve

 ! Evaluate an interval without changing the caller or publishing counters.
 ! Refine soil time only. Each substep uses the same forcing and PET rates.
 ! The driver commits once, after every Newton solve has closed its residual.
 subroutine solve_refined_trial(base,solver,dt,x0,result)
 use info_types, only: differentiable_solver_config
 type(fuse_work), intent(in) :: base
 type(differentiable_solver_config), intent(in) :: solver
 real(wp), intent(in) :: dt,x0(:)
 type(soil_result), intent(out) :: result
 type(soil_result) :: part
 real(wp) :: x(size(x0)),h
 integer :: j

 if (solver%euler_substeps<1.or.size(x0)/=2.or.nstate/=2) then
   result%message='invalid two-store refinement'
   return
 endif
 h=dt/real(solver%euler_substeps,wp)
 x=x0
 do j=1,solver%euler_substeps
   call solve_implicit_trial(base,solver,h,x,part)
   associate(total=>result%stats,s=>part%stats)
     total%rhs_calls=total%rhs_calls+s%rhs_calls
     total%jac_calls=total%jac_calls+s%jac_calls
     total%max_iterations=max(total%max_iterations,s%max_iterations)
     total%nonconverged=total%nonconverged+s%nonconverged
     total%rejected=total%rejected+s%rejected
   end associate
   ! A conservative recovery is not a backward Euler root. Never include
   ! it or any partial trajectory in a refinement experiment.
   if (part%status/=soil_converged) then
     write(result%message,'(a,i0,a,a)') 'Euler refinement failed at substep ',j,': ',trim(part%message(:190))
     return
   endif
   call STR_2_XTRY(part%state1,x)
   if (j==1) then
     result%state0=part%state0
     result%amount=part%amount
   else
     associate(a=>result%amount,b=>part%amount)
       a%eff_ppt=a%eff_ppt+b%eff_ppt
       a%qsurf=a%qsurf+b%qsurf
       a%evap_1=a%evap_1+b%evap_1
       a%evap_2=a%evap_2+b%evap_2
       a%qperc_12=a%qperc_12+b%qperc_12
       a%qintf_1=a%qintf_1+b%qintf_1
       a%qbase_2=a%qbase_2+b%qbase_2
       a%oflow_1=a%oflow_1+b%oflow_1
       a%oflow_2=a%oflow_2+b%oflow_2
     end associate
   endif
 enddo
 result%dt=dt
 result%state1=part%state1
 result%dx_dt=part%dx_dt
 result%flux=part%flux  ! retain endpoint saturated area
 associate(f=>result%flux,a=>result%amount)
   f%eff_ppt=a%eff_ppt/dt
   f%qsurf=a%qsurf/dt
   f%evap_1=a%evap_1/dt
   f%evap_2=a%evap_2/dt
   f%qperc_12=a%qperc_12/dt
   f%qintf_1=a%qintf_1/dt
   f%qbase_2=a%qbase_2/dt
   f%oflow_1=a%oflow_1/dt
   f%oflow_2=a%oflow_2/dt
 end associate
 ! A final-substep Jacobian does not describe the composed map.
 result%stats%accepted=solver%euler_substeps
 result%flux%soil_steps=result%stats%accepted
 result%flux%soil_rhs=result%stats%rhs_calls
 result%flux%soil_jac=result%stats%jac_calls
 result%flux%soil_errors=result%stats%rejected
 result%flux%soil_failures=result%stats%nonconverged
 result%flux%soil_max_iter=result%stats%max_iterations
 result%status=soil_converged
 end subroutine solve_refined_trial

 subroutine solve_implicit_trial(base,solver,dt,x0,result)
 USE nr, ONLY : lubksb,ludcmp
 USE overshoot_module, only : get_bounds             ! get state bounds
 USE overshoot_module, only : fix_ovshoot            ! constrain trial states only
 USE conserve_clamp_module, only: conserve_clamp     ! fix overshoot and disaggregate fluxes to conserve mass
 use info_types, only: differentiable_solver_config
 implicit none
 ! input-output
 type(fuse_work)                   , intent(in)  :: base   ! state at start of step
 type(differentiable_solver_config), intent(in)  :: solver ! solver controls
 real(wp)                          , intent(in)  :: dt     ! time step
 real(wp)                          , intent(in)  :: x0(:)  ! state vector at start of step
 type(soil_result)                 , intent(out) :: result ! state, fluxes and diagnostics
 type(fuse_work)                    :: fuseStruct    ! local work structure
 integer(i4b)                       :: nx            ! number of state variables
 ! internal: newton iterations
 real(wp)                           :: x_old(size(x0))     ! old trial state vector
 real(wp)                           :: x_try(size(x0))     ! trial state vector
 real(wp)                           :: g_x(size(x0))       ! dx/dt=g(x)
 real(wp)                           :: res(size(x0))       ! residual vector
 real(wp)                           :: Ja(size(x0),size(x0))     ! Jacobian matrix (flux)
 real(wp)                           :: Jg(size(x0),size(x0))     ! Jacobian matrix (flux)
 real(wp)                           :: Jac(size(x0),size(x0))    ! Jacobian matrix (full)
 real(wp)                           :: dx(size(x0))        ! state update
 real(wp)                           :: phi           ! half squared residual norm
 real(wp)                           :: d             ! determinant sign tracker
 integer(i4b)                       :: indx(size(x0))      ! LU pivot indices (row-swap bookkeeping)
 integer(i4b)                       :: i             ! index of state
 integer(i4b)                       :: it            ! index of newton iteration
 integer(i4b), parameter            :: maxit=diff_max_iterations
 logical(lgt)                       :: converged     ! flag for convergence
 character(len=128)                 :: failure_reason
 real(wp)                           :: dry_tol       ! relative tolerance for dry storage
 logical(lgt)                       :: initial_ok    ! can start Newton iterations
 ! internal: backtracking line search w/ overshoot reject
 real(wp)                           :: xnorm         ! norm used in maximum step
 real(wp)                           :: dxnorm        ! norm used to evaluate step size
 real(wp)                           :: stpmax        ! the maximum step
 real(wp)                           :: dxScale       ! used to scale dx if dxnorm > stpmax
 real(wp)                           :: gpsi(size(x0))      ! function gradient: func = 0.5*sum(res*res)
 real(wp)                           :: slope         ! direction of decrease
 real(wp)                           :: lambda        ! backtrack length multiplier (lambda*dx)
 real(wp)                           :: alamin        ! minimum lambda
 real(wp)                           :: lam_i         ! maximum lambda for the i-th state
 real(wp)                           :: lam_max       ! maximum lambda
 real(wp)                           :: lower(size(x0))     ! lower bound
 real(wp)                           :: upper(size(x0))     ! lower bound
 real(wp)                           :: dclamp(size(x0))    ! derivative in the clamp
 real(wp)                           :: x_trial(size(x0))   ! state vector for backtrack
 real(wp)                           :: g_trial(size(x0))   ! dx/dt=g(x) for backtrack
 real(wp)                           :: res_trial(size(x0)) ! residual for backtrack
 real(wp)                           :: phi_new       ! half squared residual norm
 integer(i4b)                       :: ls_it         ! index of line search iteration
 logical(lgt)                       :: ovshoot       ! flag for overshoot
 logical(lgt)                       :: accepted      ! flag for accepting newton step
 real(wp)                           :: phi_best      ! best function evaluation
 real(wp)                           :: g_best(size(x0))    ! dx/dt = g(x_best)
 logical(lgt)                       :: have_best     ! check if found a state vector
 logical(lgt)                       :: isClamped     ! check if fallback is clamped
 type(fluxes)                       :: flux_best     ! fluxes matching g_best
 ! algorithmic control parameters (most passed through MODULE model_numerix)
 REAL(WP), PARAMETER                :: TOLMIN=1.0e-10_wp ! check for spurious minima
 REAL(WP), PARAMETER                :: STPMX=100.0_wp    ! maximum step in lnsrch
 real(wp), parameter                :: shrink   = 0.5_wp
 real(wp), parameter                :: dampen   = 0.1_wp
 real(wp), parameter                :: phi_rel_tol = 1e-5_wp  ! 0.001%
 real(wp), parameter                :: phi_abs_tol = 1e-6_wp
 real(wp), parameter                :: epsb = 1.e-10_wp        ! small safety margin
 integer(i4b), parameter            :: ls_max = 5
 ! ----- procedure starts here --------------------------------------------------------------------
 ! initialize error control
 ! INTENT(OUT) resets the result, including counters and derivative storage.
 result%message='implicit_solve/'

 ! check dimension size
 nx=size(x0)
 if (nx/=nState.or.nx<=0) then
   result%stats%nonconverged=1
   result%message=trim(result%message)//'invalid state dimension'
   return
 endif
 if (.not.allocated(base%adj%df_dS)) then
   result%stats%nonconverged=1
   result%message=trim(result%message)//'missing state Jacobian workspace'
   return
 endif
 if (size(base%adj%df_dS)/=nx) then
   result%stats%nonconverged=1
   result%message=trim(result%message)//'invalid state Jacobian workspace'
   return
 endif
 call begin_soil_trial(base,fuseStruct)

 ! initialize check for best function evaluation
 phi_best = huge(1._wp); have_best=.false.

 ! get the bounds for the state variables
 ! NOTE: This can be done outside of the time and iteration loops (keeping here for now)
 call get_bounds(fuseStruct, lower, upper)

 ! The initial state must itself be feasible; do not silently repair it.
 if (.not. all(ieee_is_finite(x0)) .or. .not. all(ieee_is_finite(lower)) .or. &
     .not. all(ieee_is_finite(upper)) .or. .not. ieee_is_finite(dt)) then
   failure_reason='nonfinite initial state, bounds or time step'
 else if (dt <= 0._wp .or. any(lower > upper) .or. any(x0 < lower) .or. any(x0 > upper)) then
   failure_reason='infeasible initial state, bounds or time step'
 else if (.not. all(ieee_is_finite([solver%err_iter_func,solver%err_iter_dx]))) then
   failure_reason='nonfinite solver tolerance'
 else if (solver%err_iter_func <= 0._wp .or. solver%err_iter_dx <= 0._wp) then
   failure_reason='nonpositive solver tolerance'
 else
   failure_reason=''
 endif
 if (len_trim(failure_reason)>0) then
   result%stats%nonconverged=1
   result%message=trim(result%message)//trim(failure_reason)//'; no usable conservative fallback'
   return
 endif

 ! put state vector into the fuse data structure
 call XTRY_2_STR(x0, fuseStruct%step%state0)

 ! initialize state vector
 x_try  = x0
 x_old  = x_try
 dclamp = 1._wp

 ! define maximum step
 xnorm  = sqrt( sum(x_try*x_try) )
 stpmax = STPMX * max( xnorm, real(nx, wp) )

 ! initialize flags
 accepted  = .false.
 converged = .false.

 ! Use the existing tolerances also at very small storage. The absolute
 ! residual criterion alone can accept ongoing drainage without updating
 ! a nearly empty store. Use a relative residual test below the existing
 ! 1 mm state-update normalization scale; wet-store criteria are unchanged.
 dry_tol = min(sqrt(2._wp*solver%err_iter_func), solver%err_iter_dx)

 ! --- F(x), J(x), and objective phi
 call dx_dt(base, result%stats, fuseStruct, x_try, g_x, Jg)  ! compute analytical Jacobian
 initial_ok = .false.
 if (all(ieee_is_finite(g_x))) then
   res = x_try - (x0 + g_x*dt)
   phi = 0.5_wp * dot_product(res, res)
   call remember_trial(g_x,phi)
   if (.not. ieee_is_finite(phi)) then
     failure_reason='nonfinite initial residual'
   else if (.not. all(ieee_is_finite(Jg))) then
     failure_reason='nonfinite initial Jacobian'
   else
     initial_ok = .true.
     failure_reason='iteration limit reached'
   endif
 else
   ! A derivative failure may contaminate the primal evaluation. Try the
   ! primal alone before giving up on a conservative fallback.
   failure_reason='nonfinite initial RHS'
   call dx_dt(base, result%stats, fuseStruct, x0, g_x)
   if (all(ieee_is_finite(g_x))) then
     res = -dt*g_x
     phi = 0.5_wp*dot_product(res,res)
     call remember_trial(g_x,phi)
   endif
 endif

 ! iterate
 do it = 1, maxit
   if (.not. initial_ok) exit

   ! save x
   x_old = x_try

   ! check convergence
   if (residual_closed(x0,x_try,dt*g_x,res,phi,solver%err_iter_func,dry_tol)) then
     converged = .true.
     exit ! exit iteration loop
   end if

   ! A residual check alone is not a Newton iteration.
   result%stats%max_iterations = it

   ! --- compute residual Jacobian J(x) from flux Jacobian Jg(x) ----
   !call jac_flux(base, result%stats, fuseStruct, x_try, g_x, lower, upper, Jg)
   do i=1,nx
     Jac(:,i) = -dt*Jg(:,i)
     Jac(i,i) = Jac(i,i) + 1.0_wp
   end do

   ! Avoid the shared LU routine's fatal STOP on a zero matrix row.
   if (.not. all(ieee_is_finite(Jac))) then
     failure_reason='nonfinite residual Jacobian'
     exit
   endif
   if (any(maxval(abs(Jac),dim=2)==0._wp)) then
     failure_reason='singular residual Jacobian (zero row)'
     exit
   endif
   ! --- function gradient: before Jac is modified in ludcmp
   gpsi  = matmul(transpose(Jac), res) ! assumes func = 0.5_wp * sum(res*res)

   ! --- Solve J dx = -F (Newton step)
   dx = -res
   call ludcmp(Jac, indx, d)     ! J overwritten with LU
   call lubksb(Jac, indx, dx)    ! dx becomes solution
   if (.not. all(ieee_is_finite(dx))) then
     failure_reason='nonfinite Newton direction'
     exit
   endif

   ! --- Modify dx

   ! modify dx if norm > stpmax
   dxnorm = sqrt( sum(dx*dx) )
   if (dxnorm > stpmax) then
    dxScale = stpmax / dxnorm
    dx = dxScale * dx
   end if

   ! modify dx if Newton step not descending for psi
   slope = dot_product(gpsi, dx)
   if (slope >= 0._wp) dx = -gpsi ! fallback direction, not a substitute solution
   if (.not. all(ieee_is_finite(dx))) then
     failure_reason='nonfinite modified Newton direction'
     exit
   endif

   ! implement active-set methods
   do i=1,nx
     if (x_try(i) <= lower(i) .and. dx(i) < 0._wp) dx(i)=0._wp
     if (x_try(i) >= upper(i)-epsb .and. dx(i) > 0._wp) dx(i)=0._wp
   end do

   ! ---- backtracking line search  --------------

   ! line search control
   accepted = .false. ! flag to check if line search is accepted
   alamin   = solver%err_iter_dx / max(tiny(1._wp), maxval(abs(dx) / max(abs(x_try), 1.0_wp)))

   lambda = 1.0_wp
   do ls_it = 1, ls_max

     ! update x
     x_trial   = x_try + lambda*dx

     ! shrink lambda until find a value in the feasible space
     if (.not. all(ieee_is_finite(x_trial))) then
      lambda=lambda*shrink
      cycle
     endif
     if(any(x_trial < lower) .or. any(x_trial > upper))then
      lambda = lambda * shrink
      cycle
     endif

     ! compute function and function eval -- no need for the Jacobian here
     call dx_dt(base, result%stats, fuseStruct, x_trial, g_trial)
     if (.not. all(ieee_is_finite(g_trial))) then
       lambda=lambda*shrink
       cycle
     endif
     res_trial  = x_trial - (x0 + dt*g_trial)
     phi_new    = 0.5_wp * dot_product(res_trial, res_trial)

     ! save best function evaluation
     call remember_trial(g_trial,phi_new)
     if (.not. ieee_is_finite(phi_new)) then
       lambda=lambda*shrink
       cycle
     endif

     if (phi_new <= phi + phi_abs_tol) then
       accepted = .true.; exit
     endif

     ! update lambda
     lambda = lambda * shrink
     if (lambda < alamin) exit   ! give up shrinking

   end do  ! line search

   ! ----- fallback: try a small step  -----
   if(.not. accepted)then
     x_trial = x_try + dampen*dx
     if (.not. all(ieee_is_finite(x_trial))) then
       failure_reason='nonfinite trial state'
       exit
     endif
     if(any(x_trial < lower) .or. any(x_trial > upper)) &
     call fix_ovshoot(x_trial, lower, upper, dclamp)
   end if ! (if accepted)

   ! recompute dx_dt because we need the Jacobian
   x_try  = x_trial
   call dx_dt(base, result%stats, fuseStruct, x_try, g_x, Jg)  ! compute analytical Jacobian
   if (.not. all(ieee_is_finite(g_x))) then
     failure_reason='nonfinite updated RHS'
     exit
   endif
   res = x_try - (x0 + g_x*dt)
   phi = 0.5_wp * dot_product(res, res)

   ! save best function evaluation
   call remember_trial(g_x,phi)
   if (.not. ieee_is_finite(phi)) then
     failure_reason='nonfinite updated residual'
     exit
   endif
   if (.not. all(ieee_is_finite(Jg))) then
     failure_reason='nonfinite updated Jacobian'
     exit
   endif

   ! Check the actual residual after every update, including iteration 100.
   ! A small state increment is not an alternative successful exit.
   if (residual_closed(x0,x_try,dt*g_x,res,phi,solver%err_iter_func,dry_tol)) then
     converged=.true.
     exit
   endif

   ! At very small storage an update below the old 1 mm-scaled increment
   ! tolerance can still make meaningful progress. Continue until residual
   ! closure, no representable change, or exhaustion of the iteration budget.
   if (all(x_try == x_old)) then
     failure_reason='Newton stagnation with unclosed residual'
     exit
   endif
 end do  ! loop through iterations

 ! ----- handle the extremely rare case of non-convergence -----
 if( .not. converged)then

   result%stats%nonconverged=1
   result%message=trim(result%message)//trim(failure_reason)

   ! use dx/dt = g(x_best) and its matching fluxes
   if( .not. have_best)then
     result%message=trim(result%message)//'; no usable conservative fallback'
     return
   endif
   x_try = x0 + dt*g_best
   if (.not. all(ieee_is_finite(x_try))) then
     result%message=trim(result%message)//'; no usable conservative fallback'
     return
   endif
   fuseStruct%step%flux = flux_best

   ! test bounds violations: if bounds exceeded, then clamp and disaggregate fluxes (conserve mass)
   call XTRY_2_STR(x0, fuseStruct%step%state0)
   call XTRY_2_STR(x_try, fuseStruct%step%state1)
   call conserve_clamp(fuseStruct, dt, isClamped)
   call STR_2_XTRY(fuseStruct%step%state1, x_try)
   if (.not. all(ieee_is_finite(x_try))) then
     result%message=trim(result%message)//'; no usable conservative fallback'
     return
   endif

   ! update derived states and tendency after the conservative correction
   call XTRY_2_STR(x_try, fuseStruct%step%state1)
   call XTRY_2_STR((x_try-x0)/dt, fuseStruct%step%dx_dt)
   result%stats%clamped = isClamped
   result%stats%best_merit = phi_best

 endif  ! if not converged

 ! save final state
 result%stats%accepted=1
 if (converged) then
   call finish_soil_trial(fuseStruct,dt,soil_converged,result)
 else
   call finish_soil_trial(fuseStruct,dt,soil_recovered,result)
 endif

 contains

 ! Record the best finite residual evaluation including RHS-only trials.
 ! Store fluxes at evaluation time, not from whichever trial ran last.
 subroutine remember_trial(g,merit)
 real(wp), intent(in) :: g(:),merit
 real(wp) :: score
 if (.not. all(ieee_is_finite(g))) return
 if (.not. all(ieee_is_finite(x0+dt*g))) return
 ! A finite endpoint remains available for recovery even if the
 ! squared residual overflowed. Prefer any candidate with finite merit.
 score=huge(1._wp)
 if (ieee_is_finite(merit)) score=merit
 if (.not. have_best .or. score < phi_best) then
   have_best=.true.
   phi_best=score
   g_best=g
   flux_best=fuseStruct%step%flux
 endif
 end subroutine remember_trial

 end subroutine solve_implicit_trial

end module implicit_solve_module

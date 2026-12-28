module implicit_solve_module

 ! data types
 use nrtype                              ! variable types, etc.
 use work_types, only: fuse_work         ! fuse work structure
 use multi_flux_types, only: fluxes
 use multistate_types, only: statev
 use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

 ! modules
 use xtry_2_str_module                   ! puts state vector into FUSE state structure
 use str_2_xtry_module                   ! puts FUSE state structure into state vector

 ! global data
 use model_defn, only: nState            ! number of state variables
 use multiforce, only: dt => deltim      ! time step
 use fuse_globaldata, only: isDebug           ! print flag

 use model_numerix, only: NUM_FUNCS      ! number of function calls
 use model_numerix, only: NUM_JACOBIAN   ! number of times Jacobian is calculated
 use model_numerix, only: NUMSUB_ACCEPT, NUMSUB_REJECT, NUMSUB_NOCONV, MAXNUM_ITERNS

 implicit none

 private
 public :: implicit_solve, diff_max_iterations
 integer(i4b), parameter :: diff_max_iterations = 100 ! existing Newton iteration limit

 contains

 ! ----- calculate dx/dt=g(x) -----------------------------------------------------------
 subroutine dx_dt(fuseStruct, x_try, g_x, J_g)
 use MOD_DERIVS_DIFF_module, only: MOD_DERIVS_DIFF      ! compute dx/dt
 implicit none
 ! input
 type(fuse_work) , intent(inout)            :: fuseStruct  ! fuse work structure
 real(wp)        , intent(in)               :: x_try(:)    ! trial state vector
 ! output
 real(wp)        , intent(out)              :: g_x(:)      ! dx/dt=g(x)
 real(wp)        , intent(out)  , optional  :: J_g(:,:)    ! flux Jacobian matrix
 ! internal
 logical(lgt)                               :: comp_dflux  ! flag to compute flux derivatives
 ! --------------------------------------------------------------------------------------

 comp_dflux = present(J_g)

 ! put data in structure
 call XTRY_2_STR(x_try, fuseStruct%step%state1)

 ! run the fuse physics
 if (present(J_g)) then
  call mod_derivs_diff(fuseStruct, g_x, J_g)
  NUM_JACOBIAN = NUM_JACOBIAN + 1
 else
  call mod_derivs_diff(fuseStruct, g_x)
 end if
 
 ! track the total number of function calls
 NUM_FUNCS = NUM_FUNCS + 1

 end subroutine dx_dt

 ! ----- calculate the Jacobian of g(x) -------------------------------------------------
 SUBROUTINE jac_flux(fuseStruct, x_try, g_x, lower, upper, Jac)
 IMPLICIT NONE
 ! input-output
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
  call dx_dt(fuseStruct_local, x, g_ph)
  h_act = x(j) - xsav(j)

  ! compute column in the Jacobian
  Jac(:,j) = (g_ph - g_x) / h_act

  ! safety: save full vector and data structure
  fuseStruct_local = fuseStruct ! restores consistency after finite differencing
  x = xsav

 end do ! looping through Jacobian columns

 NUM_JACOBIAN = NUM_JACOBIAN + 1   ! keep track of the number of iterations
 end SUBROUTINE jac_flux

 ! ----- acceptance criterion shared by the initial and updated residual -----
 pure logical function residual_closed(x0,x,increment,res,phi,func_tol,dry_tol)
 real(wp), intent(in) :: x0(:),x(:),increment(:),res(:),phi,func_tol,dry_tol
 real(wp) :: scale(size(x))
 scale=max(abs(x0),abs(x),abs(increment))
 residual_closed=phi < func_tol .and. all(scale >= 1._wp .or. abs(res) <= dry_tol*scale)
 end function residual_closed

 ! ----- simple implicit solve for differentiable model  --------------------------

 subroutine implicit_solve(fuseStruct, solver, x0, x1, nx, ierr, message, isVerbose)
 USE nr, ONLY : lubksb,ludcmp
 USE overshoot_module, only : get_bounds             ! get state bounds
 USE overshoot_module, only : fix_ovshoot            ! constrain trial states only
 USE conserve_clamp_module, only: conserve_clamp     ! conservative nonconvergence recovery
 use info_types, only: differentiable_solver_config
 implicit none
 ! input-output
 type(fuse_work), intent(inout)        :: fuseStruct ! fuse work structure
 type(differentiable_solver_config), intent(in) :: solver
 real(wp)       , intent(in)           :: x0(:)      ! state vector at start of step
 real(wp)       , intent(out)          :: x1(:)      ! state vector at end of step
 integer(i4b)   , intent(in)           :: nx         ! number of state variables
 ! error cont   ,ol
 integer(i4b)   , intent(out)          :: ierr       ! error code
 character(*)   , intent(out)          :: message    ! error message
 logical(lgt)   , intent(in), optional :: isVerbose  ! flag for printing (subroutine argument)
 logical(lgt)                          :: isPrint    ! flag for printing (local flag)
 ! internal: newton iterations       
 real(wp)                           :: x_old(nx)     ! old trial state vector
 real(wp)                           :: x_try(nx)     ! trial state vector
 real(wp)                           :: g_x(nx)       ! dx/dt=g(x)
 real(wp)                           :: res(nx)       ! residual vector
 real(wp)                           :: Ja(nx,nx)     ! Jacobian matrix (flux)
 real(wp)                           :: Jg(nx,nx)     ! Jacobian matrix (flux)
 real(wp)                           :: Jac(nx,nx)    ! Jacobian matrix (full)
 real(wp)                           :: dx(nx)        ! state update
 real(wp)                           :: phi           ! half squared residual norm
 real(wp)                           :: d             ! determinant sign tracker
 integer(i4b)                       :: indx(nx)      ! LU pivot indices (row-swap bookkeeping)
 integer(i4b)                       :: i             ! index of state
 integer(i4b)                       :: it            ! index of newton iteration
 integer(i4b), parameter            :: maxit=diff_max_iterations
 logical(lgt)                       :: converged     ! flag for convergence
 real(wp)                           :: dry_tol       ! relative tolerance for dry storage
 character(len=128)                 :: failure_reason
 type(statev)                       :: state0_before, state1_before, tendency_before
 type(fluxes)                       :: flux_before, derivatives_before(nx)
 type(fluxes)                       :: flux_best
 real(wp)                           :: g_best(nx), phi_best
 logical(lgt)                       :: have_best, isClamped
 ! internal: backtracking line search w/ overshoot reject 
 real(wp)                           :: xnorm         ! norm used in maximum step
 real(wp)                           :: dxnorm        ! norm used to evaluate step size
 real(wp)                           :: stpmax        ! the maximum step
 real(wp)                           :: dxScale       ! used to scale dx if dxnorm > stpmax
 real(wp)                           :: gpsi(nx)      ! function gradient: func = 0.5*sum(res*res)
 real(wp)                           :: slope         ! direction of decrease
 real(wp)                           :: lambda        ! backtrack length multiplier (lambda*dx)
 real(wp)                           :: alamin        ! minimum lambda
 real(wp)                           :: lam_i         ! maximum lambda for the i-th state
 real(wp)                           :: lam_max       ! maximum lambda
 real(wp)                           :: lower(nx)     ! lower bound
 real(wp)                           :: upper(nx)     ! lower bound
 real(wp)                           :: dclamp(nx)    ! derivative in the clamp
 real(wp)                           :: x_trial(nx)   ! state vector for backtrack
 real(wp)                           :: g_trial(nx)   ! dx/dt=g(x) for backtrack
 real(wp)                           :: res_trial(nx) ! residual for backtrack
 real(wp)                           :: phi_new       ! half squared residual norm
 integer(i4b)                       :: ls_it         ! index of line search iteration
 logical(lgt)                       :: ovshoot       ! flag for overshoot
 logical(lgt)                       :: accepted      ! flag for accepting newton step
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
 ! Reset the solver diagnostics for this cell and forcing interval.
 ierr=0; message='implicit_solve/'
 NUM_FUNCS     = 0  ! residual/RHS evaluations, including line-search trials
 NUM_JACOBIAN  = 0  ! flux Jacobian evaluations
 NUMSUB_ACCEPT = 0  ! full interval advanced, including fallback
 NUMSUB_REJECT = 0  ! no temporal substep retries in the fixed-step solver
 NUMSUB_NOCONV = 0  ! implicit root not obtained (including recovered intervals)
 MAXNUM_ITERNS = 0  ! Newton iterations actually attempted

 if (nx /= nState .or. size(x0) /= nx .or. size(x1) /= nx .or. nx <= 0) then
   x1=0._wp
   ierr=1; NUMSUB_NOCONV=1
   message=trim(message)//'invalid state dimension'
   return
 endif
 x1=x0
 if (allocated(fuseStruct%adj%df_dS)) then
   if (size(fuseStruct%adj%df_dS) /= nx) then
     ierr=1; NUMSUB_NOCONV=1
     message=trim(message)//'invalid state Jacobian workspace'
     return
   endif
   derivatives_before=fuseStruct%adj%df_dS
 endif
 ! The driver publishes state, flux, snow and routing only after a successful
 ! return. Also restore the mutable soil trial workspace on failure.
 state0_before=fuseStruct%step%state0
 state1_before=fuseStruct%step%state1
 tendency_before=fuseStruct%step%dx_dt
 flux_before=fuseStruct%step%flux
 failure_reason='iteration limit reached'
 have_best=.false.
 phi_best=huge(1._wp)

 ! get the flag for printing
 isPrint = .false.; if (present(isVerbose)) isPrint = isVerbose

 ! get the bounds for the state variables
 ! NOTE: This can be done outside of the time and iteration loops (keeping here for now)
 call get_bounds(fuseStruct, lower, upper)

 ! The initial state must itself be feasible; do not silently repair it.
 if (.not. all(ieee_is_finite(x0)) .or. .not. all(ieee_is_finite(lower)) .or. &
     .not. all(ieee_is_finite(upper)) .or. .not. ieee_is_finite(dt)) then
   failure_reason='nonfinite initial state, bounds or time step'
   go to 900
 endif
 if (dt <= 0._wp .or. any(lower > upper) .or. any(x0 < lower) .or. any(x0 > upper)) then
   failure_reason='infeasible initial state, bounds or time step'
   go to 900
 endif
 if (.not. all(ieee_is_finite([solver%err_iter_func,solver%err_iter_dx]))) then
   failure_reason='nonfinite solver tolerance'
   go to 900
 endif
 if (solver%err_iter_func <= 0._wp .or. solver%err_iter_dx <= 0._wp) then
   failure_reason='nonpositive solver tolerance'
   go to 900
 endif
 call XTRY_2_STR(x0, fuseStruct%step%state0)
 x_try=x0
 x_old=x_try
 dclamp=1._wp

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
 call dx_dt(fuseStruct, x_try, g_x, Jg)  ! compute analytical Jacobian
 if (.not. all(ieee_is_finite(g_x))) then
   ! A derivative failure may contaminate the primal evaluation. Try the
   ! primal alone before giving up on a conservative fallback.
   failure_reason='nonfinite initial RHS'
   call dx_dt(fuseStruct, x0, g_x)
   if (all(ieee_is_finite(g_x))) then
     res = -dt*g_x
     phi = 0.5_wp*dot_product(res,res)
     call remember_trial(g_x,phi)
   endif
   go to 900
 endif
 res = x_try - (x0 + g_x*dt)
 phi = 0.5_wp * dot_product(res, res)
 call remember_trial(g_x,phi)
 if (.not. ieee_is_finite(phi)) then
   failure_reason='nonfinite initial residual'
   go to 900
 endif
 if (.not. all(ieee_is_finite(Jg))) then
   failure_reason='nonfinite initial Jacobian'
   go to 900
 endif

 ! iterate
 do it = 1, maxit

   ! save x
   x_old = x_try

   ! check convergence
   if (residual_closed(x0,x_try,dt*g_x,res,phi,solver%err_iter_func,dry_tol)) then
     converged = .true.
     exit ! exit iteration loop
   end if

   ! A residual check alone is not a Newton iteration.
   MAXNUM_ITERNS = it

   ! --- compute residual Jacobian J(x) from flux Jacobian Jg(x) ----
   !call jac_flux(fuseStruct, x_try, g_x, lower, upper, Jg)
   do i=1,nx
     Jac(:,i) = -dt*Jg(:,i) 
     Jac(i,i) = Jac(i,i) + 1.0_wp
   end do

   ! --- Solve J dx = -F (Newton step)
   ! Avoid the shared LU routine's fatal STOP on a zero matrix row.
   if (.not. all(ieee_is_finite(Jac))) then
     failure_reason='nonfinite residual Jacobian'
     go to 900
   endif
   if (any(maxval(abs(Jac),dim=2)==0._wp)) then
     failure_reason='singular residual Jacobian (zero row)'
     go to 900
   endif
   ! --- function gradient: before Jac is modified in ludcmp
   gpsi  = matmul(transpose(Jac), res) ! assumes func = 0.5_wp * sum(res*res)
   dx = -res
   call ludcmp(Jac, indx, d)     ! J overwritten with LU
   call lubksb(Jac, indx, dx)    ! dx becomes solution
   if (.not. all(ieee_is_finite(dx))) then
     failure_reason='nonfinite Newton direction'
     go to 900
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
     go to 900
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
     call dx_dt(fuseStruct, x_trial, g_trial)
     if (.not. all(ieee_is_finite(g_trial))) then
       lambda=lambda*shrink
       cycle
     endif
     res_trial  = x_trial - (x0 + dt*g_trial)
     phi_new    = 0.5_wp * dot_product(res_trial, res_trial)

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
       go to 900
     endif
     if(any(x_trial < lower) .or. any(x_trial > upper)) &
     call fix_ovshoot(x_trial, lower, upper, dclamp) 
   end if ! (if accepted)

   ! recompute dx_dt because we need the Jacobian
   x_try  = x_trial
   call dx_dt(fuseStruct, x_try, g_x, Jg)  ! compute analytical Jacobian
   if (.not. all(ieee_is_finite(g_x))) then
     failure_reason='nonfinite updated RHS'
     go to 900
   endif
   res = x_try - (x0 + g_x*dt)
   phi = 0.5_wp * dot_product(res, res)
   call remember_trial(g_x,phi)
   if (.not. ieee_is_finite(phi)) then
     failure_reason='nonfinite updated residual'
     go to 900
   endif
   if (.not. all(ieee_is_finite(Jg))) then
     failure_reason='nonfinite updated Jacobian'
     go to 900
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
 end do

 if (converged) then
   NUMSUB_ACCEPT=1
   x1=x_try
   return
 endif

900 continue
 ! An unclosed residual is not a Newton solution. Nevertheless, advance
 ! the interval with the best finite RHS and its matching fluxes, using
 ! the existing mass-conserving correction. Track this separately.
 NUMSUB_NOCONV=1
 message=trim(message)//trim(failure_reason)
 if (have_best) then
   x_try=x0+dt*g_best
   if (all(ieee_is_finite(x_try))) then
     fuseStruct%step%flux=flux_best
     call XTRY_2_STR(x0,fuseStruct%step%state0)
     call XTRY_2_STR(x_try,fuseStruct%step%state1)
     call conserve_clamp(fuseStruct,dt,isClamped)
     call STR_2_XTRY(fuseStruct%step%state1,x_try)
     if (all(ieee_is_finite(x_try))) then
       ! Reconstruct the returned tendency from the conservative endpoint.
       call XTRY_2_STR((x_try-x0)/dt,fuseStruct%step%dx_dt)
       ! The last trial Jacobian is not a derivative of this fallback map.
       ! No fallback derivative is promised; restore the incoming workspace.
       if (allocated(fuseStruct%adj%df_dS)) fuseStruct%adj%df_dS=derivatives_before
       x1=x_try
       NUMSUB_ACCEPT=1
       ierr=0
       print *, 'WARNING: '//trim(message)//'; conservative fallback. Clamp = ',isClamped, &
                ' iterations = ',MAXNUM_ITERNS,' best residual merit = ',phi_best
       return
     endif
   endif
 endif

 ! Invalid input or no usable finite RHS: do not invent water or fluxes.
 ! Only these unrecoverable cases return an error to the caller.
 ierr=1
 NUMSUB_ACCEPT=0
 message=trim(message)//'; no usable conservative fallback'
 x1=x0
 fuseStruct%step%state0=state0_before
 fuseStruct%step%state1=state1_before
 fuseStruct%step%dx_dt=tendency_before
 fuseStruct%step%flux=flux_before
 if (allocated(fuseStruct%adj%df_dS)) fuseStruct%adj%df_dS=derivatives_before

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

 end subroutine implicit_solve

end module implicit_solve_module

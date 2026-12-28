! Verify residual convergence, conservative fallback, diagnostics and feedbacks.
program solver_diagnostics_unit
  use nrtype, only: wp, i4b
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  use work_types, only: fuse_work
  use info_types, only: differentiable_solver_config
  use model_defn, only: nState, SMODL, CSTATE
  use model_defnames, only: iopt_onestate_1, iopt_unlimpow_2, iopt_WATR_1, iopt_WATR_2, &
                            iopt_tension1_1, iopt_TENS_1, iopt_FREE_1
  use multiparam, only: DPARAM
  use multiforce, only: deltim
  use model_numerix, only: NUM_FUNCS, NUM_JACOBIAN, NUMSUB_ACCEPT, NUMSUB_REJECT, &
                           NUMSUB_NOCONV, MAXNUM_ITERNS
  use implicit_solve_module, only: implicit_solve, diff_max_iterations, solve_implicit_trial, solve_refined_trial
  use soil_integration_module, only: soil_result, soil_failed, soil_recovered, soil_converged, commit_soil_result
  use MOD_DERIVS_DIFF_module, only: rhs_case, rhs_calls, jac_calls, exact_at
  use multistate_types, only: statev
  use multi_flux_types, only: fluxes
  use xtry_2_str_module, only: XTRY_2_STR
  implicit none

  type(FLUXES), parameter :: zero_flux=FLUXES( &
    EVAP_0=0._wp,PIN0=0._wp,PTHRU=0._wp,EFF_PPT=0._wp, &
    SATAREA=0._wp,QSURF=0._wp,EVAP_1A=0._wp,EVAP_1B=0._wp, &
    EVAP_1=0._wp,EVAP_2=0._wp,RCHR2EXCS=0._wp,TENS2FREE_1=0._wp, &
    TENS2FREE_2=0._wp,QINTF_1=0._wp,QPERC_12=0._wp,QBASE_2=0._wp, &
    QBASE_2A=0._wp,QBASE_2B=0._wp,OFLOW_1=0._wp,OFLOW_2=0._wp, &
    OFLOW_2A=0._wp,OFLOW_2B=0._wp,ERR_WATR_1=0._wp,ERR_TENS_1=0._wp, &
    ERR_FREE_1=0._wp,ERR_TENS_1A=0._wp,ERR_TENS_1B=0._wp,ERR_WATR_2=0._wp, &
    ERR_TENS_2=0._wp,ERR_FREE_2=0._wp,ERR_FREE_2A=0._wp,ERR_FREE_2B=0._wp, &
    CHK_TIME=0._wp)
  type(fuse_work) :: work
  type(statev), parameter :: zero_state=statev(0._wp,0._wp,0._wp,0._wp,0._wp,0._wp, &
                                                    0._wp,0._wp,0._wp,0._wp,0._wp,0._wp)
  type(differentiable_solver_config) :: solver
  real(wp) :: interval
  real(wp) :: x0(2), x1(2), x3old(3), x3new(3), r(3)
  real(wp), parameter :: exact2(2)=[20._wp,30._wp], exact3(3)=[20._wp,30._wp,40._wp]
  integer(i4b) :: ierr
  character(len=256) :: message

  nState = 2
  SMODL%iARCH1 = iopt_onestate_1
  SMODL%iARCH2 = iopt_unlimpow_2
  CSTATE(1)%iSNAME = iopt_WATR_1
  CSTATE(2)%iSNAME = iopt_WATR_2
  work%par%param_adjust%MAXWATR_1 = 200._wp
  work%par%param_adjust%MAXWATR_2 = 400._wp
  DPARAM%MAXTENS_1 = 100._wp
  DPARAM%MAXTENS_2 = 200._wp
  work%par%param_derive%MAXTENS_1 = DPARAM%MAXTENS_1
  work%par%param_derive%MAXTENS_2 = DPARAM%MAXTENS_2
  allocate(work%adj%df_dS(2))
  ! Keep the global forcing interval distinct from every valid solver interval.
  deltim = 3._wp
  interval = 1._wp
  x0 = [50._wp, 50._wp]

  call check_trial_isolation()

  ! Poison the globals before the first solve; subsequent calls must reset them.
  NUM_FUNCS = 99; NUM_JACOBIAN = 99; NUMSUB_ACCEPT = 99
  NUMSUB_REJECT = 99; NUMSUB_NOCONV = 99; MAXNUM_ITERNS = 99

  call check(0, 1, 1, 0, x0(1), 'initial residual already converged')
  call check(1, 3, 2, 1, x0(1)+1._wp, 'one Newton iteration')
  call check(2, 6, 3, 2, x0(1)+1._wp, 'backtracking, not temporal rejection')

  ! A unit rate gives an exact increment equal to the interval in days.
  interval = .25_wp
  call check(1,3,2,1,50.25_wp,'quarter-day Newton step')
  call recovered(11,1,1,0,[50.25_wp,50._wp],'nonfinite initial Jacobian','quarter-day fallback')
  interval = 2._wp
  call check(1,3,2,1,52._wp,'two-day Newton step')
  interval = 0._wp
  call failed(1,0,0,0,'time step','reject zero interval')
  interval = -.5_wp
  call failed(1,0,0,0,'time step','reject negative interval')
  interval = ieee_value(0._wp,ieee_quiet_nan)
  call failed(1,0,0,0,'time step','reject NaN interval')
  interval = ieee_value(0._wp,ieee_positive_inf)
  call failed(1,0,0,0,'time step','reject infinite interval')
  if (deltim /= 3._wp) error stop 'solver modified global forcing interval'
  interval = 1._wp

  ! A deliberately inaccurate Jacobian produces small steps but a large
  ! residual. Loose increment tolerance must not turn this into success.
  solver%err_iter_dx = 1.e-4_wp
  call recovered(3,1+2*diff_max_iterations,1+diff_max_iterations,diff_max_iterations, &
              [51._wp,50._wp],'iteration limit','loose increment tolerance invokes fallback')
  solver%err_iter_dx=1.e-12_wp
  call recovered(3,1+2*diff_max_iterations,1+diff_max_iterations,diff_max_iterations, &
              [51._wp,50._wp],'iteration limit','iteration exhaustion invokes fallback')
  ! The final iteration is allowed to succeed if it actually closes the residual.
  exact_at=diff_max_iterations
  call check(7,1+2*diff_max_iterations,1+diff_max_iterations,diff_max_iterations, &
             x0(1)+1._wp,'root reached on final iteration')
  call check(0,1,1,0,x0(1),'counter reset after failure')

  ! Failed implicit solves still advance the interval conservatively.
  x0=[.2_wp,.1_wp]
  call recovered(4,1+2*diff_max_iterations,1+diff_max_iterations,diff_max_iterations, &
              [0._wp,0._wp],'iteration limit','overdrawing fallback conserves both dry stores')
  x0=[200._wp,50._wp]
  call recovered(5,3,2,1,[200._wp,50._wp],'stagnation','outward full-store tendency becomes overflow')
  x0=[50._wp,50._wp]
  call recovered(6,1,1,1,[51._wp,50._wp],'singular residual Jacobian','zero Jacobian row invokes fallback')
  call recovered(11,1,1,0,[51._wp,50._wp],'nonfinite initial Jacobian','finite RHS survives invalid Jacobian')
  call recovered(12,7,2,1,[51._wp,50._wp],'nonfinite updated RHS','best finite flux survives invalid trials')
  call recovered(14,2,1,0,[51._wp,50._wp],'nonfinite initial RHS','primal-only retry recovers valid flux')
  call failed(8,2,1,0,'nonfinite initial RHS','no finite RHS cannot be recovered')
  x0=[-1._wp,50._wp]
  call failed(0,0,0,0,'infeasible initial state','infeasible initial state not clipped')
  x0=[50._wp,50._wp]
  call check(1,3,2,1,x0(1)+1._wp,'success after failed calls')
  ! Nonlinear, mutually coupled two-store percolation. Choose the initial
  ! state so the manufactured exact endpoint is (20,30) for dt=1 day.
  x0=[23.6_wp,19.4_wp]
  call recovered(13,1,1,1,[0._wp,51.06_wp],'singular residual Jacobian','feedback fallback closes both ledgers')
  call initialize(9)
  call feedback_residual(exact2,r(:2))
  if (maxval(abs(r(:2)))>1.e-12_wp) error stop 'two-store manufactured root'
  call implicit_solve(work,solver,interval,x0,x1,nState,ierr,message)
  call feedback_residual(x1,r(:2))
  if (ierr/=0.or.NUMSUB_NOCONV/=0.or.NUMSUB_ACCEPT/=1.or.NUMSUB_REJECT/=0.or. &
      NUM_FUNCS/=rhs_calls.or.NUM_JACOBIAN/=jac_calls.or. &
      maxval(abs(x1-exact2))>1.e-6_wp.or.maxval(abs(r(:2)))>1.e-6_wp) &
      error stop 'two-store feedback root or residual closure'
  print *, 'PASS: nonlinear percolation feedback, manufactured exact root and residual'

  ! A three-state bidirectional exchange problem links the same production
  ! solver against the manufactured RHS, not a new constitutive structure.
  nState=3
  SMODL%iARCH1=iopt_tension1_1
  CSTATE(1)%iSNAME=iopt_TENS_1
  CSTATE(2)%iSNAME=iopt_FREE_1
  CSTATE(3)%iSNAME=iopt_WATR_2
  work%par%param_derive%MAXFREE_1=100._wp
  deallocate(work%adj%df_dS)
  allocate(work%adj%df_dS(3))
  call initialize(10)
  x3old=[17._wp,33._wp,49._wp]
  call XTRY_2_STR(x3old,work%step%state0)
  call XTRY_2_STR(x3old,work%step%state1)
  ! The manufactured exchange equations have the exact endpoint (20,30,40).
  call exchange_residual(exact3,r)
  if (maxval(abs(r))>1.e-12_wp) error stop 'three-store manufactured root'
  call implicit_solve(work,solver,interval,x3old,x3new,nState,ierr,message)
  call exchange_residual(x3new,r)
  if (ierr/=0.or.NUMSUB_NOCONV/=0.or.NUMSUB_ACCEPT/=1.or.NUMSUB_REJECT/=0.or. &
      NUM_FUNCS/=rhs_calls.or.NUM_JACOBIAN/=jac_calls.or. &
      maxval(abs(x3new-exact3))>1.e-10_wp.or.maxval(abs(r))>1.e-10_wp) &
      error stop 'three-store feedback root or residual closure'
  print *, 'PASS: three-state bidirectional feedback, manufactured exact root and residual'
  print *, 'PASS: differentiable solver diagnostic counters and acceptance'

contains

  subroutine check_trial_isolation()
    type(soil_result) :: result, saved
    real(wp) :: balance(2)
    allocate(work%snow%sbands(1),work%obs%qsim_eval(1),work%num%x1(2))
    work%snow%sbands(1)%var%SWE=31._wp
    work%obs%qsim_eval=43._wp
    work%num%x1=42._wp
    work%step%route%Q_ROUTED=17._wp
    NUM_FUNCS=88
    NUM_JACOBIAN=89
    NUMSUB_ACCEPT=90
    NUMSUB_REJECT=91
    NUMSUB_NOCONV=92
    MAXNUM_ITERNS=93
    call initialize(2)
    work%step%state1%SWE_TOT=31._wp
    work%step%state1%SINT_0=2._wp
    call solve_implicit_trial(work,solver,1._wp,x0,result)
    if (result%status/=soil_converged.or.result%stats%rhs_calls/=6.or.result%stats%jac_calls/=3.or. &
        result%stats%max_iterations/=2.or.result%stats%accepted/=1.or.result%stats%rejected/=0.or. &
        result%state1%WATR_1/=51._wp.or..not.allocated(result%df_dS)) error stop 'trial diagnostics'
    if (result%flux%PIN0/=0._wp.or.result%df_dS(1)%PIN0/=0._wp) error stop 'rejected trial leaked'
    if (work%step%state1%WATR_1/=50._wp.or.work%step%flux%EFF_PPT/=9._wp.or. &
        work%step%dx_dt%WATR_1/=123._wp.or.work%adj%df_dS(1)%QPERC_12/=8._wp) error stop 'premature commit'
    saved=result
    rhs_case=15
    solver%euler_substeps=2
    call solve_refined_trial(work,solver,1._wp,x0,result)
    solver%euler_substeps=1
    if (result%status/=soil_failed.or.result%stats%accepted/=0.or.result%stats%nonconverged/=1.or. &
        index(result%message,'substep 2')==0) error stop 'refinement did not reject a recovered substep'
    call commit_soil_result(work,result)
    if (work%step%state1%watr_1/=50._wp.or.work%step%flux%eff_ppt/=9._wp) error stop 'partial refinement commit'

    ! Discard a successful proposal, reuse its result for a failure and
    ! attempt to commit the failed result. Neither operation changes work.
    rhs_case=8
    call solve_implicit_trial(work,solver,.25_wp,x0,result)
    if (result%status/=soil_failed.or.result%stats%accepted/=0.or.allocated(result%df_dS)) error stop 'stale payload'
    call commit_soil_result(work,result)
    if (work%step%state1%WATR_1/=50._wp.or.work%step%flux%EFF_PPT/=9._wp.or. &
        work%adj%df_dS(1)%QPERC_12/=8._wp) error stop 'failed commit'
    call commit_soil_result(work,saved)
    if (work%step%state1%WATR_1/=51._wp.or.work%step%flux%EFF_PPT/=1._wp.or. &
        work%adj%df_dS(1)%QPERC_12/=77._wp.or.work%step%state1%SWE_TOT/=31._wp.or. &
        work%step%state1%SINT_0/=2._wp) error stop 'accepted result did not survive subsequent trial'

    rhs_case=11
    call solve_implicit_trial(work,solver,.25_wp,[51._wp,50._wp],result)
    if (result%status/=soil_recovered.or.result%stats%nonconverged/=1.or.allocated(result%df_dS).or. &
        result%dt/=.25_wp.or.result%amount%eff_ppt/=.25_wp.or.result%flux%eff_ppt/=1._wp) error stop 'recovery'
    call commit_soil_result(work,result)
    if (work%step%state1%WATR_1/=51.25_wp.or.work%adj%df_dS(1)%QPERC_12/=77._wp) error stop 'recovery commit'

    rhs_case=4
    call solve_implicit_trial(work,solver,1._wp,[.2_wp,.1_wp],result)
    if (result%status/=soil_recovered.or..not.result%stats%clamped) error stop 'expected conservative clamp'
    associate(a=>result%amount)
      balance=[.2_wp-a%evap_1-a%qperc_12,.1_wp+a%qperc_12-a%qbase_2]
    end associate
    if (maxval(abs(balance))>1.e-12_wp.or.work%step%state1%WATR_1/=51.25_wp) error stop 'corrected amounts'
    if (NUM_FUNCS/=88.or.NUM_JACOBIAN/=89.or.NUMSUB_ACCEPT/=90.or.NUMSUB_REJECT/=91.or. &
        NUMSUB_NOCONV/=92.or.MAXNUM_ITERNS/=93) error stop 'trial published global diagnostics'
    if (work%snow%sbands(1)%var%SWE/=31._wp.or.work%step%route%Q_ROUTED/=17._wp.or. &
        any(work%num%x1/=42._wp).or.work%obs%qsim_eval(1)/=43._wp) error stop 'history changed'
    deallocate(work%snow%sbands,work%obs%qsim_eval,work%num%x1)
    print *, 'PASS: isolated soil trials, deferred commit, recovery amounts and diagnostics'
  end subroutine

  subroutine initialize(which)
    integer, intent(in) :: which
    rhs_case=which; rhs_calls=0; jac_calls=0
    work%step%state0=zero_state
    work%step%state0%WATR_1=x0(1)
    work%step%state0%WATR_2=x0(2)
    work%step%state1=work%step%state0
    work%step%dx_dt=zero_state
    work%step%dx_dt%WATR_1=123._wp
    work%step%flux=zero_flux
    work%step%flux%EFF_PPT=9._wp
    work%adj%df_dS=zero_flux
    work%adj%df_dS(1)%QPERC_12=8._wp
  end subroutine

  subroutine check(which,nf,nj,ni,expected,label)
    integer, intent(in) :: which,nf,nj,ni
    real(wp), intent(in) :: expected
    character(len=*), intent(in) :: label
    call initialize(which)
    call implicit_solve(work,solver,interval,x0,x1,nState,ierr,message)
    if (ierr /= 0 .or. NUM_FUNCS /= nf .or. NUM_JACOBIAN /= nj .or. &
        NUM_FUNCS /= rhs_calls .or. NUM_JACOBIAN /= jac_calls .or. &
        MAXNUM_ITERNS /= ni .or. NUMSUB_NOCONV /= 0 .or. &
        NUMSUB_ACCEPT /= 1 .or. NUMSUB_REJECT /= 0 .or. &
        maxval(abs(x1-[expected,x0(2)])) >= 1.e-10_wp) then
      print *, 'FAIL: ',label,trim(message),ierr,NUM_FUNCS,NUM_JACOBIAN,MAXNUM_ITERNS,x1
      error stop 1
    endif
    print *, 'PASS: ',label
  end subroutine

  subroutine recovered(which,nf,nj,ni,expected,reason,label)
    integer, intent(in) :: which,nf,nj,ni
    real(wp), intent(in) :: expected(2)
    character(len=*), intent(in) :: reason,label
    real(wp) :: r(2)
    call initialize(which)
    call implicit_solve(work,solver,interval,x0,x1,nState,ierr,message)
    associate(f=>work%step%flux)
      r(1)=x1(1)-x0(1)-interval*(f%EFF_PPT-f%QSURF-f%EVAP_1-f%QPERC_12-f%QINTF_1-f%OFLOW_1)
      r(2)=x1(2)-x0(2)-interval*(f%QPERC_12-f%EVAP_2-f%QBASE_2-f%OFLOW_2)
    end associate
    if (ierr/=0.or.index(message,reason)==0.or.NUMSUB_NOCONV/=1.or. &
        NUMSUB_ACCEPT/=1.or.NUMSUB_REJECT/=0.or.MAXNUM_ITERNS/=ni.or. &
        NUM_FUNCS/=nf.or.NUM_JACOBIAN/=nj.or.NUM_FUNCS/=rhs_calls.or.NUM_JACOBIAN/=jac_calls.or. &
        maxval(abs(x1-expected))>1.e-12_wp.or.maxval(abs(r))>1.e-12_wp.or. &
        work%step%state1%WATR_1/=x1(1).or.work%step%state1%WATR_2/=x1(2).or. &
        abs(work%step%dx_dt%WATR_1-(x1(1)-x0(1))/interval)>1.e-12_wp.or. &
        abs(work%step%dx_dt%WATR_2-(x1(2)-x0(2))/interval)>1.e-12_wp.or. &
        work%adj%df_dS(1)%QPERC_12/=8._wp) then
      print *, 'FAIL: ',label,trim(message),ierr,NUM_FUNCS,NUM_JACOBIAN,MAXNUM_ITERNS,x1,r
      error stop 1
    endif
    print *, 'PASS: ',label
  end subroutine

  subroutine feedback_residual(x,r)
    real(wp), intent(in) :: x(:)
    real(wp), intent(out) :: r(:)
    real(wp) :: d
    d=.4_wp*x(1)*(2._wp-x(2)/100._wp)
    r=x-x0-interval*[10._wp-d,d-.1_wp*x(2)]
  end subroutine

  subroutine exchange_residual(x,r)
    real(wp), intent(in) :: x(:)
    real(wp), intent(out) :: r(:)
    r=x-x3old-interval*([.5_wp*(x(2)-x(1)),.5_wp*(x(1)+x(3)-2._wp*x(2)), &
                      .5_wp*(x(2)-x(3))]-.1_wp*x)
  end subroutine

  subroutine failed(which,nf,nj,ni,reason,label)
    integer, intent(in) :: which,nf,nj,ni
    character(len=*), intent(in) :: reason,label
    call initialize(which)
    call implicit_solve(work,solver,interval,x0,x1,nState,ierr,message)
    if (ierr == 0 .or. index(message,reason)==0 .or. NUMSUB_NOCONV/=1 .or. &
        NUMSUB_ACCEPT/=0 .or. NUMSUB_REJECT/=0 .or. NUM_FUNCS/=nf .or. NUM_JACOBIAN/=nj .or. &
        MAXNUM_ITERNS/=ni .or. NUM_FUNCS/=rhs_calls .or. NUM_JACOBIAN/=jac_calls .or. &
        any(x1/=x0) .or. work%step%state0%WATR_1/=x0(1) .or. work%step%state1%WATR_1/=x0(1) .or. &
        work%step%state1%WATR_2/=x0(2) .or. work%step%flux%EFF_PPT/=9._wp .or. &
        work%step%dx_dt%WATR_1/=123._wp .or. work%adj%df_dS(1)%QPERC_12/=8._wp) then
      print *, 'FAIL: ',label,trim(message),ierr,NUM_FUNCS,NUM_JACOBIAN,MAXNUM_ITERNS,x1
      error stop 1
    endif
    print *, 'PASS: ',label
  end subroutine
end program solver_diagnostics_unit

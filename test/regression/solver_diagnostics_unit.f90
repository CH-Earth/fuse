! Verify bookkeeping of the production solver, including the existing fallback.
program solver_diagnostics_unit
  use nrtype, only: wp, i4b
  use work_types, only: fuse_work
  use info_types, only: differentiable_solver_config
  use model_defn, only: nState, SMODL, CSTATE
  use model_defnames, only: iopt_onestate_1, iopt_unlimpow_2, iopt_WATR_1, iopt_WATR_2
  use multiparam, only: DPARAM
  use multiforce, only: deltim
  use model_numerix, only: NUM_FUNCS, NUM_JACOBIAN, NUMSUB_ACCEPT, NUMSUB_REJECT, &
                           NUMSUB_NOCONV, MAXNUM_ITERNS
  use implicit_solve_module, only: implicit_solve, diff_max_iterations
  use MOD_DERIVS_DIFF_module, only: rhs_case, rhs_calls, jac_calls
  implicit none

  type(fuse_work) :: work
  type(differentiable_solver_config) :: solver
  real(wp) :: x0(2), x1(2)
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
  deltim = 1._wp
  x0 = [50._wp, 50._wp]

  ! Poison the globals before the first solve; subsequent calls must reset them.
  NUM_FUNCS = 99; NUM_JACOBIAN = 99; NUMSUB_ACCEPT = 99
  NUMSUB_REJECT = 99; NUMSUB_NOCONV = 99; MAXNUM_ITERNS = 99

  call check(0, 1, 1, 0, 0, x0(1), 'initial residual already converged')
  call check(1, 3, 2, 1, 0, x0(1)+1._wp, 'one Newton iteration')
  call check(2, 6, 3, 2, 0, x0(1)+1._wp, 'backtracking, not temporal rejection')

  ! The existing tiny-step convergence exit must not be recorded as fallback.
  solver%err_iter_dx = 1.e-4_wp
  call check(3, 3, 2, 1, 0, x0(1)+1._wp/1001._wp, 'tiny-step convergence')
  solver%err_iter_dx = 1.e-12_wp

  ! Reaching the existing iteration limit advances an interval via fallback.
  call check(3, 1+2*diff_max_iterations, 1+diff_max_iterations, &
             diff_max_iterations, 1, x0(1)+1._wp, 'iteration exhaustion and fallback')
  call check(0, 1, 1, 0, 0, x0(1), 'reset after fallback')

  ! Force the existing fallback to correct a negative explicit endpoint.
  ! This checks the solver returns the corrected state (not the pre-clamp
  ! endpoint), and its returned fluxes close both reservoir ledgers.
  x0 = [.2_wp,.1_wp]
  rhs_case = 4
  rhs_calls = 0; jac_calls = 0
  call implicit_solve(work,solver,x0,x1,nState,ierr,message)
  if (ierr /= 0 .or. NUMSUB_NOCONV /= 1 .or. NUMSUB_ACCEPT /= 1 .or. &
      MAXNUM_ITERNS /= diff_max_iterations .or. .not. all(x1 == 0._wp)) error stop 'dry fallback state/counters'
  associate(f=>work%step%flux)
    if (abs(x1(1)-x0(1)+f%EVAP_1+f%QPERC_12)>1.e-14_wp .or. &
        abs(x1(2)-x0(2)-f%QPERC_12+f%QBASE_2)>1.e-14_wp) error stop 'dry fallback water balance'
  end associate
  print *, 'PASS: solver returns conservative clamped zero state'
  print *, 'PASS: differentiable solver diagnostic counters'

contains

  subroutine check(which, nf, nj, ni, nn, expected, label)
    integer, intent(in) :: which, nf, nj, ni, nn
    real(wp), intent(in) :: expected
    character(len=*), intent(in) :: label

    rhs_case = which
    rhs_calls = 0
    jac_calls = 0
    call implicit_solve(work, solver, x0, x1, nState, ierr, message)

    if (ierr /= 0 .or. NUM_FUNCS /= nf .or. NUM_JACOBIAN /= nj .or. &
        NUM_FUNCS /= rhs_calls .or. NUM_JACOBIAN /= jac_calls .or. &
        MAXNUM_ITERNS /= ni .or. NUMSUB_NOCONV /= nn .or. &
        NUMSUB_ACCEPT /= 1 .or. NUMSUB_REJECT /= 0 .or. &
        .not. (maxval(abs(x1-[expected,x0(2)])) < 1.e-10_wp)) then
      print *, 'FAIL: ', label
      print *, 'error, funcs, jac, iter, accept, reject, noconv:', &
               ierr, NUM_FUNCS, NUM_JACOBIAN, MAXNUM_ITERNS, NUMSUB_ACCEPT, NUMSUB_REJECT, NUMSUB_NOCONV
      print *, 'RHS/J calls and result:', rhs_calls, jac_calls, x1
      error stop 1
    end if
    print *, 'PASS: ', label
  end subroutine check

end program solver_diagnostics_unit

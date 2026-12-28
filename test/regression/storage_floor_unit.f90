! WB3a: isolate the final full-step state update in working precision.
! Prescribe analytically integrated implicit-Euler losses, call the production
! baseflow, state equations and UPDATSTATE, then independently close the ledger.
! Default: characterize the historical defect, not an arbitrary xfail.
! --require-conservation: same fixture, demand closure (WB3b acceptance test).
program storage_floor_unit
  use nrtype, only: wp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use model_defn, only: SMODL
  use model_defnames, only: iopt_tension1_1, iopt_onestate_1, iopt_tens2pll_2, iopt_unlimfrc_2
  use multiparam, only: MPARAM, DPARAM
  use multistate, only: FSTATE, TSTATE
  use multi_flux, only: M_FLUX
  implicit none
  real(wp), parameter :: dt=1._wp, fmin=1.e-6_wp, kup=.15_wp
  real(wp), parameter :: tol=1.e-9_wp
  integer, parameter :: ndry=30
  logical :: strict
  character(len=64) :: arg
  strict=.false.
  if(command_argument_count()>1) error stop 'Usage: storage_floor_unit [--require-conservation]'
  if(command_argument_count()==1) then
    call get_command_argument(1,arg)
    if(trim(arg)/='--require-conservation') error stop 'Unknown argument'
    strict=.true.
  endif

  MPARAM%MAXWATR_1=200._wp
  MPARAM%MAXWATR_2=4000._wp
  MPARAM%FRACTEN=.2_wp
  MPARAM%FPRIMQB=.4_wp
  MPARAM%FRCHZNE=.5_wp
  MPARAM%PERCFRAC=.2_wp
  MPARAM%QBRATE_2A=.2_wp
  MPARAM%QBRATE_2B=.24_wp
  MPARAM%QB_PRMS=.24_wp
  call BUCKETSIZE()

  call exercise('wet_parallel', .true., .false.)
  call exercise('wet_single', .false., .false.)
  call exercise('dry_parallel', .true., .true.)
  call exercise('dry_single', .false., .true.)
  if(strict) then
    print *, 'PASS: working-precision storage-floor conservation'
  else
    print *, 'PASS: reproduced known nonconservative full-step storage floor'
  endif

contains

  subroutine near(label,actual,expected)
    character(len=*), intent(in) :: label
    real(wp), intent(in) :: actual,expected
    if(.not.ieee_is_finite(actual).or.abs(actual-expected)>tol) then
      print *, 'FAIL ',label,' actual=',actual,' expected=',expected
      error stop 1
    endif
  end subroutine near

  subroutine exercise(label,parallel,dry)
    character(len=*), intent(in) :: label
    logical, intent(in) :: parallel,dry
    integer :: i,n
    real(wp) :: floor_u, floor_a, floor_b, u0,a0,b0,u1,a1,b1
    real(wp) :: qa,qb,eu,ru,ra,rb,total_u,total_a,total_b
    real(wp) :: expected_u,expected_a,expected_b,ka,kb,frac
    n=merge(ndry,4,dry)
    frac=merge(fmin,.25_wp,dry)
    if(parallel) then
      SMODL%iARCH1=iopt_tension1_1
      SMODL%iARCH2=iopt_tens2pll_2
      floor_u=fmin*DPARAM%MAXTENS_1
      floor_a=fmin*DPARAM%MAXFREE_2A
      floor_b=fmin*DPARAM%MAXFREE_2B
      FSTATE%TENS_1=frac*DPARAM%MAXTENS_1
      FSTATE%FREE_1=.25_wp*DPARAM%MAXFREE_1
      FSTATE%WATR_1=FSTATE%TENS_1+FSTATE%FREE_1
      FSTATE%TENS_2=.25_wp*DPARAM%MAXTENS_2
      FSTATE%FREE_2A=frac*DPARAM%MAXFREE_2A
      FSTATE%FREE_2B=frac*DPARAM%MAXFREE_2B
      FSTATE%FREE_2=FSTATE%FREE_2A+FSTATE%FREE_2B
      FSTATE%WATR_2=FSTATE%TENS_2+FSTATE%FREE_2
      ka=MPARAM%QBRATE_2A; kb=MPARAM%QBRATE_2B
    else
      SMODL%iARCH1=iopt_onestate_1
      SMODL%iARCH2=iopt_unlimfrc_2
      floor_u=fmin*MPARAM%MAXWATR_1
      floor_a=fmin*MPARAM%MAXWATR_2
      floor_b=0._wp
      FSTATE%WATR_1=frac*MPARAM%MAXWATR_1
      FSTATE%WATR_2=frac*MPARAM%MAXWATR_2
      ka=MPARAM%QB_PRMS; kb=0._wp
    endif
    expected_u=0._wp; expected_a=0._wp; expected_b=0._wp
    if(dry.and..not.strict) then
      expected_u=floor_u*kup*dt/(1._wp+kup*dt)
      expected_a=floor_a*ka*dt/(1._wp+ka*dt)
      expected_b=floor_b*kb*dt/(1._wp+kb*dt)
    endif
    total_u=0._wp; total_a=0._wp; total_b=0._wp
    do i=1,n
      if(parallel) then
        u0=FSTATE%TENS_1; a0=FSTATE%FREE_2A; b0=FSTATE%FREE_2B
        TSTATE%FREE_2A=a0/(1._wp+ka*dt)
        TSTATE%FREE_2B=b0/(1._wp+kb*dt)
      else
        u0=FSTATE%WATR_1; a0=FSTATE%WATR_2; b0=0._wp
        TSTATE%WATR_2=a0/(1._wp+ka*dt)
      endif
      ! All transfers/inflows zero. Prescribed upper depletion and the
      ! production linear baseflow laws at the analytic implicit state.
      M_FLUX%EFF_PPT=0._wp
      M_FLUX%QSURF=0._wp
      M_FLUX%EVAP_1=kup*u0/(1._wp+kup*dt)
      M_FLUX%EVAP_2=0._wp
      M_FLUX%TENS2FREE_1=0._wp
      M_FLUX%TENS2FREE_2=0._wp
      M_FLUX%QPERC_12=0._wp
      M_FLUX%QINTF_1=0._wp
      M_FLUX%OFLOW_1=0._wp
      M_FLUX%OFLOW_2=0._wp
      M_FLUX%OFLOW_2A=0._wp
      M_FLUX%OFLOW_2B=0._wp
      M_FLUX%QBASE_2A=0._wp
      M_FLUX%QBASE_2B=0._wp
      call Q_BASEFLOW()
      qa=ka*a0/(1._wp+ka*dt); qb=kb*b0/(1._wp+kb*dt)
      call near(label//' analytic baseflow',M_FLUX%QBASE_2,qa+qb)
      call MSTATE_EQN()
      call UPDATSTATE(dt)
      eu=M_FLUX%EVAP_1
      if(parallel) then
        u1=FSTATE%TENS_1; a1=FSTATE%FREE_2A; b1=FSTATE%FREE_2B
        qa=M_FLUX%QBASE_2A; qb=M_FLUX%QBASE_2B
        call near(label//' aggregate upper',FSTATE%WATR_1,FSTATE%TENS_1+FSTATE%FREE_1)
        call near(label//' aggregate lower',FSTATE%WATR_2,FSTATE%TENS_2+a1+b1)
      else
        u1=FSTATE%WATR_1; a1=FSTATE%WATR_2; b1=0._wp
        qa=M_FLUX%QBASE_2; qb=0._wp
      endif
      ! Positive = unexplained water gain. Fluxes are rates, storage is depth.
      ru=u1-u0+eu*dt; ra=a1-a0+qa*dt; rb=b1-b0+qb*dt
      call near(label//' upper residual',ru,expected_u)
      call near(label//' lower A residual',ra,expected_a)
      call near(label//' lower B residual',rb,expected_b)
      total_u=total_u+ru; total_a=total_a+ra; total_b=total_b+rb
    enddo
    call near(label//' cumulative upper',total_u,n*expected_u)
    call near(label//' cumulative lower A',total_a,n*expected_a)
    call near(label//' cumulative lower B',total_b,n*expected_b)
    if(dry.and..not.strict) then
      call near(label//' upper at historical floor',u1,floor_u)
      call near(label//' lower A at historical floor',a1,floor_a)
      call near(label//' lower B at historical floor',b1,floor_b)
    endif
    print '(a,1x,a,3(a,es15.7))', 'PASS',label,' upper_gain_mm=',total_u, &
      ' lower_A_gain_mm=',total_a,' lower_B_gain_mm=',total_b
  end subroutine exercise
end program storage_floor_unit

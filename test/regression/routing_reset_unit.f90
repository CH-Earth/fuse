! Direct tests of the production hillslope-routing routines, Tasks 2.8a-c.
program routing_reset_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_negative_inf
  use nrtype, only: wp, i4b
  use info_types, only: fuse_info
  use multiparam_types, only: PARADJ, PARDVD
  use multi_flux_types, only: FLUXES
  use multiroute_types, only: RUNOFF
  use model_defn, only: SMODL, AMODL
  use uniquemodl_module, only: uniquemodl
  use model_defnames, only: iopt_rout_gamma, iopt_no_routing, iopt_rout_lognm, desc_int2str, desc_str2int
  use QTIMEDELAY_module, only: QTIMEDELAY
  use Q_OVERLAND_module, only: Q_OVERLAND
  implicit none
  type(fuse_info) :: info
  type(PARADJ) :: par
  type(PARDVD) :: derived
  type(FLUXES) :: flux
  type(RUNOFF) :: route
  real(wp), allocatable :: future(:,:,:), tail_a(:)
  real(wp) :: separate(6,3), multi(6,3), inputs(6,3)
  integer :: i, c, n_a, n_half
  integer(i4b) :: nmod
  real(wp), parameter :: input_a(6)=[0._wp,1._wp,2._wp,0._wp,0._wp,45._wp]
  real(wp), parameter :: input_b(6)=[0._wp,0._wp,3._wp,0._wp,0._wp,20._wp]
  real(wp) :: a(6), again(6), b(6), bypass(6)
  integer(i4b) :: ierr
  integer :: checks=0, failures=0
  character(len=256) :: message

  call uniquemodl(nmod)
  call check('model catalogue size', nmod==9504 .and. nmod<=size(AMODL))
  call check('preserve gamma and bypass IDs', all(AMODL(:6336)%iQ_TDH/=iopt_rout_lognm))
  call check('append lognormal IDs', all(AMODL(6337:nmod)%iQ_TDH==iopt_rout_lognm))

  flux%OFLOW_1=0._wp; flux%OFLOW_2=0._wp
  flux%QINTF_1=0._wp; flux%QBASE_2=0._wp
  info%time%deltim_days=1._wp
  info%space%nx_local=1; info%space%ny_local=1

  call initialize(iopt_rout_gamma,2._wp)
  call check('cold allocation and zero queue',size(future)==derived%NTDH_NEED .and. all(future==0._wp))
  call run_series('cold A',input_a,a)
  tail_a=future(:,1,1)
  n_a=size(future,1)
  call check('A ends with water in the queue',sum(future)>1._wp)

  ! Repeated same parameter vector uses exactly the same allocated queue.
  call initialize(iopt_rout_gamma,2._wp)
  call check('same-size same-parameter reset',all(future==0._wp))
  call run_series('repeat A',input_a,again)
  call check('repeated A exact output',all(a==again))
  call check('repeated A exact final queue',all(tail_a==future(:,1,1)))

  ! A small parameter change retains the same support and must still reset.
  call initialize(iopt_rout_gamma,2.001_wp)
  call check('same-support changed-parameter reset',size(future,1)==n_a .and. all(future==0._wp))
  call run_series('A with changed kernel',input_a,again)
  call check('small delay change alters routing',any(a/=again))
  ! Change the kernel and retained support; then return to A.
  call initialize(iopt_rout_gamma,4._wp)
  call check('changed-parameter reset',all(future==0._wp))
  call run_series('B',input_b,b)
  call check('B ends with water in the queue',sum(future)>1._wp)
  call initialize(iopt_rout_gamma,2._wp)
  call check('B to A whole-queue reset',all(future==0._wp))
  call run_series('A after B',input_a,again)
  call check('A/B/A exact output',all(a==again))
  call check('A/B/A exact final queue',all(tail_a==future(:,1,1)))
  write(*,'(a,es24.16)') 'A/B/A maximum routed difference: ',maxval(abs(a-again))

  ! A switch to no routing must clear old queued water too; the equations
  ! for bypass and the subsequent gamma evaluation are unchanged.
  call initialize(iopt_no_routing,2._wp)
  call check('gamma to bypass resets queue',all(future==0._wp))
  call run_series('bypass',input_a,bypass)
  call check('bypass exact generated runoff',all(bypass==input_a))
  call initialize(iopt_rout_gamma,2._wp)
  call check('bypass to gamma resets queue',all(future==0._wp))
  call run_series('gamma after bypass',input_a,again)
  call check('gamma after bypass exact output',all(a==again))

  ! Changed forcing interval reallocates a differently sized queue.
  info%time%deltim_days=0.5_wp
  call initialize(iopt_rout_gamma,2._wp)
  call check('resized queue starts at zero',size(future)==derived%NTDH_NEED .and. size(future,1)>n_a .and. all(future==0._wp))
  call run_series('half-day A',input_a,again)
  n_half=size(future,1)

  ! Independently compute each cell's expected trajectory with a fresh
  ! single-cell queue. Then interleave identical sequences on a 2x2 domain.
  ! Cell (2,1) is deliberately not advanced (masked).
  info%time%deltim_days=1._wp
  inputs(:,1)=input_a; inputs(:,2)=input_b; inputs(:,3)=input_a+input_b
  do c=1,3
    call initialize(iopt_rout_gamma,2._wp)
    call run_series('independent cell',inputs(:,c),separate(:,c))
  enddo
  info%space%nx_local=2; info%space%ny_local=2
  call initialize(iopt_rout_gamma,2._wp)
  call check('local spatial resize',all(shape(future)==[n_a,2,2]) .and. all(future==0._wp))
  do i=1,6
    ! Visit active cells in a different order from the sequential oracle.
    call advance(inputs(i,3),2,2,multi(i,3))
    call advance(inputs(i,1),1,1,multi(i,1))
    call advance(inputs(i,2),1,2,multi(i,2))
  enddo
  call check('interleaved cells exactly match standalone cells',all(multi==separate))
  call check('masked cell queue stays zero',all(future(:,2,1)==0._wp))
  call check('all active cells have nonempty tails',sum(future(:,1,1))>1._wp .and. &
    sum(future(:,1,2))>1._wp .and. sum(future(:,2,2))>1._wp)
  call check('per-cell depth balance including tail', &
    abs(sum(inputs(:,1))-sum(multi(:,1))-sum(future(:,1,1)))<1.e-10_wp .and. &
    abs(sum(inputs(:,2))-sum(multi(:,2))-sum(future(:,1,2)))<1.e-10_wp .and. &
    abs(sum(inputs(:,3))-sum(multi(:,3))-sum(future(:,2,2)))<1.e-10_wp)
  call initialize(iopt_rout_gamma,2._wp)
  call check('same-shape reset clears every cell',all(shape(future)==[n_a,2,2]) .and. all(future==0._wp))
  do i=1,6
    call advance(inputs(i,2),1,2,multi(i,2))
    call advance(inputs(i,1),1,1,multi(i,1))
    call advance(inputs(i,3),2,2,multi(i,3))
  enddo
  call check('reversed visitation order exactly invariant',all(multi==separate))
  info%time%deltim_days=0.5_wp
  call initialize(iopt_rout_gamma,2._wp)
  call check('retained support resized for every cell',all(shape(future)==[n_half,2,2]) .and. all(future==0._wp))
  call initialize(iopt_no_routing,2._wp)
  call check('bypass support and zero history',all(shape(future)==[2,2,2]) .and. all(future==0._wp))
  ! Task 2.8c: distinguish reaching the target at the last bin from
  ! exhausting the horizon. Retain the existing 99.9% target, 99% minimum,
  ! 500-day horizon and ceiling-to-whole-bin policy.
  info%space%nx_local=1; info%space%ny_local=1
  call check('lognormal decision round trip',desc_str2int('rout_lognm')==iopt_rout_lognm .and. &
    desc_int2str(iopt_rout_lognm)=='rout_lognm')
  call test_horizon('lognormal daily',2._wp,1._wp,11,iopt_rout_lognm)
  call test_horizon('lognormal six-hourly',2._wp,0.25_wp,41,iopt_rout_lognm)
  call test_horizon('lognormal one bin',0.01_wp,1._wp,1,iopt_rout_lognm)
  call test_horizon('lognormal exhausted',120._wp,1._wp,500,iopt_rout_lognm)
  call test_horizon('lognormal insufficient mass',200._wp,1._wp,0,iopt_rout_lognm)
  call check_invalid_delay('zero',0._wp)
  call check_invalid_delay('negative',-1._wp)
  call check_invalid_delay('NaN',ieee_value(0._wp,ieee_quiet_nan))
  call check_invalid_delay('+Inf',ieee_value(0._wp,ieee_positive_inf))
  call check_invalid_delay('-Inf',ieee_value(0._wp,ieee_negative_inf))
  call test_horizon('one retained bin',0.01_wp,1._wp,1)
  call test_horizon('upper bound daily',5._wp,1._wp,21)
  call test_horizon('upper bound six-hourly',5._wp,0.25_wp,83)
  call test_horizon('target at final bin',121.8_wp,1._wp,500)
  call test_horizon('exhaustion daily',150._wp,1._wp,500)
  call test_horizon('exhaustion six-hourly',150._wp,0.25_wp,2000)
  call test_horizon('exhaustion rounded horizon',150._wp,7._wp,72)
  call test_horizon('just below target at horizon',122._wp,1._wp,500)
  call test_horizon('above minimum at horizon',165._wp,1._wp,500)
  call test_horizon('below minimum at horizon',166._wp,1._wp,0)
  call test_horizon('insufficient mass',200._wp,1._wp,0)
  write(*,'(a,i0,a,i0)') 'Checks: ',checks,', failures: ',failures
  if (failures/=0) error stop 'routing checks failed'

contains
  subroutine check_invalid_delay(label,delay)
    character(*), intent(in) :: label
    real(wp), intent(in) :: delay
    integer(i4b), parameter :: options(2)=[iopt_rout_gamma,iopt_rout_lognm]
    integer :: k

    par%TIMEDELAY=delay
    do k=1,size(options)
      SMODL%iQ_TDH=options(k)
      call QTIMEDELAY(info,par,derived,future,ierr,message)
      call check(desc_int2str(options(k))//' rejects '//label,ierr==100 .and. index(message,'TIMEDELAY')>0)
    end do
    SMODL%iQ_TDH=iopt_no_routing
    call QTIMEDELAY(info,par,derived,future,ierr,message)
    call check('bypass ignores '//label,ierr==0 .and. derived%FRAC_FUTURE(1)==1._wp)
  end subroutine check_invalid_delay

  ! Independent closed form of the regularized gamma CDF for shape 5/2.
  ! This uses the half-integer recurrence, not the production GAMMP.
  real(wp) function gamma_cdf(t,delay) result(p)
    real(wp), intent(in) :: t,delay
    real(wp) :: x
    x=2.5_wp*t/delay
    p=erf(sqrt(x))-2._wp/sqrt(acos(-1._wp))*sqrt(x)*exp(-x)*(1._wp+2._wp*x/3._wp)
  end function gamma_cdf

  subroutine test_horizon(label,delay,dt,expected_bins,option)
    integer(i4b), optional, intent(in) :: option
    character(len=*), intent(in) :: label
    real(wp), intent(in) :: delay,dt
    integer, intent(in) :: expected_bins ! 0 means insufficient mass; reject
    integer :: n,j,nmax
    real(wp) :: cdf,prev,pulse,q,total,first_balance,err
    real(wp), allocatable :: oracle(:)
    info%time%deltim_days=dt
    SMODL%iQ_TDH=iopt_rout_gamma
    if (present(option)) SMODL%iQ_TDH=option
    par%TIMEDELAY=delay
    nmax=ceiling(500._wp/dt)
    allocate(oracle(nmax))
    prev=0._wp
    n=nmax
    do j=1,nmax
      if (SMODL%iQ_TDH==iopt_rout_lognm) then
        ! Standardize relative to the median and evaluate via erf.
        cdf=0.5_wp*(1._wp+erf(log(real(j,wp)*dt*sqrt(1.4_wp)/delay)/sqrt(2._wp*log(1.4_wp))))
      else
        cdf=gamma_cdf(real(j,wp)*dt,delay)
      end if
      oracle(j)=max(0._wp,cdf-prev)
      prev=cdf
      if (cdf>=0.999_wp) then
        n=j
        exit
      end if
    end do

    write(*,'(a,a,a,f10.6,a,i0)') 'Horizon case: ',label,', captured mass = ',cdf,', bins = ',n
    call QTIMEDELAY(info,par,derived,future,ierr,message)
    if (expected_bins==0) then
      call check(label//' oracle below minimum',cdf<0.99_wp)
      call check(label//' reports insufficient mass',ierr==100 .and. &
                 index(message,'not enough bins')>0)
      return
    end if
    call check(label//' oracle support and minimum',n==expected_bins .and. cdf>=0.99_wp)
    call check(label//' initialization succeeds',ierr==0)
    if (ierr/=0) return
    call check(label//' bounded retained bins',derived%NTDH_NEED==expected_bins .and. &
               size(derived%FRAC_FUTURE)==nmax)
    call check(label//' queue shape and cold start',all(shape(future)==[expected_bins,1,1]) .and. &
               all(future==0._wp))
    ! Do not index potentially malformed storage if the checks above failed.
    if (derived%NTDH_NEED/=expected_bins .or. size(derived%FRAC_FUTURE)<n .or. &
        size(future,1)/=expected_bins .or. n/=expected_bins) return
    oracle(:n)=oracle(:n)/sum(oracle(:n))
    call check(label//' normalized nonnegative fractions', &
               all(derived%FRAC_FUTURE(:n)>=0._wp) .and. &
               abs(sum(derived%FRAC_FUTURE(:n))-1._wp)<1.e-12_wp)
    call check(label//' independent normalized kernel', &
               maxval(abs(derived%FRAC_FUTURE(:n)-oracle(:n)))<1.e-10_wp)
    ! A one-unit impulse followed by zeros must reproduce the complete
    ! independent kernel and empty the retained queue. Test the depth
    ! balance both while water may remain in the queue and after draining.
    total=0._wp; err=0._wp
    do j=1,n
      pulse=0._wp
      if (j==1) pulse=1._wp
      call advance(pulse,1,1,q)
      total=total+q
      err=max(err,abs(q-oracle(j)))
      if (j==1) first_balance=dt*(1._wp-total-sum(future))
    end do
    call check(label//' independent impulse response',err<1.e-10_wp)
    call check(label//' mass balance including pending queue',abs(first_balance)<1.e-12_wp)
    call check(label//' full impulse depth and empty queue',abs(dt*(total-1._wp))<1.e-12_wp .and. &
               all(future==0._wp))
    write(*,'(a,es16.8)') 'Maximum impulse/kernel error: ',err
  end subroutine test_horizon

  subroutine advance(input,x,y,output)
    real(wp), intent(in) :: input
    integer, intent(in) :: x,y
    real(wp), intent(out) :: output
    flux%QSURF=input
    call Q_OVERLAND(derived,flux,future(:,x,y),route,ierr,message)
    if (ierr/=0) error stop trim(message)
    if (route%Q_INSTNT/=input) error stop 'instantaneous runoff changed'
    output=route%Q_ROUTED
  end subroutine advance

  subroutine initialize(option,delay)
    integer(i4b), intent(in) :: option
    real(wp), intent(in) :: delay
    SMODL%iQ_TDH=option
    par%TIMEDELAY=delay
    call QTIMEDELAY(info,par,derived,future,ierr,message)
    if (ierr/=0) error stop trim(message)
  end subroutine initialize

  subroutine run_series(label,input,output)
    character(len=*), intent(in) :: label
    real(wp), intent(in) :: input(:)
    real(wp), intent(out) :: output(:)
    real(wp) :: expected(size(input)), balance
    integer :: i,j
    ! An independent direct convolution of the existing kernel probabilities
    ! (not the production rolling-queue implementation).
    expected=0._wp
    do i=1,size(input)
      do j=1,min(i,derived%NTDH_NEED)
        expected(i)=expected(i)+input(i-j+1)*derived%FRAC_FUTURE(j)
      enddo
      flux%QSURF=input(i)
      call Q_OVERLAND(derived,flux,future(:,1,1),route,ierr,message)
      if (ierr/=0) error stop trim(message)
      output(i)=route%Q_ROUTED
      if (route%Q_INSTNT/=input(i)) error stop 'instantaneous runoff changed'
    enddo
    call check(label//' direct convolution',maxval(abs(expected-output))<1.e-11_wp)
    ! The queue stores future rates; convert each term to depth with dt.
    balance=info%time%deltim_days*(sum(input)-sum(output)-sum(future))
    call check(label//' depth balance including final queue',abs(balance)<1.e-10_wp)
  end subroutine run_series

  subroutine check(label,ok)
    character(len=*), intent(in) :: label
    logical, intent(in) :: ok
    checks=checks+1
    if (ok) then
      write(*,'(a)') 'PASS '//label
    else
      failures=failures+1
      write(*,'(a)') 'FAIL '//label
    endif
  end subroutine check
end program routing_reset_unit

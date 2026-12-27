! Direct lifecycle test of the production hillslope-routing routines, Task 2.8a.
program routing_reset_unit
  use nrtype, only: wp, i4b
  use info_types, only: fuse_info
  use multiparam_types, only: PARADJ, PARDVD
  use multi_flux_types, only: FLUXES
  use multiroute_types, only: RUNOFF
  use model_defn, only: SMODL, TDH_MAX
  use model_defnames, only: iopt_rout_gamma, iopt_no_routing
  use QTIMEDELAY_module, only: QTIMEDELAY
  use Q_OVERLAND_module, only: Q_OVERLAND
  implicit none
  type(fuse_info) :: info
  type(PARADJ) :: par
  type(PARDVD) :: derived
  type(FLUXES) :: flux
  type(RUNOFF) :: route
  real(wp), allocatable :: future(:), tail_a(:)
  real(wp), parameter :: input_a(6)=[0._wp,1._wp,2._wp,0._wp,0._wp,45._wp]
  real(wp), parameter :: input_b(6)=[0._wp,0._wp,3._wp,0._wp,0._wp,20._wp]
  real(wp) :: a(6), again(6), b(6), bypass(6)
  integer(i4b) :: ierr
  integer :: checks=0, failures=0
  character(len=256) :: message

  flux%OFLOW_1=0._wp; flux%OFLOW_2=0._wp
  flux%QINTF_1=0._wp; flux%QBASE_2=0._wp
  info%time%deltim_days=1._wp

  call initialize(iopt_rout_gamma,2._wp)
  call check('cold allocation and zero queue',size(future)==TDH_MAX .and. all(future==0._wp))
  call run_series('cold A',input_a,a)
  tail_a=future
  call check('A ends with water in the queue',sum(future)>1._wp)

  ! Repeated same parameter vector uses exactly the same allocated queue.
  call initialize(iopt_rout_gamma,2._wp)
  call check('same-size same-parameter reset',all(future==0._wp))
  call run_series('repeat A',input_a,again)
  call check('repeated A exact output',all(a==again))
  call check('repeated A exact final queue',all(tail_a==future))

  ! Change the kernel while retaining the allocation; then return to A.
  call initialize(iopt_rout_gamma,4._wp)
  call check('same-size changed-parameter reset',all(future==0._wp))
  call run_series('B',input_b,b)
  call check('B ends with water in the queue',sum(future)>1._wp)
  call initialize(iopt_rout_gamma,2._wp)
  call check('B to A whole-queue reset',all(future==0._wp))
  call run_series('A after B',input_a,again)
  call check('A/B/A exact output',all(a==again))
  call check('A/B/A exact final queue',all(tail_a==future))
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
  call check('resized queue starts at zero',size(future)==2*TDH_MAX .and. all(future==0._wp))
  call run_series('half-day A',input_a,again)
  write(*,'(a,i0,a,i0)') 'Checks: ',checks,', failures: ',failures
  if (failures/=0) error stop 'routing history reset checks failed'

contains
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
      call Q_OVERLAND(derived,flux,future,route,ierr,message)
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

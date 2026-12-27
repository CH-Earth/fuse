! Exercise the production driver and context using a synchronous test-only
! optimizer in place of SCEUA. Real SCE/FUNCTN replays are covered by the
! R regression tests. No hydrology or NetCDF setup is needed in this unit.
module sce_context_test_support
  use nrtype, only: wp, msp, i4b
  use info_types, only: fuse_info
  use work_types, only: fuse_work
  use domain_types, only: domain_data
  use sce_callback_context, only: ctx, set_sce_context, clear_sce_context
  use parameter_transform_module, only: TRANS_NONE, TRANS_LOG10, TRANS_LN
  use model_defn, only: FNAME_TEMPRY
  use multiparam, only: PARMETA
  use fuse_globaldata, only: nFUSE_eval
  implicit none
  type(fuse_info), pointer :: expected_info => null()
  type(fuse_work), pointer :: expected_work => null()
  type(domain_data), pointer :: expected_domain => null()
  integer(i4b), allocatable :: expected_codes(:)
  integer :: checks = 0, callbacks = 0, marker = 0, expected_trials = 0
contains
  subroutine check(ok, label)
    logical, intent(in) :: ok
    character(*), intent(in) :: label
    if (.not. ok) then
      write(*,'(a)') 'FAIL: '//label
      error stop 1
    end if
    checks = checks + 1
    write(*,'(a)') 'PASS: '//label
  end subroutine

  subroutine check_clear()
    logical :: opened
    call check(.not. associated(ctx%info), 'info cleared')
    call check(.not. associated(ctx%work), 'work cleared')
    call check(.not. associated(ctx%domain), 'domain cleared')
    call check(.not. allocated(ctx%transform_codes), 'codes deallocated')
    inquire(unit=96, opened=opened)
    call check(.not. opened, 'SCE output unit closed')
  end subroutine

  subroutine prepare(info, work, domain, id, codes, ntrial)
    type(fuse_info), intent(inout) :: info
    type(fuse_work), intent(inout) :: work
    type(domain_data), intent(inout) :: domain
    integer, intent(in) :: id, codes(:), ntrial
    character(len=9), parameter :: names(2) = [character(len=9) :: 'TIMEDELAY', 'BASERTE']
    integer :: j
    marker = id
    expected_codes = codes
    callbacks = 0
    expected_trials = ntrial
    info%config%nParam = size(codes)
    info%config%maxn = ntrial
    info%config%kstop = 5
    info%config%pcento = 0.001_wp
    if (allocated(info%config%listParam)) deallocate(info%config%listParam)
    allocate(info%config%listParam(size(codes)))
    do j = 1, size(codes)
      info%config%listParam(j)%PARNAME = names(j)
    end do
    PARMETA%TIMEDELAY%PARVTN = codes(1)
    if (size(codes) == 2) PARMETA%BASERTE%PARVTN = codes(2)
    info%time%nt_sim = marker
    work%run%n_evaluations = marker
    if (allocated(domain%route_future)) deallocate(domain%route_future)
    allocate(domain%route_future(1,1,1))
    domain%route_future = real(marker,wp)
    write(FNAME_TEMPRY,'(a,i0)') 'sce_context_unit_', id
    nFUSE_eval = -1  ! the driver must reset this before the callback
  end subroutine

  subroutine exercise_callback()
    call check(associated(ctx%info), 'callback info associated')
    call check(associated(ctx%work), 'callback work associated')
    call check(associated(ctx%domain), 'callback domain associated')
    if (associated(expected_info)) then
      call check(associated(ctx%info,expected_info), 'callback same info target')
      call check(associated(ctx%work,expected_work), 'callback same work target')
      call check(associated(ctx%domain,expected_domain), 'callback same domain target')
    end if
    call check(allocated(ctx%transform_codes), 'callback codes allocated')
    call check(size(ctx%transform_codes)==size(expected_codes), 'callback code count')
    call check(all(ctx%transform_codes==expected_codes), 'callback codes exact')
    call check(ctx%info%time%nt_sim==marker+callbacks, 'callback info current')
    call check(ctx%work%run%n_evaluations==marker+callbacks, 'callback work current')
    call check(allocated(ctx%domain%route_future), 'callback domain array allocated')
    call check(ctx%domain%route_future(1,1,1)==real(marker+callbacks,wp), 'callback domain current')
    call check(nFUSE_eval==callbacks, 'callback evaluation counter')
    ctx%info%time%nt_sim = ctx%info%time%nt_sim+1
    ctx%work%run%n_evaluations = ctx%work%run%n_evaluations+1
    ctx%domain%route_future = ctx%domain%route_future+1._wp
    callbacks = callbacks+1
    nFUSE_eval = nFUSE_eval+1
  end subroutine

  subroutine check_result(info,work,domain,ntrial)
    type(fuse_info), intent(in) :: info
    type(fuse_work), intent(in) :: work
    type(domain_data), intent(in) :: domain
    integer, intent(in) :: ntrial
    integer :: unit
    call check(callbacks==ntrial, 'requested callback count')
    call check(info%time%nt_sim==marker+ntrial, 'info mutation returned')
    call check(work%run%n_evaluations==marker+ntrial, 'work mutation returned')
    call check(domain%route_future(1,1,1)==real(marker+ntrial,wp), 'domain mutation returned')
    call check_clear()
    open(newunit=unit,file=trim(FNAME_TEMPRY)//'_sce_output.txt',status='old')
    close(unit,status='delete')
  end subroutine
end module

! Same actual argument types as sce_driver's call; this synchronous test
! double does NOT replace or change the legacy optimizer in fuse.exe.
subroutine SCEUA(a,af,bl,bu,nopt,maxn,kstop,pcento,iseed,ngs,npg,nps,nspl,mings,iniflg,iprint,isce)
  use sce_context_test_support
  implicit none
  integer, intent(in) :: nopt,maxn,kstop,iseed,ngs,npg,nps,nspl,mings,iniflg,iprint,isce
  real(wp), intent(in) :: pcento
  real(msp), intent(inout) :: a(nopt)
  real(msp), intent(out) :: af
  real(msp), intent(in) :: bl(nopt),bu(nopt)
  integer :: i
  logical :: opened
  call check(nopt==size(expected_codes), 'optimizer parameter count')
  call check(maxn==expected_trials, 'optimizer callback budget')
  call check(kstop==5 .and. pcento==0.001_wp, 'optimizer stopping settings passed')
  call check(iseed==1, 'optimizer seed passed')
  call check(ngs==10 .and. npg==2*nopt+1 .and. nps==nopt+1, 'optimizer population settings passed')
  call check(nspl==npg .and. mings==ngs .and. iniflg==1 .and. iprint==1, 'optimizer remaining settings passed')
  call check(all(a>=bl) .and. all(a<=bu), 'transformed initial vector within bounds')
  inquire(unit=isce,opened=opened)
  call check(opened, 'optimizer output unit open')
  do i = 1,maxn
    call exercise_callback()
  end do
  af = 0._msp
end subroutine

program sce_context_unit
  use sce_context_test_support
  use sce_driver_module, only: sce_driver
  implicit none
  type(fuse_info), target :: ia, ib
  type(fuse_work), target :: wa, wb
  type(domain_data), target :: da, db
  ! Match the production top-level caller, which lacks TARGET.
  type(fuse_info) :: ic
  type(fuse_work) :: wc
  type(domain_data) :: dc
  integer :: local_codes(2)
  real(wp), parameter :: a(2)=[2._wp,3._wp], lo(2)=[1._wp,1._wp], hi(2)=[4._wp,5._wp]

  call check_clear()
  ! The setter must own a copy of the transform codes, not alias its input.
  local_codes = [TRANS_LOG10, TRANS_LN]
  call set_sce_context(ia,wa,da,local_codes)
  local_codes = TRANS_NONE
  call check(all(ctx%transform_codes==[TRANS_LOG10,TRANS_LN]), 'setter owns code copy')
  call clear_sce_context()
  call check_clear()

  ! Sequential A/B/A fits in the same process, with different object
  ! identities and different transform-code lengths. No concurrent use.
  call fit(ia,wa,da,10,[TRANS_NONE],1)
  call fit(ib,wb,db,20,[TRANS_LOG10,TRANS_LN],4)
  call check(ia%time%nt_sim==11 .and. wa%run%n_evaluations==11, 'B leaves A unchanged')
  call check(da%route_future(1,1,1)==11._wp, 'B leaves A array unchanged')
  call fit(ia,wa,da,30,[TRANS_LOG10],4)
  call check(ib%time%nt_sim==24 .and. wb%run%n_evaluations==24, 'second A leaves B unchanged')
  call check(db%route_future(1,1,1)==24._wp, 'second A leaves B array unchanged')

  ! Driver owns the target lifetime even for non-TARGET caller objects.
  call prepare(ic,wc,dc,40,[TRANS_LN,TRANS_NONE],4)
  call sce_driver(ic,wc,dc,a,lo,hi)
  call check_result(ic,wc,dc,4)
  call check(ia%time%nt_sim==34 .and. ib%time%nt_sim==24, 'non-TARGET caller leaves A/B unchanged')
  write(*,'(a,i0,a)') 'SCE callback context: ',checks,' checks passed'
contains
  subroutine fit(info,work,domain,id,codes,ntrial)
    type(fuse_info), target, intent(inout) :: info
    type(fuse_work), target, intent(inout) :: work
    type(domain_data), target, intent(inout) :: domain
    integer, intent(in) :: id,codes(:),ntrial
    integer :: n
    call prepare(info,work,domain,id,codes,ntrial)
    expected_info => info
    expected_work => work
    expected_domain => domain
    n = size(codes)
    call sce_driver(info,work,domain,a(:n),lo(:n),hi(:n))
    nullify(expected_info,expected_work,expected_domain)
    call check_result(info,work,domain,ntrial)
  end subroutine
end program

! RT4 native probe. The R driver supplies the runoff sequence
! and perturbations. Never choose a horizon or differentiate switches here.
program routing_audit
  use nrtype, only: wp,i4b
  use info_types, only: fuse_info
  use multiparam_types, only: PARADJ,PARDVD
  use multi_flux_types, only: FLUXES
  use multiroute_types, only: RUNOFF
  use model_defn, only: SMODL
  use model_defnames, only: desc_str2int,iopt_rout_gamma,iopt_rout_lognm
  use QTIMEDELAY_module, only: QTIMEDELAY
  use Q_OVERLAND_module, only: Q_OVERLAND
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  type(fuse_info) :: info
  type(PARADJ) :: par
  type(PARDVD) :: derived
  type(FLUXES) :: flux
  type(RUNOFF) :: route
  real(wp), allocatable :: future(:,:,:),input(:),output(:)
  real(wp) :: upper
  integer :: src,dest,i,j,nt,ncases
  integer(i4b) :: ierr,n
  character(256) :: message
  character(10) :: choice

  open(newunit=src,file='probes.txt',status='old',action='read')
  read(src,*) choice, info%time%deltim_days,nt,ncases
  SMODL%iQ_TDH=desc_str2int(choice)
  if (.not.any(SMODL%iQ_TDH==[iopt_rout_gamma,iopt_rout_lognm])) error stop 'unknown route'
  if (nt<1 .or. ncases<1) error stop 'empty RT4 input'
  allocate(input(nt),output(nt))
  read(src,*) input
  upper = 5._wp
  if (command_argument_count()==1) then
    call get_command_argument(1,message)
    read(message,*) upper
    info%config%physics_mode = "differentiable"
  end if
  open(newunit=dest,file='native.bin',status='new',access='stream',form='unformatted')
  info%space%nx_local=1
  info%space%ny_local=1
  flux%OFLOW_1=0; flux%OFLOW_2=0; flux%QINTF_1=0; flux%QBASE_2=0
  do i=1,ncases
    read(src,*) par%TIMEDELAY
    call QTIMEDELAY(info,par,derived,future,ierr,message,upper)
    if (ierr/=0) then
      print *,choice,par%TIMEDELAY,trim(message)
      error stop 'RT4 initialization'
    end if
    n=derived%NTDH_NEED
    if (n<1 .or. size(future,1)/=n .or. any(future/=0)) error stop 'bad cold start'
    do j=1,nt
      flux%QSURF=input(j)
      call Q_OVERLAND(derived,flux,future(:,1,1),route,ierr,message)
      if (ierr/=0) error stop 'RT4 routing'
      output(j)=route%Q_ROUTED
    end do
    ! With zero subsequent input the pending queue is the remaining response.
    if (future(n,1,1)/=0 .or. .not.all(ieee_is_finite(future))) error stop 'bad tail'
    write(dest) n,derived%FRAC_FUTURE(:n),output,future(:n-1,1,1)
  end do
  close(src)
  close(dest)
end program

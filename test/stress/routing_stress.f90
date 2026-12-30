! RT1: evaluate four independent runoff sequences in four land units.
! Grid and stimuli are supplied by R. Return the complete causal response,
! including the delayed tail, in native double precision.
program routing_stress
  use nrtype, only: wp, i4b
  use info_types, only: fuse_info
  use multiparam_types, only: PARADJ, PARDVD
  use multi_flux_types, only: FLUXES
  use multiroute_types, only: RUNOFF
  use model_defn, only: SMODL
  use model_defnames, only: desc_str2int, iopt_rout_gamma, iopt_rout_lognm
  use QTIMEDELAY_module, only: QTIMEDELAY
  use Q_OVERLAND_module, only: Q_OVERLAND
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  type(fuse_info) :: info
  type(PARADJ) :: par
  type(PARDVD) :: derived
  type(FLUXES) :: flux
  type(RUNOFF) :: route
  integer, parameter :: nt=64, cells=4
  real(wp), allocatable :: future(:,:,:), first(:,:), weights(:)
  real(wp) :: input(nt,cells), dt, residual, worst, total(cells)
  integer :: cases, results, ios, pass, j, k, c, n, expected
  integer(i4b) :: ierr
  character(256) :: message
  character(10) :: choice

  open(newunit=cases,file='cases.txt',status='old',action='read')
  read(cases,*) input
  open(newunit=results,file='responses.bin',access='stream',form='unformatted',status='new')
  info%space%nx_local=cells
  info%space%ny_local=1
  flux%OFLOW_1=0; flux%OFLOW_2=0; flux%QINTF_1=0; flux%QBASE_2=0
  do
    read(cases,*,iostat=ios) choice,par%TIMEDELAY,dt,expected
    if (is_iostat_end(ios)) exit
    if (ios/=0) error stop 'bad RT1 case'
    SMODL%iQ_TDH=desc_str2int(choice)
    if (.not.any(SMODL%iQ_TDH==[iopt_rout_gamma,iopt_rout_lognm])) error stop 'bad distribution'
    info%time%deltim_days=dt
    worst=0
    do pass=1,2
      call QTIMEDELAY(info,par,derived,future,ierr,message)
      if (expected==0) then
        if (ierr/=100 .or. index(message,'not enough bins')==0) error stop 'expected horizon failure'
        write(results) 0_i4b
        exit
      end if
      if (ierr/=0 .or. derived%NTDH_NEED/=expected) then
        print *,choice,par%TIMEDELAY,dt,expected,derived%NTDH_NEED,trim(message)
        error stop 'wrong support'
      end if
      n=derived%NTDH_NEED
      if (any(shape(future)/=[n,cells,1]) .or. any(future/=0)) error stop 'queue reset'
      if (pass==1) then
        weights=derived%FRAC_FUTURE(:n)
        allocate(first(nt+n-1,cells))
      else if (any(weights/=derived%FRAC_FUTURE(:n))) then
        error stop 'kernel changed on reset'
      end if
      total=0
      do j=1,nt
        do k=1,cells
          c=merge(k,cells+1-k,pass==1)
          flux%QSURF=input(j,c)
          call Q_OVERLAND(derived,flux,future(:,c,1),route,ierr,message)
          if (ierr/=0 .or. .not.ieee_is_finite(route%Q_ROUTED)) error stop 'invalid outlet'
          total(c)=total(c)+input(j,c)-route%Q_ROUTED
          residual=dt*abs(total(c)-sum(future(:,c,1)))
          if (.not.ieee_is_finite(residual)) error stop 'invalid queue'
          worst=max(worst,residual)
          if (pass==1) then
            first(j,c)=route%Q_ROUTED
          else if (first(j,c)/=route%Q_ROUTED) then
            error stop 'order-dependent output'
          end if
        end do
      end do
      ! Keep the nonempty tail in memory until the next reset.
      if (pass==1) then
        first(nt+1:,:)=future(:n-1,:,1)
      else
        if (any(first(nt+1:,:)/=future(:n-1,:,1))) error stop 'order-dependent tail'
        if (any(future(n,:,1)/=0)) error stop 'unexpected final bin'
        write(results) int(n,i4b),weights,first,worst
        deallocate(first)
      end if
    end do
  end do
  close(results)
  close(cases)
end program

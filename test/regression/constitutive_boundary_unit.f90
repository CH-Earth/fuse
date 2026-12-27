! WB3b.2b: evaluate production soil constitutive functions and tendencies
! at admissible states, without calling any numerical integration method.
! Preserve original characterization and require differentiable admissibility.
program constitutive_boundary_unit
  use smoothers, only: power_eps, smooth_power, evap_eps, smooth_fraction
  use nrtype
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use model_defn, only: SMODL, CSTATE, NSTATE
  use model_defnames
  use model_numerix, only: SOLUTION_METHOD, IMPLICIT_EULER, NUM_FUNCS
  use multiparam, only: MPARAM, DPARAM
  use multistate, only: TSTATE, DY_DT
  use multiforce, only: MFORCE
  use multi_flux, only: M_FLUX
  use multi_flux_types, only: FLUXES
  use work_types, only: fuse_work
  use assign_stt_module, only: ASSIGN_STT
  use xtry_2_str_module, only: XTRY_2_STR
  use str_2_xtry_module, only: STR_2_XTRY
  use mod_derivs_diff_module, only: MOD_DERIVS_DIFF
  use evap_upper_diff_module, only: EVAP_UPPER_DIFF
  use qsatexcess_diff_module, only: QSATEXCESS_DIFF
  use qpercolate_diff_module, only: QPERCOLATE_DIFF
  use q_baseflow_diff_module, only: Q_BASEFLOW_DIFF
  implicit none

  real(wp), parameter :: tol=1.e-10_wp, derivative_tol=1.e-7_wp
  real(wp), parameter :: legacy_leak=1._wp/(1._wp+exp(5._wp))
  real(wp), parameter :: levels(5)=[0._wp,1.e-10_wp,.5_wp,1._wp-1.e-10_wp,1._wp]
  integer, parameter :: uppers(3)=[iopt_onestate_1,iopt_tension1_1,iopt_tension2_1]
  integer, parameter :: lowers(4)=[iopt_tens2pll_2,iopt_fixedsiz_2,iopt_unlimfrc_2,iopt_unlimpow_2]
  integer, parameter :: runoff(3)=[iopt_arno_x_vic,iopt_prms_varnt,iopt_tmdl_param]
  integer, parameter :: perc(3)=[iopt_perc_f2sat,iopt_perc_w2sat,iopt_perc_lower]
  real(wp), parameter :: arno_exponents(5)=[.001_wp,.25_wp,1._wp,2.127_wp,3._wp]
  real(wp), parameter :: upper_levels(8)=[levels,.25_wp-1.e-10_wp,.25_wp,.25_wp+1.e-10_wp]
  ! Fully initialize work fluxes, including inactive components. Only active
  ! fluxes are checked below; inactive components are never counted twice.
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
  logical :: strict
  character(len=64) :: arg
  character(len=256) :: context
  integer :: i,j,k,l,m,n,original_cases=0,diff_cases=0
  integer :: combinations=0,capacity_leaks=0,diff_area_defects=0,diff_capacity_defects=0,derivative_defects=0
  integer :: violations=0, exponent_checks=0, evap_checks=0
  integer :: leaked_faces(9)=0
  type(fuse_work) :: work

  strict=.false.
  if(command_argument_count()>1) error stop 'Usage: constitutive_boundary_unit [--require-admissibility]'
  if(command_argument_count()==1) then
    call get_command_argument(1,arg)
    if(trim(arg)/='--require-admissibility') error stop 'Unknown argument'
    strict=.true.
  endif

  context='SAC compatibility'
  call require(sac_percolation_compatible(iopt_tens2pll_2),'parallel groundwater')
  call require(sac_percolation_compatible(iopt_fixedsiz_2),'finite single groundwater')
  call require(.not.sac_percolation_compatible(iopt_unlimfrc_2),'unlimited linear groundwater')
  call require(.not.sac_percolation_compatible(iopt_unlimpow_2),'unlimited power groundwater')
  call require(.not.sac_percolation_compatible(iopt_topmdexp_2),'dormant exponential groundwater')
  call require(.not.sac_percolation_compatible(-999),'unknown groundwater')
  print *, 'PASS: SAC compatibility'

  ! Unequal capacities and splits, positive rates within sample parameter
  ! ranges. The wet forcing deliberately stresses capacity under low losses.
  MPARAM%MAXWATR_1=200._wp
  MPARAM%MAXWATR_2=400._wp
  MPARAM%FRACTEN=.25_wp
  MPARAM%FRCHZNE=.4_wp
  MPARAM%FPRIMQB=.35_wp
  MPARAM%PERCFRAC=.4_wp
  MPARAM%RTFRAC1=.3_wp
  MPARAM%PERCRTE=200._wp
  MPARAM%PERCEXP=1.5_wp
  MPARAM%SACPMLT=20._wp
  MPARAM%SACPEXP=1.5_wp
  MPARAM%IFLWRTE=.01_wp
  MPARAM%QBRATE_2A=.001_wp
  MPARAM%QBRATE_2B=.002_wp
  MPARAM%QB_PRMS=.001_wp
  MPARAM%QB_POWR=2._wp
  MPARAM%BASERTE=.001_wp
  MPARAM%AXV_BEXP=.25_wp
  MPARAM%SAREAMAX=.5_wp
  MPARAM%LOGLAMB=6._wp
  MPARAM%TISHAPE=3._wp
  call BUCKETSIZE()
  call MEAN_TIPOW()
  DPARAM%RTFRAC2=1._wp-MPARAM%RTFRAC1
  SOLUTION_METHOD=IMPLICIT_EULER ! selects the original continuous flux graph
  NUM_FUNCS=0

  ! All selectable soil-law combinations except the existing structural
  ! exclusions and the newly rejected SAC/unlimited combination.
  do i=1,size(uppers)
    SMODL%iARCH1=uppers(i)
    do j=1,size(lowers)
      SMODL%iARCH2=lowers(j)
      if(SMODL%iARCH1==iopt_tension2_1.and.SMODL%iARCH2==iopt_tens2pll_2) cycle
      call ASSIGN_STT()
      call QBSATURATN()
      do k=1,size(runoff)
        SMODL%iQSURF=runoff(k)
        do l=1,size(perc)
          SMODL%iQPERC=perc(l)
          if(SMODL%iARCH1/=iopt_onestate_1.and.SMODL%iQPERC==iopt_perc_w2sat) cycle
          if(SMODL%iQPERC==iopt_perc_lower.and..not.sac_percolation_compatible(SMODL%iARCH2)) cycle
          do m=iopt_sequential,iopt_rootweight
            SMODL%iESOIL=m
            do n=iopt_intflwnone,iopt_intflwsome
              SMODL%iQINTF=n
              combinations=combinations+1
              call original_grid()
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo
  print *, 'Original combinations=',combinations,' evaluations=',original_cases
  print *, 'Original capacity violations=',capacity_leaks,' by state ID 9001-9009=',leaked_faces

  ! Current differentiable allowlist. Exercise fractional ARNO powers,
  ! two drainage exponents and legal groundwater above its reference scale.
  SMODL%iARCH1=iopt_onestate_1
  SMODL%iARCH2=iopt_unlimpow_2
  SMODL%iQSURF=iopt_arno_x_vic
  SMODL%iQPERC=iopt_perc_w2sat
  SMODL%iESOIL=iopt_sequential
  SMODL%iQINTF=iopt_intflwnone
  call ASSIGN_STT()
  allocate(work%adj%df_dS(NSTATE))
  MPARAM%PERCRTE=.1_wp
  do i=1,size(arno_exponents)
    MPARAM%AXV_BEXP=arno_exponents(i)
    do j=1,2
      MPARAM%PERCEXP=real(j,wp)
      MPARAM%QB_POWR=real(j,wp)
      call MEAN_TIPOW()
      call QBSATURATN()
      work%par%param_adjust=MPARAM
      work%par%param_derive=DPARAM
      do k=1,size(upper_levels)
        do l=1,size(levels)+1
          call diff_case(upper_levels(k),ground_level(l),0._wp,4._wp)
          call diff_case(upper_levels(k),ground_level(l),10._wp,0._wp)
          call diff_case(upper_levels(k),ground_level(l),10._wp,4._wp)
        enddo
      enddo
      call diff_derivative_at_zero()
      call diff_exponent_partials()
    enddo
  enddo
  print *, 'PASS: direct differentiable flux exponent partials, checks=',exponent_checks
  call diff_evap_partials()
  print *, 'PASS: differentiable evaporation storage, capacity, tension fraction and PET partials, checks=',evap_checks
  print *, 'Differentiable evaluations=',diff_cases,' area defects=',diff_area_defects, &
    ' capacity defects=',diff_capacity_defects,' derivative defects=',derivative_defects

  if(strict) then
    if(violations/=0) then
      print *, 'FAIL: physical admissibility violations=',violations
      error stop 1
    endif
    print *, 'PASS: physical admissibility'
  else
    context='characterization coverage'
    call require(all(leaked_faces>0),'must demonstrate original overflow defect at every finite state type')
    call require(diff_area_defects==0,'differentiable area bounds')
    call require(diff_capacity_defects==0,'differentiable capacity bounds')
    call require(derivative_defects==0,'differentiable dry Jacobian consistency')
    print *, 'PASS: WB3b.2b boundary characterization'
  endif

contains
  subroutine require(ok,label)
    logical, intent(in) :: ok
    character(*), intent(in) :: label
    if(.not.ok) then
      print *, 'FAIL: ',trim(label),' context=',trim(context)
      error stop 1
    endif
  end subroutine

  subroutine near(a,b,label)
    real(wp), intent(in) :: a,b
    character(*), intent(in) :: label
    call require(ieee_is_finite(a).and.ieee_is_finite(b),label//' finite')
    if(abs(a-b)>tol*max(1._wp,abs(a),abs(b))) then
      print *, 'actual=',a,' expected=',b
      call require(.false.,label)
    endif
  end subroutine

  subroutine report_violation(label)
    character(*), intent(in) :: label
    violations=violations+1
    if(violations<=12) print *, 'VIOLATION: ',trim(label),' context=',trim(context)
  end subroutine

  function state_label(id) result(label)
    integer, intent(in) :: id
    character(len=32) :: label
    ! The legacy name helper omits TENS1A; retain the integer for every state.
    write(label,'(a,1x,i0)') trim(desc_int2str(id)),id
  end function

  logical function unlimited()
    unlimited=SMODL%iARCH2==iopt_unlimfrc_2.or.SMODL%iARCH2==iopt_unlimpow_2
  end function

  real(wp) function ground_level(index)
    integer, intent(in) :: index
    if(index<=size(levels)) then
      ground_level=levels(index)
    else
      ground_level=1.2_wp
    endif
  end function

  subroutine capacity_vector(cap,finite)
    real(wp), intent(out) :: cap(:)
    logical, intent(out) :: finite(:)
    integer :: a
    finite=.true.
    do a=1,NSTATE
      select case(CSTATE(a)%iSNAME)
      case(iopt_WATR_1); cap(a)=MPARAM%MAXWATR_1
      case(iopt_TENS_1); cap(a)=DPARAM%MAXTENS_1
      case(iopt_TENS1A); cap(a)=DPARAM%MAXTENS_1A
      case(iopt_TENS1B); cap(a)=DPARAM%MAXTENS_1B
      case(iopt_FREE_1); cap(a)=DPARAM%MAXFREE_1
      case(iopt_TENS_2); cap(a)=DPARAM%MAXTENS_2
      case(iopt_FREE2A); cap(a)=DPARAM%MAXFREE_2A
      case(iopt_FREE2B); cap(a)=DPARAM%MAXFREE_2B
      case(iopt_WATR_2)
        cap(a)=MPARAM%MAXWATR_2
        finite(a)=.not.unlimited()
      case default
        error stop 'Unexpected active state'
      end select
    enddo
  end subroutine

  subroutine original_grid()
    real(wp) :: cap(NSTATE),fraction(NSTATE),x(NSTATE)
    logical :: finite(NSTATE)
    integer :: mask,a,b,c
    call capacity_vector(cap,finite)
    ! Every corner of the admissible storage box (C2 is just a scale
    ! for unlimited groundwater).
    do mask=0,2**NSTATE-1
      do a=1,NSTATE
        fraction(a)=merge(1._wp,0._wp,btest(mask,a-1))
      enddo
      call original_forcings(fraction*cap,cap,finite)
    enddo
    ! Vary each state independently at dry/near-dry/interior/near-full/full,
    ! setting every other coordinate to dry, half full or full.
    do a=1,NSTATE
      do b=0,2
        do c=1,size(levels)
          fraction=.5_wp*real(b,wp)
          fraction(a)=levels(c)
          x=fraction*cap
          call original_forcings(x,cap,finite)
        enddo
      enddo
    enddo
    ! The field-capacity split in a single upper store is an interior
    ! threshold. Test just below, at and just above it for each lower level.
    if(SMODL%iARCH1==iopt_onestate_1) then
      do b=0,2
        do c=-1,1
          x=.5_wp*real(b,wp)*cap
          x(1)=DPARAM%MAXTENS_1+real(c,wp)*1.e-10_wp*cap(1)
          call original_forcings(x,cap,finite)
        enddo
      enddo
    endif
    if(unlimited()) then
      x=.5_wp*cap
      x(NSTATE)=1.2_wp*cap(NSTATE)
      call original_forcings(x,cap,finite)
    endif
  end subroutine

  subroutine original_forcings(x,cap,finite)
    real(wp), intent(in) :: x(:),cap(:)
    logical, intent(in) :: finite(:)
    call original_case(x,cap,finite,0._wp,4._wp)
    call original_case(x,cap,finite,1000._wp,0._wp)
    call original_case(x,cap,finite,20._wp,4._wp)
  end subroutine

  subroutine check_common(q,p,pet,g,nupper)
    type(FLUXES), intent(in) :: q
    real(wp), intent(in) :: p,pet,g(:)
    integer, intent(in) :: nupper
    real(wp) :: rates(9)
    rates=[q%EVAP_1,q%EVAP_2,q%RCHR2EXCS,q%TENS2FREE_1,q%TENS2FREE_2, &
           q%QPERC_12,q%QINTF_1,q%QBASE_2,q%OFLOW_1]
    call require(all(ieee_is_finite(rates)).and.ieee_is_finite(q%OFLOW_2),'finite soil rates')
    call require(minval(rates)>=-tol.and.q%OFLOW_2>=-tol,'nonnegative soil rates')
    call require(ieee_is_finite(q%SATAREA).and.ieee_is_finite(q%QSURF),'finite area and surface runoff')
    call require(all(ieee_is_finite(g)),'finite state tendencies')
    call require(q%EVAP_1+q%EVAP_2<=pet+tol,'soil ET within PET')
    call near(q%QSURF,p*q%SATAREA,'surface runoff accounting')
    call near(sum(g(:nupper)),p-q%QSURF-q%EVAP_1-q%QPERC_12-q%QINTF_1-q%OFLOW_1,'upper balance')
    call near(sum(g(nupper+1:)),q%QPERC_12-q%EVAP_2-q%QBASE_2-q%OFLOW_2,'lower balance')
  end subroutine

  subroutine original_case(x,cap,finite,p,pet)
    real(wp), intent(in) :: x(:),cap(:),p,pet
    logical, intent(in) :: finite(:)
    real(wp) :: g(NSTATE),incoming,withdrawal,transfer,expected,donor,eta
    integer :: a,s,nupper
    write(context,'(a,6(1x,i0),a,es11.3,a,es11.3,a,*(1x,es11.3))') 'original',SMODL%iARCH1,SMODL%iARCH2, &
      SMODL%iQSURF,SMODL%iQPERC,SMODL%iESOIL,SMODL%iQINTF,' P=',p,' PET=',pet,' storage/scale=',x/cap
    original_cases=original_cases+1
    call XTRY_2_STR(x,TSTATE)
    M_FLUX=zero_flux
    M_FLUX%EFF_PPT=p
    MFORCE%PET=pet
    call MOD_DERIVS()
    call STR_2_XTRY(DY_DT,g)
    nupper=NSTATE-merge(3,1,SMODL%iARCH2==iopt_tens2pll_2)
    call check_common(M_FLUX,p,pet,g,nupper)
    call require(M_FLUX%SATAREA>=-tol.and.M_FLUX%SATAREA<=1._wp+tol,'original area in [0,1]')
    call require(M_FLUX%QSURF>=-tol.and.M_FLUX%QSURF<=p+tol,'original runoff in [0,P]')
    if(TSTATE%FREE_1==0._wp) then
      call near(M_FLUX%QINTF_1,0._wp,'interflow without free water')
      if(SMODL%iQPERC/=iopt_perc_w2sat) call near(M_FLUX%QPERC_12,0._wp,'percolation without free water')
    endif
    if(unlimited()) call near(M_FLUX%OFLOW_2,0._wp,'original unlimited groundwater overflow')
    if(SMODL%iQSURF==iopt_arno_x_vic) then
      if(TSTATE%WATR_1==0._wp) call near(M_FLUX%SATAREA,0._wp,'original ARNO dry')
      if(TSTATE%WATR_1==MPARAM%MAXWATR_1) call near(M_FLUX%SATAREA,1._wp,'original ARNO full')
    endif
    ! Explicit SAC equation at the physical lower-zone endpoints.
    if(SMODL%iQPERC==iopt_perc_lower) then
      donor=TSTATE%FREE_1/DPARAM%MAXFREE_1
      if(TSTATE%WATR_2==0._wp) call near(M_FLUX%QPERC_12, &
        DPARAM%QBSAT*(1._wp+MPARAM%SACPMLT)*donor,'SAC dry demand')
      if(abs(TSTATE%WATR_2-MPARAM%MAXWATR_2)<=tol) call near(M_FLUX%QPERC_12, &
        DPARAM%QBSAT*donor,'SAC saturated demand')
    endif
    associate(q=>M_FLUX)
      if(SMODL%iARCH1==iopt_tension2_1) then
        call near(q%EVAP_1,q%EVAP_1A+q%EVAP_1B,'split ET total')
      endif
      if(SMODL%iARCH2==iopt_tens2pll_2) then
        call near(q%QBASE_2,q%QBASE_2A+q%QBASE_2B,'parallel baseflow total')
        call near(q%OFLOW_2,q%OFLOW_2A+q%OFLOW_2B,'parallel overflow total')
      endif
      eta=MPARAM%PERCFRAC
      do a=1,NSTATE
        s=CSTATE(a)%iSNAME
        select case(s)
        case(iopt_WATR_1)
          incoming=p-q%QSURF; transfer=q%OFLOW_1; withdrawal=q%EVAP_1+q%QPERC_12+q%QINTF_1
        case(iopt_TENS_1)
          incoming=p-q%QSURF; transfer=q%TENS2FREE_1; withdrawal=q%EVAP_1
        case(iopt_TENS1A)
          incoming=p-q%QSURF; transfer=q%RCHR2EXCS; withdrawal=q%EVAP_1A
        case(iopt_TENS1B)
          incoming=q%RCHR2EXCS; transfer=q%TENS2FREE_1; withdrawal=q%EVAP_1B
        case(iopt_FREE_1)
          incoming=q%TENS2FREE_1; transfer=q%OFLOW_1; withdrawal=q%QPERC_12+q%QINTF_1
        case(iopt_TENS_2)
          incoming=(1._wp-eta)*q%QPERC_12; transfer=q%TENS2FREE_2; withdrawal=q%EVAP_2
        case(iopt_FREE2A)
          incoming=(eta*q%QPERC_12+q%TENS2FREE_2)/2._wp; transfer=q%OFLOW_2A; withdrawal=q%QBASE_2A
        case(iopt_FREE2B)
          incoming=(eta*q%QPERC_12+q%TENS2FREE_2)/2._wp; transfer=q%OFLOW_2B; withdrawal=q%QBASE_2B
        case(iopt_WATR_2)
          incoming=q%QPERC_12; transfer=q%OFLOW_2; withdrawal=q%EVAP_2+q%QBASE_2
        case default
          error stop 'Unknown state in original balance'
        end select
        call require(ieee_is_finite(incoming).and.ieee_is_finite(transfer).and. &
          ieee_is_finite(withdrawal),'finite individual fluxes')
        call require(incoming>=-tol.and.transfer>=-tol.and.withdrawal>=-tol,'nonnegative individual fluxes')
        call require(transfer<=incoming+tol,'overflow or transfer cannot exceed inflow')
        call near(g(a),incoming-transfer-withdrawal,'individual store balance')
        if(x(a)==0._wp) then
          call near(withdrawal,0._wp,'empty donor withdrawal')
          call require(g(a)>=-tol,'dry face tendency')
        endif
        if(finite(a).and.x(a)==cap(a)) then
          if(.not.strict) then
            expected=incoming*legacy_leak-withdrawal
            call near(g(a),expected,'legacy full-face tendency')
          endif
          if(g(a)>tol) then
            capacity_leaks=capacity_leaks+1
            leaked_faces(s-iopt_TENS1A+1)=leaked_faces(s-iopt_TENS1A+1)+1
            if(strict) call report_violation('outward original capacity tendency, state '// &
              trim(state_label(s)))
          endif
        endif
      enddo
    end associate
  end subroutine

  subroutine diff_case(fu,fw,p,pet)
    real(wp), intent(in) :: fu,fw,p,pet
    real(wp) :: x(2),g(2),jac(2,2),z,a,dx,ref
    write(context,'(a,f8.3,a,f4.1,4(a,es11.3))') 'diff b=',MPARAM%AXV_BEXP, &
      ' exponent=',MPARAM%PERCEXP,' U/C=',fu,' W/C=',fw,' P=',p,' PET=',pet
    diff_cases=diff_cases+1
    x=[fu*MPARAM%MAXWATR_1,fw*MPARAM%MAXWATR_2]
    call XTRY_2_STR(x,work%step%state1)
    work%step%flux=zero_flux
    work%step%flux%EFF_PPT=p
    work%step%force%PET=pet
    work%adj%df_dS=zero_flux
    call MOD_DERIVS_DIFF(work,g,jac)
    call require(all(ieee_is_finite(jac)),'finite differentiable state Jacobian')
    call check_common(work%step%flux,p,pet,g,1)
    associate(q=>work%step%flux)
      a=q%SATAREA
      if(fu==1._wp.and.fw==0._wp.and.p==10._wp.and.pet==0._wp.and. &
         MPARAM%AXV_BEXP==.25_wp.and.MPARAM%PERCEXP==1._wp) then
        print *, 'ARNO full example: area=',a,' upper tendency mm/day=',g(1)
      endif
      ! Use the actual stored depths. At small b the full-face slope is steep.
      z=1._wp-x(1)/MPARAM%MAXWATR_1
      call reference_power(z,MPARAM%AXV_BEXP,ref,dx)
      call near(a,1._wp-ref,'ARNO area')
      call near(work%adj%df_dS(1)%SATAREA,dx/MPARAM%MAXWATR_1,'ARNO state derivative')
      call reference_fraction(x(1)/DPARAM%MAXTENS_1,ref,dx)
      call near(q%EVAP_1,pet*ref,'upper evaporation value')
      call near(work%adj%df_dS(1)%EVAP_1,pet*dx/DPARAM%MAXTENS_1,'upper evaporation state derivative')
      call near(q%EVAP_2,0._wp,'unlimited groundwater has no evaporation')
      call reference_power(fu,MPARAM%PERCEXP,ref,dx)
      call near(q%QPERC_12,MPARAM%PERCRTE*ref,'total-water percolation')
      call near(jac(2,1),MPARAM%PERCRTE*dx/MPARAM%MAXWATR_1,'percolation state derivative')
      call reference_power(fw,MPARAM%QB_POWR,ref,dx)
      call near(q%QBASE_2,DPARAM%QBSAT*ref,'unlimited baseflow')
      call near(jac(2,2),-DPARAM%QBSAT*dx/MPARAM%MAXWATR_2,'baseflow state derivative')
      if(a< -tol.or.a>1._wp+tol.or.q%QSURF< -tol.or.q%QSURF>p+tol.or. &
         (fu==0._wp.and.abs(a)>tol).or. &
         (fu==1._wp.and.abs(a-1._wp)>tol)) then
        diff_area_defects=diff_area_defects+1
        if(strict) call report_violation('differentiable ARNO area or endpoint')
      endif
      if(fu==0._wp) then
        call near(q%EVAP_1+q%QPERC_12+q%QINTF_1,0._wp,'differentiable dry upper withdrawal')
        call require(g(1)>=-tol,'differentiable dry upper tendency')
      endif
      if(fw==0._wp) then
        call near(q%QBASE_2,0._wp,'differentiable dry baseflow')
        call require(g(2)>=-tol,'differentiable dry lower tendency')
      endif
      call near(q%OFLOW_2,0._wp,'unlimited reservoir has no overflow')
      if(fu==1._wp.and.g(1)>tol) then
        diff_capacity_defects=diff_capacity_defects+1
        if(strict) call report_violation('outward differentiable upper capacity tendency')
      endif
    end associate
  end subroutine

  subroutine reference_power(x,p,value,slope)
    real(wp), intent(in) :: x,p
    real(wp), intent(out) :: value,slope
    real(wp) :: tau,l,l1,scale,logistic
    ! Independent scaled softplus reference.
    tau=power_eps/log(2._wp)
    l=x/tau+log(1._wp+exp(-x/tau))
    l1=1._wp/tau+log(1._wp+exp(-1._wp/tau))
    scale=(l/l1)**(p-1._wp)
    logistic=1._wp/(1._wp+exp(-x/tau))
    value=x*scale
    slope=scale*(1._wp+(p-1._wp)*(x/tau)*logistic/l)
  end subroutine

  subroutine diff_exponent_partials()
    ! Direct partials at fixed state, capacities, rates and QBSAT.
    ! These test production fluxes; the total QB_POWR derivative also
    ! requires the derived QBSAT sensitivity in a future tangent stage.
    real(wp), parameter :: h=1.e-5_wp
    real(wp), parameter :: sample_u(*)=[0._wp,power_eps/100._wp,power_eps,.5_wp,1._wp-power_eps,1._wp]
    real(wp), parameter :: sample_w(*)=[0._wp,power_eps/100._wp,power_eps,.5_wp,1._wp,1.2_wp]
    real(wp) :: x(2),fu,fw,v,dx,dp,qplus,qminus,base
    integer :: i
    associate(pa=>work%par%param_adjust,pd=>work%par%param_derive,q=>work%step%flux)
      work%step%force%PET=0._wp
      do i=1,size(sample_u)
        x=[sample_u(i)*pa%MAXWATR_1,sample_w(i)*pa%MAXWATR_2]
        fu=x(1)/pa%MAXWATR_1
        fw=x(2)/pa%MAXWATR_2
        call XTRY_2_STR(x,work%step%state1)
        work%step%flux=zero_flux
        work%step%flux%EFF_PPT=10._wp

        write(context,'(a,3(a,es12.4))') 'ARNO exponent FD',' b=',pa%AXV_BEXP,' U/C=',fu,' W/C=',fw
        base=pa%AXV_BEXP
        call smooth_power(1._wp-fu,base,power_eps,v,dx,dp)
        pa%AXV_BEXP=base+h
        call QSATEXCESS_DIFF(work)
        qplus=q%SATAREA
        pa%AXV_BEXP=base-h
        call QSATEXCESS_DIFF(work)
        qminus=q%SATAREA
        pa%AXV_BEXP=base
        call check_exponent(-dp,(qplus-qminus)/(2._wp*h))

        context='percolation exponent FD'
        base=pa%PERCEXP
        call smooth_power(fu,base,power_eps,v,dx,dp)
        pa%PERCEXP=base+h
        call QPERCOLATE_DIFF(work)
        qplus=q%QPERC_12/pa%PERCRTE
        pa%PERCEXP=base-h
        call QPERCOLATE_DIFF(work)
        qminus=q%QPERC_12/pa%PERCRTE
        pa%PERCEXP=base
        call check_exponent(dp,(qplus-qminus)/(2._wp*h))

        context='baseflow exponent FD at fixed QBSAT'
        base=pa%QB_POWR
        call smooth_power(fw,base,power_eps,v,dx,dp)
        pa%QB_POWR=base+h
        call Q_BASEFLOW_DIFF(work)
        qplus=q%QBASE_2/pd%QBSAT
        pa%QB_POWR=base-h
        call Q_BASEFLOW_DIFF(work)
        qminus=q%QBASE_2/pd%QBSAT
        pa%QB_POWR=base
        call check_exponent(dp,(qplus-qminus)/(2._wp*h))
      enddo
    end associate
  end subroutine diff_exponent_partials

  subroutine check_exponent(analytic,fd)
    real(wp), intent(in) :: analytic,fd
    call require(all(ieee_is_finite([analytic,fd])),'finite exponent partial')
    ! A small absolute allowance is needed for ARNO near area=1.
    if(abs(analytic-fd)>1.e-10_wp+2.e-7_wp*max(abs(analytic),abs(fd))) then
      print *, 'analytic=',analytic,' FD=',fd
      call require(.false.,'flux exponent partial')
    endif
    exponent_checks=exponent_checks+1
  end subroutine check_exponent

  subroutine reference_fraction(z,value,slope)
    real(wp), intent(in) :: z
    real(wp), intent(out) :: value,slope
    real(wp) :: tau,a,m,l,l0
    ! Independent scaled log-sum-exp expression.
    tau=evap_eps/log(2._wp)
    a=(1._wp-z)/tau
    m=max(a,0._wp)
    l=m+log(exp(a-m)+exp(-m))
    l0=1._wp/tau+log(1._wp+exp(-1._wp/tau))
    value=1._wp-l/l0
    slope=exp(a-l)/(tau*l0)
  end subroutine reference_fraction

  subroutine diff_evap_partials()
    ! Production storage and parameter partials, the latter at fixed physical storage. Recompute
    ! MAXTENS_1 = FRACTEN*MAXWATR_1 for each parameter perturbation.
    real(wp), parameter :: h=1.e-6_wp, pet=4._wp
    real(wp), parameter :: points(*)=[0._wp,1.e-10_wp,.5_wp,1._wp-evap_eps,1._wp,1._wp+evap_eps,2._wp]
    real(wp) :: x(2),c,r,ct,z,v,dz,qp,qm,dc,dr,du,u,q0,step
    integer :: i
    associate(pa=>work%par%param_adjust,pd=>work%par%param_derive,q=>work%step%flux)
      c=pa%MAXWATR_1
      r=pa%FRACTEN
      ct=pd%MAXTENS_1
      call near(ct,c*r,'derived tension capacity')
      do i=1,size(points)
        x=[points(i)*ct,0._wp]
        call XTRY_2_STR(x,work%step%state1)
        z=x(1)/ct
        call smooth_fraction(z,evap_eps,v,dz)
        ! Chain rule at fixed state, not at fixed relative saturation.
        dc=-pet*z*dz/c
        dr=-pet*z*dz/r
        work%step%force%PET=pet
        work%step%flux=zero_flux
        write(context,'(a,es12.4)') 'evaporation physical storage FD, z=',z
        work%adj%df_dS=zero_flux
        call EVAP_UPPER_DIFF(work,.true.)
        q0=q%EVAP_1
        du=work%adj%df_dS(1)%EVAP_1
        call near(du,pet*dz/ct,'evaporation chain rule')
        u=x(1)
        step=h*ct
        x(1)=u+step
        call XTRY_2_STR(x,work%step%state1)
        call EVAP_UPPER_DIFF(work)
        qp=q%EVAP_1
        if(u<step) then
          x(1)=u+2._wp*step
          call XTRY_2_STR(x,work%step%state1)
          call EVAP_UPPER_DIFF(work)
          call check_evap(du,(-3._wp*q0+4._wp*qp-q%EVAP_1)/(2._wp*step))
        else
          x(1)=u-step
          call XTRY_2_STR(x,work%step%state1)
          call EVAP_UPPER_DIFF(work)
          call check_evap(du,(qp-q%EVAP_1)/(2._wp*step))
        endif
        x(1)=u
        call XTRY_2_STR(x,work%step%state1)

        write(context,'(a,es12.4)') 'evaporation MAXWATR_1 FD, z=',z
        pa%MAXWATR_1=c*(1._wp+h)
        pd%MAXTENS_1=pa%MAXWATR_1*r
        call EVAP_UPPER_DIFF(work)
        qp=q%EVAP_1
        pa%MAXWATR_1=c*(1._wp-h)
        pd%MAXTENS_1=pa%MAXWATR_1*r
        call EVAP_UPPER_DIFF(work)
        qm=q%EVAP_1
        pa%MAXWATR_1=c
        pd%MAXTENS_1=ct
        call check_evap(dc,(qp-qm)/(2._wp*h*c))

        write(context,'(a,es12.4)') 'evaporation FRACTEN FD, z=',z
        pa%FRACTEN=r*(1._wp+h)
        pd%MAXTENS_1=c*pa%FRACTEN
        call EVAP_UPPER_DIFF(work)
        qp=q%EVAP_1
        pa%FRACTEN=r*(1._wp-h)
        pd%MAXTENS_1=c*pa%FRACTEN
        call EVAP_UPPER_DIFF(work)
        qm=q%EVAP_1
        pa%FRACTEN=r
        pd%MAXTENS_1=ct
        call check_evap(dr,(qp-qm)/(2._wp*h*r))

        write(context,'(a,es12.4)') 'evaporation PET FD, z=',z
        work%step%force%PET=pet*(1._wp+h)
        call EVAP_UPPER_DIFF(work)
        qp=q%EVAP_1
        work%step%force%PET=pet*(1._wp-h)
        call EVAP_UPPER_DIFF(work)
        qm=q%EVAP_1
        work%step%force%PET=pet
        call check_evap(v,(qp-qm)/(2._wp*h*pet))
      enddo
    end associate
  end subroutine diff_evap_partials

  subroutine check_evap(analytic,fd)
    real(wp), intent(in) :: analytic,fd
    call require(all(ieee_is_finite([analytic,fd])),'finite evaporation partial')
    if(abs(analytic-fd)>1.e-9_wp+2.e-6_wp*max(abs(analytic),abs(fd))) then
      print *, 'analytic=',analytic,' FD=',fd
      call require(.false.,'evaporation partial')
    endif
    evap_checks=evap_checks+1
  end subroutine check_evap

  subroutine diff_derivative_at_zero()
    real(wp) :: x(2),g0(2),g1(2),jac(2,2),h,estimate(2),v,dz
    context='differentiable zero-storage inward Jacobian'
    ! Use zero precipitation and an inward perturbation at dry storage
    ! to isolate ET and power percolation.
    h=1.e-9_wp
    x=0._wp
    call XTRY_2_STR(x,work%step%state1)
    work%step%force%PET=4._wp
    work%step%flux=zero_flux
    work%adj%df_dS=zero_flux
    call MOD_DERIVS_DIFF(work,g0,jac)
    x(1)=h
    call XTRY_2_STR(x,work%step%state1)
    work%step%flux=zero_flux
    call MOD_DERIVS_DIFF(work,g1)
    estimate=(g1-g0)/h
    call require(all(ieee_is_finite(jac)).and.all(ieee_is_finite(estimate)),'finite dry derivative')
    call near(estimate(2),jac(2,1),'inward percolation derivative')
    call reference_fraction(0._wp,v,dz)
    call near(sum(estimate),-4._wp*dz/DPARAM%MAXTENS_1,'inward dry evaporation derivative')
    call near(sum(jac(:,1)),-4._wp*dz/DPARAM%MAXTENS_1,'analytic dry evaporation derivative')
    if(MPARAM%AXV_BEXP==.25_wp.and.MPARAM%PERCEXP==1._wp) then
      print *, 'Dry Jacobian example: analytic=',jac(:,1),' inward FD=',estimate
    endif
    if(maxval(abs(jac(:,1)-estimate))>derivative_tol) then
      derivative_defects=derivative_defects+1
      if(strict) call report_violation('inward derivative inconsistent with analytical Jacobian')
    endif
  end subroutine
end program constitutive_boundary_unit

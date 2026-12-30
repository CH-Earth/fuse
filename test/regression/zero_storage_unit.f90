! Zero physical lower bounds: production fluxes, Jacobians, and implicit integration.
! The active soil structure is the existing differentiable allowlist, not dormant laws.
program zero_storage_unit
  use nrtype
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use model_defn, only: SMODL, NSTATE
  use model_defnames
  use multiparam, only: MPARAM, DPARAM, PARADJ
  use model_numerix, only: NUMSUB_NOCONV, NUMSUB_ACCEPT
  use work_types, only: fuse_work
  use multi_flux_types, only: FLUXES
  use info_types, only: differentiable_solver_config
  use assign_stt_module, only: ASSIGN_STT
  use xtry_2_str_module, only: XTRY_2_STR
  use str_2_xtry_module, only: STR_2_XTRY
  use mod_derivs_diff_module, only: MOD_DERIVS_DIFF
  use soil_evaluate_module, only: evaluate_soil
  use implicit_solve_module, only: implicit_solve, solve_implicit_trial, solve_refined_trial
  use soil_integration_module, only: soil_result, soil_converged
  use overshoot_module, only: get_bounds
  use conserve_clamp_module, only: conserve_clamp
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
  type(differentiable_solver_config) :: solver
  type(PARADJ) :: baseline
  real(wp) :: interval
  real(wp) :: lower(2),upper(2),x(2),y(2),g(2),jac(2,2),gp(2),gm(2),h,old,pl,ph
  real(wp) :: p,pet,step_res(2),total_res(2),initial(2),ref
  real(wp), parameter :: exponents(4)=[1._wp,1.5_wp,2._wp,10._wp]
  real(wp), parameter :: arno(3)=[.001_wp,.25_wp,3._wp]
  integer :: i,j,k,n,case_count=0,param_count=0,step_count=0
  integer(i4b) :: ierr
  character(len=256) :: message
  logical(lgt) :: clamped
  character(len=40) :: context='setup'
  character(len=12), parameter :: pars(*)=[character(len=12) :: &
    'MAXWATR_1','MAXWATR_2','FRACTEN','AXV_BEXP','PERCRTE','PERCEXP', &
    'BASERTE','QB_POWR','LOGLAMB','TISHAPE']

  x=0._wp; y=0._wp; step_res=0._wp
  SMODL%iARCH1=iopt_onestate_1
  SMODL%iARCH2=iopt_unlimpow_2
  SMODL%iQSURF=iopt_arno_x_vic
  SMODL%iQPERC=iopt_perc_w2sat
  SMODL%iESOIL=iopt_sequential
  SMODL%iQINTF=iopt_intflwnone
  call ASSIGN_STT()
  call require(NSTATE==2,'two-store structure')
  allocate(work%adj%df_dS(NSTATE))

  MPARAM%MAXWATR_1=200._wp
  MPARAM%MAXWATR_2=400._wp
  MPARAM%FRACTEN=.25_wp
  MPARAM%FRCHZNE=.4_wp
  MPARAM%FPRIMQB=.35_wp
  MPARAM%PERCRTE=500._wp
  MPARAM%BASERTE=1000._wp
  MPARAM%LOGLAMB=6._wp
  MPARAM%TISHAPE=3._wp
  interval=1._wp

  do i=1,size(arno)
    MPARAM%AXV_BEXP=arno(i)
    do j=1,size(exponents)
      MPARAM%PERCEXP=exponents(j)
      MPARAM%QB_POWR=exponents(j)
      call derive()
      call check_evaluator()
      call get_bounds(work,lower,upper)
      call require(all(lower==0._wp),'physical zero lower bounds')
      do k=1,2
        ! Both state columns at the exact dry corner, including nonzero PET.
        p=0._wp; pet=4._wp
        if(k==2) p=20._wp
        x=0._wp
        call rhs(x,p,pet,g,jac)
        call require(all(g==[p,0._wp]),'exact dry tendencies')
        call require(work%step%flux%SATAREA==0._wp,'exact zero dry area')
        call require(work%step%flux%EVAP_1==0._wp.and.work%step%flux%QPERC_12==0._wp.and. &
                     work%step%flux%QBASE_2==0._wp,'exact zero dry withdrawals')
        call require(all(ieee_is_finite(jac)),'finite dry Jacobian')
        ! Compare both columns with independent inward finite differences.
        ! Perturbations are small relative to the softplus power width.
        do n=1,2
          h=1.e-7_wp
          x=0._wp; x(n)=h
          call rhs(x,p,pet,gp)
          x(n)=2._wp*h
          call rhs(x,p,pet,gm)
          call require(all(abs((4._wp*gp-gm-3._wp*g)/(2._wp*h)-jac(:,n)) &
                          <=5.e-7_wp+2.e-5_wp*abs(jac(:,n))), 'inward state partial')
        enddo
        case_count=case_count+1
      enddo

      context='mixed dry/wet faces'
      call rhs([0._wp,50._wp],20._wp,4._wp,g,jac)
      call require(g(1)==20._wp.and.work%step%flux%EVAP_1==0._wp.and. &
                   work%step%flux%QPERC_12==0._wp,'dry upper with wet groundwater')
      call rhs([20._wp,0._wp],0._wp,4._wp,g,jac)
      call require(work%step%flux%QBASE_2==0._wp.and.g(2)>=0._wp,'dry groundwater with inflowing percolation')
      do k=1,2
        x=[20._wp,50._wp]; x(k)=0._wp
        call rhs(x,0._wp,4._wp,g,jac)
        h=1.e-7_wp
        x(k)=h
        call rhs(x,0._wp,4._wp,gp)
        x(k)=2._wp*h
        call rhs(x,0._wp,4._wp,gm)
        call require(all(ieee_is_finite(jac)).and. &
                     all(abs((4._wp*gp-gm-3._wp*g)/(2._wp*h)-jac(:,k)) &
                         <=5.e-7_wp+2.e-5_wp*abs(jac(:,k))),'mixed-face inward state partial')
        case_count=case_count+1
      enddo

      ! At fixed physical state (0,0), every soil-parameter partial of
      ! the RHS at fixed effective rainfall/PET is exactly zero. Test the
      ! production fluxes under independent parameter perturbations, including
      ! recomputation of bucket sizes, POWLAMB, and QBSAT.
      baseline=MPARAM
      do n=1,size(pars)
        MPARAM=baseline
        old=parameter(pars(n))
        h=abs(old)*1.e-5_wp
        pl=old-h; ph=old+h
        ! Stay within declared exponent and rate limits at parameter faces.
        select case(pars(n))
        case('AXV_BEXP'); pl=max(.001_wp,pl); ph=min(3._wp,ph)
        case('PERCEXP'); pl=max(1._wp,pl); ph=min(20._wp,ph)
        case('QB_POWR'); pl=max(1._wp,pl); ph=min(10._wp,ph)
        case('BASERTE'); pl=max(.001_wp,pl); ph=min(1000._wp,ph)
        end select
        call set_parameter(pars(n),ph)
        call derive()
        call rhs([0._wp,0._wp],20._wp,4._wp,gp)
        call check_dry_fluxes()
        MPARAM=baseline
        call set_parameter(pars(n),pl)
        call derive()
        call rhs([0._wp,0._wp],20._wp,4._wp,gm)
        call check_dry_fluxes()
        call require(all(ieee_is_finite(gp)).and.all(ieee_is_finite(gm)), 'finite parameter perturbations')
        call require(all((gp-gm)/(ph-pl)==0._wp),'zero dry parameter partial')
        call require(all(gp==[20._wp,0._wp]).and.all(gm==[20._wp,0._wp]),'exact perturbed dry tendencies')
        param_count=param_count+1
      enddo
      MPARAM=baseline
      call derive()
      context='dry-to-wet implicit step'
      x=0._wp
      call advance(x,0._wp,4._wp,y,step_res)
      call require(all(y==0._wp).and.all(step_res==0._wp),'dry with PET stays exactly empty')
      call advance(x,20._wp,4._wp,y,step_res)
      call require(y(1)>0._wp.and.y(2)>=0._wp,'rewetting empty stores')
      call require(maxval(abs(step_res))<=2.e-6_wp,'rewetting water balance')
      context='wet to dry recession'
      x=y
      total_res=0._wp
      do n=1,180
        call advance(x,0._wp,4._wp,y,step_res)
        call require(y(1)<=x(1)+1.e-10_wp,'upper store drains without rainfall')
        call require(maxval(abs(step_res))<=2.e-6_wp,'recession interval water balance')
        total_res=total_res+step_res
        x=y
      enddo
      call require(maxval(abs(total_res))<=4.e-4_wp,'recession cumulative water balance')
      context='dry state and parameter derivatives'
    enddo
  enddo
  print *, 'PASS: dry-state Jacobian cases=',case_count, ' dry parameter perturbations=',param_count

  ! Linear power laws give an independently known dry implicit solution.
  ! A value below the historical fractional floor must drain, not be held
  ! at the old floor or by a spurious small-residual/active-set exit.
  MPARAM%PERCEXP=1._wp
  MPARAM%QB_POWR=1._wp
  MPARAM%AXV_BEXP=.25_wp
  call derive()
  ! Exercise a shorter step with the production flux laws and check both
  ! implicit storage equations before the existing daily recession test.
  context='quarter-day linear recession'
  interval=.25_wp
  x=[1.e-9_wp,1.e-11_wp]
  call advance(x,0._wp,4._wp,y,step_res)
  ref=x(1)/(1._wp+interval*(4._wp/DPARAM%MAXTENS_1+MPARAM%PERCRTE/MPARAM%MAXWATR_1))
  call require(abs(y(1)-ref)<=1.e-5_wp*ref,'quarter-day upper recession')
  ref=(x(2)+interval*MPARAM%PERCRTE*y(1)/MPARAM%MAXWATR_1)/ &
      (1._wp+interval*DPARAM%QBSAT/MPARAM%MAXWATR_2)
  call require(abs(y(2)-ref)<=1.e-5_wp*ref,'quarter-day lower recession')
  call require(maxval(abs(step_res))<=1.e-5_wp*maxval(x),'quarter-day water balance')
  interval=1._wp
  context='near-empty linear recession'
  x=[1.e-9_wp,1.e-11_wp]
  initial=x
  total_res=0._wp
  do n=1,60
    p=0._wp; pet=4._wp
    call advance(x,p,pet,y,step_res)
    ref=x(1)/(1._wp+interval*(pet/DPARAM%MAXTENS_1+MPARAM%PERCRTE/MPARAM%MAXWATR_1))
    call require(abs(y(1)-ref)<=1.e-5_wp*max(ref,tiny(1._wp)), 'near-dry analytical upper recession')
    ref=(x(2)+interval*MPARAM%PERCRTE*y(1)/MPARAM%MAXWATR_1)/ &
        (1._wp+interval*DPARAM%QBSAT/MPARAM%MAXWATR_2)
    call require(abs(y(2)-ref)<=1.e-5_wp*max(ref,tiny(1._wp)), 'near-dry analytical lower recession')
    call require(maxval(abs(step_res))<=1.e-5_wp*maxval(x),'near-dry relative balance')
    total_res=total_res+step_res
    x=y
  enddo
  call require(maxval(abs(total_res))<=1.e-5_wp*maxval(initial),'near-dry cumulative balance')
  call require(x(1)<initial(1)*1.e-12_wp,'no numerical dry plateau')
  print *, 'PASS: tiny positive storage drains through zero-bound region, cumulative residual=',total_res

  ! Exercise the conservative correction itself with an intentionally
  ! overdrawing explicit endpoint. The lower store must use the revised
  ! percolation and not receive artificial water.
  context='standalone conservative clamp at zero'
  x=[.2_wp,.1_wp]
  call XTRY_2_STR(x,work%step%state0)
  work%step%flux=zero_flux
  work%step%flux%EVAP_1=.5_wp
  work%step%flux%QPERC_12=.5_wp
  work%step%flux%QBASE_2=1._wp
  g=[-1._wp,-.5_wp]
  call XTRY_2_STR(x+g,work%step%state1)
  call conserve_clamp(work,1._wp,clamped)
  call STR_2_XTRY(work%step%state1,y)
  call require(clamped.and.all(y==0._wp),'clamp reaches exact dry bounds')
  call ledger(x,y,step_res)
  call require(maxval(abs(step_res))<1.e-14_wp,'clamp water balance')
  call require(min(work%step%flux%EVAP_1,work%step%flux%QPERC_12,work%step%flux%QBASE_2)>=0._wp, &
               'clamp nonnegative fluxes')
  ! MAXWATR_2 is only a scale for the unlimited power reservoir.
  x=[0._wp,2._wp*MPARAM%MAXWATR_2]
  call XTRY_2_STR(x,work%step%state0)
  call XTRY_2_STR(x,work%step%state1)
  work%step%flux=zero_flux
  call conserve_clamp(work,1._wp,clamped)
  call STR_2_XTRY(work%step%state1,y)
  call require(.not.clamped.and.all(y==x),'no false groundwater capacity clamp')
  print *, 'PASS: standalone conservative clamp at zero, no groundwater reference-scale clamp'
  call refinement_check()
  print *, 'PASS: zero storage unit, production implicit steps=',step_count

contains

  subroutine refinement_check()
    type(differentiable_solver_config) :: cfg
    type(soil_result) :: r
    real(wp), parameter :: dt=.7_wp, start(2)=[0._wp,520._wp], k=.4_wp
    real(wp) :: exact, discrete, err, previous, order
    integer :: level
    context='fixed-step refinement'
    ! The preceding fixture has QB_POWR=1. Set a known non-stiff rate.
    work%par%param_derive%qbsat=k*MPARAM%MAXWATR_2
    work%step%flux=zero_flux
    work%step%force%pet=0._wp
    cfg%err_iter_func=1.e-20_wp
    exact=start(2)*exp(-dt*k)
    do level=0,6
      cfg%euler_substeps=2**level
      call solve_refined_trial(work,cfg,dt,start,r)
      call require(r%status==soil_converged.and.r%stats%accepted==cfg%euler_substeps,'incomplete refinement')
      discrete=start(2)/(1._wp+dt*k/cfg%euler_substeps)**cfg%euler_substeps
      call require(abs(r%state1%watr_2-discrete)<1.e-9_wp,'discrete backward Euler solution')
      call require(r%state0%watr_2==start(2).and.r%state1%watr_1==0,'interval endpoints')
      call require(abs(r%amount%qbase_2-(start(2)-discrete))<1.e-9_wp,'sum of substep amounts')
      call require(abs(r%flux%qbase_2*dt-r%amount%qbase_2)<1.e-11_wp,'interval mean')
      call require(.not.allocated(r%df_dS),'partial derivative published as interval derivative')
      err=abs(r%state1%watr_2-exact)
      if (level>0) order=log(previous/err)/log(2._wp)
      previous=err
    enddo
    call require(abs(order-1._wp)<.02_wp,'first-order recession convergence')
    print *, 'PASS: analytical recession, order at 32 to 64 substeps = ',order
  end subroutine

  subroutine require(condition,label)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: label
    if (.not.condition) then
      print *, 'FAIL: ',trim(context),': ',label
      print *, 'states, residual:',x,y,step_res
      error stop 1
    endif
  end subroutine

  subroutine derive()
    call BUCKETSIZE()
    call MEAN_TIPOW()
    call QBSATURATN()
    work%par%param_adjust=MPARAM
    work%par%param_derive=DPARAM
  end subroutine

  subroutine rhs(state,rain,demand,out,jg)
    real(wp), intent(in) :: state(2),rain,demand
    real(wp), intent(out) :: out(2)
    real(wp), optional, intent(out) :: jg(2,2)
    call XTRY_2_STR(state,work%step%state1)
    work%step%force%PET=demand
    work%step%flux=zero_flux
    work%step%flux%EFF_PPT=rain
    work%adj%df_dS=zero_flux
    call MOD_DERIVS_DIFF(work,out,jg)
  end subroutine

  ! Compare with the direct physics path, reusing the trial workspace
  ! across wet/dry calls and both Jacobian request orders.
  subroutine check_evaluator()
    use model_numerix, only: NUM_FUNCS, NUM_JACOBIAN
    real(wp), parameter :: wet(2)=[20._wp,50._wp], dry(2)=[0._wp,0._wp]
    real(wp) :: expected(2), actual(2), jref(2,2), jtest(2,2), mapped(2)
    type(FLUXES) :: ref_flux

    call rhs(wet,20._wp,4._wp,expected,jref)
    ref_flux=work%step%flux
    NUM_FUNCS=17
    NUM_JACOBIAN=9
    call evaluate_soil(work,dry,actual,jtest)
    call require(all(actual==[20._wp,0._wp]),'evaluator dry tendency')
    call evaluate_soil(work,wet,actual)
    call require(all(actual==expected),'evaluator RHS without Jacobian')
    call require(work%step%flux%QSURF==ref_flux%QSURF.and.work%step%flux%EVAP_1==ref_flux%EVAP_1.and. &
                 work%step%flux%EVAP_2==ref_flux%EVAP_2.and.work%step%flux%QPERC_12==ref_flux%QPERC_12.and. &
                 work%step%flux%QBASE_2==ref_flux%QBASE_2,'evaluator wet fluxes')
    call evaluate_soil(work,dry,actual)
    call evaluate_soil(work,wet,actual,jtest)
    call STR_2_XTRY(work%step%state1,mapped)
    call require(all(mapped==wet),'evaluator trial state')
    call require(all(actual==expected).and.all(jtest==jref),'evaluator repeated RHS and Jacobian')
    call require(NUM_FUNCS==17.and.NUM_JACOBIAN==9,'evaluator changed solver counters')
  end subroutine check_evaluator

  subroutine check_dry_fluxes()
    real(wp) :: out(2)
    ! Independent parameter perturbations on mixed faces. The wet flux may
    ! depend on the parameter; the dry withdrawal must not.
    call rhs([0._wp,50._wp],20._wp,4._wp,out)
    call require(out(1)==20._wp.and.work%step%flux%QSURF==0._wp.and. &
                 work%step%flux%EVAP_1==0._wp.and.work%step%flux%QPERC_12==0._wp,'dry upper parameter partial')
    call rhs([20._wp,0._wp],0._wp,4._wp,out)
    call require(work%step%flux%QBASE_2==0._wp,'dry baseflow parameter partial')
  end subroutine

  subroutine advance(before,rain,demand,after,residual)
    real(wp), intent(in) :: before(2),rain,demand
    real(wp), intent(out) :: after(2),residual(2)
    type(soil_result) :: proposal
    real(wp) :: delta(2), endpoint(2)
    work%step%flux=zero_flux
    work%step%flux%EFF_PPT=rain
    work%step%force%PET=demand
    work%adj%df_dS=zero_flux
    ! Discard a full production proposal, then solve again via the adapter.
    call solve_implicit_trial(work,solver,interval,before,proposal)
    call require(proposal%status==soil_converged,'production proposal converged')
    call STR_2_XTRY(proposal%state1,endpoint)
    associate(a=>proposal%amount)
      delta(1)=a%eff_ppt-a%qsurf-a%evap_1-a%qperc_12-a%qintf_1-a%oflow_1
      delta(2)=a%qperc_12-a%qbase_2-a%evap_2-a%oflow_2
    end associate
    call implicit_solve(work,solver,interval,before,after,NSTATE,ierr,message)
    call require(all(endpoint==after),'discard and retry changed endpoint')
    call require(ierr==0.and.NUMSUB_NOCONV==0.and.NUMSUB_ACCEPT==1,'converged implicit solve')
    call require(all(ieee_is_finite(after)).and.all(after>=0._wp),'finite feasible storage')
    call ledger(before,after,residual)
    call require(maxval(abs((after-before-delta)-residual))<=32._wp*epsilon(1._wp)* &
                 max(1._wp,maxval(abs(before)),rain*interval),'integrated amounts disagree with flux rates')
    step_count=step_count+1
  end subroutine

  subroutine ledger(before,after,residual)
    real(wp), intent(in) :: before(2),after(2)
    real(wp), intent(out) :: residual(2)
    associate(f=>work%step%flux)
      residual(1)=after(1)-before(1)-interval*(f%EFF_PPT-f%QSURF-f%EVAP_1-f%QPERC_12-f%QINTF_1-f%OFLOW_1)
      residual(2)=after(2)-before(2)-interval*(f%QPERC_12-f%QBASE_2-f%EVAP_2-f%OFLOW_2)
    end associate
  end subroutine

  real(wp) function parameter(name)
    character(len=*), intent(in) :: name
    select case(name)
    case('MAXWATR_1'); parameter=MPARAM%MAXWATR_1
    case('MAXWATR_2'); parameter=MPARAM%MAXWATR_2
    case('FRACTEN'); parameter=MPARAM%FRACTEN
    case('AXV_BEXP'); parameter=MPARAM%AXV_BEXP
    case('PERCRTE'); parameter=MPARAM%PERCRTE
    case('PERCEXP'); parameter=MPARAM%PERCEXP
    case('BASERTE'); parameter=MPARAM%BASERTE
    case('QB_POWR'); parameter=MPARAM%QB_POWR
    case('LOGLAMB'); parameter=MPARAM%LOGLAMB
    case('TISHAPE'); parameter=MPARAM%TISHAPE
    case default; error stop 'unknown parameter'
    end select
  end function

  subroutine set_parameter(name,value)
    character(len=*), intent(in) :: name
    real(wp), intent(in) :: value
    select case(name)
    case('MAXWATR_1'); MPARAM%MAXWATR_1=value
    case('MAXWATR_2'); MPARAM%MAXWATR_2=value
    case('FRACTEN'); MPARAM%FRACTEN=value
    case('AXV_BEXP'); MPARAM%AXV_BEXP=value
    case('PERCRTE'); MPARAM%PERCRTE=value
    case('PERCEXP'); MPARAM%PERCEXP=value
    case('BASERTE'); MPARAM%BASERTE=value
    case('QB_POWR'); MPARAM%QB_POWR=value
    case('LOGLAMB'); MPARAM%LOGLAMB=value
    case('TISHAPE'); MPARAM%TISHAPE=value
    case default; error stop 'unknown parameter'
    end select
  end subroutine

end program zero_storage_unit

program cvodes_soil_unit
  use iso_c_binding, only: c_int
  use ieee_arithmetic, only: ieee_is_finite
  use nrtype, only: wp
  use model_defn, only: SMODL,NSTATE,CSTATE
  use model_defnames
  use multiparam, only: MPARAM,DPARAM
  use work_types, only: fuse_work
  use multi_flux_types, only: fluxes
  use assign_stt_module, only: ASSIGN_STT
  use soil_integration_module, only: soil_result,soil_failed,soil_converged
  use soil_evaluate_module, only: evaluate_soil
  use cvodes_soil_module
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
  integer, parameter :: n=5
  real(wp), parameter :: edge(n+1)=[0._wp,1._wp,1.25_wp,2.25_wp,2.375_wp,3.375_wp]
  real(wp), parameter :: rain(n)=[0._wp,80._wp,0._wp,600._wp,0._wp]
  real(wp), parameter :: pet(n)=[4._wp,2._wp,5._wp,0._wp,4._wp], dry(2)=0._wp
  type(fuse_work) :: cell,other
  type(soil_result) :: result(n)
  type(callback_counts) :: calls(n)
  real(wp) :: coarse(11,n),fine(11,n),ref(11,n),again(11,n),err1,err2
  integer(c_int) :: flag
  character(256) :: msg
  SMODL%iARCH1=iopt_onestate_1
  SMODL%iARCH2=iopt_unlimpow_2
  SMODL%iQSURF=iopt_arno_x_vic
  SMODL%iQPERC=iopt_perc_w2sat
  SMODL%iESOIL=iopt_sequential
  SMODL%iQINTF=iopt_intflwnone
  call ASSIGN_STT()
  call require(NSTATE==2,'two-store structure')
  allocate(cell%adj%df_dS(NSTATE))

  MPARAM%MAXWATR_1=200._wp
  MPARAM%MAXWATR_2=400._wp
  MPARAM%FRACTEN=.25_wp
  MPARAM%FRCHZNE=.4_wp
  MPARAM%FPRIMQB=.35_wp
  MPARAM%PERCRTE=60._wp
  MPARAM%BASERTE=1000._wp
  MPARAM%LOGLAMB=6._wp
  MPARAM%TISHAPE=3._wp
  call require(cstate(1)%isname==iopt_watr_1.and.cstate(2)%isname==iopt_watr_2,'state order')
  MPARAM%AXV_BEXP=.35_wp
  MPARAM%PERCEXP=1.5_wp
  MPARAM%QB_POWR=2._wp
  call BUCKETSIZE()
  call MEAN_TIPOW()
  call QBSATURATN()
  cell%par%param_adjust=MPARAM
  cell%par%param_derive=DPARAM
  cell%adj%df_dS=zero_flux
  cell%step%flux=zero_flux
  cell%step%flux%eff_ppt=17._wp
  cell%step%force%pet=3._wp
  cell%step%state1%watr_1=42._wp
  cell%step%state1%watr_2=81._wp

  call require(retry_trial(cell,[-1.e-10_wp,0._wp]),'negative upper trial')
  call require(retry_trial(cell,[0._wp,-1.e-10_wp]),'negative lower trial')
  call require(retry_trial(cell,[201._wp,0._wp]),'invalid upper trial')
  call require(.not.retry_trial(cell,[200._wp,520._wp]),'capacity trial')
  call run(cell,dry,1.e-5_wp,coarse)
  call run(cell,dry,1.e-8_wp,fine)
  call run(cell,dry,1.e-11_wp,ref)
  call require(all(ref(1:2,1)==0._wp),'empty stores with PET')
  call require(ref(1,2)>0.and.ref(2,2)>0.and.ref(1,3)<ref(1,2),'rewetting and recession')
  call require(ref(4,4)>0.and.ref(1,4)>ref(1,3),'intense rainfall')
  err1=maxval(abs(coarse-ref))
  err2=maxval(abs(fine-ref))
  print '(a,2es14.5)','Max state/amount errors against tight solve (mm) ',err1,err2
  call require(err2<err1.and.err2<1.e-4_wp,'tolerance refinement')

  other=cell
  other%par%param_adjust%percrte=15._wp
  call run(other,dry,1.e-8_wp,again)
  call require(abs(again(2,n)-fine(2,n))>0.01_wp,'independent cell parameter')
  call run(cell,[199.99_wp,520._wp],1.e-9_wp,again)
  call require(again(2,1)>400._wp.and.again(9,1)>0._wp,'groundwater above reference scale')
  call solve_sequence(cell,[-1._wp,0._wp],edge,rain,pet,1.e-8_wp,result,calls,flag,msg)
  call require(flag/=0.and.all(result%status==soil_failed),'negative initial storage')
  call solve_sequence(cell,dry,edge,[rain(:2),-1._wp,rain(4:)],pet,1.e-8_wp,result,calls,flag,msg)
  call require(flag<0.and.index(msg,'interval 3')>0.and.calls(2)%quad>0,'late callback failure')
  call require(all(result%status==soil_failed),'partial result after failure')
  call run(cell,dry,1.e-8_wp,again)
  call require(all(again==fine),'repeated solve after failure and other cell')
  call require(cell%step%state1%watr_1==42.and.cell%step%state1%watr_2==81.and. &
    cell%step%flux%eff_ppt==17.and.cell%step%force%pet==3,'accepted cell changed')
  call linear_recession()
  print *, 'PASS: CVODES two-store soil'
contains
  ! With an empty dry upper store and QB_POWR=1, the existing power law
  ! reduces exactly to dG/dt=-QBSAT*G/MAXWATR_2. Check both outputs in mm.
  subroutine linear_recession()
    real(wp), parameter :: dt=0.7_wp, initial=520._wp
    real(wp) :: expected
    MPARAM%QB_POWR=1._wp
    call MEAN_TIPOW()
    call QBSATURATN()
    other%par%param_adjust=MPARAM
    other%par%param_derive=DPARAM
    expected=initial*exp(-dt*DPARAM%QBSAT/MPARAM%MAXWATR_2)
    call solve_sequence(other,[0._wp,initial],[0._wp,dt],[0._wp],[0._wp],1.e-11_wp, &
                        result(:1),calls(:1),flag,msg)
    call require(flag==0,msg)
    associate(r=>result(1))
      call require(abs(r%state1%watr_2-expected)<1.e-7_wp,'analytical groundwater storage')
      call require(abs(r%amount%qbase_2-(initial-expected))<1.e-7_wp,'analytical baseflow')
      call require(abs(r%flux%qbase_2*dt-(initial-expected))<1.e-7_wp,'analytical mean baseflow')
    end associate
  end subroutine

  subroutine run(base,x0,tol,record)
    type(fuse_work), intent(in) :: base
    real(wp), intent(in) :: x0(2),tol
    real(wp), intent(out) :: record(11,n)
    type(fuse_work) :: probe
    real(wp) :: x(2),y(2),res(2),peak(2),g(2),rates(9),limit
    integer :: i
    call solve_sequence(base,x0,edge,rain,pet,tol,result,calls,flag,msg)
    call require(flag==0,msg)
    call require(all(calls%rhs>0).and.all(calls%quad>0),'missing callback')
    probe=base
    x=x0
    peak=0._wp
    do i=1,n
      associate(r=>result(i),b=>result(i)%amount,f=>result(i)%flux)
        call require(r%status==soil_converged.and..not.allocated(r%df_dS),'status or derivative')
        call require(all(x==[r%state0%watr_1,r%state0%watr_2]),'interval continuity')
        y=[r%state1%watr_1,r%state1%watr_2]
        record(:,i)=[y,b%eff_ppt,b%qsurf,b%evap_1,b%evap_2,b%qperc_12,b%qintf_1,b%qbase_2,b%oflow_1,b%oflow_2]
        call require(all(ieee_is_finite(record(:,i))).and.all(record(:,i)>=0),'invalid water amounts')
        rates=[f%eff_ppt,f%qsurf,f%evap_1,f%evap_2,f%qperc_12,f%qintf_1,f%qbase_2,f%oflow_1,f%oflow_2]
        call require(maxval(abs(rates*r%dt-record(3:,i)))<1.e-12_wp,'mean rates')
        call require(abs(b%eff_ppt-rain(i)*(edge(i+1)-edge(i)))<1.e-9_wp,'forcing reset')
        call require(b%evap_2==0.and.b%qintf_1==0.and.b%oflow_1==0.and.b%oflow_2==0,'inactive fluxes')
        res(1)=y(1)-x(1)-(b%eff_ppt-b%qsurf-b%evap_1-b%qperc_12-b%qintf_1-b%oflow_1)
        res(2)=y(2)-x(2)-(b%qperc_12-b%evap_2-b%qbase_2-b%oflow_2)
        peak=max(peak,abs(res))
        probe%step%flux%eff_ppt=rain(i)
        probe%step%force%pet=pet(i)
        call evaluate_soil(probe,y,g)
        call require(f%satarea==probe%step%flux%satarea.and.f%satarea>=0.and.f%satarea<=1,'endpoint area')
        x=y
      end associate
    enddo
    print '(a,es10.2,a,2es13.4,a,3i6)','rtol ',tol,' balance (mm) ',peak, &
      ' RHS, quad, domain retries ',sum(calls%rhs),sum(calls%quad),sum(calls%retry)
    limit=5.e-10_wp+100._wp*tol
    call require(all(peak<limit),'component water balance')
  end subroutine

  subroutine require(ok,why)
    logical, intent(in) :: ok
    character(*), intent(in) :: why
    if (.not.ok) then
      print *, 'FAIL ',trim(why)
      error stop 1
    endif
  end subroutine
end program

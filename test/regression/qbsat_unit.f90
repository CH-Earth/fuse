program qbsat_unit
  use nrtype, only: wp
  use model_defn, only: smodl, amodl, ndec
  use model_defnames, only: iopt_topmodel_q, iopt_direct_qbs, iopt_unlimpow_2, desc_int2str
  use model_numerix, only: solution_method, temporal_error_control
  use multiparam, only: mparam, dparam, lparam, numpar
  use multistate, only: tstate
  use multi_flux, only: m_flux
  use work_types, only: fuse_work
  use uniquemodl_module
  use selectmodl_module
  use assign_par_module
  use par_derive_module
  use q_baseflow_diff_module
  implicit none
  type(fuse_work) :: work
  integer :: nmod, nold, id, mode
  character(16), parameter :: modes(2) = [character(16) :: "original", "differentiable"]
  real(wp) :: original
  character(256) :: name
  character(16) :: old_names(size(lparam))

  call uniquemodl(nmod)
  if (ndec/=11 .or. nmod/=9504) error stop 'model catalogue size'
  if (any(amodl(:4992)%iqbsat/=iopt_topmodel_q)) error stop 'original model indices'
  if (any(amodl(4993:6336)%iqbsat/=iopt_direct_qbs)) error stop 'direct indices'
  if (any(amodl(6337:8832)%iqbsat/=iopt_topmodel_q)) error stop 'lognormal TOPMODEL indices'
  if (any(amodl(8833:nmod)%iqbsat/=iopt_direct_qbs)) error stop 'lognormal direct indices'
  if (any(amodl(:nmod)%iqbsat==iopt_direct_qbs .and. amodl(:nmod)%iarch2/=iopt_unlimpow_2)) error stop 'direct architecture'
  if (desc_int2str(iopt_topmodel_q)/='topmodel_q' .or. desc_int2str(iopt_direct_qbs)/='direct_qbs') error stop 'names'
  solution_method=1
  temporal_error_control=1
  mparam%maxwatr_1=200._wp
  mparam%maxwatr_2=100._wp
  mparam%fracten=0.4_wp
  mparam%frchzne=0.5_wp
  mparam%fprimqb=0.5_wp
  mparam%baserte=3._wp
  mparam%qb_powr=2._wp
  mparam%loglamb=7._wp
  mparam%tishape=2._wp
  do mode=1,size(modes)
    call configure('topmodel_q')
    nold=numpar
    old_names=lparam%parname
    name=smodl%mname
    id=smodl%modix
    original=dparam%qbsat
    if (.not.(original > 0 .and. original < mparam%baserte)) error stop 'default rate'
    call near(original,3._wp*0.05_wp/dparam%powlamb**2)
    if (id>4992 .or. index(name,'_QBSAT-1')==0) error stop 'original model name'
    call configure('topmodel_q',routing='rout_lognm')
    if (smodl%modix<=6336 .or. numpar/=nold .or. any(lparam%parname/=old_names)) error stop 'lognormal parameters'
    call configure('direct_qbs',routing='rout_lognm')
    if (smodl%modix<=8832 .or. count(lparam%parname=='TIMEDELAY')/=1) error stop 'lognormal direct routing'
    call configure('direct_qbs','tmdl_param')
    if (count(lparam%parname=='LOGLAMB')/=1 .or. count(lparam%parname=='TISHAPE')/=1) error stop 'runoff parameters'
    if (.not.(dparam%powlamb>0)) error stop 'runoff index'
    call near(dparam%qbsat,3._wp)

    mparam%tishape=0._wp ! triggers division by zero if the unused index is computed
    call configure('direct_qbs')
    if (numpar/=nold-2 .or. any(lparam%parname=='LOGLAMB') .or. any(lparam%parname=='TISHAPE')) error stop 'direct list'
    if (count(lparam%parname=='BASERTE')/=1 .or. count(lparam%parname=='QB_POWR')/=1) error stop 'power law'
    if (smodl%modix<=4992 .or. index(smodl%mname,'_QBSAT-2')==0) error stop 'direct name'
    call near(dparam%powlamb,0._wp)
    call near(dparam%maxpow,0._wp)
    call near(work%par%param_derive%qbsat,3._wp)
    work%par%param_adjust=mparam
    tstate%watr_2=mparam%maxwatr_2
    work%step%state1%watr_2=tstate%watr_2
    call q_baseflow()
    call near(m_flux%qbase_2,3._wp)
    call q_baseflow_diff(work,.false.)
    call near(work%step%flux%qbase_2,3._wp)
    ! A TOPMODEL reference rate supplied directly must reproduce the same flux.
    mparam%baserte=original
    call par_derive(work%par)
    work%par%param_adjust=mparam
    work%step%state1%watr_2=150._wp
    call q_baseflow_diff(work,.false.)
    block
      real(wp) :: direct_flux
      direct_flux=work%step%flux%qbase_2
      mparam%baserte=3._wp
      mparam%tishape=2._wp
      call configure('topmodel_q')
      call check_default()
      work%par%param_adjust=mparam
      call q_baseflow_diff(work,.false.)
      if (work%step%flux%qbase_2/=direct_flux .or. direct_flux<=original) error stop 'reference conversion'
    end block
    call configure('',reject=.true.)
    call configure('bad_choice',reject=.true.)
    call configure('direct_qbs',arch='unlimfrc_2',reject=.true.)
    call configure('direct_qbs',duplicate=.true.,reject=.true.)
    call configure('direct_qbs',repeat_key=.true.,reject=.true.)
    print *, 'Verified ',trim(modes(mode))
  end do
  print '(a)', 'PASS: QBSAT default, TOPMODEL, direct, both flux paths, runoff, reset and invalid decisions'
contains
  subroutine near(x,y)
    real(wp),intent(in) :: x,y
    if (.not.(abs(x-y)<=1.e-12_wp)) then
      print *,x,y
      error stop 'unexpected value'
    end if
  end subroutine
  subroutine check_default()
    if (smodl%iqbsat/=iopt_topmodel_q .or. smodl%mname/=name .or. smodl%modix/=id) error stop 'default selection'
    if (numpar/=nold .or. any(lparam%parname/=old_names)) error stop 'default parameters'
    if (dparam%qbsat/=original) error stop 'default changed'
  end subroutine
  subroutine configure(choice,runoff,arch,reject,duplicate,repeat_key,routing)
    character(*),intent(in) :: choice
    character(*),optional,intent(in) :: runoff,arch,routing
    logical,optional,intent(in) :: reject,duplicate,repeat_key
    character(10) :: lower,surface,delay
    character(512) :: message
    integer :: u,err
    delay='rout_gamma'
    if (present(routing)) delay=routing
    lower='unlimpow_2'
    surface='arno_x_vic'
    if (present(runoff)) surface=runoff
    if (present(arch)) lower=arch
    open(newunit=u,file='decisions.txt',status='replace')
    write(u,'(a)') '(a10,1x,a5)','additive_e RFERR','onestate_1 ARCH1',lower//' ARCH2',surface//' QSURF', &
      'perc_w2sat QPERC','sequential ESOIL','intflwnone QINTF',delay//' Q_TDH','no_snowmod SNOWM'
    if (present(repeat_key)) then
      write(u,'(a)') 'topmodel_q QBSAT'
    else
      write(u,'(a)') 'no_intrcep INTRC'
    end if
    if (choice/='') write(u,'(a)') choice//' QBSAT ! reference rate'
    if (present(duplicate)) write(u,'(a)') 'topmodel_q QBSAT'
    write(u,'(a)') '0 ! full model name'
    close(u)
    call selectmodl(physics_mode=trim(modes(mode)),err=err,message=message)
    if (present(reject)) then
      if (err==0 .or. index(message,'QBSAT')==0) error stop 'expected QBSAT error'
      return
    end if
    if (err/=0) then
      print *,trim(message)
      error stop 'selection failed'
    end if
    if (amodl(smodl%modix)%iqbsat/=smodl%iqbsat) error stop 'model index mismatch'
    if (amodl(smodl%modix)%iq_tdh/=smodl%iq_tdh) error stop 'routing index mismatch'
    call assign_par()
    call par_derive(work%par)
  end subroutine
end program

program qbsat_unit
  use nrtype, only: wp
  use model_defn, only: smodl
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
    call configure('')
    nold=numpar
    old_names=lparam%parname
    name=smodl%mname
    id=smodl%modix
    original=dparam%qbsat
    if (.not.(original > 0 .and. original < mparam%baserte)) error stop 'default rate'
    call near(original,3._wp*0.05_wp/dparam%powlamb**2)
    call configure('topmodel')
    call check_default()
    call configure('direct','tmdl_param')
    if (count(lparam%parname=='LOGLAMB')/=1 .or. count(lparam%parname=='TISHAPE')/=1) error stop 'runoff parameters'
    if (.not.(dparam%powlamb>0)) error stop 'runoff index'
    call near(dparam%qbsat,3._wp)

    mparam%tishape=0._wp ! triggers division by zero if the unused index is computed
    call configure('direct')
    if (numpar/=nold-2 .or. any(lparam%parname=='LOGLAMB') .or. any(lparam%parname=='TISHAPE')) error stop 'direct list'
    if (count(lparam%parname=='BASERTE')/=1 .or. count(lparam%parname=='QB_POWR')/=1) error stop 'power law'
    if (smodl%modix/=id .or. index(smodl%mname,'_QBSAT-direct')==0) error stop 'direct name'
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
      call configure('')
      call check_default()
      work%par%param_adjust=mparam
      call q_baseflow_diff(work,.false.)
      if (work%step%flux%qbase_2/=direct_flux .or. direct_flux<=original) error stop 'reference conversion'
    end block
    call configure('unknown',reject=.true.)
    call configure('direct',arch='unlimfrc_2',reject=.true.)
    call configure('direct',duplicate=.true.,reject=.true.)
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
    if (smodl%direct_qbsat .or. smodl%mname/=name .or. smodl%modix/=id) error stop 'default selection'
    if (numpar/=nold .or. any(lparam%parname/=old_names)) error stop 'default parameters'
    if (dparam%qbsat/=original) error stop 'default changed'
  end subroutine
  subroutine configure(choice,runoff,arch,reject,duplicate)
    character(*),intent(in) :: choice
    character(*),optional,intent(in) :: runoff,arch
    logical,optional,intent(in) :: reject,duplicate
    character(10) :: lower,surface
    character(512) :: message
    integer :: u,err
    lower='unlimpow_2'
    surface='arno_x_vic'
    if (present(runoff)) surface=runoff
    if (present(arch)) lower=arch
    open(newunit=u,file='decisions.txt',status='replace')
    write(u,'(a)') '(a10,1x,a5)','additive_e RFERR','onestate_1 ARCH1',lower//' ARCH2',surface//' QSURF', &
      'perc_w2sat QPERC','sequential ESOIL','intflwnone QINTF','rout_gamma Q_TDH','no_snowmod SNOWM','no_intrcep INTRC'
    if (choice/='') write(u,'(a)') choice//' QBSAT ! reference rate'
    if (present(duplicate)) write(u,'(a)') 'topmodel QBSAT'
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
    call assign_par()
    call par_derive(work%par)
  end subroutine
end program

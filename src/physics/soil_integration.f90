! Shared contract for one soil interval. Trial calls have no authority to
! publish states or diagnostics. The caller accepts or discards the result.
module soil_integration_module
  use nrtype, only: wp, i4b, lgt
  use work_types, only: fuse_work
  use multistate_types, only: statev
  use multi_flux_types, only: fluxes
  implicit none
  private
  public :: soil_result, soil_diagnostics, soil_failed, soil_converged, soil_recovered
  public :: begin_soil_trial, reset_soil_trial, finish_soil_trial
  public :: commit_soil_result, publish_soil_diagnostics

  integer(i4b), parameter :: soil_failed=0, soil_converged=1, soil_recovered=2

  type soil_diagnostics
    integer(i4b) :: rhs_calls=0, jac_calls=0, max_iterations=0
    integer(i4b) :: accepted=0, rejected=0, nonconverged=0
    logical(lgt) :: clamped=.false.
    real(wp) :: best_merit=huge(1._wp)
  end type

  ! Integrated amounts (mm) for the current two-store soil balance.
  ! Keep area fractions and other non-rate diagnostics out of this ledger.
  type soil_amounts
    real(wp) :: eff_ppt, qsurf, evap_1, evap_2, qperc_12, qintf_1, qbase_2, oflow_1, oflow_2
  end type

  type soil_result
    integer(i4b) :: status=soil_failed
    character(256) :: message=''
    type(soil_diagnostics) :: stats
    ! Payload is valid only for a successful or recovered interval.
    real(wp) :: dt                       ! days
    type(statev) :: state0, state1, dx_dt
    type(fluxes) :: flux                 ! mean rates (mm/day) and diagnostics
    type(soil_amounts) :: amount
    ! Endpoint flux partials only. No derivatives of the recovery map.
    type(fluxes), allocatable :: df_dS(:)
  end type

contains

  subroutine begin_soil_trial(base,trial)
    type(fuse_work), intent(in) :: base
    type(fuse_work), intent(out) :: trial
    ! Never copy observations, snow bands, routing buffers or run history.
    trial%par%param_adjust=base%par%param_adjust
    associate(d=>trial%par%param_derive, b=>base%par%param_derive)
      d%MAXTENS_1=b%MAXTENS_1
      d%MAXTENS_2=b%MAXTENS_2
      d%MAXFREE_1=b%MAXFREE_1
      d%MAXFREE_2=b%MAXFREE_2
      d%MAXTENS_1A=b%MAXTENS_1A
      d%MAXTENS_1B=b%MAXTENS_1B
      d%MAXFREE_2A=b%MAXFREE_2A
      d%MAXFREE_2B=b%MAXFREE_2B
      d%RTFRAC2=b%RTFRAC2
      d%QBSAT=b%QBSAT
      d%POWLAMB=b%POWLAMB
      d%MAXPOW=b%MAXPOW
    end associate
    trial%step%force=base%step%force
    trial%step%state0=base%step%state0
    if (allocated(base%adj%df_dS)) allocate(trial%adj%df_dS(size(base%adj%df_dS)))
    call reset_soil_trial(base,trial)
  end subroutine

  subroutine reset_soil_trial(base,trial)
    type(fuse_work), intent(in) :: base
    type(fuse_work), intent(inout) :: trial
    ! Restore even fields a particular RHS or Jacobian leaves untouched.
    trial%step%state1=base%step%state1
    trial%step%dx_dt=base%step%dx_dt
    trial%step%flux=base%step%flux
    if (allocated(trial%adj%df_dS)) trial%adj%df_dS(:)=base%adj%df_dS
  end subroutine

  subroutine finish_soil_trial(trial,dt,status,result)
    type(fuse_work), intent(inout) :: trial
    real(wp), intent(in) :: dt
    integer(i4b), intent(in) :: status
    type(soil_result), intent(inout) :: result
    result%status=status
    result%dt=dt
    result%state0=trial%step%state0
    result%state1=trial%step%state1
    result%dx_dt=trial%step%dx_dt
    result%flux=trial%step%flux
    ! Implicit Euler supplies endpoint rates. Recovery supplies corrected
    ! rates. An adaptive solver must supply means from its flux integrals.
    associate(a=>result%amount, f=>result%flux)
      a%eff_ppt=dt*f%eff_ppt
      a%qsurf=dt*f%qsurf
      a%evap_1=dt*f%evap_1
      a%evap_2=dt*f%evap_2
      a%qperc_12=dt*f%qperc_12
      a%qintf_1=dt*f%qintf_1
      a%qbase_2=dt*f%qbase_2
      a%oflow_1=dt*f%oflow_1
      a%oflow_2=dt*f%oflow_2
    end associate
    if (status==soil_converged) call move_alloc(trial%adj%df_dS,result%df_dS)
  end subroutine

  ! Soil state conversion does not define snow or interception fields.
  subroutine copy_soil_state(dest,src)
    type(statev), intent(inout) :: dest
    type(statev), intent(in) :: src
    dest%watr_1=src%watr_1
    dest%tens_1=src%tens_1
    dest%free_1=src%free_1
    dest%tens_1a=src%tens_1a
    dest%tens_1b=src%tens_1b
    dest%watr_2=src%watr_2
    dest%tens_2=src%tens_2
    dest%free_2=src%free_2
    dest%free_2a=src%free_2a
    dest%free_2b=src%free_2b
  end subroutine

  subroutine commit_soil_result(work,result)
    type(fuse_work), intent(inout) :: work
    type(soil_result), intent(in) :: result
    if (result%status/=soil_converged.and.result%status/=soil_recovered) return
    call copy_soil_state(work%step%state0,result%state0)
    call copy_soil_state(work%step%state1,result%state1)
    call copy_soil_state(work%step%dx_dt,result%dx_dt)
    work%step%flux=result%flux
    if (allocated(result%df_dS)) work%adj%df_dS=result%df_dS
  end subroutine

  ! Bridge to the existing output variables once per driver call, including
  ! failures. A tentative solve by itself never updates these globals.
  subroutine publish_soil_diagnostics(stats)
    use model_numerix, only: NUM_FUNCS, NUM_JACOBIAN, MAXNUM_ITERNS, &
                             NUMSUB_ACCEPT, NUMSUB_REJECT, NUMSUB_NOCONV
    type(soil_diagnostics), intent(in) :: stats
    NUM_FUNCS=stats%rhs_calls
    NUM_JACOBIAN=stats%jac_calls
    MAXNUM_ITERNS=stats%max_iterations
    NUMSUB_ACCEPT=stats%accepted
    NUMSUB_REJECT=stats%rejected
    NUMSUB_NOCONV=stats%nonconverged
  end subroutine
end module soil_integration_module

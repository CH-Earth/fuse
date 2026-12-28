module soil_evaluate_module
  use nrtype, only: wp
  use work_types, only: fuse_work
  use xtry_2_str_module, only: XTRY_2_STR
  use mod_derivs_diff_module, only: MOD_DERIVS_DIFF
  implicit none
  private
  public :: evaluate_soil

contains

  ! Instantaneous tendencies g(x) and optional state Jacobian dg/dx.
  ! The caller supplies parameters, forcing, effective precipitation and
  ! derivative workspace. This overwrites trial state1 and the soil fluxes
  ! in work. Use separate work for trials that must leave accepted data intact.
  ! Time integration, evaluation counters and acceptance belong to the caller.
  subroutine evaluate_soil(work, x, g, jac)
    type(fuse_work), intent(inout) :: work
    real(wp), intent(in) :: x(:)
    real(wp), intent(out) :: g(:)
    real(wp), intent(out), optional :: jac(:,:)

    call XTRY_2_STR(x, work%step%state1)
    call MOD_DERIVS_DIFF(work, g, jac)
  end subroutine evaluate_soil

end module soil_evaluate_module

! Test-only manufactured RHS. The production implicit solver is linked unchanged.
! Deliberately inexact Jacobians let us exercise backtracking and exhaustion
! deterministically, independently of the hydrological constitutive equations.
module MOD_DERIVS_DIFF_module
  use nrtype, only: wp
  use work_types, only: fuse_work
  implicit none
  private
  public :: MOD_DERIVS_DIFF, rhs_case, rhs_calls, jac_calls
  integer :: rhs_case = 0, rhs_calls = 0, jac_calls = 0

contains

  subroutine MOD_DERIVS_DIFF(fuseStruct, g_x, J_g)
    type(fuse_work), intent(inout) :: fuseStruct
    real(wp), intent(out) :: g_x(:)
    real(wp), optional, intent(out) :: J_g(:,:)

    rhs_calls = rhs_calls + 1
    g_x = 0._wp
    if (rhs_case /= 0) g_x(1) = 1._wp
    fuseStruct%step%flux%QSURF = 0._wp
    fuseStruct%step%flux%EFF_PPT = 0._wp
    fuseStruct%step%flux%EVAP_1 = 0._wp
    fuseStruct%step%flux%EVAP_2 = 0._wp
    fuseStruct%step%flux%QPERC_12 = 0._wp
    fuseStruct%step%flux%QBASE_2 = 0._wp
    fuseStruct%step%flux%QINTF_1 = 0._wp
    fuseStruct%step%flux%OFLOW_1 = 0._wp
    fuseStruct%step%flux%OFLOW_2 = 0._wp
    if (rhs_case == 4) then
      ! The best explicit endpoint overdraws both stores. Fluxes and RHS
      ! correspond so the real conservative clamp must return both to zero.
      fuseStruct%step%flux%EVAP_1 = .5_wp
      fuseStruct%step%flux%QPERC_12 = .5_wp
      fuseStruct%step%flux%QBASE_2 = 1._wp
      g_x = [-1._wp,-.5_wp]
    end if

    if (present(J_g)) then
      jac_calls = jac_calls + 1
      J_g = 0._wp
      select case (rhs_case)
      case (2) ! overshoot the root on the first Newton step
        if (jac_calls == 1) J_g(1,1) = 0.75_wp
      case (3) ! extremely slow progress, so iteration limit is exhausted
        J_g(1,1) = -1000._wp
      case (4)
        J_g(1,1) = -1000._wp
        J_g(2,2) = -1000._wp
      end select
    end if
  end subroutine MOD_DERIVS_DIFF

end module MOD_DERIVS_DIFF_module

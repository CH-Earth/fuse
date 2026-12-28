! Test-only manufactured RHS. The production implicit solver is linked unchanged.
! Deliberately inexact Jacobians let us exercise backtracking and exhaustion
! deterministically, independently of the hydrological constitutive equations.
module MOD_DERIVS_DIFF_module
  use nrtype, only: wp
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use work_types, only: fuse_work
  implicit none
  private
  public :: MOD_DERIVS_DIFF, rhs_case, rhs_calls, jac_calls, exact_at
  integer :: rhs_case = 0, rhs_calls = 0, jac_calls = 0, exact_at=100

contains

  subroutine MOD_DERIVS_DIFF(fuseStruct, g_x, J_g)
    type(fuse_work), intent(inout) :: fuseStruct
    real(wp), intent(out) :: g_x(:)
    real(wp), optional, intent(out) :: J_g(:,:)

    real(wp) :: u,l,d,du,dl,v(3)

    rhs_calls = rhs_calls + 1
    g_x = 0._wp
    if (rhs_case /= 0) g_x(1) = 1._wp
    fuseStruct%step%flux%QSURF = 0._wp
    fuseStruct%step%flux%EFF_PPT = g_x(1)
    fuseStruct%step%flux%EVAP_1 = 0._wp
    fuseStruct%step%flux%EVAP_2 = 0._wp
    fuseStruct%step%flux%QPERC_12 = 0._wp
    fuseStruct%step%flux%QBASE_2 = 0._wp
    fuseStruct%step%flux%QINTF_1 = 0._wp
    fuseStruct%step%flux%OFLOW_1 = 0._wp
    fuseStruct%step%flux%OFLOW_2 = 0._wp
    ! Only the rejected overshoot writes these otherwise untouched fields.
    if (rhs_case==2.and.fuseStruct%step%state1%WATR_1>51._wp) then
      fuseStruct%step%flux%PIN0=-777._wp
      fuseStruct%adj%df_dS(1)%PIN0=-888._wp
    endif
    if (rhs_case == 4) then
      ! The explicit endpoint overdraws both stores. The fallback must
      ! return the corrected state and matching mass-conserving fluxes.
      fuseStruct%step%flux%EFF_PPT = 0._wp
      fuseStruct%step%flux%EVAP_1 = .5_wp
      fuseStruct%step%flux%QPERC_12 = .5_wp
      fuseStruct%step%flux%QBASE_2 = 1._wp
      g_x = [-1._wp,-.5_wp]
    end if

    if (rhs_case == 8) g_x(1)=ieee_value(0._wp,ieee_quiet_nan)
    if (rhs_case == 14.and.present(J_g)) g_x(1)=ieee_value(0._wp,ieee_quiet_nan)
    if (rhs_case == 12 .and. rhs_calls>1) then
      g_x(1)=ieee_value(0._wp,ieee_quiet_nan)
      fuseStruct%step%flux%EFF_PPT=99._wp
    endif
    if (rhs_case == 9 .or. rhs_case == 13) then
      ! SAC-like feedback: drier groundwater increases percolation.
      u=fuseStruct%step%state1%WATR_1
      l=fuseStruct%step%state1%WATR_2
      d=.4_wp*u*(2._wp-l/100._wp)
      du=.4_wp*(2._wp-l/100._wp)
      dl=-.004_wp*u
      if (rhs_case==13) d=25._wp*d  ! stiff overdraw, exercise fallback
      fuseStruct%step%flux%EFF_PPT=10._wp
      fuseStruct%step%flux%QPERC_12=d
      fuseStruct%step%flux%QBASE_2=.1_wp*l
      g_x=[10._wp-d,d-.1_wp*l]
    endif
    if (rhs_case == 10) then
      ! Generic three-state conservative bidirectional exchanges and a
      ! linear outlet in each store. All states simultaneously interact.
      v=[fuseStruct%step%state1%TENS_1,fuseStruct%step%state1%FREE_1, &
         fuseStruct%step%state1%WATR_2]
      g_x=[.5_wp*(v(2)-v(1)),.5_wp*(v(1)+v(3)-2._wp*v(2)), &
           .5_wp*(v(2)-v(3))]-.1_wp*v
    endif
    fuseStruct%step%dx_dt%WATR_1=g_x(1)
    if (allocated(fuseStruct%adj%df_dS)) fuseStruct%adj%df_dS(1)%QPERC_12=77._wp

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
      case (6,13) ! singular residual Jacobian (zero first row for dt=1)
        J_g(1,1)=1._wp
      case (7) ! exact Newton direction becomes available only at the final iteration
        if (jac_calls < exact_at) J_g(1,1)=-1000._wp
      case (9)
        J_g(1,:)=[-du,-dl]
        J_g(2,:)=[du,dl-.1_wp]
      case (10)
        J_g(1,:)=[-.6_wp,.5_wp,0._wp]
        J_g(2,:)=[.5_wp,-1.1_wp,.5_wp]
        J_g(3,:)=[0._wp,.5_wp,-.6_wp]
      case (15) ! Break the Jacobian only after the first half-step.
        if (fuseStruct%step%state0%watr_1>50._wp) J_g(1,1)=ieee_value(0._wp,ieee_quiet_nan)
      case (11)
        J_g(1,1)=ieee_value(0._wp,ieee_quiet_nan)
      end select
    end if
  end subroutine MOD_DERIVS_DIFF

end module MOD_DERIVS_DIFF_module

module QPERCOLATE_DIFF_module

  implicit none

  private
  public :: QPERCOLATE_DIFF

contains

  SUBROUTINE QPERCOLATE_DIFF(fuseStruct, want_dflux)
  ! ---------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2007
  ! Modified by Martyn Clark to create a differentiable model, 12/25
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Computes the percolation from the upper soil layer to the lower soil layer
  ! ---------------------------------------------------------------------------------------
  USE nrtype                                            ! variable types, etc.
  USE work_types, only: fuse_work                       ! fuse work type
  USE model_defn                                        ! model definition structure
  USE model_defnames                                    ! model definition names
  use smoothers, only : sfrac, dsfrac, smooth_power, power_eps
  IMPLICIT NONE
  ! input-output
  type(fuse_work), intent(inout)         :: fuseStruct  ! fuse work structure
  logical(lgt), intent(in), optional     :: want_dflux  ! if we want flux derivatives
  ! internal
  logical(lgt)                           :: comp_dflux  ! flag to compute flux derivatives
  integer(i4b)                           :: iState      ! state index
  real(wp)                               :: phi         ! smoothed fraction of free water
  real(wp)                               :: dphi_dx     ! derivative in smoothed fraction of free water
  real(wp)                               :: response, dresponse_dx
  real(wp)                               :: dqperc_dx   ! derivative of percolation fux w.r.t. water state
  REAL(WP)                               :: LZ_PD       ! lower zone percolation demand
  real(wp), parameter                    :: ms=1.e-4_wp ! smoothing in sfrac(smax) function
  ! ---------------------------------------------------------------------------------------
  ! associate variables with elements of data structure
  associate(&
   TSTATE => fuseStruct%step%state1       , &  ! trial state variables (end of step)
   M_FLUX => fuseStruct%step%flux         , &  ! fluxes
   dfx_dS => fuseStruct%adj%df_dS         , &  ! deriv in fluxes w.r.t. states
   MPARAM => fuseStruct%par%param_adjust  , &  ! adjustable model parameters
   DPARAM => fuseStruct%par%param_derive    &  ! derived model parameters
   ) ! (associate)
  ! ---------------------------------------------------------------------------------------

  ! check the need to compute flux derivatives
  comp_dflux = .false.; if(present(want_dflux)) comp_dflux = want_dflux

  ! ---------------------------------------------------------------------------------------
  SELECT CASE(SMODL%iQPERC)

   ! --------------------------------------------------------------------------------------
   ! upper zone control
   ! --------------------------------------------------------------------------------------
   CASE(iopt_perc_w2sat, iopt_perc_f2sat)
  
     ! short-cuts
     associate(k=>MPARAM%PERCRTE, c=>MPARAM%PERCEXP)
 
      select case(SMODL%iQPERC)
       case(iopt_perc_w2sat)
        ! Total storage already has a physical upper bound.
        call smooth_power(TSTATE%WATR_1/MPARAM%MAXWATR_1, c, power_eps, response, dresponse_dx)
        if(comp_dflux) dqperc_dx = k*dresponse_dx/MPARAM%MAXWATR_1
       case(iopt_perc_f2sat)
        ! Outside the differentiable allowlist. Preserve the free-water law.
        phi = sfrac(TSTATE%FREE_1, DPARAM%MAXFREE_1, ms)
        response = phi**c
        if(comp_dflux)then
          dphi_dx = dsfrac(TSTATE%FREE_1, DPARAM%MAXFREE_1, ms)
          dqperc_dx = k*c*phi**(c - 1._wp)*dphi_dx
        endif
      end select
      M_FLUX%QPERC_12 = k*response

      if(comp_dflux)then
      ! populate derivative vector
      do iState=1,nState
       select case(cState(iState)%iSNAME)
        case (iopt_FREE_1); dfx_dS(iState)%QPERC_12 = dqperc_dx ! exists if separate free tank
        case (iopt_WATR_1); dfx_dS(iState)%QPERC_12 = dqperc_dx ! exists if one state in the upper layer
       end select  ! no default needed
      end do ! looping through states

     endif  ! if computing derivatives
  
     end associate

   ! --------------------------------------------------------------------------------------
   ! lower zone control
   ! --------------------------------------------------------------------------------------
   CASE(iopt_perc_lower) ! perc defined by moisture content in lower layer (SAC)
    
    ! ----- compute flux ----------------------------------------------------------------
    LZ_PD = 1._WP + MPARAM%SACPMLT*(1._WP - TSTATE%WATR_2/MPARAM%MAXWATR_2)**MPARAM%SACPEXP
    M_FLUX%QPERC_12 = DPARAM%QBSAT*LZ_PD * (TSTATE%FREE_1/DPARAM%MAXFREE_1)

    ! ----- compute derivatives ---------------------------------------------------------------------
    if(comp_dflux) stop "qpercolate: derivatives for iopt_perc_lower not implemented yet"

   CASE DEFAULT; stop "qpercolate: SMODL%iQPERC must be iopt_perc_f2sat, iopt_perc_w2sat, or iopt_perc_lower"
  END SELECT
  ! --------------------------------------------------------------------------------------

  end associate  ! end association with variables in the data structures
  END SUBROUTINE QPERCOLATE_DIFF

end module QPERCOLATE_DIFF_module

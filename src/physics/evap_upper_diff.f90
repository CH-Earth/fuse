module EVAP_UPPER_DIFF_module

  implicit none

  private
  public :: EVAP_UPPER_DIFF

contains

  SUBROUTINE EVAP_UPPER_DIFF(fuseStruct, want_dflux)
  ! -------------------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2007
  ! Modified by Martyn Clark to create a differentiable model, 12/25
  ! -------------------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Computes evaporation from the upper soil layer
  ! -------------------------------------------------------------------------------------------------
  USE nrtype                                            ! variable types, etc.
  USE work_types, only: fuse_work                       ! fuse work type
  USE model_defn                                        ! model definition structure
  USE model_defnames                                    ! model definition names
  use smoothers, only : smooth_fraction, evap_eps      ! normalized softplus fraction and width
  IMPLICIT NONE
  ! input-output
  type(fuse_work), intent(inout)         :: fuseStruct  ! fuse work structure
  logical(lgt), intent(in), optional     :: want_dflux  ! if we want flux derivatives
  ! local variables
  logical(lgt)                           :: comp_dflux  ! flag to compute flux derivatives
  integer(i4b)                           :: iState      ! state index
  real(wp)                               :: phi         ! smoothed fraction of total tension storage [0,1]
  real(wp)                               :: phi_1a      ! smoothed fraction of primary tension storage [0,1]
  real(wp)                               :: phi_1b      ! smoothed fraction of secondary tension storage [0,1]
  real(wp)                               :: maxRate     ! maximum forcing
  real(wp)                               :: maxRate_1a  ! maximum forcing for the primary tension tank
  real(wp)                               :: maxRate_1b  ! maximum forcing for the secondary tension tank
  real(wp)                               :: dphi_dz     ! derivative w.r.t. dimensionless storage
  real(wp)                               :: dphi_dx     ! derivative w.r.t. storage
  real(wp)                               :: devap_dx    ! derivative in evaporation w.r.t. storage
  ! -------------------------------------------------------------------------------------------------
  ! associate variables with elements of data structure
  associate(&
   TSTATE => fuseStruct%step%state1       , &  ! trial state variables (end of step)
   MFORCE => fuseStruct%step%force        , &  ! model forcing data
   M_FLUX => fuseStruct%step%flux         , &  ! fluxes
   dfx_dS => fuseStruct%adj%df_dS         , &  ! deriv in fluxes w.r.t. states
   MPARAM => fuseStruct%par%param_adjust  , &  ! adjustable model parameters
   DPARAM => fuseStruct%par%param_derive    &  ! derived model parameters
   ) ! (associate)
  ! -------------------------------------------------------------------------------------------------

  ! check the need to compute flux derivatives
  comp_dflux = .false.; if(present(want_dflux)) comp_dflux = want_dflux

  ! ---------------------------------------------------------------------------------------
  SELECT CASE(SMODL%iARCH1)  ! upper layer architecture

   ! --------------------------------------------------------------------------------------
   CASE(iopt_tension2_1) ! tension storage sub-divided into recharge and excess
   ! --------------------------------------------------------------------------------------
 
    ! calculate the smoothed fraction of tension storage (NOTE: use WATR_1)
    call smooth_fraction(TSTATE%TENS_1A/DPARAM%MAXTENS_1A, evap_eps, phi_1a, dphi_dz)
    call smooth_fraction(TSTATE%TENS_1B/DPARAM%MAXTENS_1B, evap_eps, phi_1b, dphi_dz)
    
    ! calculate the maximum evap rate for the storage
    SELECT CASE(SMODL%iESOIL)
     CASE(iopt_sequential)
      maxrate_1a = MFORCE%PET
      maxrate_1b = MFORCE%PET - MFORCE%PET*phi_1a
     CASE(iopt_rootweight)
      maxrate_1a = MFORCE%PET * MPARAM%RTFRAC1
      maxrate_1b = MFORCE%PET * DPARAM%RTFRAC2
     CASE DEFAULT; stop "evap_upper: SMODL%iESOIL must be either iopt_sequential or iopt_rootweight"
    END SELECT

    ! ----- compute flux ----------------------------------------------------------------  
    M_FLUX%EVAP_1A = maxrate_1a*phi_1a
    M_FLUX%EVAP_1B = maxrate_1b*phi_1b
    M_FLUX%EVAP_1  = M_FLUX%EVAP_1A + M_FLUX%EVAP_1B

    ! ----- compute derivatives ---------------------------------------------------------------------
    if(comp_dflux) stop "evap_upper: derivatives for iopt_tension2_1 not implemented yet"

   ! --------------------------------------------------------------------------------------
   CASE(iopt_tension1_1,iopt_onestate_1)   ! single tension store or single state
   ! --------------------------------------------------------------------------------------
 
    ! zero fluxes not used
    M_FLUX%EVAP_1A = 0._wp
    M_FLUX%EVAP_1B = 0._wp

    select case(SMODL%iARCH1)
     case(iopt_tension1_1)
      call smooth_fraction(TSTATE%TENS_1/DPARAM%MAXTENS_1, evap_eps, phi, dphi_dz)
     case(iopt_onestate_1) ! NOTE: use WATR_1
      call smooth_fraction(TSTATE%WATR_1/DPARAM%MAXTENS_1, evap_eps, phi, dphi_dz)
    end select ! no need for default because checked above

    ! calculate the maximum evap rate for the upper layer
    SELECT CASE(SMODL%iESOIL)
     CASE(iopt_sequential); maxRate = MFORCE%PET
     CASE(iopt_rootweight); maxRate = MFORCE%PET*MPARAM%RTFRAC1
     CASE DEFAULT; stop "evap_upper: SMODL%iESOIL must be either iopt_sequential or iopt_rootweight"
    END SELECT  ! (evaporation schemes)

    ! ----- compute flux ----------------------------------------------------------------
    M_FLUX%EVAP_1  = maxRate*phi 

    ! ----- compute derivatives ---------------------------------------------------------
    if(comp_dflux)then
     
     ! Chain the dimensionless derivative to physical storage.
     dphi_dx = dphi_dz/DPARAM%MAXTENS_1

     ! Differentiate the evaporation flux at fixed maximum rate.
     devap_dx = maxRate*dphi_dx
    
     ! populate derivative vector 
     do iState=1,nState
      select case(cState(iState)%iSNAME)
       case (iopt_TENS_1); dfx_dS(iState)%EVAP_1 = devap_dx ! exists if one tension tank
       case (iopt_WATR_1); dfx_dS(iState)%EVAP_1 = devap_dx ! exists if one state in the upper layer
      end select  ! no default needed
     end do ! looping through states

    endif  ! if computing derivatives

   CASE DEFAULT; stop "evap_upper: SMODL%iARCH1 must be iopt_tension2_1, iopt_tension1_1, or iopt_onestate_1"
  END SELECT  ! (upper-layer architecture)


  end associate  ! end association with variables in the data structures
  END SUBROUTINE EVAP_UPPER_DIFF

end module EVAP_UPPER_DIFF_module

module QTIMEDELAY_module

  implicit none

  private
  public :: QTIMEDELAY

contains

  SUBROUTINE QTIMEDELAY(info, MPARAM, DPARAM, FUTURE, ierr, message)
  ! ---------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2007, modified 08/2026 to use new data structures
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Computes the fraction of runoff in future time steps
  ! ---------------------------------------------------------------------------------------
  
  ! data types
  use nrtype                                            ! variable types, etc.
  use info_types,       only: fuse_info
  use multiparam_types, only: PARADJ            
  use multiparam_types, only: PARDVD
  
  ! model options
  USE model_defn                                        ! model definition structure
  USE model_defnames
  
  ! recipes
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  USE nr, ONLY : gammp                                  ! interface for the incomplete gamma function
  
  IMPLICIT NONE
  
  ! dummies
  type(fuse_info)      , intent(in)     :: info
  type(PARADJ)         , intent(in)     :: MPARAM      ! adjustable model parameters (time delay) 
  type(PARDVD)         , intent(inout)  :: DPARAM      ! derived model parameters (FRAC_FUTURE, )
  real(wp), allocatable, intent(inout)  :: FUTURE(:,:,:) ! retained delay bins, local x, local y
  
  integer(i4b)     , intent(out)        :: ierr
  character(*)     , intent(out)        :: message
  
  ! locals
  INTEGER(I4B)                          :: NTDH        ! maximum number of future time steps
  ! Both distributions have arithmetic mean TIMEDELAY and CV = 1/sqrt(ALPHA).
  real(wp), parameter :: ALPHA = 2.5_wp                    ! gamma shape
  real(wp), parameter :: sigma2 = log(1._wp + 1._wp/ALPHA) ! lognormal log variance
  real(wp) :: ALAMB                                        ! gamma rate
  real(wp) :: meanlog                                      ! lognormal log mean
  INTEGER(I4B)                          :: JTIM        ! (loop through future time steps)
  REAL(WP)                              :: TFUTURE     ! future time (units of days)
  REAL(WP)                              :: CUMPROB     ! cumulative probability at JTIM
  REAL(WP)                              :: PSAVE       ! cumulative probability at JTIM-1
  INTEGER(I4B)                          :: ISTAT
  ! ---------------------------------------------------------------------------------------
  ierr = 0
  message = "QTIMEDELAY/"
  
  ! Compute the number of routing bins from the maximum routing horizon and the forcing timestep, both expressed in days.
  NTDH = CEILING(TDH_MAX / info%time%deltim_days, KIND=I4B)
  
  IF (NTDH < 2) THEN
    MESSAGE = trim(message)//'at least two routing bins are required'
    IERR = 100; RETURN
  END IF
  
  ! Allocate or resize runoff fractions
  if (allocated(DPARAM%FRAC_FUTURE)) then
    if (size(DPARAM%FRAC_FUTURE) /= NTDH) deallocate(DPARAM%FRAC_FUTURE)
  end if
  
  if (.not. allocated(DPARAM%FRAC_FUTURE)) then
    allocate(DPARAM%FRAC_FUTURE(NTDH), stat=istat)
    if (istat /= 0) then
      message = trim(message)//'cannot allocate DPARAM%FRAC_FUTURE'
      ierr = 100; return
    end if
  end if
  
  SELECT CASE(SMODL%iQ_TDH)
  
    CASE (iopt_rout_gamma, iopt_rout_lognm)
    
      ! Check finiteness separately to avoid comparing NaN when traps are enabled.
      if (.not. ieee_is_finite(MPARAM%TIMEDELAY)) then
        message = trim(message)//'TIMEDELAY must be finite'
        ierr = 100
        return
      end if
      if (MPARAM%TIMEDELAY <= 0._wp) then
        message = trim(message)//'TIMEDELAY must be positive'
        ierr = 100
        return
      end if

      if (SMODL%iQ_TDH == iopt_rout_lognm) then
        meanlog = log(MPARAM%TIMEDELAY) - 0.5_wp*sigma2
      else
        ALAMB = ALPHA/MPARAM%TIMEDELAY
      end if
      NTDH  = SIZE(DPARAM%FRAC_FUTURE)                           ! maximum number of future time steps
      
      PSAVE = 0._wp
     
      do JTIM = 1, NTDH
     
        TFUTURE = real(JTIM,wp) * info%time%deltim_days
        if (SMODL%iQ_TDH == iopt_rout_lognm) then
          CUMPROB = 0.5_wp*erfc((meanlog-log(TFUTURE))/sqrt(2._wp*sigma2))
        else
          CUMPROB = GAMMP(ALPHA, ALAMB*TFUTURE)
        end if
     
        DPARAM%FRAC_FUTURE(JTIM) = max(0._wp, CUMPROB - PSAVE)
        PSAVE = CUMPROB
        
        !WRITE(*,'(3(F11.5))') TFUTURE, DPARAM%FRAC_FUTURE(JTIM), CUMPROB 
        
        if (CUMPROB >= 0.999_wp) exit
     
      end do
     
      DPARAM%NTDH_NEED = MIN(JTIM,NTDH) ! DO counter is NTDH+1 on exhaustion
     
      ! make sure enough probability mass was captured
      if (CUMPROB < 0.99_wp) then
        message = trim(message)//'not enough bins in dparam%frac_future'
        ierr = 100; return
      end if
     
      ! renormalize retained routing fractions
      DPARAM%FRAC_FUTURE(1:DPARAM%NTDH_NEED) = DPARAM%FRAC_FUTURE(1:DPARAM%NTDH_NEED) / &
                                           sum(DPARAM%FRAC_FUTURE(1:DPARAM%NTDH_NEED))
     
    CASE (iopt_no_routing) ! no routing
    
      NTDH                       = SIZE(DPARAM%FRAC_FUTURE)
      DPARAM%NTDH_NEED           = 2
      DPARAM%FRAC_FUTURE(1)      = 1._WP
      DPARAM%FRAC_FUTURE(2:NTDH) = 0._WP
   
    CASE DEFAULT       ! check for nerrors
      message=trim(message)//"SMODL%iQ_TDH must be rout_gamma, rout_lognm or no_routing"
      ierr=100; return
  
  END SELECT

  ! The kernel is shared for this parameter set; each local land unit has
  ! its own rolling history. Q_OVERLAND uses only the retained bins
  ! (USE_NTDH_NEED), so do not allocate the entire maximum horizon per cell.
  ! A new evaluation may have a different support or local domain shape.
  if (allocated(FUTURE)) then
    if (any(shape(FUTURE) /= [DPARAM%NTDH_NEED, info%space%nx_local, info%space%ny_local])) deallocate(FUTURE)
  end if

  if (.not. allocated(FUTURE)) then
    allocate(FUTURE(DPARAM%NTDH_NEED, info%space%nx_local, info%space%ny_local), stat=istat)
    if (istat /= 0) then
      message = trim(message)//'cannot allocate per-cell FUTURE'
      ierr = 100; return
    end if
  end if

  ! Cold start of every independent evaluation, not at chunk boundaries.
  FUTURE = 0._wp
  ! ---------------------------------------------------------------------------------------
  END SUBROUTINE QTIMEDELAY

end module QTIMEDELAY_module

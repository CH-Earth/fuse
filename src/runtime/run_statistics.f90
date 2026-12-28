module run_statistics

  use nrtype,      only: i4b, wp, lgt
  use info_types,  only: fuse_info
  use work_types,  only: fuse_work
  use domain_types,only: domain_data

  use fuse_globaldata, only: isPrint

  implicit none
  private

  public :: accumulate_numerical_stats
  public :: finalize_numerical_stats
  public :: compute_performance_stats

contains

  SUBROUTINE compute_performance_stats(info, work, domain, ierr,message)
  ! ---------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2007
  ! Modified by Nans Addor to deal with NA values in QOBS, 2016
  ! Modified by Cyril Thébault to allow different metrics as objective function, 2024
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Computes summary statistics from model simulations
  ! ---------------------------------------------------------------------------------------
  ! Modules Modified:
  ! -----------------
  ! MODULE multistats -- summary statistics stored in MODULE multistats
  ! ---------------------------------------------------------------------------------------
  USE nrtype                                            ! variable types, etc.
  USE fuse_fileManager,only: METRIC, TRANSFO            ! metric and transformation requested in the filemanager
  ! FUSE modules
  USE metrics                                           ! available metrics and transformations
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  USE time_windows_module, only: time_boundary_tolerance
  USE multiforce, only: NA_VALUE                        ! model forcing structure (temporally constant)

  IMPLICIT NONE

  ! input/output
  type(fuse_info),   intent(in)          :: info        ! domain info
  type(fuse_work),   intent(inout)       :: work        ! work structures that depend on npar/nState
  type(domain_data), intent(inout)       :: domain      ! data for the full domain

  integer(i4b)     , intent(out)         :: ierr
  character(*)     , intent(out)         :: message

  ! internal
  INTEGER(I4B)                           :: NS          ! number of samples
  INTEGER(I4B)                           :: iModel      ! index on model time axis
  INTEGER(I4B)                           :: iModelEval  ! index in model evaluation array
  INTEGER(I4B)                           :: iQobs       ! index on q_obs time axis
  INTEGER(I4B)                           :: iSample     ! index in evaluation sample
  REAL(WP), DIMENSION(:), ALLOCATABLE    :: QOBS        ! observed runoff - whole time series
  REAL(WP), DIMENSION(:), ALLOCATABLE    :: QOBS_AVAIL  ! observed runoff - only time steps with QOBS available
  INTEGER(I4B)                           :: NUM_AVAIL   ! number of time steps with QOBS available
  LOGICAL(LGT),DIMENSION(:), ALLOCATABLE :: QOBS_MASK   ! boolean: is QOBS available?
  REAL(WP), DIMENSION(:), ALLOCATABLE    :: QSIM        ! simulated runoff - whole time series
  REAL(WP), DIMENSION(:), ALLOCATABLE    :: QSIM_AVAIL  ! simulated runoff - only time steps with QOBS available
  REAL(WP), DIMENSION(:), ALLOCATABLE    :: DOBS        ! observed runoff anomalies
  REAL(WP), DIMENSION(:), ALLOCATABLE    :: DSIM        ! simulated runoff anomalies
  REAL(WP)                               :: XB_OBS      ! mean observed runoff
  REAL(WP)                               :: XB_SIM      ! mean simulated runoff
  REAL(WP)                               :: SS_OBS      ! sum of squared observed runoff anomalies
  REAL(WP)                               :: SS_SIM      ! sum of squared simulated runoff anomalies
  REAL(WP)                               :: SS_LOBS     ! sum of squared lagged differences in observed runoff
  REAL(WP)                               :: SS_LSIM     ! sum of squared lagged differences in simulated runoff
  REAL(WP)                               :: NO_ZERO     ! avoid divide by zero
  REAL(WP)                               :: tolerance   ! tolerance for time-bound comparisons
  REAL(WP)                               :: obs_start   ! start of current q_obs interval
  REAL(WP)                               :: obs_end     ! end of current q_obs interval
  REAL(WP)                               :: obs_duration ! duration of current q_obs interval
  REAL(WP)                               :: model_duration ! accumulated duration of selected model intervals
  REAL(WP)                               :: qsim_sum    ! duration-weighted simulated streamflow
  character(len=256)                     :: cmessage    ! error message of downwind routine

  ierr = 0
  message = 'compute_performance_stats/' 

  ! ---------------------------------------------------------------------------------------
  ! (1) PRELIMINARIES
  ! ---------------------------------------------------------------------------------------

  ! define sample size on the native q_obs evaluation axis
  NS = size(work%obs%q_eval,2)

  ! allocate space for observed and simulated runoff
  ALLOCATE(QOBS(NS),QOBS_MASK(NS),QSIM(NS),STAT=IERR)

  if (ierr /= 0)then
    message=trim(message)//'PROBLEM ALLOCATING SPACE'
    return
  endif

  ! extract observed streamflow on its native evaluation axis
  QOBS(:) = work%obs%q_eval(1,:)

  ! use the same tolerance as the time-axis alignment checks
  tolerance = time_boundary_tolerance(max(maxval(abs(info%time%jdate_bounds)), &
                                          maxval(abs(info%qobs_time%jdate_bounds))))

  ! start from the first model interval in the evaluation period
  iModel = info%time%eval_beg

  if (.not. info%qobs_time%aggregate_sim) then

    ! direct comparison when model and q_obs have the same temporal resolution
    do iSample = 1, NS

      iQobs = info%qobs_time%eval_beg + iSample - 1 ! index on complete q_obs axis

      ! find the model interval matching the current q_obs interval
      do while (iModel <= info%time%eval_end)

        if (abs(info%time%jdate_bounds(1,iModel) - &
                info%qobs_time%jdate_bounds(1,iQobs)) <= tolerance .and. &
            abs(info%time%jdate_bounds(2,iModel) - &
                info%qobs_time%jdate_bounds(2,iQobs)) <= tolerance) exit

        iModel = iModel + 1

      enddo

      if (iModel > info%time%eval_end) then
        message=trim(message)//'unable to match q_obs interval to model evaluation interval'
        ierr=10; return
      endif

      iModelEval = iModel - info%time%eval_beg + 1 ! index in persistent evaluation array
      QSIM(iSample) = work%obs%qsim_eval(iModelEval)

      iModel = iModel + 1

    enddo

  else

    ! aggregate simulated streamflow to the native q_obs intervals
    do iSample = 1, NS

      iQobs = info%qobs_time%eval_beg + iSample - 1 ! index on complete q_obs axis
      obs_start = info%qobs_time%jdate_bounds(1,iQobs)
      obs_end   = info%qobs_time%jdate_bounds(2,iQobs)
      obs_duration = obs_end - obs_start

      ! skip model intervals ending before the current q_obs interval
      do while (iModel <= info%time%eval_end)

        if (info%time%jdate_bounds(2,iModel) > obs_start + tolerance) exit
        iModel = iModel + 1

      enddo

      if (iModel > info%time%eval_end .or. &
          abs(info%time%jdate_bounds(1,iModel) - obs_start) > tolerance) then
        message=trim(message)//'unable to find start of q_obs interval on model time axis'
        ierr=10; return
      endif

      qsim_sum = 0._wp
      model_duration = 0._wp

      ! accumulate complete model intervals within the current q_obs interval
      do while (iModel <= info%time%eval_end)

        if (info%time%jdate_bounds(1,iModel) >= obs_end - tolerance) exit

        if (info%time%jdate_bounds(2,iModel) > obs_end + tolerance) then
          message=trim(message)//'model interval extends beyond q_obs interval'
          ierr=10; return
        endif

        iModelEval = iModel - info%time%eval_beg + 1 ! index in persistent evaluation array

        qsim_sum = qsim_sum + work%obs%qsim_eval(iModelEval) * &
                    (info%time%jdate_bounds(2,iModel) - info%time%jdate_bounds(1,iModel))

        model_duration = model_duration + &
                         (info%time%jdate_bounds(2,iModel) - info%time%jdate_bounds(1,iModel))

        iModel = iModel + 1

      enddo

      ! selected model intervals must cover the complete q_obs interval
      if (abs(model_duration - obs_duration) > tolerance) then
        message=trim(message)//'model intervals do not completely cover q_obs interval'
        ierr=10; return
      endif

      QSIM(iSample) = qsim_sum / obs_duration

    enddo

  endif

  ! The mask is defined by observations alone (NetCDF reader normalizes
  ! declared missing observations and NaN). Invalid simulations cannot
  ! change the evaluation sample or silently improve the objective.
  QOBS_MASK = QOBS /= REAL(NA_VALUE, KIND(WP))
  NUM_AVAIL = COUNT(QOBS_MASK)
  if(isPrint)then
    PRINT *, 'Number of time steps in evaluation period (EP) = ', NS
    PRINT *, 'Number of time steps with observed streamflow in EP = ', NUM_AVAIL
  endif

  ! Reset every performance statistic on every evaluation, including
  ! no-data forward runs and undefined individual metrics.
  work%run%stats%QOBS_MEAN = invalid_metric()
  work%run%stats%QSIM_MEAN = invalid_metric()
  work%run%stats%QOBS_CVAR = invalid_metric()
  work%run%stats%QSIM_CVAR = invalid_metric()
  work%run%stats%QOBS_LAG1 = invalid_metric()
  work%run%stats%QSIM_LAG1 = invalid_metric()
  work%run%stats%RAW_RMSE = invalid_metric()
  work%run%stats%LOG_RMSE = invalid_metric()
  work%run%stats%NASH_SUTT = invalid_metric()
  work%run%stats%KGE = invalid_metric()
  work%run%stats%KGEP = invalid_metric()
  work%run%stats%MAE = invalid_metric()
  work%run%stats%METRIC_VAL = invalid_metric()

  if (.not.all(ieee_is_finite(QSIM))) then
    message=trim(message)//'nonfinite simulated flow in evaluation period'
    ierr=10; return
  endif
  if (any(QSIM < 0._wp)) then
    message=trim(message)//'negative simulated flow in evaluation period'
    ierr=10; return
  endif

  if (NUM_AVAIL == 0) then
    print *, 'No observed streamflow data; performance statistics undefined'
  else
    QOBS_AVAIL=pack(QOBS,QOBS_MASK)
    QSIM_AVAIL=pack(QSIM,QOBS_MASK)
    if (.not.all(ieee_is_finite(QOBS_AVAIL))) then
      message=trim(message)//'nonfinite observed flow not declared missing'
      ierr=10; return
    endif
    if (any(QOBS_AVAIL < 0._wp)) then
      message=trim(message)//'negative observed flow not declared missing'
      ierr=10; return
    endif

    ! Preserve the historical ancillary CV and lag-1 definitions (including
    ! their offset and packed-row convention), but avoid degenerate divisions.
    XB_OBS=sum(QOBS_AVAIL)/real(NUM_AVAIL,wp)
    XB_SIM=sum(QSIM_AVAIL)/real(NUM_AVAIL,wp)
    NO_ZERO=XB_OBS/100._wp
    DOBS=QOBS_AVAIL-XB_OBS
    DSIM=QSIM_AVAIL-XB_SIM
    SS_OBS=dot_product(DOBS,DOBS)
    SS_SIM=dot_product(DSIM,DSIM)
    work%run%stats%QOBS_MEAN=XB_OBS
    work%run%stats%QSIM_MEAN=XB_SIM
    if (NUM_AVAIL > 1) then
      if (XB_OBS+NO_ZERO > 0._wp) &
        work%run%stats%QOBS_CVAR=sqrt(SS_OBS/real(NUM_AVAIL-1,wp))/(XB_OBS+NO_ZERO)
      if (XB_SIM+NO_ZERO > 0._wp) &
        work%run%stats%QSIM_CVAR=sqrt(SS_SIM/real(NUM_AVAIL-1,wp))/(XB_SIM+NO_ZERO)
      SS_LOBS=dot_product(DOBS(2:NUM_AVAIL),DOBS(1:NUM_AVAIL-1))
      SS_LSIM=dot_product(DSIM(2:NUM_AVAIL),DSIM(1:NUM_AVAIL-1))
      if (SS_OBS > 0._wp) work%run%stats%QOBS_LAG1=SS_LOBS/(sqrt(SS_OBS*SS_OBS)+NO_ZERO)
      if (SS_SIM > 0._wp) work%run%stats%QSIM_LAG1=SS_LSIM/(sqrt(SS_SIM*SS_SIM)+NO_ZERO)
    endif

    ! Summary statistics are raw, except the separately named log RMSE.
    work%run%stats%RAW_RMSE = stored_score(get_RMSE(QOBS_AVAIL,QSIM_AVAIL,'1'))
    work%run%stats%LOG_RMSE = stored_score(get_RMSE(QOBS_AVAIL,QSIM_AVAIL,'log'))
    work%run%stats%NASH_SUTT = stored_score(get_NSE(QOBS_AVAIL,QSIM_AVAIL,'1'))
    work%run%stats%KGE = stored_score(get_KGE(QOBS_AVAIL,QSIM_AVAIL,'1'))
    work%run%stats%KGEP = stored_score(get_KGEP(QOBS_AVAIL,QSIM_AVAIL,'1'))
    work%run%stats%MAE = stored_score(get_MAE(QOBS_AVAIL,QSIM_AVAIL,'1'))

    ! The selected objective, unlike the raw summaries, honors TRANSFO.
    work%run%stats%METRIC_VAL = stored_score(get_metric(METRIC,QOBS_AVAIL,QSIM_AVAIL,TRANSFO))
  endif

  if (.not.ieee_is_finite(work%run%stats%METRIC_VAL)) &
    print *, 'Selected objective is undefined: ',trim(METRIC),' / ',trim(TRANSFO)

  if(isPrint)then
    PRINT *, 'NSE = ',          work%run%stats%NASH_SUTT
    PRINT *, 'KGE = ',          work%run%stats%KGE
    PRINT *, 'KGEP = ',         work%run%stats%KGEP
    PRINT *, 'MAE = ',          work%run%stats%MAE
    PRINT *, 'RAW_RMSE = ',     work%run%stats%RAW_RMSE
    PRINT *, 'LOG_RMSE = ',     work%run%stats%LOG_RMSE
    PRINT *, 'METRIC_VAL [Metric:',METRIC,' / Transfo:',TRANSFO,'] =',   work%run%stats%METRIC_VAL
  endif
 
  contains
    real(wp) function stored_score(value) result(score)
      real(wp), intent(in) :: value
      score=invalid_metric()
      if (.not.ieee_is_finite(value)) return
      if (abs(value)>real(huge(0._MSP),wp)) return
      score=value
    end function stored_score

  END SUBROUTINE compute_performance_stats
 
  ! ----------------------------------------------------------------------------------------
  ! ----------------------------------------------------------------------------------------
  ! ----------------------------------------------------------------------------------------

  subroutine accumulate_numerical_stats(work)
  USE model_numerix, only: NUM_FUNCS, NUM_JACOBIAN, NUMSUB_ACCEPT, NUMSUB_REJECT, NUMSUB_NOCONV
  USE model_numerix, only: MAXNUM_ITERNS, ORD_NSUBS, PRB_NSUBS
  IMPLICIT NONE
  type(fuse_work), intent(inout)    :: work  ! structures that depend on nState/nPar
  ! ----------------------------------------------------------------------------------------
  ! compute numerical stats
  work%run%stats%NUM_FUNCS     = work%run%stats%NUM_FUNCS     + REAL(NUM_FUNCS, KIND(WP))     ! number of function calls
  work%run%stats%NUM_JACOBIAN  = work%run%stats%NUM_JACOBIAN  + REAL(NUM_JACOBIAN, KIND(WP))  ! number of times Jacobian is calculated
  work%run%stats%NUMSUB_ACCEPT = work%run%stats%NUMSUB_ACCEPT + REAL(NUMSUB_ACCEPT, KIND(WP)) ! number of sub-steps accepted (taken)
  work%run%stats%NUMSUB_REJECT = work%run%stats%NUMSUB_REJECT + REAL(NUMSUB_REJECT, KIND(WP)) ! number of sub-steps tried but rejected
  work%run%stats%NUMSUB_NOCONV = work%run%stats%NUMSUB_NOCONV + REAL(NUMSUB_NOCONV, KIND(WP)) ! number of sub-steps tried that did not converge
  ! compute maximum number of iterations
  IF (MAXNUM_ITERNS > work%run%stats%MAXNUM_ITERNS) work%run%stats%MAXNUM_ITERNS = MAXNUM_ITERNS
  ! compute probability distributions
  WHERE(ORD_NSUBS.GE.NUMSUB_ACCEPT) PRB_NSUBS = PRB_NSUBS + 1
  ! ----------------------------------------------------------------------------------------
  end subroutine accumulate_numerical_stats

  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------

  subroutine finalize_numerical_stats(work)
  USE multiforce, only: NUMTIM_SIM                      ! model forcing structure (temporally constant)
  USE model_numerix, only: PRB_NSUBS                    ! model numerix parameters and data
  type(fuse_work),   intent(inout)       :: work        ! work structures that depend on npar/nState
  ! ---------------------------------------------------------------------------------------
  ! COMPUTE STATISTICS ON NUMERICAL ACCURACY AND EFFICIENCY
  ! ---------------------------------------------------------------------------------------
  ! compute RMSE between "more accurate" and "less accurate" solutions
  work%run%stats%NUM_FUNCS     = work%run%stats%NUM_FUNCS     / REAL(NUMTIM_SIM, KIND(WP)) ! number of function calls
  work%run%stats%NUM_JACOBIAN  = work%run%stats%NUM_JACOBIAN  / REAL(NUMTIM_SIM, KIND(WP)) ! number of times Jacobian is calculated
  work%run%stats%NUMSUB_ACCEPT = work%run%stats%NUMSUB_ACCEPT / REAL(NUMTIM_SIM, KIND(WP)) ! number of sub-steps accepted (taken)
  work%run%stats%NUMSUB_REJECT = work%run%stats%NUMSUB_REJECT / REAL(NUMTIM_SIM, KIND(WP)) ! number of sub-steps tried but rejected
  work%run%stats%NUMSUB_NOCONV = work%run%stats%NUMSUB_NOCONV / REAL(NUMTIM_SIM, KIND(WP)) ! number of sub-steps tried that did not converge
  ! compute cumulative probability distributions
  work%run%stats%NUMSUB_PROB   = REAL(PRB_NSUBS(:), KIND(WP)) / REAL(NUMTIM_SIM, KIND(WP))
  ! ---------------------------------------------------------------------------------------
 end subroutine finalize_numerical_stats

end module run_statistics

module time_windows_module

  use nrtype
  use info_types, only: fuse_info
  use time_utils, only: juldayss
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

  implicit none

  private
  public :: get_time_windows
  public :: export_time_to_multiforce
  public :: time_boundary_tolerance

  contains

  subroutine get_time_windows(ncid, info, ierr, message)

    integer(i4b),      intent(in)    :: ncid
    type(fuse_info),   intent(inout) :: info
    integer(i4b),      intent(out)   :: ierr
    character(*),      intent(out)   :: message

    integer(i4b) :: nt, nt_qobs
    character(len=1024) :: units_local, units_qobs
    integer(i4b) :: ios
    character(len=1024) :: cmessage

    ierr=0; message="get_time_windows/"

    ! ----- read forcing time axis ------------------------------------------------------

    call read_time_axis(ncid,                         &
                        info%files%time_name,         &
                        info%time%time_steps,         &
                        info%time%time_bounds,        &
                        units_local, nt, ierr, cmessage)
    if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif

    info%time%nt_global = nt
    info%time%units     = trim(units_local)

    ! ----- identify q_obs time coordinate -----------------------------------------------

    call get_variable_time_name(ncid,                        &
                                info%files%qobs_name,        &
                                info%files%qobs_time_name,   &
                                ierr, cmessage)
    if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif

    ! ----- read q_obs time axis --------------------------------------------------------

    call read_time_axis(ncid,                              &
                        info%files%qobs_time_name,         &
                        info%qobs_time%time_steps,         &
                        info%qobs_time%time_bounds,        &
                        units_qobs, nt_qobs, ierr, cmessage)
    if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif

    info%qobs_time%nt_global = nt_qobs
    info%qobs_time%units     = trim(units_qobs)

    ! ----- build julian-day axis -------------------------------------------------------

    call build_julian_axis(info%time%time_steps,      &
                           info%time%time_bounds,     &
                           trim(units_local),         &
                           info%time%jdate_ref,       &
                           info%time%jdate,           &
                           info%time%jdate_bounds,    &
                           info%time%deltim_days,     &
                           ierr, cmessage)
    if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif

    ! ----- build q_obs julian-day axis -------------------------------------------------

    call build_julian_axis(info%qobs_time%time_steps,      &
                           info%qobs_time%time_bounds,     &
                           trim(units_qobs),               &
                           info%qobs_time%jdate_ref,       &
                           info%qobs_time%jdate,           &
                           info%qobs_time%jdate_bounds,    &
                           info%qobs_time%deltim_days,     &
                           ierr, cmessage)
    if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif

    ! ----- classify q_obs temporal resolution ------------------------------------------

    call classify_qobs_timestep(info%time%deltim_days,        &
                                info%qobs_time%deltim_days,   &
                                info%qobs_time%aggregate_sim, &
                                ierr, cmessage)
    if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif

    ! ----- compute indices for sim/eval windows ----------------------------------------

    ! simulation indices
    call map_dates_to_indices(info%time%jdate_bounds, info%config%date_start_sim, info%config%date_end_sim, &
                              info%time%sim_beg, info%time%sim_end, ierr, cmessage)
    if (ierr/=0)then; message=trim(message)//"simulation window/"//trim(cmessage); return; endif

    ! evaluation indices
    call map_dates_to_indices(info%time%jdate_bounds, info%config%date_start_eval, info%config%date_end_eval, &
                              info%time%eval_beg, info%time%eval_end, ierr, cmessage)
    if(ierr/=0)then; message=trim(message)//"evaluation window/"//trim(cmessage); return; endif

    ! ----- validate window consistency -------------------------------------------------

    call validate_windows(info%time, ierr, cmessage)
    if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif

    ! ----- map evaluation window onto q_obs time axis ----------------------------------

    call map_qobs_eval_window(info%time%jdate_bounds,       &
                              info%time%eval_beg,           &
                              info%time%eval_end,           &
                              info%qobs_time%jdate_bounds,  &
                              info%qobs_time%eval_beg,      &
                              info%qobs_time%eval_end,      &
                              info%qobs_time%model_index_offset, &
                              ierr, cmessage)

    if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif

    ! ----- derive simulation length ----------------------------------------------------

    info%time%nt_sim = info%time%sim_end - info%time%sim_beg + 1

    ! ----- configure sub-period windowing ----------------------------------------------

    ! convert sub-period string to integer
    read(info%config%numtim_sub_str,*,iostat=ios) info%time%nt_window
    if(ios/=0) then
      ierr=1; message=trim(message)//"cannot parse numtim_sub_str"; return
    endif

    ! handle cases where sub-periods are undefined
    if(info%time%nt_window == -9999) then
      info%time%use_subperiods = .false.
      info%time%nt_window      = info%time%nt_sim
    else
      info%time%use_subperiods = .true.
      ! keep nt_window as user-chosen chunk size
    endif

    ! ----- export info to legacy data structures ---------------------------------------

    ! export info%time -> multiforce to keep legacy code working
    call export_time_to_multiforce(info)

  end subroutine get_time_windows

  ! -------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------

  ! ----- backwards compatibility: export to multiforce globals -------------------------

  ! - New code stores all time-window metadata in info%time (source of truth).
  ! - Legacy routines still read multiforce globals (sim_beg, sim_end, numtim_sub, ...).

  subroutine export_time_to_multiforce(info)
    use multiforce, only: time_steps, timeUnits
    use multiforce, only: sim_beg, sim_end, eval_beg, eval_end, numtim_sim, numtim_sub, &
                          SUB_PERIODS_FLAG, istart, deltim
    implicit none
    type(fuse_info), intent(in) :: info

    time_steps = info%time%time_steps
    timeUnits  = info%time%units

    sim_beg    = info%time%sim_beg
    sim_end    = info%time%sim_end
    eval_beg   = info%time%eval_beg
    eval_end   = info%time%eval_end

    numtim_sim = info%time%nt_sim
    numtim_sub = info%time%nt_window
    SUB_PERIODS_FLAG = info%time%use_subperiods

    istart = sim_beg

    deltim = info%time%deltim_days
  end subroutine

  ! -------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------
  ! ----- helper routines ---------------------------------------------------------------
  ! -------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------

  ! ----- helper: identify time coordinate used by a NetCDF variable --------------------

  subroutine get_variable_time_name(ncid, var_name, time_name, ierr, message)

    use netcdf

    implicit none

    integer(i4b),          intent(in)  :: ncid
    character(len=*),      intent(in)  :: var_name
    character(len=:), allocatable, intent(out) :: time_name
    integer(i4b),          intent(out) :: ierr
    character(*),          intent(out) :: message

    integer(i4b) :: varid
    integer(i4b) :: ndims
    integer(i4b) :: dimids(2)
    character(len=NF90_MAX_NAME) :: dim_name

    ierr = 0
    message = "get_variable_time_name/"

    ! get variable ID
    ierr = nf90_inq_varid(ncid, trim(var_name), varid)
    if (ierr /= nf90_noerr) then
      message = trim(message)//"cannot find variable '"//trim(var_name)//"'"
      return
    endif

    ! q_obs is expected to have dimensions (nobs, time)
    ierr = nf90_inquire_variable(ncid, varid, ndims=ndims)
    if (ierr /= nf90_noerr) then
      message = trim(message)//trim(nf90_strerror(ierr))
      return
    endif

    if (ndims /= 2) then
      ierr = 1
      message = trim(message)//"variable '"//trim(var_name)//"' must have two dimensions"
      return
    endif

    ! get dimension IDs now that the expected rank has been confirmed
    ierr = nf90_inquire_variable(ncid, varid, dimids=dimids)
    if (ierr /= nf90_noerr) then
      message = trim(message)//trim(nf90_strerror(ierr))
      return
    endif

    ! second dimension is the q_obs time dimension
    ierr = nf90_inquire_dimension(ncid, dimids(2), name=dim_name)
    if (ierr /= nf90_noerr) then
      message = trim(message)//trim(nf90_strerror(ierr))
      return
    endif

    time_name = trim(dim_name)

  end subroutine get_variable_time_name

  ! ----- helper: classify q_obs temporal resolution -----------------------------------

  subroutine classify_qobs_timestep(dt_model, dt_qobs, aggregate_sim, ierr, message)

    implicit none

    real(wp),     intent(in)  :: dt_model
    real(wp),     intent(in)  :: dt_qobs
    logical(lgt), intent(out) :: aggregate_sim
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    real(wp) :: tolerance

    ierr = 0
    message = "classify_qobs_timestep/"
    aggregate_sim = .false.

    ! Allow for floating-point round-off when comparing timestep lengths.
    tolerance = 1.e-10_wp * max(1._wp, abs(dt_model), abs(dt_qobs))

    if (dt_qobs < dt_model - tolerance) then

      ierr = 1
      message = trim(message)// &
                "q_obs time step is finer than model time step; "// &
                "disaggregation of simulated streamflow is not supported"
      return

    else if (dt_qobs > dt_model + tolerance) then

      aggregate_sim = .true.

    endif

  end subroutine classify_qobs_timestep

  ! ----- helper: read time axis from NetCDF --------------------------------------------

  subroutine read_time_axis(ncid, time_name, time_steps, time_bounds, units, nt, ierr, message)

    use netcdf

    implicit none

    integer(i4b),          intent(in)  :: ncid
    character(len=*),      intent(in)  :: time_name
    real(wp), allocatable, intent(out) :: time_steps(:)
    real(wp), allocatable, intent(out) :: time_bounds(:,:)
    character(len=*),      intent(out) :: units
    integer(i4b),          intent(out) :: nt
    integer(i4b),          intent(out) :: ierr
    character(*),          intent(out) :: message

    integer(i4b)       :: varid, bnd_varid, time_ndims
    integer(i4b)       :: dimids(1)
    integer(i4b)       :: bnd_ndims
    integer(i4b)       :: bnd_dimids(2)
    integer(i4b)       :: bnd_dimlen(2)
    integer(i4b)       :: att_status
    integer(i4b)       :: i
    character(len=256) :: bounds_name
    character(len=1024):: bounds_units
    character(len=256) :: calendar
    character(len=1024):: cmessage
    real(wp), allocatable :: bounds_tmp(:,:)


    ierr=0; message="read_time_axis/"

    ! time dimension info

    ierr = nf90_inq_varid(ncid, trim(time_name), varid)
    if(ierr/=nf90_noerr) then
      message=trim(message)//"cannot find time variable '"//trim(time_name)//"'"
      return
    endif

    ierr = nf90_inquire_variable(ncid, varid, ndims=time_ndims)
    if(ierr/=nf90_noerr) then
      message=trim(message)//trim(nf90_strerror(ierr)); return
    endif
    if(time_ndims/=1) then
      ierr=1; message=trim(message)//"time coordinate must have one dimension"; return
    endif

    ierr = nf90_inquire_variable(ncid, varid, dimids=dimids)
    if(ierr/=nf90_noerr) then
      message=trim(message)//trim(nf90_strerror(ierr)); return
    endif

    ierr = nf90_inquire_dimension(ncid, dimids(1), len=nt)
    if(ierr/=nf90_noerr) then
      message=trim(message)//trim(nf90_strerror(ierr)); return
    endif

    ierr = nf90_get_att(ncid, varid, "units", units)
    if(ierr/=nf90_noerr) then
      message=trim(message)//"cannot read time units attribute"; return
    endif

    ! The existing calendar utilities support modern Gregorian dates only.
    att_status = nf90_get_att(ncid, varid, "calendar", calendar)
    if(att_status==nf90_noerr) then
      if(.not. supported_calendar(calendar)) then
        ierr=1; message=trim(message)//"unsupported time calendar: "//trim(calendar); return
      endif
    else if(att_status/=nf90_enotatt) then
      ierr=att_status; message=trim(message)//"cannot read time calendar"; return
    endif

    ! allocate space

    allocate(time_steps(nt), stat=ierr)
    if(ierr/=0) then
      message=trim(message)//"allocate(time_steps) failed"; return
    endif

    allocate(time_bounds(2,nt), stat=ierr)
    if(ierr/=0) then
      message=trim(message)//"allocate(time_bounds) failed"; return
    endif

    ! time bounds

    ierr = nf90_get_att(ncid, varid, "bounds", bounds_name)
    if(ierr/=nf90_noerr) then
      message=trim(message)//"time variable must define a bounds attribute"; return
    endif

    ierr = nf90_inq_varid(ncid, trim(bounds_name), bnd_varid)
    if(ierr/=nf90_noerr) then
      message=trim(message)//"cannot find time bounds variable"; return
    endif

    att_status = nf90_get_att(ncid, bnd_varid, "calendar", calendar)
    if(att_status==nf90_noerr) then
      if(.not. supported_calendar(calendar)) then
        ierr=1; message=trim(message)//"unsupported time bounds calendar: "//trim(calendar); return
      endif
    else if(att_status/=nf90_enotatt) then
      ierr=att_status; message=trim(message)//"cannot read time bounds calendar"; return
    endif

    ! time bounds use the coordinate units unless explicitly defined otherwise
    att_status = nf90_get_att(ncid, bnd_varid, "units", bounds_units)

    if(att_status == nf90_enotatt) then
      bounds_units = trim(units)
    else if(att_status /= nf90_noerr) then
      ierr = att_status
      message=trim(message)//"cannot read time bounds units attribute"
      return
    endif

    ! Determine the dimension order of the bounds variable.
    ierr = nf90_inquire_variable(ncid, bnd_varid, ndims=bnd_ndims)
    if(ierr/=nf90_noerr) then
      message=trim(message)//trim(nf90_strerror(ierr)); return
    endif

    if(bnd_ndims /= 2) then
      ierr = 1
      message=trim(message)//"time bounds variable must have two dimensions"
      return
    endif

    ierr = nf90_inquire_variable(ncid, bnd_varid, dimids=bnd_dimids)
    if(ierr/=nf90_noerr) then
      message=trim(message)//trim(nf90_strerror(ierr)); return
    endif

    do i = 1, 2
      ierr = nf90_inquire_dimension(ncid, bnd_dimids(i), len=bnd_dimlen(i))
      if(ierr/=nf90_noerr) then
        message=trim(message)//trim(nf90_strerror(ierr)); return
      endif
    enddo

    if(bnd_dimids(2) == dimids(1) .and. bnd_dimlen(1) == 2 .and. bnd_dimlen(2) == nt) then

      ! NetCDF declaration is (time, bounds); Fortran sees (bounds, time).
      ierr = nf90_get_var(ncid, bnd_varid, time_bounds)
      if(ierr/=nf90_noerr) then
        message=trim(message)//"cannot read time bounds"; return
      endif

    else if(bnd_dimids(1) == dimids(1) .and. bnd_dimlen(1) == nt .and. bnd_dimlen(2) == 2) then

      ! NetCDF declaration is (bounds, time); Fortran sees (time, bounds).
      allocate(bounds_tmp(nt,2), stat=ierr)
      if(ierr/=0) then
        message=trim(message)//"allocate(bounds_tmp) failed"; return
      endif

      ierr = nf90_get_var(ncid, bnd_varid, bounds_tmp)
      if(ierr/=nf90_noerr) then
        message=trim(message)//"cannot read time bounds"; return
      endif

      time_bounds = transpose(bounds_tmp)

    else

      ierr = 1
      message=trim(message)//"time bounds dimensions are incompatible with time coordinate"
      return

    endif

    ! convert bounds to the same units and reference time as the time coordinate
    call convert_time_bounds_units(time_bounds, trim(bounds_units), trim(units), &
                                   ierr, cmessage)
    if(ierr/=0) then
      message=trim(message)//trim(cmessage)
      return
    endif

    ! FUSE convention: time is the midpoint of the interval
    time_steps = 0.5_wp * (time_bounds(1,:) + time_bounds(2,:))

  end subroutine read_time_axis

  ! -------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------

  ! ----- helper: convert time bounds to coordinate units -------------------------------

  subroutine convert_time_bounds_units(time_bounds, bounds_units, time_units, ierr, message)

    real(wp), intent(inout) :: time_bounds(:,:)
    character(len=*), intent(in) :: bounds_units
    character(len=*), intent(in) :: time_units
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    real(wp) :: bounds_ref
    real(wp) :: time_ref
    real(wp) :: bounds_day, time_day, bounds_second, time_second
    real(wp) :: bounds_scale
    real(wp) :: time_scale
    character(len=1024) :: cmessage

    ierr = 0
    message = "convert_time_bounds_units/"

    ! convert both reference dates to absolute Julian days
    call time_reference_julian(trim(bounds_units), bounds_ref, ierr, cmessage, bounds_day, bounds_second)
    if(ierr/=0) then; message=trim(message)//trim(cmessage); return; endif

    call time_reference_julian(trim(time_units), time_ref, ierr, cmessage, time_day, time_second)
    if(ierr/=0) then; message=trim(message)//trim(cmessage); return; endif

    ! determine scaling factors from coordinate units to days
    bounds_scale = time_units_to_days(bounds_units, ierr, cmessage)
    if(ierr/=0) then; message=trim(message)//trim(cmessage); return; endif

    time_scale = time_units_to_days(time_units, ierr, cmessage)
    if(ierr/=0) then; message=trim(message)//trim(cmessage); return; endif

    ! express bounds using the same reference time and units as the time coordinate
    ! Compute the epoch offset from whole days and seconds within the day.
    ! Subtracting two large fractional Julian days loses microseconds.
    time_bounds = ((bounds_day - time_day) + (bounds_second - time_second)/86400._wp + &
                   time_bounds * bounds_scale) / time_scale

  end subroutine convert_time_bounds_units

  ! -------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------

  ! ----- helper: extract absolute reference time from CF units --------------------------

  subroutine time_reference_julian(units, jref, ierr, message, whole_day, second_of_day)

    character(len=*), intent(in) :: units
    real(wp), intent(out) :: jref
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    real(wp), optional, intent(out) :: whole_day, second_of_day

    character(len=1024) :: ref_date
    character(len=1024) :: units_lower
    character(len=1024) :: cmessage
    integer(i4b) :: p

    ierr = 0
    message = "time_reference_julian/"

    units_lower = tolower_str(trim(units))
    p = index(units_lower, "since")

    if(p == 0) then
      ierr = 1
      message=trim(message)//"time units must contain 'since'"
      return
    endif

    ! isolate reference date from the units string
    ref_date = adjustl(units(p+5:))

    call parse_date_julian(trim(ref_date), jref, ierr, cmessage, whole_day, second_of_day)

    if(ierr/=0) then
      message=trim(message)//trim(cmessage)
      return
    endif

  end subroutine time_reference_julian

  ! -------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------

  ! ----- helper: build julian axis -----------------------------------------------------

  subroutine build_julian_axis(time_steps, time_bounds, units, jref, jdate, &
                               jdate_bounds, deltim_days, ierr, message)

    real(wp), intent(in) :: time_steps(:)
    real(wp), intent(in) :: time_bounds(:,:)
    character(len=*), intent(in) :: units
    real(wp), intent(out) :: jref
    real(wp), allocatable, intent(out) :: jdate(:)
    real(wp), allocatable, intent(out) :: jdate_bounds(:,:)
    real(wp), intent(out)     :: deltim_days
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    character(len=1024) :: cmessage
    real(wp) :: scale_to_days

    real(wp) :: dt_current
    real(wp) :: gap_current
    real(wp) :: tolerance
    integer(i4b) :: i
    logical(lgt), parameter :: do_timeCheck = .true.

    ierr=0; message="build_julian_axis/"

    ! extract reference date from the units string
    call time_reference_julian(units, jref, ierr, cmessage)
    if(ierr/=0) then;  message=trim(message)//trim(cmessage); return; endif

    ! determine scaling factor to convert time_steps into days
    scale_to_days = time_units_to_days(units, ierr, cmessage)
    if(ierr/=0) then;  message=trim(message)//trim(cmessage); return; endif

    ! Bounds must exist and be finite before calculating derivatives of the
    ! axis or attempting a physical window match.
    if (size(time_steps) == 0 .or. .not. all(ieee_is_finite(time_bounds))) then
      ierr=1; message=trim(message)//"time bounds must be nonempty and finite"; return
    endif

    ! build julian axis (units of days)
    allocate(jdate(size(time_steps)), stat=ierr)
    if(ierr/=0) then; message=trim(message)//"allocate(jdate) failed"; return; endif
    jdate = jref + time_steps * scale_to_days

    allocate(jdate_bounds(2,size(time_steps)), stat=ierr)
    if(ierr/=0) then; message=trim(message)//"allocate(jdate_bounds) failed"; return; endif
    jdate_bounds = jref + time_bounds * scale_to_days

    ! define the timestep length in days
    deltim_days = (time_bounds(2,1) - time_bounds(1,1)) * scale_to_days

    if (deltim_days <= 0._wp) then
      ierr = 1
      message = trim(message)//"time step must be positive"
      return
    endif

    ! Allow for floating-point round-off in converted time coordinates
    tolerance = 1000._wp * epsilon(1._wp) * &
                max(1._wp, maxval(abs(time_bounds)) * scale_to_days)

    ! Verify that the time axis is increasing and regularly spaced.
    if (do_timeCheck) then

      do i = 1, size(time_steps)

        dt_current = (time_bounds(2,i) - time_bounds(1,i)) * scale_to_days

        if (dt_current <= 0._wp) then
          ierr = 1
          message = trim(message)//"time axis must be strictly increasing"
          return
        endif

        if (abs(dt_current - deltim_days) > tolerance) then
          ierr = 1
          message = trim(message)//"time steps are not equally spaced"
          return
        endif

        if (i < size(time_steps)) then

          gap_current = (time_bounds(1,i+1) - time_bounds(2,i)) * scale_to_days

          if (abs(gap_current) > tolerance) then
            ierr = 1
            message = trim(message)//"time intervals are not contiguous"
            return
          endif

        endif

      enddo

    endif

  end subroutine build_julian_axis

  ! -------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------

  ! ----- helper: determine scaling factor to convert time_steps into days --------------

  real(wp) function time_units_to_days(units, ierr, message)
    implicit none
    character(len=*), intent(in) :: units
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    character(len=:), allocatable :: u
    integer(i4b) :: p

    ierr=0; message="time_units_to_days/"

    ! lower-case copy (simple approach)
    u = tolower_str( trim(adjustl(units)) )

    ! Look at the first token before a space
    p = index(u, " ")
    if(p <= 1) then
      ierr=1; message=trim(message)//"cannot parse units string: "//trim(units)
      time_units_to_days = 0._wp
      return
    endif

    select case (trim(u(1:p-1)))
      case ("days", "day")
        time_units_to_days = 1._wp
      case ("hours", "hour")
        time_units_to_days = 1._wp / 24._wp
      case ("minutes", "minute", "mins", "min")
        time_units_to_days = 1._wp / 1440._wp
      case ("seconds", "second", "secs", "sec")
        time_units_to_days = 1._wp / 86400._wp
      case default
        ierr=1
        message=trim(message)//"unsupported time unit: "//trim(u(1:p-1))
        time_units_to_days = 0._wp
    end select

  end function time_units_to_days

  pure logical function supported_calendar(calendar)
    character(len=*), intent(in) :: calendar
    select case(trim(tolower_str(calendar)))
      case("standard","gregorian","proleptic_gregorian")
        supported_calendar=.true.
      case default
        supported_calendar=.false.
    end select
  end function supported_calendar

  pure function tolower_str(s) result(out)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: out
    integer :: i
    do i=1,len(s)
      select case(s(i:i))
        case("A":"Z"); out(i:i) = achar(iachar(s(i:i)) + 32)
        case default;  out(i:i) = s(i:i)
      end select
    end do
  end function tolower_str

  ! -------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------

  ! ----- helper: map start/end date strings to indices ---------------------------------

  ! Only a small allowance for roundoff on the absolute Julian-day axis.
  ! At contemporary dates eight ULPs are about 0.32 milliseconds, not a
  ! fraction of a forcing step. Use the same allowance for observation matching.
  pure real(wp) function time_boundary_tolerance(magnitude) result(tolerance)
    real(wp), intent(in) :: magnitude
    tolerance = 8._wp * spacing(max(1._wp, abs(magnitude)))
  end function time_boundary_tolerance

  ! Parse Gregorian dates without dropping minutes/seconds or accepting
  ! impossible dates. Timezone-free values use the input dataset's time basis.
  subroutine parse_date_julian(date, jdate, ierr, message, whole_day, second_of_day)
    character(len=*), intent(in) :: date
    real(wp), intent(out) :: jdate
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    real(wp), optional, intent(out) :: whole_day, second_of_day

    character(len=:), allocatable :: d
    integer(i4b) :: n, iy, im, id, ih, imin, ios, days_in_month(12)
    real(wp) :: sec, total_seconds
    character(len=*), parameter :: digits = "0123456789"

    ierr=1; message="invalid Gregorian date: "//trim(date)
    d=trim(adjustl(date)); n=len(d)
    if(n<10) return
    if(d(5:5)/="-" .or. d(8:8)/="-") return
    if(verify(d(1:4)//d(6:7)//d(9:10),digits)/=0) return
    read(d(1:4),*,iostat=ios) iy
    if(ios/=0) return
    read(d(6:7),*,iostat=ios) im
    if(ios/=0) return
    read(d(9:10),*,iostat=ios) id
    if(ios/=0) return
    ! The existing Julian-day/calendar utilities agree on Gregorian dates
    ! from 1582-10-15 onward; earlier dates and non-Gregorian calendars are
    ! not supported by this implementation.
    if(iy<1582 .or. (iy==1582 .and. 100*im+id<1015)) return
    if(im<1 .or. im>12) return
    days_in_month=[31,28,31,30,31,30,31,31,30,31,30,31]
    if(mod(iy,4)==0 .and. (mod(iy,100)/=0 .or. mod(iy,400)==0)) days_in_month(2)=29
    if(id<1 .or. id>days_in_month(im)) return

    ih=0; imin=0; sec=0._wp
    if(n/=10) then
      if(n/=16 .and. n<19) return
      if(d(11:11)/=" " .and. d(11:11)/="T" .and. d(11:11)/="t") return
      if(d(14:14)/=":") return
      if(verify(d(12:13)//d(15:16),digits)/=0) return
      read(d(12:13),*,iostat=ios) ih
      if(ios/=0) return
      read(d(15:16),*,iostat=ios) imin
      if(ios/=0) return
      if(n>=19) then
        if(d(17:17)/=":" .or. verify(d(18:19),digits)/=0) return
        if(n>19) then
          if(n==20 .or. d(20:20)/=".") return
          if(verify(d(21:),digits)/=0) return
        endif
        read(d(18:),*,iostat=ios) sec
        if(ios/=0) return
      endif
      if(ih>23 .or. imin>59 .or. sec>=60._wp) return
    endif

    call juldayss(iy,im,id,0_i4b,jdate,ierr,message)
    if(ierr/=0) return
    total_seconds=3600._wp*ih+60._wp*imin+sec
    if(present(whole_day)) whole_day=jdate
    if(present(second_of_day)) second_of_day=total_seconds
    jdate=jdate+total_seconds/86400._wp
  end subroutine parse_date_julian

  subroutine map_dates_to_indices(jdate_bounds, date_start, date_end, i_beg, i_end, ierr, message)

    real(wp), intent(in) :: jdate_bounds(:,:)
    character(len=*), intent(in) :: date_start, date_end
    integer(i4b), intent(out) :: i_beg, i_end
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    real(wp) :: j_start, j_end, tolerance
    character(len=1024) :: cmessage

    ierr=0; message="map_dates_to_indices/"; i_beg=0; i_end=0

    call parse_date_julian(date_start,j_start,ierr,cmessage)
    if(ierr/=0) then; message=trim(message)//"start "//trim(cmessage); return; endif
    call parse_date_julian(date_end,j_end,ierr,cmessage)
    if(ierr/=0) then; message=trim(message)//"end "//trim(cmessage); return; endif

    if(j_start>=j_end) then
      ierr=1; message=trim(message)//"start must be before end"; return
    endif
    tolerance=time_boundary_tolerance(maxval(abs(jdate_bounds)))
    if(j_start<jdate_bounds(1,1)-tolerance .or. &
       j_end>jdate_bounds(2,size(jdate_bounds,2))+tolerance) then
      ierr=1; message=trim(message)//"requested window outside forcing range"; return
    endif

    ! Physical [start,end): start equals the lower bound of the first
    ! included interval; end equals the upper bound of the last included
    ! interval. The internal indices remain inclusive and 1-based.
    if(count(abs(jdate_bounds(1,:)-j_start)<=tolerance)/=1) then
      ierr=1; message=trim(message)//"start must align with a forcing interval lower boundary"; return
    endif
    if(count(abs(jdate_bounds(2,:)-j_end)<=tolerance)/=1) then
      ierr=1; message=trim(message)//"end must align with a forcing interval upper boundary"; return
    endif
    i_beg=findloc(abs(jdate_bounds(1,:)-j_start)<=tolerance,.true.,dim=1)
    i_end=findloc(abs(jdate_bounds(2,:)-j_end)<=tolerance,.true.,dim=1)
    if(i_beg>i_end) then
      ierr=1; message=trim(message)//"window must contain at least one complete forcing interval"; return
    endif

  end subroutine map_dates_to_indices


  ! -------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------

  ! ----- helper: map model evaluation window onto q_obs axis ---------------------------

  subroutine map_qobs_eval_window(model_bounds, model_eval_beg, model_eval_end, &
                                  qobs_bounds, qobs_eval_beg, qobs_eval_end,    &
                                  model_index_offset, ierr, message)

    real(wp), intent(in) :: model_bounds(:,:)
    integer(i4b), intent(in) :: model_eval_beg
    integer(i4b), intent(in) :: model_eval_end
    real(wp), intent(in) :: qobs_bounds(:,:)

    integer(i4b), intent(out) :: qobs_eval_beg
    integer(i4b), intent(out) :: qobs_eval_end
    integer(i4b), intent(out) :: model_index_offset
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    real(wp) :: eval_start
    real(wp) :: eval_end
    real(wp) :: tolerance

    integer(i4b) :: i
    integer(i4b) :: iModel

    ierr = 0
    message = "map_qobs_eval_window/"

    eval_start = model_bounds(1,model_eval_beg)
    eval_end   = model_bounds(2,model_eval_end)

    tolerance = time_boundary_tolerance(max(maxval(abs(model_bounds)), maxval(abs(qobs_bounds))))

    ! Find complete q_obs intervals contained in the model evaluation window.
    qobs_eval_beg = 0
    qobs_eval_end = 0
    model_index_offset = 0

    do i = 1, size(qobs_bounds,2)

      if (qobs_bounds(1,i) >= eval_start - tolerance .and. &
          qobs_bounds(2,i) <= eval_end   + tolerance) then

        if (qobs_eval_beg == 0) qobs_eval_beg = i
        qobs_eval_end = i

      endif

    enddo

    if (qobs_eval_beg == 0) then
      ierr = 1
      message = trim(message)// &
                "no complete q_obs intervals within evaluation window"
      return
    endif

    ! Every selected q_obs interval must be composed of complete model
    ! intervals. Traverse the actual stored boundaries in order, rather
    ! than estimating indices from a potentially rounded Julian-day dt.
    iModel=model_eval_beg
    do i = qobs_eval_beg, qobs_eval_end
      do while(iModel<=model_eval_end)
        if(model_bounds(1,iModel)>=qobs_bounds(1,i)-tolerance) exit
        iModel=iModel+1
      enddo
      if(iModel>model_eval_end) then
        ierr=1; message=trim(message)//"q_obs interval boundaries fall outside model evaluation window"; return
      endif
      if(abs(model_bounds(1,iModel)-qobs_bounds(1,i))>tolerance) then
        ierr=1; message=trim(message)//"q_obs interval boundaries do not align with model time-step boundaries"; return
      endif

      ! For equal-resolution axes, the observation index for a model index
      ! is this constant offset. The coarser-resolution path does not use it.
      if(i==qobs_eval_beg) model_index_offset=i-iModel

      do while(iModel<=model_eval_end)
        if(model_bounds(2,iModel)>=qobs_bounds(2,i)-tolerance) exit
        iModel=iModel+1
      enddo
      if(iModel>model_eval_end) then
        ierr=1; message=trim(message)//"q_obs interval boundaries fall outside model evaluation window"; return
      endif
      if(abs(model_bounds(2,iModel)-qobs_bounds(2,i))>tolerance) then
        ierr=1; message=trim(message)//"q_obs interval boundaries do not align with model time-step boundaries"; return
      endif
      iModel=iModel+1
    enddo

  end subroutine map_qobs_eval_window

  ! -------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------

  ! ----- helper: validate sim/eval logic -----------------------------------------------

  subroutine validate_windows(ti, ierr, message)

    use info_types, only: time_info
    type(time_info), intent(in) :: ti
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    ierr=0; message="validate_windows/"

    if(ti%eval_beg < ti%sim_beg) then
      ierr=1; message=trim(message)//"eval start < sim start"; return
    endif
    if(ti%eval_end > ti%sim_end) then
      ierr=1; message=trim(message)//"eval end > sim end"; return
    endif

  end subroutine validate_windows

  ! -------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------

end module time_windows_module

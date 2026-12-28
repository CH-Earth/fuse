! Edited by Brian Henn to include snow model, 7/2013
! Edited by Nans Addor to set simulation and evaluation periods, 11/2017
! Modified by Martyn Clark to populate domain structure, 12/2025
MODULE fuse_filemanager

  use nrtype
  use info_types, only: cli_options
  use info_types, only: fuse_info

  use fuse_globaldata, only: NVAR_HYDROMET
  use fuse_globaldata, only: iPRECIP, iTEMP, iPET, iQOBS

  use fuse_globaldata, only: do_remapping
  use fuse_globaldata, only: do_mizuRoute

  implicit none
  private

  public :: read_fuse_control_file

  ! ----- all of these legacy globals are stored in the "info" data structure ---------------------

  ! expose legacy globals
  public :: SETNGS_PATH, INPUT_PATH, OUTPUT_PATH
  public :: suffix_hydromet, suffix_elev_bands
  public :: M_DECISIONS, CONSTRAINTS, MOD_NUMERIX, MBANDS_NC
  public :: FMODEL_ID 
  public :: date_start_sim, date_end_sim, date_start_eval, date_end_eval, numtim_sub_str
  public :: METRIC, TRANSFO
  public :: KSTOP_str, MAXN_str, PCENTO_str

  ! ------------------------------------------------------------------------------------------------

  ! FUSE-wide pathlength
  integer(i4b),parameter::fusePathLen=512

  ! defines the path for data files
  CHARACTER(LEN=fusePathLen)  :: SETNGS_PATH
  CHARACTER(LEN=fusePathLen)  :: INPUT_PATH
  CHARACTER(LEN=fusePathLen)  :: OUTPUT_PATH
  
  ! content of input directory
  CHARACTER(LEN=fusePathLen)  :: suffix_hydromet   ! suffix for hydromet file
  CHARACTER(LEN=fusePathLen)  :: suffix_elev_bands ! suffix for elevation band file
  
  ! content of settings directory
  CHARACTER(LEN=fusePathLen)  :: M_DECISIONS       ! definition of model decisions
  CHARACTER(LEN=fusePathLen)  :: CONSTRAINTS       ! definition of parameter constraints
  CHARACTER(LEN=fusePathLen)  :: MOD_NUMERIX       ! definition of numerical solution technique
  CHARACTER(LEN=fusePathLen)  :: MBANDS_NC         ! netcdf file defining the elevation bands
  
  ! content of output directory
  CHARACTER(LEN=64)           :: FMODEL_ID         ! string defining FUSE model
  
  ! define simulation and evaluation periods
  CHARACTER(len=20)           :: date_start_sim    ! date start simulation
  CHARACTER(len=20)           :: date_end_sim      ! date end simulation
  CHARACTER(len=20)           :: date_start_eval   ! date start evaluation period
  CHARACTER(len=20)           :: date_end_eval     ! date end evaluation period
  CHARACTER(len=20)           :: numtim_sub_str    ! number of time steps of subperiod (will be kept in memory)

  ! evaluation metrics and transformation
  CHARACTER(len=20)           :: METRIC            ! metric chosen as objective function
  CHARACTER(len=20)           :: TRANSFO           ! streamflow transformation

  ! SCE parameters
  CHARACTER(len=20)           :: KSTOP_str         ! number of shuffling loops the value must change by PCENTO
  CHARACTER(len=20)           :: MAXN_str          ! maximum number of trials before optimization is terminated
  CHARACTER(len=20)           :: PCENTO_str        ! the percentage

contains

  ! -------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------

  subroutine read_fuse_control_file(info, ierr, message)
  use tomlf_all, only: toml_table, toml_array, toml_error, toml_key, toml_value ! data types
  use metrics, only: valid_metric, valid_transformation
  use info_types, only: differentiable_solver_config
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use tomlf_all, only: toml_load, get_value, len                                ! procedures
  
  ! Purpose: Reads FUSE control file (TOML version) AND populates info structure
  !
  implicit none

  ! dummies
  type(fuse_info),   intent(inout)  :: info
  integer(i4b),      intent(out)    :: ierr
  character(*),      intent(out)    :: message

  ! TOML table
  type(toml_table), allocatable :: tbl         ! root TOML table
  type(toml_table), pointer     :: subtable    ! sub-table for a given section
  type(toml_array), pointer     :: outputvars  ! sub-table for the list of output variables
  type(toml_key),   allocatable :: sections(:) ! top-level sections
  type(toml_key),   allocatable :: keys(:)     ! sub-table keys
  type(toml_error), allocatable :: error

  ! locals
  integer(i4b) :: istat
  integer(i4b) :: n, i, j, k
  integer(i4b) :: nVars
  real(wp) :: obsolete_floor
  logical(lgt) :: obsolete_floor_seen, cv_controls, newton_controls, refinement_seen
  character(len=256) :: lookup
  character(len=:), allocatable :: name
  
  ! create file paths
  character(len=256) :: dom_id, tag, run_mode

  ierr = 0
  message = "read_fuse_control_file/"

  ! ----- initialize flag to write time series (modified if exist in the TOML) -----
  info%config%write_timeseries = .true.
  info%config%physics_mode = "original"
  info%config%diff_solver = differentiable_solver_config()
  obsolete_floor_seen = .false.
  refinement_seen = .false.
  cv_controls = .false.
  newton_controls = .false.

  ! ----- load the root TOML table -----
  call toml_load(tbl, trim(info%config%cli_opts%control_file), error=error)
  if (allocated(error)) then
    message = "problem loading toml file['"//trim(info%config%cli_opts%control_file)//"']: "//trim(error%message)
    ierr=10; return
  endif

  ! ----- get the top-level sections -----
  call tbl%get_keys(sections)
  if(.not.allocated(sections)) then
    message = "problem loading toml sections['"//trim(info%config%cli_opts%control_file)//"']"
    ierr=10; return
  endif

  ! ----- loop through sections -----
  do i = 1, size(sections)

    ! ----- load the TOML sub-table for the current section -----
    call get_value(tbl, trim(sections(i)%key), subtable, requested=.false.) 
    if(.not.associated(subtable)) then
      message = "problem loading toml sub-sections['"//trim(info%config%cli_opts%control_file)//"']:"//trim(sections(i)%key)
      ierr=10; return
    endif

    ! ----- get keys for a given section (sub-table) -----
    call subtable%get_keys(keys)
    
    ! ----- loop through the sub-table -----
    do j = 1, size(keys)

      ! ---------------------------------------------------------------------------------------------------------------
      ! ---------------------------------------------------------------------------------------------------------------

      ! ----- control file assignment block ---------------------------------------------------------------------------
      
      lookup = trim(sections(i)%key)//'.'//trim(keys(j)%key)

      select case(lookup)
        
        ! ---- files: paths ----
        case ("filepaths.input_dir"          ); call get_value(subtable, trim(keys(j)%key), info%files%input_path       , stat=istat)
        case ("filepaths.output_dir"         ); call get_value(subtable, trim(keys(j)%key), info%files%output_path      , stat=istat)
        case ("filepaths.settings_dir"       ); call get_value(subtable, trim(keys(j)%key), info%files%setngs_path      , stat=istat)

        ! ---- files: suffixes ----
        case ("input.hydromet_suffix"        ); call get_value(subtable, trim(keys(j)%key), info%files%suffix_hydromet  , stat=istat)
        case ("input.elevbands_suffix"       ); call get_value(subtable, trim(keys(j)%key), info%files%suffix_elev_bands, stat=istat)

        ! ---- pathway selection and differentiable solver controls ----
        case ("model.physics_mode")
          call get_value(subtable, trim(keys(j)%key), name, stat=istat)
          if (istat == 0) then
            if ((name == "original" .and. len(name) == 8) .or. &
                (name == "differentiable" .and. len(name) == 14)) then
              info%config%physics_mode = name
            else
              message=trim(message)//"invalid model.physics_mode: "//name
              ierr=20; return
            endif
          endif
        case ("differentiable_solver.backend")
          call get_value(subtable, trim(keys(j)%key), name, stat=istat)
          if (istat==0) then
            if (len(name)/=len_trim(name).or.(name/="implicit_euler".and.name/="cvodes")) then
              message=trim(message)//"invalid differentiable_solver.backend: "//name
              ierr=20; return
            endif
            info%config%diff_solver%backend=name
          endif
        case ("differentiable_solver.cvodes_rtol")
          cv_controls=.true.
          call get_value(subtable, trim(keys(j)%key), info%config%diff_solver%cvodes_rtol, stat=istat)
        case ("differentiable_solver.cvodes_atol")
          cv_controls=.true.
          call get_value(subtable, trim(keys(j)%key), info%config%diff_solver%cvodes_atol, stat=istat)
        case ("differentiable_solver.cvodes_qatol")
          cv_controls=.true.
          call get_value(subtable, trim(keys(j)%key), info%config%diff_solver%cvodes_qatol, stat=istat)
        case ("differentiable_solver.euler_substeps")
          refinement_seen=.true.
          call get_value(subtable, trim(keys(j)%key), info%config%diff_solver%euler_substeps, stat=istat)
        case ("differentiable_solver.err_iter_func")
          newton_controls=.true.
          call get_value(subtable, trim(keys(j)%key), info%config%diff_solver%err_iter_func, stat=istat)
        case ("differentiable_solver.err_iter_dx")
          newton_controls=.true.
          call get_value(subtable, trim(keys(j)%key), info%config%diff_solver%err_iter_dx, stat=istat)
        case ("differentiable_solver.fracstate_min")
          ! Preserve parsing of old, inactive differentiable controls in
          ! original mode. In differentiable mode give a migration diagnostic.
          call get_value(subtable, trim(keys(j)%key), obsolete_floor, stat=istat)
          obsolete_floor_seen = .true.
        case ("differentiable_solver.max_timestep_minutes")
          call get_value(subtable, trim(keys(j)%key), info%config%diff_solver%max_timestep_minutes, stat=istat)

        ! ---- files: settings filenames ----
        case ("model.decisions_file"         ); call get_value(subtable, trim(keys(j)%key), info%files%m_decisions      , stat=istat)
        case ("model.numerics_file"          ); call get_value(subtable, trim(keys(j)%key), info%files%mod_numerix      , stat=istat)
        case ("model.constraints_file"       ); call get_value(subtable, trim(keys(j)%key), info%files%constraints      , stat=istat)

        ! ---- files: forcing coordinate names ----
        case ("forcing_coords.time"          ); call get_value(subtable, trim(keys(j)%key), info%files%time_name        , stat=istat)
        case ("forcing_coords.latitude"      ); call get_value(subtable, trim(keys(j)%key), info%files%latitude_name    , stat=istat)
        case ("forcing_coords.longitude"     ); call get_value(subtable, trim(keys(j)%key), info%files%longitude_name   , stat=istat)

        ! ---- files: hydromet variable names ----
        case ("hydromet_vars.precip"         ); call get_value(subtable, trim(keys(j)%key), info%files%precip_name      , stat=istat)
        case ("hydromet_vars.temp"           ); call get_value(subtable, trim(keys(j)%key), info%files%temp_name        , stat=istat)
        case ("hydromet_vars.pet"            ); call get_value(subtable, trim(keys(j)%key), info%files%pet_name         , stat=istat)
        case ("hydromet_vars.qobs"           ); call get_value(subtable, trim(keys(j)%key), info%files%qobs_name        , stat=istat)

        ! ---- mizuRoute: namelist path/filenames ----
        case ("mizuRoute.namelist_path"      ); call get_value(subtable, trim(keys(j)%key), info%mrout%namelist_path    , stat=istat)
        case ("mizuRoute.namelist_file"      ); call get_value(subtable, trim(keys(j)%key), info%mrout%namelist_file    , stat=istat)

        ! ---- mizuRoute: runtime ----
        case ("mizuRoute.dt"                 ); call get_value(subtable, trim(keys(j)%key), info%mrout%dt               , stat=istat)
        case ("mizuRoute.methods"            ); call get_value(subtable, trim(keys(j)%key), info%mrout%methods          , stat=istat) 

        ! ---- hydrofabric: path/filenames ----
        case ("hydrofabric.hfabric_path"     ); call get_value(subtable, trim(keys(j)%key), info%ntopo%hfabric_path     , stat=istat)
        case ("hydrofabric.hfabric_file"     ); call get_value(subtable, trim(keys(j)%key), info%ntopo%hfabric_file     , stat=istat)
        case ("hydrofabric.hfabric_newfile"  ); call get_value(subtable, trim(keys(j)%key), info%ntopo%hfabric_newfile  , stat=istat)

        ! ---- hydrofabric: dimensions ----
        case ("hydrofabric.dname_hru"        ); call get_value(subtable, trim(keys(j)%key), info%ntopo%dname_hru        , stat=istat)
        case ("hydrofabric.dname_seg"        ); call get_value(subtable, trim(keys(j)%key), info%ntopo%dname_seg        , stat=istat)

        ! ---- hydrofabric: variable names ----
        case ("hydrofabric.varname_HRUid"    ); call get_value(subtable, trim(keys(j)%key), info%ntopo%varname_HRUid    , stat=istat)
        case ("hydrofabric.varname_segId"    ); call get_value(subtable, trim(keys(j)%key), info%ntopo%varname_segId    , stat=istat)
        case ("hydrofabric.varname_hruSegId" ); call get_value(subtable, trim(keys(j)%key), info%ntopo%varname_hruSegId , stat=istat)
        case ("hydrofabric.varname_downSegId"); call get_value(subtable, trim(keys(j)%key), info%ntopo%varname_downSegId, stat=istat)
        case ("hydrofabric.varname_area"     ); call get_value(subtable, trim(keys(j)%key), info%ntopo%varname_area     , stat=istat)
        case ("hydrofabric.varname_slope"    ); call get_value(subtable, trim(keys(j)%key), info%ntopo%varname_slope    , stat=istat)
        case ("hydrofabric.varname_length"   ); call get_value(subtable, trim(keys(j)%key), info%ntopo%varname_length   , stat=istat)

        ! ---- hydrofabric: network topology ----
        case ("hydrofabric.seg_outlet"       ); call get_value(subtable, trim(keys(j)%key), info%ntopo%idSegOut         , stat=istat)

        ! ---- remapping: filename ----
        case ("remapping.remap_file"         ); call get_value(subtable, trim(keys(j)%key), info%remap%remap_file       , stat=istat)
 
        ! ---- remapping: dimension names ----
        case ("remapping.dname_hru"          ); call get_value(subtable, trim(keys(j)%key), info%remap%dname_hru        , stat=istat)
        case ("remapping.dname_data"         ); call get_value(subtable, trim(keys(j)%key), info%remap%dname_data       , stat=istat)
        
        ! ---- remapping: variable names ----
        case ("remapping.vname_hruid"        ); call get_value(subtable, trim(keys(j)%key), info%remap%vname_hruid      , stat=istat)
        case ("remapping.vname_weight"       ); call get_value(subtable, trim(keys(j)%key), info%remap%vname_weight     , stat=istat)
        case ("remapping.vname_num_qhru"     ); call get_value(subtable, trim(keys(j)%key), info%remap%vname_num_qhru   , stat=istat)
        case ("remapping.vname_i_index"      ); call get_value(subtable, trim(keys(j)%key), info%remap%vname_i_index    , stat=istat)
        case ("remapping.vname_j_index"      ); call get_value(subtable, trim(keys(j)%key), info%remap%vname_j_index    , stat=istat)

        ! ---- config: output ----
        case ("output.write_timeseries"      ); call get_value(subtable, trim(keys(j)%key), info%config%write_timeseries, stat=istat)
        case ("output.variables"             ); call get_value(subtable, trim(keys(j)%key), outputvars                  , stat=istat)
        case ("output.model_id"              ); call get_value(subtable, trim(keys(j)%key), info%config%fmodel_id       , stat=istat)

        ! ---- config: periods ----
        case ("run_periods.date_start_sim"   ); call get_value(subtable, trim(keys(j)%key), info%config%date_start_sim  , stat=istat)
        case ("run_periods.date_end_sim"     ); call get_value(subtable, trim(keys(j)%key), info%config%date_end_sim    , stat=istat)
        case ("run_periods.date_start_eval"  ); call get_value(subtable, trim(keys(j)%key), info%config%date_start_eval , stat=istat)
        case ("run_periods.date_end_eval"    ); call get_value(subtable, trim(keys(j)%key), info%config%date_end_eval   , stat=istat)
        case ("run_periods.numtim_sub_str"   ); call get_value(subtable, trim(keys(j)%key), info%config%numtim_sub_str  , stat=istat)

        ! ---- config: calibration ----
        case ("calibration.metric"           ); call get_value(subtable, trim(keys(j)%key), info%config%metric          , stat=istat)
        case ("calibration.transfo"          ); call get_value(subtable, trim(keys(j)%key), info%config%transfo         , stat=istat)

        ! ---- config: SCE (read numeric, then next populate legacy strings) ----
        case ("sce.maxn"                     ); call get_value(subtable, trim(keys(j)%key), info%config%maxn            , stat=istat)
        case ("sce.kstop"                    ); call get_value(subtable, trim(keys(j)%key), info%config%kstop           , stat=istat)
        case ("sce.pcento"                   ); call get_value(subtable, trim(keys(j)%key), info%config%pcento          , stat=istat)

        ! --- output: desired variables ---

        ! ---- default case (something in the table that is not specified above) -----
        case default
          message = trim(message)// "unexpected entry: section = "//trim(sections(i)%key)//"; sub-section = "//trim(keys(j)%key)
          ierr=20; return
      
      end select ! (select key/value pair based on lookup)

      ! ---- error checking -----
      if(istat /= 0)then
        message=trim(message)// "get_value error: section = "//trim(sections(i)%key)//"; sub-section = "//trim(keys(j)%key)
        ierr=20; return
      endif

    end do  ! (looping through sub-sections)
  end do  ! (looping through sections)

  associate(s => info%config%diff_solver)
    if (refinement_seen) then
      if (info%config%physics_mode/="differentiable".or.s%backend/="implicit_euler") then
        message=trim(message)//"euler_substeps requires differentiable implicit_euler"
        ierr=20; return
      endif
      if (s%euler_substeps<1) then
        message=trim(message)//"euler_substeps must be positive"
        ierr=20; return
      endif
    endif
    if (s%backend=="cvodes") then
      if (info%config%physics_mode/="differentiable") then
        message=trim(message)//"cvodes requires model.physics_mode = differentiable"
        ierr=20; return
      endif
#ifndef FUSE_HAS_CVODES
      message=trim(message)//"cvodes requires a build with FUSE_SUNDIALS=ON"
      ierr=20; return
#endif
      if (newton_controls) then
        message=trim(message)//"remove Euler iteration controls when using cvodes"
        ierr=20; return
      endif
      if (.not.all(ieee_is_finite([s%cvodes_rtol,s%cvodes_atol,s%cvodes_qatol])).or. &
          min(s%cvodes_rtol,s%cvodes_atol,s%cvodes_qatol)<=0._wp) then
        message=trim(message)//"cvodes tolerances must be finite and positive"
        ierr=20; return
      endif
    else if (cv_controls) then
      message=trim(message)//"cvodes tolerances require differentiable_solver.backend = cvodes"
      ierr=20; return
    endif
  end associate

  ! Only original physics needs the historical numerics file.
  if (info%config%physics_mode == "original") then
    if (.not.allocated(info%files%mod_numerix)) then
      message=trim(message)//"model.numerics_file is required for original physics"
      ierr=20; return
    endif
  else
    if (obsolete_floor_seen) then
      message=trim(message)//"remove differentiable_solver.fracstate_min; the lower storage bound is now zero"
      ierr=20; return
    endif
    associate(solver => info%config%diff_solver)
      if (.not. all(ieee_is_finite([solver%err_iter_func, solver%err_iter_dx, &
                                   solver%max_timestep_minutes]))) then
        message=trim(message)//"differentiable_solver values must be finite"
        ierr=20; return
      endif
      if (solver%err_iter_func <= 0._wp .or. solver%err_iter_dx <= 0._wp) then
        message=trim(message)//"differentiable_solver iteration tolerances must be positive"
        ierr=20; return
      endif
      if (solver%max_timestep_minutes <= 0._wp) then
        message=trim(message)//"differentiable_solver.max_timestep_minutes must be positive"
        ierr=20; return
      endif
    end associate
  endif

  ! Validate the objective before reading data or creating output files.
  if (.not.allocated(info%config%metric) .or. .not.allocated(info%config%transfo)) then
    message=trim(message)//'calibration.metric and calibration.transfo are required'
    ierr=20; return
  endif
  if (.not.valid_metric(info%config%metric)) then
    message=trim(message)//'invalid calibration.metric: '//info%config%metric
    ierr=20; return
  endif
  if (.not.valid_transformation(info%config%transfo) .or. len_trim(info%config%transfo)>len(TRANSFO)) then
    message=trim(message)//'invalid calibration.transfo: '//info%config%transfo
    ierr=20; return
  endif

  ! ----- no model write for calibration -----

  if (trim(info%config%cli_opts%runmode) == 'sce')  info%config%write_timeseries = .false.

  ! ---- process list of output variables ----
 
  ! get number of output variables 
  if ( associated(outputvars) ) then
    info%config%nOutput = len(outputvars)
  else
    info%config%nOutput = 0
  endif

  ! allocate space in the FUSE info data structures (includes nOutput=0)
  allocate(info%config%outvar_names(info%config%nOutput), stat=ierr)
  if (ierr /= 0) then
    message=trim(message)//"unable to allocate space for the outputvars vector"
    return
  endif

  ! get list of output variables: does not execute loop when nOutput = 0
  do k = 1, info%config%nOutput

    ! parse toml value
    call get_value(outputvars, k, name, stat=ierr)
    if (ierr /= 0) then
      write(message,'(A,I0)') trim(message)//"unable to read variable, k =", k
      return
    endif

    ! populate FUSE structure
    info%config%outvar_names(k) = trim(name)
    
  end do

  ! ---- populate legacy strings ----
  write(info%config%maxn_str,  '(i0)'     ) info%config%maxn
  write(info%config%kstop_str, '(i0)'     ) info%config%kstop
  write(info%config%pcento_str,'(es20.10)') info%config%pcento

  ! ---- domain id, run mode and tag for output files ----
  dom_id   = trim(info%config%cli_opts%domain_id)
  run_mode = trim(info%config%cli_opts%runmode)

  tag = ""
  if(allocated(info%config%cli_opts%tag)) tag = trim(info%config%cli_opts%tag)

  ! ---- runtime options inferred from available control files ----
  do_remapping = allocated(info%remap%remap_file)
  do_mizuRoute = allocated(info%ntopo%hfabric_file)

  ! ---- derived input filenames ----
  info%files%hydromet_file  = trim(dom_id)//trim(info%files%suffix_hydromet)
  info%files%elevbands_file = trim(dom_id)//trim(info%files%suffix_elev_bands)

  ! ---- derived output base name ----
  info%files%fname_tempry = trim(info%files%output_path)// &
                            trim(dom_id)//'_'//trim(info%config%fmodel_id)//'_'//trim(tag)

  ! ---- final filenames ----
  info%files%fname_netcdf_hmet = trim(info%files%input_path)//trim(info%files%hydromet_file)
  info%files%fname_netcdf_runs = trim(info%files%fname_tempry)//'_runs_'//trim(run_mode)//'.nc'
  info%files%fname_netcdf_para = trim(info%files%fname_tempry)//'_para_'//trim(run_mode)//'.nc'

  ! ---- populate legacy modules ----
  call export_domain_to_legacy(info)

  end subroutine read_fuse_control_file

  ! -------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------
  
  ! ----- export domain config variables to legacy modules ------------------------------

  subroutine export_domain_to_legacy(info)
  use model_defn, only: FNAME_TEMPRY, FNAME_NETCDF_RUNS, FNAME_NETCDF_PARA
  use multiparam, only: MAXN, KSTOP, PCENTO

  implicit none

  type(fuse_info), intent(in)  :: info

  ! ---- populate legacy module globals  ----

  SETNGS_PATH       = trim(info%files%setngs_path)
  INPUT_PATH        = trim(info%files%input_path)
  OUTPUT_PATH       = trim(info%files%output_path)
  suffix_hydromet   = trim(info%files%suffix_hydromet)
  suffix_elev_bands = trim(info%files%suffix_elev_bands)
  CONSTRAINTS       = trim(info%files%constraints)
  if (info%config%physics_mode == "original") MOD_NUMERIX = trim(info%files%mod_numerix)
  M_DECISIONS       = trim(info%files%m_decisions)

  FMODEL_ID         = trim(info%config%fmodel_id)

  date_start_sim    = trim(info%config%date_start_sim)
  date_end_sim      = trim(info%config%date_end_sim)
  date_start_eval   = trim(info%config%date_start_eval)
  date_end_eval     = trim(info%config%date_end_eval)
  numtim_sub_str    = trim(info%config%numtim_sub_str)

  METRIC            = trim(info%config%metric)
  TRANSFO           = trim(info%config%transfo)

  MAXN              = info%config%maxn
  KSTOP             = info%config%kstop
  PCENTO            = info%config%pcento

  MAXN_str          = trim(info%config%maxn_str)
  KSTOP_str         = trim(info%config%kstop_str)
  PCENTO_str        = trim(info%config%pcento_str)

  ! populate module model_defn
  FNAME_TEMPRY      = trim(info%files%fname_tempry)
  FNAME_NETCDF_RUNS = trim(info%files%fname_netcdf_runs)
  FNAME_NETCDF_PARA = trim(info%files%fname_netcdf_para)
  
  ! populate shared public variable in this module (fuse_filemanager)
  MBANDS_NC = trim(info%files%elevbands_file)
  
  ! populate module multiparam
  MAXN   = info%config%maxn
  KSTOP  = info%config%kstop
  PCENTO = info%config%pcento
  
  ! ---- logging ----
  print *, 'Paths defined in file manager:'
  print *, 'SETNGS_PATH:', trim(info%files%setngs_path)
  print *, 'INPUT_PATH:',  trim(info%files%input_path)
  print *, 'OUTPUT_PATH:', trim(info%files%output_path)
  
  print *, 'Dates defined in file manager:'
  print *, 'date_start_sim:',  trim(info%config%date_start_sim)
  print *, 'date_end_sim:',    trim(info%config%date_end_sim)
  print *, 'date_start_eval:', trim(info%config%date_start_eval)
  print *, 'date_end_eval:',   trim(info%config%date_end_eval)
  print *, 'numtim_sub_str:',  trim(info%config%numtim_sub_str)
  
  end subroutine export_domain_to_legacy

!----------------------------------------------------
END MODULE fuse_filemanager

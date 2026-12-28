module setup_model_definition_MODULE

  USE nrtype
  USE info_types, only: fuse_info
  USE info_types, only: cli_options
  USE work_types, only: fuse_work
  USE domain_types, only: domain_data
  USE multiparam_types, only: PARATT

  implicit none

  private
  public :: setup_model_definition

contains

  subroutine setup_model_definition(info, work, domain, APAR, BL, BU, err, message)

  ! access subroutines
  use uniquemodl_module, only: uniquemodl                   ! Defines unique strings for all FUSE models
  use GETPARMETA_module, only: GETPARMETA                   ! Reads parameter metadata from the parameter constraints file
  use selectmodl_module, only: selectmodl                   ! reads model control file
  use ASSIGN_STT_module, only: ASSIGN_STT                   ! state definitions:     data are stored in module model_defn
  use ASSIGN_FLX_module, only: ASSIGN_FLX                   ! flux definitions:      data are stored in module model_defn
  use ASSIGN_PAR_module, only: ASSIGN_PAR                   ! parameter definitions: data are stored in module multiparam
  use PAR_DERIVE_module, only: PAR_DERIVE                   ! Compute derived model parameters (bucket sizes, etc.)
  USE DEF_SSTATS_MODULE, only: DEF_SSTATS                   ! define summary statistics
  USE DEF_PARAMS_MODULE, only: DEF_PARAMS                   ! define model parameters
  USE DEF_OUTPUT_MODULE, only: DEF_OUTPUT                   ! define model output
  USE getpar_str_module, only: GETPAR_STR                   ! extracts parameter metadata

  ! Legacy model-definition modules.
  ! These variables are produced by the original FUSE model-definition
  ! routines and are copied into the explicit FUSE data structures
  ! (info, work, and domain) during setup.
  USE model_defn, only: NSTATE             ! number of state variables
  use model_defn, only: SMODL
  use model_defnames, only: iopt_temp_index
  USE multiparam, only: NUMPAR             ! number of paramters for the current model
  USE multiparam, only: LPARAM             ! list of model parameters
  USE multiparam, only: MAXN               ! maximum number of function evaluations in SCE -- used for NUMPSET
  USE multiforce, only: NUMPSET            ! number of model parameter sets

  implicit none

  ! input
  type(fuse_info)     , intent(inout)               :: info            ! the fuse info structure that stores "everything"
  type(fuse_work)     , intent(inout)               :: work            ! structures that depend on nState/nPar
  type(domain_data)   , intent(in)                  :: domain          ! the fuse domain structure that stores data arrays

  ! output
  real(wp)            , intent(out) , allocatable   :: aPar(:)         ! parameter vector
  real(wp)            , intent(out) , allocatable   :: BL(:), BU(:)    ! parameter bounds
  integer(i4b)        , intent(out)                 :: err             ! error code
  character(len=1024) , intent(out)                 :: message         ! error message

  ! ----- internal -----------------------------------------------------------------------
  INTEGER(I4B)                                      :: IPAR            ! parameter index
  INTEGER(I4B)                                      :: NMOD            ! number of models
  TYPE(PARATT)                                      :: PARAM_META      ! parameter metadata (model parameters)
  CHARACTER(LEN=1024)                               :: CMESSAGE        ! error message
  ! ----- output dimensions --------------------------------------------------------------
  integer(i4b) :: nx, ny, nt, nb, nSet, nPar
  ! ---------------------------------------------------------------------------------------
  associate(fmodel_id => info%config%fmodel_id)    ! use info as truth where possible
  ! ---------------------------------------------------------------------------------------
  err=0; message='setup_model_definition/'

  ! ----- define characteristics of the current model -------------------------------------

  ! Define model attributes (valid for all models)
  CALL UNIQUEMODL(NMOD)                   ! get nmod unique models: stored in module model_defn; NMOD is intent(out)
  CALL GETPARMETA(work, ERR, CMESSAGE)    ! read parameter metadata from constraints txt file (parameter bounds etc.)
  if (err/=0)then; message=trim(message)//trim(cmessage); err=20; return; endif

  ! Identify a single model: FMODEL_ID is read from the control file and used to build string for zDecisions
  CALL SELECTMODL(FMODEL_ID, info%config%physics_mode, ERR=ERR, MESSAGE=CMESSAGE) ! FMODEL_ID is intent(in)
  if (err/=0)then; message=trim(message)//trim(cmessage); err=20; return; endif

  ! Validate the physics pathway before allocating work or creating output files.
  call validate_physics_mode(info, err, cmessage)
  if (err/=0)then; message=trim(message)//trim(cmessage); return; endif

  ! Preserve the common reader's historical tolerance. Enforce the stricter
  ! existing snow-kernel requirement only for active differentiable snow.
  if (info%config%physics_mode == "differentiable" .and. SMODL%iSNOWM == iopt_temp_index) then
    call validate_diff_snow_band_areas(info, domain, err, cmessage)
    if (err/=0)then; message=trim(message)//trim(cmessage); return; endif
  endif

  ! Define list of states and fluxes for the current model
  ! NOTE: these definitions are global, so OK to be stored in a shared module
  CALL ASSIGN_STT()        ! state definitions are stored in module model_defn
  CALL ASSIGN_FLX()        ! flux definitions are stored in module model_defn
  CALL ASSIGN_PAR()        ! parameter definitions are stored in module multiparam

  ! save information in global data structures
  info%config%nState    = NSTATE   ! NSTATE is in module model_defn
  info%config%nParam    = NUMPAR   ! NSTATE is in module multiparam
  info%config%listParam = LPARAM(1:NUMPAR)   ! (performs allocation) LPARAM is in module multiparam

  ! ----- initialize parameters, statistics, and output -----------------------------------

  ! get number of parameter sets
  ! will be used to define the parameter set dimension of the NetCDF files
  select case(trim(info%config%cli_opts%runmode))

    ! options that run with a single parameter set
    case('def', 'idx', 'opt'); NUMPSET = 1

    ! use NUMPSET =1.2MAXN since final number of parameter sets produced by SCE is unknown
    case('sce');               NUMPSET = MAXN+1

    ! check
    case default
     message=trim(message)//'opts%runmode is unknown: '//trim(info%config%cli_opts%runmode)
     err=20; return

  end select

  ! save the number of parameter sets in the global info structure
  info%config%nSets = NUMPSET

  ! define NetCDF files
  CALL DEF_PARAMS(info%config%nSets, info%config%physics_mode, info%config%diff_solver)  ! define model parameters
  CALL DEF_OUTPUT(info, domain)       ! define model output time series (nPar used for parameter derivatives)
  CALL DEF_SSTATS(info%config%diff_solver%backend)                   ! define summary statistics (REDEF)

  ! get parameter bounds and random numbers
  ALLOCATE(APAR(NUMPAR),BL(NUMPAR),BU(NUMPAR))

  DO IPAR=1,NUMPAR
   CALL GETPAR_STR(info%config%listParam(iPar)%parname, PARAM_META)
   BL(IPAR)   = PARAM_META%PARLOW  ! lower boundary
   BU(IPAR)   = PARAM_META%PARUPP  ! upper boundary
   APAR(IPAR) = PARAM_META%PARDEF  ! using default parameter values
  END DO

  end associate

  end subroutine setup_model_definition

  subroutine validate_physics_mode(info, err, message)
    use model_defn, only: SMODL
    use model_defnames
    use fuse_globaldata, only: isPrint
    type(fuse_info), intent(in) :: info
    integer(i4b), intent(out) :: err
    character(*), intent(out) :: message

    err = 20
    message = "validate_physics_mode/"
    ! Apply the same structural compatibility rule to both physics paths.
    ! Keep the historical enumeration in UNIQUEMODL/SELECTMODL unchanged.
    if (SMODL%iQPERC == iopt_perc_lower) then
      if (.not. sac_percolation_compatible(SMODL%iARCH2)) then
        message=trim(message)//"SAC percolation (perc_lower) requires a finite-capacity groundwater reservoir "// &
                "(tens2pll_2 or fixedsiz_2); got "//trim(desc_int2str(SMODL%iARCH2))
        return
      endif
    endif
    select case (info%config%physics_mode)
    case ("original")
      ! Preserve the original solver family and existing decision combinations.
    case ("differentiable")
      ! Both soil backends share the forcing interval limit and structure.
      if (info%config%diff_solver%max_timestep_minutes/(24._wp*60._wp) < info%time%deltim_days) then
        message=trim(message)//"differentiable physics requires max timestep >= forcing interval"
        return
      endif
      ! Initial conservative allowlist: the audited two-store Jacobian.
      if (SMODL%iARCH1 /= iopt_onestate_1 .or. SMODL%iARCH2 /= iopt_unlimpow_2) then
        message=trim(message)//"differentiable physics requires onestate_1 and unlimpow_2"
        return
      endif
      if (SMODL%iQSURF /= iopt_arno_x_vic .or. SMODL%iQPERC /= iopt_perc_w2sat) then
        message=trim(message)//"differentiable physics requires arno_x_vic and perc_w2sat"
        return
      endif
      if (SMODL%iESOIL /= iopt_sequential .or. SMODL%iQINTF /= iopt_intflwnone) then
        message=trim(message)//"differentiable physics requires sequential and intflwnone"
        return
      endif
      if (SMODL%iINTRC /= iopt_no_intrcep) then
        message=trim(message)//"differentiable physics requires no_intrcep"
        return
      endif
      if (SMODL%iRFERR /= iopt_multiplc_e) then
        message=trim(message)//"differentiable physics currently requires multiplc_e"
        return
      endif
    case default
      message=trim(message)//"unknown physics mode: "//info%config%physics_mode
      return
    end select
    err = 0
    if (isPrint) print '(A)', "Physics mode = "//trim(info%config%physics_mode)
    if (isPrint.and.info%config%physics_mode=="differentiable") &
      print '(A)', "Soil solver = "//trim(info%config%diff_solver%backend)
  end subroutine validate_physics_mode

  ! Band areas are invariant over all time steps and calibration trials.
  ! Check the same unmasked land units used by the snow kernel before any
  ! parameter or time-series file is created. Do not normalize the input.
  subroutine validate_diff_snow_band_areas(info, domain, err, message)
    use update_swe_diff_module, only: DIFF_SNOW_AF_TOL
    type(fuse_info), intent(in) :: info
    type(domain_data), intent(in) :: domain
    integer(i4b), intent(out) :: err
    character(*), intent(out) :: message
    integer(i4b) :: i,j
    real(wp) :: afsum

    err = 0
    message = ''
    do j=1,info%space%ny_local
      do i=1,info%space%nx_local
        if (domain%elev_mask(i,j)) cycle
        afsum = sum(domain%bands_info(i,j,:)%AF)
        if (abs(afsum-1._wp) > DIFF_SNOW_AF_TOL) then
          err = 20
          write(message,'(a,i0,a,i0,a,es24.16e3,a,es12.4e3)') &
            'differentiable snow area fractions: (i,j)=(', i, ',', info%space%y_start_global+j-1, &
            ') sum=', afsum, ' tol=', DIFF_SNOW_AF_TOL
          return
        endif
      enddo
    enddo
  end subroutine validate_diff_snow_band_areas

end module setup_model_definition_MODULE

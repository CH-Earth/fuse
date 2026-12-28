MODULE PAREXTRACT_MODULE
 
  USE nrtype                                            ! variable types, etc.
  
  IMPLICIT NONE
 
  private
  public :: PAREXTRACT                   ! make function public

  CONTAINS
  
  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------------------
  PURE FUNCTION PAREXTRACT(PARNAME, physics_mode, solver)
  ! ---------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Martyn Clark, 2007
  ! Modified by Martyn Clark to remove elevation band parameters (handled separately)
  ! Modified by Cyril Thebault to include interception, 7/2026
  ! ---------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  ! Extracts parameter from data structures
  ! ---------------------------------------------------------------------------------------
  USE model_numerix                                     ! legacy model numerix parameters
  use info_types, only: differentiable_solver_config
  use implicit_solve_module, only: diff_max_iterations
  USE fuse_globaldata, only: NA_VALUE_SP                     ! missing value
  USE multiparam, only: MPARAM, DPARAM, SOBOL_INDX      ! model parameters
  USE multibands, only: Z_FORCING                       ! scalar variables from elevation bands
  IMPLICIT NONE
  ! input
  character(*), intent(in)               :: physics_mode
  type(differentiable_solver_config), intent(in) :: solver
  CHARACTER(*), INTENT(IN)               :: PARNAME     ! parameter name
  ! internal
  REAL(WP)                               :: XVAR        ! variable
  ! output
  REAL(WP)                               :: PAREXTRACT  ! FUNCTION name
  ! ---------------------------------------------------------------------------------------
  ! Keep the historical output inventory. Only report settings that actually
  ! apply to the differentiable solver; other legacy numerix fields are missing.
  if (physics_mode == "differentiable") then
    if (solver%backend=='cvodes') then
      select case (trim(parname))
        case ('SOLUTION'); parextract=5._wp; return
        case ('TIMSTEP_TYP'); parextract=real(ts_adapt,wp); return
        case ('ERRITERFUNC','ERR_ITER_DX','NITER_TOTAL'); parextract=NA_VALUE_SP; return
      end select
    endif
    select case (trim(parname))
      case ('SOLUTION');    parextract = real(implicit_euler, wp); return
      case ('TIMSTEP_TYP'); parextract = real(ts_fixed, wp); return
      case ('ERRITERFUNC'); parextract = solver%err_iter_func; return
      case ('ERR_ITER_DX'); parextract = solver%err_iter_dx; return
      case ('FSTATE_MIN');  parextract = 0._wp; return ! physical lower bound; not a solver control
      case ('MAX_TSTEP');   parextract = solver%max_timestep_minutes/(24._wp*60._wp); return
      case ('NITER_TOTAL'); parextract = real(diff_max_iterations, wp); return
      case ('INITL_GUESS','JAC_RECOMPT','CK_OVRSHOOT','SMALL_ESTEP','ERRTRUNCABS', &
            'ERRTRUNCREL','THRESH_FRZE','STEP_SAFETY','RMIN','RMAX','MIN_TSTEP')
        parextract = NA_VALUE_SP; return
    end select
  endif

  SELECT CASE (TRIM(PARNAME))
   
   ! model parameters
   CASE ('RFERR_ADD')  ; XVAR = MPARAM%RFERR_ADD
   CASE ('RFERR_MLT')  ; XVAR = MPARAM%RFERR_MLT
   CASE ('RFH1_MEAN')  ; XVAR = MPARAM%RFH1_MEAN
   CASE ('RFH2_SDEV')  ; XVAR = MPARAM%RFH2_SDEV
   CASE ('RH1P_MEAN')  ; XVAR = MPARAM%RH1P_MEAN
   CASE ('RH1P_SDEV')  ; XVAR = MPARAM%RH1P_SDEV
   CASE ('RH2P_MEAN')  ; XVAR = MPARAM%RH2P_MEAN
   CASE ('RH2P_SDEV')  ; XVAR = MPARAM%RH2P_SDEV
   CASE ('REFSINT_0')  ; XVAR = MPARAM%REFSINT_0
   CASE ('MAXWATR_1')  ; XVAR = MPARAM%MAXWATR_1
   CASE ('MAXWATR_2')  ; XVAR = MPARAM%MAXWATR_2
   CASE ('FRACTEN')    ; XVAR = MPARAM%FRACTEN
   CASE ('FRCHZNE')    ; XVAR = MPARAM%FRCHZNE
   CASE ('FPRIMQB')    ; XVAR = MPARAM%FPRIMQB
   CASE ('RTFRAC1')    ; XVAR = MPARAM%RTFRAC1
   CASE ('PERCRTE')    ; XVAR = MPARAM%PERCRTE
   CASE ('PERCEXP')    ; XVAR = MPARAM%PERCEXP
   CASE ('SACPMLT')    ; XVAR = MPARAM%SACPMLT
   CASE ('SACPEXP')    ; XVAR = MPARAM%SACPEXP
   CASE ('PERCFRAC')   ; XVAR = MPARAM%PERCFRAC
   CASE ('FRACLOWZ')   ; XVAR = MPARAM%FRACLOWZ
   CASE ('IFLWRTE')    ; XVAR = MPARAM%IFLWRTE
   CASE ('BASERTE')    ; XVAR = MPARAM%BASERTE
   CASE ('QB_POWR')    ; XVAR = MPARAM%QB_POWR
   CASE ('QB_PRMS')    ; XVAR = MPARAM%QB_PRMS
   CASE ('QBRATE_2A')  ; XVAR = MPARAM%QBRATE_2A
   CASE ('QBRATE_2B')  ; XVAR = MPARAM%QBRATE_2B
   CASE ('SAREAMAX')   ; XVAR = MPARAM%SAREAMAX
   CASE ('AXV_BEXP')   ; XVAR = MPARAM%AXV_BEXP
   CASE ('LOGLAMB')    ; XVAR = MPARAM%LOGLAMB
   CASE ('TISHAPE')    ; XVAR = MPARAM%TISHAPE
   CASE ('TIMEDELAY')  ; XVAR = MPARAM%TIMEDELAY
   CASE ('MBASE')      ; XVAR = MPARAM%MBASE
   CASE ('MFMAX')      ; XVAR = MPARAM%MFMAX
   CASE ('MFMIN')      ; XVAR = MPARAM%MFMIN
   CASE ('PXTEMP')     ; XVAR = MPARAM%PXTEMP
   CASE ('OPG')        ; XVAR = MPARAM%OPG
   CASE ('LAPSE')      ; XVAR = MPARAM%LAPSE
   
   ! derived parameters
   CASE ('MAXTENS_1')  ; XVAR = DPARAM%MAXTENS_1
   CASE ('MAXTENS_1A') ; XVAR = DPARAM%MAXTENS_1A 
   CASE ('MAXTENS_1B') ; XVAR = DPARAM%MAXTENS_1B
   CASE ('MAXFREE_1')  ; XVAR = DPARAM%MAXFREE_1
   CASE ('MAXTENS_2')  ; XVAR = DPARAM%MAXTENS_2
   CASE ('MAXFREE_2')  ; XVAR = DPARAM%MAXFREE_2
   CASE ('MAXFREE_2A') ; XVAR = DPARAM%MAXFREE_2A
   CASE ('MAXFREE_2B') ; XVAR = DPARAM%MAXFREE_2B
   CASE ('QBSAT')      ; XVAR = DPARAM%QBSAT
   CASE ('RTFRAC2')    ; XVAR = DPARAM%RTFRAC2
   CASE ('POWLAMB')    ; XVAR = DPARAM%POWLAMB
   CASE ('MAXPOW')     ; XVAR = DPARAM%MAXPOW
   
   ! scalar elevation bands information
   CASE ('Z_FORCING')  ; XVAR = Z_FORCING
   
   ! numerical solution parameters
   CASE ('SOLUTION')   ; XVAR = REAL(SOLUTION_METHOD, KIND(WP))
   CASE ('TIMSTEP_TYP'); XVAR = REAL(TEMPORAL_ERROR_CONTROL, KIND(WP))
   CASE ('INITL_GUESS'); XVAR = REAL(INITIAL_NEWTON, KIND(WP))
   CASE ('JAC_RECOMPT'); XVAR = REAL(JAC_RECOMPUTE, KIND(WP))
   CASE ('CK_OVRSHOOT'); XVAR = REAL(CHECK_OVERSHOOT, KIND(WP)) 
   CASE ('SMALL_ESTEP'); XVAR = REAL(SMALL_ENDSTEP, KIND(WP)) 
   CASE ('ERRTRUNCABS'); XVAR = ERR_TRUNC_ABS
   CASE ('ERRTRUNCREL'); XVAR = ERR_TRUNC_REL
   CASE ('ERRITERFUNC'); XVAR = ERR_ITER_FUNC
   CASE ('ERR_ITER_DX'); XVAR = ERR_ITER_DX
   CASE ('THRESH_FRZE'); XVAR = THRESH_FRZE
   CASE ('FSTATE_MIN') ; XVAR = FRACSTATE_MIN
   CASE ('STEP_SAFETY'); XVAR = SAFETY
   CASE ('RMIN')       ; XVAR = RMIN
   CASE ('RMAX')       ; XVAR = RMAX
   CASE ('NITER_TOTAL'); XVAR = REAL(NITER_TOTAL, KIND(WP))
   CASE ('MIN_TSTEP')  ; XVAR = MIN_TSTEP
   CASE ('MAX_TSTEP')  ; XVAR = MAX_TSTEP
   
   ! Sobol identifier
   CASE ('SOBOL_INDX') ; XVAR = REAL(SOBOL_INDX, KIND(WP))
   
   ! Set to missing if not found
   case default;         XVAR = NA_VALUE_SP
  
  END SELECT
  
  ! and, save the output
  PAREXTRACT = XVAR
  ! ---------------------------------------------------------------------------------------
  END FUNCTION PAREXTRACT

END MODULE PAREXTRACT_MODULE

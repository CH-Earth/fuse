module varextract_module

  use nrtype
  use iso_fortran_env, only: real32
  use domain_types, only: domain_data
  use fuse_globaldata, only: NA_VALUE_SP

  implicit none
  private
  public :: varextract_3d

contains

  subroutine varextract_3d(domain, varname, nspat1, nspat2, numtim, xout)
  ! ---------------------------------------------------------------------------------------
  USE model_numerix
  implicit none

  type(domain_data), intent(in) :: domain
  character(*),      intent(in) :: varname
  integer(i4b),      intent(in) :: nspat1, nspat2, numtim

  ! NetCDF output buffer (matches NF90_FLOAT)
  real(real32), intent(out) :: xout(nspat1, nspat2, numtim)

  ! ---------------------------------------------------------------------------------------
  ! the length of the temporal dimension of the state variables (domain%state)
  ! is greater by one time step. Output the end state of each interval,
  ! omitting the initial state at index 1.
  
  SELECT CASE (TRIM(VARNAME))
  
   ! extract forcing data
   CASE ('ppt')        ; xout = real(domain%force(:,:,1:numtim)%PPT ,        kind=real32)
   CASE ('temp')       ; xout = real(domain%force(:,:,1:numtim)%TEMP,        kind=real32) 
   CASE ('pet')        ; xout = real(domain%force(:,:,1:numtim)%PET ,        kind=real32) 
   
   ! extract model states
   CASE ('tens_1')     ; xout = real(domain%state(:,:,2:numtim+1)%TENS_1 ,     kind=real32)
   CASE ('tens_1a')    ; xout = real(domain%state(:,:,2:numtim+1)%TENS_1A,     kind=real32)
   CASE ('tens_1b')    ; xout = real(domain%state(:,:,2:numtim+1)%TENS_1B,     kind=real32)
   CASE ('free_1')     ; xout = real(domain%state(:,:,2:numtim+1)%FREE_1 ,     kind=real32)
   CASE ('watr_1')     ; xout = real(domain%state(:,:,2:numtim+1)%WATR_1 ,     kind=real32)
   CASE ('tens_2')     ; xout = real(domain%state(:,:,2:numtim+1)%TENS_2 ,     kind=real32)
   CASE ('free_2')     ; xout = real(domain%state(:,:,2:numtim+1)%FREE_2 ,     kind=real32)
   CASE ('free_2a')    ; xout = real(domain%state(:,:,2:numtim+1)%FREE_2A,     kind=real32)
   CASE ('free_2b')    ; xout = real(domain%state(:,:,2:numtim+1)%FREE_2B,     kind=real32)
   CASE ('watr_2')     ; xout = real(domain%state(:,:,2:numtim+1)%WATR_2 ,     kind=real32)
   CASE ('swe_tot')    ; xout = real(domain%state(:,:,2:numtim+1)%swe_tot,     kind=real32)
   
   ! extract model fluxes
   CASE ('eff_ppt')    ; xout = real(domain%flux(:,:,1:numtim)%EFF_PPT    , kind=real32)
   CASE ('satarea')    ; xout = real(domain%flux(:,:,1:numtim)%SATAREA    , kind=real32)
   CASE ('qsurf')      ; xout = real(domain%flux(:,:,1:numtim)%QSURF      , kind=real32)
   CASE ('evap_1a')    ; xout = real(domain%flux(:,:,1:numtim)%EVAP_1A    , kind=real32)
   CASE ('evap_1b')    ; xout = real(domain%flux(:,:,1:numtim)%EVAP_1B    , kind=real32)
   CASE ('evap_1')     ; xout = real(domain%flux(:,:,1:numtim)%EVAP_1     , kind=real32)
   CASE ('evap_2')     ; xout = real(domain%flux(:,:,1:numtim)%EVAP_2     , kind=real32)
   CASE ('rchr2excs')  ; xout = real(domain%flux(:,:,1:numtim)%RCHR2EXCS  , kind=real32)
   CASE ('tens2free_1'); xout = real(domain%flux(:,:,1:numtim)%TENS2FREE_1, kind=real32) 
   CASE ('oflow_1')    ; xout = real(domain%flux(:,:,1:numtim)%OFLOW_1    , kind=real32)
   CASE ('tens2free_2'); xout = real(domain%flux(:,:,1:numtim)%TENS2FREE_2, kind=real32)  
   CASE ('qintf_1')    ; xout = real(domain%flux(:,:,1:numtim)%QINTF_1    , kind=real32)
   CASE ('qperc_12')   ; xout = real(domain%flux(:,:,1:numtim)%QPERC_12   , kind=real32)
   CASE ('qbase_2')    ; xout = real(domain%flux(:,:,1:numtim)%QBASE_2    , kind=real32)
   CASE ('qbase_2a')   ; xout = real(domain%flux(:,:,1:numtim)%QBASE_2A   , kind=real32)
   CASE ('qbase_2b')   ; xout = real(domain%flux(:,:,1:numtim)%QBASE_2B   , kind=real32)
   CASE ('oflow_2')    ; xout = real(domain%flux(:,:,1:numtim)%OFLOW_2    , kind=real32)
   CASE ('oflow_2a')   ; xout = real(domain%flux(:,:,1:numtim)%OFLOW_2A   , kind=real32)
   CASE ('oflow_2b')   ; xout = real(domain%flux(:,:,1:numtim)%OFLOW_2B   , kind=real32)
   
   ! extract extrapolation errors
   CASE ('err_tens_1') ; xout = real(domain%flux(:,:,1:numtim)%ERR_TENS_1 , kind=real32)
   CASE ('err_tens_1a'); xout = real(domain%flux(:,:,1:numtim)%ERR_TENS_1A, kind=real32)
   CASE ('err_tens_1b'); xout = real(domain%flux(:,:,1:numtim)%ERR_TENS_1B, kind=real32)
   CASE ('err_free_1') ; xout = real(domain%flux(:,:,1:numtim)%ERR_FREE_1 , kind=real32)
   CASE ('err_watr_1') ; xout = real(domain%flux(:,:,1:numtim)%ERR_WATR_1 , kind=real32)
   CASE ('err_tens_2') ; xout = real(domain%flux(:,:,1:numtim)%ERR_TENS_2 , kind=real32)
   CASE ('err_free_2') ; xout = real(domain%flux(:,:,1:numtim)%ERR_FREE_2 , kind=real32)
   CASE ('err_free_2a'); xout = real(domain%flux(:,:,1:numtim)%ERR_FREE_2A, kind=real32)
   CASE ('err_free_2b'); xout = real(domain%flux(:,:,1:numtim)%ERR_FREE_2B, kind=real32)
   CASE ('err_watr_2') ; xout = real(domain%flux(:,:,1:numtim)%ERR_WATR_2 , kind=real32)
   
   ! time check
   CASE ('chk_time')   ; xout = real(domain%flux(:,:,1:numtim)%CHK_TIME,    kind=real32)
   
   ! extract model runoff
   CASE ('q_instnt')   ; xout = real(domain%route(:,:,1:numtim)%Q_INSTNT,    kind=real32)
   CASE ('q_routed')   ; xout = real(domain%route(:,:,1:numtim)%Q_ROUTED,    kind=real32)
   
   ! extract information on numerical solution (shared in MODULE model_numerix)
   ! TODO: Check the need for this -- broadcasting scalars to the 3-d field
   CASE ('num_funcs')  ; xout = real(NUM_FUNCS    , kind=real32)
     where (domain%flux(:,:,1:numtim)%soil_steps>=0) xout=real(domain%flux(:,:,1:numtim)%soil_rhs,real32)
   CASE ('numjacobian'); xout = real(NUM_JACOBIAN , kind=real32)
     where (domain%flux(:,:,1:numtim)%soil_steps>=0) xout=real(domain%flux(:,:,1:numtim)%soil_jac,real32)
   CASE ('sub_accept') ; xout = real(NUMSUB_ACCEPT, kind=real32)
     where (domain%flux(:,:,1:numtim)%soil_steps>=0) xout=real(domain%flux(:,:,1:numtim)%soil_steps,real32)
   CASE ('sub_reject') ; xout = real(NUMSUB_REJECT, kind=real32)
     where (domain%flux(:,:,1:numtim)%soil_steps>=0) xout=real(domain%flux(:,:,1:numtim)%soil_errors,real32)
   CASE ('sub_noconv') ; xout = real(NUMSUB_NOCONV, kind=real32)
     where (domain%flux(:,:,1:numtim)%soil_steps>=0) xout=real(domain%flux(:,:,1:numtim)%soil_failures,real32)
   CASE ('max_iterns') ; xout = real(MAXNUM_ITERNS, kind=real32)
     where (domain%flux(:,:,1:numtim)%soil_steps>=0) xout=real(domain%flux(:,:,1:numtim)%soil_max_iter,real32)

   ! default
   case default;         xout = NA_VALUE_SP 

  END SELECT
  
  ! ---------------------------------------------------------------------------------------
  END SUBROUTINE VAREXTRACT_3d

END MODULE VAREXTRACT_MODULE

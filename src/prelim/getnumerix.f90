SUBROUTINE GETNUMERIX(err, message, physics_mode)
! ---------------------------------------------------------------------------------------
! Creator:
! --------
! Martyn Clark, 2009
! ---------------------------------------------------------------------------------------
! Purpose:
! --------
! Reads decisions/parameters that defines the numerical scheme
! ---------------------------------------------------------------------------------------
! Modules Modified:
! -----------------
! MODULE model_numerix -- model parameters stored in MODULE multiparam
! ---------------------------------------------------------------------------------------
USE, INTRINSIC :: iso_fortran_env, ONLY: iostat_end
USE nrtype, ONLY: I4B, LGT, WP                        ! variable types, etc.
USE fuse_fileManager,only:SETNGS_PATH,MOD_NUMERIX     ! defines data directory
USE model_numerix,only:SOLUTION_METHOD,&              ! defines numerix decisions
  TEMPORAL_ERROR_CONTROL,INITIAL_NEWTON,JAC_RECOMPUTE,CHECK_OVERSHOOT,SMALL_ENDSTEP,&
  ERR_TRUNC_ABS,ERR_TRUNC_REL,ERR_ITER_FUNC,ERR_ITER_DX,THRESH_FRZE,FRACSTATE_MIN,&
  SAFETY,RMIN,RMAX,NITER_TOTAL,MIN_TSTEP,MAX_TSTEP
IMPLICIT NONE
! dummies
integer(I4B),intent(out)               :: err
character(*),intent(out)               :: message
character(*),intent(out)               :: physics_mode
! locals
integer                                :: iunit       ! file unit
integer                                :: ios         ! I/O error code
integer                                :: i, icomment
character(len=1024)                    :: mode_line
logical                                :: mode_read
character(len=256)                     :: iomsg       ! I/O error message
integer(i4b),parameter::lenPath=1024 !DK/2008/10/21: allows longer file paths
CHARACTER(LEN=lenPath)                 :: CFILE       ! name of constraints file
LOGICAL(LGT)                           :: LEXIST      ! .TRUE. if file exists
! ---------------------------------------------------------------------------------------
! read in control file
err=0; message="GETNUMERIX/ok"
physics_mode = "original"             ! Compatibility with existing 18-record files
CFILE = TRIM(SETNGS_PATH)//TRIM(MOD_NUMERIX)      ! control file info shared in MODULE ddirectory
INQUIRE(FILE=CFILE,EXIST=LEXIST)  ! check that control file exists
IF (.NOT.LEXIST) THEN
 message="f-GETNUMERIX/model numerix file '"//trim(CFILE)//"' does not exist"
 err=100; return
ELSE
  PRINT *, 'Reading numeric decisions from', trim(CFILE)
ENDIF

! open model numerix file
open( &
    newunit = iunit, &
    file    = cfile, &
    status  = 'old', &
    action  = 'read', &
    iostat  = ios, &
    iomsg   = iomsg )

! check errors
if (ios /= 0) then
    err = 100
    message = 'f-GETNUMERIX: ' // trim(iomsg)
    return
end if

! read numerix decisions
READ(IUNIT,*) SOLUTION_METHOD         ! Method used to solve state equations (explicit vs implicit)
READ(IUNIT,*) TEMPORAL_ERROR_CONTROL  ! Method used for temporal error control (adaptive time steps)
READ(IUNIT,*) INITIAL_NEWTON          ! Method used to estimate the initial conditions for the Newton scheme
READ(IUNIT,*) JAC_RECOMPUTE           ! Jacobian re-evaluation strategy
READ(IUNIT,*) CHECK_OVERSHOOT         ! Method used to trap/fix errors in Newton
READ(IUNIT,*) SMALL_ENDSTEP           ! Method used to process the small time interval at the end of a time step
READ(IUNIT,*) ERR_TRUNC_ABS           ! Absolute temporal truncation error tolerance
READ(IUNIT,*) ERR_TRUNC_REL           ! Relative temporal truncation error tolerance
READ(IUNIT,*) ERR_ITER_FUNC           ! Iteration convergence tolerance for function values
READ(IUNIT,*) ERR_ITER_DX             ! Iteration convergence tolerance for dx
READ(IUNIT,*) THRESH_FRZE             ! Threshold for freezing the Jacobian
READ(IUNIT,*) FRACSTATE_MIN           ! Fractional minimum value of state (used so that derivatives are non-zero)
READ(IUNIT,*) SAFETY                  ! Safety factor in step-size equation
READ(IUNIT,*) RMIN                    ! Minimum step size multiplier
READ(IUNIT,*) RMAX                    ! Maximum step size multiplier
READ(IUNIT,*) NITER_TOTAL             ! Total number of iterations used in the implicit scheme
READ(IUNIT,*) MIN_TSTEP               ! Minimum time step length (minutes)
READ(IUNIT,*) MAX_TSTEP               ! Maximum time step length (minutes)
! Optional final decision: 0 = original, 1 = differentiable.
! Read records explicitly so malformed values, null list-directed input,
! or duplicate selectors cannot silently select the default.
mode_read = .false.
do
  read(iunit,'(A)',iostat=ios,iomsg=iomsg) mode_line
  if (ios == iostat_end) exit
  if (ios /= 0) then
    err=100; message="GETNUMERIX/reading physics mode: "//trim(iomsg)
    close(iunit); return
  endif
  icomment = index(mode_line, '!')
  if (icomment > 0) mode_line(icomment:) = ' '
  do i=1,len_trim(mode_line)
    if (mode_line(i:i) == achar(9)) mode_line(i:i) = ' '
  enddo
  mode_line = adjustl(mode_line)
  if (len_trim(mode_line) == 0) cycle
  if (mode_read) then
    err=100; message="GETNUMERIX/duplicate or unexpected record after physics mode"
    close(iunit); return
  endif
  select case (trim(mode_line))
  case ("0")
    physics_mode = "original"
  case ("1")
    physics_mode = "differentiable"
  case default
    err=100; message="GETNUMERIX/invalid physics mode; expected 0 (original) or 1 (differentiable)"
    close(iunit); return
  end select
  mode_read = .true.
enddo
CLOSE(IUNIT)
MIN_TSTEP = MIN_TSTEP/(24._WP*60._WP)  ! Convert from minutes to days
MAX_TSTEP = MAX_TSTEP/(24._WP*60._WP)  ! Convert from minutes to days
END SUBROUTINE GETNUMERIX

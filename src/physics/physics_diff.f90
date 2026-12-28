module physics_diff_module

  use nrtype
  use info_types, only: differentiable_solver_config
  use domain_types, only: domain_data
  use work_types,   only: fuse_work

  implicit none

  private
  public :: physics_diff

contains

  subroutine physics_diff(work, solver, dt_full,            &
                          sub_idx, iSpat1, iSpat2,  &
                          ierr, message)

#ifdef FUSE_HAS_CVODES
  use cvodes_soil_module, only: solve_cvodes_trial
#endif
  use implicit_solve_module, only: solve_implicit_trial, solve_refined_trial
  use soil_integration_module, only: soil_result, soil_failed, soil_recovered, &
                                     commit_soil_result, publish_soil_diagnostics
  use str_2_xtry_module, only: STR_2_XTRY
  use update_swe_diff_module,  only: update_swe_diff

  ! model options
  use model_defn,   only: SMODL, NSTATE
  use model_defnames

  implicit none

  type(fuse_work)       , intent(inout) :: work           ! work structures that depend on npar/nState
  type(differentiable_solver_config), intent(in) :: solver
  real(wp)              , intent(in)    :: dt_full        ! time step length
  integer(i4b)          , intent(in)    :: sub_idx, iSpat1, iSpat2
  
  integer(i4b)          , intent(out)   :: ierr
  character(len=*)      , intent(out)   :: message

  ! locals
  type(soil_result) :: result

  ierr = 0
  message = "physics_diff/"

  ! -------------------------
  ! snow module
  ! -------------------------
  select case(SMODL%iSNOWM)

    case (iopt_temp_index)
      call UPDATE_SWE_DIFF(work, dt_full)

    case (iopt_no_snowmod)
      ! QRAINERROR uses legacy globals, not the active differentiable work.
      ! The current differentiable allowlist supports multiplicative error only.
      select case(SMODL%iRFERR)
        case (iopt_multiplc_e)
          work%step%flux%eff_ppt = work%step%force%ppt * work%par%param_adjust%RFERR_MLT
        case default
          message=trim(message)//'unsupported rainfall error model in differentiable no-snow physics'
          ierr=10; return
      end select

    case default
      message=trim(message)//'unknown SMODL%iSNOWM option'
      ierr=10; return

  end select 

  ! -------------------------
  ! interception
  ! -------------------------
  
  if (SMODL%iINTRC /= iopt_no_intrcep) then
    message = 'interception not yet implemented for differentiable mode'
    ierr = 1; return
  endif

  ! -------------------------
  ! soil physics
  ! -------------------------
  
  if (size(work%num%x1)/=NSTATE.or.size(work%num%x0)/=NSTATE) then
    result%stats%nonconverged=1
    result%message='invalid state dimension'
  else if (solver%backend=='cvodes') then
#ifdef FUSE_HAS_CVODES
    call solve_cvodes_trial(work,solver,dt_full,result)
#else
    result%message='cvodes requires FUSE_SUNDIALS=ON'
#endif
  else if (solver%backend/='implicit_euler') then
    result%message='unknown soil solver'
  else if (solver%euler_substeps/=1) then
    call solve_refined_trial(work,solver,dt_full,work%num%x0,result)
  else
    call solve_implicit_trial(work,solver,dt_full,work%num%x0,result)
  endif
  call publish_soil_diagnostics(result%stats)
  if (result%status==soil_failed) then
    ierr=1
    message=trim(message)//trim(result%message)
    return
  endif
  if (result%status==soil_recovered) then
    print *, 'WARNING: '//trim(result%message)//'; conservative fallback. Clamp = ',result%stats%clamped, &
             ' iterations = ',result%stats%max_iterations,' best residual merit = ',result%stats%best_merit
  endif
  call commit_soil_result(work,result)
  call STR_2_XTRY(result%state1,work%num%x1)

  end subroutine physics_diff

end module physics_diff_module

module put_output_module

  use nrtype
  use info_types, only: fuse_info                           ! info structure (includes "everything")
  use work_types, only: fuse_work                           ! structures that depend on nState/nPar
  use domain_types, only: domain_data                       ! domain data
  use iso_fortran_env, only: real32

  use netcdf, only: &
      nf90_inq_varid, nf90_put_var

  use handle_err_module, only: handle_err

  use fuse_globaldata,   only: VAR_OBS, VAR_BAND, VAR_BASIN, VAR_REACH

  implicit none

  private
  public :: put_output

contains

  subroutine put_output(info, work, domain, ncid_out, istart_sim, istart_in, numtim)

  ! -------------------------------------------------------------------------------------
  ! Creator:
  ! --------
  ! Nans Addor, based on Martyn Clark's 2007 PUT_OUTPUT
  ! Modified by Martyn Clark to use the elevation band dimension and add parameter derivatives, 12/2025
  ! Modified by Martyn Clark to use output buffers in the domain structure
  ! -------------------------------------------------------------------------------------
  ! Purpose:
  ! --------
  !   Write a 3D (or 4D) data structure to the NetCDF output file (chunk write)
  ! -------------------------------------------------------------------------------------

  ! subroutines
  use varextract_module, only: varextract_3d

  ! metadata / config
  use metaoutput,    only: noutvar, vname, vtype
  use multiparam,    only: numpar
  use multibands,    only: n_bands
  use multiforce,    only: time_steps, nspat1, nspat2

  ! global
  USE fuse_globaldata,   only: do_mizuRoute, NA_VALUE_SP
  use model_defn,        only: SMODL
  use model_defnames,    only: iopt_temp_index

  implicit none

  ! input
  type(fuse_info)   , intent(in)    :: info           ! info structures that include "everything"
  type(fuse_work)   , intent(inout) :: work           ! work structures that depend on npar/nState
  type(domain_data) , intent(inout) :: domain         ! domain structures that hold 3-d data

  integer(i4b),      intent(in)     :: ncid_out     ! owned by fuse_evaluate
  integer(i4b),      intent(in)     :: istart_sim
  integer(i4b),      intent(in)     :: istart_in
  integer(i4b),      intent(in)     :: numtim

  ! locals
  integer(i4b) :: ierr
  integer(i4b) :: iOut
  integer(i4b) :: ivar
  integer(i4b) :: ivar_id
  integer(i4b) :: varid_time, varid_bnds

  integer(i4b), dimension(2) :: start2_obs,   count2_obs
  integer(i4b), dimension(3) :: start3_reach, count3_reach
  integer(i4b), dimension(3) :: start3_basin, count3_basin
  integer(i4b), dimension(4) :: start4_band,  count4_band
  integer(i4b), dimension(4) :: start4_param, count4_param

  real(real32), dimension(nspat1, nspat2, numtim)              :: avar_3d
  real(real32), dimension(nspat1, nspat2, n_bands, numtim)     :: avar_4d_band
  real(real32), dimension(nspat1, nspat2, numpar,  numtim)     :: avar_4d_param

  real(real32), dimension(info%space%n_seg, numtim)            :: avar_2d_reach

  real(wp), dimension(numtim)   :: time_steps_sub
  real(wp), dimension(2,numtim) :: time_bounds_sub

  integer(i4b)  :: iRoute, iBand, iTime

  character(len=32) :: subname
  subname="put_output.f90/"

  ! early return: no time-series output requested
  if ( .not. info%config%write_timeseries ) return

  ! -----------------------------------------------------------------------------

  ! dimension lists (Fortran nf90 uses 1-based indices)
  
  start2_obs   = (/              1, istart_sim/)
  count2_obs   = (/info%space%nobs, numtim/)

  start3_basin = (/1, 1, istart_sim/)
  count3_basin = (/nspat1, nspat2, numtim/)

  start4_band  = (/1, 1, 1, istart_sim/)
  count4_band  = (/nspat1, nspat2, n_bands, numtim/)

  start4_param = (/1, 1, 1, istart_sim/)
  count4_param = (/nspat1, nspat2, numpar,  numtim/)

  ! The evaluation supplies an open handle for this trajectory.
  ! loop through desired output variables
  ! NOTE: Does not execute loop if nOutput=0
  do iOut = 1, info%config%nOutput

    ! find index of the variable name
    ivar = findloc(VNAME, info%config%outvar_names(iOut), dim=1)
    if (ivar == 0) cycle ! allow some names not in the metadata structure

    ! get var id
    ierr = nf90_inq_varid(ncid_out, trim(vname(ivar)), ivar_id)
    call handle_err(ierr, trim(subname)//":nf90_inq_varid:"//trim(vname(ivar)))

    select case ( vtype(ivar) )

      case (VAR_BASIN)

        ! 3-d variable -- extract from the output buffers in the domain structure
        call varextract_3d(domain, vname(ivar), nspat1, nspat2, numtim, avar_3d)

        ierr = nf90_put_var(ncid_out, ivar_id, avar_3d, start=start3_basin, count=count3_basin)
        call handle_err(ierr, trim(subname)//":nf90_put_var(3d):"//trim(vname(ivar)))

      case (VAR_REACH)

        if ( .not. do_mizuRoute )  &
        stop trim(subname)//": output variable "//trim(VNAME(ivar))//" requires mizuRoute"

        ! 2-d stream network variable (stored in domain%river_network)
        do iRoute = 1, size(domain%river_network%method)

          start3_reach = (/iRoute,                1, istart_sim/)
          count3_reach = (/     1, info%space%n_seg, numtim/)

          select case (trim(vname(ivar)))
            case ('q_reach'); avar_2d_reach = domain%river_network%method(iRoute)%streamflow(:,1:numtim)
            case default;     stop trim(subname)//":unknown reach var:"//trim(vname(ivar))
          end select

          ierr = nf90_put_var(ncid_out, ivar_id, avar_2d_reach, start=start3_reach, count=count3_reach)
          call handle_err(ierr, trim(subname)//":nf90_put_var(2d):"//trim(vname(ivar)))

        end do  ! loop through routing methods

      case (VAR_BAND)

        ! Band states and interval fluxes are saved together at sub_idx+1.
        select case (trim(vname(ivar)))
        case ('swe_z', 'snwacml_z', 'snwmelt_z')
          if (SMODL%iSNOWM == iopt_temp_index) then
            select case (trim(vname(ivar)))
            case ('swe_z');     avar_4d_band = domain%bands_var(:,:,:,2:numtim+1)%swe
            case ('snwacml_z'); avar_4d_band = domain%bands_var(:,:,:,2:numtim+1)%snowaccmltn
            case ('snwmelt_z'); avar_4d_band = domain%bands_var(:,:,:,2:numtim+1)%snowmelt
            end select
          else
            ! The inactive snow scheme does not initialize the band buffer.
            ! Report zero on active cells and fill outside the domain, rather
            ! than reading undefined memory. This changes output only.
            avar_4d_band = 0._real32
            do iTime = 1, numtim
              do iBand = 1, n_bands
                where (domain%elev_mask)
                  avar_4d_band(:,:,iBand,iTime) = real(NA_VALUE_SP, kind=real32)
                end where
              end do
            end do
          end if
        case default
          stop trim(subname)//":unknown band var:"//trim(vname(ivar))
        end select

        ierr = nf90_put_var(ncid_out, ivar_id, avar_4d_band, start=start4_band, count=count4_band)
        call handle_err(ierr, trim(subname)//":nf90_put_var(4d band):"//trim(vname(ivar)))

      case (VAR_OBS)

        ierr = nf90_put_var(ncid_out, ivar_id, work%obs%q(:,1:numtim), start=start2_obs, count=count2_obs)
        call handle_err(ierr, trim(subname)//":nf90_put_var(2d):"//trim(vname(ivar)))

      case default
        stop 'PUT_OUTPUT/Unable to identify variable type'

    end select

    ! future: param-derivative writes would go here using count4_param/start4_param
    ! e.g. name = trim(vname(ivar))//'__dFlux_dParam'

  end do

  ! write time
  time_steps_sub  = info%time%time_steps(istart_in:istart_in+numtim-1)
  time_bounds_sub = info%time%time_bounds(:,istart_in:istart_in+numtim-1)

  ierr = nf90_inq_varid(ncid_out, 'time', varid_time)
  call handle_err(ierr, trim(subname)//":nf90_inq_varid:time")

  ierr = nf90_put_var(ncid_out, varid_time, time_steps_sub, start=(/istart_sim/), count=(/numtim/))
  call handle_err(ierr, trim(subname)//":nf90_put_var:time")

  ierr = nf90_inq_varid(ncid_out, 'time_bnds', varid_bnds)
  call handle_err(ierr, trim(subname)//":nf90_inq_varid:time_bnds")

  ierr = nf90_put_var(ncid_out, varid_bnds, time_bounds_sub, start=(/1, istart_sim/), count=(/2, numtim/))
  call handle_err(ierr, trim(subname)//":nf90_put_var:time_bnds")

  end subroutine put_output

end module put_output_module

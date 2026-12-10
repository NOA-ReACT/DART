! DART software - Copyright UCAR. This open source software is provided
! by UCAR, "as is", without charge, subject to all terms of use at
! http://www.image.ucar.edu/DAReS/DART/DART_download
!

! Atmospheric lidar profile observations of GOCART aerosol (dust and sea salt), at 355, 532
! and 1064 nm:
!
!   LIDAR_EXTINCTION_*        particle extinction coefficient [1/m]
!   LIDAR_BACKSCATTER_*       particle backscatter coefficient [1/(m sr)]
!   LIDAR_BACKSCATTER_CO_*    its co-polar component [1/(m sr)]
!   LIDAR_BACKSCATTER_CROSS_* its cross-polar component [1/(m sr)]
!   LIDAR_DEPOL_RATIO_*       particle linear depolarization ratio, cross / co [1]
!   LIDAR_RATIO_*             particle lidar ratio, extinction / backscatter [sr]
!
! All of them are particle quantities (nothing molecular, no attenuation), as retrieved by
! e.g. EarthCARE ATLID (A-EBD). The extinction and the three backscatter types are linear in
! the aerosol mixing ratios; the two ratios are not, and are meant for evaluation rather
! than assimilation. The backscatter, depolarization and lidar ratio types need the bsc_eff and
! depol_ratio columns of the optical properties table (see gocart_optics_mod).

! BEGIN DART PREPROCESS TYPE DEFINITIONS
! LIDAR_EXTINCTION_355nm,          QTY_ATM_LIDAR_EXTINCTION
! LIDAR_EXTINCTION_532nm,          QTY_ATM_LIDAR_EXTINCTION
! LIDAR_EXTINCTION_1064nm,         QTY_ATM_LIDAR_EXTINCTION
! LIDAR_BACKSCATTER_355nm,         QTY_ATM_LIDAR_BACKSCATTER
! LIDAR_BACKSCATTER_532nm,         QTY_ATM_LIDAR_BACKSCATTER
! LIDAR_BACKSCATTER_1064nm,        QTY_ATM_LIDAR_BACKSCATTER
! LIDAR_BACKSCATTER_CO_355nm,      QTY_ATM_LIDAR_BACKSCATTER_CO
! LIDAR_BACKSCATTER_CO_532nm,      QTY_ATM_LIDAR_BACKSCATTER_CO
! LIDAR_BACKSCATTER_CO_1064nm,     QTY_ATM_LIDAR_BACKSCATTER_CO
! LIDAR_BACKSCATTER_CROSS_355nm,   QTY_ATM_LIDAR_BACKSCATTER_CROSS
! LIDAR_BACKSCATTER_CROSS_532nm,   QTY_ATM_LIDAR_BACKSCATTER_CROSS
! LIDAR_BACKSCATTER_CROSS_1064nm,  QTY_ATM_LIDAR_BACKSCATTER_CROSS
! LIDAR_DEPOL_RATIO_355nm,         QTY_ATM_LIDAR_DEPOL_RATIO
! LIDAR_DEPOL_RATIO_532nm,         QTY_ATM_LIDAR_DEPOL_RATIO
! LIDAR_DEPOL_RATIO_1064nm,        QTY_ATM_LIDAR_DEPOL_RATIO
! LIDAR_RATIO_355nm,              QTY_ATM_LIDAR_RATIO
! LIDAR_RATIO_532nm,              QTY_ATM_LIDAR_RATIO
! LIDAR_RATIO_1064nm,             QTY_ATM_LIDAR_RATIO
! END DART PREPROCESS TYPE DEFINITIONS

! BEGIN DART PREPROCESS USE OF SPECIAL OBS_DEF MODULE
!   use obs_def_atm_lidar_mod, only : get_extinction, get_backscatter, get_depol_ratio, &
!                                     get_lidar_ratio, &
!                                     LIDAR_BSC_TOTAL, LIDAR_BSC_CO, LIDAR_BSC_CROSS
! END DART PREPROCESS USE OF SPECIAL OBS_DEF MODULE


! BEGIN DART PREPROCESS GET_EXPECTED_OBS_FROM_DEF
!      case(LIDAR_EXTINCTION_355nm)
!         call get_extinction(355, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_EXTINCTION_532nm)
!         call get_extinction(532, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_EXTINCTION_1064nm)
!         call get_extinction(1064, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_BACKSCATTER_355nm)
!         call get_backscatter(355, LIDAR_BSC_TOTAL, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_BACKSCATTER_532nm)
!         call get_backscatter(532, LIDAR_BSC_TOTAL, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_BACKSCATTER_1064nm)
!         call get_backscatter(1064, LIDAR_BSC_TOTAL, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_BACKSCATTER_CO_355nm)
!         call get_backscatter(355, LIDAR_BSC_CO, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_BACKSCATTER_CO_532nm)
!         call get_backscatter(532, LIDAR_BSC_CO, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_BACKSCATTER_CO_1064nm)
!         call get_backscatter(1064, LIDAR_BSC_CO, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_BACKSCATTER_CROSS_355nm)
!         call get_backscatter(355, LIDAR_BSC_CROSS, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_BACKSCATTER_CROSS_532nm)
!         call get_backscatter(532, LIDAR_BSC_CROSS, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_BACKSCATTER_CROSS_1064nm)
!         call get_backscatter(1064, LIDAR_BSC_CROSS, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_DEPOL_RATIO_355nm)
!         call get_depol_ratio(355, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_DEPOL_RATIO_532nm)
!         call get_depol_ratio(532, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_DEPOL_RATIO_1064nm)
!         call get_depol_ratio(1064, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_RATIO_355nm)
!         call get_lidar_ratio(355, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_RATIO_532nm)
!         call get_lidar_ratio(532, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(LIDAR_RATIO_1064nm)
!         call get_lidar_ratio(1064, state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
! END DART PREPROCESS GET_EXPECTED_OBS_FROM_DEF

! BEGIN DART PREPROCESS READ_OBS_DEF
!   case(LIDAR_EXTINCTION_355nm)
!      continue
!   case(LIDAR_EXTINCTION_532nm)
!      continue
!   case(LIDAR_EXTINCTION_1064nm)
!      continue
!   case(LIDAR_BACKSCATTER_355nm)
!      continue
!   case(LIDAR_BACKSCATTER_532nm)
!      continue
!   case(LIDAR_BACKSCATTER_1064nm)
!      continue
!   case(LIDAR_BACKSCATTER_CO_355nm)
!      continue
!   case(LIDAR_BACKSCATTER_CO_532nm)
!      continue
!   case(LIDAR_BACKSCATTER_CO_1064nm)
!      continue
!   case(LIDAR_BACKSCATTER_CROSS_355nm)
!      continue
!   case(LIDAR_BACKSCATTER_CROSS_532nm)
!      continue
!   case(LIDAR_BACKSCATTER_CROSS_1064nm)
!      continue
!   case(LIDAR_DEPOL_RATIO_355nm)
!      continue
!   case(LIDAR_DEPOL_RATIO_532nm)
!      continue
!   case(LIDAR_DEPOL_RATIO_1064nm)
!      continue
!   case(LIDAR_RATIO_355nm)
!      continue
!   case(LIDAR_RATIO_532nm)
!      continue
!   case(LIDAR_RATIO_1064nm)
!      continue
! END DART PREPROCESS READ_OBS_DEF


! BEGIN DART PREPROCESS WRITE_OBS_DEF
!   case(LIDAR_EXTINCTION_355nm)
!      continue
!   case(LIDAR_EXTINCTION_532nm)
!      continue
!   case(LIDAR_EXTINCTION_1064nm)
!      continue
!   case(LIDAR_BACKSCATTER_355nm)
!      continue
!   case(LIDAR_BACKSCATTER_532nm)
!      continue
!   case(LIDAR_BACKSCATTER_1064nm)
!      continue
!   case(LIDAR_BACKSCATTER_CO_355nm)
!      continue
!   case(LIDAR_BACKSCATTER_CO_532nm)
!      continue
!   case(LIDAR_BACKSCATTER_CO_1064nm)
!      continue
!   case(LIDAR_BACKSCATTER_CROSS_355nm)
!      continue
!   case(LIDAR_BACKSCATTER_CROSS_532nm)
!      continue
!   case(LIDAR_BACKSCATTER_CROSS_1064nm)
!      continue
!   case(LIDAR_DEPOL_RATIO_355nm)
!      continue
!   case(LIDAR_DEPOL_RATIO_532nm)
!      continue
!   case(LIDAR_DEPOL_RATIO_1064nm)
!      continue
!   case(LIDAR_RATIO_355nm)
!      continue
!   case(LIDAR_RATIO_532nm)
!      continue
!   case(LIDAR_RATIO_1064nm)
!      continue
! END DART PREPROCESS WRITE_OBS_DEF


! BEGIN DART PREPROCESS INTERACTIVE_OBS_DEF
!   case(LIDAR_EXTINCTION_355nm)
!      continue
!   case(LIDAR_EXTINCTION_532nm)
!      continue
!   case(LIDAR_EXTINCTION_1064nm)
!      continue
!   case(LIDAR_BACKSCATTER_355nm)
!      continue
!   case(LIDAR_BACKSCATTER_532nm)
!      continue
!   case(LIDAR_BACKSCATTER_1064nm)
!      continue
!   case(LIDAR_BACKSCATTER_CO_355nm)
!      continue
!   case(LIDAR_BACKSCATTER_CO_532nm)
!      continue
!   case(LIDAR_BACKSCATTER_CO_1064nm)
!      continue
!   case(LIDAR_BACKSCATTER_CROSS_355nm)
!      continue
!   case(LIDAR_BACKSCATTER_CROSS_532nm)
!      continue
!   case(LIDAR_BACKSCATTER_CROSS_1064nm)
!      continue
!   case(LIDAR_DEPOL_RATIO_355nm)
!      continue
!   case(LIDAR_DEPOL_RATIO_532nm)
!      continue
!   case(LIDAR_DEPOL_RATIO_1064nm)
!      continue
!   case(LIDAR_RATIO_355nm)
!      continue
!   case(LIDAR_RATIO_532nm)
!      continue
!   case(LIDAR_RATIO_1064nm)
!      continue
! END DART PREPROCESS INTERACTIVE_OBS_DEF


! BEGIN DART PREPROCESS MODULE CODE
module obs_def_atm_lidar_mod

  use types_mod, only : r8, MISSING_R8
  use    utilities_mod, only : register_module, error_handler, E_ERR, E_MSG
  use     location_mod, only : location_type
  use     obs_kind_mod, only : QTY_DENSITY
  use  assim_model_mod, only : interpolate
  use obs_def_utilities_mod, only : track_status
  use ensemble_manager_mod,  only : ensemble_type
  use gocart_optics_mod, only : gocart_optics_init, N_GOCART_BINS, GOCART_BIN_QTYS, &
    bin_optics_type, get_bin_optics, bin_ext_eff, bin_bsc_eff, bin_depol_ratio, &
    optics_are_hygroscopic, get_expected_growth_factor

  implicit none
  private

  public :: get_extinction, get_backscatter, get_depol_ratio, get_lidar_ratio, &
    LIDAR_BSC_TOTAL, LIDAR_BSC_CO, LIDAR_BSC_CROSS

  ! Which part of the particle backscatter get_backscatter() returns
  integer, parameter :: LIDAR_BSC_TOTAL = 0
  integer, parameter :: LIDAR_BSC_CO    = 1
  integer, parameter :: LIDAR_BSC_CROSS = 2

  ! Below this total particle backscatter [1/(m sr)] the depolarization ratio and the lidar
  ! ratio are ratios of two numbers close to zero and the forward operator fails instead.
  ! Same threshold as the offline comparison in wrf-ensembly (operators/lidar_depol.py).
  real(r8), parameter :: MIN_BACKSCATTER_FOR_RATIO = 1.0e-9_r8

! version controlled file description for error handling, do not edit
  character(len=256), parameter :: source   = "$URL$"
  character(len=32 ), parameter :: revision = "$Revision$"
  character(len=128), parameter :: revdate  = "$Date$"

  logical, save :: module_initialized = .false.

contains

  ! Reads the optical properties table shared with the GOCART AOD operator
  subroutine initialize_module()
    if (module_initialized) return
    module_initialized = .true.

    call register_module(source, revision, revdate)
    call gocart_optics_init()
  end subroutine initialize_module

  ! Computes the particle extinction [1/m] and, with want_backscatter, the particle
  ! backscatter [1/(m sr)] and its cross-polar component from the aerosol mixing ratios.
  ! Mirrors compute_extinction_profiles() of the offline python operator: every bin
  ! contributes its concentration times the table's efficiency at the ambient growth factor,
  ! and d / (1 + d) of its backscatter is cross-polar, d being the bin's particle linear
  ! depolarization ratio. Without want_backscatter the two backscatter arrays stay at zero
  ! and the table does not need the backscatter columns.
  subroutine get_lidar_profiles(wavelength, want_backscatter, state_handle, ens_size, location, &
      extinction, backscatter, cross, istatus)
    integer, intent(in) :: wavelength
    logical, intent(in) :: want_backscatter
    type(ensemble_type), intent(in) :: state_handle
    integer, intent(in) :: ens_size
    type(location_type), intent(in) :: location
    real(r8), intent(out) :: extinction(ens_size), backscatter(ens_size), cross(ens_size)
    integer, intent(out) :: istatus(ens_size)

    ! Optical properties of the current aerosol bin
    type(bin_optics_type) :: props

    integer :: bin

    ! Storage for model state variables
    real(r8), dimension(ens_size) :: rho, growth_factor, concentration, efficiency, depol, bsc

    ! Error handling
    integer :: this_istatus(ens_size)
    logical :: return_now

    call initialize_module()

    ! istatus is intent(out) and is first read inside track_status (`where istatus == 0`),
    ! so it MUST be zeroed here I think.
    istatus(:) = 0
    extinction(:) = 0.0_r8
    backscatter(:) = 0.0_r8
    cross(:) = 0.0_r8
    growth_factor(:) = 1.0_r8

    ! Grab airdensity from state
    call interpolate(state_handle, ens_size, location, QTY_DENSITY, rho, this_istatus)
    call track_status(ens_size, this_istatus, extinction, istatus, return_now)
    if (return_now) return

    ! Get the hygroscopic growth of the particles, but only if the optical properties are
    ! resolved over it. A table without a growth factor axis keeps the old, dry behaviour.
    if (optics_are_hygroscopic()) then
      call get_expected_growth_factor(state_handle, ens_size, location, growth_factor, this_istatus)
      call track_status(ens_size, this_istatus, extinction, istatus, return_now)
      if (return_now) return
    endif

    ! For each size bin, get mixing ratio, compute concentration and then the optics
    do bin = 1, N_GOCART_BINS
      call get_bin_optics(wavelength, GOCART_BIN_QTYS(bin), props)

      call interpolate(state_handle, ens_size, location, GOCART_BIN_QTYS(bin), &
        concentration, this_istatus)
      call track_status(ens_size, this_istatus, extinction, istatus, return_now)
      if (return_now) return

      ! Multiply w/ density to get concentration
      concentration = concentration * rho * 1.0e-9_r8  ! Convert from ug/m^3 to kg/m^3

      call bin_ext_eff(props, growth_factor, efficiency)
      extinction = extinction + max(concentration * efficiency, 0.0_r8)  ! 1/m, never negative

      if (want_backscatter) then
        call bin_bsc_eff(props, growth_factor, efficiency)
        call bin_depol_ratio(props, growth_factor, depol)
        bsc = max(concentration * efficiency, 0.0_r8)  ! 1/(m sr), never negative

        backscatter = backscatter + bsc
        cross = cross + depol / (1.0_r8 + depol) * bsc
      endif
    end do
  end subroutine get_lidar_profiles

  ! Particle extinction coefficient [1/m]
  subroutine get_extinction(wavelength, state_handle, ens_size, location, key, extinction, istatus)
    integer, intent(in) :: wavelength
    type(ensemble_type), intent(in) :: state_handle
    integer, intent(in) :: ens_size
    type(location_type), intent(in) :: location
    integer, intent(in) :: key
    real(r8), intent(inout) :: extinction(ens_size)
    integer, intent(out) :: istatus(ens_size)

    real(r8), dimension(ens_size) :: backscatter, cross

    call get_lidar_profiles(wavelength, .false., state_handle, ens_size, location, &
      extinction, backscatter, cross, istatus)

    where (istatus /= 0) extinction = MISSING_R8
  end subroutine get_extinction

  ! Particle backscatter coefficient [1/(m sr)]: the total, or its co-polar or cross-polar
  ! component (LIDAR_BSC_TOTAL, LIDAR_BSC_CO, LIDAR_BSC_CROSS). The co-polar component is
  ! the remainder, so the two components add up to the total exactly.
  subroutine get_backscatter(wavelength, component, state_handle, ens_size, location, key, &
      expected, istatus)
    integer, intent(in) :: wavelength
    integer, intent(in) :: component
    type(ensemble_type), intent(in) :: state_handle
    integer, intent(in) :: ens_size
    type(location_type), intent(in) :: location
    integer, intent(in) :: key
    real(r8), intent(inout) :: expected(ens_size)
    integer, intent(out) :: istatus(ens_size)

    real(r8), dimension(ens_size) :: extinction, backscatter, cross
    character(len=128) :: msg

    call get_lidar_profiles(wavelength, .true., state_handle, ens_size, location, &
      extinction, backscatter, cross, istatus)

    select case (component)
     case (LIDAR_BSC_TOTAL)
      expected = backscatter
     case (LIDAR_BSC_CO)
      expected = backscatter - cross
     case (LIDAR_BSC_CROSS)
      expected = cross
     case default
      write(msg, *) 'Unknown backscatter component ', component
      call error_handler(E_ERR, 'get_backscatter', msg, source, revision, revdate)
    end select

    where (istatus /= 0) expected = MISSING_R8
  end subroutine get_backscatter

  ! Particle linear depolarization ratio of the aerosol mixture, the cross-polar over the
  ! co-polar particle backscatter. Fails (istatus 1) for members with next to no aerosol.
  subroutine get_depol_ratio(wavelength, state_handle, ens_size, location, key, depol_ratio, istatus)
    integer, intent(in) :: wavelength
    type(ensemble_type), intent(in) :: state_handle
    integer, intent(in) :: ens_size
    type(location_type), intent(in) :: location
    integer, intent(in) :: key
    real(r8), intent(inout) :: depol_ratio(ens_size)
    integer, intent(out) :: istatus(ens_size)

    real(r8), dimension(ens_size) :: extinction, backscatter, cross

    call get_lidar_profiles(wavelength, .true., state_handle, ens_size, location, &
      extinction, backscatter, cross, istatus)

    where (istatus == 0 .and. backscatter <= MIN_BACKSCATTER_FOR_RATIO) istatus = 1

    where (istatus == 0)
      depol_ratio = cross / (backscatter - cross)
    elsewhere
      depol_ratio = MISSING_R8
    end where
  end subroutine get_depol_ratio

  ! Particle lidar ratio [sr] of the aerosol mixture, the particle extinction over the
  ! particle backscatter. Fails (istatus 1) for members with next to no aerosol.
  subroutine get_lidar_ratio(wavelength, state_handle, ens_size, location, key, lidar_ratio, istatus)
    integer, intent(in) :: wavelength
    type(ensemble_type), intent(in) :: state_handle
    integer, intent(in) :: ens_size
    type(location_type), intent(in) :: location
    integer, intent(in) :: key
    real(r8), intent(inout) :: lidar_ratio(ens_size)
    integer, intent(out) :: istatus(ens_size)

    real(r8), dimension(ens_size) :: extinction, backscatter, cross

    call get_lidar_profiles(wavelength, .true., state_handle, ens_size, location, &
      extinction, backscatter, cross, istatus)

    where (istatus == 0 .and. backscatter <= MIN_BACKSCATTER_FOR_RATIO) istatus = 1

    where (istatus == 0)
      lidar_ratio = extinction / backscatter
    elsewhere
      lidar_ratio = MISSING_R8
    end where
  end subroutine get_lidar_ratio

end module obs_def_atm_lidar_mod
! END DART PREPROCESS MODULE CODE

! DART software - Copyright UCAR. This open source software is provided
! by UCAR, "as is", without charge, subject to all terms of use at
! http://www.image.ucar.edu/DAReS/DART/DART_download
!

!> Optical properties of the GOCART aerosol tracers of WRF-Chem.
!>
!> Shared by the GOCART AOD (obs_def_GOCART_AOD_mod) and the atmospheric lidar
!> (obs_def_atm_lidar_mod) forward operators. It mirrors the offline python operator
!> (`extinction-operator/extinction_operator.py`) so that the two produce the same numbers,
!> and it reads the same recipe and optical properties, exported for DART by that repository's
!> `export_dart.py` (`extinction_operator_export_dart`):
!>
!>   recipe.csv   which model tracers turn into optics and how: one row per (tracer, component)
!>
!>      tracer,quantity,group,species,fraction,mass_scale,growth
!>      SEAS_1,QTY_GC_SEAS_BIN1,SEAS,SEAS_1,1.0,1.0,kappa_1.1
!>      OC2,QTY_GC_OC2,OC,ifs_om,0.44,1.8,curve_1
!>      OC2,QTY_GC_OC2,OC,ifs_soa_biogenic,0.4,1.8,curve_2
!>
!>      `quantity` is the DART quantity of the model tracer, `group` the subtotal it belongs to
!>      (the GOCART_DOD, _SSOD, ... observation types select one), `species` its entry in
!>      optics.csv. The tracer's mixing ratio [ug/kg] times `mass_scale` is the dry particle
!>      mass, of which `fraction` is this component (several components of one tracer are an
!>      external mixture). `growth` names the component's growth law in growth.csv, blank for
!>      particles that do not take up water.
!>
!>   growth.csv   the growth laws g = r_wet / r_dry (RH): one row with `kappa` for
!>                kappa-Koehler growth, or one row per point of a tabulated curve (`rh`, `g`)
!>
!>      growth,kappa,rh,g
!>      kappa_1.1,1.1,,
!>      curve_1,,0.05,1.0
!>
!>   optics.csv   per dry mass optical properties, one row per (species, wavelength) for the
!>                species without a growth factor axis and one per (species, wavelength,
!>                growth factor) for the others
!>
!>      wavelength[nm],species,ext_eff[meter ** 2 / kilogram],growth_factor[1],fine_fraction[1],...
!>
!>      Only the first three columns are mandatory. `fine_fraction[1]` (the share of the
!>      extinction coming from particles below the size cutoff the table was built with) is
!>      needed for the fine/coarse mode AODs; `bsc_eff[meter ** 2 / kilogram / steradian]` and
!>      `depol_ratio[1]` (particle linear depolarization ratio) together for the lidar
!>      backscatter operators.
!>
!> A component with a growth law reads its optics at the ambient growth factor, one without
!> at g = 1, whatever the table holds (IFS black carbon has a growth factor axis but does not
!> grow).

module gocart_optics_mod

   use types_mod, only : r8, MISSING_R8, MISSING_I, &
      t_kelvin, es_alpha, es_beta, es_gamma
   use utilities_mod, only : register_module, error_handler, E_ERR, E_MSG, &
      find_namelist_in_file, check_namelist_read, NAMELIST_NOT_PRESENT, &
      do_nml_file, do_nml_term, nmlfileunit
   use read_csv_mod, only : csv_file_type, csv_open, csv_close, csv_get_nrows, &
      csv_get_field, csv_field_exists
   use sort_mod, only : index_sort
   use location_mod, only : location_type
   use obs_kind_mod, only : QTY_TEMPERATURE, QTY_PRESSURE, QTY_VAPOR_MIXING_RATIO, &
      get_index_for_quantity
   use assim_model_mod, only : interpolate
   use obs_def_utilities_mod, only : track_status
   use ensemble_manager_mod, only : ensemble_type

   implicit none
   private

   public :: gocart_optics_init, &
      get_num_tracers, get_tracer_qty, get_tracer_name, tracer_in_group, recipe_has_group, &
      get_tracer_optics, &
      optics_need_humidity, optics_have_fine_fraction, optics_have_backscatter, &
      get_expected_relative_humidity

   character(len=*), parameter :: source   = 'gocart_optics_mod.f90'
   character(len=*), parameter :: revision = ''
   character(len=*), parameter :: revdate  = ''

   ! Longest tracer, group, species or growth law name
   integer, parameter :: NAME_LEN = 64

   ! Column headers of optics.csv
   character(len=*), parameter :: WAVELENGTH_COLUMN    = 'wavelength[nm]'
   character(len=*), parameter :: SPECIES_COLUMN       = 'species'
   character(len=*), parameter :: EXT_EFF_COLUMN       = 'ext_eff[meter ** 2 / kilogram]'
   character(len=*), parameter :: FINE_FRACTION_COLUMN = 'fine_fraction[1]'
   character(len=*), parameter :: GROWTH_FACTOR_COLUMN = 'growth_factor[1]'
   character(len=*), parameter :: BSC_EFF_COLUMN       = 'bsc_eff[meter ** 2 / kilogram / steradian]'
   character(len=*), parameter :: DEPOL_COLUMN         = 'depol_ratio[1]'

   ! Ratio of the molar masses of water vapour and dry air. Spelled out rather than taken from
   ! `gas_constant / gas_constant_v` so that it matches the python operator digit for digit.
   real(r8), parameter :: EPSILON_WATER = 0.622_r8

   !> The optical properties of one species at one wavelength. Species without a growth factor
   !> axis have a single node; the others carry the table's axis, in ascending order.
   !> `fine_fraction` is only allocated when the table has the column, and so are `bsc_eff` and
   !> `depol_ratio` (which need both of their columns). nnodes = 0: not in the table.
   type :: species_optics_type
      integer :: nnodes = 0
      real(r8), allocatable :: growth_factor(:)  ! [1], ascending
      real(r8), allocatable :: ext_eff(:)        ! [meter ** 2 / kilogram], per dry mass
      real(r8), allocatable :: fine_fraction(:)  ! [1]
      real(r8), allocatable :: bsc_eff(:)        ! [meter ** 2 / kilogram / steradian], per dry mass
      real(r8), allocatable :: depol_ratio(:)    ! [1], cross-polar / co-polar backscatter
   end type species_optics_type

   !> A growth law: kappa-Koehler (kappa) or a tabulated curve (rh, g)
   type :: growth_law_type
      character(len=NAME_LEN) :: name = ''
      real(r8) :: kappa = MISSING_R8
      real(r8), allocatable :: rh(:)  ! [1], strictly increasing
      real(r8), allocatable :: g(:)   ! [1]
   end type growth_law_type

   !> One optical species of a tracer
   type :: component_type
      integer  :: species = 0     ! index into species_names
      real(r8) :: scale = 0.0_r8  ! mass_scale * fraction: tracer mixing ratio -> this species' dry mass
      integer  :: law = 0         ! index into laws, 0 for no growth
   end type component_type

   !> One model tracer of the recipe
   type :: tracer_type
      character(len=NAME_LEN) :: name  = ''
      character(len=NAME_LEN) :: group = ''
      integer :: qty = MISSING_I
      integer :: ncomponents = 0
      type(component_type), allocatable :: components(:)
   end type tracer_type

   type(tracer_type),     allocatable :: tracers(:)
   type(growth_law_type), allocatable :: laws(:)
   character(len=NAME_LEN), allocatable :: species_names(:)
   integer, allocatable :: wavelengths(:)
   ! (species, wavelength), indexed like species_names and wavelengths
   type(species_optics_type), allocatable :: optics(:, :)

   integer :: n_tracers = 0, n_laws = 0, n_species = 0, n_waves = 0

   logical :: module_initialized = .false.
   logical :: need_humidity      = .false.
   logical :: have_fine_fraction = .false.
   logical :: have_backscatter   = .false.
   logical :: warned_about_humidity = .false.

   character(len=512) :: string1, string2

   ! Namelist: the three files written by export_dart.py
   character(len=256) :: optical_properties_file = 'optics.csv'
   character(len=256) :: recipe_file             = 'recipe.csv'
   ! Not read when no component of the recipe grows with humidity
   character(len=256) :: growth_file             = 'growth.csv'
   ! CLEAR-SKY HUMIDITY CAP. RH is clamped to max_rh before the growth factor is computed.
   ! This is a representativeness correction, not particle physics: kappa-Koehler growth is
   ! right for a particle that sits at RH 0.99, but the RH here is the mean of a model grid
   ! cell (tens of km). A cell that humid is partly cloudy; inside the cloud the sea salt is
   ! activated into droplets, and passive AOD retrievals only see the cloud-free, drier part.
   ! Between RH 0.95 and 0.99 the extinction per dry mass almost triples, so the uncapped
   ! operator overstates clear-sky sea-salt AOD (natl24_ens30, Jul 2024: ~1.4x GRASP coarse
   ! AOD in dust-free scenes north of 30 N, gone with the cap at 0.95). 0.95 is a convention,
   ! not a fitted value; it was 0.99 (the ceiling of the growth factor axis of the shipped
   ! tables) until 2026-11. Applies to every growth law of the recipe. Must match MAX_RH of the
   ! offline python operator (extinction_operator.py), or H(x) and the postprocessed AOD
   ! disagree.
   real(r8) :: max_rh = 0.95_r8
   logical  :: debug  = .false.

   namelist /gocart_optics_nml/ optical_properties_file, recipe_file, growth_file, max_rh, debug

contains

!----------------------------------------------------------------------
!> Reads the namelist, the recipe, the growth laws and the optical properties. Safe to call
!> repeatedly.

subroutine gocart_optics_init()

integer :: iunit, io, itracer, icomp, iwave
type(component_type) :: comp

if (module_initialized) return
module_initialized = .true.

call register_module(source, revision, revdate)

call find_namelist_in_file('input.nml', 'gocart_optics_nml', iunit, optional_nml = .true.)
if (iunit /= NAMELIST_NOT_PRESENT) then
   read(iunit, nml = gocart_optics_nml, iostat = io)
   call check_namelist_read(iunit, io, 'gocart_optics_nml')
endif
if (do_nml_file()) write(nmlfileunit, nml = gocart_optics_nml)
if (do_nml_term()) write(     *     , nml = gocart_optics_nml)

if (max_rh <= 0.0_r8 .or. max_rh >= 1.0_r8) then
   write(string1, *) 'max_rh must be in (0, 1), got ', max_rh
   call error_handler(E_ERR, 'gocart_optics_init', string1, source, revision, revdate)
endif

call read_recipe()
call read_optical_properties()

! Humidity is only needed if something grows and its optics are resolved over growth
need_humidity = .false.
do itracer = 1, n_tracers
   do icomp = 1, tracers(itracer)%ncomponents
      comp = tracers(itracer)%components(icomp)
      if (comp%law == 0) cycle
      do iwave = 1, n_waves
         if (optics(comp%species, iwave)%nnodes > 1) need_humidity = .true.
      end do
   end do
end do

write(string1, '(A,I0,A,I0,A,I0,A)') 'Recipe of ', n_tracers, ' tracers, ', n_species, &
                                     ' optical species over ', n_waves, ' wavelengths'
write(string2, '(A,L1,A,L1,A,L1)') 'needs humidity = ', need_humidity, &
                                   ', fine/coarse split available = ', have_fine_fraction, &
                                   ', backscatter available = ', have_backscatter
call error_handler(E_MSG, 'gocart_optics_init', string1, source, revision, revdate, &
                   text2=string2)

end subroutine gocart_optics_init

!----------------------------------------------------------------------
!> Reads recipe.csv into `tracers`, and growth.csv into `laws` if any component grows.
!> The species of the recipe become `species_names`, in order of first appearance.

subroutine read_recipe()

character(len=*), parameter :: routine = 'read_recipe'

type(csv_file_type) :: cf
integer :: nrows, irow, itracer, icomp, ispecies, ilaw, i
character(len=NAME_LEN), allocatable :: row_tracer(:), row_qty(:), row_group(:), &
                                        row_species(:), row_growth(:)
real(r8), allocatable :: row_fraction(:), row_mass_scale(:)

call csv_open(recipe_file, cf, forced_delim = ',', context = routine)
nrows = csv_get_nrows(cf)
if (nrows <= 0) then
   write(string1, *) 'No tracers in ' // trim(recipe_file)
   call error_handler(E_ERR, routine, string1, source, revision, revdate)
endif

allocate(row_tracer(nrows), row_qty(nrows), row_group(nrows), row_species(nrows), &
         row_growth(nrows), row_fraction(nrows), row_mass_scale(nrows))
call csv_get_field(cf, 'tracer',     row_tracer,     context = routine)
call csv_get_field(cf, 'quantity',   row_qty,        context = routine)
call csv_get_field(cf, 'group',      row_group,      context = routine)
call csv_get_field(cf, 'species',    row_species,    context = routine)
call csv_get_field(cf, 'fraction',   row_fraction,   context = routine)
call csv_get_field(cf, 'mass_scale', row_mass_scale, context = routine)
call csv_get_field(cf, 'growth',     row_growth,     context = routine)
call csv_close(cf)

do irow = 1, nrows
   if (row_fraction(irow) == MISSING_R8 .or. row_mass_scale(irow) == MISSING_R8 .or. &
       len_trim(row_tracer(irow)) == 0 .or. len_trim(row_species(irow)) == 0 .or. &
       len_trim(row_group(irow)) == 0) then
      write(string1, *) 'Incomplete row ', irow, ' of ' // trim(recipe_file)
      call error_handler(E_ERR, routine, string1, source, revision, revdate)
   endif
end do

! The growth laws, if any component has one
n_laws = 0
if (any(len_trim(row_growth) > 0)) call read_growth_laws()

! Tracers: consecutive rows of the same tracer are its components
n_tracers = 0
do irow = 1, nrows
   if (irow > 1) then
      if (row_tracer(irow) == row_tracer(irow - 1)) cycle
   endif
   n_tracers = n_tracers + 1
end do
allocate(tracers(n_tracers), species_names(nrows))
n_species = 0

itracer = 0
do irow = 1, nrows
   if (irow == 1) then
      itracer = 1
   else if (row_tracer(irow) /= row_tracer(irow - 1)) then
      itracer = itracer + 1
   endif

   if (tracers(itracer)%ncomponents == 0) then
      if (any(tracers(1:itracer - 1)%name == row_tracer(irow))) then
         write(string1, *) 'The rows of tracer ' // trim(row_tracer(irow)) // ' in ' // &
                           trim(recipe_file) // ' are not consecutive'
         call error_handler(E_ERR, routine, string1, source, revision, revdate)
      endif
      tracers(itracer)%name  = row_tracer(irow)
      tracers(itracer)%group = row_group(irow)
      tracers(itracer)%qty   = get_index_for_quantity(trim(row_qty(irow)))
      if (tracers(itracer)%qty < 0) then
         write(string1, *) 'Unknown quantity ' // trim(row_qty(irow)) // ' of tracer ' // &
                           trim(row_tracer(irow)) // ' in ' // trim(recipe_file)
         write(string2, *) 'Is its quantity file in &preprocess_nml quantity_files?'
         call error_handler(E_ERR, routine, string1, source, revision, revdate, text2=string2)
      endif
      tracers(itracer)%ncomponents = count(row_tracer == row_tracer(irow))
      allocate(tracers(itracer)%components(tracers(itracer)%ncomponents))
      icomp = 0
   else if (row_group(irow) /= tracers(itracer)%group .or. &
            get_index_for_quantity(trim(row_qty(irow))) /= tracers(itracer)%qty) then
      write(string1, *) 'Tracer ' // trim(row_tracer(irow)) // ' has rows with different ' // &
                        'quantities or groups in ' // trim(recipe_file)
      call error_handler(E_ERR, routine, string1, source, revision, revdate)
   endif

   icomp = icomp + 1

   ! The species, registered on first use
   ispecies = 0
   do i = 1, n_species
      if (species_names(i) == row_species(irow)) ispecies = i
   end do
   if (ispecies == 0) then
      n_species = n_species + 1
      species_names(n_species) = row_species(irow)
      ispecies = n_species
   endif

   tracers(itracer)%components(icomp)%species = ispecies
   tracers(itracer)%components(icomp)%scale   = row_fraction(irow) * row_mass_scale(irow)
   tracers(itracer)%components(icomp)%law     = 0
   if (len_trim(row_growth(irow)) > 0) then
      do ilaw = 1, n_laws
         if (laws(ilaw)%name == row_growth(irow)) tracers(itracer)%components(icomp)%law = ilaw
      end do
      if (tracers(itracer)%components(icomp)%law == 0) then
         write(string1, *) 'Growth law ' // trim(row_growth(irow)) // ' of tracer ' // &
                           trim(row_tracer(irow)) // ' is not in ' // trim(growth_file)
         call error_handler(E_ERR, routine, string1, source, revision, revdate)
      endif
   endif
end do

deallocate(row_tracer, row_qty, row_group, row_species, row_growth, row_fraction, &
           row_mass_scale)

if (debug) then
   do itracer = 1, n_tracers
      do icomp = 1, tracers(itracer)%ncomponents
         write(*, *) 'tracer ', trim(tracers(itracer)%name), ' (', trim(tracers(itracer)%group), &
                     ', qty ', tracers(itracer)%qty, '): ', &
                     trim(species_names(tracers(itracer)%components(icomp)%species)), &
                     ' scale ', tracers(itracer)%components(icomp)%scale, &
                     ' growth law ', tracers(itracer)%components(icomp)%law
      end do
   end do
endif

end subroutine read_recipe

!----------------------------------------------------------------------
!> Reads growth.csv into `laws`, one per distinct name in order of first appearance

subroutine read_growth_laws()

character(len=*), parameter :: routine = 'read_growth_laws'

type(csv_file_type) :: cf
integer :: nrows, irow, ilaw, npoints
character(len=NAME_LEN), allocatable :: row_name(:)
real(r8), allocatable :: row_kappa(:), row_rh(:), row_g(:)
logical :: is_kappa

call csv_open(growth_file, cf, forced_delim = ',', context = routine)
nrows = csv_get_nrows(cf)
if (nrows <= 0) then
   write(string1, *) 'No growth laws in ' // trim(growth_file)
   call error_handler(E_ERR, routine, string1, source, revision, revdate)
endif

allocate(row_name(nrows), row_kappa(nrows), row_rh(nrows), row_g(nrows))
call csv_get_field(cf, 'growth', row_name,  context = routine)
call csv_get_field(cf, 'kappa',  row_kappa, context = routine)
call csv_get_field(cf, 'rh',     row_rh,    context = routine)
call csv_get_field(cf, 'g',      row_g,     context = routine)
call csv_close(cf)

allocate(laws(nrows))
n_laws = 0
ROWS: do irow = 1, nrows
   do ilaw = 1, n_laws
      if (laws(ilaw)%name == row_name(irow)) cycle ROWS
   end do
   n_laws = n_laws + 1
   laws(n_laws)%name = row_name(irow)

   npoints  = count(row_name == row_name(irow))
   is_kappa = row_kappa(irow) /= MISSING_R8
   if (is_kappa) then
      if (npoints /= 1 .or. row_kappa(irow) < 0.0_r8) then
         write(string1, *) 'Growth law ' // trim(row_name(irow)) // ' of ' // &
                           trim(growth_file) // ' must be a single row with kappa >= 0'
         call error_handler(E_ERR, routine, string1, source, revision, revdate)
      endif
      laws(n_laws)%kappa = row_kappa(irow)
   else
      laws(n_laws)%rh = pack(row_rh, row_name == row_name(irow))
      laws(n_laws)%g  = pack(row_g,  row_name == row_name(irow))
      if (npoints < 2 .or. any(laws(n_laws)%rh == MISSING_R8) .or. &
          any(laws(n_laws)%g == MISSING_R8)) then
         write(string1, *) 'Growth law ' // trim(row_name(irow)) // ' of ' // &
                           trim(growth_file) // ' needs kappa, or rh and g on at least 2 rows'
         call error_handler(E_ERR, routine, string1, source, revision, revdate)
      endif
      if (any(laws(n_laws)%rh(2:) <= laws(n_laws)%rh(:npoints - 1))) then
         write(string1, *) 'Growth law ' // trim(row_name(irow)) // ' of ' // &
                           trim(growth_file) // ': rh must be strictly increasing'
         call error_handler(E_ERR, routine, string1, source, revision, revdate)
      endif
   endif
end do ROWS

deallocate(row_name, row_kappa, row_rh, row_g)

end subroutine read_growth_laws

!----------------------------------------------------------------------
!> Reads optics.csv into `optics`, for the species of the recipe. Rows of other species are
!> ignored.

subroutine read_optical_properties()

character(len=*), parameter :: routine = 'read_optical_properties'

type(csv_file_type) :: cf
integer  :: nrows, irow, iwave, ispecies, nnodes, i
integer,  allocatable :: row_wavelength(:), row_species_index(:), rows(:), order(:)
real(r8), allocatable :: row_wavelength_real(:), row_ext_eff(:), row_fine_fraction(:), &
                         row_growth_factor(:), row_bsc_eff(:), row_depol(:)
character(len=NAME_LEN), allocatable :: row_species(:)

call csv_open(optical_properties_file, cf, forced_delim = ',', context = routine)

nrows = csv_get_nrows(cf)
if (nrows <= 0) then
   write(string1, *) 'No optical properties in ' // trim(optical_properties_file)
   call error_handler(E_ERR, routine, string1, source, revision, revdate)
endif

allocate(row_wavelength_real(nrows), row_species(nrows), row_ext_eff(nrows), &
         row_fine_fraction(nrows), row_growth_factor(nrows), &
         row_bsc_eff(nrows), row_depol(nrows), &
         row_wavelength(nrows), row_species_index(nrows))

! The wavelength is read as a real and rounded: the tables have been written both as '532'
! and as '532.0', and string_to_integer() rejects the latter.
call csv_get_field(cf, WAVELENGTH_COLUMN, row_wavelength_real, context = routine)
call csv_get_field(cf, SPECIES_COLUMN,    row_species,         context = routine)
call csv_get_field(cf, EXT_EFF_COLUMN,    row_ext_eff,         context = routine)

! Blank fields come back as MISSING_R8, which is how the rows of the species without a growth
! factor axis say so
have_fine_fraction = csv_field_exists(cf, FINE_FRACTION_COLUMN)
row_fine_fraction(:) = MISSING_R8
if (have_fine_fraction) then
   call csv_get_field(cf, FINE_FRACTION_COLUMN, row_fine_fraction, context = routine)
endif

! The backscatter efficiency and the depolarization ratio are only usable together
row_bsc_eff(:) = MISSING_R8
row_depol(:)   = MISSING_R8
have_backscatter = csv_field_exists(cf, BSC_EFF_COLUMN) .and. csv_field_exists(cf, DEPOL_COLUMN)
if (have_backscatter) then
   call csv_get_field(cf, BSC_EFF_COLUMN, row_bsc_eff, context = routine)
   call csv_get_field(cf, DEPOL_COLUMN,   row_depol,   context = routine)
endif

row_growth_factor(:) = MISSING_R8
if (csv_field_exists(cf, GROWTH_FACTOR_COLUMN)) then
   call csv_get_field(cf, GROWTH_FACTOR_COLUMN, row_growth_factor, context = routine)
endif

call csv_close(cf)

do irow = 1, nrows
   row_wavelength(irow) = nint(row_wavelength_real(irow))
   row_species_index(irow) = 0
   do ispecies = 1, n_species
      if (trim(row_species(irow)) == trim(species_names(ispecies))) row_species_index(irow) = ispecies
   end do
   if (row_ext_eff(irow) == MISSING_R8 .and. row_species_index(irow) /= 0) then
      write(string1, *) 'Missing ' // EXT_EFF_COLUMN // ' on row ', irow, &
                        ' of ' // trim(optical_properties_file)
      call error_handler(E_ERR, routine, string1, source, revision, revdate)
   endif
end do

call unique_wavelengths(row_wavelength, row_species_index, wavelengths, n_waves)
if (n_waves == 0) then
   write(string1, *) 'None of the species of ' // trim(recipe_file) // ' is in ' // &
                     trim(optical_properties_file)
   call error_handler(E_ERR, routine, string1, source, revision, revdate)
endif

allocate(optics(n_species, n_waves))
allocate(rows(nrows), order(nrows))

do iwave = 1, n_waves
   do ispecies = 1, n_species

      nnodes = 0
      do irow = 1, nrows
         if (row_wavelength(irow) /= wavelengths(iwave)) cycle
         if (row_species_index(irow) /= ispecies) cycle
         nnodes = nnodes + 1
         rows(nnodes) = irow
      end do
      ! Left at nnodes = 0, an error only if an observation asks for it
      if (nnodes == 0) cycle

      associate(entry => optics(ispecies, iwave))

      entry%nnodes = nnodes
      allocate(entry%growth_factor(nnodes), entry%ext_eff(nnodes))

      if (nnodes == 1) then
         ! No growth factor axis: a single node, pinned at the dry radius
         entry%growth_factor(1) = 1.0_r8
      else
         ! Several rows for one (species, wavelength) only make sense if they sit on a growth
         ! factor axis we can interpolate along
         do i = 1, nnodes
            if (row_growth_factor(rows(i)) /= MISSING_R8) cycle
            write(string1, *) trim(species_names(ispecies)) // ' has ', nnodes, ' rows at ', &
                              wavelengths(iwave), ' nm but no ' // GROWTH_FACTOR_COLUMN
            call error_handler(E_ERR, routine, string1, source, revision, revdate)
         end do
         call index_sort(row_growth_factor(rows(1:nnodes)), order(1:nnodes), nnodes)
         rows(1:nnodes) = rows(order(1:nnodes))
         entry%growth_factor(:) = row_growth_factor(rows(1:nnodes))
      endif

      entry%ext_eff(:) = row_ext_eff(rows(1:nnodes))

      if (have_fine_fraction) then
         if (any(row_fine_fraction(rows(1:nnodes)) == MISSING_R8)) then
            write(string1, *) 'Missing ' // FINE_FRACTION_COLUMN // ' for ' // &
                              trim(species_names(ispecies)) // ' at ', wavelengths(iwave), ' nm'
            call error_handler(E_ERR, routine, string1, source, revision, revdate)
         endif
         allocate(entry%fine_fraction(nnodes))
         entry%fine_fraction(:) = row_fine_fraction(rows(1:nnodes))
      endif

      if (have_backscatter) then
         if (any(row_bsc_eff(rows(1:nnodes)) == MISSING_R8) .or. &
             any(row_depol(rows(1:nnodes)) == MISSING_R8)) then
            write(string1, *) 'Missing ' // BSC_EFF_COLUMN // ' or ' // DEPOL_COLUMN // &
                              ' for ' // trim(species_names(ispecies)) // ' at ', &
                              wavelengths(iwave), ' nm'
            call error_handler(E_ERR, routine, string1, source, revision, revdate)
         endif
         allocate(entry%bsc_eff(nnodes), entry%depol_ratio(nnodes))
         entry%bsc_eff(:)     = row_bsc_eff(rows(1:nnodes))
         entry%depol_ratio(:) = row_depol(rows(1:nnodes))
      endif

      if (debug) write(*, *) 'wavelength ', wavelengths(iwave), ' nm, ', &
                             trim(species_names(ispecies)), ', ', nnodes, &
                             ' growth factor node(s), ext_eff ', entry%ext_eff(1), ' .. ', &
                             entry%ext_eff(nnodes)

      end associate

   end do
end do

deallocate(row_bsc_eff, row_depol)
deallocate(row_wavelength_real, row_species, row_ext_eff, row_fine_fraction, &
           row_growth_factor, row_wavelength, row_species_index, rows, order)

end subroutine read_optical_properties

!----------------------------------------------------------------------
!> The distinct wavelengths of the rows belonging to a species of the recipe, in the order
!> they first appear in the file.

subroutine unique_wavelengths(row_wavelength, row_species_index, waves, nwaves)

integer,              intent(in)  :: row_wavelength(:)
integer,              intent(in)  :: row_species_index(:)
integer, allocatable, intent(out) :: waves(:)
integer,              intent(out) :: nwaves

integer :: irow, iwave

allocate(waves(size(row_wavelength)))
nwaves = 0

ROWS: do irow = 1, size(row_wavelength)
   if (row_species_index(irow) == 0) cycle ROWS
   do iwave = 1, nwaves
      if (waves(iwave) == row_wavelength(irow)) cycle ROWS
   end do
   nwaves = nwaves + 1
   waves(nwaves) = row_wavelength(irow)
end do ROWS

end subroutine unique_wavelengths

!----------------------------------------------------------------------
!> Number of tracers of the recipe

function get_num_tracers() result(n)

integer :: n

call gocart_optics_init()
n = n_tracers

end function get_num_tracers

!----------------------------------------------------------------------
!> DART quantity of tracer `itracer` (1 .. get_num_tracers())

function get_tracer_qty(itracer) result(qty)

integer, intent(in) :: itracer
integer             :: qty

call gocart_optics_init()
qty = tracers(itracer)%qty

end function get_tracer_qty

!----------------------------------------------------------------------
!> Name of tracer `itracer` (the model variable)

function get_tracer_name(itracer) result(name)

integer, intent(in)     :: itracer
character(len=NAME_LEN) :: name

call gocart_optics_init()
name = tracers(itracer)%name

end function get_tracer_name

!----------------------------------------------------------------------
!> Whether tracer `itracer` belongs to `group`. Every tracer belongs to the blank group.

function tracer_in_group(itracer, group) result(belongs)

integer,          intent(in) :: itracer
character(len=*), intent(in) :: group
logical                      :: belongs

call gocart_optics_init()
belongs = len_trim(group) == 0 .or. trim(tracers(itracer)%group) == trim(group)

end function tracer_in_group

!----------------------------------------------------------------------
!> Whether any tracer of the recipe belongs to `group` (always true for the blank group)

function recipe_has_group(group) result(found)

character(len=*), intent(in) :: group
logical                      :: found

integer :: itracer

call gocart_optics_init()
found = .false.
do itracer = 1, n_tracers
   if (tracer_in_group(itracer, group)) found = .true.
end do

end function recipe_has_group

!----------------------------------------------------------------------
!> Whether the operators have to work out the ambient humidity: some component of the recipe
!> grows and its optics are resolved over the growth factor.

function optics_need_humidity() result(needed)

logical :: needed

call gocart_optics_init()
needed = need_humidity

end function optics_need_humidity

!----------------------------------------------------------------------
!> Whether the table carries the fine fraction needed for the fine/coarse mode split.

function optics_have_fine_fraction() result(available)

logical :: available

call gocart_optics_init()
available = have_fine_fraction

end function optics_have_fine_fraction

!----------------------------------------------------------------------
!> Whether the table carries the backscatter efficiency and the depolarization ratio needed
!> by the lidar backscatter operators.

function optics_have_backscatter() result(available)

logical :: available

call gocart_optics_init()
available = have_backscatter

end function optics_have_backscatter

!----------------------------------------------------------------------
!> The optics of tracer `itracer` at `wavelength` [nm], per unit of its mixing ratio, at the
!> given relative humidities (0-1, already capped; anything when optics_need_humidity() is
!> false). With the tracer's mass concentration c = mixing ratio [ug/kg] * dry air density
!> [kg/m3] * 1e-9, c * ext_eff is its particle extinction [1/m]. Optionally:
!>
!>   fine_eff   the fine mode part of ext_eff (the coarse mode is ext_eff - fine_eff)
!>   bsc_eff    the same for the particle backscatter [1/(m sr)]
!>   cross_eff  its cross-polar part (the co-polar is bsc_eff - cross_eff)
!>
!> Every component contributes its share of the tracer mass times its table efficiency at
!> its own growth factor; d / (1 + d) of its backscatter is cross-polar, d being its particle
!> linear depolarization ratio.

subroutine get_tracer_optics(wavelength, itracer, rh, ext_eff, fine_eff, bsc_eff, cross_eff)

integer,            intent(in)  :: wavelength
integer,            intent(in)  :: itracer
real(r8),           intent(in)  :: rh(:)
real(r8),           intent(out) :: ext_eff(:)
real(r8), optional, intent(out) :: fine_eff(:)
real(r8), optional, intent(out) :: bsc_eff(:)
real(r8), optional, intent(out) :: cross_eff(:)

character(len=*), parameter :: routine = 'get_tracer_optics'

integer  :: iwave, icomp, i
real(r8) :: g(size(rh))
real(r8) :: ext, bsc, depol

call gocart_optics_init()

iwave = wavelength_index(wavelength)

if (present(fine_eff) .and. .not. have_fine_fraction) then
   write(string1, *) 'The fine/coarse mode split needs the ' // FINE_FRACTION_COLUMN // &
                     ' column, which ' // trim(optical_properties_file) // ' does not have'
   call error_handler(E_ERR, routine, string1, source, revision, revdate)
endif
if ((present(bsc_eff) .or. present(cross_eff)) .and. .not. have_backscatter) then
   write(string1, *) 'The lidar backscatter operators need the ' // BSC_EFF_COLUMN // ' and ' // &
                     DEPOL_COLUMN // ' columns,'
   write(string2, *) 'which ' // trim(optical_properties_file) // ' does not have'
   call error_handler(E_ERR, routine, string1, source, revision, revdate, text2=string2)
endif

ext_eff(:) = 0.0_r8
if (present(fine_eff))  fine_eff(:)  = 0.0_r8
if (present(bsc_eff))   bsc_eff(:)   = 0.0_r8
if (present(cross_eff)) cross_eff(:) = 0.0_r8

do icomp = 1, tracers(itracer)%ncomponents
   associate(comp => tracers(itracer)%components(icomp))
   associate(entry => optics(comp%species, iwave))

   if (entry%nnodes == 0) then
      write(string1, *) 'No optical properties for ' // trim(species_names(comp%species)) // &
                        ' (tracer ' // trim(tracers(itracer)%name) // ') at ', wavelength, &
                        ' nm in ' // trim(optical_properties_file)
      call error_handler(E_ERR, routine, string1, source, revision, revdate)
   endif

   call growth_factor(comp%law, rh, g)

   do i = 1, size(rh)
      ext = interpolate_on_growth(entry%growth_factor, entry%ext_eff, g(i))
      ext_eff(i) = ext_eff(i) + comp%scale * ext
      if (present(fine_eff)) fine_eff(i) = fine_eff(i) + comp%scale * ext * &
         interpolate_on_growth(entry%growth_factor, entry%fine_fraction, g(i))
      if (present(bsc_eff) .or. present(cross_eff)) then
         bsc = interpolate_on_growth(entry%growth_factor, entry%bsc_eff, g(i))
         if (present(bsc_eff)) bsc_eff(i) = bsc_eff(i) + comp%scale * bsc
         if (present(cross_eff)) then
            depol = interpolate_on_growth(entry%growth_factor, entry%depol_ratio, g(i))
            cross_eff(i) = cross_eff(i) + comp%scale * depol / (1.0_r8 + depol) * bsc
         endif
      endif
   end do

   end associate
   end associate
end do

end subroutine get_tracer_optics

!----------------------------------------------------------------------
!> Index of `wavelength` [nm] in the table, stops if it is not there

function wavelength_index(wavelength) result(iwave)

integer, intent(in) :: wavelength
integer             :: iwave

do iwave = 1, n_waves
   if (wavelengths(iwave) == wavelength) return
end do

iwave = MISSING_I
write(string1, *) 'No optical properties at ', wavelength, ' nm in ' // &
                  trim(optical_properties_file)
call error_handler(E_ERR, 'wavelength_index', string1, source, revision, revdate)

end function wavelength_index

!----------------------------------------------------------------------
!> Growth factor g = r_wet / r_dry of growth law `law` (0: none, g = 1) at the given
!> relative humidities. kappa-Koehler without the Kelvin term,
!>    g = (1 + kappa * RH / (1 - RH)) ** (1/3),
!> or the tabulated curve, interpolated linearly and clamped to its ends.

subroutine growth_factor(law, rh, g)

integer,  intent(in)  :: law
real(r8), intent(in)  :: rh(:)
real(r8), intent(out) :: g(:)

integer  :: i
real(r8) :: r(size(rh))

! Already capped by get_expected_relative_humidity(), but members whose humidity failed carry
! MISSING_R8, which must not reach the kappa formula
r = min(max(rh, 0.0_r8), max_rh)

if (law == 0) then
   g(:) = 1.0_r8
else if (laws(law)%kappa /= MISSING_R8) then
   g(:) = (1.0_r8 + laws(law)%kappa * r(:) / (1.0_r8 - r(:))) ** (1.0_r8 / 3.0_r8)
else
   do i = 1, size(rh)
      g(i) = interpolate_on_growth(laws(law)%rh, laws(law)%g, r(i))
   end do
endif

end subroutine growth_factor

!----------------------------------------------------------------------
!> Linear interpolation of y(x) at xi, clamped to the endpoints outside of the range of x
!> (the behaviour of numpy's interp, which the python operator relies on).

function interpolate_on_growth(x, y, xi) result(yi)

real(r8), intent(in) :: x(:)
real(r8), intent(in) :: y(:)
real(r8), intent(in) :: xi
real(r8)             :: yi

integer :: n, lo, hi, mid

n = size(x)

if (n == 1 .or. xi <= x(1)) then
   yi = y(1)
   return
else if (xi >= x(n)) then
   yi = y(n)
   return
endif

! Bracket xi between two nodes. The shipped tables are on a uniform axis but do not rely on it.
lo = 1
hi = n
do while (hi - lo > 1)
   mid = (lo + hi) / 2
   if (xi < x(mid)) then
      hi = mid
   else
      lo = mid
   endif
end do

yi = y(lo) + (y(hi) - y(lo)) * (xi - x(lo)) / (x(hi) - x(lo))

end function interpolate_on_growth

!----------------------------------------------------------------------
!> Relative humidity w.r.t. liquid water (0-1) at a model location, from the model state,
!> clamped to [0, max_rh]: see max_rh for why the cap is well below saturation.
!>
!> The saturation vapour pressure follows Bolton (1980):
!>
!>    es = es_alpha * exp(es_beta * Tc / (Tc + es_gamma))
!>
!> Members whose interpolation fails come back as MISSING_R8 with a non-zero istatus, in the
!> usual forward operator convention.

subroutine get_expected_relative_humidity(state_handle, ens_size, location, rh, istatus)

type(ensemble_type), intent(in)  :: state_handle
integer,             intent(in)  :: ens_size
type(location_type), intent(in)  :: location
real(r8),            intent(out) :: rh(ens_size)
integer,             intent(out) :: istatus(ens_size)

real(r8), dimension(ens_size) :: qvap, tmpk, pres, tc, es, e
integer,  dimension(ens_size) :: this_istatus
logical :: return_now

call gocart_optics_init()

rh(:) = 0.0_r8
istatus(:) = 0

call interpolate(state_handle, ens_size, location, QTY_VAPOR_MIXING_RATIO, qvap, this_istatus)
call track_status(ens_size, this_istatus, rh, istatus, return_now)
if (return_now) then
   call warn_about_humidity()
   return
endif

call interpolate(state_handle, ens_size, location, QTY_TEMPERATURE, tmpk, this_istatus)
call track_status(ens_size, this_istatus, rh, istatus, return_now)
if (return_now) then
   call warn_about_humidity()
   return
endif

call interpolate(state_handle, ens_size, location, QTY_PRESSURE, pres, this_istatus)
call track_status(ens_size, this_istatus, rh, istatus, return_now)
if (return_now) then
   call warn_about_humidity()
   return
endif

where (istatus == 0 .and. (tmpk <= 0.0_r8 .or. pres <= 0.0_r8))
   rh = MISSING_R8
   istatus = 99
end where
if (all(istatus /= 0)) return

tc = 0.0_r8

where (istatus == 0)
   tc = tmpk - t_kelvin
   ! Bolton (1980) saturation vapour pressure over liquid water [Pa]
   es = es_alpha * exp(es_beta * tc / (tc + es_gamma))
   ! Vapour pressure from the mixing ratio [Pa]
   e  = max(qvap, 0.0_r8) * pres / (EPSILON_WATER + max(qvap, 0.0_r8))
   rh = min(max(e / es, 0.0_r8), max_rh)
end where

end subroutine get_expected_relative_humidity

!----------------------------------------------------------------------
!> The optics grow with humidity but the humidity is not available: say once what is most
!> likely missing, then let the usual istatus machinery reject the observations.

subroutine warn_about_humidity()

if (warned_about_humidity) return
warned_about_humidity = .true.

write(string1, *) 'Could not compute the humidity the optics of ' // trim(recipe_file) // &
                  ' need, observations will be rejected'
write(string2, *) 'QVAPOR, THM/T, MU and PH all have to be in the model state for ' // &
                  'QTY_VAPOR_MIXING_RATIO, QTY_TEMPERATURE and QTY_PRESSURE to interpolate'
call error_handler(E_MSG, 'get_expected_relative_humidity', string1, source, revision, revdate, &
                   text2=string2, text3='this message will only print once')

end subroutine warn_about_humidity

end module gocart_optics_mod

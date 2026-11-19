# WRF–RTTOV13 preprocessing profile

This directory contains a platform-independent observation-selection profile.
It preserves the columnar-aerosol operators and selects
`obs_def_rttov13_mod.f90`, including MSG-3 and MSG-4 SEVIRI definitions.
Paths in `preprocess.nml` are relative to the DART root; adapt them to the
working directory when inserting the section into a work `input.nml`.
Generated observation modules go to DART's standard source locations.
Build in an isolated checkout if the development checkout must remain clean.

Use DART's documented compiler template and native recipes:

- `models/wrf/work/quickbuild.sh`: WRF-linked filter and diagnostics.
- `observations/obs_converters/wrf_ensembly/work/quickbuild.sh`: converter.
- `observations/obs_converters/seviri_wv/work/quickbuild.sh`: serial SEVIRI
  observation-sequence inspection/patch utility.

Configure `build_templates/mkmf.template` for the compiler, MPI, NetCDF,
HDF5 and retained RTTOV13 libraries. Select this preprocessing profile in
all work directories so observation type numbers remain consistent.
The profile is build configuration, not an assimilation runtime namelist.
No coefficient downloads or RTTOV compilation are performed by quickbuild.

Site wrappers, scheduler scripts, environments and installation policies
belong outside this repository. The WRF wrapper previously stored here was
retired in favour of native quickbuild recipes; site installation paths
and historical smoke-test results belong in external experiment records.

See https://docs.dart.ucar.edu/en/latest/guide/Radiance_support.html and
https://docs.dart.ucar.edu/en/latest/guide/compiling-dart.html .

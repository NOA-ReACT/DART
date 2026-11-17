# Isolated ReACT WRF-DART / RTTOV 13 build

This recipe belongs to `feature/seviri-wv-da`, based on `columnar_aerosol`.
It leaves the generic WRF work namelist and the site's ICON build recipe alone.
Source changes must be committed before compilation; generated observation
modules, objects and executables are placed outside the checkout.

```bash
models/wrf/work/rttov13/build.sh --plan
models/wrf/work/rttov13/build.sh --check
mkdir -p ~/software/log/DART/slurm
sbatch models/wrf/work/rttov13/build.sbatch wrf-rttov13-ifx-v1
```

The default retained RTTOV library is
`~/software/opt/RTTOVv13/a71e663f5f78/ifx-serial-hdf5-v1`.
Override `RTTOV_BUILD` to select another validated ifx-compatible RTTOV 13 build.
The environment is `~/software/env/dart-oneapi.sh` (override with `DART_ENV`).
RTTOV is already compiled; this Slurm job compiles only DART and does not invoke
the RTTOV Perl build scripts on compute nodes. No Python wrapper is involved.

Outputs use `~/software/{opt,log}/DART/<commit12>/<build-name>/` and refuse
existing destinations. The build retains its environment, compiler template,
preprocessor inputs and generated modules, source hash, toolchain and RTTOV
archive checksums. Executable library resolution and source cleanliness are
checked. Use a fresh build name after failure or configuration changes.

Programs: `preprocess`, `filter`, `perfect_model_obs`, `model_mod_check`,
`create_obs_sequence`, `obs_sequence_tool`, `obs_seq_to_netcdf`.
MPI-capable programs and serial utilities use separate object/module directories.

The preprocessor keeps the original WRF observation definitions and includes
`obs_def_GOCART_AOD_mod.f90`, `obs_def_atm_lidar_def_mod.f90`, their shared
`gocart_optics_mod.f90`, and **only** `obs_def_rttov13_mod.f90` for RTTOV.
MSG-3 now has an explicit `MSG_3_SEVIRI_TB` type. Its channel and spacecraft
metadata must match the RTTOV coefficient files; do not substitute MSG-4.

Building proves linkage, not scientific validity. Validate in a private `/tmp`
directory using a copy of a WRF output and synthetic observations written through
DART APIs. Include the required WRF fields in `model_nml`, use matching SEVIRI
coefficients/sensor database, and require finite forward BT and successful DART
QC for channels 5 and 6. All-sky checks additionally require the separately
distributed MSG-3 cloud optical-property coefficients. Runtime namelists belong
to the experiment and must not be confused with this build's `preprocess.nml`.
Keep textual results in build logs and delete temporary test files afterwards.

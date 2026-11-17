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
`create_obs_sequence`, `obs_sequence_tool`, `obs_seq_to_netcdf`, and
`convert_from_wrf_ensembly`.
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

## Validation on 17 November 2026

Build source commit: `34e3e0b994db` (`wrf-rttov13-ifx-v1`). All seven listed
executables built; runtime-library checks passed. Synthetic MSG-3 channel 5/6
observations at two interior columns were evaluated with `perfect_model_obs`
against the 3 September 2023 12 UTC WRF outputs at both 9 km and 3 km.
Clear-sky and cloud-scattering runs produced 16 finite BT values with DART QC 0.
At the selected cloudy 9 km column, all-sky minus clear-sky BT was about -7.60 K
for WV6.2 and -25.74 K for WV7.3. This is a forward-operator smoke test, not
independent radiance verification, ensemble assimilation or cycling validation.

**Production compatibility issue:** these WRF outputs use `USE_THETA_M=1`,
where THM stores moist potential temperature. This DART WRF model interface
explicitly requires `USE_THETA_M=0`. To isolate and test the RTTOV path, only
private `/tmp` copies were normalized: THM was replaced with WRF's diagnostic
dry potential-temperature perturbation T, and USE_THETA_M set to 0. Original
WRF output and experiment configuration were not modified. This is a real
temperature conversion, not an attribute-only bypass. It is NOT yet a
production adapter: restarting moist-theta WRF also requires correct inverse
conversion after assimilation, using the analyzed water vapour. Resolve this
with a tested boundary adapter or native moist-theta support before cycling.
Do not simply disable the DART guard or relabel unconverted moist THM.

The test state included U, V, W, PH, THM, MU, QVAPOR, PSFC, T2, TSK, QCLOUD,
QICE and CLDFRA. RTTOV used grid-box cloud water/ice, supplied cloud fraction,
parameterized liquid/ice particle sizes, no aerosols or solar contribution, and
synthetic fixed viewing geometry. These are test choices, not calibrated
experiment settings. Both sky modes used the same column state and geometry.

The RTTOV 13 CSV reader skips a header row. Include one when making a reduced
sensor database; the test row below it was
`MSG_3_SEVIRI,12,3,21,ir,rtcoef_msg_3_seviri.dat`.
Optical-depth coefficients came from the matching RTTOV 13.2 distribution.
Cloud coefficients are separately retained at
`~/datasets/rttov/13.2/cldaer_visir/sccldcoef_msg_3_seviri.dat`, with source URL
and SHA-256 in `provenance.json`. No SEVIRI observations were downloaded.

Results, runtime namelist snapshots, scheduler logs and
`wrf-validation-summary.json` are under
`~/software/log/DART/34e3e0b994db/wrf-rttov13-ifx-v1/`.
Large input copies, synthetic observation sequences, temporary generator and
test drivers were removed. Build attempts before the validated commit retain
their original failure logs; none is an alternative validated build.

## Native SEVIRI conversion

Build `d6a14bf260fa/wrf-rttov13-seviri-v1` adds the extended ENSEMBLY CSV
converter. AEOLUS definitions are included after the RTTOV types to preserve
existing type IDs. The converter reads a growing CSV array rather than
truncating at 10000 observations; malformed input and incomplete viewing
metadata fail explicitly. SEVIRI pressure is in Pa, BT in K, and input error
is standard deviation in K; create_3d_obs stores its variance. MSG-3 and MSG-4
WV channels use RTTOV metadata through set_visir_metadata.

ENSEMBLY supplies isolated conversion namelists and sensor tables. This avoids
writing runtime files into the source checkout or shared bin directory. The
converter does not require WRF fields or coefficient files merely to serialize
observations; actual RTTOV forward runs still require both.

Synthetic validation selected 12 of 48 native observations with ENSEMBLY's
existing 2-by-2 thinning, checked MSG-3 WV6.2 / MSG-4 WV7.3 geometry and time,
and verified sigma 6/7 K became variance 36/49 K squared. obs_sequence_tool
read/write preserved all semantic fields (internal metadata keys can renumber).
A 10001-row export verified that the former truncation is removed. Results are
recorded in log/DART/d6a14bf260fa/wrf-rttov13-seviri-v1/seviri-conversion-validation.txt
under the user's software directory. Temporary tests were removed; real native
file validation is deferred until data is available.

The new DA configuration can avoid the temperature adapter by explicitly
setting WRF dynamics use_theta_m=0 before real.exe and starting from freshly
generated initial conditions. This intentionally changes the prognostic
temperature formulation from the no-DA reference. Do not reuse moist-theta
restart/input files or relabel them without conversion.

The recipe also builds `seviri_obs_errors`, a serial native observation-sequence
inspection and variance-only patch utility. ENSEMBLY uses it with
`perfect_model_obs` truth diagnostics for prior-dependent WV errors; see
`observations/obs_converters/seviri_wv/INTERFACE.md`.

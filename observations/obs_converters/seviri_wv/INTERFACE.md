# SEVIRI WV sequence utilities

`convert_from_wrf_ensembly` accepts native WV brightness temperatures (K),
positive pressure locations (Pa), uncertainty standard deviations (K), and
RTTOV platform/satellite/sensor/channel/viewing metadata. It writes variances
(K²) through DART APIs. MSG-3 and MSG-4 SEVIRI use platform 12, sensor 21,
spacecraft 3/4 and full-instrument channel numbers 5/6. Do not relabel spacecraft.

The retained WRF/RTTOV13 recipe also builds the serial `seviri_obs_errors`:

```
seviri_obs_errors inspect INPUT.obs_seq OUTPUT.csv
seviri_obs_errors patch ORIGINAL.obs_seq OUTPUT.obs_seq VARIANCES.txt
```

Both modes require a runtime `input.nml` and header-bearing RTTOV sensor DB.
Inspection emits sequence traversal ordinal, type, spacecraft, channel,
original observation copy, `truth` copy if present (DART missing otherwise),
maximum QC, variance, lon/lat in degrees, vertical coordinate, DART day/second,
and viewing angles in degrees. These files contain only WV channels 5/6 of
MSG_3_SEVIRI_TB or MSG_4_SEVIRI_TB; other types/channels fail explicitly.
Patch input is one `ordinal positive_finite_variance` row per observation,
starting at 1, in traversal order. Missing/extra rows fail. Patch preserves all
observation copies, QC, time, location and RTTOV metadata; it only sets variance.

ENSEMBLY orchestrates `perfect_model_obs` in clear/all-sky modes for each
prior member, reads only its **truth** copy, computes the cloud-dependent
variance, and patches the **original measured** sequence. It never assimilates
PMO's generated noisy observations. See ENSEMBLY `docs/seviri-wv-interface.md`
for commands, parameters, diagnostics and rerun rules. This leaves RTTOV's
forward interface and DART's localization algorithms unchanged.

No observation downloads, transmission-based height assignment, calibrated
polynomial or bias correction are implemented by these utilities.

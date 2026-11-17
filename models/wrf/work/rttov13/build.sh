#!/usr/bin/env bash
# Build outside the checkout, using native DART source discovery and mkmf.
set -eo pipefail
fail() { printf 'WRF-DART build: %s\n' "$*" >&2; exit 1; }
recipe_dir=$(cd -- "$(dirname -- "$0")" && pwd)
export DART=$(git -C "$recipe_dir" rev-parse --show-toplevel)
env_file=${DART_ENV:-$HOME/software/env/dart-oneapi.sh}
export RTTOV_BUILD=${RTTOV_BUILD:-$HOME/software/opt/RTTOVv13/a71e663f5f78/ifx-serial-hdf5-v1}
name=wrf-rttov13-ifx-v1 jobs=${SLURM_CPUS_PER_TASK:-4} action=build
while (($#)); do
 case "$1" in
 --plan|--check) action=${1#--}; shift ;;
 --name|--jobs)
   (($# >= 2)) || fail "Missing value for $1"
   case "$1" in --name) name=$2 ;; --jobs) jobs=$2 ;; esac
   shift 2 ;;
 --help|-h) printf 'Usage: build.sh [--plan|--check] [--name LABEL] [--jobs N]\nBuild inside a Slurm allocation; RTTOV_BUILD may select an existing RTTOV 13 build.\n'; exit 0 ;;
 *) fail "Unknown option: $1" ;;
 esac
done
[[ $name =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ && $jobs =~ ^[1-9][0-9]*$ ]] || fail 'Invalid name/jobs'
[[ -z $(git -C "$DART" status --porcelain --untracked-files=all) ]] || fail 'Commit source changes before building'
revision=$(git -C "$DART" rev-parse HEAD)
root=$HOME/software/opt/DART/${revision:0:12}/$name
logs=$HOME/software/log/DART/${revision:0:12}/$name
[[ ! -e $root && ! -e $logs ]] || fail 'Choose a fresh build name'
printf 'DART: %s\nCommit: %s\nRTTOV: %s\nBuild: %s\nLogs: %s\n' "$DART" "$revision" "$RTTOV_BUILD" "$root" "$logs"
[[ $action != plan ]] || exit 0
source "$env_file"
for command in ifx icx mpif90 nf-config nc-config make perl python3; do
 command -v "$command" >/dev/null || fail "Missing $command"
done
mpif90 --showme:command | grep -Eq '(^|[/[:space:]])ifx([[:space:]]|$)' || fail 'MPI compiler is not ifx'
[[ -s $RTTOV_BUILD/lib/librttov13_main.a && -f $RTTOV_BUILD/mod/rttov_types.mod ]] || fail 'RTTOV 13 build missing'
export DART_NETCDF_FFLAGS="$(nf-config --fflags) $(nc-config --cflags)"
export DART_NETCDF_LIBS="$(nf-config --flibs) $(nc-config --libs)"
export DART_RTTOV_LIBS="$(printf '%s ' "$RTTOV_BUILD"/lib/librttov13_*.a)"
export DART_NETCDF_RPATH=
for token in $DART_NETCDF_LIBS; do
 [[ $token != -L* ]] || DART_NETCDF_RPATH+=" -Wl,-rpath,${token#-L}"
done
[[ $action != check ]] || { printf 'Prerequisites OK\n'; exit 0; }
[[ -n ${SLURM_JOB_ID:-} ]] || fail 'Use build.sbatch or an existing Slurm allocation'
[[ $jobs -le ${SLURM_CPUS_PER_TASK:-1} ]] || fail 'Jobs exceed allocation'
mkdir -p "$(dirname "$root")" "$(dirname "$logs")"
mkdir "$root" "$logs"
mkdir "$root/bin" "$root/build" "$logs/provenance"
exec > >(tee "$logs/build.log") 2>&1
trap 'rc=$?; printf "exit_status=%s\nfinished_utc=%s\n" "$rc" "$(date -u +%FT%TZ)" > "$logs/status.txt"' EXIT
cp "$env_file" "$root/environment.sh"
for variable in DART RTTOV_BUILD DART_NETCDF_FFLAGS DART_NETCDF_LIBS DART_RTTOV_LIBS DART_NETCDF_RPATH; do
 printf 'export %s=%q\n' "$variable" "${!variable}" >> "$root/environment.sh"
done
cp "$recipe_dir/mkmf.template.ifx" "$root/mkmf.template"
cp "$recipe_dir/"{build.sh,build.sbatch,mkmf.template.ifx,preprocess.nml} "$logs/provenance/"
cp "$root/environment.sh" "$logs/provenance/"
printf '%s\n' "$revision" > "$logs/provenance/source-commit.txt"
git -C "$DART" status --short > "$logs/provenance/source-status-before.txt"
{ module -t list; ifx --version; mpif90 --showme; nf-config --all; nc-config --all; } > "$logs/provenance/toolchain.txt" 2>&1
sha256sum "$RTTOV_BUILD"/lib/librttov13_*.a > "$logs/provenance/rttov-libraries.sha256"
source "$DART/build_templates/buildfunctions.sh"
MODEL=wrf LOCATION=threed_sphere EXCLUDE=experiments
# Match the native WRF recipe's program exclusions: these are executable
# entry points, not modules to link into filter and the other programs.
model_serial_programs=(WRF_DART_utilities/add_pert_where_high_refl
 WRF_DART_utilities/advance_cymdh WRF_DART_utilities/convertdate
 WRF_DART_utilities/ensemble_init WRF_BC/pert_wrf_bc
 WRF_DART_utilities/replace_wrf_fields select WRF_BC/update_wrf_bc
 WRF_DART_utilities/wrf_dart_obs_preprocess WRF_DART_utilities/extract
 WRF_DART_utilities/grid_refl_obs)
mkdir "$root/build/preprocess"
cd "$root/build/preprocess"
python3 - "$recipe_dir/preprocess.nml" "$DART" <<'PY'
from pathlib import Path
import sys,re
text=Path(sys.argv[1]).read_text()
text=re.sub(r"'(assimilation_code/[^']+|observations/[^']+)'",lambda m: "'"+str(Path(sys.argv[2])/m[1])+"'",text)
Path('input.nml').write_text(text)
PY
"$DART/build_templates/mkmf" -a "$DART" -t "$root/mkmf.template" -c "$version_def" -p preprocess "$DART/assimilation_code/programs/preprocess/path_names_preprocess"
make -j "$jobs"
./preprocess
cp preprocess "$root/bin/"
for spec in mpi:filter mpi:perfect_model_obs mpi:model_mod_check nompi:create_obs_sequence nompi:obs_sequence_tool nompi:obs_seq_to_netcdf nompi:convert_from_wrf_ensembly nompi:seviri_obs_errors; do
 mode=${spec%%:*} prog=${spec#*:}
 mkdir "$root/build/$prog"
 cd "$root/build/$prog"
 mpisrc=$mode
 findsrc
 dartsrc=${dartsrc//"$DART/observations/forward_operators/obs_def_mod.f90"/"$root/build/preprocess/obs_def_mod.f90"}
 dartsrc=${dartsrc//"$DART/assimilation_code/modules/observations/obs_kind_mod.f90"/"$root/build/preprocess/obs_kind_mod.f90"}
 read -r -a sources <<< "${dartsrc//$'\n'/ }"
 sources+=("$DART/observations/forward_operators/gocart_optics_mod.f90")
 program="$DART/assimilation_code/programs/$prog"
 if [[ $prog == convert_from_wrf_ensembly ]]; then
   sources+=("$DART/observations/obs_converters/utilities/obs_utilities_mod.f90")
   program="$DART/observations/obs_converters/wrf_ensembly/convert_from_wrf_ensembly.f90"
 fi
 if [[ $prog == seviri_obs_errors ]]; then
   program="$DART/observations/obs_converters/seviri_wv/seviri_obs_errors.f90"
 fi
 mpi_args=(); [[ $mode != mpi ]] || mpi_args=(-w)
 "$DART/build_templates/mkmf" -a "$DART" -t "$root/mkmf.template" -c "$version_def" "${mpi_args[@]}" -p "$prog" "${sources[@]}" "$program"
 make -j "$jobs"
 cp "$prog" "$root/bin/"
 ldd "$root/bin/$prog" > "$logs/$prog.ldd.txt"
 ! grep -q 'not found' "$logs/$prog.ldd.txt" || fail "Unresolved libraries: $prog"
done
git -C "$DART" status --short > "$logs/provenance/source-status-after.txt"
cmp "$logs/provenance/source-status-before.txt" "$logs/provenance/source-status-after.txt"
[[ -z $(git -C "$DART" status --porcelain --untracked-files=all) ]] || fail 'Source changed during build'
sha256sum "$root/bin/"* > "$logs/provenance/executables.sha256"
printf 'Build completed: %s/bin\n' "$root"

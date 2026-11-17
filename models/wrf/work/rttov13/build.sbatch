#!/usr/bin/env bash
#SBATCH --job-name=wrf-dart-rttov13-build
#SBATCH --output=/home/kmalisovas/software/log/DART/slurm/%x-%j.out
#SBATCH --error=/home/kmalisovas/software/log/DART/slurm/%x-%j.err
#SBATCH --partition=interactive
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
set -eo pipefail
exec "$HOME/software/src/DART/models/wrf/work/rttov13/build.sh" --name "${1:-wrf-rttov13-ifx-v1}" --jobs "$SLURM_CPUS_PER_TASK"

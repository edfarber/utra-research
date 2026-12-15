#!/bin/bash
#
# Runs every experiment compared in compare_runs.jl, one Slurm array task per run.
#
#   sbatch scripts/run_experiments.sh                 # all runs
#   sbatch --array=0,3 scripts/run_experiments.sh     # only some runs (indices below)
#
# The norm-gpu QOS allows 12 CPUs and 2 GPUs per user, so 2 tasks of 6 CPUs run at once (%2).
#
# Output goes to ./data/nonlinear_eos/<run name>/, which is the layout compare_runs.jl expects.

#SBATCH -J experiments
#SBATCH -p gpu --gres=gpu:1
#SBATCH -n 1
#SBATCH --cpus-per-task=6
#SBATCH -t 24:00:00
#SBATCH --mem=16g
#SBATCH --array=0-8%2
#SBATCH -o %x_%A_%a.out

LENGTH=30        # days
WIND=2.5         # m/s, x direction, for the wind runs
EXPERIMENT_DIR=./data/nonlinear_eos

# Index      name                  flags
NAMES=(      baseline              still_uniform  still_blobs     moving_blobs  shading_still         shading_moving  uncoupled_and_wind                coupled_and_wind  baseline_vortex )
FLAGS=(      ""                    "--still"      "--still --blobs" "--blobs"   "--still --no-shading" "--no-shading"  "--uncoupled --wind-x $WIND"      "--wind-x $WIND"  "--vortex"      )

i=${SLURM_ARRAY_TASK_ID:?"submit this with sbatch so SLURM_ARRAY_TASK_ID is set"}
name=${NAMES[$i]}
flags=${FLAGS[$i]}
out="$EXPERIMENT_DIR/$name/"
mkdir -p "$out"

module load cuda

echo "Task $i: $name | flags: ${flags:-(none)} | length: $LENGTH days | threads: $SLURM_CPUS_PER_TASK"

# $flags is unquoted on purpose so it splits into separate arguments
julia --project=. --threads=${SLURM_CPUS_PER_TASK:-1} subzero+oceananigans_example.jl \
    --length $LENGTH --data-dir "$out" $flags

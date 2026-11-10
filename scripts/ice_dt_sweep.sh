#!/bin/bash
#
# Short baseline runs at several ice timesteps, to find the largest one that stays stable
# and gives the same results as the 5 s reference.
#
#   sbatch scripts/ice_dt_sweep.sh
#
# Afterwards, for each run compare:
#   - wall time: the last "sim time ... | wall ... | ice model ...%" line in the log
#   - instability: how often Subzero had to clamp collision forces
#       grep -c "Decreasing collision forces" ice_dt_sweep_<jobid>_<i>.out
#   - results: julia --project=. compare_runs.jl --data-dir ./data/ice_dt_sweep/
#     (fingerprint.png puts all five runs side by side; dt_<n> should sit on top of dt_5)

#SBATCH -J ice_dt_sweep
#SBATCH -p gpu --gres=gpu:1
#SBATCH -n 1
#SBATCH --cpus-per-task=6
#SBATCH -t 12:00:00
#SBATCH --mem=16g
#SBATCH --array=0-4%2
#SBATCH -o %x_%A_%a.out

LENGTH=2   # days
ICE_DTS=(5 10 20 30 60)   # seconds; each must divide 300 and 600

i=${SLURM_ARRAY_TASK_ID:?"submit this with sbatch so SLURM_ARRAY_TASK_ID is set"}
dt=${ICE_DTS[$i]}
out="./data/ice_dt_sweep/dt_$dt/"
mkdir -p "$out"

module load cuda

echo "Task $i: ice dt = $dt s | length: $LENGTH days | threads: $SLURM_CPUS_PER_TASK"

julia --project=. --threads=${SLURM_CPUS_PER_TASK:-1} subzero+oceananigans_example.jl \
    --length $LENGTH --ice-dt $dt --data-dir "$out"

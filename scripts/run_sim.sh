#!/bin/bash

# Request a GPU partition node and access to 1 GPU
#SBATCH -p gpu --gres=gpu:1
# One process with 8 CPU cores, used as Julia threads
# (Subzero always runs on the CPU and is multithreaded; with --cpu, Oceananigans
#  kernels are multithreaded too)
#SBATCH -n 1
#SBATCH --cpus-per-task=8
#SBATCH -t 02:00:00
#SBATCH --mem=16g

# Load a CUDA module
module load cuda

julia --project=. --threads=${SLURM_CPUS_PER_TASK:-1} subzero+oceananigans_example.jl "$@"

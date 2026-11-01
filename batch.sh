#!/bin/bash

# Request a GPU partition node and access to 1 GPU
#SBATCH -p gpu --gres=gpu:1
#SBATCH -n 16
#SBATCH -t 02:00:00
#SBATCH --mem=16g

# Load a CUDA module
module load cuda

julia --project=. subzero+oceananigans_example.jl
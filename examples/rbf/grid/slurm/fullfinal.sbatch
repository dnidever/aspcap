#!/bin/bash
#SBATCH --job-name=hge-ffin
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32 --mem=240G
#SBATCH --time=08:00:00
#SBATCH --requeue
#SBATCH --output=/home/%u/hge-synspec/logs/ffin-%j.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
cd ~/hge-synspec/pilot/scripts; python -W ignore full_final.py ~/hge-synspec/runs

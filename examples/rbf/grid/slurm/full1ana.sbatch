#!/bin/bash
#SBATCH --job-name=hge-f1a
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32 --mem=200G
#SBATCH --time=06:00:00
#SBATCH --output=/home/%u/hge-synspec/logs/f1a-%j.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
cd ~/hge-synspec/pilot/scripts; time python -W ignore full_analyze1.py ~/hge-synspec/runs/full1 ~/hge-synspec/runs/full2

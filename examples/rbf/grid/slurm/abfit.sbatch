#!/bin/bash
#SBATCH --job-name=hge-abf
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=24G
#SBATCH --time=08:00:00
#SBATCH --requeue --open-mode=append
#SBATCH --output=/home/%u/hge-synspec/logs/abf-%A_%a.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
cd ~/hge-synspec/pilot/scripts; python -W ignore abund_fit.py ~/hge-synspec/runs $SLURM_ARRAY_TASK_ID $1

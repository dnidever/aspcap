#!/bin/bash
#SBATCH --job-name=hge-a40f
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=10:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=/home/%u/hge-synspec/logs/a40f-%A_%a.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16; cd ~/hge-synspec/pilot/scripts
G=(A B C); i=$SLURM_ARRAY_TASK_ID
python -W ignore ab40_fit.py ~/hge-synspec/runs40 ${G[$((i/5%3))]} $((i%5)) $((i/15)) 8

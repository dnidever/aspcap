#!/bin/bash
#SBATCH --job-name=hge-a40p
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=160G
#SBATCH --time=10:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=/home/%u/hge-synspec/logs/a40p-%A_%a.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32; cd ~/hge-synspec/pilot/scripts
G=(A B C); i=$SLURM_ARRAY_TASK_ID
if [ $i -lt 15 ]; then python -W ignore ab40_prep.py ~/hge-synspec/runs40 core ${G[$((i/5))]} $((i%5)); else python -W ignore ab40_prep.py ~/hge-synspec/runs40 resp; fi

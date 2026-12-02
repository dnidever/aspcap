#!/bin/bash
#SBATCH --job-name=hge-bf2
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32 --mem=300G
#SBATCH --time=12:00:00
#SBATCH --requeue
#SBATCH --output=/home/%u/hge-synspec/logs/bf2-%j.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32; cd ~/hge-synspec/pilot/scripts; python -W ignore big_final2.py ~/hge-synspec/runs40

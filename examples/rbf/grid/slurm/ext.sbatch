#!/bin/bash
#SBATCH --job-name=hge-ext
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32 --mem=200G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=/home/%u/hge-synspec/logs/ext-%j.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32; cd ~/hge-synspec/pilot/scripts; python -W ignore extend_model_hi.py ~/hge-synspec/runs40 ~/hge-synspec/runs40/model_200 ~/hge-synspec/runs40/model_200h 40

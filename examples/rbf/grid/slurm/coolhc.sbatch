#!/bin/bash
#SBATCH --job-name=hge-coolhc
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32 --mem=200G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=/home/%u/hge-synspec/logs/coolhc-%j.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32; cd ~/hge-synspec/pilot/scripts; python -W ignore add_cool_bins.py ~/hge-synspec/runs40 ~/hge-synspec/runs40/model_200h ~/hge-synspec/runs40/model_200hc 200

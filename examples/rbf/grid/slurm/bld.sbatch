#!/bin/bash
#SBATCH --job-name=hge-bld
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32 --mem=160G
#SBATCH --time=12:00:00
#SBATCH --requeue
#SBATCH --output=/home/%u/hge-synspec/logs/bld-400-%j.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32; cd ~/hge-synspec/pilot/scripts; python -W ignore build_spectral_model.py ~/hge-synspec/runs40 400 100 20 ~/hge-synspec/runs40/model_400

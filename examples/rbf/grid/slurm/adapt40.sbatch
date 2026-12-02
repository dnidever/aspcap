#!/bin/bash
#SBATCH --job-name=hge-adapt
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32 --mem=240G
#SBATCH --time=08:00:00
#SBATCH --requeue
#SBATCH --output=/home/%u/hge-synspec/logs/adapt-%j.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32; cd ~/hge-synspec/pilot/scripts; python -W ignore big_adapt.py ~/hge-synspec/runs40 ~/hge-synspec/runs40/full3b

#!/bin/bash
#SBATCH --job-name=hge-smk
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32 --mem=240G
#SBATCH --time=03:00:00
#SBATCH --output=/home/%u/hge-synspec/logs/smk-%j.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32; cd ~/hge-synspec/pilot/scripts; python -W ignore big_adapt.py ~/hge-synspec/runs40 ~/hge-synspec/runs40/smoke3b full1,full2,full3a

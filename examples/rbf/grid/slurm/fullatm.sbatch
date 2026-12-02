#!/bin/bash
#SBATCH --job-name=hge-fatm
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --mem=120G
#SBATCH --time=06:00:00
#SBATCH --requeue
#SBATCH --output=/home/%u/hge-synspec/logs/fatm-%j.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
cd ~/hge-synspec/pilot/scripts; time python -W ignore full_atm.py ~/atmos/MARCS_v3_2016 ~/hge-synspec/runs/full1/design/nodes.csv ../inputs/marcs_bad_models.csv ~/hge-synspec/runs/full1/design/atm_nodes.npz check

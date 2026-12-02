#!/bin/bash
#SBATCH --job-name=hge-atm3b
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --mem=120G
#SBATCH --time=04:00:00
#SBATCH --requeue
#SBATCH --output=/home/%u/hge-synspec/logs/atm3b-%j.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8; cd ~/hge-synspec/pilot/scripts; python -W ignore full_atm.py ~/atmos/MARCS_v3_2016 ~/hge-synspec/runs40/full3b/design/nodes.csv ../inputs/marcs_bad_models.csv ~/hge-synspec/runs40/full3b/design/atm_nodes.npz

#!/bin/bash
#SBATCH --job-name=hge-mockcool
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=30 --mem=120G
#SBATCH --time=03:00:00
#SBATCH --output=/home/%u/hge-synspec/logs/mock-%j.out
source ~/hge-synspec/hge-env.sh; export HGE_WORK=/tmp/hge-$USER-$SLURM_JOB_ID; mkdir -p $HGE_WORK; cd ~/hge-synspec/pilot/scripts; O=~/hge-synspec/runs40/mockcool
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 python -W ignore cool_atm.py ~/atmos/MARCS_v3_2016 $O/design/nodes.csv ../inputs/marcs_bad_models.csv $O/atm.npz && python -W ignore mock_synth2.py $O $O/atm.npz 30; rm -rf $HGE_WORK

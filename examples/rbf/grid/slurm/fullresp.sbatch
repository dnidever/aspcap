#!/bin/bash
#SBATCH --job-name=hge-frd
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/home/%u/hge-synspec/logs/frd-%j.out
source ~/hge-synspec/hge-env.sh; cd ~/hge-synspec/pilot/scripts; R=~/hge-synspec/runs
python -W ignore full_resp_design.py $R/full1 $R/full2 $R/pairs/pairs.csv $R/fresp

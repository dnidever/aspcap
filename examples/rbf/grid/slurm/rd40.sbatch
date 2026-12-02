#!/bin/bash
#SBATCH --job-name=hge-rd
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=20G
#SBATCH --time=01:00:00
#SBATCH --output=/home/%u/hge-synspec/logs/rd40-%j.out
source ~/hge-synspec/hge-env.sh; cd ~/hge-synspec/pilot/scripts; Q=~/hge-synspec/runs40
python -W ignore big_resp_design.py $Q/full3a $Q/fresp $Q/fresp3 $Q/fpair2 $Q/full1 $Q/full2 $Q/fresp4

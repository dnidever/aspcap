#!/bin/bash
# usage: sbatch --array=0-(N-1) array.sbatch <pilot dir> <N tasks>; restartable (finished spectra are skipped)
#SBATCH --job-name=hge
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --mem-per-cpu=2000M
#SBATCH --time=12:00:00
#SBATCH --requeue --open-mode=append
#SBATCH --output=/home/%u/hge-synspec/logs/%x-%A_%a.out
source ~/hge-synspec/hge-env.sh; export HGE_R=40000 HGE_DLOG=3e-6 HGE_VAC=1
export HGE_WORK=/tmp/hge-$USER-$SLURM_JOB_ID; mkdir -p $HGE_WORK; trap "rm -rf $HGE_WORK" EXIT
hostname; lscpu | grep "Model name"
python -W ignore ~/hge-synspec/run_pilot.py $1 $SLURM_CPUS_PER_TASK $SLURM_ARRAY_TASK_ID $2

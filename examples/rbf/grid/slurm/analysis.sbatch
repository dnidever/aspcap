#!/bin/bash
#SBATCH --job-name=hge-ana
#SBATCH --account=group-davidnidever
#SBATCH --partition=unsafe
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --mem=64G
#SBATCH --time=06:00:00
#SBATCH --requeue
#SBATCH --output=/home/%u/hge-synspec/logs/ana-%j.out
source ~/hge-synspec/hge-env.sh; export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16
cd ~/hge-synspec/pilot/scripts
echo "== core"; python -W ignore analyze_pilot.py $HOME/hge-synspec/runs/lowco core
echo "== diag"; python -W ignore analyze_diag.py $HOME/hge-synspec/runs/lowco $HOME/hge-synspec/runs/diag
echo "== crosstalk"; python -W ignore t_crosstalk_log.py | tail -8
echo "== resp2"; python -W ignore analyze_resp2.py $HOME/hge-synspec/runs/lowco $HOME/hge-synspec/runs/resp2
echo "== cv"; python -W ignore t_cv_resp.py $HOME/hge-synspec/runs/lowco $HOME/hge-synspec/runs/resp2
echo "== final"; python -W ignore t_final_resp.py

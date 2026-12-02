# source this (bash) before running HGE synspec jobs on Tempest
module load Anaconda3/2024.02-1 2>/dev/null
export HGE_ROOT=$HOME/hge-synspec
export HGE_PRIOR=$HGE_ROOT HGE_TEMPLATE=$HGE_ROOT/template HGE_SYNSPEC_EXE=$HGE_ROOT/native
export HGE_SYNSPEC_PY=$HGE_ROOT/python HGE_SPECMATH_PY=$HGE_ROOT/python
export HGE_WORK=${HGE_WORK:-$HGE_ROOT/work}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

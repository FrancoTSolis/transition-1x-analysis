#!/bin/bash
# NOQE v2 correlator fits (CPU, scai2), one process per molecule:  noqe_v2_fit.sh name [name ...]
cd /xuanwu-tank/east/fts/projects/transition-1x-analysis/ccsd_amplitudes
PY=pretrain/.train_venv/bin/python3
export OMP_NUM_THREADS=6 CUDA_VISIBLE_DEVICES=""
for name in "$@"; do
  $PY -u -m pretrain.followups.noqe_v2 --stage fit --names $name --Ns 1 2 4 8 --Ls 1 2 \
    > rl_runs/noqe_v2/fit_$name.log 2>&1 &
done
wait

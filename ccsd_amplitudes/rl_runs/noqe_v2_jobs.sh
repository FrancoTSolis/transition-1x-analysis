#!/bin/bash
# Sequential NOQE v2 ceiling runs on one GPU:  noqe_v2_jobs.sh GPU LOG name:N:L [name:N:L ...]
# (all with the final orbital rotations optimized, 150 L-BFGS iterations, complex64, states in host memory)
cd /xuanwu-tank/east/fts/projects/transition-1x-analysis/ccsd_amplitudes
PY=pretrain/.train_venv/bin/python3
gpu=$1; log=$2; shift 2
for job in "$@"; do
  IFS=: read -r name N L <<< "$job"
  CUDA_VISIBLE_DEVICES=$gpu $PY -u -m pretrain.followups.noqe_v2 --stage opt --names $name --Ns $N --Ls $L \
    --opt-f --maxiter 150 $EXTRA >> $log 2>&1
done

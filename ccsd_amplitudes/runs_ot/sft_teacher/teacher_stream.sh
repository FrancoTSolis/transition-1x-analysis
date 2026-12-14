#!/bin/bash
# usage: teacher_stream.sh <gpu> <log tag> <names file>: in-family exact L-BFGS teacher (60 evaluations per molecule).
cd /xuanwu-tank/east/fts/projects/transition-1x-analysis/ccsd_amplitudes || exit 1
GPU=$1; TAG=$2; LIST=$3
export CUDA_VISIBLE_DEVICES=$GPU OMP_NUM_THREADS=4
LOG=runs_ot/sft_teacher/$TAG.log
{
  echo "== $(hostname) GPU $GPU: $LIST ($(date))"
  pretrain/.train_venv/bin/python3 -u -m ucj_init.opt_policy_family --names-file "$LIST" --max-evals 60 --skip-done
  echo "== exit $? ($(date))"
} 2>&1 | grep --line-buffered -v -i "warn\|to_sparse_csr" >> "$LOG"

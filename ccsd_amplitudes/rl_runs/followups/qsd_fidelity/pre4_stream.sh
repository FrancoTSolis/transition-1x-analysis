#!/bin/bash
# usage: pre4_stream.sh <gpu> <log tag> <molecule> [...]: Krylov curves (K = 12) for the pretrained start only.
cd /xuanwu-tank/east/fts/projects/transition-1x-analysis/ccsd_amplitudes || exit 1
GPU=$1; TAG=$2; shift 2
export CUDA_VISIBLE_DEVICES=$GPU
LOG=rl_runs/followups/qsd_fidelity/$TAG.log
{
  echo "== $(hostname) GPU $GPU: $* ($(date))"
  pretrain/.train_venv/bin/python3 -u -m pretrain.followups.qsd_fidelity --names "$@" --K 12 --threads 8 --krylov-cands pre4
  echo "== exit $? ($(date))"
} 2>&1 | grep --line-buffered -v -i warn >> "$LOG"

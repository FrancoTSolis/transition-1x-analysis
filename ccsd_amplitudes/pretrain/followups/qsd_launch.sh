#!/bin/bash
# qsd_fidelity streams: fidelities for every molecule of a stream first (--K 0), then Krylov (--K 12).
# usage: qsd_launch.sh <gpu> <log tag> <molecule> [<molecule> ...]     (run with setsid nohup ... & disown)
cd /xuanwu-tank/east/fts/projects/transition-1x-analysis/ccsd_amplitudes || exit 1
GPU=$1; TAG=$2; shift 2
PY=pretrain/.train_venv/bin/python3
LOG=rl_runs/followups/qsd_fidelity/$TAG.log
export CUDA_VISIBLE_DEVICES=$GPU
{
  echo "== $(hostname) GPU $GPU: $* ($(date))"
  $PY -u -m pretrain.followups.qsd_fidelity --names "$@" --K 0 --threads 8 &&
  $PY -u -m pretrain.followups.qsd_fidelity --names "$@" --K 12 --threads 8
  echo "== exit $? ($(date))"
} 2>&1 | grep --line-buffered -v -i warn >> "$LOG"

#!/bin/bash
# Restart this agent's scai2 Krylov-training workers (TITAN GPUs 2-5) with the GPU-assembled H tables.  Lives in a
# file so that pgrep patterns never match the launching shell's own command line.
set -u
cd /xuanwu-tank/east/fts/projects/transition-1x-analysis/ccsd_amplitudes
PY=pretrain/.train_venv/bin/python3
for g in 2 3 4 5; do
  for p in $(pgrep -u fts -f "worker-id s2g$g "); do kill "$p"; done
  sleep 3
  CUDA_VISIBLE_DEVICES=$g OMP_NUM_THREADS=4 setsid nohup $PY -u -m pretrain.rl.reward_queue worker --root rl_queue/k2ft_v1 \
      --worker-id s2g$g --max-norb 16 --kind grad --max-items 1 --wtile 32 >> rl_runs/k2ft_v1_workers/s2g$g.log 2>&1 < /dev/null &
done
sleep 3
ps -u fts -o pid,args | grep -E "s2g[2-5] " | cut -c1-100

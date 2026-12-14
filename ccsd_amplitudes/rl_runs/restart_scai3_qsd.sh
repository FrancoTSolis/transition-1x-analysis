#!/bin/bash
# Restart this agent's two scai3 Lanczos streams (A100 GPUs 4, 5) on the faster state/table code; finished starts are
# skipped.  Lives in a file so that pgrep patterns never match the launching shell's own command line.
set -u
cd /xuanwu-tank/east/fts/projects/transition-1x-analysis/ccsd_amplitudes
PY=pretrain/.train_venv/bin/python3
for p in $(pgrep -u fts -f "pretrain.followups.qsd_gpu --names C"); do kill "$p"; done
sleep 5
C9="runs_ot/energy_tasks/task1_sqd_vs_lin/cands_smallval.pkl rl_runs/gradft_v1_eval/fci9_gft.pkl"
T="truncated cdf_lin label pre4 rl4L rl4n29f gft"
CUDA_VISIBLE_DEVICES=4 OMP_NUM_THREADS=4 setsid nohup $PY -u -m pretrain.followups.qsd_gpu \
    --names C3H4_rxn2391_P C3H4_rxn2391_R C2H3N_rxn2858_P --cands $C9 --tags $T --ceiling rl4n29f --m 80 \
    >> rl_runs/followups/qsd_gpu/fci9_a.log 2>&1 < /dev/null &
CUDA_VISIBLE_DEVICES=5 OMP_NUM_THREADS=4 setsid nohup $PY -u -m pretrain.followups.qsd_gpu \
    --names C2H4O_rxn2507_TS C2H4O_rxn2507_P C2H3N_rxn2858_TS --cands $C9 --tags $T --ceiling rl4n29f --m 80 \
    >> rl_runs/followups/qsd_gpu/fci9_b.log 2>&1 < /dev/null &
sleep 3
ps -u fts -o pid,args | grep "qsd_gp[u]" | cut -c1-110

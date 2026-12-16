#!/bin/bash
# NOQE v2 pool matrices (sigma 1.0) for the 9 FCI molecules on scai2 GPUs 2-6, then the selection stage.
cd /xuanwu-tank/east/fts/projects/transition-1x-analysis/ccsd_amplitudes
PY=pretrain/.train_venv/bin/python3
mkdir -p rl_runs/noqe_v2
run() {
  local gpu=$1; shift
  (for name in "$@"; do
     CUDA_VISIBLE_DEVICES=$gpu $PY -u -m pretrain.followups.noqe_v2 --stage pool --names $name --sigma 1.0
     $PY -u -m pretrain.followups.noqe_v2 --stage select --names $name
   done) > rl_runs/noqe_v2/pool_g$gpu.log 2>&1 &
}
run 2 C2H3N_rxn2858_P C3H4_rxn2391_TS
run 3 C2H4O_rxn0724_P C3H4_rxn2391_R
run 4 C2H4O_rxn0724_TS
run 5 C2H4O_rxn2507_P C3H4_rxn2391_P
run 6 C2H4O_rxn2507_TS
wait

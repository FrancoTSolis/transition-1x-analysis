#!/bin/bash
# Split the norb-17 GPU Lanczos: scai7 GPU 3 keeps the four transition states, scai3 GPU 5 takes the products and
# the reactant, so no molecule file has two writers.  Usage: bash split_n17.sh scai7|scai3 (run on that host).
# Lives in a file so that pgrep patterns never match the launching shell's own command line.
set -u
cd /xuanwu-tank/east/fts/projects/transition-1x-analysis/ccsd_amplitudes
PY=pretrain/.train_venv/bin/python3
COMMON="--cands runs_ot/energy_tasks/task1_sqd_vs_lin/cands_n17c2hno.pkl rl_runs/gradft_v1_eval/val17_c.pkl
        --tags truncated cdf_lin label pre4 rl4L rl4n29f gft --alias g100=gft --ceiling rl4n29f --m 100 --res qsd_gpu_n17"
case $1 in
  scai7)
    for p in $(pgrep -u fts -f "pretrain.followups.qsd_gpu --names C2HNO"); do kill "$p"; done
    sleep 5
    CUDA_VISIBLE_DEVICES=3 OMP_NUM_THREADS=4 setsid nohup $PY -u -m pretrain.followups.qsd_gpu \
        --names C2HNO_rxn4441_TS C2HNO_rxn4442_TS C2HNO_rxn4439_TS C2HNO_rxn4440_TS $COMMON \
        >> rl_runs/followups/qsd_gpu/n17.log 2>&1 < /dev/null & ;;
  scai3)
    CUDA_VISIBLE_DEVICES=5 OMP_NUM_THREADS=4 setsid nohup $PY -u -m pretrain.followups.qsd_gpu \
        --names C2HNO_rxn4439_P C2HNO_rxn4440_P C2HNO_rxn4441_P C2HNO_rxn4442_P C2HNO_rxn4439_R $COMMON --wtile 16 \
        >> rl_runs/followups/qsd_gpu/n17_pr.log 2>&1 < /dev/null & ;;
esac
sleep 3
ps -u fts -o pid,args | grep "qsd_gp[u]" | cut -c1-120

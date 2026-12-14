#!/bin/bash
# Restart this agent's scai7 jobs on GPU 3 with the GPU-assembled H tables (run on scai7).  Lives in a file so
# that pgrep patterns never match the launching shell's own command line.
set -u
cd /xuanwu-tank/east/fts/projects/transition-1x-analysis/ccsd_amplitudes
PY=pretrain/.train_venv/bin/python3
for p in $(pgrep -u fts -f "worker-id s7g3"); do kill "$p"; done
sleep 5
N17="C2HNO_rxn4439_TS C2HNO_rxn4440_TS C2HNO_rxn4441_TS C2HNO_rxn4442_TS C2HNO_rxn4439_P C2HNO_rxn4440_P C2HNO_rxn4441_P C2HNO_rxn4442_P C2HNO_rxn4439_R"
CUDA_VISIBLE_DEVICES=3 OMP_NUM_THREADS=4 setsid nohup $PY -u -m pretrain.rl.reward_queue worker --root rl_queue/k2ft_v1 \
    --worker-id s7g3 --max-norb 16 --kind grad --max-items 6 --wtile 32 >> rl_runs/k2ft_v1_workers/s7g3.log 2>&1 < /dev/null &
CUDA_VISIBLE_DEVICES=3 OMP_NUM_THREADS=4 setsid nohup $PY -u -m pretrain.followups.qsd_gpu --names $N17 \
    --cands runs_ot/energy_tasks/task1_sqd_vs_lin/cands_n17c2hno.pkl rl_runs/gradft_v1_eval/val17_c.pkl \
    --tags truncated cdf_lin label pre4 rl4L rl4n29f gft --alias g100=gft --ceiling rl4n29f --m 100 \
    --res qsd_gpu_n17 >> rl_runs/followups/qsd_gpu/n17.log 2>&1 < /dev/null &
sleep 3
ps -u fts -o pid,args | grep -E "s7g[3]|qsd_gp[u]" | cut -c1-100

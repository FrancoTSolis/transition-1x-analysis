#!/bin/bash
# Amortization data: 12-orbital versions of every molecule with a Hamiltonian, their NOQE model spaces, fitted
# correlators and per-molecule optimized 4-reference ceilings (1 LUCJ layer + final rotations).  scai2 only:
# CPU stages on 12 processes, GPU stages on GPUs 2 3 4 6 (three processes each; the 12-orbital states are tiny).
cd /xuanwu-tank/east/fts/projects/transition-1x-analysis/ccsd_amplitudes
PY=pretrain/.train_venv/bin/python3
export NOQE_V2_SPACE=_a12 OMP_NUM_THREADS=2
LOG=rl_runs/noqe_v2_a12
mkdir -p $LOG
ls rhf_hamiltonians/*.npz | xargs -n1 basename | sed 's/\.npz$//' > $LOG/all.txt
split_names() {   # split_names FILE PARTS -> FILE.0 .. FILE.(PARTS-1), round robin
  awk -v p=$2 -v f=$1 '{print > (f "." (NR-1)%p)}' $1
}
# 1. build (CPU)
$PY -u -m pretrain.followups.noqe_small --names-file $LOG/all.txt --procs 12 > $LOG/build.log 2>&1
# 2. pool + selection (GPU)
split_names $LOG/all.txt 4
i=0
for g in 2 3 4 6; do
  (CUDA_VISIBLE_DEVICES=$g $PY -u -m pretrain.followups.noqe_v2 --stage pool --names $(cat $LOG/all.txt.$i) > $LOG/pool_$i.log 2>&1
   $PY -u -m pretrain.followups.noqe_v2 --stage select --nmax 8 --names $(cat $LOG/all.txt.$i) > $LOG/select_$i.log 2>&1) &
  i=$((i + 1))
done
wait
# 3. fits (CPU): single reference and 4 references, one layer
split_names $LOG/all.txt 12
for i in $(seq 0 11); do
  CUDA_VISIBLE_DEVICES="" $PY -u -m pretrain.followups.noqe_v2 --stage fit --Ns 1 4 --Ls 1 \
    --names $(cat $LOG/all.txt.$i) > $LOG/fit_$i.log 2>&1 &
done
wait
# 4. ceilings (GPU), skipping molecules that already have one
grep -v -x -f <(ls pretrain/opt_true/results/followups/noqe_v2_a12/ | grep "__opt__greedy_dnoci_N4_L1_F.json" | sed 's/__opt__.*//') \
  $LOG/all.txt > $LOG/todo.txt
split_names $LOG/todo.txt 12
i=0
for g in 2 3 4 6; do
  for r in 0 1 2; do
    CUDA_VISIBLE_DEVICES=$g $PY -u -m pretrain.followups.noqe_v2 --stage opt --Ns 4 --Ls 1 --opt-f --maxiter 500 \
      --names $(cat $LOG/todo.txt.$i) > $LOG/opt_$i.log 2>&1 &
    i=$((i + 1))
  done
done
wait

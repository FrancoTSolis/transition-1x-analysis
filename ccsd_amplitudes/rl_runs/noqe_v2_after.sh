#!/bin/bash
# Wait for a job-list process to exit, then continue ceiling runs (350 more L-BFGS steps) on the same GPU:
#   noqe_v2_after.sh PID GPU LOG name:N:L [name:N:L ...]
cd /xuanwu-tank/east/fts/projects/transition-1x-analysis/ccsd_amplitudes
pid=$1; shift
while kill -0 "$pid" 2>/dev/null; do sleep 60; done
EXTRA="--resume --maxiter 350" rl_runs/noqe_v2_jobs.sh "$@"

#!/usr/bin/env python3
"""Two-vector Krylov energies E2 (lowest Ritz value on {psi, H psi}) of policy_dump candidates on one GPU.

Per molecule and tag: E2, the variational energy E1 and both recoveries (E_HF - E)/(E_HF - E_CCSD).  E2 beats
CCSD exactly when its recovery exceeds 100%, so "two Krylov vectors reach CCSD" can be checked without FCI.

    CUDA_VISIBLE_DEVICES=4 python -m pretrain.rl.krylov2_eval --dump rl_runs/k2ft_v1_eval/val17.pkl --out <json>
"""
from __future__ import annotations

import argparse
import json
import pickle
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
ROOT = Path(__file__).resolve().parents[2]


def main():
    import torch
    from ucj_init.lucj_grad_gpu import LUCJGradGPU
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", action="append", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--names", nargs="*", default=None, help="restrict to these molecules")
    args = ap.parse_args()
    by_name = defaultdict(list)
    for f in args.dump:
        for key, n, U, Z, t1 in pickle.load(open(ROOT / f, "rb"))["tasks"]:
            if args.names is None or n in args.names:
                by_name[n].append((key[1], np.asarray(U), np.asarray(Z), np.asarray(t1)))
    per, t0 = {}, time.time()
    for n, items in by_name.items():
        eng = LUCJGradGPU.from_npz(n, ham_dir=ROOT / "rhf_hamiltonians", t1=items[0][3], wtile=32)
        for tag, U, Z, t1 in items:
            W, _, Vh = np.linalg.svd(U)
            k = Z.shape[-1]
            e2, e1 = eng.krylov2_grad_u(list(W @ Vh), Z[:, np.arange(k - 1), np.arange(1, k)],
                                        np.diagonal(Z, axis1=1, axis2=2), want_grad=False)
            per.setdefault(n, {})[tag] = {"E2": e2, "E1": e1, "rec2": eng.corr_pct(e2), "rec1": eng.corr_pct(e1)}
            print(f"  {n:22s} {tag:8s} E2 recovery {eng.corr_pct(e2):7.2f}%  E1 {eng.corr_pct(e1):6.2f}%", flush=True)
        del eng
        torch.cuda.empty_cache()
    out = ROOT / args.out
    out.parent.mkdir(parents=True, exist_ok=True)
    json.dump({"per_molecule": per, "args": vars(args), "wall_s": time.time() - t0}, open(out, "w"), indent=1)
    print(f"-> {args.out} ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact LUCJ energies on one local GPU for pickled candidate tasks (policy_dump format).

Writes the eval_slot_energy JSON layout (per_molecule[name][candidate] = {E, corr_frac}).  One engine per molecule
serves all of its candidates.  Size limit as for pretrain.rl.gpu_energy (norb 16 on 12 GB, 17-18 on 40 GB and up).

    CUDA_VISIBLE_DEVICES=4 python -m pretrain.rl.gpu_eval_dump --dump runs_ot/energy_tasks/x.pkl --out <json>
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
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from pretrain.rl.gpu_energy import LUCJEnergyGPU  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", action="append", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    by_name = defaultdict(list)
    for f in args.dump:
        for key, n, U, Z, t1 in pickle.load(open(ROOT / f, "rb"))["tasks"]:
            by_name[n].append((key[1], np.asarray(U), np.asarray(Z), np.asarray(t1)))
    per, t0 = {}, time.time()
    for n, items in by_name.items():
        eng = LUCJEnergyGPU.from_npz(n, ham_dir=ROOT / "rhf_hamiltonians", device=torch.device("cuda", 0),
                                     dtype=torch.complex64)
        ham = np.load(ROOT / "rhf_hamiltonians" / f"{n}.npz")
        e_hf, e_cc = float(ham["e_hf"]), float(ham["e_ccsd"])
        for tag, U, Z, t1 in items:
            E = float(eng.energy(U, Z, t1=t1, connectivity="square"))
            per.setdefault(n, {})[tag] = {"E": E, "corr_frac": (e_hf - E) / (e_hf - e_cc)}
            print(f"  {n:22s} {tag:10s} corr% {100 * per[n][tag]['corr_frac']:7.2f}", flush=True)
        eng.release()
        del eng
        torch.cuda.empty_cache()
    out = ROOT / args.out
    out.parent.mkdir(parents=True, exist_ok=True)
    json.dump({"per_molecule": per, "args": vars(args), "wall_s": time.time() - t0}, open(out, "w"), indent=1)
    print(f"-> {args.out} ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()

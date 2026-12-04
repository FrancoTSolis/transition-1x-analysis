#!/usr/bin/env python3
"""QSCI with the exact (FCI) ground state as the start, under task1's Lin protocol: does QSCI reward it?

Samples 10^6 configurations from each FCI vector of qsd_fidelity (runs_ot/energy_tasks/qsd_fidelity/fci_vecs),
builds the CI strings with task1's postprocess_seed (same protocols, same seeds and subset draws) and leaves the
sample files in task1's samples/ directory as candidate "fci", so task1's `diag` stage solves them:

    python -m pretrain.followups.qsci_fci_start --seeds 0 1 2 3 4
    python -m pretrain.followups.task1_sqd_lin diag --only-cands fci --protocols lin --threads 4
Per-seed records (distinct configurations, subspace dimensions) go to results/followups/qsd_fidelity/qsci_fci.jsonl.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from pretrain.followups.task1_sqd_lin import SQD, load_ham, postprocess_seed, sample_file, set_threads  # noqa: E402

VECS = ROOT / "runs_ot" / "energy_tasks" / "qsd_fidelity" / "fci_vecs"
OUT = ROOT / "pretrain" / "opt_true" / "results" / "followups" / "qsd_fidelity" / "qsci_fci.jsonl"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2, 3, 4])
    ap.add_argument("--names", nargs="*")
    a = ap.parse_args()
    set_threads(1)
    import ffsim
    for vec in sorted(VECS.glob("*.npy")):
        name = vec.stem
        if a.names and name not in a.names:
            continue
        if time.time() - vec.stat().st_mtime < 120 or not (OUT.parent / f"{name}.json").exists():
            continue
        todo = [s for s in a.seeds if not sample_file(name, "fci", s).exists()]
        if not todo:
            continue
        h = load_ham(name)
        psi = np.load(vec).astype(np.complex128).reshape(-1)
        psi /= np.linalg.norm(psi)
        p = np.abs(psi) ** 2
        ent = float(-(p[p > 0] * np.log(p[p > 0])).sum())
        p_hf = float(p[0])
        del p
        for seed in todo:
            rng = np.random.default_rng(seed)
            samples = ffsim.sample_state_vector(psi, norb=h["norb"], nelec=h["nelec"], shots=SQD["shots_raw"],
                                                seed=rng, bitstring_type=ffsim.BitstringType.INT)
            e_fci = json.load(open(OUT.parent / f"{name}.json"))["e_fci"]
            meta = dict(name=name, cand="fci", seed=seed, e_lucj=e_fci, norm=1.0, entropy=ent, p_hf=p_hf)
            rec = postprocess_seed(np.asarray(samples, dtype=np.int64), rng, meta, h["norb"], h["nelec"])
            with open(OUT, "a") as f:
                f.write(json.dumps(rec) + "\n")
            lp = rec["protocols"]["lin"]
            print(f"  {name:20s} fci s{seed}  p_HF {p_hf:.4f}  uniq 1e5 {lp['n_unique_subset']:6d} / 1e6 "
                  f"{rec['n_unique_1M']:6d}  lin dims {min(lp['dims'])}-{max(lp['dims'])}  ({rec['t_ci']:.0f}s)",
                  flush=True)
        del psi


if __name__ == "__main__":
    main()

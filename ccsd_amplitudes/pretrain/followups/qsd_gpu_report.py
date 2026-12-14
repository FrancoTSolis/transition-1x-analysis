#!/usr/bin/env python3
"""Power-Krylov summary of the GPU Lanczos runs (qsd_gpu.py): per start, the median ground-state fidelity, the
median over molecules of (Krylov error / CCSD error) for K = 1..kmax, and the first K whose median ratio is <= 1
("to CCSD") and whose median error is <= 1.6 mHa ("to chem").

    python -m pretrain.followups.qsd_gpu_report --res qsd_gpu [--res qsd_gpu_n17]
"""
from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

import numpy as np

RESULTS = Path(__file__).resolve().parents[2] / "pretrain" / "opt_true" / "results" / "followups"
ORDER = ["hf", "truncated", "cdf_lin", "label", "pre4", "rl4L", "rl4n29f", "gft", "k2ft", "opt_rl4n29f"]


def first_k(v, thr):
    hit = np.nonzero(v <= thr)[0]
    return int(hit[0]) + 1 if len(hit) else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", nargs="+", default=["qsd_gpu"])
    ap.add_argument("--kmax", type=int, default=8)
    a = ap.parse_args()
    out = {}
    for r in a.res:
        recs = [json.load(open(f)) for f in sorted(glob.glob(str(RESULTS / r / "*.json"))) if "summary" not in f]
        recs = [x for x in recs if "e_fci" in x]
        starts = [s for s in ORDER if all(s in x["starts"] for x in recs)]
        print(f"\n{r}: {len(recs)} molecules ({', '.join(x['name'] for x in recs)})")
        print(f"{'start':12s} {'F med':>6s}  median error/CCSD at K=1..{a.kmax}" + " " * 22 + "to CCSD  to chem")
        out[r] = {"names": [x["name"] for x in recs], "starts": {}}
        for s in starts:
            cc = np.array([x["e_ccsd"] - x["e_fci"] for x in recs])
            err = np.array([np.array(x["starts"][s]["krylov_e"][: a.kmax]) - x["e_fci"] for x in recs])
            rat = np.median(err / cc[:, None], 0)
            med_err = np.median(err, 0) * 1e3
            fid = float(np.median([x["starts"][s]["fidelity"] for x in recs]))
            kc, kq = first_k(rat, 1.0), first_k(med_err, 1.6)
            print(f"{s:12s} {fid:6.3f}  " + " ".join(f"{v:5.2f}" for v in rat) + f"  {kc!s:>7s}  {kq!s:>7s}")
            out[r]["starts"][s] = {"median_fidelity": fid, "median_ratio": rat.tolist(), "median_err_mha": med_err.tolist(),
                                   "k_to_ccsd": kc, "k_to_chem": kq}
        json.dump(out[r], open(RESULTS / r / "summary.json", "w"), indent=1)


if __name__ == "__main__":
    main()

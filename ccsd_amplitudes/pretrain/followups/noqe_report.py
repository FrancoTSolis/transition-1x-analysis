#!/usr/bin/env python3
"""Summary of the NOQE runs (noqe.py): per ground-reference correlator, the median over molecules of
(E - E_FCI) / (E_CCSD - E_FCI) for the single correlated reference and NOQE with 2..R references, the median NOQE
gain in mHa, and the bare-determinant NOCI baseline.

    python -m pretrain.followups.noqe_report
"""
from __future__ import annotations

import glob
import json
from pathlib import Path

import numpy as np

RES = Path(__file__).resolve().parents[2] / "pretrain" / "opt_true" / "results" / "followups" / "noqe"


def main():
    recs = [json.load(open(f)) for f in sorted(glob.glob(str(RES / "*.json"))) if not f.endswith("summary.json")]
    recs = [r for r in recs if r.get("e_fci") is not None]
    print(f"{len(recs)} molecules")
    tags = sorted({t for r in recs for t in r["variants"] if t != "noci"})
    n_ex = min(r["n_ex"] for r in recs)
    cols = ["single"] + [f"noqe{k + 1}" for k in range(1, n_ex + 1)]
    out = {"n_molecules": len(recs), "rows": {}}
    print(f"{'ground corr.':12s} " + " ".join(f"{c:>8s}" for c in cols) + "   NOQE gain (mHa, median)")
    for t in tags:
        rs = [r for r in recs if t in r["variants"]]
        rat = np.array([[(r["variants"][t][c] - r["e_fci"]) / (r["e_ccsd"] - r["e_fci"]) for c in cols] for r in rs])
        gain = np.array([1e3 * (r["variants"][t]["single"] - r["variants"][t][cols[-1]]) for r in rs])
        med = np.median(rat, 0)
        print(f"{t:12s} " + " ".join(f"{v:8.2f}" for v in med) + f"   {np.median(gain):.3f} (max {gain.max():.3f})")
        out["rows"][t] = {"median_ratio": dict(zip(cols, med.tolist())), "median_gain_mha": float(np.median(gain)),
                          "max_gain_mha": float(gain.max()), "n": len(rs)}
    noci = np.array([(r["variants"]["noci"][str(n_ex + 1)] - r["e_fci"]) / (r["e_ccsd"] - r["e_fci"]) for r in recs])
    hf = np.array([(r["e_hf"] - r["e_fci"]) / (r["e_ccsd"] - r["e_fci"]) for r in recs])
    print(f"{'HF':12s} {np.median(hf):8.2f}   NOCI with {n_ex + 1} determinants {np.median(noci):.2f}")
    out["hf_ratio"], out["noci_ratio"] = float(np.median(hf)), float(np.median(noci))
    conv = [m for r in recs for m in r.get("ex_converged", [])]
    print(f"excited references with converged CCSD: {sum(conv)}/{len(conv)} (others: MP2 amplitudes)")
    json.dump(out, open(RES / "summary.json", "w"), indent=1)


if __name__ == "__main__":
    main()

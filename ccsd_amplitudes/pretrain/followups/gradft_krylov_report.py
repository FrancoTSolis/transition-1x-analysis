#!/usr/bin/env python3
"""Krylov comparison on the 9 FCI molecules: the stored rl4n29f / pre4 / optimized-ceiling curves against the
exact-gradient fine-tuned policy (results/followups/qsd_gradft, tag gft).

Per Krylov dimension K: median over molecules of (Krylov energy error / own CCSD error); "vectors to CCSD" is the
first K whose median ratio is <= 1, "to chem. acc." the first K whose median error is <= 1.6 mHa.

    python -m pretrain.followups.gradft_krylov_report
"""
from __future__ import annotations

import glob
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
B = ROOT / "pretrain" / "opt_true" / "results" / "followups"
CHEM_MHA = 1.6


def curves(src, tag, names, kmax):
    rat, err, fid = [], [], []
    for n in names:
        f = B / src / f"{n}.json"
        if not f.exists():
            return None
        d = json.load(open(f))
        s = d["starts"].get(tag)
        if s is None or len(s.get("krylov_err_mha", [])) < kmax:
            return None
        cc = 1e3 * (d["e_ccsd"] - d["e_fci"])
        e = np.array(s["krylov_err_mha"][:kmax])
        rat.append(e / cc)
        err.append(e)
        fid.append(s["fidelity"])
    return np.array(rat), np.array(err), np.array(fid)


def first_k(v, thr):
    hit = np.nonzero(v <= thr)[0]
    return int(hit[0]) + 1 if len(hit) else None


def main():
    names = sorted(Path(f).stem for f in glob.glob(str(B / "qsd_ceiling" / "*.json")))
    done = [n for n in names if (B / "qsd_gradft" / f"{n}.json").exists()
            and len(json.load(open(B / "qsd_gradft" / f"{n}.json"))["starts"].get("gft", {}).get("krylov_err_mha", [])) >= 8]
    print(f"{len(done)}/{len(names)} molecules with gft Krylov curves")
    kmax = 8
    rows = [("pre4", "qsd_fidelity", "pre4"), ("rl4n29f", "qsd_fidelity", "rl4n29f"), ("gradft", "qsd_gradft", "gft"),
            ("L-BFGS 300", "qsd_ceiling", "opt_rl4n29f")]
    out = {"names": done, "kmax": kmax, "rows": {}}
    print(f"{'start':11s} {'F med':>6s}  median err/CCSD at K=1..{kmax}" + " " * 30 + "  to CCSD  to chem")
    for label, src, tag in rows:
        c = curves(src, tag, done, kmax)
        if c is None:
            print(f"{label:11s} (missing)")
            continue
        rat, err, fid = c
        mr, me = np.median(rat, 0), np.median(err, 0)
        kc, kq = first_k(mr, 1.0), first_k(me, CHEM_MHA)
        print(f"{label:11s} {np.median(fid):6.3f}  " + " ".join(f"{v:5.2f}" for v in mr) + f"  {kc!s:>7s}  {kq!s:>7s}")
        out["rows"][label] = {"median_fidelity": float(np.median(fid)), "median_ratio": mr.tolist(),
                              "median_err_mha": me.tolist(), "k_to_ccsd": kc, "k_to_chem": kq,
                              "ratio_k2_per_molecule": rat[:, 1].tolist()}
    if len(done) == len(names):
        json.dump(out, open(B / "qsd_gradft" / "summary.json", "w"), indent=1)
        print(f"-> {B / 'qsd_gradft' / 'summary.json'}")


if __name__ == "__main__":
    main()

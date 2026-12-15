#!/usr/bin/env python3
"""NOQE with learned correlators vs the other NOQE variants on the FCI molecules, in units of the CCSD error
((E - E_FCI) / (E_CCSD - E_FCI)):
  label excited    noqe.py: ground = rl4n29f network, excited references = label-type fits of their CCSD/MP2 t2
  network <tag>    noqe_ft --eval: every reference's correlator from the policy <tag> (zero-shot or NOQE-trained)
  optimized        noqe_opt.py: all correlators optimized per molecule for the NOQE energy (transition states)
  single           the ground reference alone (LUCJ energy) of each variant

    python -m pretrain.followups.noqe_ft_report --eval-json pretrain/opt_true/results/followups/noqe_ft/fci9.json
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FOL = ROOT / "pretrain" / "opt_true" / "results" / "followups"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eval-json", required=True)
    a = ap.parse_args()
    ev = json.load(open(ROOT / a.eval_json))["per_molecule"]
    tags = sorted({t for v in ev.values() for t in v})
    rows, out = [], {}
    for n in sorted(ev):
        fid = json.load(open(FOL / "qsd_fidelity" / f"{n}.json"))
        e_fci, e_cc = fid["e_fci"], fid["e_ccsd"]
        r = lambda E: (E - e_fci) / (e_cc - e_fci)  # noqa: E731
        rec = {"single_rl4n29f": r(fid["starts"]["rl4n29f"]["e_start"])}
        nq = FOL / "noqe" / f"{n}.json"
        if nq.exists():
            v = json.load(open(nq))["variants"]["rl4n29f"]
            rec["label_excited"] = r(v["noqe4"])
        for t in tags:
            rec[f"{t}"] = r(ev[n][t]["E"])
            rec[f"{t}_single"] = r(ev[n][t]["E_single"])
        op = FOL / "noqe_opt" / f"{n}__rl4n29f.json"
        if op.exists():
            rec["optimized"] = r(json.load(open(op))["e_noqe_opt"])
        out[n] = rec
        rows.append((n, rec))
    cols = ["single_rl4n29f", "label_excited"] + [c for t in tags for c in (f"{t}_single", t)] + ["optimized"]
    print(f"{'molecule':20s} " + " ".join(f"{c[:14]:>14s}" for c in cols))
    for n, rec in rows:
        print(f"{n:20s} " + " ".join(f"{rec[c]:14.2f}" if c in rec else f"{'-':>14s}" for c in cols))
    med = {c: float(np.median([rec[c] for _, rec in rows if c in rec])) for c in cols if any(c in rec for _, rec in rows)}
    ts = [rec for n, rec in rows if n.endswith("_TS")]
    med_ts = {c: float(np.median([rec[c] for rec in ts if c in rec])) for c in cols if any(c in rec for rec in ts)}
    print(f"{'median (all)':20s} " + " ".join(f"{med[c]:14.2f}" if c in med else f"{'-':>14s}" for c in cols))
    print(f"{'median (TS)':20s} " + " ".join(f"{med_ts[c]:14.2f}" if c in med_ts else f"{'-':>14s}" for c in cols))
    json.dump({"per_molecule": out, "median_all": med, "median_ts": med_ts}, open(FOL / "noqe_ft" / "summary.json", "w"),
              indent=1)


if __name__ == "__main__":
    main()

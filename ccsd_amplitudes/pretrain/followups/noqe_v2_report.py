#!/usr/bin/env python3
"""Tables of the NOQE v2 study (noqe_v2.py): proxy model spaces, fitted correlators, optimized ceilings.

All energies as error / CCSD error (FCI reference), medians over the 9 FCI molecules and over their 4 TSs.

    python -m pretrain.followups.noqe_v2_report
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from pretrain.followups.noqe_v2 import MODES, RES  # noqa: E402

NAMES = (ROOT / "pretrain" / "rl" / "small_val.txt").read_text().split()
TS = [n for n in NAMES if n.endswith("_TS")]
OLD = ROOT / "pretrain" / "opt_true" / "results" / "followups"


def short(name):
    formula, rxn, _ = name.split("_")
    return f"{formula}_{rxn[3:]}"


def med(xs):
    xs = [x for x in xs if x is not None]
    return float(np.median(xs)) if xs else float("nan")


def proxies():
    out = {}
    for name in NAMES:
        p = RES / f"{name}__select.json"
        if not p.exists():
            continue
        r = json.load(open(p))
        ratio = lambda E: (E - r["e_fci"]) / (r["e_ccsd"] - r["e_fci"])  # noqa: E731
        row = {f"single_{m}": ratio(r["single"][m]) for m in MODES}
        for key in ("t2", "greedy_dnoci"):
            for s in r["sets"][key]:
                if s["n"] in (2, 4, 8, 16):
                    for m in MODES:
                        row[f"{key}_N{s['n']}_{m}"] = ratio(s[m])
        g4 = {tuple(x) for x in next(s for s in r["sets"]["greedy_dnoci"] if s["n"] == 4)["pairs"]}
        t4 = {tuple(x) for x in next(s for s in r["sets"]["t2"] if s["n"] == 4)["pairs"]}
        row["same_N4_as_t2"] = len(g4 & t4)
        out[name] = row
    return out


def evals():
    out = {}
    for name in NAMES:
        p = RES / f"{name}__eval.json"
        if p.exists():
            out[name] = {k: v["ratio"] for k, v in json.load(open(p))["rows"].items()}
    return out


def ceilings():
    out = {}
    for name in TS:
        for p in sorted(RES.glob(f"{name}__opt__*.json")):
            r = json.load(open(p))
            key = p.stem.split("__opt__")[1]
            out.setdefault(name, {})[key] = dict(start=r["ratio_start"], opt=r["ratio_opt"], evals=r["n_evals"],
                                                 weights=r.get("weights"))
    return out


def old_numbers():
    noqe = json.load(open(OLD / "noqe" / "summary.json"))["rows"]
    old_opt = {}
    for name in TS:
        p = OLD / "noqe_opt" / f"{name}__rl4n29f.json"
        if p.exists():
            r = json.load(open(p))
            ratio = lambda E: (E - r["e_fci"]) / (r["e_ccsd"] - r["e_fci"])  # noqa: E731
            old_opt[name] = dict(noqe4_opt=ratio(r["e_noqe_opt"]), single_opt=ratio(r["e_single_opt"]))
    return noqe, old_opt


def main():
    P, E, C = proxies(), evals(), ceilings()
    noqe_old, opt_old = old_numbers()
    print("== proxies (first-order dressings, sigma 1.0): median over", len(P), "molecules")
    for col in ["single_noci", "single_rs2", "single_rs3", "single_dnoci"] + \
            [f"{k}_N{n}_{m}" for k in ("t2", "greedy_dnoci") for n in (4, 8, 16) for m in ("rs3", "dnoci")]:
        print(f"  {col:26s} all {med([r.get(col) for r in P.values()]):6.2f}   TS {med([P[n].get(col) for n in TS if n in P]):6.2f}")
    print("  greedy N=4 sets sharing pairs with the |t2| top 3: " +
          " ".join(f"{short(n)}_{n.split('_')[-1]}:{r['same_N4_as_t2']}" for n, r in P.items()))
    print("\n== fitted correlators, exact NOQE: median (all / TS)")
    keys = sorted({k for r in E.values() for k in r})
    for k in keys:
        print(f"  {k:36s} {med([r.get(k) for r in E.values()]):6.2f} / {med([E[n].get(k) for n in TS if n in E]):6.2f}")
    print("  old NOQE (paired doubles from CCSD/MP2, unprojected): network ground, 4 refs "
          f"{noqe_old['rl4n29f']['median_ratio']['noqe4']:.2f} (all 9); label ground {noqe_old['label']['median_ratio']['noqe4']:.2f}")
    print("\n== optimized ceilings (4 TS)")
    keys = sorted({k for r in C.values() for k in r})
    for k in keys:
        vals = [C[n][k]["opt"] for n in TS if n in C and k in C[n]]
        print(f"  {k:28s} " + "  ".join(f"{short(n)}:{C[n][k]['opt']:.2f}({C[n][k]['evals']})" for n in TS
                                         if n in C and k in C[n]) + f"   median {med(vals):.2f} (n={len(vals)})")
    print("  old: single 2-layer LUCJ (F fixed) " + "  ".join(f"{short(n)}:{v['single_opt']:.2f}" for n, v in opt_old.items()) +
          f"   median {med([v['single_opt'] for v in opt_old.values()]):.2f}")
    print("  old: NOQE 4 refs, 2 layers (F fixed) " + "  ".join(f"{short(n)}:{v['noqe4_opt']:.2f}" for n, v in opt_old.items()) +
          f"   median {med([v['noqe4_opt'] for v in opt_old.values()]):.2f}")
    json.dump(dict(proxies=P, evals=E, ceilings=C, old_opt=opt_old), open(RES / "summary.json", "w"), indent=1)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Held-out evaluation of ordering selection at matched LUCJ cost.

Methods (LUCJ calls needed to choose):
  identity (0), random library ordering (1), best of k random (k),
  best heuristic (23 distinct), library best (400),
  scorer reranking the library (0), scorer exhaustive argmax (0, rescored),
  scorer exhaustive top-k verified by LUCJ (k).

Library-based methods use the stored labels. Exhaustive picks use the LUCJ
rescores from rescore.py. Confidence intervals: bootstrap over reactions
(the test split has only 9), since neighbouring NEB images are correlated.

Run:  python evaluate.py --runs runs/heavy-hex_full_s0 runs/square_full_s0 \
          --rescore rescore_test_full.json --split test
"""
import argparse
import json
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np


def bootstrap_ci(values, groups, n=2000, seed=0):
    """Mean with a 95% CI from resampling whole reactions."""
    rng = np.random.default_rng(seed)
    uniq = np.unique(groups)
    by = {g: values[groups == g] for g in uniq}
    means = []
    for _ in range(n):
        pick = rng.choice(uniq, len(uniq), replace=True)
        means.append(np.mean(np.concatenate([by[g] for g in pick])))
    return float(np.mean(values)), float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="+", required=True)
    ap.add_argument("--rescore", default=None)
    ap.add_argument("--split", default="test")
    ap.add_argument("--data", default="/tmp/oo/consolidated.h5")
    ap.add_argument("--out", default="eval_results.json")
    args = ap.parse_args()
    rng = np.random.default_rng(0)

    with h5py.File(args.data, "r") as h:
        fam = h["family"][0]
        reaction = np.array([r.decode() for r in h["reaction"][:]])
        formula = np.array([f.decode() for f in h["formula"][:]])
    rand_slots, heur_slots = np.where(fam == 1)[0], np.where(fam == 0)[0]

    resc = None
    if args.rescore:
        resc = defaultdict(dict)
        for (name, topo, method, order, seed), v in json.load(open(args.rescore))["raw"]:
            if int(seed) == -1:
                resc[(topo, method)][name] = v

    results = {}
    for run in args.runs:
        run = Path(run)
        d = np.load(run / f"exhaustive_{args.split}.npz", allow_pickle=True)
        topo = "heavy-hex" if run.name.startswith("heavy-hex") else "square"
        y = d["lib_pct"].astype(np.float64)
        names = np.array([n.decode() if isinstance(n, bytes) else str(n) for n in d["names"]])
        rx = reaction[d["idx"]]
        yf = np.where(np.isnan(y), -np.inf, y)
        n = len(y)
        best = yf.max(1)
        ident = y[:, 0]
        ar = np.arange(n)

        picks = {
            "identity (0 calls)": ident,
            "random library ordering (1)": y[ar, rng.integers(0, 400, n)],
        }
        for k in (10, 125):
            draws = [np.max(yf[ar[:, None], rng.choice(rand_slots, (n, k), replace=True)
                               if k > len(rand_slots) else
                               np.stack([rng.choice(rand_slots, k, replace=False)
                                         for _ in range(n)])], 1) for _ in range(5)]
            picks[f"best of {k} random ({k})"] = np.mean(draws, 0)
        picks["best heuristic (23)"] = yf[:, heur_slots].max(1)
        sc = np.where(np.isnan(y), -np.inf, d["lib_score"])
        picks["scorer, rerank library (0)"] = y[ar, sc.argmax(1)]
        picks["library best (400)"] = best

        if resc is not None:
            for k in (1, 3, 5, 10):
                vals = []
                ok = True
                for nm in names:
                    v = [resc[(topo, f"{run.name}:top{j}")].get(nm) for j in range(1, k + 1)]
                    if any(x is None for x in v):
                        ok = False
                        break
                    vals.append(np.nanmax(v))
                if ok:
                    label = ("scorer, exhaustive argmax (0)" if k == 1
                             else f"scorer, exhaustive top-{k} + LUCJ ({k})")
                    picks[label] = np.array(vals)

        print(f"\n[{topo}] {run.name}: {n} {args.split} geometries, "
              f"{len(np.unique(rx))} reactions, formulas {sorted(set(formula[d['idx']]))}")
        print(f"  {'method (LUCJ calls to choose)':44s} {'mean pct [95% CI over reactions]':>34s} "
              f"{'regret':>7s} {'>identity':>9s}")
        res = {}
        for m, v in picks.items():
            mu, lo, hi = bootstrap_ci(v, rx)
            reg = float(np.mean(best - v))
            beat = float(np.mean(v > ident + 1e-9))
            res[m] = dict(mean=mu, ci=[lo, hi], regret=reg, beats_identity=beat)
            print(f"  {m:44s} {mu:8.2f} [{lo:6.2f}, {hi:6.2f}]           "
                  f"{reg:7.2f} {100 * beat:8.1f}%")
        # per-reaction view for the scorer vs identity / best heuristic
        key = "scorer, exhaustive argmax (0)" if "scorer, exhaustive argmax (0)" in picks \
            else "scorer, rerank library (0)"
        per = {}
        for r in np.unique(rx):
            mk = rx == r
            per[r] = dict(n=int(mk.sum()), identity=float(np.mean(ident[mk])),
                          best_heuristic=float(np.mean(picks["best heuristic (23)"][mk])),
                          scorer=float(np.mean(picks[key][mk])),
                          library_best=float(np.mean(best[mk])))
        print(f"  per reaction ({key}):")
        for r, v in per.items():
            print(f"    {r:9s} n={v['n']:4d}  identity {v['identity']:6.1f}  "
                  f"best heur {v['best_heuristic']:6.1f}  scorer {v['scorer']:6.1f}  "
                  f"library best {v['library_best']:6.1f}")
        results[run.name] = dict(topo=topo, methods=res, per_reaction=per)
    json.dump(results, open(args.out, "w"), indent=1)
    print(f"\nsaved {args.out}")


if __name__ == "__main__":
    main()

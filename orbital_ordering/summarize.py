#!/usr/bin/env python3
"""Final comparison table from rescore.py output (held-out test formulas).

Every method is measured on the same geometries with the same yardsticks:
  orig    pct_ccsd in the original MO basis (what the stored labels use)
  robust  mean over the original and the relabeled MO bases; does not reward
          picks that were selected on optimizer luck
  calls   LUCJ evaluations needed to choose the ordering (verification of a
          single model pick is not counted; it is one more call for everyone)
95% CIs: bootstrap over reactions (test has 9). Also: share of geometries
where the method beats identity under the robust metric.

Run:  python summarize.py rescore_test_full.json --out summary_test.json
"""
import argparse
import json
from collections import defaultdict

import h5py
import numpy as np

CALLS = {"identity": 0, "random": 1, "best_of_10_random": 10, "best_heuristic": 23,
         "best_of_125_random": 125, "library_best": 400}


def boot(v, groups, n=2000, seed=0):
    rng = np.random.default_rng(seed)
    uniq = np.unique(groups)
    by = {g: v[groups == g] for g in uniq}
    m = [np.mean(np.concatenate([by[g] for g in rng.choice(uniq, len(uniq))]))
         for _ in range(n)]
    return float(np.mean(v)), float(np.quantile(m, 0.025)), float(np.quantile(m, 0.975))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rescore")
    ap.add_argument("--data", default="/tmp/oo/consolidated.h5")
    ap.add_argument("--out", default="summary_test.json")
    args = ap.parse_args()

    with h5py.File(args.data, "r") as h:
        rxn = {n.decode(): r.decode() for n, r in zip(h["name"][:], h["reaction"][:])}

    raw = json.load(open(args.rescore))["raw"]
    val = defaultdict(lambda: defaultdict(dict))        # (topo, method) -> name -> seed -> v
    for (name, topo, method, order, seed), v in raw:
        val[(topo, method)][name][int(seed)] = v

    out = {}
    for topo in ("heavy-hex", "square"):
        methods = sorted(m for t, m in val if t == topo)
        names = sorted(set.intersection(*[set(val[(topo, m)]) for m in methods]))
        groups = np.array([rxn[n] for n in names])

        def arr(m, robust):
            d = val[(topo, m)]
            if robust:
                return np.array([np.nanmean(list(d[n].values())) for n in names])
            return np.array([d[n][-1] for n in names])

        rows = {}
        ident_r = arr("identity", True)
        for m in methods:
            o, r = arr(m, False), arr(m, True)
            rows[m] = dict(orig=boot(o, groups), robust=boot(r, groups),
                           beats_identity_robust=float(np.mean(r > ident_r + 1e-9)),
                           calls=CALLS.get(m, 0))
        # model top-k verified by LUCJ: choose by the original-basis value among the
        # first k proposals (k calls), then measure that choice robustly
        for run in sorted({m.split(":")[0] for m in methods if ":top" in m}):
            ks = sorted(int(m.split(":top")[1]) for m in methods
                        if m.startswith(run + ":top"))
            for k in ks:
                if k == 1:
                    continue
                cand = [f"{run}:top{j}" for j in range(1, k + 1)]
                o = np.stack([arr(c, False) for c in cand], 1)
                r = np.stack([arr(c, True) for c in cand], 1)
                pick = np.nanargmax(o, 1)
                oo, rr = o[np.arange(len(o)), pick], r[np.arange(len(r)), pick]
                rows[f"{run}:top{k}+LUCJ"] = dict(
                    orig=boot(oo, groups), robust=boot(rr, groups),
                    beats_identity_robust=float(np.mean(rr > ident_r + 1e-9)), calls=k)
        out[topo] = dict(n_geometries=len(names), n_reactions=int(len(np.unique(groups))),
                         methods=rows)

        print(f"\n[{topo}] {len(names)} test geometries, {len(np.unique(groups))} reactions")
        print(f"  {'method':42s} {'calls':>5s}  {'orig mean [95% CI]':>22s}  "
              f"{'robust mean [95% CI]':>22s}  {'>id':>5s}")
        for m, v in sorted(rows.items(), key=lambda kv: (kv[1]["calls"], kv[0])):
            o, r = v["orig"], v["robust"]
            print(f"  {m:42s} {v['calls']:5d}  {o[0]:6.2f} [{o[1]:6.2f},{o[2]:6.2f}]  "
                  f"{r[0]:6.2f} [{r[1]:6.2f},{r[2]:6.2f}]  {100 * v['beats_identity_robust']:4.0f}%")
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\nsaved {args.out}")


if __name__ == "__main__":
    main()

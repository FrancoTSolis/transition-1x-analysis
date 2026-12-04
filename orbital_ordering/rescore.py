#!/usr/bin/env python3
"""Rescore chosen orderings with LUCJ: the scorer's picks and the baselines.

For each geometry in the evaluation set and each method's chosen ordering,
compute the true pct_ccsd
  - in the original MO basis (comparable with the library labels), and
  - optionally under R physically equivalent MO relabelings; their mean is a
    noise-robust quality that does not reward lucky optimizer minima.

Methods per topology:
  identity, best_heuristic (oracle over 23 LUCJ calls), library_best (oracle,
  400 calls), random (one random library ordering), and model top-k from each
  exhaustive_<split>.npz given on the command line.

Run:  .venv/bin/python rescore.py runs/heavy-hex_full_s0/exhaustive_test.npz ... \
          --n-geoms 600 --relabel 3 --topk 5 --workers 44
"""
import argparse
import json
import time
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np

import lucj_eval as L

_IDX = None


def _init():
    global _IDX
    _IDX = L.name_index()


def work(job):
    """One geometry in one MO basis: evaluate all requested orderings."""
    from fast_lucj import Geometry

    (name, seed), items = job
    geo = Geometry(L.relabel(L.load_chemistry(_IDX[name], name), seed))
    out = []
    for topo, method, order in items:
        try:
            v = geo.pct(order, topo)
        except Exception:                        # noqa: BLE001
            v = float("nan")
        out.append(((name, topo, method, order, seed), v))
    return out


def main():
    import h5py

    ap = argparse.ArgumentParser()
    ap.add_argument("exhaustive", nargs="+")
    ap.add_argument("--data", default="/tmp/oo/consolidated.h5")
    ap.add_argument("--n-geoms", type=int, default=600)
    ap.add_argument("--relabel", type=int, default=0)
    ap.add_argument("--topk", type=int, default=1)
    ap.add_argument("--workers", type=int, default=44)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="rescore_results.json")
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    with h5py.File(args.data, "r") as h:
        fam = h["family"][0]
    heur_slots = np.where(fam == 0)[0]
    rand_slots = np.where(fam == 1)[0]

    ex = {}
    for p in args.exhaustive:
        # materialize: NpzFile re-reads the array from the zip on every access
        d = dict(np.load(p, allow_pickle=True))
        run = Path(p).parent.name                      # e.g. heavy-hex_full_s0
        topo = "heavy-hex" if run.startswith("heavy-hex") else "square"
        ex[run] = (topo, d)

    # common evaluation geometries: same subsample for every method
    first = next(iter(ex.values()))[1]
    all_names = [n.decode() if isinstance(n, bytes) else str(n) for n in first["names"]]
    pick = np.sort(rng.choice(len(all_names), min(args.n_geoms, len(all_names)),
                              replace=False))
    names = [all_names[i] for i in pick]
    seeds = [-1] + [int(rng.integers(1 << 30)) for _ in range(args.relabel)]

    tasks, library = [], {}
    for run, (topo, d) in ex.items():
        dn = [n.decode() if isinstance(n, bytes) else str(n) for n in d["names"]]
        pos = {n: i for i, n in enumerate(dn)}
        for name in names:
            g = pos[name]
            y = d["lib_pct"][g]
            lo = d["lib_order"][g]
            yf = np.where(np.isnan(y), -np.inf, y)
            r10 = rng.choice(rand_slots, 10, replace=False)
            base = {
                "identity": 0,
                "best_heuristic": int(heur_slots[np.argmax(yf[heur_slots])]),
                "library_best": int(np.argmax(yf)),
                "random": int(rng.integers(400)),
                "best_of_10_random": int(r10[np.argmax(yf[r10])]),
                "best_of_125_random": int(rand_slots[np.argmax(yf[rand_slots])]),
                f"{run}:rerank_library": int(np.argmax(np.where(np.isnan(y), -np.inf,
                                                                d["lib_score"][g]))),
            }
            for m, slot in base.items():
                key = (name, topo, m)
                if key in library:
                    continue
                library[key] = float(y[slot])
                for s in seeds:
                    tasks.append((name, topo, m, tuple(int(v) for v in lo[slot]), s))
            for k in range(args.topk):
                m = f"{run}:top{k + 1}"
                for s in seeds:
                    tasks.append((name, topo, m,
                                  tuple(int(v) for v in d["topk_order"][g, k]), s))

    # one job per (geometry, MO basis): the initial guess and Hamiltonian are
    # built once and reused for every ordering of that geometry
    jobs = defaultdict(list)
    for name, topo, m, order, s in tasks:
        jobs[(name, s)].append((topo, m, order))
    jobs = list(jobs.items())
    print(f"{len(tasks)} LUCJ evaluations in {len(jobs)} jobs: {len(names)} geometries, "
          f"{len(seeds)} bases, {len(ex)} model runs", flush=True)

    t0 = time.time()
    res = {}
    with Pool(args.workers, initializer=_init) as pool:
        for i, out in enumerate(pool.imap_unordered(work, jobs, chunksize=1)):
            for task, val in out:
                res[task] = val
            if (i + 1) % 200 == 0:
                print(f"  {i + 1}/{len(jobs)} jobs ({time.time() - t0:.0f}s)", flush=True)

    per = defaultdict(lambda: defaultdict(dict))          # (topo, method) -> name -> seed -> v
    for (name, topo, m, order, s), v in res.items():
        per[(topo, m)][name][s] = v
    summary = {}
    for (topo, m), d in sorted(per.items()):
        orig = np.array([d[n][-1] for n in names if n in d])
        robust = np.array([np.nanmean(list(d[n].values())) for n in names if n in d])
        summary[f"{topo} | {m}"] = dict(orig_mean=float(np.nanmean(orig)),
                                        robust_mean=float(np.nanmean(robust)), n=len(orig))
    # model top-k: best of the first k (k LUCJ calls), original basis
    for run, (topo, d) in ex.items():
        for k in range(1, args.topk + 1):
            vals = []
            for n in names:
                v = [per[(topo, f"{run}:top{j}")][n][-1] for j in range(1, k + 1)]
                vals.append(np.nanmax(v))
            summary[f"{topo} | {run}:best_of_top{k}"] = dict(orig_mean=float(np.mean(vals)),
                                                             n=len(vals))
    json.dump({"summary": summary, "library_labels": {"|".join(k): v for k, v in library.items()},
               "raw": [[list(map(str, k[:3])) + [list(k[3]), k[4]], v] for k, v in res.items()]},
              open(args.out, "w"))
    print(f"\n{'method':52s} {'orig':>7s} {'robust':>7s}")
    for k, v in summary.items():
        rb = f"{v['robust_mean']:7.2f}" if "robust_mean" in v else "      -"
        print(f"{k:52s} {v['orig_mean']:7.2f} {rb}")
    print(f"\nsaved {args.out} ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Label-noise floor from the compressed-DF optimizer.

The labels come from an L-BFGS fit whose parameterization depends on the MO
basis. Relabeling MOs within the occupied and within the virtual block is a
physically exact symmetry, yet it can move the optimizer to another local
minimum. For sampled geometries and orderings, recompute pct_ccsd under the
original labeling and under R random relabelings:

  - per-ordering spread across relabelings      (label noise, pct points)
  - Spearman rank correlation across orderings  (ranking stability)
  - does the library-best ordering stay on top?

Run:  .venv/bin/python noise_floor.py --n-systems 60 --workers 40
"""
import argparse
import glob
import json
import time
from multiprocessing import Pool

import numpy as np

TOPOS = ("heavy-hex", "square")


def pct_for(args):
    """Worker: recompute one (geometry, ordering, topology, relabeling) label."""
    import ffsim
    import h5py

    path, name, oi, topo, perm_seed = args
    with h5py.File(path, "r") as f:
        g = f["orbital_ordering"][name]
        ch, tg = g["chemistry"], g["results"][topo]
        t1, t2 = ch["t1"][:], ch["t2"][:]
        h1, h2 = ch["one_body"][:], ch["two_body"][:]
        core = float(ch.attrs["core_energy"])
        e_hf, e_ccsd = float(ch.attrs["e_hf"]), float(ch.attrs["e_ccsd"])
        paa = [tuple(map(int, q)) for q in tg["pairs_aa"][oi]]
        pab = [tuple(map(int, q)) for q in tg["pairs_ab"][oi]]
    nocc, nvirt = t1.shape
    norb, nelec = nocc + nvirt, (nocc, nocc)
    if perm_seed >= 0:
        rng = np.random.default_rng(perm_seed)
        po, pv = rng.permutation(nocc), rng.permutation(nvirt)
        p = np.concatenate([po, nocc + pv])
        t1, t2 = t1[np.ix_(po, pv)], t2[np.ix_(po, po, pv, pv)]
        h1, h2 = h1[np.ix_(p, p)], h2[np.ix_(p, p, p, p)]
    op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(
        t2, t1=t1, n_reps=1, interaction_pairs=(paa, pab),
        optimize=True, regularization=0.01)
    ham = ffsim.MolecularHamiltonian(h1, h2, core)
    vec = ffsim.apply_unitary(ffsim.hartree_fock_state(norb, nelec), op, norb, nelec)
    e = float(np.real(np.vdot(vec, ffsim.linear_operator(ham, norb=norb, nelec=nelec) @ vec)))
    return args, 100.0 * (e_hf - e) / (e_hf - e_ccsd)


def spearman(a, b):
    ra, rb = np.argsort(np.argsort(a)), np.argsort(np.argsort(b))
    return float(np.corrcoef(ra, rb)[0, 1])


def main():
    import h5py

    ap = argparse.ArgumentParser()
    ap.add_argument("--n-systems", type=int, default=60)
    ap.add_argument("--n-orderings", type=int, default=16)
    ap.add_argument("--n-relabel", type=int, default=3)
    ap.add_argument("--workers", type=int, default=40)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    files = sorted(glob.glob("data_raw/t1x_*.h5"))
    picks = []                                   # (path, name)
    for path in rng.choice(files, args.n_systems, replace=False):
        with h5py.File(path, "r") as f:
            names = list(f["orbital_ordering"].keys())
        picks.append((str(path), str(rng.choice(names))))

    tasks, stored, seeds_of = [], {}, {}
    for path, name in picks:
        with h5py.File(path, "r") as f:
            rs = f["orbital_ordering"][name]["results"]
            pct = {t: rs[t]["pct_ccsd"][:] for t in TOPOS}
        # one shared set of relabelings per geometry, so every ordering of that
        # geometry is re-evaluated in the same relabeled MO basis
        seeds = [-1] + [int(rng.integers(1 << 30)) for _ in range(args.n_relabel)]
        seeds_of[name] = seeds
        for topo in TOPOS:
            p = pct[topo]
            fixed = [0, int(np.nanargmax(p)), int(np.nanargmin(p))]
            rest = [i for i in rng.permutation(400) if i not in fixed]
            ois = fixed + rest[: args.n_orderings - len(fixed)]
            stored[(name, topo)] = {oi: float(p[oi]) for oi in ois}
            for oi in ois:
                for seed in seeds:
                    tasks.append((path, name, oi, topo, seed))
    print(f"{len(tasks)} LUCJ evaluations over {len(picks)} geometries", flush=True)

    t0 = time.time()
    results = {}
    with Pool(args.workers) as pool:
        for k, (a, val) in enumerate(pool.imap_unordered(pct_for, tasks, chunksize=2)):
            results[a] = val
            if (k + 1) % 1000 == 0:
                print(f"  {k + 1}/{len(tasks)} ({time.time() - t0:.0f}s)", flush=True)

    json.dump([[list(map(str, k)), v] for k, v in results.items()],
              open("noise_floor_raw.json", "w"))

    report = {}
    for topo in TOPOS:
        repro, spread, rho, best_kept, within_sd = [], [], [], [], []
        for path, name in picks:
            ois = list(stored[(name, topo)])
            table = {}                            # oi -> {seed: pct}
            for (pp, nn, oi, tt, seed), val in results.items():
                if nn == name and tt == topo:
                    table.setdefault(oi, {})[seed] = val
            seeds = seeds_of[name][1:]
            orig = np.array([table[oi][-1] for oi in ois])
            rel = np.array([[table[oi][s] for s in seeds] for oi in ois])  # (K, R)
            repro += list(orig - np.array([stored[(name, topo)][oi] for oi in ois]))
            spread += list(np.max(np.c_[orig, rel], 1) - np.min(np.c_[orig, rel], 1))
            rho += [spearman(orig, rel[:, r]) for r in range(rel.shape[1])]
            ib = 1                                # library-best slot
            best_kept += [float(np.argmax(rel[:, r]) == ib) for r in range(rel.shape[1])]
            within_sd.append(float(np.std(orig)))
        report[topo] = dict(
            reproduction_abs_err_median=float(np.median(np.abs(repro))),
            reproduction_abs_err_max=float(np.max(np.abs(repro))),
            relabel_spread_median=float(np.median(spread)),
            relabel_spread_p90=float(np.quantile(spread, 0.9)),
            within_system_sd_median=float(np.median(within_sd)),
            spearman_orig_vs_relabel_median=float(np.median(rho)),
            spearman_orig_vs_relabel_p10=float(np.quantile(rho, 0.1)),
            library_best_still_best_frac=float(np.mean(best_kept)),
        )
        print(f"\n[{topo}]")
        for k, v in report[topo].items():
            print(f"  {k:38s} {v:8.3f}")
    json.dump(report, open("noise_floor.json", "w"), indent=1)
    print(f"\ntotal {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()

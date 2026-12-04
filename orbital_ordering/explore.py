#!/usr/bin/env python3
"""First-pass analysis of the consolidated orbital-ordering data.

1. Sanity: reproduce Brandon's summary statistics.
2. Where is the signal? Within each geometry, Spearman correlation between
   pct_ccsd over the 400 orderings and simple "captured coupling" scores,
   computed either in Jastrow-mode space (the space the mask lives in) or in
   MO space (how the existing heuristics were built).
3. Zero-cost baseline: rerank the library by the mode-space score and keep
   the top pick; compare with identity, random, best heuristic, library best
   on held-out formulas.
4. How common are near-degenerate Jastrow modes?

Run:  python3 explore.py
"""
import json

import h5py
import numpy as np

TOPOS = ("heavy-hex", "square")
AB_SITES = {"heavy-hex": [0, 4], "square": list(range(8))}


def row_spearman(x, y):
    """Spearman correlation per row of two (N, K) arrays."""
    rx = np.argsort(np.argsort(x, 1), 1).astype(np.float64)
    ry = np.argsort(np.argsort(y, 1), 1).astype(np.float64)
    rx -= rx.mean(1, keepdims=True)
    ry -= ry.mean(1, keepdims=True)
    den = np.sqrt((rx ** 2).sum(1) * (ry ** 2).sum(1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return (rx * ry).sum(1) / den


def main():
    h = h5py.File("consolidated.h5", "r")
    order = h["order"][:].astype(np.int64)        # (N, 400, 8)
    pct = h["pct"][:].astype(np.float64)           # (N, 400, 2)
    fam, src = h["family"][:], h["source"][:]
    split = h["split"][:]
    w = h["w"][:]
    qmi, exch, t2c = h["qmi"][:], h["exchange"][:], h["t2_coupling"][:]
    heur = json.loads(h.attrs["heuristics"])
    n = len(w)
    print(f"{n} geometries; split counts train/val/test = "
          f"{[(split == s).sum() for s in (0, 1, 2)]}")

    # fill the few unscored rows with the row minimum so they rank last
    nanmask = np.isnan(pct)
    pct_f = np.where(nanmask, np.nanmin(pct, 1, keepdims=True) - 1, pct)

    # ---------------------------------------------------------------- 1
    print("\n=== 1. summary statistics (compare with Brandon's table) ===")
    is_h, is_r, is_p = fam[0] == 0, fam[0] == 1, fam[0] == 2
    assert (fam == fam[0]).all(), "family layout differs across geometries"
    for t, topo in enumerate(TOPOS):
        p = pct[:, :, t]
        best, worst = np.nanmax(p, 1), np.nanmin(p, 1)
        ident = p[:, 0]
        print(f"[{topo}] best {best.mean():5.1f} | worst {worst.mean():6.1f} | "
              f"spread {(best - worst).mean():5.1f} | identity {ident.mean():5.1f} | "
              f"best heuristic {np.nanmax(p[:, is_h], 1).mean():5.1f} | "
              f"best of 125 random {np.nanmax(p[:, is_r], 1).mean():5.1f} | "
              f"a random {np.nanmean(p[:, is_r]):5.1f} | "
              f"scores<0 {100 * np.nanmean(p < 0):4.1f}%")

    # ---------------------------------------------------------------- 2
    print("\n=== 2. within-geometry Spearman(pct, score) over the 400 orderings ===")
    print("    (median over geometries; mode space = where the mask acts)")
    idx = np.arange(n)[:, None, None]
    a, b = order[:, :, :-1], order[:, :, 1:]
    absw = np.abs(w)
    Aw = absw[:, :, None] * absw[:, None, :]
    scores = {}
    S_aa = Aw[idx, a, b].sum(-1)                               # (N, 400)
    for topo in TOPOS:
        S_ab = (absw ** 2)[idx, order[:, :, AB_SITES[topo]]].sum(-1)
        scores[("mode: |w_k w_l| on chain + w^2 on ab sites", topo)] = S_aa + S_ab
        scores[("mode: w^2 on ab sites only", topo)] = S_ab
        scores[("mode: |w_k w_l| on chain only", topo)] = S_aa
        for nm, Mat in [("qmi", qmi), ("exchange", exch), ("t2_coupling", t2c)]:
            scores[(f"MO:   {nm} on chain", topo)] = np.abs(Mat)[idx, a, b].sum(-1)
    rho = {}
    for (nm, topo), s in scores.items():
        t = TOPOS.index(topo)
        r = row_spearman(s, pct_f[:, :, t])
        rho[(nm, topo)] = r
    names = list(dict.fromkeys(k[0] for k in scores))
    print(f"    {'score':48s} {'heavy-hex':>10s} {'square':>10s}")
    for nm in names:
        vals = [np.nanmedian(rho[(nm, topo)]) for topo in TOPOS]
        print(f"    {nm:48s} {vals[0]:10.3f} {vals[1]:10.3f}")

    # ---------------------------------------------------------------- 3
    print("\n=== 3. pick ONE ordering per geometry, held-out formulas (val+test) ===")
    print("    numbers: mean pct_ccsd of the pick | mean regret vs library best |"
          " % geometries where pick beats identity")
    held = split >= 1
    rng = np.random.default_rng(0)
    for t, topo in enumerate(TOPOS):
        p = pct_f[held, :, t]
        lib_best = p.max(1)
        ident = p[:, 0]
        picks = {
            "identity": np.zeros(len(p), int),
            "a random library ordering": rng.integers(0, 400, len(p)),
            "best heuristic (oracle, 23 LUCJ calls)": np.where(is_h)[0][
                np.argmax(p[:, is_h], 1)],
            "mode-space score, top of library (0 calls)": np.argmax(
                scores[("mode: |w_k w_l| on chain + w^2 on ab sites", topo)][held], 1),
            "library best (oracle, 400 calls)": np.argmax(p, 1),
        }
        print(f"  [{topo}]")
        for nm, pk in picks.items():
            v = p[np.arange(len(p)), pk]
            print(f"    {nm:44s} {v.mean():6.1f} | {np.mean(lib_best - v):5.1f} | "
                  f"{100 * np.mean(v > ident + 1e-9):5.1f}%")

    # ---------------------------------------------------------------- 4
    print("\n=== 4. Jastrow-mode degeneracy ===")
    sig = np.sort(absw[:, 4:], 1)[:, ::-1] * np.sqrt(2)    # sigma_1 >= ... >= sigma_4
    g12 = (sig[:, 0] - sig[:, 1]) / sig[:, 0]
    g23 = (sig[:, 1] - sig[:, 2]) / sig[:, 0]
    g34 = (sig[:, 2] - sig[:, 3]) / sig[:, 0]
    lam = h["lam"][:]
    gout = (np.abs(lam[:, 0]) - np.abs(lam[:, 1])) / np.abs(lam[:, 0])
    for nm, g in [("sigma_1 vs sigma_2", g12), ("sigma_2 vs sigma_3", g23),
                  ("sigma_3 vs sigma_4", g34), ("outer |lam0| vs |lam1|", gout)]:
        print(f"    {nm:24s} relative gap: median {np.median(g):.3f}, "
              f"<0.05 in {100 * np.mean(g < 0.05):4.1f}%, <0.01 in {100 * np.mean(g < 0.01):4.1f}%")
    print(f"    sigma_3/sigma_1 median {np.median(sig[:, 2] / sig[:, 0]):.3f} "
          f"(how many modes matter: two large, two small)")

    # where do the library-best orderings put the ab sites (heavy-hex)?
    t = 0
    bi = np.argmax(pct_f[:, :, t], 1)
    best_order = order[np.arange(n), bi]
    rank_by_absw = np.argsort(np.argsort(-absw, 1), 1)      # 0 = largest |w|
    r0 = rank_by_absw[np.arange(n), best_order[:, 0]]
    r4 = rank_by_absw[np.arange(n), best_order[:, 4]]
    both_top4 = np.mean((r0 < 4) & (r4 < 4))
    ident_both = np.mean((rank_by_absw[:, 0] < 4) & (rank_by_absw[:, 4] < 4))
    print(f"\n    heavy-hex library-best orderings: both ab sites hold one of the 4 "
          f"largest-|w| modes in {100 * both_top4:.1f}% (identity: {100 * ident_both:.1f}%)")

    json.dump({f"{k[0]} | {k[1]}": float(np.nanmedian(v)) for k, v in rho.items()},
              open("explore_spearman.json", "w"), indent=1)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Figures for the orbital-ordering report. Each figure is skipped if its
inputs are missing. Output: figs/*.png

Run:  python make_figs.py
"""
import json
import os
from collections import defaultdict

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

os.makedirs("figs", exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
C = {"model": "#1c5cab", "base": "#8a8a86", "oracle": "#c0392b", "id": "#2e7d32"}
TOPOS = ("heavy-hex", "square")


def fig_signal():
    if not os.path.exists("explore_spearman.json"):
        return
    d = json.load(open("explore_spearman.json"))
    labels = [
        ("mode: w^2 on ab sites only", "Jastrow modes: |w|² on alpha-beta sites"),
        ("mode: |w_k w_l| on chain only", "Jastrow modes: |w_k w_l| on chain"),
        ("MO:   qmi on chain", "MOs: QMI on chain"),
        ("MO:   exchange on chain", "MOs: exchange on chain"),
        ("MO:   t2_coupling on chain", "MOs: t2 coupling on chain"),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.2), sharey=True)
    ypos = np.arange(len(labels))[::-1]
    for ax, topo in zip(axes, TOPOS):
        v = [d[f"{k} | {topo}"] for k, _ in labels]
        cols = [C["model"] if k.startswith("mode") else C["base"] for k, _ in labels]
        ax.barh(ypos, v, color=cols, height=0.6)
        ax.axvline(0, color="k", lw=0.8)
        for y, x in zip(ypos, v):
            txt = "0.00" if abs(x) < 0.005 else f"{x:+.2f}"
            ax.text(x + (0.008 if x >= 0 else -0.008), y, txt, va="center",
                    ha="left" if x >= 0 else "right", fontsize=8)
        ax.set_xlim(-0.2, 0.42)
        ax.set_title(topo)
        ax.set_xlabel("median within-geometry Spearman\n(score vs pct_ccsd over 400 orderings)")
    axes[0].set_yticks(ypos)
    axes[0].set_yticklabels([l for _, l in labels])
    fig.suptitle("Signal lives in Jastrow-mode space, not MO space (all 157,968 geometries)")
    fig.tight_layout()
    fig.savefig("figs/fig_signal.png", dpi=150)
    plt.close(fig)


def fig_noise():
    if not os.path.exists("noise_floor_raw.json"):
        return
    raw = json.load(open("noise_floor_raw.json"))
    rows = defaultdict(dict)
    for (path, name, oi, topo, seed), v in raw:
        rows[(name, topo, int(oi))][int(seed)] = v
    rep = json.load(open("noise_floor.json"))
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.4))
    for ax, topo in zip(axes, TOPOS):
        spread = [max(d.values()) - min(d.values()) for (n, t, o), d in rows.items() if t == topo]
        xmax = 80 if topo == "heavy-hex" else 40
        ax.hist(spread, bins=np.linspace(0, xmax, 41), color=C["base"])
        ax.set_xlim(0, xmax)
        sd = rep[topo]["within_system_sd_median"]
        ax.axvline(sd, color=C["oracle"], lw=2,
                   label=f"signal: within-geometry SD (median {sd:.1f})")
        ax.axvline(np.median(spread), color="k", ls="--", lw=1.5,
                   label=f"noise: median spread {np.median(spread):.1f}")
        ax.set_title(f"{topo}: rank corr. between equivalent bases "
                     f"{rep[topo]['spearman_orig_vs_relabel_median']:.2f}", fontsize=9)
        ax.set_xlabel("spread of pct_ccsd over 4 equivalent MO labelings (pct points)")
        ax.legend(fontsize=8, frameon=False)
    axes[0].set_ylabel("orderings")
    fig.suptitle("Same ordering, physically identical problem: the optimizer's minimum moves")
    fig.tight_layout()
    fig.savefig("figs/fig_noise.png", dpi=150)
    plt.close(fig)


def _style(m):
    if m.startswith(("heavy-hex_full", "square_full")):
        return C["model"], "o"
    if "factorized" in m:
        return "#7fa7d9", "s"
    if m in ("library_best", "best_heuristic", "best_of_125_random", "best_of_10_random"):
        return C["oracle"], "^"
    if m == "identity":
        return C["id"], "D"
    return C["base"], "v"


def _label(m):
    nice = {"identity": "identity", "random": "random", "best_of_10_random": "best of 10 random",
            "best_heuristic": "best heuristic", "best_of_125_random": "best of 125 random",
            "library_best": "library best"}
    if m in nice:
        return nice[m]
    run, rest = m.split(":")
    kind = "scorer" if "full" in run else "factorized scorer"
    if rest == "rerank_library":
        return f"{kind}: top of library"
    if rest == "top1":
        return f"{kind}: argmax of 8!"
    return f"{kind}: {rest.replace('+LUCJ', '')} + LUCJ"


def fig_pareto():
    if not os.path.exists("summary_test.json"):
        return
    s = json.load(open("summary_test.json"))
    X0 = 0.55                                   # where "0 calls" sits on the log axis
    base = [("identity", "identity", X0), ("random", "random", 1),
            ("best_of_10_random", "best of 10 random", 10),
            ("best_heuristic", "best heuristic", 23),
            ("best_of_125_random", "best of 125 random", 125),
            ("library_best", "library best (all 400)", 400)]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    for ax, topo in zip(axes, TOPOS):
        rows = s[topo]["methods"]
        for m, lab, x in base:
            r = rows[m]["robust"]
            col = C["id"] if m == "identity" else C["base"] if m == "random" else C["oracle"]
            mk = "D" if m == "identity" else "v" if m == "random" else "^"
            ax.errorbar(x, r[0], yerr=[[r[0] - r[1]], [r[2] - r[0]]], fmt=mk, color=col,
                        ms=6, capsize=2, lw=1)
            # label just below the lower end of the point's own error bar
            ax.annotate(lab, (x, r[1]), xytext=(0, -4), textcoords="offset points",
                        fontsize=8, color=col, ha="center", va="top")
        run = f"{topo}_full_s0"
        xs = [X0 * 1.25, 2, 3, 4, 5]
        keys = [f"{run}:top1"] + [f"{run}:top{k}+LUCJ" for k in range(2, 6)]
        ys = [rows[k]["robust"] for k in keys]
        ax.errorbar(xs, [y[0] for y in ys],
                    yerr=[[y[0] - y[1] for y in ys], [y[2] - y[0] for y in ys]],
                    fmt="-o", color=C["model"], ms=6, capsize=2, lw=1.5,
                    label="learned scorer: argmax of all 8! orderings (0 calls),\n"
                          "then its top k checked with LUCJ (k calls)")
        lo = min(rows[m]["robust"][1] for m, _, _ in base)
        hi = max(max(rows[k]["robust"][2] for k in keys), rows["library_best"]["robust"][2])
        ax.set_ylim(lo - 0.12 * (hi - lo), hi + 0.04 * (hi - lo))
        ax.set_xscale("log")
        ax.set_xlim(0.4, 700)
        ax.set_xticks([X0, 1, 2, 5, 10, 23, 125, 400])
        ax.set_xticklabels(["0", "1", "2", "5", "10", "23", "125", "400"])
        ax.set_xlabel("LUCJ evaluations spent to choose the ordering")
        ax.set_title(f"{topo} ({s[topo]['n_geometries']} test geometries, "
                     f"{s[topo]['n_reactions']} reactions)")
        ax.legend(loc="lower right", fontsize=8, frameon=False)
    axes[0].set_ylabel("pct of CCSD correlation recovered\n(mean over 4 equivalent MO bases)")
    fig.suptitle("Held-out formulas: quality of the chosen ordering vs LUCJ cost "
                 "(95% CI: bootstrap over reactions)")
    fig.tight_layout()
    fig.savefig("figs/fig_pareto.png", dpi=150)
    plt.close(fig)


def _spread(ys, gap):
    """Shift label positions upward so neighbours are at least `gap` apart."""
    order = np.argsort(ys)
    out = np.array(ys, dtype=float)
    for a, b in zip(order[:-1], order[1:]):
        if out[b] - out[a] < gap:
            out[b] = out[a] + gap
    return out


def fig_curse():
    if not os.path.exists("summary_test.json"):
        return
    s = json.load(open("summary_test.json"))
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.9))
    for ax, topo in zip(axes, TOPOS):
        rows = s[topo]["methods"]
        keys = ["identity", "best_heuristic", "best_of_125_random", "library_best",
                f"{topo}_full_s0:top1"]
        o = np.array([rows[m]["orig"][0] for m in keys])
        r = np.array([rows[m]["robust"][0] for m in keys])
        span = max(o.max(), r.max()) - min(o.min(), r.min())
        ly = _spread(r, gap=0.075 * span)
        for m, oo, rr, yy in zip(keys, o, r, ly):
            col, _ = _style(m)
            ax.plot([0, 1], [oo, rr], "-o", color=col)
            ax.annotate(f"{_label(m)}  {oo:.1f} → {rr:.1f}", xy=(1, rr), xytext=(1.12, yy),
                        fontsize=7.5, color=col, va="center",
                        arrowprops=dict(arrowstyle="-", color=col, lw=0.6,
                                        shrinkA=0, shrinkB=3))
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["original basis\n(the stored labels)", "mean of 4\nequivalent bases"])
        ax.set_xlim(-0.15, 2.4)
        ax.set_title(topo)
    axes[0].set_ylabel("pct of CCSD correlation recovered")
    fig.suptitle("Winner's curse: picks selected on the noisy label lose value; model picks do not")
    fig.tight_layout()
    fig.savefig("figs/fig_curse.png", dpi=150)
    plt.close(fig)


def fig_proposer():
    paths = {t: f"runs/{t}_full_s0/proposer/proposer_eval.json" for t in TOPOS}
    if not all(os.path.exists(p) for p in paths.values()):
        return
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    for topo, p in paths.items():
        d = json.load(open(p))["test"]
        ks = sorted(int(k) for k in d)
        ax.plot(ks, [100 * d[str(k)]["in_exhaustive_top10"] for k in ks], "-o", label=topo)
    ax.set_xscale("log")
    ax.set_xticks([1, 5, 10, 50])
    ax.set_xticklabels(["1", "5", "10", "50"])
    ax.set_xlabel("K proposals (beam search), ranked by the scorer")
    ax.set_ylabel("% where the chosen proposal is in\nthe scorer's exhaustive top 10")
    ax.set_ylim(0, 100)
    ax.legend(frameon=False)
    ax.set_title("Proposer + scorer vs exhaustive + scorer (test)")
    fig.tight_layout()
    fig.savefig("figs/fig_proposer.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    fig_signal()
    fig_noise()
    fig_pareto()
    fig_curse()
    fig_proposer()
    print(sorted(os.listdir("figs")))

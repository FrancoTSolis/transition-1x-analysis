#!/usr/bin/env python3
"""Generate all plain-language schematics and data charts for
orbital_ordering/slides/deck_orbital_ordering.md.

Run from orbital_ordering/:
    python3 slides/make_slide_figs.py
"""
from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent / "figs"
OUT.mkdir(parents=True, exist_ok=True)

BG = "#fcfcfb"
INK = "#111827"
MUTED = "#57534e"
BLUE = "#1c5cab"
BLUE_LIGHT = "#dbeafe"
RED = "#c0392b"
RED_LIGHT = "#fee2e2"
GREEN = "#15803d"
GREEN_LIGHT = "#dcfce7"
AMBER = "#b45309"
AMBER_LIGHT = "#fef3c7"
GREY = "#9ca3af"
CARD = "#f5f5f4"
LINE = "#d6d3d1"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10.5,
    "axes.edgecolor": "#a8a29e",
    "axes.labelcolor": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "text.color": INK,
    "figure.facecolor": BG,
    "axes.facecolor": BG,
})


def _clean_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def _box(ax, x, y, w, h, title, sub="", fc=CARD, ec=LINE, tc=INK, lw=1.6,
         title_fs=10.5, sub_fs=8.8, radius=0.02):
    p = mpatches.FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.0,rounding_size={radius}",
        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2,
    )
    ax.add_patch(p)
    if sub:
        ax.text(x + w / 2, y + h * 0.65, title, ha="center", va="center",
                fontsize=title_fs, fontweight="bold", color=tc, zorder=3)
        ax.text(x + w / 2, y + h * 0.30, sub, ha="center", va="center",
                fontsize=sub_fs, color=MUTED if tc == INK else tc, zorder=3)
    else:
        ax.text(x + w / 2, y + h / 2, title, ha="center", va="center",
                fontsize=title_fs, fontweight="bold", color=tc, zorder=3)


def _arrow(ax, x0, y0, x1, y1, text="", color=INK, lw=1.8, ls="-", text_dy=0.03):
    ax.annotate(
        "", xy=(x1, y1), xytext=(x0, y0),
        arrowprops=dict(arrowstyle="-|>,head_length=0.55,head_width=0.32",
                        color=color, lw=lw, ls=ls, shrinkA=2, shrinkB=2),
        zorder=4,
    )
    if text:
        ax.text((x0 + x1) / 2, (y0 + y1) / 2 + text_dy, text,
                ha="center", va="bottom", fontsize=8.8, color=color, fontweight="bold")


# ---------------------------------------------------------------------------
# 1. Hardware topologies: Heavy-Hex vs Square (16 qubits = 8 alpha + 8 beta)
# ---------------------------------------------------------------------------
def fig1_topologies():
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 3.65))
    specs = [
        ("Heavy-Hex (16 qubits: 7 αα + 7 ββ + ONLY 2 αβ bridges)",
         [0, 4], "Best − worst layout spread: 85.4 pct pts!", RED, RED_LIGHT),
        ("Square Ladder (16 qubits: 7 αα + 7 ββ + ALL 8 αβ rungs)",
         list(range(8)), "Best − worst layout spread: 38.1 pct pts", BLUE, BLUE_LIGHT),
    ]
    for ax, (title, bridges, badge, accent, bg_hi) in zip(axes, specs):
        ax.set_xlim(-0.7, 7.7)
        ax.set_ylim(-0.85, 2.35)
        ax.axis("off")
        ax.text(3.5, 2.15, title, ha="center", va="center",
                fontsize=11, fontweight="bold", color=INK)

        xs = np.arange(8, dtype=float)
        ya, yb = 1.38, 0.32

        # highlight bridge columns on heavy-hex
        for s in bridges:
            if len(bridges) == 2:
                rect = mpatches.FancyBboxPatch(
                    (s - 0.34, yb - 0.30), 0.68, (ya - yb) + 0.60,
                    boxstyle="round,pad=0,rounding_size=0.14",
                    facecolor=AMBER_LIGHT, edgecolor=AMBER, lw=1.3, ls="--", zorder=1
                )
                ax.add_patch(rect)

        # horizontal same-spin chains
        for p in range(7):
            ax.plot([xs[p] + 0.24, xs[p + 1] - 0.24], [ya, ya], color=BLUE, lw=3.0, zorder=2)
            ax.plot([xs[p] + 0.24, xs[p + 1] - 0.24], [yb, yb], color=BLUE, lw=3.0, zorder=2)

        # vertical opposite-spin bridges
        for s in range(8):
            if s in bridges:
                ax.plot([xs[s], xs[s]], [yb + 0.24, ya - 0.24], color=RED, lw=3.6, zorder=3)
            else:
                ax.plot([xs[s], xs[s]], [yb + 0.24, ya - 0.24], color="#e7e5e4", lw=1.2, ls=":", zorder=1)
                ax.text(xs[s], (ya + yb) / 2, "×", ha="center", va="center",
                        fontsize=10, color="#a8a29e", zorder=2)

        # qubit circles
        for s in range(8):
            is_b = s in bridges
            for y, spin_col in [(ya, BLUE_LIGHT), (yb, "#e0f2fe")]:
                circ = plt.Circle((xs[s], y), 0.23,
                                  facecolor=RED_LIGHT if (is_b and len(bridges) == 2) else spin_col,
                                  edgecolor=RED if (is_b and len(bridges) == 2) else BLUE,
                                  lw=1.8, zorder=4)
                ax.add_patch(circ)
                ax.text(xs[s], y, f"{s}", ha="center", va="center",
                        fontsize=9.5, fontweight="bold", color=INK, zorder=5)

        ax.text(-0.55, ya, "α spin", ha="center", va="center", fontsize=9.5, fontweight="bold", color=BLUE)
        ax.text(-0.55, yb, "β spin", ha="center", va="center", fontsize=9.5, fontweight="bold", color=BLUE)

        # bottom callout pill
        pill = mpatches.FancyBboxPatch(
            (0.2, -0.68), 6.6, 0.52,
            boxstyle="round,pad=0,rounding_size=0.12",
            facecolor=bg_hi, edgecolor=accent, lw=1.4
        )
        ax.add_patch(pill)
        ax.text(3.5, -0.42, badge, ha="center", va="center",
                fontsize=9.8, fontweight="bold", color=accent)

    # shared legend note at top center
    fig.text(0.5, 0.01,
             "Blue links: same-spin Jastrow gates (pairs_aa, 7 links)     "
             "Red rungs: opposite-spin Jastrow gates (pairs_ab: ONLY sites 0 & 4 on heavy-hex vs all 8 on square)",
             ha="center", va="bottom", fontsize=9.3, color=MUTED)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(OUT / "slide_fig1_topologies.png", dpi=160)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 2. Dataset overview & baseline ladder across all 157,968 systems
# ---------------------------------------------------------------------------
def fig2_dataset():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 3.7), gridspec_kw={"width_ratios": [1.05, 1.25]})

    # Left: Official T1x leak-free split by formula
    splits = ["Train\n(29 formulas,\n214 rxns)", "Validation\n(4 formulas,\n21 rxns)", "Held-out Test\n(3 formulas,\n9 rxns)"]
    counts = [139305, 12550, 6113]
    cols = [BLUE, AMBER, GREEN]
    bars = ax1.bar(range(3), [c / 1000 for c in counts], color=cols, width=0.56)
    for b, c in zip(bars, counts):
        ax1.text(b.get_x() + b.get_width() / 2, b.get_height() + 3.0,
                 f"{c:,}\n({100 * c / sum(counts):.1f}%)",
                 ha="center", va="bottom", fontsize=9, fontweight="bold", color=INK)
    ax1.set_xticks(range(3))
    ax1.set_xticklabels(splits, fontsize=9.2)
    ax1.set_ylabel("Completed geometries (thousands)")
    ax1.set_ylim(0, 168)
    ax1.set_title("Leak-free split by chemical formula (157,968 total)", fontsize=10.8, fontweight="bold")
    _clean_ax(ax1)

    # Right: Summary stats from Brandon's sweep (Heavy-Hex vs Square)
    cats = ["Worst of 400", "1 random layout", "Energy order\n(identity)", "Best of 23\nheuristics", "Best of 400\n(library best)"]
    hh = [-36.1, 16.2, 23.3, 40.9, 49.3]
    sq = [42.2, 67.8, 72.9, 77.9, 80.3]
    y = np.arange(len(cats))
    h = 0.35
    b1 = ax2.barh(y + h / 2, hh, height=h, color=RED, label="Heavy-Hex")
    b2 = ax2.barh(y - h / 2, sq, height=h, color=BLUE, label="Square")
    ax2.axvline(0, color=INK, lw=0.8)
    for b, v in zip(b1, hh):
        dx = 1.8 if v >= 0 else -1.8
        ax2.text(v + dx, b.get_y() + b.get_height() / 2, f"{v:.1f}%",
                 va="center", ha="left" if v >= 0 else "right", fontsize=8.5, color=RED, fontweight="bold")
    for b, v in zip(b2, sq):
        ax2.text(v + 1.8, b.get_y() + b.get_height() / 2, f"{v:.1f}%",
                 va="center", ha="left", fontsize=8.5, color=BLUE, fontweight="bold")
    ax2.set_yticks(y)
    ax2.set_yticklabels(cats, fontsize=9.2)
    ax2.set_xlim(-52, 95)
    ax2.set_xlabel("% of CCSD correlation energy recovered (raw sweep mean)")
    ax2.set_title("400 layouts per geometry: why Heavy-Hex is the main event", fontsize=10.8, fontweight="bold")
    ax2.legend(loc="lower right", frameon=False, fontsize=9.5)
    _clean_ax(ax2)

    fig.tight_layout()
    fig.savefig(OUT / "slide_fig2_dataset.png", dpi=160)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 3. Discovery #1 schematic: What `order` actually permutes (Modes vs MOs!)
# ---------------------------------------------------------------------------
def fig3_modes_vs_mos():
    with h5py.File(ROOT / "consolidated.h5", "r") as h:
        w_mean = h["w"][:].mean(0)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 3.85), gridspec_kw={"width_ratios": [1.18, 1.0]})

    # Left: Pipeline schematic inside ffsim.from_t_amplitudes
    ax1.set_xlim(0, 1)
    ax1.set_ylim(0, 1)
    ax1.axis("off")
    ax1.text(0.5, 0.95, "What happens inside ffsim.from_t_amplitudes",
             ha="center", va="center", fontsize=11, fontweight="bold")

    _box(ax1, 0.03, 0.63, 0.27, 0.23, "8 MOs (0..7)",
         "0..3 occupied\n4..7 virtual (HOMO=3, LUMO=4)",
         fc=CARD, ec="#78716c", title_fs=9.8, sub_fs=8.0)
    _arrow(ax1, 0.30, 0.745, 0.42, 0.745, "eigendecompose t₂", color=BLUE, text_dy=0.03)
    _box(ax1, 0.42, 0.63, 0.55, 0.23, "8 Jastrow Eigenmodes (0..7)",
         "Sorted by eigenvalue w₀ ≤ w₁ ≤ ... ≤ w₇\n(each mode = 50% occ + 50% virt!)",
         fc=BLUE_LIGHT, ec=BLUE, title_fs=9.8, sub_fs=8.0)

    # What heuristics assumed vs what actually gets masked
    _box(ax1, 0.03, 0.14, 0.40, 0.33, "22 Chemistry Heuristics\n(QMI, Exchange, NOON...)",
         "Built from MO correlations,\nthen applied to mode indices!",
         fc=RED_LIGHT, ec=RED, title_fs=9.3, sub_fs=8.0)
    _arrow(ax1, 0.165, 0.63, 0.165, 0.47, "", color=RED, ls="--")
    ax1.text(0.28, 0.55, "computed here", fontsize=8.2, color=RED, ha="center")

    _box(ax1, 0.54, 0.14, 0.43, 0.33, "Hardware Mask (pairs_aa, pairs_ab)",
         "Zeroes out entries of Jastrow Z\nin the MODE basis (0..7)!",
         fc=GREEN_LIGHT, ec=GREEN, title_fs=9.3, sub_fs=8.0)
    _arrow(ax1, 0.75, 0.63, 0.75, 0.47, "mask acts HERE", color=GREEN, text_dy=-0.09)
    _arrow(ax1, 0.43, 0.30, 0.54, 0.30, "mismatch!", color=RED, ls="--", text_dy=0.03)

    ax1.text(0.5, 0.04,
             "Check: turn off L-BFGS and shuffle MO labels → energy changes by 0.0000% (10⁻¹² Eₕ)",
             ha="center", va="center", fontsize=8.6, color=INK, fontweight="bold")

    # Right: Average Jastrow mode spectrum w_0 .. w_7 across molecules
    idx = np.arange(8)
    absw = np.abs(w_mean)
    cols = [BLUE if v > 0.2 else "#d6d3d1" for v in absw]
    bars = ax2.bar(idx, w_mean, color=cols, edgecolor=INK, lw=0.8, width=0.62)
    ax2.axhline(0, color=INK, lw=0.9)
    for i, v in enumerate(w_mean):
        dy = 0.035 if v >= 0 else -0.045
        ax2.text(i, v + dy, f"{v:+.2f}", ha="center",
                 va="bottom" if v >= 0 else "top", fontsize=8.4, fontweight="bold",
                 color=BLUE if abs(v) > 0.2 else MUTED)

    # Annotate why identity and NOON fail on Heavy-Hex bridges (sites 0 and 4)
    ax2.annotate("identity puts site 0\non strong mode 0 ✓",
                 xy=(0, w_mean[0]), xytext=(0.5, -0.56),
                 fontsize=8.3, color=GREEN, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=GREEN, lw=1.2))
    ax2.annotate(f"...but puts bridge site 4\non DEAD mode 4 (|w|={abs(w_mean[4]):.2f})! ✗\n(and NOON puts 3 & 4 first!)",
                 xy=(4, w_mean[4]), xytext=(1.55, 0.45),
                 fontsize=8.2, color=RED, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=RED, lw=1.2))

    ax2.set_xticks(idx)
    ax2.set_xticklabels([f"mode {i}" for i in idx], fontsize=8.8)
    ax2.set_ylim(-0.74, 0.74)
    ax2.set_ylabel("Mean quadrature eigenvalue wₖ")
    ax2.set_title("8 Jastrow modes: 4 strong at ends, 4 weak inside",
                  fontsize=10.0, fontweight="bold")
    _clean_ax(ax2)

    fig.tight_layout(pad=0.8)
    fig.savefig(OUT / "slide_fig3_modes_vs_mos.png", dpi=160, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 4. Signal in Jastrow-mode space vs MO space
# ---------------------------------------------------------------------------
def fig4_signal():
    d = json.load(open(ROOT / "explore_spearman.json"))
    labels = [
        ("mode: w^2 on ab sites only", "Mode space: |w|² on αβ bridges"),
        ("mode: |w_k w_l| on chain only", "Mode space: |wₖwₗ| along chain"),
        ("MO:   qmi on chain", "MO space: QMI along chain"),
        ("MO:   exchange on chain", "MO space: Exchange along chain"),
        ("MO:   t2_coupling on chain", "MO space: t₂ coupling along chain"),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 3.4), sharey=True)
    ypos = np.arange(len(labels))[::-1]
    for ax, topo in zip(axes, ("heavy-hex", "square")):
        v = [d[f"{k} | {topo}"] for k, _ in labels]
        cols = [BLUE if k.startswith("mode") else GREY for k, _ in labels]
        ax.barh(ypos, v, color=cols, height=0.58)
        ax.axvline(0, color=INK, lw=0.9)
        for y, x in zip(ypos, v):
            txt = "0.00" if abs(x) < 0.005 else f"{x:+.2f}"
            ax.text(x + (0.012 if x >= 0 else -0.012), y, txt, va="center",
                    ha="left" if x >= 0 else "right", fontsize=9, fontweight="bold",
                    color=BLUE if abs(x) > 0.1 else MUTED)
        ax.set_xlim(-0.22, 0.43)
        ax.set_title(f"{topo.title()} (157,968 geometries)", fontsize=11, fontweight="bold")
        ax.set_xlabel("Within-molecule rank correlation (Spearman) with pct_ccsd")
        _clean_ax(ax)
    axes[0].set_yticks(ypos)
    axes[0].set_yticklabels([l for _, l in labels], fontsize=9.5)
    fig.tight_layout()
    fig.savefig(OUT / "slide_fig4_signal.png", dpi=160)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 5. Discovery #2: Optimizer basin noise under MO relabeling
# ---------------------------------------------------------------------------
def fig5_noise():
    raw = json.load(open(ROOT / "noise_floor_raw.json"))
    rows = defaultdict(dict)
    for (path, name, oi, topo, seed), v in raw:
        rows[(name, topo, int(oi))][int(seed)] = v
    rep = json.load(open(ROOT / "noise_floor.json"))

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 3.55))
    for ax, topo, xmax in zip(axes, ("heavy-hex", "square"), (80, 40)):
        spread = [max(d.values()) - min(d.values())
                  for (n, t, o), d in rows.items() if t == topo]
        ax.hist(spread, bins=np.linspace(0, xmax, 36), color="#cbd5e1", edgecolor="#64748b", lw=0.6)
        sd = rep[topo]["within_system_sd_median"]
        med = np.median(spread)
        rho = rep[topo]["spearman_orig_vs_relabel_median"]
        ax.axvline(med, color=INK, ls="--", lw=2.0,
                   label=f"Optimizer noise (median jump = {med:.1f} pts)")
        ax.axvline(sd, color=RED, lw=2.2,
                   label=f"Total layout spread SD (= {sd:.1f} pts)")
        ax.set_xlim(0, xmax)
        ax.set_title(f"{topo.title()} — rank corr. across equivalent bases = {rho:.2f}",
                     fontsize=10.5, fontweight="bold")
        ax.set_xlabel("Score jump when only renaming MOs (pct points)")
        ax.legend(fontsize=8.8, frameon=False, loc="upper right")
        _clean_ax(ax)
    axes[0].set_ylabel("Count (out of 960 tested layouts)")
    fig.tight_layout()
    fig.savefig(OUT / "slide_fig5_noise.png", dpi=160)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 6. Method schematic: The 2-Pronged Network (Scorer + Proposer)
# ---------------------------------------------------------------------------
def fig6_architecture():
    fig, ax = plt.subplots(figsize=(11.4, 3.85))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    # Left: Molecule -> Mode Transformer (shared backbone)
    _box(ax, 0.015, 0.16, 0.205, 0.42, "1. Molecule\nin Mode Space",
         "8 modes (wₖ, hₖₖ)\n+ Coulomb/exchange\n(Jₖₗ, Kₖₗ) + gap",
         fc=BLUE_LIGHT, ec=BLUE, title_fs=9.5, sub_fs=8.0)

    _box(ax, 0.26, 0.16, 0.195, 0.42, "Mode Transformer",
         "4 attention layers\nover the 8 modes\n(run ONCE / molecule)",
         fc=CARD, ec=BLUE, title_fs=9.6, sub_fs=8.0)
    _arrow(ax, 0.22, 0.37, 0.26, 0.37, "", color=BLUE)

    # Top-left above Mode Transformer: Layout Mask feeds straight right into Prong 1
    _box(ax, 0.26, 0.65, 0.195, 0.29, "2. Layout Mask",
         "Chain adjacency + dist\n+ αβ bridge flag (0/1)",
         fc=AMBER_LIGHT, ec=AMBER, title_fs=9.5, sub_fs=8.0)
    _arrow(ax, 0.455, 0.795, 0.515, 0.795, "mask", color=AMBER, text_dy=0.02)

    # Prong 1 (top-center-right) & Prong 2 (bottom-center-right) — zero crossings!
    _box(ax, 0.515, 0.55, 0.235, 0.39, "Prong 1: Quality Scorer",
         "2 masked-graph layers → 1 score\nTrained by listwise ranking\nover 400 layouts / molecule",
         fc=GREEN_LIGHT, ec=GREEN, title_fs=9.8, sub_fs=8.0)
    _box(ax, 0.515, 0.06, 0.235, 0.36, "Prong 2: Layout Proposer",
         "Pointer network (step-by-step)\nDistilled from Scorer's top-10\n(no N! enumeration needed)",
         fc=BLUE_LIGHT, ec=BLUE, title_fs=9.8, sub_fs=8.0)

    # Clean symmetric fork from Mode Transformer to Prong 1 and Prong 2
    _arrow(ax, 0.455, 0.46, 0.515, 0.65, "", color=BLUE)
    _arrow(ax, 0.455, 0.28, 0.515, 0.24, "", color=BLUE)
    _arrow(ax, 0.632, 0.55, 0.632, 0.42, "top-10 teacher", color=GREEN, ls="--", text_dy=0.01)

    # Far right: Inference at N=8 vs N>12
    _box(ax, 0.805, 0.55, 0.18, 0.39, "At N = 8 (now)",
         "Score all 8! = 40,320\nlayouts on GPU\n→ pick top-1 or top-5",
         fc="#f0fdf4", ec=GREEN, title_fs=9.5, sub_fs=8.0)
    _arrow(ax, 0.75, 0.745, 0.805, 0.745, "", color=GREEN)

    _box(ax, 0.805, 0.06, 0.18, 0.36, "At N > 12 (scale)",
         "Proposer beams K=50\n→ Scorer ranks those K\nin milliseconds",
         fc="#eff6ff", ec=BLUE, title_fs=9.5, sub_fs=8.0)
    _arrow(ax, 0.75, 0.24, 0.805, 0.24, "K=50", color=BLUE, text_dy=0.02)
    _arrow(ax, 0.75, 0.60, 0.805, 0.36, "", color=GREEN, ls=":")

    fig.tight_layout()
    fig.savefig(OUT / "slide_fig6_architecture.png", dpi=160)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 7. Main Results: Held-out Pareto (Quality vs LUCJ Calls)
# ---------------------------------------------------------------------------
def fig7_pareto():
    s = json.load(open(ROOT / "summary_test.json"))
    X0 = 0.52
    base = [
        ("identity", "identity (0)", X0),
        ("random", "1 random (1)", 1),
        ("best_of_10_random", "best of 10 rand", 10),
        ("best_heuristic", "best heuristic (23)", 23),
        ("best_of_125_random", "best of 125 rand", 125),
        ("library_best", "library best (400)", 400),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 3.85))
    for ax, topo in zip(axes, ("heavy-hex", "square")):
        rows = s[topo]["methods"]
        for m, lab, x in base:
            r = rows[m]["robust"]
            col = GREEN if m == "identity" else GREY if m == "random" else RED
            mk = "D" if m == "identity" else "v" if m == "random" else "^"
            ax.errorbar(x, r[0], yerr=[[r[0] - r[1]], [r[2] - r[0]]],
                        fmt=mk, color=col, ms=6.5, capsize=2.5, lw=1.1, zorder=3)
            va = "top"
            dy = -5
            if topo == "square" and m == "best_of_125_random":
                va, dy = "bottom", 6
            ax.annotate(lab, (x, r[1] if va == "top" else r[2]),
                        xytext=(0, dy), textcoords="offset points",
                        fontsize=8.0, color=col, ha="center", va=va, fontweight="bold")

        run = f"{topo}_full_s0"
        xs = [X0 * 1.25, 2, 3, 4, 5]
        keys = [f"{run}:top1"] + [f"{run}:top{k}+LUCJ" for k in range(2, 6)]
        ys = [rows[k]["robust"] for k in keys]
        ax.errorbar(xs, [y[0] for y in ys],
                    yerr=[[y[0] - y[1] for y in ys], [y[2] - y[0] for y in ys]],
                    fmt="-o", color=BLUE, ms=6.5, capsize=2.5, lw=2.0, zorder=4,
                    label="Learned Scorer (0 calls → top-k + LUCJ)")
        # Callout numbers on k=0 and k=5
        ax.annotate(f"{ys[0][0]:.1f}% (0 calls)", (xs[0], ys[0][2]),
                    xytext=(6, 4), textcoords="offset points",
                    fontsize=8.5, color=BLUE, fontweight="bold")
        ax.annotate(f"{ys[-1][0]:.1f}% (5 calls)", (xs[-1], ys[-1][2]),
                    xytext=(6, 2), textcoords="offset points",
                    fontsize=8.5, color=BLUE, fontweight="bold")

        lo = min(rows[m]["robust"][1] for m, _, _ in base)
        hi = max(max(y[2] for y in ys), rows["library_best"]["robust"][2])
        ax.set_ylim(lo - 0.16 * (hi - lo), hi + 0.12 * (hi - lo))
        ax.set_xscale("log")
        ax.set_xlim(0.36, 780)
        ax.set_xticks([X0, 1, 2, 5, 10, 23, 125, 400])
        ax.set_xticklabels(["0", "1", "2", "5", "10", "23", "125", "400"])
        ax.set_xlabel("LUCJ evaluations needed at inference")
        ax.set_title(f"{topo.title()} — 2,500 test geometries (9 unseen reactions)",
                     fontsize=10.8, fontweight="bold")
        ax.legend(loc="lower right", fontsize=8.5, frameon=False)
        _clean_ax(ax)
    axes[0].set_ylabel("% CCSD correlation recovered\n(4-basis noise-averaged mean)")
    fig.tight_layout()
    fig.savefig(OUT / "slide_fig7_pareto.png", dpi=160)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 8. Winner's Curse + Per-Reaction Breakdown on Heavy-Hex
# ---------------------------------------------------------------------------
def fig8_curse_and_rxns():
    s = json.load(open(ROOT / "summary_test.json"))
    raw = json.load(open(ROOT / "rescore_test_full.json"))["raw"]
    with h5py.File(ROOT / "consolidated.h5", "r") as h:
        rxn_of = {n.decode(): r.decode() for n, r in zip(h["name"][:], h["reaction"][:])}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 3.75), gridspec_kw={"width_ratios": [1.0, 1.35]})

    # Left: Winner's curse on heavy-hex
    rows = s["heavy-hex"]["methods"]
    items = [
        ("library_best", "Library best (400)", RED),
        ("best_of_125_random", "Best of 125 rand", "#e11d48"),
        ("heavy-hex_full_s0:top1", "Scorer argmax (0)", BLUE),
        ("best_heuristic", "Best heuristic (23)", AMBER),
        ("identity", "Identity (0)", GREEN),
    ]
    o = np.array([rows[m]["orig"][0] for m, _, _ in items])
    r = np.array([rows[m]["robust"][0] for m, _, _ in items])
    # spread label y positions cleanly
    order_idx = np.argsort(r)
    ly = r.copy()
    for a, b in zip(order_idx[:-1], order_idx[1:]):
        if ly[b] - ly[a] < 2.6:
            ly[b] = ly[a] + 2.6
    for (m, lab, col), oo, rr, yy in zip(items, o, r, ly):
        lw = 2.4 if "Scorer" in lab else 1.6
        ax1.plot([0, 1], [oo, rr], "-o", color=col, lw=lw, ms=6)
        delta = rr - oo
        ax1.annotate(f"{lab}: {oo:.1f} → {rr:.1f} ({delta:+.1f})",
                     xy=(1, rr), xytext=(1.10, yy),
                     fontsize=8.2, color=col, fontweight="bold" if "Scorer" in lab else "normal",
                     va="center",
                     arrowprops=dict(arrowstyle="-", color=col, lw=0.7))
    ax1.set_xticks([0, 1])
    ax1.set_xticklabels(["Stored label\n(1 MO basis)", "True mean\n(4 MO bases)"], fontsize=9.2)
    ax1.set_xlim(-0.15, 2.55)
    ax1.set_ylim(21, 58)
    ax1.set_ylabel("% CCSD correlation recovered")
    ax1.set_title("Heavy-Hex Winner's Curse:\nnoisy picks drop ~6 pts; Scorer holds steady",
                  fontsize=10.3, fontweight="bold")
    _clean_ax(ax1)

    # Right: All 9 held-out reactions on heavy-hex
    val = defaultdict(lambda: defaultdict(dict))
    for (name, topo, m, order, seed), v in raw:
        if topo == "heavy-hex":
            val[m][name][int(seed)] = v
    names = sorted(set.intersection(*[set(val[m]) for m in ["identity", "best_heuristic", "heavy-hex_full_s0:top1"]]))
    rxns = sorted({rxn_of[n] for n in names})

    def R(m, n):
        return float(np.nanmean(list(val[m][n].values())))

    id_v, bh_v, sc1_v, sc5_v = [], [], [], []
    for rx in rxns:
        ns = [n for n in names if rxn_of[n] == rx]
        id_v.append(np.mean([R("identity", n) for n in ns]))
        bh_v.append(np.mean([R("best_heuristic", n) for n in ns]))
        sc1_v.append(np.mean([R("heavy-hex_full_s0:top1", n) for n in ns]))
        t5 = []
        for n in ns:
            origs = [val[f"heavy-hex_full_s0:top{k}"][n][-1] for k in range(1, 6)]
            robs = [R(f"heavy-hex_full_s0:top{k}", n) for k in range(1, 6)]
            t5.append(robs[int(np.nanargmax(origs))])
        sc5_v.append(np.mean(t5))

    x = np.arange(len(rxns))
    w = 0.20
    ax2.bar(x - 1.5 * w, id_v, width=w, color=GREEN, label="Identity (0 calls)")
    ax2.bar(x - 0.5 * w, bh_v, width=w, color=AMBER, label="Best heuristic (23 calls)")
    ax2.bar(x + 0.5 * w, sc1_v, width=w, color=BLUE, label="Scorer argmax (0 calls)")
    ax2.bar(x + 1.5 * w, sc5_v, width=w, color="#1e3a8a", label="Scorer top-5 (5 calls)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(rxns, rotation=25, ha="right", fontsize=8.6)
    ax2.set_ylim(0, 63)
    ax2.set_ylabel("% CCSD correlation (4-basis mean)")
    ax2.set_title("Per-reaction test results: 0-call Scorer beats 23-call heuristics on 8 / 9 reactions",
                  fontsize=10.3, fontweight="bold")
    ax2.legend(ncol=2, fontsize=8.0, frameon=False, loc="upper left")
    _clean_ax(ax2)

    fig.tight_layout()
    fig.savefig(OUT / "slide_fig8_curse_and_rxns.png", dpi=160)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 9. Inside the Black Box (Bridge mode selection + 1-line physics rule vs NN)
# ---------------------------------------------------------------------------
def fig9_inside_nn():
    d = np.load(ROOT / "runs/heavy-hex_full_s0/exhaustive_test.npz", allow_pickle=True)
    top1 = d["topk_order"][:, 0, :]
    bridge_freq = [100.0 * np.mean((top1[:, 0] == m) | (top1[:, 4] == m)) for m in range(8)]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 3.65), gridspec_kw={"width_ratios": [1.05, 1.15]})

    # Left: Which modes land on Heavy-Hex's 2 alpha-beta bridges?
    cols = [BLUE if m in (0, 1, 6, 7) else GREY for m in range(8)]
    bars = ax1.bar(range(8), bridge_freq, color=cols, width=0.6)
    for b, f in zip(bars, bridge_freq):
        ax1.text(b.get_x() + b.get_width() / 2, f + 1.5, f"{f:.1f}%",
                 ha="center", va="bottom", fontsize=8.5, fontweight="bold",
                 color=BLUE if f > 20 else MUTED)
    ax1.set_xticks(range(8))
    ax1.set_xticklabels([f"mode {m}\n({'strong' if m in (0,1,6,7) else 'weak'})" for m in range(8)],
                        fontsize=8.2)
    ax1.set_ylim(0, 68)
    ax1.set_ylabel("% of test geometries placed on a bridge")
    ax1.set_title("What the Scorer learned: put strong modes\n(0, 1, 6, 7) on the two αβ bridges!",
                  fontsize=10.4, fontweight="bold")
    _clean_ax(ax1)

    # Right: Universal mode rule vs per-molecule NN (500 test geometries, 4-basis mean)
    methods = [
        "Identity [0,1,2,3,4,5,6,7]\n(0 calls — bridge 4 wasted)",
        "Best MO heuristic\n(23 LUCJ calls)",
        "Library best\n(400 LUCJ calls)",
        "Learned Scorer top-1\n(0 LUCJ calls)",
        "1-line mode rule [0,2,3,4,1,5,6,7]\n(0 calls, 0 learned params!)",
        "Learned Scorer top-5 + LUCJ\n(5 calls, molecule-specific)",
    ]
    vals = [26.02, 39.17, 47.86, 49.07, 49.96, 51.61]
    colors = [GREEN, AMBER, RED, BLUE, "#0d9488", "#1e3a8a"]
    y = np.arange(len(methods))
    bs = ax2.barh(y, vals, color=colors, height=0.58)
    for b, v in zip(bs, vals):
        ax2.text(v + 0.8, b.get_y() + b.get_height() / 2, f"{v:.1f}%",
                 va="center", ha="left", fontsize=8.8, fontweight="bold", color=INK)
    ax2.set_yticks(y)
    ax2.set_yticklabels(methods, fontsize=8.5)
    ax2.set_xlim(0, 59)
    ax2.set_xlabel("% CCSD correlation recovered (500 test geometries, 4-basis mean)")
    ax2.set_title("At norb = 8: ~24 pts = universal bridge fix,\n~2 pts = molecule-specific routing",
                  fontsize=10.4, fontweight="bold")
    _clean_ax(ax2)

    fig.tight_layout()
    fig.savefig(OUT / "slide_fig9_inside_nn.png", dpi=160)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 10. Prong 2 Proposer scaling curve + Hamiltonian-path alternative
# ---------------------------------------------------------------------------
def fig10_proposer():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 3.55), gridspec_kw={"width_ratios": [1.1, 1.0]})

    for topo, col, mk in [("heavy-hex", RED, "o"), ("square", BLUE, "s")]:
        d = json.load(open(ROOT / f"runs/{topo}_full_s0/proposer/proposer_eval.json"))["test"]
        ks = sorted(int(k) for k in d)
        ys = [100 * d[str(k)]["in_exhaustive_top10"] for k in ks]
        ax1.plot(ks, ys, f"-{mk}", color=col, lw=2.2, ms=7, label=f"{topo.title()}")
        for k, y in zip(ks, ys):
            dy = 4 if topo == "square" else -11
            ax1.annotate(f"{y:.0f}%", (k, y), xytext=(0, dy),
                         textcoords="offset points", ha="center", fontsize=8.6,
                         fontweight="bold", color=col)
    ax1.set_xscale("log")
    ax1.set_xticks([1, 5, 10, 50])
    ax1.set_xticklabels(["1", "5", "10", "50\n(0.12% of 8!)"])
    ax1.set_ylim(0, 100)
    ax1.set_xlabel("Beam size K proposed by Prong 2 (ranked by Prong 1)")
    ax1.set_ylabel("% hitting Scorer's exhaustive top-10")
    ax1.set_title("Prong 2 Proposer + Scorer on held-out test set", fontsize=10.6, fontweight="bold")
    ax1.legend(frameon=False, loc="lower right", fontsize=9.5)
    _clean_ax(ax1)

    # Right: Search-space blowup table/visual showing why Prong 2 matters at N >= 12
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 1)
    ax2.axis("off")
    ax2.text(0.5, 0.93, "Why we built both Exhaustive & Proposer",
             ha="center", va="center", fontsize=10.8, fontweight="bold")
    _box(ax2, 0.04, 0.59, 0.92, 0.25,
         "norb = 8  →  8! = 40,320 layouts",
         "Scorer evaluates ALL 40,320 in ~5 ms on GPU.\nExhaustive search is exact — no Proposer needed yet.",
         fc=GREEN_LIGHT, ec=GREEN, title_fs=9.8, sub_fs=8.3)
    _box(ax2, 0.04, 0.30, 0.92, 0.24,
         "norb = 12..16  →  4.8 × 10⁸ to 2.1 × 10¹³ layouts",
         "Brute force dies. Proposer beams K = 50–200 candidates\nand Scorer picks the winner in milliseconds.",
         fc=BLUE_LIGHT, ec=BLUE, title_fs=9.8, sub_fs=8.3)
    _box(ax2, 0.04, 0.03, 0.92, 0.22,
         "Bonus option up to norb ≈ 20: Factorized Scorer + DP",
         "Additive edge+bridge head turns argmax into a max-weight\nHamiltonian path — solved EXACTLY in O(N² 2ᴺ).",
         fc=AMBER_LIGHT, ec=AMBER, title_fs=9.5, sub_fs=8.1)

    fig.tight_layout()
    fig.savefig(OUT / "slide_fig10_proposer.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    fig1_topologies()
    fig2_dataset()
    fig3_modes_vs_mos()
    fig4_signal()
    fig5_noise()
    fig6_architecture()
    fig7_pareto()
    fig8_curse_and_rxns()
    fig9_inside_nn()
    fig10_proposer()
    print("Generated:", sorted(p.name for p in OUT.glob("*.png")))

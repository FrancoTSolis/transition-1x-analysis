#!/usr/bin/env python3
"""Figures for the December paper walk-through (brandon_2026-12-15.md) that the earlier decks do not have.

Reads only stored results (pretrain/opt_true/results/followups/{qsd_gpu,qsd_gpu_n17,qsd_realtime,qsd_resources,noqe,
noqe_opt,noqe_ft,qsd_fidelity}); writes SVGs to slides/paper_figs/.  Style and colours as make_boss_figs.py.

    python3 make_paper_figs.py
"""
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

import boss_fig_data as data
from boss_diagrams import BLUE, GREEN, GREEN_FILL, INK, MUTED, NAVY, ORANGE, RULE
from make_boss_figs import GOLD, PURPLE, clean, save

OUT = data.SLIDES / "paper_figs"
RES = data.ROOT / "ccsd_amplitudes" / "pretrain" / "opt_true" / "results" / "followups"
TEAL, GRAYB = "#0f766e", "#8a97a6"
STARTS = {   # tag: (label, colour, marker, line style)
    "hf": ("Hartree–Fock", MUTED, "v", ":"),
    "label": ("Per-molecule amplitude fit", PURPLE, "s", "--"),
    "pre4": ("Pretrained network", GOLD, "^", "-."),
    "rl4n29f": ("Network + GRPO", BLUE, "o", "-"),
    "opt_rl4n29f": ("Per-molecule optimum (L-BFGS)", TEAL, "D", (0, (1.5, 1.5))),
}


def load(*parts):
    return json.load(open(RES.joinpath(*parts)))


def ccsd_band(ax, lo):
    ax.axhspan(lo, 1, color=GREEN_FILL, lw=0, zorder=0)
    ax.axhline(1, color=GREEN, lw=2.1, ls=(0, (6, 3)), zorder=6)


def krylov_ladder():
    """Median Krylov error / CCSD error vs dimension: 9 molecules (15-16 orb.) and 4 new 17-orbital TSs."""
    sets = [("qsd_gpu", "a   9 geometries, 15–16 orbitals (30–32 qubits)"),
            ("qsd_gpu_n17", "b   4 transition states, 17 orbitals (34 qubits)")]
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.1))
    fig.subplots_adjust(left=.07, right=.985, top=.88, bottom=.27, wspace=.2)
    for ax, (res, title) in zip(axes, sets):
        s = load(res, "summary.json")["starts"]
        ccsd_band(ax, .006)
        for tag, (lab, col, mk, ls) in STARTS.items():
            if tag not in s:
                continue
            r = np.array(s[tag]["median_ratio"])
            ax.plot(np.arange(1, len(r) + 1), r, color=col, marker=mk, ls=ls, ms=4.5,
                    lw=2.6 if tag == "rl4n29f" else 1.7, zorder=5 if tag == "rl4n29f" else 3, label=lab)
        ax.set_yscale("log")
        ax.set_yticks([.01, .1, 1, 10], ["0.01", "0.1", "1", "10"])
        ax.set(xlim=(.7, 8.3), ylim=(.006, 40), xlabel="Krylov vectors", ylabel="Error ÷ CCSD error")
        ax.set_title(title, loc="left", fontsize=11.6, pad=8)
        ax.text(8.15, 1.15, "CCSD", color=GREEN, fontsize=10.2, weight="bold", ha="right", va="bottom")
        clean(ax)
    axes[0].legend(loc="upper center", bbox_to_anchor=(1.07, -.17), ncol=5, frameon=False, fontsize=10.4)
    save(fig, "krylov_ladder", OUT)


def noise_qsd():
    """Time-evolution Krylov with sampling noise (9 molecules): error vs K at eps = 1e-4; best error vs eps."""
    s = load("qsd_realtime", "summary.json")
    eps = [e for e in s["eps"] if e > 0]
    tags = ["hf", "label", "rl4n29f", "opt_rl4n29f"]
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.1))
    fig.subplots_adjust(left=.07, right=.985, top=.88, bottom=.27, wspace=.22)
    ax = axes[0]
    ccsd_band(ax, .2)
    for tag in tags:
        lab, col, mk, ls = STARTS[tag]
        r = np.array(s["starts"][tag]["0.0001"]["median_ratio"])
        ax.plot(np.arange(1, len(r) + 1), r, color=col, marker=mk, ls=ls, ms=4.5,
                lw=2.6 if tag == "rl4n29f" else 1.7, zorder=5 if tag == "rl4n29f" else 3, label=lab)
    ax.set_yscale("log")
    ax.set_yticks([.3, 1, 3, 10, 30], ["0.3", "1", "3", "10", "30"])
    ax.set(xlim=(.7, 10.3), ylim=(.2, 40), xlabel="Krylov vectors", ylabel="|Error| ÷ CCSD error")
    ax.set_title("a   Relative noise ε = 10⁻⁴ on every matrix element", loc="left", fontsize=11.6, pad=8)
    ax.text(.85, 1.08, "CCSD", color=GREEN, fontsize=10.2, weight="bold", ha="left", va="bottom")
    clean(ax)
    ax = axes[1]
    ccsd_band(ax, .015)
    x = np.array(eps)
    for tag in tags:
        lab, col, mk, ls = STARTS[tag]
        best = [min(s["starts"][tag][str(e)]["median_ratio"]) for e in eps]
        ax.plot(x, best, color=col, marker=mk, ls=ls, ms=5, lw=2.6 if tag == "rl4n29f" else 1.7,
                zorder=5 if tag == "rl4n29f" else 3)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(x, ["10⁻⁶", "10⁻⁵", "10⁻⁴", "10⁻³", "10⁻²"])
    ax.set_yticks([.03, .1, .3, 1, 3, 10], ["0.03", "0.1", "0.3", "1", "3", "10"])
    ax.set(xlim=(6e-7, 1.6e-2), ylim=(.015, 12), xlabel="Relative noise ε  (≈ √2/√shots per element)",
           ylabel="Best |error| ÷ CCSD error (K ≤ 10)")
    ax.set_title("b   Best accuracy reachable vs noise", loc="left", fontsize=11.6, pad=8)
    ax.text(6.6e-7, 1.08, "CCSD", color=GREEN, fontsize=10.2, weight="bold", ha="left", va="bottom")
    clean(ax)
    axes[0].legend(loc="upper center", bbox_to_anchor=(1.08, -.17), ncol=4, frameon=False, fontsize=10.4)
    save(fig, "noise_qsd", OUT)


def gate_counts():
    """CX counts: LUCJ start vs double-factorized Trotter steps and the deepest Krylov circuits (C2H4O TS)."""
    r = load("qsd_resources", "C2H4O_rxn0724_TS.json")
    lucj, t50, t111 = r["lucj"]["cx"], r["trotter"]["0.001"]["cx"], r["trotter"]["1e-06"]["cx"]
    k50, k111 = r["trotter"]["0.001"]["df_rank"], r["trotter"]["1e-06"]["df_rank"]
    rows = [("LUCJ start (2 layers)", lucj, BLUE),
            (f"One Trotter step, DF rank {k50}", t50, ORANGE),
            (f"One Trotter step, DF rank {k111}", t111, ORANGE),
            ("Deepest circuit, HF start, 5 vectors (4 steps)", 4 * t50, MUTED),
            ("Deepest circuit, learned start, 3 vectors (LUCJ + 2 steps)", lucj + 2 * t50, BLUE)]
    fig, ax = plt.subplots(figsize=(12.4, 3.5))
    fig.subplots_adjust(left=.37, right=.93, top=.86, bottom=.2)
    y = np.arange(len(rows))[::-1].astype(float)
    y[3:] -= .0
    for (lab, v, col), yy in zip(rows, [4.6, 3.6, 2.6, 1.0, 0.0]):
        ax.barh(yy, v, color=col, alpha=.9 if col != MUTED else .55, height=.62)
        ax.text(v * 1.08, yy, f"{v:,}", va="center", fontsize=10.6, color=INK)
    ax.set_yticks([4.6, 3.6, 2.6, 1.0, 0.0], [lab for lab, _, _ in rows], fontsize=10.8)
    ax.axhline(1.8, color=RULE, lw=1)
    ax.set_xscale("log")
    ax.set(xlim=(500, 2e6), xlabel="Two-qubit (CX) gates")
    ax.set_title("C₂H₄O transition state, 32 qubits; first-order Trotter, one step per time step",
                 loc="left", fontsize=11.4, pad=8)
    clean(ax, axis="x")
    save(fig, "gate_counts", OUT)


def noqe_bars():
    """NOQE variants on the 4 FCI transition states (error / CCSD error)."""
    names = ["C2H4O_rxn0724_TS", "C3H4_rxn2391_TS", "C2H3N_rxn2858_TS", "C2H4O_rxn2507_TS"]
    ft = load("noqe_ft", "fci9.json")["per_molecule"]
    cols = [("Single LUCJ (network)", BLUE), ("NOQE, excited refs from CCSD/MP2", PURPLE),
            ("NOQE, excited refs from trained network", GOLD), ("Single LUCJ, per-molecule optimum", GRAYB),
            ("NOQE, all refs optimized per molecule", TEAL)]
    vals = []
    for n in names:
        fid = load("qsd_fidelity", f"{n}.json")
        e_fci, e_cc = fid["e_fci"], fid["e_ccsd"]
        rr = lambda E: (E - e_fci) / (e_cc - e_fci)  # noqa: E731
        nq = load("noqe", f"{n}.json")["variants"]["rl4n29f"]
        op = load("noqe_opt", f"{n}__rl4n29f.json")
        vals.append([rr(nq["single"]), rr(nq["noqe4"]), rr(ft[n]["v2_f20"]["E"]), rr(op["e_single_opt"]),
                     rr(op["e_noqe_opt"])])
    vals = np.array(vals)
    vals = np.vstack([vals, np.median(vals, 0)])
    labels = ["C₂H₄O\n(rxn 0724)", "C₃H₄\n(rxn 2391)", "C₂H₃N\n(rxn 2858)", "C₂H₄O\n(rxn 2507)", "Median"]
    fig, ax = plt.subplots(figsize=(12.4, 3.9))
    fig.subplots_adjust(left=.07, right=.985, top=.9, bottom=.3)
    w = .16
    for j, (lab, col) in enumerate(cols):
        ax.bar(np.arange(5) + (j - 2) * w, vals[:, j], w * .92, color=col, label=lab)
    ax.axhline(1, color=GREEN, lw=2.1, ls=(0, (6, 3)))
    ax.text(4.98, 1.12, "CCSD", color=GREEN, fontsize=10.2, weight="bold", ha="right", va="bottom")
    ax.axvline(3.5, color=RULE, lw=1)
    ax.set_xticks(range(5), labels, fontsize=10.6)
    ax.set(xlim=(-.55, 5.0), ylim=(0, 11.5), ylabel="Error ÷ CCSD error")
    ax.set_title("NOQE with four references (HF + three paired double excitations), exact FCI-space evaluation",
                 loc="left", fontsize=11.4, pad=8)
    clean(ax)
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.2), ncol=3, frameon=False, fontsize=10.2)
    save(fig, "noqe_bars", OUT)
    return vals


def noqe_v2():
    """NOQE v2 ceilings (one LUCJ layer, per-reference final rotation, optimized per molecule) and sampling noise."""
    names = ["C2H4O_rxn0724_TS", "C3H4_rxn2391_TS", "C2H3N_rxn2858_TS", "C2H4O_rxn2507_TS"]
    cfgs = [("greedy_dnoci_N1_L1_F", "Single LUCJ, 1 layer", GRAYB),
            ("greedy_dnoci_N4_L1_F", "NOQE, 4 determinants, 1 layer", PURPLE),
            ("greedy_dnoci_N8_L1_F", "NOQE, 8 determinants, 1 layer", TEAL)]
    vals = []
    for n in names:
        row = []
        for key, _, _ in cfgs:
            r = load("noqe_v2", f"{n}__opt__{key}.json")
            row.append(r["ratio_opt"])
        vals.append(row)
    vals = np.array(vals)
    vals = np.vstack([vals, np.median(vals, 0)])
    labels = ["C₂H₄O\n(rxn 0724)", "C₃H₄\n(rxn 2391)", "C₂H₃N\n(rxn 2858)", "C₂H₄O\n(rxn 2507)", "Median"]
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.0), gridspec_kw=dict(width_ratios=[1.25, 1]))
    fig.subplots_adjust(left=.065, right=.985, top=.88, bottom=.3, wspace=.24)
    ax = axes[0]
    w = .26
    for j, (_, lab, col) in enumerate(cfgs):
        ax.bar(np.arange(5) + (j - 1) * w, vals[:, j], w * .92, color=col, label=lab)
    ax.axhline(1, color=GREEN, lw=2.1, ls=(0, (6, 3)))
    ax.text(4.55, 1.12, "CCSD", color=GREEN, fontsize=10.2, weight="bold", ha="right", va="bottom")
    ax.axvline(3.5, color=RULE, lw=1)
    ax.set_xticks(range(5), labels, fontsize=10.2)
    ax.set(xlim=(-.5, 4.55), ylim=(0, 8.4), ylabel="Error ÷ CCSD error")
    ax.set_title("a   Per-molecule optimum, exact FCI-space evaluation", loc="left", fontsize=11.4, pad=8)
    clean(ax)
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.2), ncol=2, frameon=False, fontsize=10)
    ax = axes[1]
    s = load("noqe_v2", "noise_summary.json")
    eps = [e for e in s["eps"] if e > 0]
    tab = s["table"]
    ccsd_band(ax, .015)
    lines = [("noqe_N8_L1_F_opt", "NOQE, 8 determinants", TEAL, "D", "-"),
             ("noqe_N4_L1_F_opt", "NOQE, 4 determinants", PURPLE, "s", "-"),
             ("krylov_best_K10_rl4n29f", "Krylov (K ≤ 10), network start", BLUE, "o", "--"),
             ("krylov_best_K10_opt_rl4n29f", "Krylov (K ≤ 10), per-molecule optimum", NAVY, "^", ":")]
    for key, lab, col, mk, ls in lines:
        r = tab[key]["ratio"][1:]
        ax.plot(eps, r, color=col, marker=mk, ls=ls, ms=5, lw=2.2, label=lab)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(eps, ["10⁻⁶", "10⁻⁵", "10⁻⁴", "10⁻³", "10⁻²"])
    ax.set_yticks([.1, .3, 1, 3], ["0.1", "0.3", "1", "3"])
    ax.set(xlim=(6e-7, 1.6e-2), ylim=(.08, 8), xlabel="Relative noise ε per matrix element",
           ylabel="|Error| ÷ CCSD error")
    ax.set_title("b   Same noise model as the Krylov slide (4 TSs)", loc="left", fontsize=11.4, pad=8)
    ax.text(1.5e-2, 1.08, "CCSD", color=GREEN, fontsize=10.2, weight="bold", ha="right", va="bottom")
    clean(ax)
    ax.legend(loc="upper center", bbox_to_anchor=(.45, -.2), ncol=2, frameon=False, fontsize=9.6)
    save(fig, "noqe_v2", OUT)
    return vals


def main():
    OUT.mkdir(exist_ok=True)
    krylov_ladder()
    noise_qsd()
    gate_counts()
    v = noqe_bars()
    print("NOQE medians (single, NOQE CCSD/MP2, NOQE trained, single opt, NOQE opt):", np.round(v[-1], 2).tolist())
    v2 = noqe_v2()
    print("NOQE v2 medians (single 1 layer, 4 det, 8 det):", np.round(v2[-1], 2).tolist())
    print("wrote", sorted(p.name for p in OUT.glob("*.svg")))


if __name__ == "__main__":
    main()

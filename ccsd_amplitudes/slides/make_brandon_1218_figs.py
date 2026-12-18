#!/usr/bin/env python3
"""Figures for the 18 December update to Brandon (brandon_2026-12-18.md).

Reads only stored results (pretrain/opt_true/results/followups/{qsd_gpu,noqe_v2,noqe_v2_a12,noqe_opt,ranker_pilot}
and the amortization logs in rl_runs/noqe_amortize_*); writes SVGs to slides/figs_1218/.  Style as make_boss_figs.py.

    python3 make_brandon_1218_figs.py
"""
import glob
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh_tridiagonal

import boss_fig_data as data
from boss_diagrams import BLUE, GREEN, GREEN_FILL, INK, MUTED, NAVY, ORANGE, RULE, WARM, arrow, box, frame, text
from make_boss_figs import GOLD, PURPLE, clean, save

OUT = data.SLIDES / "figs_1218"
CC = data.ROOT / "ccsd_amplitudes"
RES = CC / "pretrain" / "opt_true" / "results" / "followups"
TEAL, GRAYB = "#0f766e", "#8a97a6"
TS = ["C2H4O_rxn0724_TS", "C3H4_rxn2391_TS", "C2H3N_rxn2858_TS", "C2H4O_rxn2507_TS"]
TS_LABEL = {"C2H4O_rxn0724_TS": "C₂H₄O (rxn 0724)", "C3H4_rxn2391_TS": "C₃H₄ (rxn 2391)",
            "C2H3N_rxn2858_TS": "C₂H₃N (rxn 2858)", "C2H4O_rxn2507_TS": "C₂H₄O (rxn 2507)"}
NAMES9 = (CC / "pretrain" / "rl" / "small_val.txt").read_text().split()


def load(*parts):
    return json.load(open(RES.joinpath(*parts)))


def ccsd_line(ax, x_right, label=True, y=1.0):
    ax.axhline(y, color=GREEN, lw=2.0, ls=(0, (6, 3)), zorder=6)
    if label:
        ax.text(x_right, y * 1.06, "CCSD", color=GREEN, fontsize=10, weight="bold", ha="right", va="bottom")


def short(name):
    f, r, kind = name.split("_")
    return f"{f.replace('2', '₂').replace('3', '₃').replace('4', '₄')} {r[3:]} {kind}"


# ---------------------------------------------------------------------- Krylov time step

def dt_dephasing():
    """Real-time Krylov: the spectral width sets dt; the lowest two states dephase by only ~1-3 degrees per step."""
    rows = []
    for n in NAMES9:
        rec = load("qsd_gpu", f"{n}.json")
        hi = -np.inf
        for s in rec["starts"].values():
            a, b = np.asarray(s["alphas"]), np.asarray(s["betas"])[: len(s["alphas"]) - 1]
            hi = max(hi, eigh_tridiagonal(a, b, eigvals_only=True).max() + rec.get("shift", 0.0))
        s = rec["starts"]["hf"]
        a, b = np.asarray(s["alphas"]), np.asarray(s["betas"])[: len(s["alphas"]) - 1]
        ev = eigh_tridiagonal(a, b, eigvals_only=True)
        gap = ev[1] - ev[0]
        width = hi - (ev[0] + rec.get("shift", 0.0))
        rows.append((n, width, gap, np.degrees(gap * np.pi / width)))
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 3.5), gridspec_kw=dict(width_ratios=[1, 1.25]))
    fig.subplots_adjust(left=.07, right=.985, top=.86, bottom=.3, wspace=.28)
    ax = axes[0]
    x = np.arange(len(rows))
    ax.bar(x - .2, [r[1] for r in rows], .38, color=MUTED, alpha=.7, label="Spectral width (sets Δt = π / width)")
    ax2 = ax.twinx()
    ax2.bar(x + .2, [r[2] for r in rows], .38, color=BLUE, label="E₁ − E₀")
    ax.set(ylabel="Spectral width (Ha)", ylim=(0, 44))
    ax2.set(ylabel="E₁ − E₀ (Ha)", ylim=(0, .75))
    ax2.spines[["top"]].set_visible(False)
    ax.set_xticks(x, [short(r[0]) for r in rows], rotation=35, ha="right", fontsize=9)
    ax.set_title("a   Width 20–29 Ha vs gap 0.1–0.4 Ha", loc="left", fontsize=11.4, pad=8)
    clean(ax)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", frameon=False, fontsize=9, ncol=2)
    ax = axes[1]
    ax.bar(x, [r[3] for r in rows], .6, color=TEAL)
    for xi, r in zip(x, rows):
        ax.text(xi, r[3] + .06, f"{r[3]:.1f}°", ha="center", fontsize=9.4, color=INK)
    ax.set(ylabel="Relative phase per step (degrees)", ylim=(0, 3.8))
    ax.set_xticks(x, [short(r[0]) for r in rows], rotation=35, ha="right", fontsize=9)
    ax.set_title("b   Lowest two states dephase by 0.7–3.2° per time step", loc="left", fontsize=11.4, pad=8)
    clean(ax)
    save(fig, "dt_dephasing", OUT)
    return rows


# ---------------------------------------------------------------------- NOCI-RSPT proxies

def proxies():
    """(a) Median proxy energies vs model-space size; (b) intruders without regularization (C2H3N TS)."""
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 3.7))
    fig.subplots_adjust(left=.07, right=.985, top=.87, bottom=.24, wspace=.26)
    ax = axes[0]
    styles = {("greedy_dnoci", "rs3"): ("NOCI-RS3, greedy", PURPLE, "-", "s"),
              ("t2", "rs3"): ("NOCI-RS3, largest |t₂|", PURPLE, ":", "s"),
              ("greedy_dnoci", "dnoci"): ("Dressed NOCI, greedy", TEAL, "-", "D"),
              ("t2", "dnoci"): ("Dressed NOCI, largest |t₂|", TEAL, ":", "D")}
    for (key, mode), (lab, col, ls, mk) in styles.items():
        curves = []
        for n in NAMES9:
            r = load("noqe_v2", f"{n}__select.json")
            rat = lambda E: (E - r["e_fci"]) / (r["e_ccsd"] - r["e_fci"])  # noqa: E731
            curves.append([rat(r["single"][mode])] + [rat(s[mode]) for s in r["sets"][key]])
        med = np.median(np.array(curves), 0)
        ax.plot(np.arange(1, len(med) + 1), med, color=col, ls=ls, marker=mk, ms=4, lw=2, label=lab)
    ccsd_line(ax, 16.3)
    ax.set(xlim=(.6, 16.5), ylim=(0, 7.2), xlabel="Determinants in the model space",
           ylabel="Error ÷ CCSD error (median of 9)")
    ax.set_title("a   σ-regularized first-order dressings: flat after ~4", loc="left", fontsize=11.4, pad=8)
    ax.legend(frameon=False, fontsize=9.4, loc="upper right")
    clean(ax)
    ax = axes[1]
    name = "C2H3N_rxn2858_TS"
    for tag, lab, col in (("_mp2", "plain MP2 amplitudes (σ = 0)", ORANGE), ("", "σ = 1.0 Eh⁻¹", PURPLE)):
        r = load("noqe_v2", f"{name}__select{tag}.json")
        rat = lambda E: (E - r["e_fci"]) / (r["e_ccsd"] - r["e_fci"])  # noqa: E731
        y = [rat(r["single"]["rs3"])] + [rat(s["rs3"]) for s in r["sets"]["t2"]]
        ax.plot(np.arange(1, len(y) + 1), y, color=col, marker="o", ms=4, lw=2, label=f"NOCI-RS3, {lab}")
    ax.set_yscale("symlog", linthresh=1)
    ax.axhline(0, color=RULE, lw=1)
    ccsd_line(ax, 16.3)
    ax.set(xlim=(.6, 16.5), xlabel="Determinants (largest-|t₂| order)", ylabel="(E − E_FCI) ÷ CCSD error")
    ax.set_title("b   Without regularization: intruders, far below FCI", loc="left", fontsize=11.4, pad=8)
    ax.legend(frameon=False, fontsize=9.4, loc="lower left")
    clean(ax)
    save(fig, "proxies", OUT)


# ---------------------------------------------------------------------- NOQE ceilings

def ratio_opt(name, key):
    p = RES / "noqe_v2" / f"{name}__opt__{key}.json"
    return json.load(open(p))["ratio_opt"] if p.exists() else np.nan


def ceiling_bars():
    cfgs = [("greedy_dnoci_N1_L1_F", "1 determinant (single LUCJ)", GRAYB),
            ("greedy_dnoci_N4_L1_F", "4 determinants", PURPLE),
            ("greedy_dnoci_N8_L1_F", "8 determinants", TEAL)]
    vals = np.array([[ratio_opt(n, k) for k, _, _ in cfgs] for n in TS])
    old = []
    for n in TS:
        r = load("noqe_opt", f"{n}__rl4n29f.json")
        old.append((r["e_noqe_opt"] - r["e_fci"]) / (r["e_ccsd"] - r["e_fci"]))
    vals = np.vstack([vals, np.median(vals, 0)])
    old = old + [float(np.median(old))]
    fig, ax = plt.subplots(figsize=(12.4, 3.8))
    fig.subplots_adjust(left=.065, right=.985, top=.88, bottom=.33)
    w = .26
    for j, (_, lab, col) in enumerate(cfgs):
        bars = ax.bar(np.arange(5) + (j - 1) * w, vals[:, j], w * .92, color=col, label=f"{lab}, one LUCJ layer")
        if j == 2:
            for b, v in zip(bars, vals[:, j]):
                ax.text(b.get_x() + b.get_width() / 2, max(v, 1.0) + .2, f"{v:.2f}", ha="center", fontsize=9.6,
                        color=TEAL, weight="bold")
    ax.scatter(np.arange(5), old, marker="_", s=900, lw=2.4, color=ORANGE, zorder=7,
               label="Earlier: 4 determinants, two layers, final rotation fixed")
    ccsd_line(ax, 4.55)
    ax.axvline(3.5, color=RULE, lw=1)
    ax.set_xticks(range(5), [TS_LABEL[n].replace(" (", "\n(") for n in TS] + ["Median"], fontsize=10.2)
    ax.set(xlim=(-.5, 4.55), ylim=(0, 8.4), ylabel="Error ÷ CCSD error")
    ax.set_title("Per-molecule optimum of all correlators and final orbital rotations (exact FCI-space NOQE energy)",
                 loc="left", fontsize=11.2, pad=8)
    clean(ax)
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.2), ncol=2, frameon=False, fontsize=9.6)
    save(fig, "ceiling_bars", OUT)
    return vals


def ceiling_curves():
    cfgs = [("greedy_dnoci_N1_L1_F", "1 det.", GRAYB), ("greedy_dnoci_N4_L1_F", "4 det.", PURPLE),
            ("greedy_dnoci_N8_L1_F", "8 det.", TEAL)]
    fig, axes = plt.subplots(1, 4, figsize=(12.4, 3.2), sharey=True)
    fig.subplots_adjust(left=.07, right=.99, top=.85, bottom=.2, wspace=.08)
    for ax, n in zip(axes, TS):
        for key, lab, col in cfgs:
            p = RES / "noqe_v2" / f"{n}__opt__{key}.json"
            if not p.exists():
                continue
            r = json.load(open(p))
            h = np.minimum.accumulate(np.array(r["history"]))
            y = (h - r["e_fci"]) / (r["e_ccsd"] - r["e_fci"])
            ax.plot(np.arange(1, len(y) + 1), y, color=col, lw=2, label=lab)
        ccsd_line(ax, 520, label=(n == TS[-1]))
        ax.set_yscale("log")
        ax.set(xlim=(0, 520), ylim=(.4, 20), xlabel="L-BFGS evaluations")
        ax.set_title(TS_LABEL[n], fontsize=10.6, pad=6)
        ax.set_yticks([.5, 1, 2, 5, 10], ["0.5", "1", "2", "5", "10"])
        clean(ax)
    axes[0].set_ylabel("Best error ÷ CCSD error")
    axes[0].legend(frameon=False, fontsize=9.4, loc="upper right")
    save(fig, "ceiling_curves", OUT)


# ---------------------------------------------------------------------- noise

def noise():
    s = load("noqe_v2", "noise_summary.json")
    eps = [e for e in s["eps"] if e > 0]
    tab = s["table"]
    fig, ax = plt.subplots(figsize=(7.6, 3.7))
    fig.subplots_adjust(left=.11, right=.98, top=.88, bottom=.3)
    ax.axhspan(.015, 1, color=GREEN_FILL, lw=0, zorder=0)
    lines = [("noqe_N8_L1_F_opt", "NOQE, 8 determinants, 1 layer", TEAL, "D", "-"),
             ("noqe_N4_L1_F_opt", "NOQE, 4 determinants, 1 layer", PURPLE, "s", "-"),
             ("krylov_best_K10_rl4n29f", "Krylov (best K ≤ 10), network start", BLUE, "o", "--"),
             ("krylov_best_K10_opt_rl4n29f", "Krylov (best K ≤ 10), per-molecule optimum", NAVY, "^", ":")]
    for key, lab, col, mk, ls in lines:
        ax.plot(eps, tab[key]["ratio"][1:], color=col, marker=mk, ls=ls, ms=5.5, lw=2.3, label=lab)
    ccsd_line(ax, 1.5e-2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(eps, ["10⁻⁶", "10⁻⁵", "10⁻⁴", "10⁻³", "10⁻²"])
    ax.set_yticks([.1, .3, 1, 3], ["0.1", "0.3", "1", "3"])
    ax.set(xlim=(6e-7, 1.6e-2), ylim=(.08, 8), xlabel="Relative noise ε on every overlap / Hamiltonian element",
           ylabel="|Error| ÷ CCSD error (4 TSs)")
    clean(ax)
    ax.legend(loc="upper center", bbox_to_anchor=(.45, -.2), ncol=2, frameon=False, fontsize=9)
    save(fig, "noise", OUT)


# ---------------------------------------------------------------------- ranker pilot

def ranker():
    r = load("ranker_pilot", "summary.json")["rows"]
    med = lambda k: float(np.median([v[k] for v in r.values()]))  # noqa: E731
    bars = [("True gradient\n(first order)", med("spearman_oracle_linear"), GREEN),
            ("χ = 64 MPS energy\n(29-orb. GRPO groups)", 0.983, BLUE),
            ("HF weight\n|⟨HF|ψ⟩|²", med("spearman_hf_weight"), GOLD),
            ("Learned ranker\n(new molecules)", med("spearman_head"), ORANGE)]
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 3.7), gridspec_kw=dict(width_ratios=[1, 1.15]))
    fig.subplots_adjust(left=.07, right=.985, top=.87, bottom=.27, wspace=.27)
    ax = axes[0]
    x = np.arange(len(bars))
    ax.bar(x, [b[1] for b in bars], .62, color=[b[2] for b in bars])
    for xi, b in zip(x, bars):
        ax.text(xi, b[1] + .02, f"{b[1]:.2f}", ha="center", fontsize=10.4, color=INK, weight="bold")
    ax.set_xticks(x, [b[0] for b in bars], fontsize=9.4)
    ax.set(ylim=(0, 1.12), ylabel="Spearman inside a GRPO group")
    ax.set_title("a   Ranking 8 nearby candidates = knowing the gradient", loc="left", fontsize=11.2, pad=8)
    clean(ax)
    ax = axes[1]
    steps = [p["step"] for p in next(iter(r.values()))["line"]["true"]][:5]
    for tag, lab, col in (("true", "along −g (true gradient)", GREEN), ("head", "along the learned ranker's −g", ORANGE)):
        y = np.array([[p["dE_mha"] for p in v["line"][tag][:5]] for v in r.values()])
        ax.plot(steps, np.median(y, 0), color=col, marker="o", lw=2.3, label=lab)
        ax.fill_between(steps, y.min(0), y.max(0), color=col, alpha=.12, lw=0)
    ax.axhline(0, color=RULE, lw=1)
    ax.set_xscale("log")
    ax.set(ylim=(-17, 40), xlabel="Step length in action space", ylabel="True energy change (mHa)")
    ax.set_title("b   Following the ranker: smaller gains, then worse", loc="left", fontsize=11.2, pad=8)
    ax.legend(frameon=False, fontsize=9.6, loc="upper left")
    clean(ax)
    save(fig, "ranker", OUT)


def exploit_chain():
    """The reward-hacking sequence documented for GRPO on a crystal generator with an MLIP reward (arXiv:2610.03880)."""
    fig, ax = frame((12.4, 2.6))
    steps = [("Unbounded E_hull reward", "policy moves to Li–O compositions\nthe MLIP puts far below its hull"),
             ("Clip at the hull", "drifts to sparse hulls,\nwhere E_hull ≈ 0 is easy"),
             ("Abstain on sparse hulls", "repacks single elements (fcc Mg):\n53.5% of the 'novel stable' set"),
             ("Penalize single elements", "+ KL to the pretrained model\n+ DFT spot checks: 63/67 hold")]
    w, gap = .232, .02
    for i, (t, d) in enumerate(steps):
        x0 = .005 + i * (w + gap)
        box(ax, x0, .2, w, .72, t, d, size=13.5, small=11, warm=(i < 3), highlighted=(i == 3))
        if i < 3:
            arrow(ax, x0 + w + .002, .56, x0 + w + gap - .002, .56, color=ORANGE)
    text(ax, .5, .07, "Each guard was added after the policy exploited the previous reward  (OMatGRPO, arXiv:2610.03880)",
         12, color=MUTED)
    save(fig, "exploit_chain", OUT)


# ---------------------------------------------------------------------- amortization

def amortize_data():
    rows = []
    for p in glob.glob(str(RES / "noqe_v2_a12" / "*__opt__greedy_dnoci_N4_L1_F.json")):
        r = json.load(open(p))
        rows.append((Path(p).name.split("__")[0], r["ratio_start"], r["ratio_opt"]))
    ts = np.array([n.endswith("_TS") for n, _, _ in rows])
    s = np.array([x[1] for x in rows])
    o = np.array([x[2] for x in rows])
    fig, ax = plt.subplots(figsize=(6.4, 3.9))
    fig.subplots_adjust(left=.13, right=.97, top=.9, bottom=.16)
    ax.axhspan(.1, 1, color=GREEN_FILL, lw=0, zorder=0)
    ax.scatter(s[~ts], o[~ts], s=16, color=GRAYB, alpha=.8, label=f"Reactants and products ({(~ts).sum()})")
    ax.scatter(s[ts], o[ts], s=20, color=TEAL, alpha=.9, label=f"Transition states ({ts.sum()})")
    ccsd_line(ax, 90)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set(xlim=(2, 100), ylim=(.15, 12), xlabel="Fitted correlators (start), error ÷ CCSD error",
           ylabel="Per-molecule optimum")
    ax.set_title("192 molecules, 12 orbitals, 4 determinants, 1 layer", loc="left", fontsize=11, pad=8)
    ax.legend(frameon=False, fontsize=9.2, loc="upper left")
    clean(ax, axis="both")
    save(fig, "amortize_data", OUT)
    return float(np.median(s)), float(np.median(o)), int((o < 1).sum()), len(o)


def read_log(run):
    p = CC / "rl_runs" / run / "log.jsonl"
    return [json.loads(ln) for ln in open(p)] if p.exists() else []


def amortize_curves():
    runs = [("noqe_amortize_v1", "Small network", BLUE), ("noqe_amortize_D_bigger", "Bigger network", NAVY),
            ("noqe_amortize_B2_recycle", "Recycled ×3", PURPLE)]
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.0), gridspec_kw=dict(width_ratios=[1.6, 1]))
    fig.subplots_adjust(left=.065, right=.94, top=.88, bottom=.34, wspace=.24)
    ax = axes[0]
    base = None
    for run, lab, col in runs:
        log = read_log(run)
        base = base or next((r for r in log if r["type"] == "baseline"), None)
        ep = [r for r in log if r["type"] == "epoch"]
        if not ep:
            continue
        x = [r["epoch"] for r in ep]
        ax.plot(x, [r["val"] for r in ep], color=col, lw=2, label=f"{lab}: validation")
        ax.plot(x, [r["train"] for r in ep], color=col, lw=1.2, ls=":", label=f"{lab}: training")
    if base:
        ax.axhline(base["val_start"], color=MUTED, lw=1.3, ls="--")
        ax.text(150, base["val_start"] * 1.03, "start (fitted correlators)", color=MUTED, fontsize=9.4, ha="right",
                va="bottom")
        ax.axhline(base["val_ceiling"], color=TEAL, lw=1.6, ls="--")
        ax.text(150, base["val_ceiling"] * 1.08, "per-molecule optimum", color=TEAL, fontsize=9.4, ha="right",
                va="bottom")
    ccsd_line(ax, 150, label=False)
    ax.set_yscale("log")
    ax.set_yticks([1, 2, 5, 10, 20], ["1", "2", "5", "10", "20"])
    ax.set(xlim=(0, 150), ylim=(.8, 25), xlabel="Epoch (NOQE-energy training)", ylabel="Median error ÷ CCSD error")
    ax.set_title("a   Energy training: stable, slow, then overfits", loc="left", fontsize=11.2, pad=8)
    ax.legend(frameon=False, fontsize=9, ncol=3, loc="upper center", bbox_to_anchor=(.5, -.17))
    clean(ax)
    ax = axes[1]
    log = read_log("noqe_amortize_A_warm")
    sup = [r for r in log if r["type"] == "sup"]
    if sup:
        x = [r["epoch"] for r in sup]
        ax.plot(x, [r["val"] for r in sup], color=ORANGE, marker="o", lw=2, label="validation energy")
        ax.plot(x, [r["test"] for r in sup], color=ORANGE, marker="s", ls="--", lw=1.6, label="test energy")
        ax2 = ax.twinx()
        ax2.plot(x, [r["mse"] for r in sup], color=MUTED, marker="^", lw=1.2, label="training fit (MSE)")
        ax2.set_yscale("log")
        ax2.set_ylabel("Parameter MSE", color=MUTED)
        ax2.spines[["top"]].set_visible(False)
    if base:
        ax.axhline(base["val_start"], color=MUTED, lw=1.3, ls="--")
    ax.set(xlabel="Epoch of regression on the optima", ylabel="Median error ÷ CCSD error", ylim=(0, 110))
    ax.set_title("b   Warm start on the optima: worse", loc="left", fontsize=11.2, pad=8)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = (ax2.get_legend_handles_labels() if sup else ([], []))
    ax.legend(h1 + h2, l1 + l2, frameon=False, fontsize=9, ncol=2, loc="upper center", bbox_to_anchor=(.5, -.17))
    clean(ax)
    save(fig, "amortize_curves", OUT)


def main():
    OUT.mkdir(exist_ok=True)
    rows = dt_dephasing()
    print("dt: phase per step (deg)", [round(r[3], 2) for r in rows])
    proxies()
    v = ceiling_bars()
    print("ceiling medians (1, 4, 8 det.):", np.round(v[-1], 2).tolist())
    ceiling_curves()
    noise()
    ranker()
    exploit_chain()
    print("amortization data (start median, optimum median, below CCSD, n):", amortize_data())
    amortize_curves()
    print("wrote", sorted(p.name for p in OUT.glob("*.svg")))


if __name__ == "__main__":
    main()

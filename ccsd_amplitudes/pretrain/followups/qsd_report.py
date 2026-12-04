#!/usr/bin/env python3
"""Tables and figures for the QSCI-vs-QSD question (Brandon, 3 Dec 2026), on the 9 FCI molecules of small_val.

Part 1 (existing data: task1 QSCI runs + FCI references): does QSCI reward a physically good start?  Brandon's
HF-overlap proxy |c_HF(exact) - c_HF(LUCJ)| and the HF weight vs the QSCI error (Lin protocol, 5-seed means).
Part 2 (qsd_fidelity.py results, when present): ground-state fidelity and noiseless Krylov QSD error per start,
and how well the proxy tracks them.

    python -m pretrain.followups.qsd_report            # prints tables, writes slides/fig_qsd_*.png
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
T1 = ROOT / "pretrain" / "opt_true" / "results" / "followups" / "task1_sqd_vs_lin"
QF = ROOT / "pretrain" / "opt_true" / "results" / "followups" / "qsd_fidelity"
OUT = ROOT / "slides"

SURF, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
BLUE, ORANGE, AQUA, VIOLET, GRAY = "#2a78d6", "#eb6834", "#1baf7a", "#6250d6", "#8c8b86"
plt.rcParams.update({"font.size": 12, "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "figure.facecolor": SURF, "axes.facecolor": SURF})
STARTS = {"fci": ("exact ground state (FCI)", INK, "*"),
          "hf": ("Hartree–Fock", GRAY, "s"),
          "truncated": ("Lin: truncated t2", ORANGE, "v"),
          "cdf_lin": ("Lin: compressed DF", AQUA, "D"),
          "label": ("our optimize=True label", VIOLET, "^"),
          "pre4": ("network, pretrained", "#7fb2ea", "o"),
          "rl4L": ("network + RL (rl4L)", "#1c5cab", "P"),
          "rl4n29f": ("network + RL (rl4n29f)", BLUE, "o")}
CANDS = ["truncated", "cdf_lin", "label", "pre4", "rl4L", "rl4n29f"]


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def pooled_spearman(recs, sub, a, b):
    """Spearman over (molecule, start) pairs after centring both variables within each molecule."""
    xs, ys = [], []
    for n in sorted({r["n"] for r in recs}):
        rs = [r for r in recs if r["n"] == n and r["c"] in sub and r.get(a) is not None and r.get(b) is not None]
        if len(rs) < 3:
            continue
        va, vb = np.array([r[a] for r in rs], float), np.array([r[b] for r in rs], float)
        xs += list(va - va.mean())
        ys += list(vb - vb.mean())
    return spearmanr(xs, ys)[0]


def per_molecule_spearman(recs, sub, a, b):
    out = []
    for n in sorted({r["n"] for r in recs}):
        rs = [r for r in recs if r["n"] == n and r["c"] in sub and r.get(a) is not None and r.get(b) is not None]
        if len(rs) >= 3:
            out.append(spearmanr([r[a] for r in rs], [r[b] for r in rs])[0])
    return float(np.nanmean(out)), out


# ===================================================================== part 1: QSCI (existing data)
def load_qsci():
    fci = json.load(open(T1 / "fci_refs.json"))
    rows = json.load(open(T1 / "summary_smallval.json"))["rows"]
    recs = []
    for r in rows.values():
        n, c = r["name"], r["cand"]
        if n not in fci:
            continue
        e_fci, c0x = fci[n]["e_fci"], fci[n]["c_hf"]
        q = [r["seeds"][s]["lin"]["mean"] for s in r["seeds"] if "lin" in r["seeds"][s]]
        c0 = float(np.sqrt(r["p_hf"]))
        recs.append(dict(n=n, c=c, p_hf=r["p_hf"], p_hf_fci=c0x ** 2, proxy=abs(c0 - c0x),
                         qerr=1e3 * (np.mean(q) - e_fci), lerr=1e3 * (r["e_lucj"] - e_fci),
                         ccsd_err=1e3 * (r["refs"]["ccsd"] - e_fci)))
    # QSCI from the exact ground state (qsci_fci_start.py + task1 `diag`): mean of the 10 batch energies per seed
    diag = ROOT / "runs_ot" / "energy_tasks" / "task1_sqd_vs_lin" / "diag"
    for n in sorted(fci):
        q = []
        for f in sorted(diag.glob(f"{n}__fci__s*__lin.json")):
            b = json.load(open(f))["batches"]
            if len(b) == 10:
                q.append(np.mean([x["energy"] for x in b]))
        if q:
            recs.append(dict(n=n, c="fci", p_hf=fci[n]["c_hf"] ** 2, p_hf_fci=fci[n]["c_hf"] ** 2, proxy=0.0,
                             qerr=1e3 * (np.mean(q) - fci[n]["e_fci"]), lerr=None, n_seeds=len(q)))
    return recs


def part1():
    recs = load_qsci()
    print("== Part 1: QSCI (Lin protocol, 1e5 samples, 5-seed means) on the 9 FCI molecules")
    print(f"{'start':24s} {'p_HF':>6s} {'|dc0|':>6s} {'QSCI err':>9s} {'LUCJ err':>9s}   (means; mHa)")
    for c in CANDS:
        rs = [r for r in recs if r["c"] == c]
        print(f"{STARTS[c][0]:24s} {np.mean([r['p_hf'] for r in rs]):6.3f} {np.mean([r['proxy'] for r in rs]):6.3f} "
              f"{np.mean([r['qerr'] for r in rs]):9.2f} {np.mean([r['lerr'] for r in rs]):9.1f}")
    print(f"{'exact (FCI)':24s} {np.mean([r['p_hf_fci'] for r in recs if r['c'] == 'label']):6.3f}")
    fx = {r["n"]: r for r in recs if r["c"] == "fci"}
    if fx:
        print(f"  QSCI from the exact ground state, {len(fx)} molecules (seeds {sorted({r['n_seeds'] for r in fx.values()})}):"
              f" mean {np.mean([r['qerr'] for r in fx.values()]):.2f} mHa")
        for c in CANDS:
            d = [r["qerr"] - fx[r["n"]]["qerr"] for r in recs if r["c"] == c and r["n"] in fx]
            print(f"    {STARTS[c][0]:24s} minus exact start: mean {np.mean(d):+7.2f} mHa, "
                  f"candidate better on {sum(x < 0 for x in d)}/{len(d)}")
    for lab, sub in [("all 6", CANDS), ("without cdf_lin", [c for c in CANDS if c != "cdf_lin"]),
                     ("label + network", ["label", "pre4", "rl4L", "rl4n29f"])]:
        print(f"  Spearman with the QSCI error, {lab}:  " + ",  ".join(
            f"{a} {per_molecule_spearman(recs, sub, a, 'qerr')[0]:+.2f} per molecule / "
            f"{pooled_spearman(recs, sub, a, 'qerr'):+.2f} pooled"
            for a in ("proxy", "p_hf", "lerr")))

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    ax = axes[0]
    for c in CANDS:
        rs = [r for r in recs if r["c"] == c]
        lab, col, mk = STARTS[c]
        ax.scatter([r["lerr"] for r in rs], [r["qerr"] for r in rs], color=col, marker=mk, s=38, alpha=0.35,
                   edgecolors="none")
        ax.scatter([np.median([r["lerr"] for r in rs])], [np.median([r["qerr"] for r in rs])], color=col, marker=mk,
                   s=170, edgecolors=INK, linewidths=1.0, label=lab, zorder=4)
    if fx:
        qm = np.median([r["qerr"] for r in fx.values()])
        ax.axhline(qm, color=INK, ls="--", lw=1.4, zorder=2)
        ax.text(2600, qm * 1.07, "start = exact ground state", color=INK, fontsize=10, ha="right")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("energy error of the LUCJ start vs FCI (mHa, log)")
    ax.set_ylabel("QSCI energy error vs FCI (mHa, log)")
    ax.set_title("QSCI does not reward a physically good start", color=INK, fontsize=13)
    style(ax)
    ax.legend(fontsize=9, frameon=False, loc="upper left")
    ax = axes[1]
    for c in CANDS:
        rs = [r for r in recs if r["c"] == c]
        lab, col, mk = STARTS[c]
        ax.scatter([r["p_hf"] for r in rs], [r["qerr"] for r in rs], color=col, marker=mk, s=38, alpha=0.35,
                   edgecolors="none")
        ax.scatter([np.median([r["p_hf"] for r in rs])], [np.median([r["qerr"] for r in rs])], color=col, marker=mk,
                   s=170, edgecolors=INK, linewidths=1.0, zorder=4)
    px = [r["p_hf_fci"] for r in recs if r["c"] == "label"]
    ax.axvspan(min(px), max(px), color=GRID, alpha=0.8, zorder=0)
    ax.text(np.median(px), 50, "exact ground state\n(FCI, 9 molecules)", ha="center", color=INK2, fontsize=10)
    if fx:
        ax.scatter([r["p_hf"] for r in fx.values()], [r["qerr"] for r in fx.values()], color=INK, marker="*",
                   s=150, zorder=5, label="start = exact ground state")
        ax.legend(fontsize=9, frameon=False, loc="upper left")
    ax.set_yscale("log")
    ax.set_xlabel("weight of the HF determinant in the start, |⟨HF|ψ⟩|²")
    ax.set_title("what QSCI rewards: spreading weight off HF", color=INK, fontsize=13)
    style(ax)
    fig.tight_layout()
    fig.savefig(OUT / "fig_qsd_qsci_physics.png", dpi=170)
    print(f"  -> {OUT / 'fig_qsd_qsci_physics.png'}")
    return recs


# ===================================================================== part 2: fidelity + Krylov QSD
def load_qsd():
    out = []
    for f in sorted(QF.glob("*.json")):
        d = json.load(open(f))
        for c, s in d.get("starts", {}).items():
            out.append(dict(n=d["name"], c=c, F=s["fidelity"], one_minus_F=1 - s["fidelity"], c_hf=s["c_hf"],
                            proxy=s["proxy_dc0"], lerr=s["err_start_mha"], krylov=s.get("krylov_err_mha"),
                            ccsd_err=1e3 * (d["e_ccsd"] - d["e_fci"]), e_corr=1e3 * (d["e_hf"] - d["e_fci"])))
    return out


def dim_to_reach(errs, target):
    for k, e in enumerate(errs, 1):
        if e <= target:
            return k
    return None


def part2():
    recs = load_qsd()
    if not recs:
        print("== Part 2: no qsd_fidelity results yet")
        return
    mols = sorted({r["n"] for r in recs})
    print(f"\n== Part 2: ground-state fidelity and noiseless Krylov QSD ({len(mols)} molecules)")
    order = ["hf"] + CANDS
    # Krylov comparisons only on molecules where every Krylov start finished, so all curves share one molecule set
    kry = ["hf", "rl4n29f", "label", "cdf_lin", "truncated", "rl4L"]
    full = [n for n in mols if all(any(r["n"] == n and r["c"] == c and r["krylov"] and len(r["krylov"]) >= 12
                                       for r in recs) for c in kry)]
    for r in recs:
        if r["n"] not in full:
            r["krylov"] = None
    print(f"  Krylov on the {len(full)} molecules with every start complete: {', '.join(full)}")
    bad = [(r["n"], r["c"], min(r["krylov"])) for r in recs if r["krylov"] and min(r["krylov"]) < -1e-3]
    print(f"  variational check (every Krylov energy >= E_FCI): {'ok' if not bad else bad}")
    kmax = max((len(r["krylov"]) for r in recs if r["krylov"]), default=0)
    print(f"{'start':24s} {'F':>6s} {'|dc0|':>6s} {'E err':>8s}" + "".join(f" {'K' + str(k):>7s}" for k in
                                                                       (1, 2, 4, 8, 12) if k <= kmax))
    for c in order:
        rs = [r for r in recs if r["c"] == c]
        if not rs:
            continue
        line = (f"{STARTS[c][0]:24s} {np.median([r['F'] for r in rs]):6.3f} {np.median([r['proxy'] for r in rs]):6.3f} "
                f"{np.median([r['lerr'] for r in rs]):8.1f}")
        for k in (1, 2, 4, 8, 12):
            if k > kmax:
                continue
            ks = [r["krylov"][k - 1] for r in rs if r["krylov"] and len(r["krylov"]) >= k]
            line += f" {np.median(ks):7.2f}" if ks else f" {'-':>7s}"
        print(line + f"   (medians, n={len(rs)})")
    print(f"  CCSD error vs FCI: median {np.median([r['ccsd_err'] for r in recs if r['c'] == 'hf']):.2f} mHa")
    for lab, sub in [("all starts", order), ("LUCJ starts", CANDS), ("without cdf_lin", [c for c in order if c != "cdf_lin"])]:
        print(f"  Spearman of 1-F with: proxy {per_molecule_spearman(recs, sub, 'proxy', 'one_minus_F')[0]:+.2f}, "
              f"start energy {per_molecule_spearman(recs, sub, 'lerr', 'one_minus_F')[0]:+.2f}   ({lab}, per molecule)")
    for k in (2, 4, 8, 12):
        if k > kmax:
            continue
        for r in recs:
            r[f"k{k}"] = r["krylov"][k - 1] if r["krylov"] and len(r["krylov"]) >= k else None
        print(f"  Krylov error at dim {k:2d} vs: 1-F {per_molecule_spearman(recs, order, 'one_minus_F', f'k{k}')[0]:+.2f}, "
              f"proxy {per_molecule_spearman(recs, order, 'proxy', f'k{k}')[0]:+.2f}, "
              f"start energy {per_molecule_spearman(recs, order, 'lerr', f'k{k}')[0]:+.2f}  (per molecule, all starts)")
    for target, lab in (("ccsd", "the CCSD error"), (1.6, "1.6 mHa")):
        print(f"  Krylov dimension to reach {lab} (per molecule; median, '>12' counted as 13):")
        for c in order:
            rs = [r for r in recs if r["c"] == c and r["krylov"]]
            if rs:
                ds = [dim_to_reach(r["krylov"], r["ccsd_err"] if target == "ccsd" else target) for r in rs]
                print(f"    {STARTS[c][0]:24s} median {np.median([d or 13 for d in ds]):4.1f}   "
                      + " ".join(str(d) if d else f">{len(r['krylov'])}" for d, r in zip(ds, rs)))

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    ax = axes[0]
    for c in order:
        rs = [r for r in recs if r["c"] == c and r["krylov"]]
        if not rs:
            continue
        L = min(len(r["krylov"]) for r in rs)
        med = np.median(np.array([r["krylov"][:L] for r in rs]), axis=0)
        lab, col, mk = STARTS[c]
        ax.plot(range(1, L + 1), med, color=col, marker=mk, ms=6, lw=2, label=f"{lab} (n={len(rs)})")
    cc = np.median([r["ccsd_err"] for r in recs if r["c"] == "hf"])
    ax.axhline(cc, color=INK2, ls="--", lw=1.2)
    ax.text(1.05, cc * 1.12, "CCSD", color=INK2, fontsize=10)
    ax.axhline(1.6, color=INK2, ls=":", lw=1.2)
    ax.text(1.05, 1.6 * 1.12, "chemical accuracy", color=INK2, fontsize=10)
    ax.set_yscale("log")
    ax.set_xlabel("Krylov dimension (noiseless Krylov QSD)")
    ax.set_ylabel("energy error vs FCI (mHa, median, log)")
    ax.set_title("Krylov QSD does reward a good start", color=INK, fontsize=13)
    ax.legend(fontsize=8.5, frameon=False)
    style(ax)
    ax = axes[1]
    for c in order:
        rs = [r for r in recs if r["c"] == c]
        if not rs:
            continue
        lab, col, mk = STARTS[c]
        ax.scatter([max(r["proxy"], 1e-4) for r in rs], [r["F"] for r in rs], color=col, marker=mk, s=60,
                   edgecolors=INK, linewidths=0.5, label=lab)
    ax.set_xscale("log")
    ax.set_xlabel("Brandon's proxy |c_HF(exact) − c_HF(start)| (log)")
    ax.set_ylabel("ground-state fidelity |⟨FCI|ψ⟩|²")
    ax.set_title("cheap HF-overlap proxy vs true overlap", color=INK, fontsize=13)
    style(ax)
    fig.tight_layout()
    fig.savefig(OUT / "fig_qsd_krylov.png", dpi=170)
    print(f"  -> {OUT / 'fig_qsd_krylov.png'}")
    return recs


def slide_figure(q1, q2, figsize=(16, 4.9), name="fig_qsd_slide.png"):
    """One-row figure (slide, poster): QSCI vs start energy | Krylov QSD error vs dimension | fidelity by start."""
    if not q2:
        return
    fig, axes = plt.subplots(1, 3, figsize=figsize, gridspec_kw=dict(width_ratios=[1, 1.05, 0.95]))
    ax = axes[0]
    for c in CANDS:
        rs = [r for r in q1 if r["c"] == c]
        lab, col, mk = STARTS[c]
        ax.scatter([np.median([r["lerr"] for r in rs])], [np.median([r["qerr"] for r in rs])], color=col, marker=mk,
                   s=190, edgecolors=INK, linewidths=1.0, label=lab, zorder=4)
    fx = [r for r in q1 if r["c"] == "fci"]
    if fx:
        qm = np.median([r["qerr"] for r in fx])
        ax.axhline(qm, color=INK, ls="--", lw=1.4)
        ax.text(250, qm * 0.94, "start = exact ground state", color=INK, fontsize=11, ha="center", va="top")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(5.0, 130)
    ax.set_xlabel("energy error of the start (mHa)")
    ax.set_ylabel("QSCI error (mHa, 10⁵ samples)")
    ax.set_title("QSCI: the start's energy is not what matters", color=INK, fontsize=13)
    style(ax)
    ax = axes[1]
    order = ["hf"] + CANDS
    for c in order:
        rs = [r for r in q2 if r["c"] == c and r["krylov"]]
        if not rs:
            continue
        L = min(len(r["krylov"]) for r in rs)
        med = np.median(np.array([r["krylov"][:L] for r in rs]), axis=0)
        lab, col, mk = STARTS[c]
        ax.plot(range(1, L + 1), med, color=col, marker=mk, ms=6, lw=2.2, label=lab)
    cc = np.median([r["ccsd_err"] for r in q2 if r["c"] == "hf"])
    ax.axhline(cc, color=INK2, ls="--", lw=1.2)
    ax.text(ax.get_xlim()[1], cc * 1.1, "CCSD ", color=INK2, fontsize=11, ha="right")
    ax.set_yscale("log")
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    ax.set_xlabel("Krylov dimension")
    ax.set_ylabel("Krylov QSD error (mHa, median)")
    ax.set_title("Krylov QSD: the start matters", color=INK, fontsize=13)
    ax.legend(fontsize=9, frameon=False, loc="upper right")
    style(ax)
    ax = axes[2]
    for i, c in enumerate(order):
        rs = [r for r in q2 if r["c"] == c]
        if not rs:
            continue
        lab, col, mk = STARTS[c]
        ys = [r["F"] for r in rs]
        ax.scatter(np.full(len(ys), i) + np.linspace(-0.12, 0.12, len(ys)), ys, color=col, marker=mk, s=40,
                   alpha=0.6, edgecolors="none")
        ax.scatter([i], [np.median(ys)], color=col, marker=mk, s=200, edgecolors=INK, linewidths=1.0, zorder=4)
    ax.set_xticks(range(len(order)), ["HF", "trunc.", "Lin cDF", "label", "pre-\ntrained", "RL\n(L)", "RL\n(n29)"],
                  fontsize=10)
    ax.set_ylabel("overlap with ground state |⟨FCI|ψ⟩|²")
    ax.set_title("fidelity of each start", color=INK, fontsize=13)
    style(ax)
    fig.tight_layout()
    fig.savefig(OUT / name, dpi=170)
    print(f"  -> {OUT / name}")


if __name__ == "__main__":
    q1 = part1()
    q2 = part2()
    slide_figure(q1, q2)
    slide_figure(q1, q2, figsize=(19, 4.75), name="fig_qsd_poster.png")

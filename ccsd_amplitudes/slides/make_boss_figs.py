#!/usr/bin/env python3
"""Render scientific SVGs for the December slides and 18 × 24 inch poster.

Run with Python, Matplotlib and NumPy from any directory. Use
--refresh-measurements (requires h5py) to refresh the compact snapshot from
the local raw artifacts described in boss_fig_data.py. Neither mode runs
training, diagonalization, or quantum circuit simulation.
"""

import argparse

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

import boss_diagrams as diagrams
import boss_fig_data as data
from boss_diagrams import BLUE, GREEN, GREEN_FILL, INK, LIGHT, MUTED, NAVY, ORANGE, QUANTUM_FILL, RULE


BRIEF = data.SLIDES / "brief_figs"
POSTER = data.ROOT / "poster_2026-12-07" / "figs"
GOLD, PURPLE, GRID = "#9c711d", "#73558e", "#e5e9ef"
STYLES = {
    "rl4n29f": ("ML-LUCJ + GRPO", BLUE, "o", "-"),
    "label": ("Our amplitude fit", PURPLE, "s", "--"),
    "truncated": ("Lin: truncated", GOLD, "^", "-."),
    "cdf_lin": ("Lin: compressed", ORANGE, "D", "-"),
    "hf": ("Hartree–Fock", MUTED, "v", ":"),
    "fci": ("FCI start (QSCI only)", INK, "*", "None"),
}
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11.6,
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": RULE,
    "axes.titleweight": "bold",
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "mathtext.fontset": "dejavusans",
    "svg.fonttype": "none",
    "svg.hashsalt": "lucj-december-research-brief",
})


def save(fig, name, directory=BRIEF):
    fig.savefig(directory / f"{name}.svg", facecolor="white", metadata={"Date": None})
    plt.close(fig)


def clean(ax, axis="y"):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=3, color=RULE)
    ax.set_axisbelow(True)
    ax.grid(axis=axis, color=GRID, lw=.8)


def ts_errors(snapshot):
    fig = plt.figure(figsize=(5.4, 3.12))
    ax = fig.add_axes((.16, .21, .805, .72))
    groups = [
        [v["ccsd_err_mha"] for n, v in snapshot["krylov"].items() if not n.endswith("_TS")],
        [v["ccsd_err_mha"] for n, v in snapshot["krylov"].items() if n.endswith("_TS")],
    ]
    for i, (ys, color) in enumerate(zip(groups, [MUTED, BLUE])):
        x = i + np.linspace(-.082, .082, len(ys))
        ax.scatter(x, ys, s=44, color=color, alpha=.72, linewidth=0)
        ax.hlines(np.mean(ys), i - .19, i + .19, color=color, lw=2.5)
        ax.text(i + .215, np.mean(ys), f"{np.mean(ys):.1f}", color=color, va="center", weight="bold")
    ax.set_xticks([0, 1], ["Reactants / products\n(n = 5)", "Transition states\n(n = 4)"])
    ax.set(xlim=(-.48, 1.63), ylim=(0, 16), ylabel="CCSD error vs FCI (mHa)")
    clean(ax)
    save(fig, "ts_errors")


def pretraining_fit():
    # Published medians on val89 for the all-size models at their evaluation budgets:
    # docs/chem_frame_pretraining.md §3. These are separate models, not a training curve.
    fig = plt.figure(figsize=(5.6, 3.52))
    ax = fig.add_axes((.145, .187, .827, .74))
    y = [.377, .336, .317]
    sizes = [1, 4, 8]
    ax.bar(range(3), y, color=["#bcd5eb", "#76a6cc", BLUE], width=.54, zorder=2)
    ax.axhline(.336, color=ORANGE, ls="--", lw=1.25, zorder=3)
    for i, v in enumerate(y):
        ax.text(i, v + .011, f"{v:.3f}", ha="center", color=NAVY, weight="bold")
    ax.set_xticks(range(3), sizes)
    ax.set(xlabel="Learned rotation updates", ylabel=r"Relative $t_2$ residual", ylim=(0, .45))
    ax.text(2.39, .420, "– –  Separate fit: 0.336", color=ORANGE, ha="right", fontsize=9.7)
    clean(ax)
    save(fig, "pretraining_fit")


def parameter_sizes(groups, *, poster=False):
    fig = plt.figure(figsize=(6.83, 2.71) if poster else (6.72, 3.35))
    ax = fig.add_axes((.128, .247, .847, .602) if poster else (.128, .215, .847, .645))
    x = np.arange(len(groups))
    values = np.array([g.mean(0) for g in groups])
    keys = [("Independent amplitude fit", ORANGE, "s", "--"),
            ("Pretrained", MUTED, "^", ":"),
            STYLES["rl4n29f"]]
    ax.axvspan(2.63, 3.36, color=LIGHT, lw=0)
    for y, (label, color, marker, ls) in zip(values.T, keys):
        ax.plot(x, y, marker=marker, linestyle=ls, color=color, lw=2, ms=6, label=label)
    ticks = [f"{size}\n(n = {len(a)})" for size, a in zip(("15–16", "17–18", "19", "29"), groups)]
    ax.set_xticks(x, ticks)
    ax.set(xlim=(-.25, 3.38), ylim=(48, 74), xlabel="Active spatial orbitals",
           ylabel="CCSD recovery (%)" if poster else "CCSD correlation recovered (%)")
    for j in (0, 2):
        ax.annotate(f"{values[3, j]:.1f}", (3, values[3, j]), xytext=(8, 0),
                    textcoords="offset points", va="center", color=keys[j][1], weight="bold", fontsize=10.6)
    clean(ax)
    ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(-.006, 1.032), ncol=3, fontsize=9.7,
              columnspacing=1.3, handletextpad=.45, borderaxespad=0)
    save(fig, "parameter_sizes", POSTER if poster else BRIEF)


def warm_start():
    fig = plt.figure(figsize=(6.72, 3.35))
    ax = fig.add_axes((.128, .185, .847, .721))
    for tag, (steps, best) in data.warm_start().items():
        label, color, _, ls = STYLES[tag]
        ax.plot(steps, np.ma.masked_less(best, 0), ls=ls, color=color, lw=2.2 if tag == "rl4n29f" else 1.55,
                label=label)
    ax.axhline(80, color=RULE, lw=1.05, ls="--", zorder=0)
    ax.text(1.0, 82.4, "80% target", color=MUTED, fontsize=10)
    ax.set_xscale("symlog", linthresh=10, linscale=.65)
    ax.set_xticks([0, 5, 10, 25, 50, 100, 150], ["0", "5", "10", "25", "50", "100", "150"])
    ax.set(xlim=(0, 152), ylim=(0, 94), xlabel="Exact energy-gradient evaluations after initialization",
           ylabel="Best CCSD correlation recovered (%)")
    clean(ax)
    ax.legend(frameon=False, loc="lower right", fontsize=9.7, ncol=2, columnspacing=1.05)
    save(fig, "warm_start")


def mode_spectrum(means):
    fig = plt.figure(figsize=(6.4, 2.94))
    ax = fig.add_axes((.125, .22, .84, .68))
    ax.bar(range(8), means, color=[ORANGE if i in (0, 4) else BLUE for i in range(8)], width=.57, zorder=3)
    ax.axhline(0, color=RULE, lw=.9)
    ax.set_xticks(range(8))
    ax.set(xlabel="Mode index in the default order", ylabel=r"Mean mode eigenvalue $w_k$", ylim=(-.72, .72))
    for i, dy in ((0, -13), (4, 7)):
        ax.annotate(f"{means[i]:+.2f}", (i, means[i]), xytext=(0, dy), textcoords="offset points",
                    ha="center", color=ORANGE, fontsize=10.2, weight="bold")
    clean(ax)
    save(fig, "mode_spectrum")


def layout_chart(methods, topology, *, poster=False):
    fig = plt.figure(figsize=(7.0, 2.73) if poster else (7.1, 3.72))
    ax = fig.add_axes((.123, .212, .853, .666) if poster else (.123, .16, .853, .722))
    heavy = topology == "heavy-hex"
    baselines = ["identity", "best_of_10_random", "best_heuristic", "best_of_125_random", "library_best"]
    if heavy:
        baselines.insert(1, "random")
    model = f"{topology}_full_s0"
    models = [f"{model}:top1", *(f"{model}:top{k}+LUCJ" for k in range(2, 6))]

    def series(keys, color, marker, lw, ls, z):
        pts = [methods[k] for k in keys]
        x = np.log10([1 + p["calls"] for p in pts])
        m, low, high = np.array([p["robust"] for p in pts]).T
        ax.errorbar(x, m, yerr=[m - low, high - m], color=color, marker=marker, linestyle=ls,
                    lw=lw, elinewidth=1.0, ecolor="#a4bed6" if color == BLUE else "#c99783",
                    capsize=2.5, ms=6.0, mec="white", mew=.6, zorder=z)
        return x, m

    xb, yb = series(baselines, ORANGE, "D", 1.3, "none", 2)
    xm, ym = series(models, BLUE, "o", 2.0, "-", 3)
    tx = [0, 2, 5, 10, 23, 125, 400]
    ax.set_xticks(np.log10(1 + np.array(tx)), [str(t) for t in tx])
    ax.set(xlim=(-.14, 2.75), xlabel="LUCJ evaluations to select a layout (log₁₀ of calls + 1)",
           ylabel="CCSD recovery (%)" if poster else "CCSD correlation recovered (%)",
           ylim=(18, 59) if heavy else (70.5, 79.5))
    clean(ax)
    if heavy:
        # Baselines' Pareto frontier on means: best quality reachable with at most c evaluations.
        order = np.argsort(xb, kind="stable")
        front = np.maximum.accumulate(yb[order])
        fx = np.concatenate([[-.14], xb[order], [2.75]])
        fy = np.concatenate([[front[0]], front, [front[-1]]])
        lo, hi = ax.get_ylim()
        ax.fill_between(fx, lo, fy, step="post", color="#f5e5dc", lw=0, zorder=0)
        ax.fill_between(fx, fy, hi, step="post", color="#e6eff8", lw=0, zorder=0)
        ax.step(fx, fy, where="post", color=ORANGE, lw=1.3, ls=(0, (4, 3)), zorder=1)
        ax.text(2.16, 20.6, "Reachable by\nunlearned baselines", color=ORANGE, ha="center", va="bottom",
                fontsize=9.8, style="italic", linespacing=1.12)
        ax.text(1.2, 42.4, "Beyond the\nbaseline frontier", color=BLUE, ha="center", va="bottom",
                fontsize=9.8, style="italic", linespacing=1.12)
        if np.any(ym <= front[-1]):
            raise ValueError("A learned point no longer lies beyond the baselines' frontier.")
        if poster:
            t = data.selection_times()
            labels = [f"{ym[0]:.1f}% in {t['top1']:.2f} s", f"{ym[-1]:.1f}% in {t['top5']:.1f} s",
                      f"Library: {yb[-1]:.1f}% in {t['library']:.0f} s", f"Best heuristic: {t['heuristic']:.1f} s"]
            print(f"Layout selection: {t['heuristic'] / t['top1']:.1f}x faster than the best heuristic, "
                  f"{t['library'] / t['top5']:.1f}x faster than the library with five checks")
        else:
            labels = [f"{ym[0]:.1f}% at 0 calls", f"{ym[-1]:.1f}% at 5 calls",
                      f"Library: {yb[-1]:.1f}%", "Best heuristic"]
        annotations = [
            (xm[0], ym[0], (7, -21), labels[0], BLUE, "left"),
            (xm[-1], ym[-1], (14, 11 if poster else 14), labels[1], BLUE, "left"),
            (xb[-1], yb[-1], (-10, 12), labels[2], ORANGE, "right"),
            (xb[-3], yb[-3], (8, -14), labels[3], ORANGE, "left"),
        ]
    else:
        annotations = [
            (xb[0], yb[0], (12, -21), f"Default: {yb[0]:.1f}%", ORANGE, "left"),
            (xb[-1], yb[-1], (-11, 12), f"Library: {yb[-1]:.1f}%", ORANGE, "right"),
        ]
    for x, y, offset, label, color, align in annotations:
        ax.annotate(label, (x, y), xytext=offset, textcoords="offset points", ha=align, color=color,
                    weight="bold", fontsize=10.4,
                    arrowprops={"arrowstyle": "-", "lw": .7, "color": color, "shrinkA": 1.8, "shrinkB": 4.5})
    legend = [
        Line2D([], [], color=BLUE, marker="o", lw=2, label="Learned ranking + verification"),
        Line2D([], [], color=ORANGE, marker="D", lw=0, label="Unlearned baselines"),
    ]
    ax.legend(handles=legend, frameon=False, loc="lower left", bbox_to_anchor=(-.015, 1.038),
              ncol=2, fontsize=10.2, columnspacing=1.5, borderaxespad=0)
    save(fig, f"layout_{topology.replace('-', '_')}", POSTER if poster else BRIEF)


def layout_by_reaction(reactions):
    fig = plt.figure(figsize=(5.75, 3.72))
    ax = fig.add_axes((.19, .16, .78, .735))
    y = np.arange(len(reactions))
    x = [r["gain_points"][1] for r in reactions.values()]
    ax.axvline(0, color=MUTED, lw=.9)
    ax.barh(y, x, height=.54, color=[BLUE if v > 0 else ORANGE for v in x], zorder=2)
    ax.set_yticks(y, [r.removeprefix("rxn") for r in reactions])
    ax.invert_yaxis()
    ax.set(xlim=(-1.0, 5.25), xlabel="Gain over the 400-layout library (points)")
    ax.set_title("Top-five shortlist, by held-out reaction", loc="left", fontsize=11.6, pad=12)
    clean(ax, "x")
    save(fig, "layout_reactions")


KRYLOV_ORDER = ("hf", "truncated", "cdf_lin", "label", "rl4n29f")
JITTER = np.array([-.10, .10, 0, -.16, .16, -.065, .065, -.025, .025])


def krylov_records(snapshot):
    records = list(snapshot["krylov"].values())
    if len(records) != 9:
        raise ValueError("Expected nine matched Krylov cases.")
    return records, np.array([r["ccsd_err_mha"] for r in records])


def median_ratios(snapshot):
    records, ccsd = krylov_records(snapshot)
    return {tag: np.median(np.array([r["starts"][tag]["err_mha"] for r in records]) / ccsd[:, None], axis=0)
            for tag in KRYLOV_ORDER}


def qsci_panel(ax, snapshot, letter, report):
    points = data.qsci_points(snapshot)
    for tag, v in points.items():
        _, col, mk, _ = STYLES[tag]
        ax.scatter(*v.T, color=col, marker=mk, s=37, alpha=.46, edgecolors="none")
        ax.scatter(*v.mean(0), color=col, marker=mk, s=115 if tag == "fci" else 82,
                   edgecolors="white", lw=.85, zorder=4)
    ax.set_xscale("symlog", linthresh=70, linscale=.8)
    ax.set_xticks([0, 100, 300, 1000, 3000], ["0", "100", "300", "1000", "3000"])
    ax.set_yscale("log")
    ax.set_yticks([5, 10, 20, 50, 100], ["5", "10", "20", "50", "100"])
    ax.set(xlim=(-18, 3500), ylim=(3.8, 153), xlabel="Starting-state error (mHa)", ylabel="Error after QSCI (mHa)")
    ax.set_title(f"{letter}   QSCI: starting energy vs outcome", loc="left", fontsize=11.5, pad=9)
    clean(ax)
    lin, exact = points["cdf_lin"], points["fci"]
    if report:
        print(f"QSCI, Lin vs FCI starts: start error {lin[:, 0].mean():.2f} mHa, "
              f"QSCI means {lin[:, 1].mean():.2f} / {exact[:, 1].mean():.2f} mHa, "
              f"lower QSCI error from Lin on {np.count_nonzero(lin[:, 1] < exact[:, 1])}/{len(exact)}.")


def krylov_panel(ax, snapshot, letter, report):
    records, ccsd = krylov_records(snapshot)
    dims = np.arange(1, 13)
    lo, hi = .0013, 480
    ax.axhspan(lo, 1, color=GREEN_FILL, lw=0, zorder=0)
    for tag in KRYLOV_ORDER:
        _, col, mk, ls = STYLES[tag]
        ratios = np.array([r["starts"][tag]["err_mha"] for r in records]) / ccsd[:, None]
        if report:
            first = [next((k for k, e in enumerate(v, 1) if e <= 1), np.inf) for v in ratios]
            chem = [next((k for k, e in enumerate(v, 1) if e <= 1.6), np.inf)
                    for v in np.array([r["starts"][tag]["err_mha"] for r in records])]
            print(f"{tag}: median K at CCSD = {np.median(first):g}, at 1.6 mHa = {np.median(chem):g}, "
                  f"median fidelity = {np.median([r['starts'][tag]['fidelity'] for r in records]):.4f}")
        ax.plot(dims, np.median(ratios, axis=0), color=col, marker=mk, linestyle=ls, ms=4.2,
                lw=2.45 if tag == "rl4n29f" else 1.6, zorder=5 if tag == "rl4n29f" else 3)
    ax.axhline(1, color=GREEN, lw=2.3, ls=(0, (6, 3)), zorder=6)
    ax.text(.86, .80, "CCSD", color=GREEN, fontsize=10.6, weight="bold", va="top", zorder=7)
    ax.text(.86, .0021, "green zone: more accurate than CCSD", color=GREEN, fontsize=9.4, va="bottom", zorder=7)
    ax.set_yscale("log")
    yt = [.001, .01, .1, 1, 10, 100]
    ax.set_yticks(yt, [f"{t:g}" for t in yt])
    ax.set_xticks([1, 3, 5, 7, 9, 12])
    ax.set(xlim=(.73, 12.3), ylim=(lo, hi), xlabel="Krylov dimension", ylabel="Error ÷ CCSD error")
    ax.set_title(f"{letter}   Ideal Krylov: error vs dimension", loc="left", fontsize=11.5, pad=9)
    clean(ax)


def fidelity_panel(ax, snapshot, letter):
    records, _ = krylov_records(snapshot)
    for i, tag in enumerate(KRYLOV_ORDER):
        _, col, mk, _ = STYLES[tag]
        ys = sorted(r["starts"][tag]["fidelity"] for r in records)
        ax.scatter(i + JITTER, ys, color=col, marker=mk, s=34, alpha=.57, edgecolors="none", zorder=2)
        ax.hlines(np.median(ys), i - .21, i + .21, color=col, lw=2.4, zorder=3)
    ax.set_xticks(range(5), ["HF", "Lin\ntrunc.", "Lin\ncomp.", "Our\nfit", "ML-LUCJ"])
    ax.set(xlim=(-.49, 4.51), ylim=(0, 1.04), ylabel="Squared overlap with FCI")
    ax.set_title(f"{letter}   Ground-state fidelity", loc="left", fontsize=11.5, pad=9)
    clean(ax)


def division_panel(ax, snapshot, letter):
    """Error at each stage: classical/AI start, then exact Krylov refinement from the learned start."""
    records, ccsd = krylov_records(snapshot)
    stages = [("hf", 1), ("rl4n29f", 1), ("rl4n29f", 3), ("rl4n29f", 5)]
    ax.axvspan(-.55, 1.5, color=LIGHT, lw=0, zorder=0)
    ax.axvspan(1.5, 3.55, color=QUANTUM_FILL, lw=0, zorder=0)
    ax.text(.475, 820, "classical + AI", ha="center", va="top", fontsize=10, color=NAVY, weight="bold")
    ax.text(2.525, 820, "quantum algorithm", ha="center", va="top", fontsize=10, color=NAVY, weight="bold")
    ax.axhline(np.median(ccsd), color=GREEN, lw=2.1, ls=(0, (6, 3)), zorder=2)
    ax.axhline(1.6, color=INK, lw=1.2, ls=":", zorder=2)
    ax.text(-.5, np.median(ccsd) * 1.12, "CCSD (median)", color=GREEN, ha="left", va="bottom",
            fontsize=9.6, weight="bold")
    ax.text(-.5, 1.6 * .88, "chemical accuracy, 1.6", color=INK, ha="left", va="top", fontsize=9.6)
    medians = []
    for i, (tag, k) in enumerate(stages):
        ys = np.array([r["starts"][tag]["err_mha"][k - 1] for r in records])
        col = MUTED if tag == "hf" else BLUE
        ax.scatter(i + JITTER, ys, color=col, marker="v" if tag == "hf" else "o", s=30, alpha=.5,
                   edgecolors="none", zorder=3)
        med = float(np.median(ys))
        medians.append(med)
        ax.hlines(med, i - .23, i + .23, color=col, lw=2.6, zorder=4)
        ax.text(i + .27, med, f"{med:.0f}" if med >= 10 else f"{med:.1f}", color=col, va="center",
                fontsize=10.2, weight="bold", zorder=5)
    ax.plot(range(1, 4), medians[1:], color=BLUE, lw=1.2, alpha=.6, zorder=3)
    ax.set_yscale("log")
    ax.set_yticks([1, 10, 100], ["1", "10", "100"])
    ax.set_xticks(range(4), ["HF", "Learned\nstart", "Krylov,\n3 vectors", "Krylov,\n5 vectors"])
    ax.set(xlim=(-.55, 3.55), ylim=(.3, 950), ylabel="Error vs exact (mHa)")
    ax.set_title(f"{letter}   AI start, quantum finish", loc="left", fontsize=11.5, pad=9)
    clean(ax)
    return medians


def qsd_triptych(snapshot, *, poster=False):
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 3.35 if poster else 4.03))
    fig.subplots_adjust(left=.064, right=.987, top=.858 if poster else .885,
                        bottom=.275 if poster else .233, wspace=.37)
    if poster:
        medians = division_panel(axes[0], snapshot, "a")
        print("Median error (mHa) for HF / learned start / Krylov 3 / Krylov 5:", np.round(medians, 2).tolist())
        krylov_panel(axes[1], snapshot, "b", report=False)
        qsci_panel(axes[2], snapshot, "c", report=False)
    else:
        qsci_panel(axes[0], snapshot, "a", report=True)
        krylov_panel(axes[1], snapshot, "b", report=True)
        fidelity_panel(axes[2], snapshot, "c")
    legend = [Line2D([], [], label=label, color=color, marker=mk, linestyle=ls, ms=6)
              for label, color, mk, ls in STYLES.values()]
    fig.legend(handles=legend, frameon=False, loc="lower center", ncol=6, fontsize=10.45,
               columnspacing=1.45, handletextpad=.48, bbox_to_anchor=(.50, .012))
    save(fig, "qsd_triptych", POSTER if poster else BRIEF)


def proxy_scatter():
    tags = ["truncated", "cdf_lin", "label", "pre4", "rl4L", "rl4n29f"]
    rows = [r for f in sorted((data.RES / "followups" / "qsd_fidelity").glob("*.json"))
            for tag, r in data.load(f)["starts"].items() if tag in tags]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 3.55))
    fig.subplots_adjust(left=.091, right=.98, bottom=.19, top=.875, wspace=.30)
    for ax, tag, xlabel in zip(axes, ["proxy_dc0", "err_start_mha"],
                              ["HF coefficient magnitude error", "Starting-state energy error (mHa)"]):
        xs = np.array([r[tag] for r in rows])
        ys = np.array([1 - r["fidelity"] for r in rows])
        ax.scatter(xs, ys, color=BLUE, s=32, alpha=.56, edgecolors="none")
        ax.set(xscale="log", yscale="log", xlabel=xlabel, ylabel="Fidelity error (1 − F)")
        clean(ax)
    save(fig, "proxy")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--refresh-measurements", action="store_true")
    if ap.parse_args().refresh_measurements:
        data.refresh_snapshot()
    snapshot = data.load(data.SNAPSHOT)
    BRIEF.mkdir(parents=True, exist_ok=True)
    POSTER.mkdir(parents=True, exist_ok=True)
    for name, draw in [("overview", diagrams.overview), ("circuit", diagrams.circuit),
                       ("slotnet", diagrams.slotnet), ("grpo", diagrams.grpo),
                       ("heavy_hex_lattice", diagrams.heavy_hex_lattice), ("mode_scorer", diagrams.mode_scorer),
                       ("subspaces", diagrams.subspaces)]:
        save(draw(), name)
    save(diagrams.poster_slotnet(), "slotnet", POSTER)
    save(diagrams.heavy_hex_lattice((7.2, 2.45)), "heavy_hex_lattice", POSTER)
    save(diagrams.pipeline(snapshot["mode_eigenvalue_mean"], median_ratios(snapshot)), "pipeline", POSTER)
    groups = data.parameters()
    print("Mean recovery by size:", [a.mean(0).round(2).tolist() for a in groups])
    print("29-orbital wins:", np.count_nonzero(groups[-1][:, 2] > groups[-1][:, 0]), "/", len(groups[-1]))
    ts_errors(snapshot)
    pretraining_fit()
    parameter_sizes(groups)
    parameter_sizes(groups, poster=True)
    warm_start()
    mode_spectrum(snapshot["mode_eigenvalue_mean"])
    for topology, result in data.load(data.ORDERING / "summary_test.json").items():
        layout_chart(result["methods"], topology)
        if topology == "heavy-hex":
            layout_chart(result["methods"], topology, poster=True)
    layout_by_reaction(snapshot["layout_reactions"])
    qsd_triptych(snapshot)
    qsd_triptych(snapshot, poster=True)
    proxy_scatter()


if __name__ == "__main__":
    main()

"""Vector schematics for the ML-LUCJ briefing and poster."""

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle


INK, NAVY, BLUE = "#202b37", "#183458", "#236aa6"
MUTED, RULE = "#4e5e70", "#c5d0dc"
LIGHT, GRAY = "#edf4fb", "#f4f6f9"
ORANGE, WARM = "#a64a2b", "#fcf2eb"
GREEN, GREEN_FILL = "#1d7f3e", "#e7f4ea"
QUANTUM_FILL, UNUSED = "#f1edf8", "#c2cbd6"


def frame(size):
    fig = plt.figure(figsize=size)
    ax = fig.add_axes((0.012, 0.02, 0.976, 0.96))
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    return fig, ax


def text(ax, x, y, label, size=13, *, color=INK, bold=False, align="center", **kw):
    ax.text(x, y, label, ha=align, va="center", fontsize=size, color=color,
            fontweight="bold" if bold else "normal", **kw)


def box(ax, x, y, w, h, title, detail=None, *, size=14, small=11, highlighted=False, warm=False):
    fill, edge = (WARM, ORANGE) if warm else (LIGHT, BLUE) if highlighted else ("white", RULE)
    ax.add_patch(Rectangle((x, y), w, h, facecolor=fill, edgecolor=edge, lw=1.1))
    text(ax, x + w / 2, y + h * (0.70 if detail else 0.5), title, size, color=NAVY, bold=True)
    if detail:
        text(ax, x + w / 2, y + h * 0.315, detail, small, color=MUTED, linespacing=1.23)


def arrow(ax, x0, y0, x1, y1, color=BLUE, dashed=False):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=11,
                                lw=1.15, color=color, linestyle="--" if dashed else "-",
                                shrinkA=1.5, shrinkB=2.2))


def stroke(ax, x, y, color=BLUE, dashed=False, lw=1.1):
    ax.plot(x, y, "--" if dashed else "-", color=color, lw=lw)


def overview():
    fig, ax = frame((10.4, 2.45))
    box(ax, .015, .30, .232, .40, "Classical chemistry", "Geometry and\nCCSD amplitudes")
    stroke(ax, [.247, .292, .292], [.50, .50, .74])
    stroke(ax, [.292, .292], [.50, .26])
    arrow(ax, .292, .74, .344, .74)
    arrow(ax, .292, .26, .344, .26)
    box(ax, .344, .56, .28, .36, "Learn the parameters", "Predict rotations and pair phases", highlighted=True)
    box(ax, .344, .08, .28, .36, "Learn a layout score", "Rank rotated-mode layouts", highlighted=True)
    arrow(ax, .624, .74, .682, .74)
    arrow(ax, .624, .26, .682, .26)
    box(ax, .682, .56, .30, .36, "Two-layer LUCJ", "Lower starting energy")
    box(ax, .682, .08, .30, .36, "One-layer heavy-hex LUCJ", "Better layouts for fewer evaluations")
    return fig


def circuit():
    fig, ax = frame((7.3, 2.58))
    ys = [.71, .55, .39, .23]
    for y in ys:
        stroke(ax, [.16, .91], [y, y], MUTED, lw=.9)
    text(ax, .072, .47, r"$|\mathrm{HF}\rangle$", 15, color=NAVY)
    text(ax, .963, .48, r"$|\psi\rangle$", 15, color=NAVY)
    for x, label in ((.22, r"$U^\dagger$"), (.71, r"$U$")):
        ax.add_patch(Rectangle((x, .16), .12, .62, facecolor=LIGHT, edgecolor=BLUE, lw=1.1, zorder=2))
        text(ax, x + .06, .47, label, 19, color=NAVY, zorder=3)
    for x, levels in ((.46, [0, 1]), (.54, [1, 2]), (.62, [2, 3])):
        a, b = [ys[k] for k in levels]
        stroke(ax, [x, x], [a, b], ORANGE, lw=1.65)
        ax.scatter([x, x], [a, b], s=21, color=ORANGE, zorder=4)
    text(ax, .54, .915, "Phases on allowed mode pairs", 13, color=ORANGE, bold=True)
    text(ax, .28, .058, "Enter mode basis", 11.5, color=MUTED)
    text(ax, .77, .058, "Rotate back", 11.5, color=MUTED)
    return fig


def slotnet():
    fig, ax = frame((10.8, 3.28))
    box(ax, .012, .605, .176, .30, "Input", r"Geometry + CCSD $t_2$", size=15, small=11.4)
    box(ax, .012, .285, .176, .245, "Chemistry frame", r"Geometry sets $U_0$", size=13.5, small=10.5)
    arrow(ax, .100, .605, .100, .53)
    stroke(ax, [.188, .217, .217], [.406, .406, .607])
    stroke(ax, [.188, .217, .217], [.755, .755, .607])
    arrow(ax, .217, .607, .246, .607)

    ax.add_patch(Rectangle((.246, .354), .237, .53, facecolor="white", edgecolor=RULE, lw=1.1))
    text(ax, .3645, .797, "Orbital-pair tokens", 14.5, color=NAVY, bold=True)
    for i, j in np.ndindex(4, 4):
        x, y = .266 + j * .018, .672 - i * .058
        ax.add_patch(Rectangle((x, y), .0145, .049, facecolor=BLUE if (i, j) == (1, 2) else LIGHT,
                               edgecolor=RULE, lw=.65))
    text(ax, .409, .595, r"$t_2$ projection" + "\nResidual, gradient\nBonding features",
         11.3, color=MUTED, linespacing=1.25)
    text(ax, .365, .409, r"One token per $(p,q)$ in $U_t$", 11.0, color=MUTED)
    arrow(ax, .483, .615, .526, .615)

    for i in (2, 1):
        ax.add_patch(Rectangle((.526 + .010*i, .455 + .028*i), .173, .317,
                               facecolor=GRAY, edgecolor=RULE, lw=1.0))
    box(ax, .526, .455, .173, .317, "Transformer", "4 attention layers\n8 heads · width 128",
        small=10.9, highlighted=True)
    arrow(ax, .699, .615, .752, .615)
    box(ax, .752, .51, .234, .374, "Rotation update",
        r"Antisymmetric head: $\Delta K_t$" + "\n" + r"$U_{t+1}=U_t\exp(\Delta K_t)$",
        size=14.5, small=12.4, highlighted=True)
    arrow(ax, .869, .51, .869, .444)
    box(ax, .752, .218, .234, .226, "Variable projection", r"Refit allowed phases $Z^*(U_{t+1})$",
        size=13.2, small=10.6)
    stroke(ax, [.869, .869, .3645], [.218, .107, .107])
    arrow(ax, .3645, .107, .3645, .354)
    text(ax, .617, .052, "Return the new rotation and fitted phases to the next recycle", 11.2, color=BLUE)
    return fig


def grpo():
    fig, ax = frame((11.3, 2.8))
    box(ax, .012, .414, .185, .381, "Policy mean",
        r"Final proposal $(\Delta K,\Delta Z)$", size=14.5, small=11.4, highlighted=True)
    arrow(ax, .197, .60, .237, .60)
    ax.add_patch(Rectangle((.237, .373), .221, .474, facecolor="white", edgecolor=RULE, lw=1.1))
    text(ax, .3475, .765, "Eight candidates", 14, color=NAVY, bold=True)
    for i in range(4):
        x = .271 + i * .050
        ax.scatter([x, x], [.634, .510], s=165, color=LIGHT, edgecolor=BLUE, linewidth=.85, zorder=3)
        text(ax, x, .634, "+", 9.5, color=BLUE, zorder=4)
        text(ax, x, .510, "−", 9.5, color=BLUE, zorder=4)
    text(ax, .3475, .419, r"Four mirrored perturbations $\pm\epsilon$", 10.7, color=MUTED)
    arrow(ax, .458, .60, .502, .60)
    box(ax, .502, .414, .211, .381, "Evaluate the energy", "Exact statevector\nor matrix product state",
        size=14.2, small=11.2)
    arrow(ax, .713, .60, .758, .60)
    box(ax, .758, .414, .23, .381, "Group-relative update",
        r"Center and scale rewards" + "\n" + r"then update the policy", size=13.6, small=11.1, highlighted=True)
    stroke(ax, [.873, .873, .1045], [.414, .185, .185])
    arrow(ax, .1045, .185, .1045, .414)
    text(ax, .492, .09, "Only scalar rewards are needed from the simulator", 12, color=BLUE)
    return fig


def heavy_hex_lattice(size=(6.4, 2.82)):
    """Physical heavy-hex patch with the two spin rows, next to the same qubits straightened."""
    fig = plt.figure(figsize=size)
    s3 = np.sqrt(3)
    lat = fig.add_axes((0.0, .15, .56, .85))
    lad = fig.add_axes((.615, .15, .385, .85))
    leg = fig.add_axes((0.0, 0.0, 1.0, .15))
    for a in (lat, lad, leg):
        a.axis("off")
    lat.set_aspect("equal")
    lat.set(xlim=(-2.12, 2.98), ylim=(-1.38, 1.38))

    def hexagon(cx, cy):
        return [(cx, cy + 1), (cx + s3 / 2, cy + .5), (cx + s3 / 2, cy - .5),
                (cx, cy - 1), (cx - s3 / 2, cy - .5), (cx - s3 / 2, cy + .5)]

    centres = [(i * s3, 0.0) for i in range(-1, 3)]
    centres += [((i + .5) * s3, dy) for i in range(-2, 2) for dy in (1.5, -1.5)]
    edges = {}
    for c in centres:
        v = hexagon(*c)
        for a, b in zip(v, v[1:] + v[:1]):
            edges[tuple(sorted((tuple(np.round(a, 4)), tuple(np.round(b, 4)))))] = (a, b)
    nodes = set()
    for a, b in edges.values():
        lat.plot([a[0], b[0]], [a[1], b[1]], color="#d7dee7", lw=1.0, zorder=1)
        mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        nodes |= {tuple(np.round(p, 4)) for p in (a, b, mid)}
    # The SVG writer parks off-canvas markers at -1, where they would peek in at the top edge.
    (x0, x1), (y0, y1) = lat.get_xlim(), lat.get_ylim()
    lat.scatter(*zip(*[(x, y) for x, y in nodes if x0 < x < x1 and y0 < y < y1]), s=12, color=UNUSED, zorder=2)
    for c in ((0.0, 0.0), (s3, 0.0)):
        lat.add_patch(Polygon(hexagon(*c), closed=True, facecolor="#f2f5f9", edgecolor="none", zorder=0))

    alpha = [(-s3 / 2, .5), (-s3 / 4, .75), (0, 1), (s3 / 4, .75),
             (s3 / 2, .5), (3 * s3 / 4, .75), (s3, 1), (5 * s3 / 4, .75)]
    beta = [(x, -y) for x, y in alpha]
    for row in (alpha, beta):
        lat.plot(*zip(*row), color=BLUE, lw=2.3, zorder=3)
    for i in (0, 4):
        lat.plot([alpha[i][0]] * 2, [alpha[i][1], beta[i][1]], color=ORANGE, lw=2.5, zorder=3)
        lat.scatter([alpha[i][0]], [0], s=75, color=ORANGE, zorder=5)
    for row in (alpha, beta):
        for i, (x, y) in enumerate(row):
            bridge = i in (0, 4)
            lat.scatter([x], [y], s=158, color="white", edgecolor=ORANGE if bridge else BLUE, lw=1.3, zorder=4)
            lat.text(x, y, str(i), ha="center", va="center", fontsize=8.2,
                     color=ORANGE if bridge else NAVY, zorder=5)
    box = {"facecolor": "white", "edgecolor": "none", "pad": 1.2}
    lat.text(-2.08, .6, "α spin", fontsize=10.2, color=NAVY, va="center", bbox=box, zorder=6)
    lat.text(-2.08, -.6, "β spin", fontsize=10.2, color=NAVY, va="center", bbox=box, zorder=6)
    lat.text(0, 0, "one\nring", fontsize=8.6, color=MUTED, ha="center", va="center", linespacing=1.05)

    lad.set(xlim=(-.7, 7.7), ylim=(-1.6, 1.6))
    lad.text(3.5, 1.33, "Same qubits, straightened", ha="center", fontsize=10.2, color=NAVY, weight="bold")
    for y in (.55, -.55):
        lad.plot([0, 7], [y, y], color=BLUE, lw=2.0, zorder=1)
    for i in (0, 4):
        lad.plot([i, i], [-.55, .55], color=ORANGE, lw=2.3, zorder=1)
        lad.scatter([i], [0], s=62, color=ORANGE, zorder=3)
    for y in (.55, -.55):
        for i in range(8):
            bridge = i in (0, 4)
            lad.scatter([i], [y], s=150, color="white", edgecolor=ORANGE if bridge else BLUE, lw=1.3, zorder=2)
            lad.text(i, y, str(i), ha="center", va="center", fontsize=8.2, color=ORANGE if bridge else NAVY, zorder=3)
    lad.text(3.5, -1.3, "the interaction mask the model sees", ha="center", fontsize=9.4, color=MUTED)
    fig.add_artist(FancyArrowPatch((.556, .575), (.612, .575), transform=fig.transFigure, arrowstyle="-|>",
                                   mutation_scale=11, color=MUTED, lw=1.1))

    leg.set(xlim=(0, 1), ylim=(0, 1))
    leg.plot([.02, .065], [.5, .5], color=BLUE, lw=2.3)
    leg.text(.075, .5, "same-spin link", va="center", fontsize=9.6, color=MUTED)
    leg.plot([.30, .345], [.5, .5], color=ORANGE, lw=2.4)
    leg.scatter([.3225], [.5], s=40, color=ORANGE, zorder=3)
    leg.text(.355, .5, "bridge qubit (opposite spin)", va="center", fontsize=9.6, color=MUTED)
    leg.scatter([.735], [.5], s=16, color=UNUSED)
    leg.text(.75, .5, "unused lattice qubit", va="center", fontsize=9.6, color=MUTED)
    return fig


def mode_scorer():
    fig, ax = frame((10.8, 3.4))
    box(ax, .012, .52, .194, .332, "Jastrow modes",
        r"Mode strengths $w_k$" + "\nCoulomb + exchange pairs", small=10.6)
    arrow(ax, .206, .686, .251, .686)
    box(ax, .251, .52, .193, .332, "Mode encoder", "4 layers of\npair-biased attention", highlighted=True)
    arrow(ax, .444, .686, .493, .686)
    box(ax, .493, .52, .260, .332, "Layout-aware attention",
        "2 more layers using the mask", highlighted=True)
    arrow(ax, .753, .686, .799, .686)
    box(ax, .799, .52, .187, .332, "Layout score", "Mean + max pooling\nthen scalar readout", size=13.8)
    box(ax, .493, .263, .260, .209, "Candidate's mask",
        "Neighbors, distance, bridge flags", size=12, small=10.4, warm=True)
    arrow(ax, .623, .472, .623, .52, ORANGE)
    text(ax, .107, .935, "Per geometry", 11.5, color=NAVY, bold=True)
    text(ax, .621, .935, "Per candidate layout", 11.5, color=NAVY, bold=True)
    stroke(ax, [.892, .892, .292], [.52, .16, .16], MUTED, dashed=True)
    arrow(ax, .292, .16, .292, .21, MUTED, dashed=True)
    text(ax, .292, .27, "Train pointer proposer", 12.5, color=NAVY, bold=True)
    text(ax, .593, .081, "Optional scaling route: distill the scorer's top ten, then propose and rerank a beam", 11,
         color=MUTED)
    return fig


def poster_slotnet():
    fig, ax = frame((7.17, 1.99))
    box(ax, .012, .54, .258, .365, "Pair tokens",
        r"Chemistry frame, $t_2$," + "\nresidual and gradient", size=13.0, small=11.2)
    arrow(ax, .27, .723, .317, .723)
    box(ax, .317, .54, .263, .365, "SlotNet",
        "4 attention layers\nPredict a rotation step", size=14.9, small=11.1, highlighted=True)
    arrow(ax, .580, .723, .635, .723)
    box(ax, .635, .54, .352, .365, "Rotate and refit",
        r"$U\leftarrow U\exp(\Delta K)$" + "\n" + r"Solve for $J^*(U)$", size=13.8, small=11.9)
    stroke(ax, [.811, .811, .141], [.54, .415, .415])
    arrow(ax, .141, .415, .141, .54)
    text(ax, .475, .337, "Reuse the model on the updated orbitals", 11.6, color=BLUE)
    text(ax, .497, .135, "Initialize from geometry; fine-tune the fourth update on energy (GRPO).",
         11.1, color=MUTED)
    return fig


def subspaces():
    fig, ax = frame((11.3, 3.22))
    box(ax, .013, .36, .203, .28, "Starting circuit", r"State $|\psi_0\rangle$")
    stroke(ax, [.216, .249, .249], [.50, .50, .77])
    stroke(ax, [.249, .249], [.50, .23])
    arrow(ax, .249, .77, .30, .77)
    arrow(ax, .249, .23, .30, .23)
    text(ax, .303, .962, "QSCI: use the measurement outcomes", 14, color=NAVY, bold=True, align="left")
    box(ax, .30, .64, .277, .26, "Sample bit strings",
        "Choose configurations from the counts", small=11.1, highlighted=True)
    arrow(ax, .577, .77, .636, .77)
    box(ax, .636, .64, .349, .26, "Selected configuration space",
        "Recompute all coefficients in this space", small=11.0)
    text(ax, .303, .422, "Krylov QSD: use the state and its transforms", 14, color=NAVY, bold=True, align="left")
    box(ax, .30, .10, .277, .26, "Generate related states",
        r"$|\psi_0\rangle,\ H|\psi_0\rangle,\ H^2|\psi_0\rangle,\ \ldots$", small=12.1, highlighted=True)
    arrow(ax, .577, .23, .636, .23)
    box(ax, .636, .10, .349, .26, "Krylov subspace",
        "Diagonalize in the span of these vectors", small=11.0)
    return fig


def _inset(fig, x, y, w_in, h_in):
    """Axes whose lower-left corner sits at frame() coordinates (x, y), sized in inches."""
    width, height = fig.get_size_inches()
    return fig.add_axes((0.012 + 0.976 * x, 0.02 + 0.96 * y, w_in / width, h_in / height))


def _badge(ax, x, y, label):
    ax.scatter([x], [y], s=190, color=NAVY, zorder=6, clip_on=False)
    text(ax, x, y, label, 9.8, color="white", bold=True, zorder=7)


def pipeline(mode_means, curves):
    """One picture of the whole workflow: discrete layout, continuous angles, quantum refinement."""
    fig, ax = frame((13.4, 4.3))
    heads = [
        (.004, .150, "Classical chemistry", None, r"CCSD amplitudes $t_1, t_2$", None),
        (.180, .392, "Layout", "discrete choice", "which mode sits on which qubit", "1"),
        (.422, .612, "Parameters", "continuous values", r"$U$: rotations,  $J$: phases", "2"),
        (.642, .802, "LUCJ circuit", None, r"prepares the start $|\psi_0\rangle$", None),
        (.832, .996, "Quantum algorithm", None, "Krylov QSD refines it", "3"),
    ]
    for i, (x0, x1, title, tag, sub, num) in enumerate(heads):
        learned = num in ("1", "2")
        ax.add_patch(Rectangle((x0, .768), x1 - x0, .214, facecolor=LIGHT if learned else "white",
                               edgecolor=BLUE if learned else RULE, lw=1.1))
        cx = (x0 + x1) / 2
        if tag:
            text(ax, cx, .934, title, 13, color=NAVY, bold=True)
            text(ax, cx, .868, tag, 11, color=ORANGE if tag.startswith("discrete") else BLUE, bold=True)
            text(ax, cx, .807, sub, 10.4, color=MUTED)
        else:
            text(ax, cx, .910, title, 13, color=NAVY, bold=True)
            text(ax, cx, .830, sub, 10.4, color=MUTED)
        if num:
            _badge(ax, x0 + .013, .982, num)
        if i:
            arrow(ax, heads[i - 1][1], .875, x0, .875)

    w = np.asarray(mode_means)
    strong = np.abs(w) > .2
    text(ax, .077, .705, r"$t_2$ gives 8 Jastrow modes", 10.2, color=NAVY)
    bars = _inset(fig, .020, .315, 1.52, 1.22)
    bars.bar(range(8), w, width=.62, color=[BLUE if s else "#b9c6d3" for s in strong])
    bars.axhline(0, color=MUTED, lw=.8)
    bars.set(xticks=[], yticks=[], ylim=(-.68, .68))
    for spine in bars.spines.values():
        spine.set_visible(False)
    text(ax, .077, .268, "strong modes at both ends", 9.6, color=MUTED)

    xs = np.linspace(.203, .370, 8)
    text(ax, .186, .708, "modes", 9.6, color=MUTED, align="left")
    ax.scatter(xs, [.640] * 8, s=36 + 250 * np.abs(w) / np.abs(w).max(),
               color=[BLUE if s else "#b9c6d3" for s in strong], zorder=3)
    for site, mode in enumerate([0, 2, 3, 4, 1, 5, 6, 7]):
        arrow(ax, xs[mode], .605, xs[site], .462, color=ORANGE if site in (0, 4) else "#98a9bb")
    for site, x in enumerate(xs):
        bridge = site in (0, 4)
        ax.add_patch(Rectangle((x - .0078, .402), .0156, .052, facecolor=WARM if bridge else "white",
                               edgecolor=ORANGE if bridge else BLUE, lw=1.0, zorder=3))
        text(ax, x, .428, str(site), 8.4, color=ORANGE if bridge else NAVY, zorder=4)
    text(ax, .286, .356, "qubit sites", 9.6, color=MUTED)
    text(ax, .286, .300, "0 and 4 bridge the two spins", 9.2, color=ORANGE)
    text(ax, .286, .244, "8! = 40,320 possible layouts", 9.6, color=MUTED)

    rng = np.random.default_rng(7)
    rot = np.linalg.qr(rng.normal(size=(8, 8)))[0]
    blues = LinearSegmentedColormap.from_list("blues", ["white", BLUE])
    oranges = LinearSegmentedColormap.from_list("oranges", ["white", ORANGE])
    side = .98
    for x0, label, note in ((.431, r"$U$", "every entry free"),
                            (.528, r"$J$", "zero unless the\nlayout allows it")):
        sub = _inset(fig, x0, .385, side, side)
        if label == r"$U$":
            sub.imshow(np.abs(rot), cmap=blues, vmin=0, vmax=.8)
        else:
            img = np.ones((8, 8, 3))
            mags = rng.uniform(.35, 1.0, size=(8, 8))
            for p in range(8):
                for q in range(8):
                    if abs(p - q) == 1:
                        img[p, q] = blues(.25 + .75 * mags[min(p, q), max(p, q)])[:3]
                    elif p == q and p in (0, 4):
                        img[p, q] = oranges(.35 + .65 * mags[p, p])[:3]
            sub.imshow(img)
            sub.set_xticks(np.arange(-.5, 8), minor=True)
            sub.set_yticks(np.arange(-.5, 8), minor=True)
            sub.grid(which="minor", color="#dde3ea", lw=.5)
            sub.tick_params(which="minor", length=0)
        sub.set(xticks=[], yticks=[])
        for spine in sub.spines.values():
            spine.set_color(RULE)
        cx = x0 + side / 2 / (13.4 * .976)
        text(ax, cx, .705, label, 13, color=NAVY, bold=True)
        text(ax, cx, .30, note, 9.2, color=MUTED, linespacing=1.1)

    wires = [.648, .563, .478, .393]
    for y in wires:
        stroke(ax, [.668, .780], [y, y], MUTED, lw=.9)
    text(ax, .663, .52, r"$|\mathrm{HF}\rangle$", 11.5, color=NAVY, align="right")
    text(ax, .785, .52, r"$|\psi_0\rangle$", 11.5, color=NAVY, align="left")

    def rotation(x, q):
        top, bottom = wires[q], wires[q + 1]
        ax.add_patch(Rectangle((x - .0068, bottom - .02), .0136, top - bottom + .04,
                               facecolor=LIGHT, edgecolor=BLUE, lw=1.0, zorder=3))

    for x, qs in ((.681, (0, 2)), (.696, (1,)), (.754, (1,)), (.769, (0, 2))):
        for q in qs:
            rotation(x, q)
    for x, q in ((.714, 0), (.724, 1), (.734, 2)):
        stroke(ax, [x, x], [wires[q], wires[q + 1]], ORANGE, lw=1.7)
        ax.scatter([x, x], [wires[q], wires[q + 1]], s=16, color=ORANGE, zorder=4)
    text(ax, .689, .328, r"$U^\dagger$", 11.5, color=BLUE)
    text(ax, .724, .328, r"$J$", 11.5, color=ORANGE)
    text(ax, .762, .328, r"$U$", 11.5, color=BLUE)
    text(ax, .722, .268, "fixed gate types, continuous angles", 9.4, color=MUTED)

    krylov = _inset(fig, .858, .335, 1.72, 1.18)
    dims = np.arange(1, 9)
    krylov.axhspan(.02, 1, color=GREEN_FILL, lw=0, zorder=0)
    krylov.axhline(1, color=GREEN, lw=1.7, ls=(0, (5, 3)), zorder=2)
    krylov.plot(dims, curves["hf"][:8], color=MUTED, ls=":", marker="v", ms=3.6, lw=1.5, label="from HF")
    krylov.plot(dims, curves["rl4n29f"][:8], color=BLUE, marker="o", ms=3.6, lw=2.0, label="from learned start")
    krylov.set_yscale("log")
    krylov.set(xticks=[1, 3, 5, 7], yticks=[], ylim=(.02, 60), xlim=(.6, 8.4))
    krylov.tick_params(labelsize=8.4, length=2, color=RULE)
    krylov.set_xlabel("Krylov vectors", fontsize=8.6, labelpad=1)
    for side_ in ("top", "right"):
        krylov.spines[side_].set_visible(False)
    krylov.legend(fontsize=7.8, frameon=False, loc="upper right", handlelength=1.6, borderaxespad=.1)
    krylov.text(1.0, .75, "CCSD", color=GREEN, fontsize=8.6, weight="bold", va="top")
    text(ax, .914, .705, "error ÷ CCSD error", 9.6, color=NAVY)

    for x0, x1, fill, head, detail in (
            (.004, .612, LIGHT, "AI on a classical computer: fast, approximate",
             "a mode transformer picks the layout; SlotNet sets the angles"),
            (.642, .996, QUANTUM_FILL, "Quantum computer: high accuracy",
             "prepares the start and refines it")):
        ax.add_patch(Rectangle((x0, .03), x1 - x0, .15, facecolor=fill, edgecolor="none"))
        text(ax, (x0 + x1) / 2, .133, head, 11.2, color=NAVY, bold=True)
        text(ax, (x0 + x1) / 2, .072, detail, 10.2, color=MUTED)
    return fig

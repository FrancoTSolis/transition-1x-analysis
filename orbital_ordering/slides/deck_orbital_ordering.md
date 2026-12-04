---
marp: true
theme: default
paginate: true
math: katex
style: |
  section { font-size: 21px; line-height: 1.38; background: #fcfcfb; color: #111827; padding: 38px 54px; }
  h1 { font-size: 36px; color: #111827; margin-bottom: 8px; }
  h2 { font-size: 27px; color: #1c5cab; margin-top: 0; margin-bottom: 12px; }
  table { font-size: 17px; border-collapse: collapse; width: 100%; }
  th, td { padding: 5px 10px; }
  ul { margin-top: 6px; margin-bottom: 6px; }
  li { margin-bottom: 5px; }
  .muted { color: #57534e; font-size: 16.5px; }
  .ok { color: #15803d; font-weight: bold; }
  .bad { color: #c0392b; font-weight: bold; }
  .hi { color: #1c5cab; font-weight: bold; }
  .callout { background: #eff6ff; border-left: 4px solid #1c5cab; padding: 8px 14px; border-radius: 4px; font-size: 18.5px; margin-top: 8px; }
  img { display: block; margin: 2px auto; max-height: 315px; }
---

# Learning Qubit Layouts for LUCJ

### Data audit, 2-pronged network, and next steps on Brandon's 158k-geometry dataset

<br>

1. **Problem** — Why qubit layout moves 1-layer LUCJ energy by **85 percentage points** on heavy-hex
2. **Data** — Two surprises inside the dataset: *modes vs. MOs* and *optimizer local-minimum noise*
3. **Method** — The 2-pronged network: **Quality Scorer** + **Layout Proposer**
4. **Results** — Zero-call predictions beat 23-call heuristics; 5 calls beat the 400-call library best
5. **Conclusions** — A free **+24 pt** heuristic fix, a **20× faster** evaluator, and scaling to `norb ≥ 12`

<br>
<span class="muted">Fang Sun · December 2026 · code & full report: `orbital_ordering/REPORT.md`</span>

---

## Executive summary

| Question | Plain-English answer | Key number (held-out test) |
|:--|:--|:--|
| **Why did the 22 chemistry heuristics look like random noise?** | `ffsim` applies the hardware mask to **Jastrow eigenmodes** (rotated basis), not **MOs**. Heuristics built on MOs (`QMI`, `exchange`, `NOON`) permute the wrong labels. | MO couplings vs. score: **ρ ≈ 0.00**; mode weight on bridges: **ρ = +0.33** |
| **How clean are the stored labels?** | Renaming MOs (same physics!) moves L-BFGS to a different local minimum, inflating "best-of-400" picks by ~6 pts (*winner's curse*). | **11.3 pt** median jump on heavy-hex (rank corr. **0.70**) |
| **Does the 2-pronged ML plan work?** | <span class="ok">Yes on heavy-hex</span> (where layout matters); ties `identity` on square (only ~2 pts of headroom). | **0 calls: 48.9%** (+9.2 over 23-call heuristics); **5 calls: 51.9%** (+3.7 over 400-call library best) |
| **What did `norb = 8` really test?** | Almost all of the +24 pt gain over `identity` comes from fixing which modes sit on the 2 heavy-hex bridges; per-molecule routing adds ~2 pts and needs **`norb ≥ 12`** to shine. | 1-line mode rule (`0` params): **50.0%** vs. `identity` **26.0%** |

---

## 1 · The problem: sparse hardware drops interactions

![w:1060](figs/slide_fig1_topologies.png)

* **Setup**: 8 active spatial orbitals = **16 spin-orbitals** (8 $\alpha$ + 8 $\beta$), 1-layer spin-balanced LUCJ (`L = 1`).
* Hardware only allows Jastrow $ZZ$ gates on wired pairs: **7 same-spin links** (`pairs_aa`) along each chain, plus **opposite-spin bridges** (`pairs_ab`) between $\alpha$ and $\beta$.
* **Square** wires all 8 $\alpha\beta$ rungs $\to$ forgiving. **Heavy-Hex** wires **only sites 0 and 4** $\to$ a bad ordering wastes the two opposite-spin bridges and can land **36% worse than Hartree–Fock**!

---

## 2 · Brandon's dataset & leak-free evaluation split

![w:1060](figs/slide_fig2_dataset.png)

* **157,968 geometries** (Transition1x NEB paths, $\le 8$ atoms, STO-3G, **4 occupied + 4 virtual** active space), consolidated from 853 files (42 GB) into one **2.6 GB** training file.
* **400 layouts scored per geometry** (25 heuristics + 125 random + 250 Mallows-perturbed) × 2 topologies.
* **Split strictly by chemical formula** (neighboring NEB frames are near-duplicates): **29 train / 4 val / 3 untouched test formulas (9 reactions)**.

---

## 2a · Data surprise #1: `order` permutes *Jastrow modes*, not *MOs*

![w:1060](figs/slide_fig3_modes_vs_mos.png)

* Inside `ffsim.from_t_amplitudes`, $t_2$ is eigendecomposed first into **8 Jastrow eigenmodes** (`0..7`), sorted by eigenvalue $w_0 \le \dots \le w_7$, and `(pairs_aa, pairs_ab)` masks $Z$ **in that mode basis**.
* **Why `identity` (`[0..7]`) beat all 22 chemistry heuristics — yet still left 25 pts on the table**:
  * Every 4o/4v molecule has **4 strong modes at the ends (`0, 1` and `6, 7`)** and **4 tiny modes in the middle (`2..5`)**.
  * `identity` puts **bridge 0** on strong mode `0`, but wastes **bridge 4** on dead mode `4` ($|w|=0.03$).
  * `NOON` / `amplitude_norm` treat indices `3, 4` as HOMO & LUMO and put those **dead modes** front and center!

---

## 2b · Checking the signal across all 157,968 geometries

![w:1060](figs/slide_fig4_signal.png)

* Simple zero-parameter check: correlate each layout's "captured coupling" with `pct_ccsd` across the 400 layouts of each molecule:
  * **MO-space couplings** (`QMI`, `exchange`, `t2_coupling`): **correlation $\approx 0$** — wrong coordinate system.
  * **Mode-space bridge weight** ($|w_{s_0}|^2 + |w_{s_4}|^2$ on heavy-hex): **correlation $+0.33$** immediately.
* **Subtle mismatch inside `ffsim`**: compressed DF fits *one* matrix $Z$ to $t_2$ on `pairs_aa ∪ pairs_ab`, then **zeroes out all off-diagonal $\alpha\beta$ terms afterward** on heavy-hex. So a better $t_2$ fit at fixed $U_0$ barely predicts circuit energy ($\rho = 0.09$).

---

## 2c · Data surprise #2: L-BFGS local-minimum noise

![w:1060](figs/slide_fig5_noise.png)

* **Test**: Keep the *exact same molecule* and *exact same layout*, only shuffle the numbering of the 4 occupied MOs and 4 virtual MOs (100% identical physics).
* Because `ffsim` parameterizes $\log(U)$ in the raw MO basis, L-BFGS lands in a **different local minimum**: **11.3 pts median jump** on heavy-hex (rank correlation **0.70** between equivalent bases; **0.88** on square).
* **Protocol**: Picking the max of 400 noisy scores suffers from **winner's curse** (~6 phantom points). We re-score every chosen layout across **4 equivalent MO bases** and report the **4-basis mean** (plus raw labels for transparency).

---

## 3 · Method: 2-pronged network in Jastrow-mode space

![w:1060](figs/slide_fig6_architecture.png)

* **Right inputs & built-in symmetry**: 8 Jastrow modes as tokens; a layout enters **only through its hardware mask** (chain adjacency/distance + $\alpha\beta$ bridge flag), so mask-equivalent layouts get the **exact same score**.
* **Prong 1 (Scorer)**: Listwise ranking loss (`ListNet`) within each molecule's 400 layouts. Two extra graph-attention layers over the masked modes beat an additive edge+site head by **+9 pts** (interactions between bridges & chain matter).
* **Prong 2 (Proposer)**: Step-by-step pointer network trained to imitate Prong 1's top-10 layouts for $N > 12$.

---

## 4 · Main results on held-out test formulas (9 unseen reactions)

![w:1050](figs/slide_fig7_pareto.png)

* **Heavy-Hex (2,500 test geometries, 4-basis true mean)**:
  * **Scorer argmax over all $8!$ (0 LUCJ calls)**: **48.9%** — beats `identity` (**25.3%**) by **+23.6 pts**, beats 23-call `best heuristic` (**39.6%**) by **+9.2 pts**, and matches 400-call `library best` (**48.2%**) at **zero** circuit evaluations!
  * **Scorer top-5 + LUCJ check (5 calls)**: **51.9%** — beats 400-call `library best` by **+3.7 pts** (**80×** fewer evaluations).
* **Square**: `identity` is already **74.4%** (`library best` **76.4%**); Scorer ties `identity` at 0 calls (**74.6%**) and hits **75.8%** at 5 calls.

---

## 4a · Robustness to label noise & per-reaction consistency

![w:1060](figs/slide_fig8_curse_and_rxns.png)

* **Left — No winner's curse for the network**: Selection baselines (`library best`, `best of 125 random`, `best heuristic`) all lose **5.7–6.4 pts** when re-evaluated in equivalent MO bases. The Scorer's pick stays rock-solid (**48.7% $\to$ 48.9%**).
* **Right — Consistent across chemistry**: With **0 LUCJ calls**, the Scorer beats the **23-call** best heuristic on **8 out of 9** unseen test reactions (`[+5.6, +11.7]` 95% bootstrap CI over reactions), and `top-5 + LUCJ` wins **9 / 9**.

---

## 4b · Opening the black box: what did `norb = 8` really need?

![w:1060](figs/slide_fig9_inside_nn.png)

* **Left**: Across 6,113 test geometries, the Scorer puts **strong modes (`0, 1, 6, 7`)** on Heavy-Hex's two $\alpha\beta$ bridges **>97%** of the time, avoiding dead modes (`3, 4`).
* **Right — Answering Brandon's Flag 3 & 4 honestly**:
  * Simply swapping mode `1` onto bridge `4` — **`[0, 2, 3, 4, 1, 5, 6, 7]` (0 calls, 0 learned parameters!)** — already jumps from **26.0% $\to$ 50.0%**, matching the 0-call network (**49.1%**), while molecule-specific `top-5 + LUCJ` reaches **51.6%**.
  * **Why**: At `norb = 8` (only 2 strong singular pairs), fixing the mode-to-bridge alignment captures **~24 pts** universally; genuine molecule-specific routing only has **~2 pts** of room until **`norb ≥ 12–16`**!

---

## 4c · Prong 2 Proposer: ready when $N!$ becomes too large to list

![w:1060](figs/slide_fig10_proposer.png)

* At `norb = 8`, enumerating all $8! = 40,320$ layouts with Prong 1 takes milliseconds on GPU, so Prong 2 isn't needed yet.
* As a dry run for larger active spaces, **Prong 2 beam search ($K=50$, just 0.12% of $8!$) + Prong 1 reranking** recovers a top-10 layout **85% (heavy-hex) / 86% (square)** of the time, with median score gap **0.025 / 0.000**.

---

## 5 · Conclusions & concrete next steps for our codebase

1. **Immediate free win (+24 pts on heavy-hex, 0 calls)**:
   * Build heuristics in **Jastrow-mode space**, not MO space. Even the constant mode layout `[0, 2, 3, 4, 1, 5, 6, 7]` lifts heavy-hex recovery from **26% $\to$ 50%** with zero extra compute.
2. **Eliminate the 11-pt L-BFGS noise floor at the source (0 extra cost)**:
   * Parameterize $U = U_0 \exp(\kappa)$ starting from $\kappa = 0$ inside compressed DF so the fit is strictly invariant to MO numbering.
3. **20× faster LUCJ scoring (`fast_lucj.py`: `0.18 s` vs. `~4 s` / ordering)**:
   * Passing mask indices as runtime arrays into one cached `jax.jit` removes per-mask recompilation — making a **`norb = 12–16` dataset** (where molecule-specific entanglement routing truly separates ML from fixed templates) affordable on CPU.
4. **Align the training signal with *energy*, not $t_2$ residual**:
   * Because `ffsim` drops off-diagonal $J^{\alpha\beta}$ *after* fitting $t_2$, $t_2$-fit error barely tracks LUCJ energy ($\rho = 0.09$). Scoring/optimizing directly on MPS or variational energy connects layout selection cleanly to parameter improvement.

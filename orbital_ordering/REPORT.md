# Orbital ordering for L = 1 LUCJ: first pass on Brandon's dataset

*Fang Sun, December 2026. Code and logs: `orbital_ordering/` (see NOTES.md for file index).*

## TL;DR

1. **The data is in hand and backed up.** 853 files (42 GB) copied from
   `/global/cfs/cdirs/mp54/orbital_ordering/data`, consolidated into one 2.6 GB file
   with 157,968 geometries x 400 orderings x 2 topologies. All of Brandon's summary
   statistics reproduce.
2. **The orderings index LUCJ Jastrow modes, not molecular orbitals.** ffsim applies
   the interaction mask to the diagonal-Coulomb matrix in the rotated basis, whose
   axes are the modes of the t2 double factorization. The 22 MO-based heuristics are
   therefore effectively random orderings. This, rather than the small active space,
   is why "the signal for non-energy-ordered orderings is very weak": encoded in mode
   space, the ordering moves heavy-hex results by 24 points even at norb = 8.
3. **A sizable part of the label variation is optimizer noise.** Relabeling MOs within
   the occupied and virtual blocks changes nothing physically, yet moves a heavy-hex
   label by a median 11 pct points (within-geometry signal SD: 19.5); the ranking of
   orderings correlates only 0.70 between two equivalent labelings (square: 0.88).
   Methods that pick the best of many labeled orderings are inflated by this
   (winner's curse).
4. **The slide plan (scorer + proposer) works where ordering matters.** On the held-out
   test formulas, heavy-hex, measured on the noise-robust metric:
   - the learned scorer's argmax over all 8! orderings, chosen with **zero** LUCJ
     evaluations, reaches 48.9% of CCSD correlation: +9.2 points over the best of the
     23 heuristics (which needs 23 evaluations; 8 of 9 test reactions) and on par with
     the best of the whole 400-ordering library (+0.6, CI [-1.2, +2.2]);
   - checking its top 5 with LUCJ (5 evaluations) gives 51.9%, +3.7 [+2.2, +4.1] over
     the 400-evaluation library best.
   - On square the headroom is only ~2 points (identity is already 74.4%); the scorer
     ties identity at zero cost and ties best-of-125-random with 5 evaluations.

## 1. Data and label recipe

- 157,968 geometries (NEB images of 244 reactions, 36 formulas, <= 8 atoms),
  STO-3G, 4o/4v active space (norb = 8). Per geometry: 400 orderings (25 heuristics,
  125 random, 250 Mallows-perturbed), scored on heavy-hex and square.
- **Recipe, reproduced from the stored chemistry** (`reproduce_labels.py`):
  `ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, t1, n_reps=1, interaction_pairs,
  optimize=True, regularization=0.01)`, default L-BFGS-B limit, energy under the
  stored active-space Hamiltonian. The `optimize_maxiter: 0` attribute means
  "default", not "no optimization". In the same MO basis our recomputation matches
  99.3% (heavy-hex) / 99.6% (square) of labels within 1 pct point.
- **Splits**: official T1x formula split (train 29 formulas / val 4 / test 3; test
  has 9 reactions). Test formulas were not used for any decision.

## 2. What the ordering actually orders

ffsim zeroes entries of the Jastrow matrix Z outside the mask. Z lives in the basis
of the orbital rotation U, and for L = 1 the starting U is the eigenbasis of the "+"
quadrature of the dominant eigenvector of the reshaped t2, sorted by eigenvalue. So
"orbital i" in an ordering is **Jastrow mode i**: an equal superposition of one
occupied and one virtual natural transition orbital (HF occupation exactly 0.5),
with eigenvalue w_i = +-sigma_k / sqrt 2.

Evidence (`test_index_semantics.py`): with the optimizer switched off, relabeling MOs
leaves the energy unchanged to 1e-12 Eh, as it must if indices refer to modes.

Consequences:

- Identity = modes in eigenvalue order. It is the only heuristic that is structured
  in the right space, hence the best heuristic.
- QMI, exchange, NOON, t2-coupling heuristics are computed between MOs and then
  applied to mode labels, i.e. they act as random permutations.
- Each quadrature has two large and two small singular values
  (sigma_3 / sigma_1 median 0.12). On heavy-hex only sites 0 and 4 carry the
  alpha-beta (on-site) Jastrow term. Identity always puts one of them on a small
  mode; the library-best ordering puts both on large modes in 44% of geometries.

![signal](figs/fig_signal.png)

## 3. How noisy are the labels?

The compressed fit parameterizes U by the logarithm of the full unitary in the MO
basis. That parameterization is not equivariant to relabeling MOs, so L-BFGS can end
in different local minima for the same physical problem (`noise_floor.py`: 60
geometries x 16 orderings x 3 relabelings):

| | heavy-hex | square |
|:--|--:|--:|
| label spread of one ordering across 4 equivalent bases (median / p90) | 11.3 / 41.4 | 3.4 / 12.0 |
| within-geometry SD across orderings (median) | 19.5 | 9.5 |
| rank correlation of orderings between equivalent bases (median) | 0.70 | 0.88 |
| library-best ordering still best after relabeling | 64% | 62% |

![noise](figs/fig_noise.png)

Implications: (a) within-geometry rank correlations above ~0.7 (heavy-hex) are not
meaningful targets; (b) "best of N labeled orderings" is biased upward, more so for
larger N; (c) for future data, parameterizing U relative to its initial guess
(U = U0 exp(kappa), kappa starting at 0) makes the fit equivariant and removes this
noise source, at no cost.

Two further negative results: a better t2 fit with U frozen at its start does not
predict the energy (Spearman 0.09, `fixed_u_fit.py`), and capturing more same-spin
Jastrow weight on the chain correlates negatively with the energy. The fit objective
and the energy disagree.

## 4. Prong 1: the quality scorer

**Input.** Tokens are the 8 Jastrow modes, not MOs. Mode features: eigenvalue w,
|w| and its rank, share of sum w^2, mode one-body energy, mode self-Coulomb. Pair
features (attention bias): w_k w_l (the initial Jastrow entry), Coulomb (kk|ll) and
exchange (kl|lk) between modes. Global: lambda_0, the four singular values, CCSD
correlation energy, number of atoms. The ordering enters **only through its mask**
(which modes are adjacent, chain distance, which modes sit on alpha-beta sites), so
orderings with the same mask score identically (e.g. reversal on square).

**Training.** One model per topology; official train formulas, every second NEB
image (69k geometries); listwise ListNet loss over each geometry's 400 orderings
(target softmax(pct / 0.3 SD)); model selection by validation regret.

**Two heads.** *Factorized*: score = sum of learned edge values over adjacent mode
pairs + learned site values on alpha-beta sites (all 8! orderings scored in 12 s for
30k geometries; for larger norb its argmax is a max-weight Hamiltonian path,
solvable by dynamic programming). *Full*: two extra attention layers on each
ordering's masked mode graph, non-additive. The full head is clearly better, so the
interactions between mask choices matter:

| validation formulas | factorized | full |
|:--|--:|--:|
| heavy-hex: pick from library, mean pct / regret / beats identity | 28.0 / 19.1 / 67% | **32.3 / 14.9 / 76%** |
| heavy-hex: within-geometry Spearman | 0.35 | **0.45** |
| square: pick from library, mean pct / regret / beats identity | 71.7 / 7.6 / 57% | **72.4 / 6.9 / 64%** |
| square: within-geometry Spearman | 0.37 | **0.51** |

The scorer's argmax over all 8! orderings lies inside Brandon's library for only
~1% of geometries, so every exhaustive pick was rescored with LUCJ.

## 5. Held-out results (test formulas, 9 reactions)

2,500 test geometries; every chosen ordering rescored with LUCJ in the original MO
basis and in 3 equivalent relabeled bases. "Robust" = mean over the 4 bases. CIs:
bootstrap over reactions.

| heavy-hex | LUCJ calls to choose | original basis | robust | beats identity |
|:--|--:|--:|--:|--:|
| identity | 0 | 26.3 | 25.3 | - |
| random library ordering | 1 | 23.8 | 23.9 | 44% |
| best of 10 random | 10 | 42.2 | 37.8 | 80% |
| best heuristic | 23 | 45.7 | 39.6 | 78% |
| best of 125 random | 125 | 52.6 | 47.0 | 93% |
| library best | 400 | 54.6 | 48.2 | 92% |
| factorized scorer, argmax of 8! | 0 | 39.6 | 39.6 | 79% |
| **scorer, top of library** | 0 | 46.7 | 46.6 | 90% |
| **scorer, argmax of 8!** | 0 | 48.7 | **48.9** [44.5, 51.4] | 92% |
| **scorer, top 5 checked with LUCJ** | 5 | 53.3 | **51.9** [47.3, 53.7] | 95% |

| square | LUCJ calls to choose | original basis | robust | beats identity |
|:--|--:|--:|--:|--:|
| identity | 0 | 74.4 | 74.4 | - |
| best of 10 random | 10 | 75.0 | 73.7 | 42% |
| best heuristic | 23 | 76.8 | 75.6 | 52% |
| best of 125 random | 125 | 78.0 | 75.9 | 72% |
| library best | 400 | 78.6 | 76.4 | 80% |
| scorer, argmax of 8! | 0 | 74.5 | 74.6 | 54% |
| scorer, top 5 checked with LUCJ | 5 | 76.7 | 75.8 | 72% |

Paired differences on the robust metric (same geometries; CI over reactions):

| | heavy-hex | square |
|:--|--:|--:|
| scorer argmax (0 calls) - best heuristic (23) | **+9.2** [+5.6, +11.7] | -1.0 [-1.6, -0.7] |
| scorer argmax (0 calls) - library best (400) | +0.6 [-1.2, +2.2] | -1.7 [-2.4, -1.3] |
| scorer argmax (0 calls) - identity | **+23.6** [+18.5, +26.2] | +0.3 [-0.2, +1.1] |
| scorer top 5 + LUCJ (5) - library best (400) | **+3.7** [+2.2, +4.1] | -0.6 [-1.1, -0.3] |

Per reaction, the zero-cost scorer beats the 23-call best heuristic in 8 of 9 test
reactions on heavy-hex, 1 of 9 on square.

![pareto](figs/fig_pareto.png)

![curse](figs/fig_curse.png)

## 6. Prong 2: the proposer

A pointer network over the same mode tokens builds an ordering site by site and is
trained to imitate the scorer's exhaustive top 10 (soft targets; reversal-equivalent
targets merged on square). At test time beam search yields K proposals, the scorer
ranks them, and we ask how close the chosen one is to the scorer's exhaustive optimum:

| K proposals | heavy-hex: in scorer's top 10 of 40,320 | square: in top 10 of 20,160 |
|--:|--:|--:|
| 1 | 13% | 19% |
| 5 | 35% | 50% |
| 10 | 48% | 61% |
| 50 | 85% | 86% |

![proposer](figs/fig_proposer.png)

For norb = 8 the proposer is unnecessary: scoring all 8! orderings takes 0.2 s per
geometry. It matters only beyond ~12 orbitals, where exhaustive search is impossible.
There, the factorized head offers a second route: its learned edge and site values
define a max-weight Hamiltonian-path problem that dynamic programming solves exactly
up to ~20 orbitals.

## 7. Recommendations and next steps

1. **Fix the label noise at the source.** Parameterize U relative to its starting
   point (U = U0 exp(kappa), kappa0 = 0) in the compressed fit; the fit then becomes
   equivariant to MO labeling and the noise in section 3 disappears. Our fast
   evaluator (`fast_lucj.py`, 0.18 s per ordering, one JIT compile per topology)
   makes a re-run of a subset cheap on any CPU allocation.
2. **Rebuild the heuristics in Jastrow-mode space.** The obvious one: put the
   largest-|w| modes on the alpha-beta sites (Spearman 0.33 alone on heavy-hex).
   Mode-basis QMI/exchange require the CCSD density matrices transformed with U0.
3. **Measure the true optimum** (Brandon's flag 1) for a few hundred held-out
   geometries by scoring all 8! orderings with the fast evaluator: about 2 CPU-hours
   per geometry and topology.
4. **Variable size.** The mode-token architecture already handles any number of
   modes; norb = 10/12 data would test whether the scorer generalizes in size, where
   ordering matters most on hardware.
5. **Energy, not t2 fit.** The fit objective and the energy disagree (section 3);
   an energy-aware LUCJ initialization would change which orderings are good, so the
   ordering model should be retrained on whatever initialization is used downstream.

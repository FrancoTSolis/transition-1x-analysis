# Project status

_Snapshot: 2026-10-05. Refresh with the commands in [Refreshing](#refreshing)._

## Dataset generation (Transition1x, < 9 atoms, STO-3G, 4o/4v active space)

| | planned | completed | % |
|---|---:|---:|---:|
| Geometries | 170,408 | 157,968 | 92.7 |
| Orderings (400 per geometry) | 68,163,200 | 63,187,200 | 92.7 |
| LUCJ scores (orderings × 2 topologies) | 136,326,400 | 126,374,335 | 92.7 |

- **Geometries left: 12,436** (missing, none partial) in 425 of the 853 slices. 428 slices are finished.
- **Errored: 4.** All are CCSD non-convergence. They are deterministic and won't be retried.
- **Unscored rows in complete systems (NaN `pct_ccsd`):** 5 on heavy-hex, 60 on square.
- **Coverage:** all 36 formulas and 244 reactions appear. By atom count: 4: 298/298, 5: 3,183/3,534,
  6: 12,117/12,790, 7: 26,375/28,420, 8: 115,995/125,366.
- **Library per geometry:** 25 heuristics, 125 random and 250 Mallows-perturbed orderings (10 T × 25).
  That is 3.95 M heuristic, 19.7 M random and 39.5 M perturbed orderings in total.
- **Storage:** 40 GB in `$SCRATCH/orbital_ordering/data` (853 files). **There is no copy on CFS or HPSS.**

### Throughput

| round | jobs | s / geometry (mean / median per job) | hit `--time-budget` |
|---|---:|---|---:|
| 1 (`slurm/t1x_*.slm`) | 507 | 152 / 153 | 262 |
| 2 (`slurm/restart/`, Oct 4) | 608 | **263 / 271** (127–423) | 425 |

Round 2 ran much slower than round 1. `progress.py`'s default `--sec-per-geometry 220` is therefore
too tight again. It quotes ≤ 95 CPU node-hours for the rest, but at ~270 s/geometry the remainder is
**~120 node-hours**.

**Next action:** the 608 files in `slurm/restart/` are from Oct 4 and are stale. Regenerate them, then submit:

```bash
pyEnv/bin/python progress.py --write-restart --sec-per-geometry 330
for f in slurm/restart/t1x_*.slm; do sbatch "$f"; done
```

## Summary statistics (157,968 complete systems)

%CCSD correlation energy recovered by LUCJ (L=1). Per-system quantities are averaged over systems.

| | heavy-hex | square |
|---|---:|---:|
| best ordering (mean ± sd, median) | 49.3 ± 9.7, 48.4 | 80.3 ± 6.4, 80.3 |
| worst ordering | −36.1 ± 35.8, −27.5 | 42.2 ± 16.9, 45.0 |
| spread best − worst | 85.4 ± 36.9, 76.8 | 38.1 ± 13.7, 36.1 |
| best heuristic | 40.9 ± 11.1 | 77.9 ± 7.1 |
| best of 125 random | 47.4 ± 10.0 | 79.7 ± 6.5 |
| best perturbed | 48.4 ± 9.9 | 80.0 ± 6.5 |
| a random ordering | 16.2 ± 11.8 | 67.8 ± 8.2 |
| a heuristic is best / in top 3 | 6.0% / 17.7% | 5.7% / 17.0% |
| a random is best / in top 3 | 38.7% / 76.2% | 39.9% / 76.4% |
| a perturbed is best / in top 3 | 61.5% / 94.0% | 60.4% / 93.7% |
| scores < 0 (above HF) | 15.6% | 0.09% |

Ties count for every ordering that attains them, so the "best" shares sum to more than 100%.

Heuristic means (top 5 / bottom 3):

| heavy-hex | mean % | | square | mean % |
|---|---:|---|---|---:|
| identity = symmetry_block (reversed: same mean, different top-3) | 23.32 | | identity = reversed = symmetry_block | 72.89 |
| tsp_exchange | 18.22 | | noon_centered | 68.67 |
| agglomerative_exchange | 17.26 | | sloan_exchange | 68.17 |
| sloan_exchange | 16.99 | | fiedler_t2 | 68.05 |
| … | | | … | |
| noon = symmetry_block_noon | 12.88 | | noon = symmetry_block_noon | 66.54 |
| amplitude_norm | 12.65 | | orbital_energy_alternating | 66.43 |

Takeaways:

- On heavy-hex the ordering decides most of the result: an 85-point spread per system.
- **Canonical energy order (`identity`) is the strongest heuristic on both topologies.** On heavy-hex,
  most of the 23 others are no better than a random ordering (16.2%).
- `symmetry_block` always equals `identity`, and `symmetry_block_noon` always equals `noon`.
  Point-group labels are presumably missing on distorted NEB geometries, so the 25 heuristics are 23
  distinct ones.
- The best of 125 random orderings comes within ~2 points of the overall best. The perturbed samples
  supply most of the top orderings.

## To be completed

### 1. Finish the sweep

- Regenerate the restart jobs as described above and submit them. Re-run `progress.py` until `missing = 0`.
- Archive the data to HPSS (`htar`) or CFS before relying on it, because `$SCRATCH` purges files not
  accessed for 8 weeks.
- Commit the code that produced the dataset (see Flags) and record the hash with the data.

### 2. Consolidate the training data

The per-system HDF5 layout is not a training format: one pass over `pct_ccsd` alone takes about 20 min
(13 min of it sys time, all metadata). Write one contiguous file of fixed-shape arrays:

- per system: `qmi`, `exchange`, `t2_coupling` (8×8); `mo_energy`, `occupations`,
  `natural_occupations`, `amplitude_weights`, `entropies` (8); `centroids` (8×3); `e_hf`, `e_ccsd`;
  formula, reaction, image, natoms;
- per ordering: `order` (400×8, int8), `family`, `pct_ccsd` (400×2, float32).

That comes to roughly 1–2 GB, which fits in memory on one node.

### 3. Train/validation/test partitioning

The 170k geometries come from only **244 reactions in 36 formulas**. Neighbouring NEB images are
near-duplicates. **A random split by geometry would leak and inflate every metric.** Split by group:

| official T1x split | formulas | reactions | geometries |
|---|---:|---:|---:|
| train | 29 | 214 | 149,892 |
| val | 4 | 21 | 13,538 |
| test | 3 | 9 | 6,978 |

- **Primary split: the official T1x formula split.** It is leak-free across molecules and comparable to
  other T1x work. It is also lopsided: test has only 9 reactions, so report per-reaction results with
  confidence intervals, not one pooled number.
- **Secondary: grouped k-fold over the 29 training formulas** (e.g. 5 folds), for model selection and
  variance estimates.
- Don't split by reaction within a formula. Reactants and products of different reactions with the
  same formula are often the same molecule.
- Keep the test formulas untouched until the final evaluation.

### 4. Neural-network training plan (draft, open decisions marked ❓)

**Task.** Given a system's orbital features and a topology, output the ordering that maximises
`pct_ccsd`.

**Recommended approach: a learned surrogate plus exhaustive search.** With norb = 8 there are only
8! = 40,320 orderings. Train a model `f(system, ordering, topology) → score` and take the argmax over all
40,320 at inference. This costs milliseconds on a GPU and avoids permutation-output heads (pointer
networks, Sinkhorn) entirely.

- **Input encoding.** Orbitals are nodes with per-orbital features plus a site embedding (the site the
  ordering puts them on). Edges carry the pair couplings (`qmi`, `exchange`, `t2_coupling`) plus a flag
  for whether the topology's mask (`pairs_aa` / `pairs_ab`) connects the pair. A GNN or transformer over
  orbitals produces a pooled score.
  ❓ Should the model see the raw site position, or only the induced interaction graph? The score
  depends only on the mask, so the graph form is the right invariance.
- **Loss.** A listwise ranking loss within each system (ListNet / softmax over that system's 400
  orderings), optionally plus MSE on standardised `pct_ccsd`. Absolute levels vary a lot between
  systems; within-system ranking is what the argmax needs.
- **Topologies.** ❓ One model with a topology flag, or one model per topology? Start with one model per
  topology. Heavy-hex is the case that matters (85-point spread versus 38).
- **Equivalences.** Orderings that induce the same mask are the same sample. Deduplicate, or use the
  equivalence as augmentation; on square, `identity` and `reversed` always tie.
- **Baselines to beat**, all at matched compute, on the held-out formulas:
  `identity`; the best of 23 heuristics (costs 23 LUCJ evaluations); best-of-k random for
  k ∈ {1, 10, 125}. Each LUCJ evaluation costs about 3 CPU-seconds, so a single prediction has to beat
  best-of-k at the k the user would otherwise pay for.
- **Metrics.** Regret against the library best; percentile rank of the prediction within the system's
  400 orderings; the rate at which the prediction beats `identity`. For every predicted argmax that falls
  outside the library, **rescore it with LUCJ**: the surrogate's value is not ground truth.
- ❓ Model size, optimiser, compute (a GPU node on Perlmutter), and the stopping criterion.

### 5. Flags: things not yet considered

1. **The library best is not the true optimum.** There are 40,320 orderings and 400 are scored. The
   best of 125 random orderings already beats the best heuristic, which suggests the top of the
   distribution isn't saturated. Exhaustively score a few hundred held-out geometries
   (≈ 35 CPU-h each, 20,160 on square after reversal) to measure how far the library best sits from the
   optimum. Without this the training labels and the "regret" metric have an unknown ceiling.
2. **Label noise is not quantified.** Rescore a subset (e.g. 1k orderings) with different seeds or
   initialisations to get a noise floor. Many top-3 rankings may sit inside it, and a ranking loss
   trained on noise wastes capacity.
3. **The dataset is narrow:** norb = 8, STO-3G, L = 1, heavy-hex bridge spacing 4 only. A fixed-size
   model says nothing about the larger active spaces where ordering matters on hardware. If generalising
   in size is a goal, the architecture must handle variable size from day one, and some norb = 10/12
   data is needed.
4. **Canonical orbital order is a feature leak and a strong prior.** `identity` wins because the MO index
   *is* energy order. A model that sees orbital indices can learn "do nothing". Check that the learned
   model's gain over `identity` is real on held-out formulas.
5. **Orbital-crossing discontinuities.** Along an NEB path, near-degenerate canonical MOs can swap
   energy order between images, which permutes the labels. Expect label jumps at crossings. Group-level
   splitting is safe, but the noise affects training.
6. **Two heuristics are duplicates** (`symmetry_block` = `identity`, `symmetry_block_noon` = `noon`).
   Confirm why (missing irreps?) and drop or fix them, so heuristic "best" counts aren't double-counted.
7. **Heavy-hex scores are often negative** (15.6% of scores, worst-ordering mean −36%). This is real
   behaviour of the masked fit. A regression loss on raw `pct_ccsd` will chase those tails, which is
   another reason to prefer ranking or standardisation.
8. **Reproducibility.** The dataset was produced by uncommitted code (modified `transition1x_pipeline.py`;
   untracked `make_slurm.py`, `progress.py`, `ordering_stats.py`). Commit before training and store the
   hash with the consolidated file.
9. **Data durability.** 40 GB lives only on purgeable `$SCRATCH`. Archive it to HPSS/CFS.

## Refreshing

From the repo root. Each scan reads all 853 results files and takes about 1–20 min:

```bash
pyEnv/bin/python progress.py --list      # geometries planned/complete/errored/missing, per-slice todo (~1 min)
pyEnv/bin/python ordering_stats.py       # summary statistics (~20 min)
squeue --me                              # running jobs
```

Ordering counts are `400 × geometries`. Score counts are `2 × orderings` minus unscored rows.

# Orbital-ordering data: working notes

Data: Brandon's sweep, copied from `/global/cfs/cdirs/mp54/orbital_ordering/data`
(853 HDF5 files, 42 GB) to `data_raw/`. Consolidated with `consolidate.py` into
`consolidated.h5` (157,968 geometries, 2.6 GB; matches his count).

## Findings so far

1. **Brandon's summary statistics reproduce exactly** from the consolidated file
   (`explore.py`): heavy-hex best 49.3 / identity 23.3 / best of 125 random 47.4;
   square best 80.2 / identity 72.9.

2. **Label recipe pinned down** (`reproduce_labels.py`): ffsim
   `UCJOpSpinBalanced.from_t_amplitudes(t2, t1, n_reps=1, interaction_pairs,
   optimize=True, regularization=0.01)` with the default L-BFGS-B iteration limit.
   `optimize_maxiter: 0` in the files is a "default" sentinel, not "no optimization".
   Reproduction in the same MO basis: 99.3% (heavy-hex) / 99.6% (square) of
   orderings within 1 pct point.

3. **The ordering's indices are LUCJ Jastrow modes, not MOs**
   (`test_index_semantics.py`). ffsim masks the diagonal-Coulomb matrix, whose rows
   are the columns of the orbital rotation; for L = 1 the initial rotation is the
   eigenbasis of the "+" quadrature of the top eigenvector of the reshaped t2, in
   ascending eigenvalue order. Each mode is an equal mix of an occupied and a virtual
   natural transition orbital (HF occupation exactly 0.5). Without the optimizer
   (optimize=False) the energy is exactly invariant to relabeling MOs, as expected
   for mode indices.
   - Consequence: the 22 MO-based heuristics (QMI, exchange, NOON, t2 coupling, ...)
     are computed in the wrong space and act as random orderings. Identity is the one
     structured ordering in mode space (modes sorted by eigenvalue), which is why it is
     the best heuristic.
   - MO-space "captured coupling" scores: within-geometry Spearman with pct -0.07..0.
     Mode-space "w^2 on alpha-beta sites": Spearman 0.33 on heavy-hex.
   - Identity always puts one heavy-hex alpha-beta site on a small mode (two large
     singular values per quadrature; sigma_3/sigma_1 median 0.12). Library-best
     orderings put both alpha-beta sites on large modes in 44% of geometries.

4. **Large optimizer-induced label noise** (`noise_floor.py`, 60 geometries x 16
   orderings x 3 relabelings). Relabeling MOs within the occupied and virtual blocks
   is physically exact, yet the compressed fit (absolute logm parameterization of U,
   not equivariant to the MO basis) lands in other local minima:
   - heavy-hex: per-ordering spread median 11.3 pct points (p90 41.4) vs
     within-geometry SD 19.5; rank correlation between equivalent bases 0.70.
   - square: spread median 3.4 (p90 12.0) vs SD 9.5; rank correlation 0.88.
   - Winner's curse: methods that select by the stored label (best heuristic,
     library best) lose 5-6 points under the basis-averaged metric; model picks
     do not.
   - Fix for future data: parameterize U relative to the initial guess
     (U = U0 exp(kappa), kappa0 = 0), which makes the fit equivariant, or average
     over relabelings.

5. **A better fixed-U t2 fit does not mean a lower energy** (`fixed_u_fit.py`):
   Spearman 0.09; and more captured same-spin coupling correlates negatively with
   pct (-0.12). The compressed-DF objective is misaligned with the energy.

6. **Fast evaluator** (`fast_lucj.py`): same computation as ffsim with the mask as a
   runtime input, one JIT compile per topology: 0.18 s per ordering (vs ~4 s), median
   deviation from stored labels 0.004 / 0.0006 pct points, none above 1 point (192
   orderings).

## Models

- `scorer.py`: transformer over the 8 Jastrow-mode tokens (mode features, pair
  features as attention bias); an ordering enters only via its mask (adjacency,
  path distance, alpha-beta flags). Listwise loss per geometry. Heads: factorized
  (additive over adjacent pairs + alpha-beta sites) and full (attention over each
  masked mode graph). Full > factorized on validation.
- `exhaustive.py`: score all 8! orderings; argmax is inside the library ~1% of the time.
- `rescore.py`: LUCJ ground truth for picks (original basis + relabelings).
- `proposer.py`: pointer network distilled from the scorer's exhaustive top-10.

# Handoff: ML-LUCJ (ccsd_amplitudes/), state as of 29 Oct 2026

**Read in this order:**
1. this file;
2. `docs/followups_2026-10.md` — the latest results and the ranked next steps;
3. `docs/ucj_init/report.md` — 29 Oct: Avijit's UCJ optimizer (its objective has no minimum) and our network as a
   start for exact LUCJ optimization (§7 below);
4. `slides/deck_v5.md` — the whole story in 26 slides;
5. `docs/chem_frame_pretraining.md` (how pretraining works), `docs/rl_larger_molecules.md` (RL at 15–29 orbitals);
6. `docs/optimize_true_learnability_study.md` (why the old label regression failed).

## 1. Where things stand

**The pipeline.** A network predicts LUCJ parameters (2 layers, square connectivity, spin-balanced; U and Z/J; the
final orbital rotation comes from t1) from the CCSD amplitudes of Transition1x molecules (STO-3G, frozen core,
15–44 orbitals, 30,205 molecules).

1. **Pretraining.** A slot model works in a chemistry frame: geometry-defined atom-centred hybrids. It is trained on
   ffsim's compressed-DF (optimize=True) objective itself, not on the labels (`runs_ot/slotall_T4/best.pt`,
   4 recycles).
2. **Fine-tuning.** GRPO on the LUCJ variational energy.

**Headline (variational energy, % of the CCSD correlation energy).** One policy (`rl_runs/grpo_n29_tn/policy_last.pt`,
tag `rl4n29f`) beats the per-molecule optimize=True labels at every size tested:

| set | energies | labels | policy | honest gain (3 seeds) |
|:--|:--|--:|--:|:--|
| norb 15–16 (9 molecules) | exact | 62.0 | 70.3 | |
| norb 17–18 (22) | exact | 61.7 | 68.6 | **+5.7 ± 0.7** (late-training mean; +7.4 was selection-inflated) |
| norb 19 (12, untouched) | exact | 66.7 | 68.9 | **about +2 ± 1** (≈ seed spread) |
| n29 test (24, untouched, 4 formulas) | MPS χ256 | 60.4 | 66.5 | 24/24 molecules better |

Labels run to convergence (5,000 iterations) leave the baseline unchanged (61.03 → 61.06 %).

**The caveat that matters most: SQD/QSCI.** Under Lin et al.'s noiseless protocol (arXiv:2511.22476; local checkout
`../wan-hsuan-lucj/`):
* A better variational energy does **not** give a better QSCI energy. The QSCI error follows the number of distinct
  sampled configurations (ρ −0.96).
* Our best QSCI policy is `rl4L`. It is level with Lin's compressed DF at 10⁵ samples (8.6 vs 8.0 mHa) and behind it at
  10⁶ (2.08 vs 0.69).
* Winning on SQD needs a QSCI-aware reward (§5).

**Other results:**
* **Reaction barriers.** 2-layer LUCJ overestimates barriers by ~15 kcal/mol against CCSD(T) (CCSD: 4.6).
* **Engines.** The dm TN engine is accurate to 44 orbitals. MPS sampling works at 58 qubits (χ512 ≡ exact for QSCI).
  The diagonalization (1–2 M determinants at norb 29) is the bottleneck.
* **Beyond GRPO (11–12 Dec).** SFT on L-BFGS-refined parameters collapses on held-out molecules (9 FCI molecules:
  70.3 → 54.5–58.3 %). Exact-gradient energy fine-tuning from `rl4n29f` (`pretrain/rl/gradft_slot.py`, 18 molecules of
  norb 15–16, 100 steps) gains +3.8 on the norb-17 C2HNO set and +1.7 on the 9 FCI molecules, but loses 1.2 on n29
  test24 (66.5 → 65.3, 4/24 better); Krylov vectors to CCSD stay at 3. Numbers in
  `pretrain/opt_true/results/followups/gradft/summary.json`; write-up in `../poster_2026-12-07/poster_talking_points.md`
  (part 6).
* **QSD follow-ups (13–14 Dec).** Full write-up in `../poster_2026-12-07/poster_talking_points.md` (part 7).
  * One GPU Lanczos per start (`pretrain/followups/fci_gpu.py`, `qsd_gpu.py`) gives the FCI energy, the
    ground-state fidelity, power-Krylov energies and real-time Krylov matrices; norb 17 is now routine. FCI exists for
    the 9 small_val molecules and the 4 C2HNO norb-17 TSs.
  * Real-time Krylov with sampling noise (`qsd_realtime.py`): the learned start's lead over HF grows with noise (9
    molecules: at relative noise 1e-5 HF never reaches CCSD within 10 vectors, rl4n29f needs 5; at 1e-3 its best error
    is half of HF's).
  * Gate counts (`qsd_resources.py`): LUCJ 1.4k CX vs 74k–162k CX per double-factorized Trotter step (32 qubits).
  * NOQE (`noqe.py`): with CCSD/MP2-correlated paired-excitation references it barely beats one LUCJ state; with
    all correlators optimized for the NOQE energy (`noqe_opt.py`) the 4 TSs go from 6.9 to 2.0 x the CCSD error
    (single-LUCJ L-BFGS ceiling 3.8), mostly from the excited references.
  * Krylov-energy fine-tuning (`gradft_slot.py --objective krylov2`, run `rl_runs/k2ft_v1`, step 70): 2-vector
    error 2.02 -> 1.80 x CCSD on the 9 molecules, still 3 vectors to CCSD; n29 test 66.50 -> 66.11.
  * NOQE-energy fine-tuning (`pretrain/rl/noqe_ft.py`, 15 Dec; the network reads an excited reference through
    permuted frame rows and its own t2/t1): joint training (`rl_runs/noqeft_v1`) only improves the ground reference
    (excited NOQE weights ~0.03 swamp their gradients); with the ground frozen (`noqeft_v2`, `noqeft_v3`) the
    excited references improve on the training molecules but not on the held-out C2HNO set or the 9 FCI molecules
    (median 10.46 x CCSD vs 10.19 with CCSD/MP2-fit excited correlators; per-molecule optimum 1.98 on the TSs).
* **Meeting with Brandon (15 Dec).** Notes and analysis in `../poster_2026-12-07/poster_talking_points.md` (part 8);
  his reward slides are `slides/FILE_9231.pdf`.
  * He wants NOQE pursued with a better model space, built on Krotz, Whaley, Head-Gordon (arXiv:2611.07244,
    NOCI-RSPT: perturb-then-diagonalize over nonorthogonal determinants, with model-space projection and regularized
    amplitudes). He expects one LUCJ layer plus well-chosen determinants to beat CCSD; Krylov QSD is limited by Δt.
  * Our NOQE references (HF + top-|t2| paired doubles in HF orbitals, unprojected, MP2 fallback) have exactly the
    redundancy and intruder problems that paper addresses. NOQE v2 is in progress.
  * Real-time Krylov (P13): Δt = π/(E_max − E_min) = 0.11–0.15 a.u., while E1 − E0 = 0.11–0.39 Ha, so the two
    lowest states dephase by only 0.013–0.056 rad per step.
  * Rewards: E − E_CCSD(T) is identical to our reward under per-group standardization; the NOQE energy is the one
    worth retrying; HF-overlap rewards rank infidelity worse than the energy (0.68 vs 0.99).
  * Surrogate rankers for TN energies: MLIP-reward RL for crystals documents repeated reward hacking
    (arXiv:2610.03880); use a ranker only to pre-screen candidates whose rewards come from the TN engine.
* **NOQE v2 (16 Dec; `pretrain/followups/noqe_v2.py`, tables `noqe_v2_report.py`, results `results/followups/noqe_v2/`).**
  * Classical NOCI-RSPT proxies, exact in the FCI space (projected, sigma-regularized MP2 dressings of every paired
    double, 2 H applications per determinant; RS2 reproduces PySCF MP2 to 2e-8 Ha). Unregularized dressings blow up
    on intruders, and greedy selection by RS2/RS3 then picks exactly those determinants.
  * Selection is not the bottleneck: greedy model spaces under every proxy match the largest-|t2| pairs, and the
    proxies saturate at 4 determinants (RS3 median 4.93 -> 3.59 x CCSD).
  * Fitted (unoptimized) correlators barely help (TS median 7.08 -> 6.79 with 4 references and the network ground).
  * Ceiling with one LUCJ layer and each reference's final orbital rotation optimized (free in depth; gradient
    checked to 7 digits), about 500 L-BFGS steps: with 8 references all four TSs are below CCSD (0.85, 0.84, 0.62,
    0.75; median 0.80 x CCSD, still descending); with 4 references 1.11–1.57 (median 1.26; old 2-layer, F fixed:
    1.98); single 1-layer LUCJ 5.25–7.73. C2H3N_rxn2858_TS with 4 references and 2 layers: 0.64. Tables:
    `noqe_v2_report.py`; slide 17 of `slides/brandon_2026-12-15.md` shows them.
  * Sampling noise (`noqe_noise.py`, the noise model of `qsd_realtime.py`): 8-reference NOQE stays at 0.80 x CCSD
    to eps 1e-4 and is 0.71 / 2.76 at 1e-3 / 1e-2; Krylov (best K <= 10) from the network start 0.63 / 1.23 / 4.76,
    from the per-molecule optimum 0.40 / 0.79 / 3.07, but 0.03 noiseless.
  * 12-orbital truncations (`noqe_small.py`; `NOQE_V2_SPACE=_a12` switches every `noqe_v2.py` stage to them): same
    pattern (4 TSs: 4 references 0.56–0.97, 8 references 0.26–0.57 x CCSD) at about 15 min per molecule. The
    amortization data set (all 192 molecules with Hamiltonians, 4-reference ceilings) is built by
    `rl_runs/noqe_a12_data.sh`: fitted correlators median 15.1 x CCSD, ceilings 1.13 (76 of 192 below CCSD).
  * Amortization, first try (`pretrain/rl/noqe_amortize.py`, runs `rl_runs/noqe_amortize_v*`): a transformer over
    the orbital-pair tokens of all 4 references outputs corrections to the fitted LUCJ parameters and final rotations,
    trained on the exact NOQE energy (reaction split: test = the 4 FCI reactions, 12 molecules; val 22; train 158).
    After 40 epochs val 15.97 -> 12.3 and test 14.96 -> 12.6–12.8 (ceilings 1.12 / 1.29); the training set itself only
    reaches 11–12, so the model underfits (larger steps diverge). Second round (`--sup-epochs`, `--recycle`,
    `--d/--layers/--heads`): regression on the ceiling corrections fits the training set (MSE 6e-4) but generalizes
    badly (val 16 -> 38 -> 98 as the fit improves), like the earlier SFT; recycling first diverged because a constant
    feature column (Im K_F of the real fitted rotations) had std ~0 (scale floor 0.05 now) and is then as slow as one
    pass; a bigger network is as slow too. Both finished 150 epochs: best val 12.2 (epochs 41 and 48; test 12.7 and
    12.9), then overfitting (train 8–9, val 14–17).
* **Deck for Brandon, 18 Dec.** `slides/brandon_2026-12-18.md` (+ `.pdf`; figures `slides/figs_1218/` from
  `slides/make_brandon_1218_figs.py`): all results since 15 Dec, ending with a works / not yet / untried checklist.
* **Ranker pilot (16 Dec; `pretrain/rl/ranker_pilot.py`, results `results/followups/ranker_pilot/`).** Ranking a GRPO
  group is a gradient problem (true-gradient Spearman 0.976). A gradient head on the policy's pair features, trained
  on 14 molecules' exact gradients, has cosine 0.41 with the true gradient on the 9 FCI molecules and group Spearman
  0.38 (HF-weight proxy 0.61, chi-64 MPS 0.983). As a pre-screen it helps (top 8 of 64 beat 8 random on 8/9);
  following it gains 4.0 mHa where the true gradient gains 10.2, and makes one molecule worse.
* **NERSC.** The 2027 ERCAP GPU note (`docs/nersc_2027_gpu_budget.md`, model `docs/nersc_2027_cost_model.py`) asks
  for 10,000 node-hours. It went to Brandon; the deadline was 5 Oct 2026.

## 2. Code map

| path | what |
|:--|:--|
| `pretrain/opt_true/` | frames, slot models, `train_slot_all.py`, `eval_slot*.py`, `dftorch.py` (compressed-DF objective) |
| `pretrain/rl/grpo_slot.py` | GRPO driver. `--reward exact\|tn\|queue` (`--queue-kind exact\|tn`); `--init-policy`, `--prefix-T 3` (frozen recycles), `--tn-impl` |
| `pretrain/rl/policy_dump.py` | candidates → energy-task pickle. Tags `init:`, `init4:` (pretrained), policy checkpoints; `--labels-dir` adds the label |
| `pretrain/rl/gpu_energy.py` | exact LUCJ energy on one GPU, complex64 to ~1e-7 Ha. Up to norb 18 on 40 GB, norb 19 on ≥ 60 GB. `state()` returns the CI matrix |
| `pretrain/rl/tn_energy.py` | MPS energy, density-matrix engine (`method="dm"` on CUDA, `"zipup"` on CPU); verified |
| `pretrain/rl/tn_energy_v1.py` | frozen zip-up engine. **Every n29 number in the docs used it** (`--tn-impl v1`) |
| `pretrain/rl/tn_sampler.py` | perfect MPS sampling on the GPU, plus integrals in the samples' basis (F·S, not MO); tests in `tests/test_tn_sampler.py` |
| `pretrain/rl/reward_queue.py`, `launch_workers.sh` | shared-filesystem energy queue. GPU guard: ≤ 2 user GPUs per machine on scai3–7. `worker --kind exact\|tn\|grad --chi --tn-impl --zip-margin --block2-threads`; env `THREADS`, `WORKER_ARGS` |
| `pretrain/rl/gradft_slot.py`, `sft_slot.py` | exact-gradient energy fine-tuning of a GRPO policy (adjoint gradients from `--kind grad` workers; `--objective krylov2` for the two-vector Krylov energy); SFT on L-BFGS targets from `ucj_init/opt_policy_family.py` (negative result) |
| `pretrain/rl/krylov2_eval.py` | two-vector Krylov energies E2 of policy dumps (E2 below E_CCSD = two vectors beat CCSD; no FCI needed) |
| `pretrain/rl/noqe_ft.py` | NOQE-energy fine-tuning (`reward_queue worker --kind noqe`; `--freeze-ground`) and NOQE evaluation of policies (`--eval`, `--ground-policy`); reference inputs from `runs_ot/noqe/<name>.npz` (`noqe.py --stage fit`) |
| `pretrain/followups/fci_gpu.py`, `qsd_gpu.py`, `qsd_gpu_report.py` | GPU FCI-space Lanczos (complex128 `LUCJGradGPU.sigma`): FCI energy, fidelity (Gauss weight), Krylov curves, Lanczos coefficients per start |
| `pretrain/followups/qsd_realtime.py`, `qsd_resources.py` | real-time Krylov with sampling noise from the stored coefficients; LUCJ vs Trotter-step gate counts |
| `pretrain/followups/noqe.py`, `noqe_opt.py`, `noqe_report.py` | NOQE with LUCJ-correlated references (fit on CPU, solve on GPU); joint optimization of all references for the NOQE energy |
| `pretrain/followups/noqe_v2.py`, `noqe_v2_report.py` | NOQE v2: NOCI-RSPT proxies in the FCI space (`--stage pool/select`), projected LUCJ correlators (`fit`), exact NOQE (`eval`, states in host memory for 12 GB cards), ceilings with optimized final rotations (`opt --opt-f`, `--resume`); launchers `rl_runs/noqe_v2_*.sh` |
| `pretrain/followups/noqe_noise.py` | sampling noise on the NOQE matrices (`noqe_v2.py --stage mats`), compared with time-evolution Krylov |
| `pretrain/followups/noqe_small.py` | 12-orbital versions of molecules (core folding, CCSD, FCI) in the layout `noqe_v2.py` reads with `NOQE_V2_SPACE=_a12` |
| `pretrain/rl/ranker_pilot.py` | learned ranker for GRPO groups (gradient head on the policy's pair state) vs true-gradient and HF-weight rankers; pre-screen and line-search tests |
| `pretrain/rl/queue_eval.py` | evaluate a task pickle through a queue (`--kind tn`, `--only-names`, `--skip-keys`) |
| `pretrain/rl/report_tables.py` | prints every table of `docs/rl_larger_molecules.md` |
| `pretrain/rl/hamiltonian.py`, `generate_compressed_targets.py` | active-space Hamiltonians (CPU, seconds); optimize=True labels (`--maxiter`, default 500) |
| `pretrain/rl/ccsd_t_refs.py`, `reaction_energies.py` | CCSD(T) references (cached JSON); reaction energies and barriers |
| `pretrain/followups/` | scripts of the 5 Oct follow-ups: `task1_sqd_lin.py` (QSCI harness, Lin protocol), `task2_*` (NOMAD/SPSA), `task3_*`, `task5_*`, `task6_*`, `task7_*`, `sampler_*` |
| `expanse/` | `expanse.py` (TOTP + ControlMaster helper: `run`/`put`/`get`), `sync.sh` (+ `sync_extra.txt`), slurm scripts |
| `slides/deck_v5.md` | Marp deck (+ `.html`/`.pdf`); figures from `slides/make_v5_figs.py` |

**Evaluation sets.**
* `pretrain/rl/small_val.txt` (9, norb 15–16), `large_val.txt` (22, norb 17–18), `gauge_study/names_norb19.txt` (12).
* `pretrain/rl/n29_val20.txt`, and `n29_test24.txt` (untouched; C3H5NO2 and C5H5N are in no RL set).
* Note: the norb-17 C2HNO reactant appears 4 times, and so does the norb-19 C2H3NO reactant.

**Candidate tags.**
* `label`, `labconv` (converged label);
* `pre1`/`pre4` (pretrained, 1 or 4 recycles);
* `rl1s`/`rl4s` (small-set RL), `rl4L` (`grpo_large_rl4` step 25), `rl4Lf` (step 50);
* `rl4n29`/`rl4n29f` (`grpo_n29_tn` best/last);
* `cdf_lin` (Lin's unregularized compressed DF).

**Results.**
* JSON in `pretrain/opt_true/results/` (`energy_*.json`, `followups/<task>/`); RL logs in `rl_runs/*/log.jsonl`
  and `rl_runs/followups/`.
* Gitignored: checkpoints (`*.pt`), labels (`rhf_targets_compressed*`), Hamiltonians, queues (`rl_queue/`), MPS
  scratch, sample `.npz` files and task pickles.

## 3. Compute rules (from Fang; keep)

* **scai2** (local, 8× TITAN Xp 12 GB, 48 cores): free to use, except **never GPUs 0/1**. GPU 0 runs Fang's
  `jevplan` server.
* **scai1** (8× V100 16 GB, 80 cores): free, but skip busy GPUs. It is often saturated by other users; check the load
  first.
* **scai3–scai7**: at most **2 GPUs per machine for user fts, counting all of Fang's jobs**.
  * scai4 and scai6 are usually already at 2 (his gpu4pyscf jobs), so they are off-limits.
  * scai7 H200s are shared with other users' 70–130 GB jobs: cap memory (`--max-mem-gb`).
  * scai3 ssh hung on 5 Oct; it was reachable again on 28 Oct.
* **CPU-heavy work** only on scai1/scai2, or on Expanse.
* **Expanse** (account cla361, shared):
  * keep jobs economical (the 5 Oct follow-ups used 378 core-hours);
  * use `expanse/expanse.py`;
  * never print or copy the TOTP seed;
  * never touch the remote `fermi_arc/` directory, the conda env `negf`, or the original batch_screen project.
* **Processes.** Never kill processes you did not start. As of 18 Dec (09:15) nothing from this project runs on
  scai1, scai2, scai3 or scai7.
* **Marp.** The system node is v6 and cannot run the installed marp-cli 4.5, which needs Node ≥ 22.12. PDF export also
  needs a Chrome (set `CHROME_PATH`). Download both into a scratch directory; they are not installed.

## 4. Pitfalls already hit

* **Lazy imports.** TN workers import the engine on their first task. Swapping `tn_energy.py` mid-run silently mixes
  engine versions. Pin `--tn-impl` for any result set.
* **Heartbeats.** They come from a child process (block2 holds the GIL; a heartbeat thread starved). TN collectors use
  `stale_s=1800`. Old orphan results in `rl_queue/*/done` are harmless.
* **Backgrounding.** `cmd | tail && nohup x &` backgrounds the whole `&&` list; this once submitted an evaluation twice.
  A wait loop that runs `pgrep -f "<pattern>"` on its own command line matches itself and never exits.
* **Env placement.** In `VAR=x cd dir && cmd`, VAR applies to `cd` only. On 12 Dec this started two workers without
  `CUDA_VISIBLE_DEVICES`, on another user's GPU 0. Workers now refuse to start unless it names exactly one GPU.
* **Restarting jobs over ssh.** A `pgrep -f` pattern inside `ssh host "...; relaunch ..."` matches that remote shell
  (the relaunch text contains the pattern) and kills the session. Put kill-and-relaunch steps in a script file
  (`rl_runs/restart_*.sh`).
* **`LUCJGradGPU.sigma` needs symmetric CI matrices.** Rounding leaves an antisymmetric part that it maps
  non-Hermitianly; over ~40 Lanczos steps this produced eigenvalues 10 Ha below FCI. Symmetrize every vector
  (`FCIGPU.symmetrize`).
* **Gradient checks need complex128.** Complex64 energies carry ~1e-7 Ha of rounding, so finite differences with step
  1e-4 are pure noise; complex64 gradients themselves agree with complex128 to ~1e-3.
* **Duplicated launches.** Twice a detached launch ran twice, the copy starting when the launching command's `sleep`
  ended (a NOQE solve; a training driver after a failed edit in the same tool batch). Launch in a call of its own
  and check `ps` afterwards; `noqe_ft.py` refuses to start on a run directory that already has a log.
* **scai3 GPUs 4/5 are contested.** Another user's script launches vLLM jobs on whichever scai3 GPU looks free; two
  of our norb-17 jobs collided with it on 14 Dec. Prefer scai7 or check for it first.
* **GPU memory.** An exact norb-18 worker next to TN workers on a 40 GB A100 ran out of memory. Size workers by the
  nvidia-smi footprint, which is 2–3× torch's allocated memory.
* **Absolute values.** MPS χ256 (v1, zip margin 1.5) is 0.4–1.5 points below converged at n29. Comparisons between
  candidates were stable to < 0.1 point.
* **Claims.** Checkpoints picked on the reported set inflate gains by ~1.5 points. Run ≥ 3 seeds, and report a fixed
  step, a late-training mean, or a separate test set.
* **Session limit.** Six long parallel agents hit the account's session limit after ~3 h on 5 Oct. Their detached jobs
  kept running. Keep agents lean and write state to disk so they can be resumed.

## 5. Next steps (ranked; details in `docs/followups_2026-10.md` §3)

1. **Decide the target metric** (variational energy or QSCI). That choice fixes the RL reward.
2. **Count distinct sampled strings at n29** for `label`, `cdf_lin` and `rl4n29f` (`tn_sampler`, χ512, ≤ 20 s per 10⁶
   samples). At norb 15–17 this count predicted the QSCI ranking.
3. **Prototype a QSCI-aware reward at norb 15–17**: the energy plus a coverage term, or QSCI at 10⁵ samples
   (~10 s GPU + 20–50 s on 4 CPU threads per reward).
4. **Build and benchmark the GPU SQD solver (SBD).** It gates norb-29 QSCI and a QSCI reward beyond norb 17.
5. **Bring `docs/rl_larger_molecules.md` in line with the seed-averaged numbers** above (not done yet; HANDOFF and
   deck_v5 already use them).
6. **NERSC-relevant measurements on an A100** (scai3 is reachable again):
   * the anchor at 29 and 44 orbitals;
   * χ64 vs χ128 group ranking at 33–44 orbitals.
7. **Separate batch size from reward precision at n29**: a v1 χ64 run with 6 molecules per step, ~2 h on one Expanse
   node.
8. **Best-of-k labels at norb 19**, which settles the fragile norb-19 margin.
9. **Heavy-hex variant of the policy → IBM QPU runs**, following Lin et al.'s hardware protocol.

The table of 5 Oct tasks (all done, except SBD) is in `docs/followups_2026-10.md` §2; each task has a report in
`docs/followups/`.

## 6. Tree state (28 Oct)

* Everything above is committed and pushed: deck_v5 in `9203fa1`, and this handoff in the commit right after it.
* Untracked: `../orbital_ordering/t1x_formula_split.json` at the repository root (created 28 Oct, not by this
  project's sessions; left alone). Also `../NN_LUCJ_full_outline/` and `../Transition-State-Generation-Flow/`, which are
  other projects.
* 29 Oct: the `ucj_init` work (§7) is committed and pushed (43cccf3, 02201a3 and the final commit after them).

## 7. Avijit's UCJ optimizer and the network as a start (29 Oct)

Brandon passed on Avijit's UCJ optimizer (`avijit_simulator/`, unmodified, commit 92b76eb; `UCJ_context.md` is the
agent brief that came with it). The question: can our network's output make it converge on our TS data, compared with
random/naive starts and with Lin et al.'s (Wan-Hsuan's) optimize=False/True starts? Full report:
`docs/ucj_init/report.md`, generated from `report_template.md` by `python -m ucj_init.fill_report`, which also prints
the statistics the report's Answer section quotes. Status file: `ucj_init/PLAN.md`.

**Results.**
* **His objective has no minimum.** It is the second-order BCH energy. For fixed orbitals it is exactly
  E_HF + gᵀM(U)g, with no linear term. Its only stationary value is therefore E_HF, and M is indefinite whenever
  correlation is possible.
  * Confirmed on all 7 of his test systems, and on TS molecules from 5 starts.
  * No start converges; a better start runs away faster.
  * Complex U and a bounded CISD-space Rayleigh quotient ("RQ2") do not fix it.
* **His ansatz (real U, 1 layer, spin-free) is too small.** It holds 52–71 % of the H4 FCI correlation and 51 % of
  C2's. Projected network or label starts land above HF.
* **The fix is the exact energy.** As a drop-in `_LocalModel` (`exact_model.py`), his own driver converges on H4 and LiH.
* **On our TS set.** Engine: `lucj_grad_gpu.py`, the exact LUCJ energy plus adjoint gradient on GPU, up to norb 18.
  Per evaluation on an H200: 1.7 s at norb 16, 4.1 s at 17, 11.7 s at 18. Driver: `opt_exact.py` (L-BFGS, his
  trust-region Newton logic, Jastrow-only). 15 molecules, norb 15–18:
  * **vs Lin and random starts.** `rl4n29f` starts at 64–78 % of the CCSD correlation and reaches 80 % in a median
    9 evaluations. Medians for the others: Lin truncated 84, compressed DF 82, random 90. The network is ahead of
    every Lin and random run at 100 evaluations, and ends above truncated on 14 of 15 (1 tie).
  * **vs our optimize=True label.** At norb 15–16 the label erases the head start in ~2 evaluations. At norb 17–18
    the network stays ahead on all 6 molecules (0.3–4.8 points at 100 evaluations). Final values: network ahead on
    12 of 15.
  * **Trust-region Newton.** Truncated and random starts need a median 87 and 103 evaluations to reach 70 % (2–3×
    L-BFGS); the network needs ≤ 5.
  * **RL vs pretrained (`pre4`).** RL improves the start (65–70 % vs 28–65 %); the final values agree within 0.25
    points on all 9 molecules.
  * **The zero start** (U = I, Z = 0) is a stationary point and never moves.

**Code map** (`ucj_init/`):
* `common.py`: loads his module, `ao2mo` shim, `active_mf`, the ffsim mapping of his ansatz;
* `bch2_reproduce.py`, `bch2_ts.py`;
* `exact_model.py` + `avijit_exact.py`;
* `ansatz_capacity.py`, `projection_loss.py`;
* `lucj_grad_gpu.py`, with `test_lucj_grad.py` and `check_ts_grad.py`;
* `opt_exact.py`; `worker.sh` and `chain_worker.sh` (the lock-based queue);
* `report_exact.py`, `report_small.py`, `make_figs.py`, `fill_report.py`;
* `fix_c2_fci.py`.

Results are in `pretrain/opt_true/results/ucj_init/`. Logs are in `rl_runs/ucj_init/`, with every evaluation of every
run in `exact_opt/*.jsonl`. The norb-18 starts are in `runs_ot/energy_tasks/ucj_init_n18.pkl`, which is gitignored;
every run's `.npz` also stores its start vector as `x0`.

**Pitfalls.**
* **Loading his module.** `avijit_simulator/__init__.py` imports a nonexistent `pyscf.ucj`, so load `UCJ_optimizer.py`
  by file (`common.load_avijit`). His `RUCJ` calls `ao2mo.kernel(mol, ...)`, which fails on a fake molecule;
  `common._Ao2moShim` covers it.
* **C2 reference energy.** PySCF FCI with nroots=1 lands on an excited state of C2 (STO-3G, 1.25 Å). The symptoms
  were CCSD below "FCI" and capacities above 100 %. Solve several roots and take the minimum (`common.ref_energies`).
* **Remote launches.** `ssh host "cd dir && nohup cmd &"` hangs; use
  `setsid nohup cmd < /dev/null > log 2>&1 & disown`.
* **pkill.** `pkill -f <pattern>` run through ssh/bash matches its own command line and kills the calling shell.
  Kill by PID.
* **Gradient precision.** complex64, ~1e-6 relative. No run gets below |grad| ~1e-3, so "final" means the best value
  within the budget.
* **Possible next steps:**
  * trust-region runs at norb 17–18;
  * more random seeds;
  * also optimizing the final orbital rotation;
  * gradients beyond norb 18, via MPS.

---
marp: true
theme: poster
size: poster
paginate: false
---

<div class="header">
<div>
<div class="title">Learning LUCJ circuits for chemical reactions</div>
<div class="subtitle">Circuit parameters and qubit layout from classical amplitudes, and what the start should be trained for</div>
</div>
<div class="authors"><b>Fang Sun</b>¹ · <b>Brandon [surname]</b>² · <b>[PI name]</b>¹<br>¹[affiliation] · ²[affiliation]<br>[email]</div>
</div>

<div class="row1">

<div class="card">

<h2><span class="num">1</span>Why, and the approach</h2>

<h3>Transition states need more than CCSD</h3>

<table>
<tr><th>error vs FCI (mHa), 15–16 orbitals</th><th>CCSD</th><th>CCSD(T)</th></tr>
<tr><td>4 transition states</td><td class="hi">11.6</td><td>2.7</td></tr>
<tr><td>5 reactants / products</td><td>4.9</td><td>1.3</td></tr>
</table>

On transition states CCSD is off by 5–9 kcal/mol, 2.4× its error on stable species: this is where a quantum computer has to help.

<h3>LUCJ: two choices per molecule</h3>

The local unitary cluster Jastrow (LUCJ) ansatz is the standard state preparation for quantum-centric chemistry (SQD/QSCI, Krylov QSD). Each layer is an orbital rotation and a Jastrow (density–density) gate set restricted to **wired qubit pairs**. Two choices are normally made from scratch for every molecule:

1. **circuit parameters** (orbital rotations, Jastrow matrices): a fit to CCSD t₂ or a variational optimization;
2. **qubit layout**: which orbital mode sits on which qubit (8! = 40,320 options at 8 orbitals).

<h3>Approach: learn both from CCSD amplitudes</h3>

<div class="flow">
<div class="box"><b>CCSD</b><br>t₁, t₂</div><div class="arrow">→</div>
<div class="box net"><b>network</b><br>0.2 s / molecule</div><div class="arrow">→</div>
<div class="box"><b>LUCJ parameters</b><br>15–44 orbitals</div>
</div>
<div class="flow">
<div class="box"><b>Jastrow modes</b><br>of t₂</div><div class="arrow">→</div>
<div class="box net"><b>scorer</b><br>0 LUCJ calls</div><div class="arrow">→</div>
<div class="box"><b>qubit layout</b><br>heavy-hex, square</div>
</div>
<div class="flow-out">→ initial state for Krylov QSD or QSCI on hardware</div>

* **Data.** Transition1x reaction paths (reactants, TS, products). Parameters: 30,205 molecules, STO-3G, 15–44 active orbitals (30–88 qubits). Layouts: 157,968 geometries × 400 layouts × 2 chips (8 orbitals).
* **Parameters.** Pretrained on the compressed double-factorization objective in a geometry-defined chemistry frame, then fine-tuned by RL (GRPO) on the LUCJ energy: exact on GPU (≤ 19 orbitals), MPS beyond.
* **Layout.** Transformer over Jastrow-mode tokens; a layout enters only through its hardware mask; listwise ranking loss.

</div>

<div class="card">

<h2><span class="num">2</span>Parameters: one network call beats per-molecule fits</h2>

<img src="figs/fig_v5_sizes.png" style="width:92%">
<div class="cap">Variational energy of 2-layer LUCJ, % of CCSD correlation. Orange: per-molecule optimized parameters (ffsim compressed DF, optimize=True). Blue: our network after RL. Last two groups never seen in training.</div>

<div class="stats">
<div class="stat"><div class="v">+5.7</div><div class="l">points vs per-molecule fits, 17–18 orbitals (± 0.7, 3 RL seeds)</div></div>
<div class="stat"><div class="v">24 / 24</div><div class="l">unseen molecules better at 58 qubits (60.4 → 66.5 %)</div></div>
<div class="stat"><div class="v">0.2 s</div><div class="l">per molecule, one forward pass</div></div>
</div>

<img src="figs/fig_brandon_convergence.png" style="width:94%">
<div class="cap">As a start for exact LUCJ optimization (C₂H₄O transition state, 16 orbitals): best % of CCSD correlation reached vs gradient evaluations.</div>

<div class="stats">
<div class="stat"><div class="v">9</div><div class="l">gradient evaluations to 80 % of CCSD from the network (median, 15 molecules)</div></div>
<div class="stat"><div class="v">82–84</div><div class="l">from Lin et al.'s starts (compressed DF, truncated t₂)</div></div>
<div class="stat"><div class="v">44</div><div class="l">orbitals reached by our MPS energy engine (88 qubits)</div></div>
</div>

</div>

<div class="card">

<h2><span class="num">3</span>Layout: zero LUCJ calls match the best of 400</h2>

<img src="figs/slide_fig1_topologies.png">
<div class="cap">Heavy-hex wires opposite-spin pairs on only 2 of 8 sites, so the layout moves the LUCJ energy by up to 85 points of CCSD correlation.</div>

<img src="figs/fig_pareto.png">
<div class="cap">9 held-out reactions (2,500 geometries): quality of the chosen layout vs LUCJ evaluations spent choosing it; mean over 4 equivalent MO bases, 95 % CI over reactions.</div>

* **Layouts permute Jastrow modes of t₂, not molecular orbitals.** MO-based heuristics act as random; one fixed mode rule alone lifts heavy-hex from 26 to 50 %.
* **Labels carry optimizer noise** (11 points median on heavy-hex), so every pick is rescored in 4 equivalent bases.
* **Heavy-hex:** the scorer with **0 calls** reaches **48.9 %**, equal to the best of 400 evaluated layouts (48.2 %) and +9.2 over the best heuristic (23 calls). Its top 5 checked with LUCJ (**5 calls**): **51.9 %**, +3.7 over the best of 400.
* **Square** leaves ~2 points of headroom (the scorer ties). Next: 12–16 orbitals, where molecule-specific routing matters.

</div>

</div>

<div class="row2">

<div class="card">

<h2><span class="num">4</span>What should the start be trained for? QSCI vs Krylov QSD</h2>

<img src="figs/fig_qsd_poster.png">
<div class="cap">9 molecules with FCI (15–16 orbitals). Left: QSCI with Lin et al.'s noiseless protocol (10⁵ samples, 5 seeds), medians of each start; dashed line: the exact ground state as the start. Middle: noiseless Krylov QSD (Lanczos), median error over the 6 molecules where every start finished. Right: overlap of each start with the FCI ground state (small symbols: molecules, large: medians).</div>

</div>

<div class="card">

<h2>What a good start is for</h2>

* **QSCI** samples configurations; it rewards spreading weight off the HF determinant, not a low energy. Lin et al.'s compressed-DF start is 1.1 Ha above FCI, yet it is the best approximate start and beats even the exact ground state on 5 of 9 molecules.
* **Krylov QSD** converges according to the overlap with the ground state. Our network starts have the highest overlap (0.94; HF 0.84, Lin 0.34) and reach the CCSD error in **3** Krylov dimensions (HF 5, Lin 9.5).
* **Which signal to train on:** the HF amplitude ⟨HF|ψ⟩ (a bond-1 MPS contraction) tracks the overlap (Spearman 0.68–0.80); the start's energy tracks it better (0.99).

<div class="take"><b>Take-away.</b> A learned model replaces per-molecule optimization of both the circuit and its qubit layout. Train the start for the algorithm it feeds: for Krylov QSD that is the ground-state overlap, which our energy-trained network already leads on.</div>

</div>

</div>

<div class="footer">
<div><b>References.</b> Transition1x: Schreiner et al., Sci. Data 9, 779 (2022). LUCJ: Motta et al., Chem. Sci. 14, 11213 (2023). LUCJ + SQD protocol and compressed-DF starts: Lin et al., arXiv:2511.22476. Software: ffsim, PySCF, block2, Qiskit addon SQD.</div>
<div style="text-align:right"><b>Compute.</b> NERSC, SDSC Expanse, in-house GPU cluster.</div>
</div>

---
marp: true
theme: lucj-poster
size: portrait
paginate: false
title: Learning LUCJ circuits for quantum chemistry
author: Fang Sun
---

<div class="masthead">
<h1>Learning LUCJ circuits for quantum chemistry</h1>
<div class="subline">
<p class="subtitle">AI sets up the circuit; the quantum algorithm supplies the accuracy</p>
<p class="byline"><b>Fang Sun</b> · Advisors: Yizhou Sun, Jason Cong</p>
</div>
</div>

<div class="pipeline">
<h2>How the pieces fit together</h2>
<p class="lead">Reaction barriers are set by <b>transition states</b>, where bonds are partly broken and CCSD is least accurate (mean error 11.6 vs 4.9 mHa for reactants and products in our exact benchmark). All our geometries lie on Transition1x reaction paths, including their transition states. Quantum algorithms converge in fewer steps from a better starting state. Neural networks design the LUCJ circuit that prepares it, making <b>① a discrete layout choice</b> and <b>② continuous gate angles</b>; <b>③ a quantum algorithm</b> then refines the state.</p>
<figure>
<img src="figs/pipeline.svg" alt="Workflow from left to right. Classical coupled-cluster amplitudes give eight Jastrow modes. Step one assigns modes to qubit sites, a discrete choice. Step two sets continuous orbital rotations U and pair phases J. The LUCJ circuit has fixed gate types with continuous angles and prepares the starting state. Step three, a Krylov quantum algorithm, refines it, crossing the CCSD line sooner from the learned start than from Hartree–Fock.">
<figcaption>Gate types and positions are fixed; only the angles are continuous. <i>U</i> rotates the orbitals; <i>J</i> adds a phase when both orbitals of a pair are occupied, on pairs the layout allows (blue: same spin; orange: opposite spin at bridges). The two networks were tested separately.</figcaption>
</figure>
</div>

<div class="main">
<div class="column">
<div class="band-title">
<h2>1. Learning heavy-hex layouts</h2>
<p class="headline"><span class="x">31×</span> faster than the best heuristic, 9.2 points higher</p>
<p class="headline"><span class="x">89×</span> faster than the 400-layout library, 3.7 points higher</p>
</div>
<figure class="support">
<img src="figs/heavy_hex_lattice.svg" alt="Two 12-qubit heavy-hex rings. The alpha chain runs along their tops and the beta chain along their bottoms; the chains meet only through orange bridge qubits at sites zero and four. On the right, the same qubits are drawn as a straight ladder.">
<figcaption><b>Why the layout matters.</b> Heavy-hex rings have 12 qubits; the α and β chains meet only at bridges 0 and 4, so the layout decides which Jastrow modes get opposite-spin terms.</figcaption>
</figure>
<figure class="result">
<img src="figs/layout_heavy_hex.svg" alt="Cost-quality plot. The unlearned baselines form an orange staircase frontier up to 400 evaluations; every learned point, at zero and two to five evaluations, lies in the blue region above it.">
<figcaption><b>Cost vs quality.</b> Times per geometry: one mode-transformer pass ranks all 8! layouts in 0.14 s on a GPU, faster than one LUCJ evaluation (0.22 s on a CPU core). Orange: the baselines' Pareto frontier. Five checks beat the library by 3.7 points (95% CI 2.2–4.1).</figcaption>
</figure>
</div>

<div class="column">
<div class="band-title">
<h2>2. Learning the circuit parameters</h2>
<p class="headline"><b>24/24 lower energies:</b> 60.4% → 66.5% on 58 qubits</p>
<p class="headline"><span class="x">9×</span> faster convergence on a transition state</p>
</div>
<figure class="method">
<h3>SlotNet: a learned optimizer for <i>U</i> and <i>J</i></h3>
<img src="figs/slotnet.svg" alt="Orbital-pair features feed a four-layer attention network that updates the rotation before variable projection refits the pair phases. The updated state feeds back to the model.">
<figcaption>Fit the doubles amplitudes, then fine-tune on energy (GRPO).</figcaption>
</figure>
<figure class="result">
<img src="figs/parameter_sizes.svg" alt="Circuit energy improvements across active spaces of 15 to 29 orbitals, with the largest-system comparison highlighted.">
<figcaption><b>Energy by size.</b> Matched baselines; exact statevectors through 19 orbitals, matrix product state (χ = 256) at 29. <b>Faster convergence:</b> from the network's start, exact energy optimization reaches 80% in a median of 9 evaluations; Lin's starts need 82–84.</figcaption>
</figure>
</div>
</div>

<div class="downstream">
<div class="title-row">
<h2>3. Where AI stops and the quantum computer takes over</h2>
<p class="headline"><span class="x">1.7×</span> fewer Krylov vectors to beat CCSD</p>
</div>
<figure>
<img src="figs/qsd_triptych.svg" alt="Panel a: median error falls from 236 mHa for Hartree–Fock to 77 for the learned start, then to 5.3 and 1.3 after three and five Krylov vectors, passing the CCSD and chemical-accuracy lines. Panel b: median Krylov error relative to CCSD across dimensions one to twelve. Panel c: starting-state error versus error after QSCI.">
<figcaption>Nine geometries from four reactions, four of them transition states (15–16 orbitals), with exact references; Krylov is simulated exactly. Dots are geometries; bars in <b>a</b> are medians, large marks in <b>c</b> are means.</figcaption>
</figure>
<div class="observations">
<p><b>Division of labor:</b> the network's start is 3× closer to exact than Hartree–Fock (77 vs 236 mHa) but far from CCSD. From it, Krylov beats CCSD with <b>3 vectors vs 5</b> and reaches chemical accuracy with <b>5 vs 7</b>.</p>
<p><b>QSCI is different:</b> it keeps only the sampled configurations, so a higher-energy start can still work. Lin's compressed start gives 8.00 mHa vs 7.21 mHa sampling the exact state.</p>
</div>
</div>

<div class="footer">
<p><b>Scope.</b> Separate classical simulations. Recovery: 0% is Hartree–Fock, 100% is CCSD. Layouts: 2,500 reaction-path geometries from nine held-out reactions. Layout times are medians over 10 of them: the scorer on one TITAN Xp GPU, each LUCJ evaluation on one CPU core with our compiled fit (stock ffsim: 1.2 s), distinct orderings only. QSCI: 100,000 samples, five seeds. FCI: full configuration interaction; LUCJ: local unitary cluster Jastrow; CCSD: coupled cluster with singles and doubles.</p>
<p><b>References.</b> Schreiner et al., <i>Sci. Data</i> 9, 779 (2022). Motta et al., <i>Chem. Sci.</i> 14, 11213 (2023). Lin et al., arXiv:2511.22476.</p>
</div>

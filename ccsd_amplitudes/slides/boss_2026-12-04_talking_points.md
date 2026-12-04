# 4 Dec 汇报讲稿（配 `boss_2026-12-04.md`）

总长约 8 分钟，每页 2 分钟，留时间提问。每段第一句是可以直接照着说的英文。

## 开场（20 秒）

> "Two projects with one theme: replace per-molecule optimization of LUCJ circuits by a learned model. One model picks where the orbitals go on the chip, the other picks the circuit parameters. At the end, a first test of Brandon's point from yesterday about what a good start is actually for."

## 第 1 页 · qubit 布局（orbital ordering）

> "On heavy-hex only wired qubit pairs can interact, so the layout decides which LUCJ interactions survive."

- 背景一句话：8 个轨道有 8! = 40,320 种放法。Brandon 的数据集是 15.8 万个几何构型，每个试了 400 种放法、2 种芯片，每种都算了 LUCJ 能量。
- **怎么读这张图**（最重要）：横轴是为了挑放法花了几次 LUCJ 计算，纵轴是挑出来的放法有多好（CCSD 相关能的百分比）。红色是所有基线：想要更好就得多算，最好的启发式要算 23 次（39.6 %），400 种全试一遍得 48.2 %。蓝线是我们：0 次就 48.9 %，验证前 5 名（5 次）得 51.9 %。没有任何方法比它又便宜又好，这就是 "Pareto front" 的意思。
- 为什么以前的启发式没用：被放置的不是分子轨道，而是 ffsim 从 t2 分解出来的 Jastrow 模式；基于分子轨道的启发式量错了东西，等于随机。
- 主动说限制：square 芯片几乎没有提升空间（默认排列已 74.4 %，最好 76.4 %）；只有 8 个轨道。而且一个固定的模式规则就能从 26 % 到 50 %，网络针对每个分子的额外收益约 2 个点。要真正体现网络的价值需要 12–16 个轨道的数据。

## 第 2 页 · 线路参数（ML-LUCJ）

> "One forward pass, 0.2 seconds, gives LUCJ parameters that beat per-molecule optimized ones at every size we tested, up to 58 qubits."

- 图的读法：橙色是逐分子优化的参数（ffsim 的 compressed DF），蓝色是网络 + RL。后两组分子训练时没见过。
- 数字：norb 17–18 上 +5.7 ± 0.7 个点（3 个 RL 种子）；58 qubits 上 24 个没见过的分子全部更好（60.4 % → 66.5 %）。
- 当优化起点：到 80 % CCSD 相关能，从网络出发 9 次梯度评估，从 Lin et al. 的起点出发要 82–84 次。注意：我们自己的 label 也是 8 次，所以 "10 倍" 是相对 Lin 说的。

## 第 3 页 · 好的初始态到底有什么用（Brandon 3 Dec 的观点）

> "QSCI does not need a physically good start; Krylov QSD does. Our data now show both."

- 实验是昨晚做的：9 个有 FCI 的分子（15–16 轨道），每个分子 6 种 LUCJ 初始态 + HF。
- **左图 · QSCI**：Lin 的 compressed DF 态能量比 FCI 高 1.1 Ha（物理上很差），却是 QSCI 最好的近似初始态。我们还直接用精确基态做了 QSCI：平均 7.2 mHa，但 9 个分子里有 5 个被 Lin 的态超过（平均只差 0.8 mHa）；我们的网络态一次都没超过精确基态。这是"QSCI 不需要好的物理初始态"最直接的证据。QSCI 是采样，奖励的是把权重从 HF 散开（采到更多不同的组态），不是能量低。
- **中图 · Krylov QSD**（无噪声 Lanczos）：网络起点 3 个 Krylov 维数就达到 CCSD 精度，label 4 个，HF 5 个，Lin 的态 9.5 个。到化学精度（1.6 mHa）：网络 5，label 6，HF 8，Lin 超过 12。
- **右图 · fidelity**（和精确基态的重叠，9 个分子中位数）：网络 + RL 0.94，label 0.93，HF 0.84，Lin 的态 0.34。
- **Brandon 的 proxy**（HF 振幅 ⟨HF|ψ⟩，HF 是乘积态，bond dimension = 1）：和 fidelity 的秩相关 0.68–0.80；起点能量是 0.99。所以对 QSD 来说，我们一直在优化的能量本身就是对的训练信号，而且不需要精确参考。
- 一句话总结：> "Brandon is right that QSD, not QSCI, is where a good start pays off: three Krylov dimensions from our network versus five from Hartree–Fock. And the energy we already train on tracks the ground-state overlap almost perfectly."

## 最后一页 · 下一步

> "The plan is to train the start for the algorithm it feeds."

1. 以 Krylov QSD 为目标：能量 reward 已经和 fidelity 对齐（0.99）。下一步用 Brandon 的 QSD 代码（时间演化 Krylov + 采样噪声）测我们的初始态，并加 LUCJ 层数进一步提高 fidelity。
2. norb 17–29 上用 DMRG 检查"能量 ≈ fidelity"这个关系是否还成立。HF 振幅在硬件上是免费的（同一批采样里数 HF 出现的次数），可以当检查指标。
3. 布局：12–16 轨道数据；先修掉 11 个点的 label 噪声（U = U₀ exp κ 参数化）。
4. 周一 poster：两个项目合在一张。

## 可能被问到的问题

**"Orbital ordering 的提升是不是 label 噪声造成的？"**
不是。每个被选中的放法都在 4 个等价的分子轨道编号下重算取平均。"400 个里挑最好" 的基线在重算后掉了 5.7–6.4 个点（winner's curse），我们的打分模型几乎不掉（48.7 → 48.9 %）。

**"一个固定规则就有 50 %，还要网络干什么？"**
在 8 个轨道时确实如此，这个规则本身就是分析的成果（白送 +24 个点）。8 个轨道只有 2 个强模式，规则就够了；轨道多了以后强模式和连接方式的组合会爆炸，固定规则不够用，这正是下一步 12–16 轨道数据要验证的。

**"2 层 LUCJ 离 FCI 还有 31–53 mHa，比 CCSD 差很多，意义在哪？"**
LUCJ 不是最终答案，它是给硬件算法（QSD/QSCI）准备初始态的。所以第 3 页才重要：初始态要按下游算法来优化。

**"为什么 Lin 的态 QSCI 最好？"**
它的 HF 权重只有 0.32（精确基态是 0.82），10⁵ 次采样里采到约 1 万个不同组态，我们的态约 2 千个。子空间更大，对角化结果就更好。QSCI 误差和不同组态数的相关性是 −0.96。

**"Krylov QSD 是怎么模拟的？有噪声吗？"**
无噪声、理想化的 Krylov（Lanczos，幂次 Krylov 子空间），最多 12 维。fidelity 在全部 9 个有 FCI 的分子（15–16 轨道）上；Krylov 曲线用其中 6 个分子（另外 3 个在负载很高的 scai1 上还没跑完），5 种 LUCJ 初始态 + HF。硬件上用的是时间演化的 Krylov 加采样噪声，但"收敛取决于和基态的重叠"这一点是通用的（Kaniel–Paige 界）。

**"HF overlap 这个 proxy 能扩展到大分子吗？要不要用它当 reward？"**
目前不建议当 reward，三个原因。第一，它预测 fidelity 不如能量（0.68–0.80 对 0.99）。第二，它需要精确基态的 HF 振幅，15–16 轨道以上要靠 DMRG；能量不需要任何参考。第三，算 overlap 照样要先把整个 LUCJ 态建成 MPS，建态占每次能量计算 70–92 % 的时间，省掉 ⟨H⟩ 只快 1.1–1.4 倍。它的价值在硬件上：HF 的权重直接从采样里数出来，不需要额外测量。

**"Krylov 和 fidelity 的关系有多紧？"**
在 6 个分子上，Krylov 维数 2 和 4 时的误差和 1 − fidelity 的秩相关是 1.00 和 0.99，到 8 和 12 维降到 0.89 和 0.85（大家都收敛了，差别变小）。

**"这些和 IBM 的 SQD 文献矛盾吗？"**
不矛盾。Lin et al. 用的就是同一个 QSCI 协议，我们复现了他们的设置；我们的结论是：对 QSCI，能量更好的初始态不一定更好。

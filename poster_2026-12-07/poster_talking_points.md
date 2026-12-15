# `poster_2026-12-07/poster.pdf` 零量子背景超详细大白话讲稿与全术语词典

> **这份文档是怎么为你写的：**
> 默认你**没有任何量子物理、量子化学背景**（只熟悉 CS / 机器学习 / 线性代数 / 优化），但今天站在你对面听 Poster 的人**全是有量子背景的老师和同学**。
> 这份文档绝不跳步、绝不用一个术语去解释另一个术语。海报上出现的**每一个英文词、每一个数学符号（Notation）、每一张图里的每一根线/每一个点/每一种颜色、每一个加速比数字**，下面全部掰碎了用线性代数和 CS 大白话讲透。

---

# 第零部分：上台 1 分钟 Lightning Talk 逐句定稿（约 55 秒，留 5 秒余量不超时）

> **上台发音小贴士（别念错这 4 个词，气场立刻稳住）：**
> * `CCSD` / `LUCJ` / `QSCI` / `QSD`：**全部按英文字母逐个念**（*C-C-S-D*, *L-U-C-J*, *Q-S-C-I*, *Q-S-D*），不要拼读成单词。
> * `Krylov`：念作 **KREE-lov**（重音在最前面，“克里洛夫”）。
> * 斜杠 `/` 代表自然换气停顿半秒，**加粗词**稍微放慢重读。

### 标准 1 分钟英文逐字稿（143 词，正常语速 53–57 秒）

> **[0:00–0:10 开场与核心问题]**
> Hi everyone, I’m Fang Sun, advised by Yizhou Sun and Jason Cong. /
> My poster asks: in quantum chemistry, / **where should AI stop, and where should the quantum computer take over?**
>
> **[0:10–0:23 物理痛点：过渡态 + 收敛动机（绝口不提噪声）]**
> We target **reaction transition states**, / where bonds are half-broken and classical C-C-S-D struggles. /
> Quantum solvers converge in fewer steps from a better starting state, / prepared by an **L-U-C-J circuit**.
>
> **[0:23–0:47 两个 AI 核心战绩：离散排布 + 连续角度，全带加速比]**
> Rather than optimizing each molecule from scratch, / neural networks make both circuit-setup choices from classical data: /
> **First, discrete qubit layout** on heavy-hex: / our transformer is **31 to 89 times faster** / and beats a 400-layout search library. /
> **Second, continuous gate angles**: / our RL-tuned model lowers energy on **all 24 test molecules** at **58 simulated qubits**, / with **9 times faster** convergence.
>
> **[0:47–0:57 量子交棒 + 留悬念勾人来看海报]**
> Handing this start to **Krylov Q-S-D** beats C-C-S-D in **3 vectors instead of 5**— / whereas **Q-S-C-I** behaves completely differently. /
> Come by my poster to see why!

### 逐句中文意思对照（心里有画面，忘词也能接上）
1. 大家好，我是孙放，导师是孙怡舟和丛京生。我的海报讨论一个问题：在量子化学里，**AI 应该在哪停手，量子计算机应该在哪接管？**
2. 我们瞄准的是**化学反应过渡态**——那里化学键断了一半，经典 CCSD 算不准。而只要给一个更好的初始量子态（这里用 LUCJ 电路制备），量子求解器就能少走很多步更快收敛。
3. 我们不用对每个新分子从头优化，而是让神经网络从经典数据里直接包办电路的两个设置：**第一是重六角芯片上的离散比特排布**，我们的 Transformer 快了 **31 到 89 倍**，还打败了 400 排布搜索库；**第二是连续门角度**，经强化学习微调的模型在 **58 个模拟量子比特**的全部 **24 个测试分子**上能量更低，收敛快了 **9 倍**。
4. 最后把这个初态交给 **Krylov QSD**，打败 CCSD 所需的向量从 **5 个降到了 3 个**——但另一种主流算法 **QSCI** 却完全相反！欢迎来我的海报看为什么！

### 备用“极速 45 秒版”（万一主持人现场卡时间特别严，删掉两句细节即可）
> Hi everyone, I’m Fang Sun, advised by Yizhou Sun and Jason Cong.
> My poster asks **where AI should stop and the quantum computer should take over** in quantum chemistry—specifically on **reaction transition states**, where classical C-C-S-D struggles.
> To prepare a better starting state with an **L-U-C-J circuit**, our neural networks make both setup choices:
> **First**, choosing **discrete heavy-hex layouts** **31 to 89 times faster** while beating a 400-layout library.
> **Second**, predicting **continuous gate angles** that lower energy on **24 of 24** molecules at **58 simulated qubits**, converging **9 times faster**.
> Finally, **Krylov Q-S-D** beats C-C-S-D in **3 vectors instead of 5** from our start—while **Q-S-C-I** tells the opposite story. Come by my poster to see why!

---

# 第一部分：从零补齐底层物理与量子概念（不留任何一个盲区！）

在看海报之前，先把整张海报里反复出现的底层概念一次性彻底打通。你只要用**矩阵、特征值、PCA、采样**这四个 CS 概念就能全部理解！

---

## 1. 分子、化学反应路径与过渡态（Transition State）

* **`Geometry`（分子几何构型）**：
  * 就是一个分子里所有原子核在三维空间里的坐标列表 $(x_i, y_i, z_i)$。原子稍微挪动一点点，就是一个新的 `geometry`。
* **`Reaction path`（化学反应路径） & `Transition State (TS)`（过渡态） & `Reaction barrier`（反应能垒）**：
  * 把化学反应想象成**从山这边翻山到山那边**：
    * 山左边的谷底是 **`Reactant (R)`（反应物）**，原子连着旧的化学键，很稳定；
    * 山右边的谷底是 **`Product (P)`（产物）**，原子连成了新的化学键，也很稳定；
    * 翻山必经的**最高山脊垭口**就叫 **`Transition State (TS)`（过渡态）**——在这一瞬间，**旧的化学键断了一半、新的化学键刚连上一半**，电子最纠结、最难算！
  * **为什么要算准过渡态？** 山顶（过渡态）减去山谷（反应物）的能量高度差叫 **`Reaction barrier`（反应能垒）**。能垒哪怕算错一点点（比如错几毫哈特里），预测出来的化学反应速率就会差出几十倍！
  * **`Transition1x` 数据集**：Schreiner 等人（2022）发布的标准化学反应数据集。他们对 1 万多个有机化学反应，沿着翻山路径采出一帧一帧的分子构型（包含反应物、爬坡中间帧、山顶过渡态、产物）。我们整张海报的数据全来自这里。

---

## 2. 算分子能量到底在算什么？—— 哈密顿量 $H$、基态、FCI、mHa

* **`Hamiltonian` $H$（哈密顿量）与 `Ground state`（基态）**：
  * 固定住分子的原子坐标后，电子的动能、原子核对电子的引力、电子与电子之间的排斥力，在量子力学里可以严丝合缝地写成一个**巨型实对称（或复共轭对称/厄米）矩阵 $H$**！
  * 如果系统用了 $M$ 个量子比特，这个矩阵 $H$ 的尺寸就是 **$2^M \times 2^M$**（比如 58 个量子比特，$2^{58} \approx 2.88 \times 10^{17}$ 维！）。
  * 大自然里，分子里的电子默认待在能量最低的稳定状态，叫 **`Ground state`（基态）**。
  * **划重点（CS 翻译）**：**整个量子化学求分子基态能量，数学上 100% 等价于：求巨型矩阵 $H$ 的最小特征值 $E_0$（基态能量）和它对应的特征向量 $|\Psi_{\mathrm{exact}}\rangle$（基态波函数）！**
* **`FCI`（Full Configuration Interaction，全组态相互作用）**：
  * 就是不耍任何近似花招，在选定的轨道空间里，老老实实把巨型矩阵 $H$ 的**绝对精确最小特征值**硬算出来！
  * 它是检验一切近似方法准不准的 **Ground Truth（标准答案 / 满分考卷）**。但因为维度指数爆炸，普通电脑只能算十几个轨道的小分子（比如我们海报第 3 部分的 15–16 轨道分子）。
* **`Ha`（Hartree，哈特里）与 `mHa`（millihartree，毫哈特里）与 `Chemical accuracy`（化学精度 `1.6 mHa`）**：
  * `Ha` 是量子化学的标准能量单位，$1\text{ Ha} = 1000\text{ mHa}$。
  * 化学家做实验关心一个硬指标：误差小于 $1\text{ kcal/mol}$ 时，算出来的化学反应速率才跟真实试管实验一致。换算成毫哈特里，$1\text{ kcal/mol} \approx \mathbf{1.6\text{ mHa}}$——这根及格线就叫 **`chemical accuracy`（化学精度）**！

---

## 3. 到底什么是 $\alpha$ spin、$\beta$ spin、轨道（Orbital）和量子比特（Qubit）？

*(刚才没给你讲透的地方，这里彻底补齐！这是看懂左栏芯片图的关键！)*

* **`Spatial orbital`（空间轨道，海报上常简称 orbital）**：
  * 电子在分子周围运动的空间区域（三维空间里的概率波函数），你可以直接把它想象成分子里的**一间间“双人宿舍”**。
  * **`Active spatial orbitals`（活性空间轨道）**：大分子最里层贴着原子核的宿舍永远住满不动，最外层能量太高的宿舍永远空着；真正参与化学反应断键成键的中间那批宿舍（海报左栏是 **8 间**，右栏是 **15 到 29 间**），就叫活性空间轨道。
* **什么是 `Spin`（电子自旋），什么是 `α spin` 和 `β spin`？**
  * 每个电子除了在空间里跑，天生还自带一种像“微型磁铁”一样的内部量子属性，叫**自旋（Spin）**。这根小磁针只有**两种可能的朝向**（没有第三种！）：
    * 朝上（$\uparrow$）的电子，化学家统一叫它 **`α spin`（阿尔法自旋电子）**；
    * 朝下（$\downarrow$）的电子，化学家统一叫它 **`β spin`（贝塔自旋电子）**。
  * **泡利不相容原理（Pauli exclusion principle）**：铁律——**同一间空间轨道（双人宿舍）里，最多只能住 2 个电子，而且必须一个是 `α spin`（住上铺），一个是 `β spin`（住下铺）！** 绝不允许两个 `α` 电子挤进同一间宿舍！
* **怎么把轨道变成 `Qubits`（量子比特）？（Jordan–Wigner 映射）**
  * 每间双人宿舍有“上铺（$\alpha$）”和“下铺（$\beta$）”两个铺位（每个铺位叫一个 **`spin-orbital` 自旋轨道**）。
  * **1 个铺位 = 1 个量子比特（Qubit）**：比特是 `1` 代表这个铺位住了电子，比特是 `0` 代表这个铺位空着！
  * 所以：**$N$ 个空间轨道 = $N$ 个 $\alpha$ 比特 + $N$ 个 $\beta$ 比特 = $2N$ 个量子比特！**
    * 海报左栏：8 个空间轨道 $\rightarrow$ 上面一排 8 个 `α spin` 比特（标号 `0..7`）+ 下面一排 8 个 `β spin` 比特（标号 `0..7`）= **16 个数据比特**！
    * 海报右栏：29 个空间轨道 $\rightarrow$ $29 \times 2 =$ **58 个量子比特**！
* **灵魂问题：为什么芯片上要把 $\alpha$ 排成一排、$\beta$ 排成另一排？为什么 `opposite-spin`（异自旋 $\alpha$-$\beta$）连接那么要命？！**
  1. **为什么分两排？** 在普通化学反应里，电子跳来跳去时**自旋方向不会翻转**（住上铺的 $\alpha$ 电子只会跳去别的房间的上铺，绝不会变成下铺的 $\beta$）。所以后面要讲的轨道旋转门 $U$ **只在 $\alpha$ 内部互相混合、$\beta$ 内部互相混合**。把 8 个 $\alpha$ 比特串成一条连续的链，旋转门就全都能在相邻比特上就地完成！
  2. **为什么异自旋（opposite-spin，即一个 $\alpha$ 和一个 $\beta$）相互作用最关键？**
     * 电子都带负电，靠得越近库仑排斥力越猛！
     * 两个**同自旋电子（same-spin，比如两个 $\alpha$）**受泡利不相容原理限制，天生不能进同一个房间，在空间上本来就离得远，排斥关联比较弱；
     * 而一个 **$\alpha$ 电子和一个 $\beta$ 电子（opposite-spin，异自旋）可以合法地住进同一间宿舍（同一个编号 $p$ 的上下铺），在三维空间里脸贴着脸**！它们之间的排斥和“你往左躲我就往右躲”的强关联，占了整个化学关联能的**绝对大头**！
     * 现在再看 IBM Heavy-Hex 芯片：8 间宿舍（`0..7`），只有 **`0` 号宿舍和 `4` 号宿舍**的上下铺之间连了橙色的桥，剩下 `1, 2, 3, 5, 6, 7` 号宿舍的上下铺之间在芯片上根本没连线！这就明白为什么**把哪两个模式放进 `0` 号和 `4` 号桥位，直接决定了电路的生死**！

---

## 4. 量子态符号 `|ψ⟩`、Hartree–Fock `|HF⟩`、CCSD 与恢复率指标

* **竖线尖括号 `|...⟩`（Dirac ket 记号）和内积 `⟨ϕ|ψ⟩`**：
  * 看到 `|ψ⟩` 别发怵，它就是线性代数里的一个**单位长度列向量 $\boldsymbol{\psi}$**（维度是 $2^M$）！
  * 一个通用的量子态是所有 $2^M$ 种 01 比特串的叠加（线性组合）：
    $$|\psi\rangle = \sum_{x \in \{0,1\}^M} c_x |x\rangle, \quad \sum_x |c_x|^2 = 1$$
    其中 $|x\rangle$（比如 `|11110000⟩`，叫一个 **configuration 电子组态** 或 **determinant 行列式**）就是 one-hot 标准基向量，$c_x$ 是它前面的复数权重（叫 **amplitude 振幅**）。如果去测量这个量子态，就会以 $|c_x|^2$ 的概率随机观测到 01 串 $x$。
  * `⟨ϕ|ψ⟩` 就是两个向量的**内积 $\boldsymbol{\phi}^\dagger \boldsymbol{\psi}$**。**保真度（Fidelity / Squared overlap）$|\langle \mathrm{FCI} | \psi_0 \rangle|^2$** 就是初态 $|\psi_0\rangle$ 和精确基态 $|\mathrm{FCI}\rangle$ 内积模长的平方（完全一样就是 `1.0`，完全正交垂直就是 `0.0`）。
* **`|HF⟩`（Hartree–Fock 态）**：
  * 最偷懒的经典起点：完全忽略电子之间瞬时的互相躲避，直接让电子填满能量最低的那几间宿舍，对应**仅仅单独一个 01 串**（比如前一半是 `1`、后一半是 `0`，没有任何叠加，制备它不需要任何双比特量子门）。因为忽略了电子互相躲避，它的能量偏高很多（在我们的 9 分子基准上比精确解高出 **236 mHa**）。
* **`CCSD`（Coupled Cluster with Singles and Doubles，单双激发耦合簇）与振幅 `t₁, t₂`**：
  * 经典电脑上最常用的量子化学近似算法（计算复杂度 $O(N^6)$，算得很快）。
  * 它在 `|HF⟩` 基础上打补丁：算出**1 个电子从满房跳去空房**的权重矩阵 **`t₁`**（Singles 单激发），以及**2 个电子结伴从满房跳去空房**的权重四维张量 **`t₂`**（Doubles 双激发）。
  * **它的软肋**：在稳定分子上误差只有 4.9 mHa；但在化学键断了一半的**过渡态（TS）**，好几个电子同时重组，CCSD 的单参考假设撑不住了，平均误差翻倍到 **11.6 mHa**！
* **海报核心纵轴指标 `CCSD recovery (%)`（CCSD 关联能恢复率）**：
  * 定义公式：
    $$\text{Recovery (\%)} = \frac{E_{\mathrm{HF}} - E(\psi_0)}{E_{\mathrm{HF}} - E_{\mathrm{CCSD}}} \times 100\%$$
  * **怎么用大白话秒懂**：物理上能量越低越好。我们拿 `HF` 当 **0 分线（0%）**，拿 `CCSD` 当 **100 分线（100%）**。一个浅层量子电路本身的能量 $E(\psi_0) = \langle \psi_0 | H | \psi_0 \rangle$ 如果拿到了 **66.5%**，意思就是这一个浅电路已经把 HF 到 CCSD 之间的能量坑填上了 **66.5%**。**数字越大 = 电路初态能量越低 = 离真实基态越近！**

---

## 5. 什么是 LUCJ 电路？什么是 $U$、$J$ 和 Jastrow Modes？为什么门固定但角度连续？

* **`LUCJ`（Local Unitary Cluster Jastrow）电路**：
  * IBM 团队（Motta et al., 2023）专为量子化学设计的**初始态制备电路**。它把傻瓜态 `|HF⟩` 加工成一个富含电子成对关联的量子叠加态 **`|ψ₀⟩`**。
* **一层 LUCJ 电路的三明治结构（对着顶部大图第 4 列看）**：
  1. **第一步 `U†`（进入新轨道基）**：`U` 是一个 $N\times N$ 的正交/幺正旋转矩阵（`U†` 读作 *U-dagger*，是逆旋转）。物理意思是把原来的 $N$ 个空间轨道线性组合成一套新的轨道基。在量子电路上，任意 $N\times N$ 的旋转矩阵都能像拆积木一样，精确拆成一排排只作用在**同一条链相邻两个比特上**的双比特旋转门（叫 Givens rotation 门）。
  2. **第二步 `J`（加电子对相位 / Jastrow 相互作用）**：`J` 是一个 $N\times N$ 的实对称矩阵。在这套新轨道基下，如果铺位 $p$ 和铺位 $q$ **同时都住着电子**（两个比特都是 `1`），电路就给这个组态乘上一个复数相位 $e^{i J_{pq}}$（硬件上就是一个双比特受控相位门 / `ZZ` 旋转门）。
     * **为什么叫 `Local`（LUCJ 的字母 L）？** 如果任意两个远隔千里的比特 $(p,q)$ 都要加 $J_{pq}$ 门，芯片上没连线，就得用成百上千个 SWAP 门倒腾位置，电路深得没法跑。**Local** 就是规定：**只允许在芯片物理连了线的比特对上加 $J_{pq}$ 门，其他没连线的格子强制 $J_{pq} = 0$！**
  3. **第三步 `U`（转回原轨道基）**：再用旋转矩阵 `U` 把基底转回来，输出准备好的初始量子态 `|ψ₀⟩`。
* **彻底解开“离散 vs 连续”的迷惑（Yizhou 老师问的那个点）**：
  * **离散固定的是什么？** 电路图上画的那些框和竖线——也就是**用哪种类型的量子门、摆在哪两根比特线上**，这被芯片连线和第 ① 步选好的排布锁死了。
  * **连续可调的是什么？** 每个旋转框和相位门里面**具体转多少弧度**（比如转 $0.372$ 弧度还是 $-1.104$ 弧度），这些连续实数角度完全由矩阵 $U$ 和 $J$ 决定！
* **到底什么是 `Jastrow modes`（Jastrow 本征模式）？（类比 PCA 主成分！）**：
  * 经典 CCSD 算出来的双激发张量 $t_2$ 有四维，怎么把它塞进二维的 $(U, J)$ 里？数学上对 $t_2$ 做两次矩阵特征分解（叫 **Double Factorization 双因子分解**）。
  * 分解出来的第一组特征向量一共有 $N$ 个（在左栏 8 轨道体系里就是 **8 个特征向量**），每个特征向量对应一个实数特征值 $w_k$（代表这个成分有多强）。这 8 个特征向量就叫 **8 个 `Jastrow modes`**！
  * **关键真相**：LUCJ 电路第一步的 $U^\dagger$ 正是把轨道转到了这 8 个 Jastrow 模式上，所以**芯片连接掩码真正保留或砍掉的，是这 8 个“PCA 主成分模式”之间的连线，根本不是原始分子轨道之间的连线！**

---

## 6. 彻底讲透 `Krylov QSD` 和 `QSCI` 是什么！（海报第 3 部分的核心！）

*(刚才最不该一笔带过的地方！这里用纯线性代数一步步讲明白，你听完绝对比一般量子学生还清楚！)*

### 为什么准备完 `|ψ₀⟩` 之后，后面还要接一个量子算法？
因为 1 到 2 层的 LUCJ 电路非常浅（参数少），它就像一个只有两层的小网络，表达能力有上限：在我们的 9 个分子上，它能把 HF 的 `236 mHa` 误差压到 `77 mHa`，但到头了，离化学精度 `1.6 mHa` 还差几十倍！
怎么冲到 `1.6 mHa`？现在量子化学界最火的路线叫 **Quantum Subspace Methods（量子子空间方法）**，下面两个就是它的两大流派：

---

### 流派一：`Krylov QSD`（Krylov Quantum Subspace Diagonalization，Krylov 量子子空间对角化）

把这三个词拆开看，一点都不神秘：

1. **什么叫 `Subspace Diagonalization`（子空间对角化）？**
   * 我们要求巨型矩阵 $H$（比如 $2^{32} \times 2^{32}$）的最小特征值，矩阵太大直接解不了。
   * 怎么办？假设我们手头有 **$K$ 个很有希望的 $2^{32}$ 维量子态向量** $\{|\phi_0\rangle, |\phi_1\rangle, \dots, |\phi_{K-1}\rangle\}$，这里 $K$ 非常小，比如 **$K = 3$ 或 $K = 5$**！
   * 我们规定：只在**这 $K$ 个向量线性组合张成的小空间（Subspace）**里找能量最低的组合 $\sum_{a=0}^{K-1} c_a |\phi_a\rangle$。
   * 怎么找？只要让量子计算机帮我们测出两个迷你小矩阵（如果 $K=5$，就是两个 **$5 \times 5$** 的小矩阵！）：
     * 投影哈密顿矩阵 $\tilde H_{ab} = \langle \phi_a | H | \phi_b \rangle$
     * 向量重叠矩阵 $S_{ab} = \langle \phi_a | \phi_b \rangle$
   * 拿到这两个 $5\times 5$ 的普通数字矩阵后，在你的笔记本电脑上调一行 `scipy.linalg.eigh(H_tilde, S)`（这步就叫 **Diagonalization 对角化**），一微秒就能算出子空间里的最低能量！

2. **什么叫 `Krylov`（这 $K$ 个基底向量是怎么造出来的）？**
   * **Krylov 子空间**是数值线性代数里最经典的算法思想（你在 CS 里见过的共轭梯度法 CG、GMRES、PageRank 幂法全是它的亲戚！）。
   * 只给你 **1 个初始向量 $|\psi_0\rangle$**（就是我们 LUCJ 电路刚准备出来的那个初态！）和巨型矩阵 $H$，怎么生出 $K$ 个向量？**不停地拿 $H$ 去乘它！**
     $$\mathcal{K}_K(H, |\psi_0\rangle) = \mathrm{span}\Big\{\, |\psi_0\rangle,\;\; H|\psi_0\rangle,\;\; H^2|\psi_0\rangle,\;\; \dots,\;\; H^{K-1}|\psi_0\rangle \,\Big\}$$
   * 这里向量的个数 $K$，在海报上就叫 **`Krylov dimension`** 或 **`Krylov vectors`**（比如 `3 vectors` 就是只取前 3 个：$\{|\psi_0\rangle, H|\psi_0\rangle, H^2|\psi_0\rangle\}$，张成一个 $3\times 3$ 的子空间！）。
   * **补充一点真机常识（以防专家问）**：在数学理想基准下直接用矩阵乘法 $H^k|\psi_0\rangle$（这在数值代数里就叫 **Lanczos 算法**，海报上写的 **`Ideal Krylov` / `Krylov is simulated exactly`** 就是指这个理想基准）；在真实量子计算机上，因为 $H$ 不是幺正矩阵，物理学家会用等价的**量子时间演化门** $e^{-i H \Delta t}|\psi_0\rangle, e^{-i H (2\Delta t)}|\psi_0\rangle, \dots$ 来生成这 $K$ 个态（因为泰勒展开 $e^{-iHt} = I - iHt - \frac{1}{2}H^2t^2 + \dots$ 张成的正是同一个 Krylov 空间！）。不管哪种，$K$ 每增加 1，量子硬件就要跑更深的演化电路和更多的测量，所以 **$K$ 越小越省量子算力！**

3. **为什么 `Krylov QSD` 极度依赖我们给一个好初态 $|\psi_0\rangle$？（核心数学直觉！）**
   * 在 Krylov 子空间里，任意一个线性组合其实就是把一个 $(K-1)$ 次多项式作用在初态上：$P_{K-1}(H)|\psi_0\rangle$。
   * 把你的初态 $|\psi_0\rangle$ 分解成“真实基态成分 + 各种高能激发态垃圾成分”：
     $$|\psi_0\rangle = c_0 |\text{真实基态}\rangle + \text{高能垃圾成分}$$
   * 多项式 $P_{K-1}(H)$ 的作用就是一个**滤波器**：把高能垃圾成分全压扁成 0，把真实基态成分 $c_0$ 留下来！
   * **对比一下**：
     * 如果初态很烂（比如 `Lin: compressed`，真实基态占比 $|c_0|^2$ 只有 **0.335**，三分之二全是高能垃圾），2 次、4 次多项式根本滤不干净，必须堆到 **$K = 9$ 个向量**才能追上 CCSD！
     * 如果用纯 `|HF⟩` 起步（$|c_0|^2 = \mathbf{0.839}$），需要 **$K = 5$ 个向量**追上 CCSD，**$7$ 个向量**到化学精度。
     * 如果用**我们的神经网络初态 `ML-LUCJ + GRPO`**（$|c_0|^2 = \mathbf{0.942}$，94.2% 已经是纯正的真实基态了！），只需要一个 2 次多项式——也就是区区 **$K = 3$ 个 Krylov 向量**——误差就从 `77 mHa` 断崖式暴跌到 `5.3 mHa`，一举超越 CCSD（$5 \div 3 \approx \mathbf{1.7\times}$ 加速/维数缩减）；**$5$ 个向量**就降到 `1.3 mHa`，超越 `1.6 mHa` 化学精度！

---

### 流派二：`QSCI`（Quantum-Selected Configuration Interaction，量子选择组态相互作用；IBM 称之为 `SQD`）

为什么同样叫子空间方法，QSCI 却完全不领我们好初态的情？对比着看瞬间就懂：

1. **QSCI 是怎么干的？**
   * 它在量子计算机上把初态 $|\psi_0\rangle = \sum_x c_x |x\rangle$ 造出来之后，**不做任何后续演化，直接咔嚓咔嚓测量 100,000 次（`100,000 samples`）**！
   * 每次测量，所有量子比特坍缩成一串具体的 `0` 和 `1`（比如 `11010010...`，代表电子住在哪几个铺位的一种具体排布，叫一个 **sampled configuration 采出来的组态**）。
   * 把这 10 万次里摇出来的**所有不重复的 01 字符串**收集起来（比如收集到了 3,000 个不同的 01 串 $\{|x_1\rangle, \dots, |x_{3000}\rangle\}$）。
   * **接下来全交给经典电脑**：因为 $|x_i\rangle$ 只是普通的单个 01 串（不是复杂的叠加态！），经典电脑自己就能直接算出这 $3000\times 3000$ 个矩阵元 $\langle x_i | H | x_j \rangle$，然后**把每个 01 串前面的权重系数全部推倒重新求最优特征向量**！

2. **一针见血看懂为什么 QSCI 不需要低能量好初态（Brandon 点醒你的那句话）！**
   * 你看：我们在初态 $|\psi_0\rangle$ 里辛辛苦苦调准的复数权重 $c_x$ 和正负号，在测量变成一堆去重后的 01 字符串那一刻，**被彻底扔掉了**！
   * 对 QSCI 来说，初态 $|\psi_0\rangle$ 根本不是波函数近似，而是一张**“撒出去捞不同 01 串的渔网”**。
   * 真实的精确基态 $|\mathrm{FCI}\rangle$ 有一个特点：它 82% 以上的概率 $|c_{\mathrm{HF}}|^2$ 都集中在一个 `|HF⟩` 字符串上！如果你拿精确基态（或者我们很接近精确基态的网络初态）去采样 10 万次，**8 万多次都在重复捞起同一个 `|HF⟩`**，真正稀缺的其他激发组态反而没捞着几个！
   * 反过来，像 `Lin: compressed` 那种能量比精确解高出 **1.13 Ha（1127 mHa）** 的“物理烂态”，因为它把概率胡乱撒得到处都是，10 万次采样捞出了更多五花八门的 01 组态，经典电脑重算系数时挑挑拣拣，居然算出了 `8.00 mHa` 的好成绩，甚至在 **9 个分子里有 5 个分子赢了直接拿精确 FCI 基态去采样（`7.21 mHa`）**！
   * **这就是你在海报第 3 部分得出的漂亮结论**：做量子态制备不能瞎做，必须看清下游接谁——**QSCI 需要的是“撒得散”的采样器，而 Krylov QSD 才真正需要我们这种高保真度、低能量的物理初态！**

---

# 第二部分：对着 `poster.pdf` 从上到下逐块、逐图、逐符号全拆解

现在把目光移到你的 `poster.pdf` 上，从顶到底一共 **6 个视觉区块、6 张图**，每一处细节都在这里：

---

## 区块 1：顶部标题栏（Masthead）

* **大标题**：`Learning LUCJ circuits for quantum chemistry`
  * 用机器学习（神经网络）来设计量子化学里的 LUCJ 量子态制备电路。
* **副标题**：`AI sets up the circuit; the quantum algorithm supplies the accuracy`
  * **整张海报的中心思想**：AI 在经典电脑上干“容错率高、追求速度”的电路设置活（选排布 + 定初值）；量子计算机只干最后一步“追求极致化学精度”的活（跑电路 + Krylov 子空间精修）。
* **作者栏**：`Fang Sun · Advisors: Yizhou Sun, Jason Cong`

---

## 区块 2：全景流程栏 `How the pieces fit together` + 图 1（`pipeline.svg`）

### 1. 这一栏的目的
让读者在 20 秒内看懂整张海报所有模块是怎么咬合在一起的：
* **为什么用过渡态数据？** 导语第一句就点明：反应能垒由过渡态（`transition states`）决定，那里化学键断了一半（`bonds are partly broken`），经典 CCSD 算得最不准——在我们的精确基准里，CCSD 平均误差在过渡态高达 **`11.6 mHa`**，而在稳定的反应物和产物上只有 **`4.9 mHa`**。
* **为什么不用“硬件噪声”做动机？** 导语第三句写的是：`Quantum algorithms converge in fewer steps from a better starting state.`（初态越好，量子算法收敛需要的步数越少）——不管是变分优化还是容错时代的 Krylov 算法都成立，无懈可击。
* **编号对应关系**：导语和图里的圆圈 **`①`** 对应左下第 1 节（离散排布），**`②`** 对应右下第 2 节（连续角度），**`③`** 对应底部第 3 节（量子精修）。

### 2. 图 1（`pipeline.svg`）从左往右 5 列细节全解

1. **最左列 `Classical chemistry` | `CCSD amplitudes t₁, t₂`**
   * 输入：先在普通电脑上跑一个便宜的经典 CCSD，拿到单激发 $t_1$ 和双激发 $t_2$。
   * `t₂ gives 8 Jastrow modes` 下面的柱状图：对 8 轨道体系的 $t_2$ 做双因子分解，拆出 8 个本征模式，纵轴是 15.8 万个分子的平均特征值 $w_k$。
   * 柱子颜色含义：**深蓝色长柱子**在最左（模式 0, 1，负得很大）和最右（模式 6, 7，正得很大），即 `strong modes at both ends`（强模式在两头）；中间 4 根**浅灰矮柱子**（模式 2, 3, 4, 5）几乎接近 0，是弱模式。

2. **第 2 列（左上角标 `1`，浅蓝底代表 AI 学出来的）：`Layout` | 橙字 `discrete choice` | `which mode sits on which qubit`**
   * 上排 `modes`：8 个圆点代表刚才那 8 个 Jastrow 模式（圆点面积越大代表 $|w_k|$ 越强，两头大蓝点、中间小灰点）。
   * 下排 `qubit sites`：芯片一排上的 `0` 到 `7` 号座位。其中 **`0` 和 `4` 是橙色框**（`0 and 4 bridge the two spins`：只有 0 号位和 4 号位有连接 $\alpha$ 链和 $\beta$ 链的异自旋桥！）。
   * 中间的箭头：代表一个具体的排列置换（图里画的是把强模式 `0` 放进 `0` 号橙框，把原本在 1 号位的强模式用橙色斜箭头挪去 **`4` 号橙框**，把弱模式挪去普通蓝框）。
   * `8! = 40,320 possible layouts`：8 个模式排进 8 个座位，共有 $8! = 40,320$ 种离散排法！

3. **第 3 列（左上角标 `2`，浅蓝底代表 AI 学出来的）：`Parameters` | 蓝字 `continuous values` | `U: rotations, J: phases`**
   * 两个 $8\times 8$ 的矩阵热力图，颜色越深代表角度绝对值越大，纯白格代表严格等于 `0`：
   * 左边矩阵 **`U`**（底下写 `every entry free`）：整张 $8\times 8$ 全有蓝色——轨道旋转矩阵每个位置都是自由的连续数值。
   * 右边矩阵 **`J`**（底下写 `zero unless the layout allows it`）：
     * **看懂这张小棋盘就彻底懂了排布和参数的关系！** 棋盘上绝大多数格子是白色的（= 0，因为芯片没连线）！
     * 只有紧贴对角线的两条次对角线（`(0,1), (1,2), ..., (6,7)`）是**蓝色格子**（代表链上相邻位置允许加同自旋相位门）；
     * 对角线上只有左上角 **`(0,0)`** 和正中间 **`(4,4)`** 两个格子是**橙色格子**（代表只有 `0` 号和 `4` 号桥位允许加异自旋 $\alpha$-$\beta$ 相位门）！
     * 所以：**第 ① 步选排布，就是决定哪几个模式能坐进蓝色和橙色格子里享受非零的 $J$；第 ② 步学参数，就是往这些格子里填最优的连续角度！**

4. **第 4 列（白框）：`LUCJ circuit` | `prepares the start |ψ₀⟩`**
   * 4 根横线代表量子比特线，左边输入 `|HF⟩`，右边输出制备好的量子初态 `|ψ₀⟩`。
   * 左边交错的浅蓝竖框 **`U†`** 和右边交错的浅蓝竖框 **`U`**：相邻双比特旋转门拼成的轨道旋转层。
   * 中间橙色竖线连圆点 **`J`**：作用在允许比特对上的双比特相位门。
   * 底下小字 `fixed gate types, continuous angles`：门的类型和摆放位置固定，里面填的旋转角是连续的。

5. **第 5 列（左上角标 `3`，白框）：`Quantum algorithm` | `Krylov QSD refines it`**
   * 迷你折线图（后面第 3 部分子图 b 的浓缩预览）：纵轴 `error ÷ CCSD error`（对数坐标），横轴 `Krylov vectors`（`1, 3, 5, 7`）。绿色虚线 `CCSD` 下方的浅绿区代表比经典 CCSD 更准。灰色虚线倒三角 `from HF` 要 5 个向量才进绿区；蓝色实线圆点 `from learned start` **第 3 个向量**就进绿区了！

6. **底部两条色带 + 图注**：
   * 左下浅蓝条 `AI on a classical computer: fast, approximate`（`a mode transformer picks the layout; SlotNet sets the angles`）：点名我们提出的两个神经网络——**Mode Transformer** 负责 ① 选排布，**SlotNet** 负责 ② 定角度。
   * 右下浅紫条 `Quantum computer: high accuracy`（`prepares the start and refines it`）：量子计算机负责跑电路和 Krylov 精修。
   * 图注末句 `The two networks were tested separately.`：诚实说明左栏和右栏两个网络是在各自独立的数据集上评测的。

---

## 区块 3：左栏 `1. Learning heavy-hex layouts`（学 Heavy-Hex 芯片排布）

### 1. 两个蓝色加速比徽章（怎么算出来的，心里有底）
* **`[31×] faster than the best heuristic, 9.2 points higher`**
  * 我们的网络跑一次 GPU 前向直接拿第 1 名（0 次 LUCJ 评估）：每个分子中位耗时 **`0.145 s`**，恢复率 **`48.9%`**。
  * 传统最佳化学启发式 `Best heuristic`（要把库里约 20 种不重复的化学启发式规则全跑一遍 LUCJ 才能挑出最好的那个）：单核耗时 **`4.44 s`**，恢复率只有 **`39.6%`**。
  * 对比：$4.438 \div 0.145 = \mathbf{30.6\times \approx 31\times}$ 加速；$48.86\% - 39.61\% = \mathbf{+9.2}$ 个百分点！
* **`[89×] faster than the 400-layout library, 3.7 points higher`**
  * 我们的网络选出前 5 名 + 跑 5 次 LUCJ 挑最好：总耗时 $0.145 + 0.719 = \mathbf{0.864\text{ s}}$（图上标 `0.9 s`），恢复率 **`51.9%`**。
  * 把 400 候选库里所有不重复排布（中位数 316 种）全算完挑最好：耗时 **`76.9 s`**（图上标 `77 s`），恢复率 **`48.2%`**。
  * 对比：$76.92 \div 0.864 = \mathbf{89.1\times \approx 89\times}$ 加速；配对提升 **+3.7 个百分点**（95% 置信区间 `2.2–4.1`）！

### 2. 图 2（`heavy_hex_lattice.svg`）：Heavy-Hex 六元环真容 vs 拉直后的掩码
* **左图（IBM 芯片真实几何拓扑）**：
  * 两个浅灰底色的正六边形并排在一起，左边六边形正中间写着 `one ring`。
  * 数一数一个环上有几个点：6 个角各 1 个比特 + 6 条边正中间各 1 个比特 = **12 个量子比特（`Heavy-hex rings have 12 qubits`）**！周围淡灰色小点 `unused lattice qubit` 是芯片上没被这个 8 轨道实验用到的其他比特。
  * 上半边锯齿蓝线串起来的 `0..7` 号圆圈是 **`α spin`**（8 个上铺比特）；下半边对称锯齿蓝线串起来的 `0..7` 号圆圈是 **`β spin`**（8 个下铺比特）。蓝线 `same-spin link` 表示相邻同自旋比特直接相连。
  * **盯住 `0` 号和 `4` 号橙色圆圈**：只有在六边形左右两侧的竖边位置（刚好落在编号 `0` 和编号 `4`！），上半圈的 $\alpha$ 和下半圈的 $\beta$ 才能通过竖边中点那颗**实心橙色圆点 `bridge qubit (opposite spin)`**（搭桥辅助比特）接通！中间的 `1, 2, 3` 在六边形拱顶和斜腰上，上下隔着整个六边形肚子，完全不通！
* **中间灰色箭头 `→` 到右图 `Same qubits, straightened`（`the interaction mask the model sees`）**：
  * 把左图弯曲的两条锯齿链拉直成上下两排水平线：连线关系一丝不差（横着蓝线相邻全通，竖着只有 `0` 和 `4` 有橙色竖线和桥比特）。这就是喂给神经网络的掩码！
* **图注关键句**：默认顺序 `[0,1,2,3,4,5,6,7]` 把 `0` 号桥给了强模式 `0`，却把极其稀缺的 **`4` 号桥给了几乎为 0 的弱模式 `4`**，白白废掉了一半异自旋桥！

### 3. 图 3（`layout_heavy_hex.svg`）：成本–质量 Pareto 图与神经网络打分器
* **神经网络（Mode Transformer）是怎么打分的？（图注里浓缩的原理）**：
  * 输入是当前分子的 8 个 Jastrow 模式特征（特征值 $w_k$、库仑与交换积分）。先用 4 层注意力网络对分子编码**仅仅 1 次**；然后对每种候选排布，把它对应的连接掩码喂进 2 层轻量注意力头算出一个分数（训练时在 15.8 万个构型、每个构型 400 种排布上用 ListNet 排序损失训练）。
  * 因为前 4 层只算一次，后 2 层极小，在 1 张 TITAN Xp GPU 上**一次前向并行给全部 $8! = 40,320$ 种排布打完分只要 `0.14 s`**——比在 CPU 单核上跑 **1 次**编译加速后的 LUCJ 评估（**`0.22 s`**，原版 `ffsim` 更慢要 **`1.2 s`**）还要快！
* **坐标轴与符号**：
  * 横轴 `LUCJ evaluations to select a layout (log₁₀ of calls + 1)`：选排布需要调用几次 LUCJ 评估（越左越省算力；标了 `0, 2, 5, 10, 23, 125, 400`）。
  * 纵轴 `CCSD recovery (%)`：在 9 个未见测试反应的 **2,500 个构型**上的平均恢复率（每个入选排布都在 4 套等价轨道基下重算取均值，彻底消除优化器局部极小值带来的虚高噪声；竖线误差棒是按反应重采样的 95% CI）。
* **两片颜色区域与每颗点的读法**：
  * **橙色虚线阶梯 + 浅橙色背景 `Reachable by unlearned baselines`**：6 颗橙色菱形代表不靠机器学习的传统方法——从左到右：默认顺序（0 次，25.3%）、随机 1 个（1 次，23.9%）、随机 10 个最好（10 次，37.8%）、**`Best heuristic: 4.4 s`**（23 次，39.6%）、随机 125 个最好（125 次，47.0%）、**`Library: 48.2% in 77 s`**（400 次，48.2%）。橙色虚线台阶就是传统方法在各个算力预算下的最高天花板（**Pareto Frontier**）。
  * **浅蓝色背景 `Beyond the baseline frontier` + 5 颗蓝圆点实线 `Learned ranking + verification`**：
    * 最左蓝点 **`48.9% in 0.14 s`**（0 次 LUCJ 评估，纯信网络第 1 名）：不花一次电路评估就打平了 77 秒的 400 库搜索！
    * 往右 4 颗蓝点（分别验证网络前 `2, 3, 4, 5` 名挑最好）：最右蓝点 **`51.9% in 0.9 s`**（5 次评估），高高悬在所有传统方法之上！

---

## 区块 4：右栏 `2. Learning the circuit parameters`（学连续电路参数 $U$ 和 $J$）

### 1. 两个核心战绩
* **`24/24 lower energies: 60.4% → 66.5% on 58 qubits`**：在最大的 29 轨道（58 模拟量子比特）测试集上，24 个测试构型全部打败传统逐分子单独拟合，平均恢复率从 `60.4%` 涨到 `66.5%`。（注意措辞：这 24 个构型从没用于能量微调和模型选择，但其中 23 个在只拟合 $t_2$、不看能量的预训练数据里，所以别说“完全没见过”。）
* **`[9×] faster convergence on a transition state`**：把网络给出的参数作为起点接着跑精确 L-BFGS 变分能量优化（测试分子包括 $\mathrm{C_2H_4O}$ 过渡态等），达到 80% 恢复率的中位评估次数只需 **9 次**，而文献里 Lin et al. 的两种起点需要 **82–84 次**（快 9 倍）。

### 2. 图 4（`slotnet.svg`）：`SlotNet: a learned optimizer for U and J`
* **为什么不能用普通监督学习？** 传统方法拟合 $t_2$ 是非凸优化，同一个分子有无数套完全不同但残差差不多的 $(U, J)$ 局部极小值，直接拿它们当标签回归会让网络精神分裂。所以我们不背标签，直接拿重构误差当 Loss，把 **SlotNet** 设计成一个**迭代走 4 步的学习型优化器**：
* **框 1 `Pair tokens`（`Chemistry frame, t₂, residual and gradient`）**：
  * `Chemistry frame`：根据分子三维原子坐标直接构造原子/成键杂化轨道作为第 0 步起点 $U_0$（保证原子微动时基底平滑变化，不会像普通分子轨道那样正负号乱翻）。
  * `Pair tokens`：把每一对轨道 $(p,q)$ 当作一个 token（$N$ 个轨道就是 $N\times N$ 个 token，因此**同一个模型能跨分子大小通用**），里面装上 $t_2$、当前重构残差 `residual` 和梯度 `gradient`。
* **框 2 `SlotNet`（`4 attention layers` / `Predict a rotation step`）**：
  * 4 层自注意力网络，看一眼当前残差和梯度，直接预测下一步该怎么旋转轨道。
* **框 3 `Rotate and refit`（`U ← U exp(ΔK)` / `Solve for J*(U)`）**：
  * **`U ← U exp(ΔK)`**：网络预测一个反对称矩阵 $\Delta K$（即 $\Delta K^T = -\Delta K$）。反对称矩阵做矩阵指数 $\exp(\Delta K)$ 出来**永远严格是幺正/正交矩阵**，乘上去保证 $U$ 永远是合法量子旋转门！
  * **`Solve for J*(U)`**（变量投影 Variable Projection）：一旦 $U$ 更新完，在固定 $U$ 下求最匹配 $t_2$ 的相位矩阵 $J$ 是一个**纯线性最小二乘问题**！直接用闭式矩阵公式一步解出精确最优的 $J^*(U)$，既准又快，训练时梯度还能直接反传！
* **底部回环箭头 `Reuse the model on the updated orbitals` + 训练两步走**：
  * 把更新后的轨道重新算残差梯度，再送回同一个 SlotNet 循环 **4 轮**（最后输出的依然是固定的 **2 层 LUCJ 电路**参数）。
  * **预训练 + GRPO 强化学习微调**：先在 3 万个分子上预训练拟合 $t_2$（`Fit the doubles amplitudes`）；接着冻住前 3 轮，在最后一轮用 **GRPO**（每个分子生成 8 个正负对称扰动候选，送进模拟器算真实量子电路能量，组内比高低更新网络，`fine-tune on energy (GRPO)`），让网络直接冲着“降低真实物理能量”进化！

### 3. 图 5（`parameter_sizes.svg`）：从小分子一路赢到 58 量子比特
* **横轴 `Active spatial orbitals`**：四组测试分子活性轨道数：
  * `15–16 (n = 9)`（30–32 比特，GPU 精确态向量）
  * `17–18 (n = 22)`（34–36 比特，GPU 精确态向量）
  * `19 (n = 12)`（38 比特，能量微调和模型选择都没用过的尺寸）
  * 浅蓝底高亮 **`29 (n = 24)`**（**58 比特**，没用于能量微调和模型选择的测试构型；用 **`matrix product state (χ = 256)`** 矩阵乘积态张量网络模拟——把 $2^{58}$ 维波函数拆成一串宽度上限为 $\chi=256$ 的小矩阵链来高精度计算能量）。
* **纵轴 `CCSD recovery (%)`**：越高能量越低。
* **图例三条线**：
  * **灰点线三角 `Pretrained`**：只拟合了 $t_2$ 振幅、没做 GRPO 能量微调的模型（在 29 轨道上只有 `54.5%`，说明光模仿经典 $t_2$ 还不够，必须用真实量子能量微调！）。
  * **橙虚线方块 `Independent amplitude fit`**：传统方法，每个分子单独跑 L-BFGS 做带正则振幅拟合（29 轨道上标了 **`60.4`**%）。
  * **蓝实线圆点 `ML-LUCJ + GRPO`**：我们的最终模型，全尺寸第一，29 轨道上标了 **`66.5`**%（高出 6.1 个点，24 个测试构型 24 个全赢）。

---

## 区块 5：底部通栏 `3. Where AI stops and the quantum computer takes over` + 图 6（`qsd_triptych.svg`）

### 1. 标题与右侧徽章
* **`3. Where AI stops and the quantum computer takes over`**（AI 在哪里停手，量子计算机在哪里接管）
* **`[1.7×] fewer Krylov vectors to beat CCSD`**：从 HF 出发跑 Krylov QSD 中位数要 **5 个向量**才能打败 CCSD，从我们的网络初态出发只需要 **3 个向量**（$5 \div 3 \approx \mathbf{1.7\times}$）。

### 2. 底部一排 6 个共用图例符号（认清谁是谁）
测试集是 **4 个反应的 9 个构型（其中 4 个是过渡态 TS，15–16 轨道，全都有绝对精确 FCI 标准答案）**：
1. **蓝实线圆点 `ML-LUCJ + GRPO`**：我们的最终网络初态（与真实基态保真度中位数 `0.942`，全场最高）。
2. **紫虚线方块 `Our amplitude fit`**：我们加了正则项的传统逐分子拟合初态（保真度 `0.926`）。
3. **金点划线正三角 `Lin: truncated`**：外部论文 Lin et al. 的直接截断初态（保真度 `0.876`）。
4. **橙红实线菱形 `Lin: compressed`**：外部论文 Lin et al. **未加正则项**的硬拟合初态（因为相位角失控，初态本身能量比精确解高出 1.13 Ha，保真度跌到只有 `0.335`！）。
5. **灰点线倒三角 `Hartree–Fock`**：纯 `|HF⟩` 起点（保真度 `0.839`）。
6. **黑五角星 `FCI start (QSCI only)`**：只在右图 `c` 里出现的理想对照——直接拿绝对精确的 FCI 标准答案去采样做 QSCI。

### 3. 三张子图（`a`, `b`, `c`）逐个数字读懂

* **左图 `a`：`AI start, quantum finish`（分工接力图）**
  * 纵轴 `Error vs exact (mHa)`（相对精确解 FCI 的误差，对数坐标，越低越准）；每列 9 个半透明点是 9 个分子，粗横杠和数字是**中位数**。
  * 两条横线：绿色粗虚线 **`CCSD (median)`**（`7.75 mHa`，经典 CCSD 水平）；黑色点线 **`chemical accuracy, 1.6`**（`1.6 mHa`，化学精度及格线）。
  * **左边浅蓝区 `classical + AI`**：
    * `HF`：误差 **`236` mHa**。
    * `Learned start`：AI 搭好 LUCJ 电路产出的初态本身，误差降了 3 倍到 **`77` mHa**（但还在绿线上面很远——这就是 AI 停手的地方，因为浅层电路做不到高精度）。
  * **右边浅紫区 `quantum algorithm`**（接力棒交给精确模拟的 Krylov QSD）：
    * `Krylov, 3 vectors`：仅仅跑 **3 个向量**，中位误差砸到 **`5.3` mHa** —— **穿过绿线，超越经典 CCSD！**
    * `Krylov, 5 vectors`：跑 **5 个向量**，中位误差降到 **`1.3` mHa** —— **穿过黑点线，达到 1.6 mHa 化学精度！**（如果从 HF 出发，分别需要 5 个和 7 个向量。）

* **中图 `b`：`Ideal Krylov: error vs dimension`（5 种初态在 Krylov 里的全面对比）**
  * 横轴 `Krylov dimension`（Krylov 向量个数 $K = 1 \dots 12$）。
  * 纵轴 `Error ÷ CCSD error`（把每个分子的误差除以它自己的 CCSD 误差再取 9 分子中位数；这样比值 `= 1` 就是追平 CCSD）。
  * **绿色粗虚线 `CCSD`（纵坐标 = 1）+ 浅绿底 `green zone: more accurate than CCSD`**：掉进绿区就是超越经典 CCSD！
  * **认准五条线**：最底下蓝实线是我们（**$K=3$** 最先进绿区）；紫线和金线居中（**$K=4$**）；灰点线 HF 偏慢（**$K=5$**）；**最上面那条显眼的橙红实线是 `Lin: compressed` 数据线（绝不是目标线！它因为初态烂，要到 $K=9$ 才进绿区）**！

* **右图 `c`：`QSCI: starting energy vs outcome`（证明 QSCI 是完全不同的游戏规则）**
  * 横轴 `Starting-state error (mHa)`：初态本身的能量误差（越右越烂，`0` 在最左）；纵轴 `Error after QSCI (mHa)`：采 10 万次样（5 个随机种子取平均）跑完 QSCI 后的误差（越下越准；小点是单分子，大号带白边图标是 9 分子**平均值**）。
  * 看最右边的大橙色菱形（`Lin: compressed`）：初态烂到家（误差 **1127 mHa = 1.13 Ha**），但 QSCI 最终误差却低至 **`8.00 mHa`**；再看最左边的黑五角星（`FCI start`，初态误差为 **0** 的精确态），采 10 万次跑完 QSCI 平均误差是 **`7.21 mHa`**（9 个分子里有 5 个分子反而是右边那个烂初态赢了精确态！）。
  * 底部右段总结文字 `QSCI is different`：因为 QSCI 只留采到的组态 01 串、把系数全重算了，所以高能量的散乱初态照样管用；真正需要我们这种物理好初态的是左边的 Krylov QSD！

---

## 区块 6：页脚 `Scope` 与 `References`

* **`Separate classical simulations.`**：全部是经典计算机模拟，排布（8 轨道 1 层 heavy-hex）与参数（15–29 轨道 2 层 square）分开独立评测。
* **计时公平性说明**：排布耗时在 10 个测试构型上取中位数——网络在 1 张 **TITAN Xp GPU** 上跑（`0.14 s`），每次 LUCJ 评估在 **1 个 CPU 核**上跑我们预编译加速过的 `fast_lucj`（每次 `0.22 s`，原版 `stock ffsim` 每次重新编译要 `1.2 s`），且去除了候选库里的重复排布只算唯一排布（`distinct orderings only`）。
* **缩写全称表（万一突然忘词瞄一眼页脚就有！）**：
  * `FCI`: full configuration interaction（全组态相互作用，精确解）
  * `LUCJ`: local unitary cluster Jastrow（局域幺正簇 Jastrow 电路）
  * `CCSD`: coupled cluster with singles and doubles（单双激发耦合簇）

---

# 第三部分：站在 Poster 前直接能用的中英口播稿

## 1. 有人刚走过来时的 30 秒开场（大方自信，指着顶图走一圈）

> **直接念英文：**
> “Hi! I come from the machine-learning side, and this poster asks **how AI and quantum computers should divide the work in quantum chemistry**—specifically on **reaction transition states**, where bonds are half-broken and classical CCSD error more than doubles (11.6 vs 4.9 mHa).
> Before running a quantum subspace solver, we prepare an initial state using a **LUCJ circuit**. That involves two bottlenecks: **first (指 ①)**, a discrete layout problem—mapping Jastrow modes onto sparse heavy-hex qubits; **second (指 ②)**, predicting continuous gate angles $U$ and $J$.
> With two transformers trained on cheap classical CCSD data: on heavy-hex layouts **(指左栏)**, we run **31 to 89× faster** and beat a 400-layout search library; on parameters **(指右栏)**, we get lower energies on **24 out of 24** 58-qubit molecules and **9× faster convergence**. Finally **(指底部)**, feeding our learned state into **Krylov QSD** cuts the Krylov vectors needed to beat CCSD from **5 down to 3**.”

---

## 2. 对方感兴趣时的 3 分钟逐栏细讲稿

* **讲顶部全景图**：
  > “In LUCJ **(指电路小图)**, the gate types and positions are fixed by hardware, while the angles are continuous: $U$ rotates orbitals within each spin, and $J$ adds phases on occupied orbital pairs connected on the chip.
  > Notice how ordering and parameters interact: factorizing classical $t_2$ gives 8 **Jastrow modes** with strong weights at both ends **(指柱状图)**. **Step 1** is a discrete permutation—placing modes onto qubit sites, where only sites **0 and 4** have opposite-spin bridges. That permutation determines the sparsity mask of **$J$** **(指 $J$ 棋盘里的蓝格和橙格)**. **Step 2** fills in the continuous matrices $U$ and $J$. AI handles these fast, approximate setup steps classically, leaving the high-accuracy refinement to the quantum algorithm.”

* **讲左栏（排布）**：
  > “On IBM’s **heavy-hex** lattice **(指六边形图)**, each ring has 12 qubits. The $\alpha$ and $\beta$ spin chains run along the top and bottom of two rings and only meet through bridge qubits at sites **0 and 4**—straightening those chains gives the exact mask on the right. Because the mask cuts **Jastrow modes** rather than raw molecular orbitals, traditional MO heuristics nearly fail, and default ordering wastes bridge 4 on a near-zero mode.
  > Our **mode transformer** encodes the molecule once and scores all $8! = 40,320$ layouts in **0.14 s on one GPU**—faster than a single compiled LUCJ fit on a CPU core (0.22 s). On 2,500 held-out reaction-path geometries **(指 Pareto 图)**, every learned point lies in the blue region beyond the unlearned baselines’ Pareto frontier: zero-call selection is **31× faster** than heuristics (+9.2 points), and verifying our top 5 beats the 400-layout library by **3.7 points** while being **89× faster**.”

* **讲右栏（参数）**：
  > “For the continuous parameters **(指 SlotNet)**, amplitude fitting is nonconvex, so direct label regression doesn’t generalize. Instead, **SlotNet** is a learned 4-step optimizer over orbital-pair tokens in a geometry-defined chemistry frame. It predicts an antisymmetric matrix $\Delta K$ so $U \leftarrow U\exp(\Delta K)$ is guaranteed unitary, while variable projection solves linearly for the optimal $J^*(U)$ at each step. We pretrain on $t_2$ reconstruction and fine-tune the final step directly on simulated energy with **GRPO**.
  > Scaling up to **29 orbitals—58 simulated qubits** using MPS at bond dimension $\chi=256$ **(指右下图)**—a single model beats per-molecule amplitude fitting on **24 of 24** test geometries never used for energy fine-tuning or model selection (66.5% vs 60.4% recovery), and warm-starts exact L-BFGS optimization **9× faster** than Lin et al.’s initializations.”

* **讲底部（AI 与量子的交界：Krylov vs QSCI）**：
  > “Finally, where does AI hand off to the quantum computer? On 9 molecules with exact FCI references **(指图 6a)**, our learned start cuts HF’s error 3× from **236 to 77 mHa**—a much better start, though still far from CCSD. Taking over from there, **exact Krylov QSD** beats CCSD in just **3 vectors** (5.3 mHa) and hits **1.6 mHa chemical accuracy in 5 vectors** (1.3 mHa), versus 5 and 7 vectors from HF **(指图 6b 绿线)**.
  > Interestingly, **QSCI** **(指图 6c)** behaves completely differently: because QSCI collapses the state into bitstrings and throws away the wave-function amplitudes, an unregularized state **1.1 Ha above FCI** still gives **8.0 mHa** after QSCI—even beating sampling the exact FCI ground state on 5 of 9 molecules, since FCI puts >80% of its weight on the single HF bitstring! So physical low-energy state preparation is specifically built for **state-preserving solvers like Krylov QSD**.”

---

# 第四部分：作为非量子背景讲者，最贴心的防坑与问答锦囊

## 1. 千万别踩的 4 个小坑（别人一听就知道你是内行还是外行）
1. **绝对别提“因为量子硬件有噪声（noisy）”**（Jason Cong 专门叮嘱过）：我们做更好初态的理由是**减少收敛所需的迭代步数（9×）和 Krylov 子空间维数（3 vs 5）**，哪怕在完美无噪声的容错量子计算机上也省算力！
2. **58 qubits 一定要顺嘴带上 `simulated`（模拟的）**：我们用的是 MPS 张量网络模拟（$\chi=256$），没有上 IBM 真机跑。
3. **图 2 圆圈里的 `0..7` 是链上的逻辑座位号（chain sites），不是 IBM 芯片出厂的物理编号**。
4. **左栏和右栏是两套独立实验**：一个是 8 轨道 1 层 heavy-hex，一个是 15–29 轨道 2 层 square；把它们串起来（先用打分器选 heavy-hex 掩码，再把同一个掩码传给 SlotNet 的 $J^*(U)$ 算参数）是我们顺理成章的下一步工作。

## 2. 遇到超纲量子细节追问时的“万能体面话术”
如果有人问非常底层的量子硬件物理问题（比如超导脉冲怎么校准、Trotter 步长怎么选、Hadamard test 电路怎么搭），**千万别硬编**，大大方方用这句标准学术挡箭牌，既诚实又专业：
> *“My background is on the machine-learning and optimization side, so here we used `ffsim`’s standard noiseless LUCJ formulation and exact power-Krylov (Lanczos) to isolate the effect of the initial state itself. Benchmarking with real-time evolution $e^{-iHt}$ and finite shot budgets in collaboration with our quantum-algorithm colleagues is our immediate next step!”*
> （大意：我是做机器学习和优化这边的，所以我们这里用了 IBM `ffsim` 的标准无噪声 LUCJ 定义和理想 Lanczos 来单独剥离初态本身的效果；跟做量子算法的合作者一起接上实时演化和有限采样预算是我们紧接着的下一步！）

## 3. 最常见的 6 个专业追问速答卡
* **问：“既然输入已经算了经典 CCSD，干嘛还要量子计算机？”**
  * 答：CCSD 在经典电脑上只要几秒钟（$O(N^6)$），我们只拿它当便宜的特征提取器；它在过渡态误差高达 `11.6 mHa`，最后靠量子 Krylov 把误差压进绿区直到 `1.3 mHa` 化学精度，去超越 CCSD！
* **问：“到了 20 个轨道，$20!$ 排布枚举不完，你们的打分器怎么办？”**
  * 答：8 轨道可以直接枚举 $8!$；针对更大体系，我们已经训练了一个**自回归指针网络（Pointer Network Proposer）**来蒸馏打分器的前十名，用 Beam Search 只吐出 50 个高质量候选再交给打分器重排，完全不用枚举 $N!$。
* **问：“8 轨道上不用神经网络，手写规则把两个强模式放到 0 和 4 号桥上有多好？”**
  * 答：非常敏锐！发现“掩码切的是 Jastrow 模式而非分子轨道”本身就是最大头（手写规则把强模式放上两座桥就能从 ~26% 跳到 ~50%），网络通过进一步优化链上相邻配对再推高到 ~51.9%；到 12–16 轨道模式和桥变多后，网络相比固定规则的优势会更大。
* **问：“Square（方格）芯片试过排布吗？”**
  * 答：试过当对照实验！Square 上 8 个座位**全都有异自旋桥**（8 座桥），默认排布就已经 74.4%，400 库天花板才 76.4%，只有 2 个点空间——这正好证明只有 heavy-hex 这种异自旋桥稀缺的芯片才迫切需要学排布。
* **问：“如果不跑 GPU，单核 CPU 跑你们的排布打分器快吗？”**
  * 答：单核 CPU 串行给全部 40,320 种排布打分要 9.7 秒（比跑 20 个启发式的 4.4 秒慢），因为 Transformer 的优势就是在一张普通 GPU 上把四万个掩码打成一个 batch 0.14 秒并行算完。
* **问：“为什么不用传统 VQE 在量子计算机上直接调电路参数？”**
  * 答：逐分子跑 VQE 每遇到一个新反应构型都要在量子机上跑几十上百轮外层优化；我们的网络在经典端一次前向（~0.2 秒）就把初态定好，交给量子计算机只需张一个 3 到 5 维的 Krylov 线性子空间就能直接到高精度，省掉了昂贵的外层参数优化循环！

---

# 第五部分：Leo Zhou 现场追问复盘（12 月 10 日，已对照代码和结果文件核实）

> 相关代码：Krylov 实验 `ccsd_amplitudes/pretrain/followups/qsd_fidelity.py`；GRPO `ccsd_amplitudes/pretrain/rl/grpo_slot.py`；最终模型的训练配置 `ccsd_amplitudes/rl_runs/grpo_n29_tn/args.json`。

## 1. 要多少 qubit？现在的量子计算机放得下吗？

| 实验 | 空间轨道 | 量子比特 | 经典上能否精确算 |
|:--|--:|--:|:--|
| 排布（左栏） | 8 | 16 + 2 个桥比特 | 轻松（4,900 维） |
| Krylov / FCI 基准（底栏） | 15–16 | 30–32 | 能。4×10⁷–1.7×10⁸ 个行列式，FCI 每个 4 分钟到 6.5 小时（8 核） |
| 参数最大测试（右栏） | 29 | 58 | 不能，约 4.6×10¹⁵ 个行列式；只算了 LUCJ 能量（MPS） |

* **比特数放得下**：现在的芯片有 100–156 个比特（IBM Heron 133/156，Nighthawk 120，Google Willow 105）。IBM 已经在 Heron 上跑过 77 个比特、10,570 个门的 LUCJ 电路（Robledo-Moreno et al., *Sci. Adv.* 2025）。
* **瓶颈是门数乘以错误率**：
  * LUCJ 准备态：2 层、16 轨道大约一两千个双比特门（估算），在现有硬件能力边缘；IBM 那个实验靠 QSCI 的抗噪后处理才做成。参数网络学的是 square 连接的 LUCJ，放到 heavy-hex 芯片上要额外 SWAP，或者用方格芯片。
  * Krylov：要在完整分子哈密顿量下做时间演化，比 LUCJ 深得多。目前硬件上的 Krylov 演示（Yoshioka et al., *Nat. Commun.* 2025）是 56 个格点的自旋模型、Krylov 维数 10，不是分子。30 比特以上的分子 Krylov 实际需要纠错或早期容错硬件。
* **英文一句话**：*“Qubit count is not the bottleneck: our systems need 30 to 58 qubits, and IBM has already run LUCJ circuits on 77 qubits. The bottleneck is depth: the Krylov step needs time evolution under the full molecular Hamiltonian, which is far deeper than LUCJ and realistically needs early fault-tolerant hardware.”*

## 2. Krylov dimension 能不能近似对应 ansatz 的 layer？

* **不是一回事**：加一层 ansatz 是把同一个电路变深，得到一个更好的态，参数要做非凸优化；加一个 Krylov 维度是多一个基向量 $e^{-iHk\Delta t}|\psi_0\rangle$，即多跑一组演化时间更长的电路，最后在经典电脑上解一个小特征值问题，不用优化。第 $k$ 个向量要演化 $k\Delta t$，所以 $K$ 个向量时最深的电路正比于 $K-1$ 个 Trotter 步。
* **成本不对等**：分子哈密顿量的一个 Trotter 步由很多个“轨道旋转 + 全连接相位”组成，相当于很多层不受局域限制的 UCJ，所以一个 Krylov 维度比一层 LUCJ 贵得多。
* **我们数据里的汇率**：2 层学出来的 LUCJ 起点省掉约 2 个 Krylov 维度（追平 CCSD 5→3，化学精度 7→5），省掉的正好是演化时间最长、最深、最怕噪声的电路（追平 CCSD 时最长演化时间从 $4\Delta t$ 降到 $2\Delta t$）。
* **英文一句话**：*“Not the same resource. A layer deepens one variational circuit; a Krylov dimension adds another, longer time-evolution circuit to a subspace that is solved classically. One Trotter step of a molecular Hamiltonian costs far more than one LUCJ layer. In our data the learned two-layer start saves about two Krylov dimensions, and the ones it saves are the longest evolutions.”*

## 3. 经典计算机已经算出来了，还需要量子计算机吗？

1. **这 9 个分子确实不需要**：FCI 直接给精确解。这是故意的，要给起点打分就必须有标准答案，基准只能选经典能精确算的尺寸。
2. **LUCJ 这一步本身也能经典模拟**：我们 58 比特的能量就是用 MPS 算的；Belagali et al.（arXiv:2607.21337，2026 年 7 月）给出了单层 UCJ 能量的 $O(N^7)$ 经典算法，不到一分钟复现了 IBM 77 比特那个实验。这对我们不是坏消息：能经典模拟才能训练网络，“AI 搭电路”本来就该放在经典能算的范围里。
3. **量子计算机该做的是 Krylov**：在 FCI 和 DMRG 都够不着的大活性空间里，Krylov 向量是高度纠缠的态，经典存不下。我们的贡献是让这一步少跑几组电路。缺口要老实承认：这个好处只在经典能验证的小体系上测过。
* **英文一句话**：*“For these nine molecules, no: they were chosen so that exact FCI exists to grade the methods. The LUCJ step is also classically simulable at these sizes, which is what lets us train on it. The quantum computer is needed for the Krylov refinement beyond FCI and DMRG; we claim a learned start reduces the number and depth of those circuits, shown so far only where we can verify it classically.”*

## 4. FCI 体系是不是非常小？

是。15–16 个轨道、16–18 个电子、30–32 个比特。而且关联不算强：精确基态里 HF 那一个组态的权重有 0.68–0.88（过渡态偏低，0.68–0.84），所以 HF 本身就是不错的起点，我们相对 HF 的优势才是“5 个向量变 3 个”。

## 5. Krylov 结果是张量网络算的吗？还是 proxy？图里的 Krylov 能量呢？

都不是张量网络，而是完整 FCI 空间里的精确向量计算：

* **起点态**：GPU 上精确模拟 LUCJ 电路，得到完整态向量。
* **Krylov**：用 PySCF 精确地把 $H$ 作用到向量上，跑 Lanczos 三项递推（float64），算 $K = 1$ 到 $12$ 的能量，和 FCI 精确能量比。
* **它和真机的差别**：用 $H^k$ 而不是时间演化 $e^{-iHk\Delta t}$；没有 Trotter 误差、没有 shots 误差、没有硬件噪声。
* 张量网络只用在两处：右栏 29 轨道的 LUCJ 能量（$\chi = 256$）和 GRPO 训练奖励（$\chi = 64$）。

## 6. 为什么相信好结果能转化到真机？

* **理由**：
  1. Krylov 收敛快慢主要取决于起点和真实基态的重叠（fidelity），这是起点态本身的性质，跟用 $H^k$ 还是时间演化无关。Epperly–Lin–Nakatsukasa（*SIAM J. Matrix Anal. Appl.* 2022）给出带噪声的实时 Krylov 误差上界：无噪声收敛项正比于 $(1-F)/F$，噪声放大项正比于 $1/F$，两项都是起点越好越小。我们的 $(1-F)/F$ 从 HF 的 0.19 降到 0.062，小了约 3 倍。
  2. 只改角度、不改电路结构，深度和 IBM 已经在硬件上跑过的 LUCJ 一样。
  3. 省掉的是最深的电路，对抗噪最有利。
* **要老实承认的**：没模拟过时间演化、shots 和噪声；真机上 LUCJ 态本身有噪声，而 HF 一个双比特门都不需要，LUCJ 多出来的深度可能吃掉一部分优势；这批分子 HF 重叠本来就高，收益有限；样本只有 4 个反应的 9 个构型。下一步是用 Brandon 的时间演化 QSD 代码，在相同 shot 预算下比较。

## 7. GRPO 的目标到底是什么？

就是 LUCJ 电路能量 $E = \langle\psi_{\mathrm{LUCJ}}|H|\psi_{\mathrm{LUCJ}}\rangle$，写成恢复率 $(E_{\mathrm{HF}}-E)/(E_{\mathrm{HF}}-E_{\mathrm{CCSD}})$ 当奖励。没有 QSD，也没有 Krylov；张量网络只是计算这个能量的模拟器。最终模型分三段训练：

1. 21 个 15–16 轨道分子，精确态向量算能量；用底栏那 9 个分子当验证集挑 checkpoint。
2. 51 个 15–18 轨道分子（GPU 精确态向量）。
3. 40 个 29 轨道分子，30 步，MPS（$\chi = 64$）算能量。

## 8. 图 (b) 里 GRPO 只比 finetune 之前好一丢丢？GRPO 到底有没有用？

* **先纠正读图**：图 (b) 里没有“finetune 之前”的网络。紫色虚线 “Our amplitude fit” 是逐分子跑经典优化器的基线；预训练网络只在右栏那张图里（灰色点线）。
* **对电路能量：非常有用**。15–16 轨道 59.4% → 70.3%，29 轨道 54.5% → 66.5%。预训练网络本身比逐分子拟合还差（29 轨道 54.5% 对 60.4%），是 GRPO 把它翻过来，才有 24/24 这个头条。
* **对 Krylov：稳定但不大，大约省 1 个向量**（12 月 10 日给预训练模型 `pre4` 补跑了 Krylov 曲线，同样 9 个分子、同样的精确 Lanczos）：

  | 起点 | 保真度（中位数） | 追平 CCSD 需要的向量数 | 到化学精度需要的向量数 | 3 个向量时的误差 | 5 个向量时的误差 |
  |:--|--:|--:|--:|--:|--:|
  | Hartree–Fock | 0.839 | 5 | 7 | 20.8 mHa | 4.70 mHa |
  | 预训练网络（GRPO 之前） | 0.923 | 4 | 6 | 7.0 mHa | 1.81 mHa |
  | 逐分子振幅拟合（紫线） | 0.926 | 4 | 5 | 6.7 mHa | 1.38 mHa |
  | 网络 + GRPO（蓝线） | 0.942 | 3 | 5 | 5.3 mHa | 1.26 mHa |

  * GRPO 在 **9 个分子上全部**降低了 3 个向量和 5 个向量时的 Krylov 误差，中位数降低约四分之一（3 个向量时，GRPO 前的误差是 GRPO 后的 1.30 倍）。
  * 两个门槛上都省 1 个向量（追平 CCSD 4→3，化学精度 6→5）。
  * 大头收益仍是“把 HF 换成一个好的 LUCJ 起点”（省 1–2 个向量，误差降到三分之一），GRPO 在此基础上再省 1 个。
  * 注意：GRPO 第一段用这 9 个分子挑过 checkpoint，所以 GRPO 的这部分优势可能偏乐观一点；预训练网络没有在它们上面做过选择。

## 9. 能不能直接对 Krylov 能量做 finetune？

* **可行**：GRPO 只要一个标量奖励，$K$ 维 Krylov 能量就是标量。精确态向量下大约需要 $K$ 次 $H$ 作用，成本约是能量奖励的 $K$ 倍，15–18 轨道可以直接做；29 轨道要在 MPS 上反复乘 $H$，贵很多也没那么准。
* **有道理**：能量奖励按激发能惩罚混进来的激发态成分，高能成分罚得最重；但 Krylov 最容易滤掉高能成分，最难滤的是低能激发态。针对 Krylov 训练会把重点转向压低低能激发态。
* **额外好处**：算它不需要精确基态（不像 fidelity 或 Brandon 的 HF 振幅指标）。
* **更进一步**：用真机会跑的版本当奖励（固定 $K$、时间演化、有限 shots），直接优化端到端结果。我们还没做过。
* **12 月 12 日做了一个相近的实验**：用精确梯度直接对 LUCJ 能量微调（见第六部分第 6 节）。能量涨了 1.7 个点，但保真度几乎没变，追平 CCSD 仍要 3 个向量。
* **12 月 14 日直接对 2 向量 Krylov 能量做了微调**（见第七部分第 8 节）：结果和能量微调差不多，追平 CCSD 还是 3 个向量。

## 10. 必须主动说明的数据边界

1. **底栏 9 个 FCI 分子不是干净的测试集**：它们本身从没进过训练集，也没进过预训练；但 GRPO 第一段用它们当验证集挑 checkpoint，第二段的训练集里有其中 3 个反应的反应物构型。网络在这 9 个分子上的数字可能偏乐观；HF、Lin、逐分子拟合这些基线不受影响。
2. **右栏 29 轨道的 24 个测试构型**：从没用于能量微调和模型选择，但其中 23 个在只拟合 $t_2$、不看能量的预训练数据里。所以可以说 “never used for energy fine-tuning or model selection”，不要说 “completely unseen”。
3. **为什么没法另找一个干净的 FCI 测试集**：Transition1x 里 15–18 轨道一共只有 28 个反应，每一个都出现在某个 GRPO 训练或验证列表里；预训练又覆盖了除 171 个分子以外的全部数据。真正干净的测试只能靠两条路：重训 GRPO（去掉这几个反应的兄弟构型、不用这 9 个挑 checkpoint）再测，或者从数据集外找新的小分子反应。

---

# 第六部分：后续实验——预训练之上还要不要做 RL？（12 月 11–12 日）

> 起因：Leo Zhou 问 GRPO 到底有没有用（第五部分第 8 题）之后，我们追问了一个更根本的问题：在预训练网络之上，RL 还值不值得做？能不能换成更便宜、更直接的办法？下面三个实验都在底栏那 9 个 FCI 分子和右栏 29 轨道的 24 个测试分子上验收。
>
> 相关代码：上限实验 `ccsd_amplitudes/pretrain/followups/qsd_ceiling.py`；SFT `ccsd_amplitudes/pretrain/rl/sft_slot.py`；精确梯度微调 `ccsd_amplitudes/pretrain/rl/gradft_slot.py`；全部数字汇总在 `ccsd_amplitudes/pretrain/opt_true/results/followups/gradft/summary.json`。

## 1. 先说结论

* **按能量微调必须在目标尺寸上做。** 29 轨道上唯一有效的，还是直接在 29 轨道上做的 GRPO（第五部分第 7 题的第 3 段）。
* **三个替代方案都没有通过验收：**
  * 用优化好的参数做监督学习（bootstrapping + SFT）：没见过的分子掉 12–16 个点。
  * 精确梯度能量微调：15–17 轨道的分子涨 1.7–3.8 个点，但 29 轨道反而掉 1.2 个点；Krylov 需要的向量数没变。
  * Tilted sampling：从 GRPO 日志估算最多涨约 1 个点，不值得跑。
* **在能算精确梯度的尺寸上（18 轨道以内），测试时直接优化最强**：从网络输出出发跑 10 步 L-BFGS，恢复率就从 68.8% 到 80.4%，比任何训练上的改进都大。
* **英文一句话**：*“Energy fine-tuning has to happen at the target size. Exact-gradient fine-tuning on 15–16-orbital molecules helps molecules up to 17 orbitals by 2 to 4 points but costs 1.2 points at 29 orbitals, and supervised learning on optimized parameters fails outright. Where exact gradients exist, a few steps of test-time optimization beat any amount of extra training.”*

## 2. 先把几个新名词讲清楚

* **SFT（supervised fine-tuning，监督微调）**：给每个训练分子准备一份“标准答案参数”，让网络的输出去逼近它（最小化参数差的平方）。和 GRPO 的区别：GRPO 只告诉网络“这次输出的能量好不好”，SFT 直接告诉它“应该输出哪组数”。
* **Bootstrapping（自举）**：标准答案不是外面给的，而是从网络自己的输出出发，用经典优化器精修出来的；网络再去学这些精修结果。
* **L-BFGS**：一种经典的数值优化算法。每一步要用到能量和能量对参数的导数（梯度），比随机试探高效得多。
* **精确梯度（伴随法）**：能量对几百个电路参数的导数，做一次正向计算、再做一次反向计算就能全部精确得到，不用对每个参数分别试探。前提是 GPU 能放下完整态向量，所以只能做到 18 轨道；29 轨道的能量靠张量网络算，拿不到梯度。
* **Tilted sampling / best-of-N**：在网络输出附近随机撒 N 组参数，各算一次能量，留下最好的那组。
* **Checkpoint、验证集、测试集**：训练过程中每隔一段存一次模型（checkpoint）；用验证集挑哪个 checkpoint 最好；测试集只在最后用一次，用来报成绩。用哪组分子挑模型，那组分子上的成绩就会偏乐观，所以两者必须分开。
* **标准误（± 后面的数）**：平均差值的不确定度。差值超过标准误的 3 倍，基本可以认为不是偶然。

## 3. 实验一：上限实验——网络做到完美，能多省几个 Krylov 向量？

**做法**：9 个 FCI 分子上，从 GRPO 网络的输出出发，每个分子单独跑 300 步 L-BFGS 精确优化，再拿优化后的态跑 Krylov。这相当于“网络能直接输出每个分子的最优参数”时的极限。

| 起点 | 能量恢复率 | 保真度（中位数） | 追平 CCSD 需要的向量数 | 到化学精度需要的向量数 | 3 个向量时的误差 | 5 个向量时的误差 |
|:--|--:|--:|--:|--:|--:|--:|
| Hartree–Fock | 0% | 0.839 | 5 | 7 | 20.8 mHa | 4.70 mHa |
| 预训练网络 | 59.4% | 0.923 | 4 | 6 | 7.0 mHa | 1.81 mHa |
| 网络 + GRPO | 70.3% | 0.942 | 3 | 5 | 5.3 mHa | 1.26 mHa |
| 逐分子精确优化（上限） | 约 85% | 0.972 | 2 | 4 | 2.3 mHa | 0.50 mHa |

* 预训练、GRPO、“完美网络”三步，每一步大约都省 1 个向量。
* 从 GRPO 网络出发和从逐分子拟合出发，L-BFGS 收敛到同一个态（保真度都是 0.972），说明“最优参数”是一个明确、可学的目标。
* 这就定下了后面两个实验的验收标准：**9 个分子上，追平 CCSD 从 3 个向量推到 2 个；29 轨道测试集上，能量超过 66.5%。**

## 4. 为什么没跑 tilted sampling

* GRPO 训练时本来就在网络输出附近撒点：每组 8 个扰动样本，组内奖励的标准差只有 0.44–0.68 个点。按这个分布，8 个里挑最好的，期望只比平均高 0.6–1 个点。
* 对比：用精确梯度精修，前 10 步每步就涨 1.2–2.7 个点。
* 原因：参数有几百到上千维，随机撒的点几乎都落在“没变好”的方向上。Best-of-N 适合离散选择（左栏“验前 5 名排布”就很有效），不适合连续的角度。

## 5. 实验二：bootstrapping + SFT——失败

* **做法**：15 个 15–16 轨道的训练分子，每个从网络自己的输出出发跑 60 步 L-BFGS，恢复率平均从 70.2% 精修到 85.2%，当作标准答案；网络用 SFT 去学这些参数，试了两个学习率。
* **结果**（同样 9 个 FCI 分子）：GRPO 网络是 70.3%，SFT 之后是 54.5% 和 58.3%，**9 个分子全部变差**。3 个训练分子上也只从 72.0% 涨到 73.9%，远没学到老师的 85%。
* **为什么失败**：参数空间里差得少，不等于能量低。能量对某些参数方向极其敏感，偏一点点能量就坏很多；对另一些方向几乎不敏感。按参数差的平方去学，网络会把力气平均花在所有方向上，敏感方向上剩下的小误差就把能量毁了。
* 所以 SFT 只做了试点，没有放大。

## 6. 实验三：精确梯度能量微调——小分子有效，29 轨道变差

**做法**：不再让网络学“参数”，直接让它学“能量”。对每个训练分子，GPU 用伴随法精确算出能量对电路参数的梯度，再沿着网络反传回去更新网络。相当于没有噪声的 GRPO。

* 起点：poster 用的最终 GRPO 模型 `rl4n29f`。
* 训练集：18 个 15–16 轨道分子（去掉了 3 个和 FCI 分子属于同一反应的反应物构型）。
* 100 步，每步 6 个分子，6 张 GPU 跑了约 50 分钟。
* 挑 checkpoint 的规则在看测试结果之前就定好了：17 轨道验证集上平均分最高的那一步。结果是第 100 步。

**17 轨道验证集**（12 个 C2HNO 构型，这个分子式训练时没见过；其中 4 个反应物其实是同一个结构，所以是 9 个不同的结构）：

| 训练步数 | 0 | 20 | 50 | 100 |
|:--|--:|--:|--:|--:|
| 平均恢复率 | 68.4% | 70.6% | 71.4% | 72.2% |
| 比第 0 步提高的构型数 | — | 12/12 | 12/12 | 12/12 |

到第 100 步还在缓慢上涨。SFT 在没见过的分子上掉 12–16 个点，这是第一次在没见过的分子上稳定涨分。

**9 个 FCI 分子**：恢复率平均从 70.3% 涨到 71.9%，9 个里 6 个提高。

* 训练集里有的分子式涨得多，尤其是过渡态：C2H4O 的两个过渡态各涨约 4 个点。
* 训练集里没有的 C3H4 涨得少：产物 +1.0，反应物不变，过渡态 −0.9。
* Krylov 几乎没动：

| 起点 | 保真度（中位数） | 追平 CCSD 需要的向量数 | 到化学精度需要的向量数 | 2 个向量时，误差是 CCSD 误差的几倍 | 3 个向量时的误差 |
|:--|--:|--:|--:|--:|--:|
| 网络 + GRPO | 0.942 | 3 | 5 | 2.02 | 5.3 mHa |
| + 精确梯度微调 | 0.947 | 3 | 5 | 1.68 | 4.9 mHa |
| 逐分子精确优化（上限） | 0.972 | 2 | 4 | 0.87 | 2.3 mHa |

“追平 CCSD 只要 2 个向量”，要求 2 个向量时这个倍数降到 1 以下（9 个分子取中位数）。微调后是 1.68，连每个分子单独优化 300 步也才 0.87。也就是说，这条标准要求网络直接输出接近收敛的参数，恢复率要从约 70% 涨到约 85%，不是多训几步能补上的。

**29 轨道**（张量网络 $\chi = 256$，和 poster 同一个引擎）：

| 模型 | 测试集（24 个） | 验证集（20 个） |
|:--|--:|--:|
| 逐分子拟合（label） | 60.4% | 57.2% |
| 预训练网络 | 54.5% | 53.8% |
| 只在 15–18 轨道上做 RL（`rl4L`） | 64.7% | 63.7% |
| 再加 29 轨道 GRPO（`rl4n29f`，poster 用的模型） | **66.5%** | 65.5% |
| 再加小分子精确梯度微调 | 65.3% | 64.9% |

* 测试集平均 −1.19 ± 0.28 个点，24 个里只有 4 个提高；过渡态掉得最多（−1.8）。验证集方向一样（−0.58 ± 0.38）。
* 65.3% 正好落在 `rl4L` 和 `rl4n29f` 之间：小分子微调大约抹掉了 29 轨道 GRPO 那一段增益的三分之二。合理的解释是，15–16 轨道的梯度把网络拉回小分子的最优方向，冲掉了它专门为 29 轨道学到的调整。这是解释，没有单独验证过。
* 对比：当初从预训练网络出发做小分子 RL，迁移到 29 轨道涨了 10.2 个点；但从已经在 29 轨道上调好的模型出发，再做小分子训练就是负迁移。

**对照检查**（保证上面是同口径比较）：

* 用同一套流程重建第 0 步的 9 个 FCI 态，保真度和能量都和存档的 `rl4n29f` 完全一致。
* 29 轨道重算了 4 个分子，和存档值相差不超过 0.03 个点。

**局限**：只跑了一个学习率（$3\times10^{-5}$）、一个随机种子、100 步；没试过把小分子精确梯度和 29 轨道 GRPO 混在一起训练。

## 7. 被问到“RL 到底有没有用”时怎么答

1. **有用，但要在目标尺寸上做。** 网络能超过逐分子拟合，全靠按能量做的微调；29 轨道上起作用的是 29 轨道上的 GRPO。
2. **更便宜的替代方案都试过了**：用优化好的参数做监督学习会崩；精确梯度只在能算梯度的小分子上有效，迁移不到 29 轨道；随机撒点最多涨 1 个点。
3. **RL 不可替代的地方**：目标没有梯度的时候，比如 29 轨道的张量网络能量、QSCI 能量、真机上带噪声的 Krylov 估计。
4. **小分子上最强的是测试时优化**：几分钟 GPU 就能到上限；但这些分子经典 FCI 也能解，本来就用不着量子计算机。网络一次前向的价值在大分子上。

* **英文一句话**：*“RL is useful, but it has to be done at the target size. We tried the cheaper alternatives: supervised learning on optimized parameters collapses on held-out molecules, exact-gradient fine-tuning on small molecules does not transfer to 29 orbitals, and best-of-N sampling gains at most a point. RL remains the tool where the objective has no gradient, such as tensor-network energies, QSCI, or noisy Krylov estimates on hardware.”*

---

# 第七部分：从 QSD 角度补的实验（12 月 13–14 日）

> 起因：我们的目标一直是 QSD（量子子空间对角化），poster 底栏也是按这个写的。这一部分把 QSD 角度还缺的东西补上：带采样噪声的时间演化 Krylov、门数账、17 轨道的 FCI 分子、NOQE，另外试了直接拿 Krylov 能量当训练目标。
>
> 代码都在 `ccsd_amplitudes/pretrain/followups/`：GPU 上的 FCI 空间计算 `fci_gpu.py` / `qsd_gpu.py`，时间演化加噪声 `qsd_realtime.py`，门数 `qsd_resources.py`，NOQE `noqe.py` / `noqe_opt.py`；Krylov 能量训练 `ccsd_amplitudes/pretrain/rl/gradft_slot.py --objective krylov2`。结果在 `ccsd_amplitudes/pretrain/opt_true/results/followups/` 下同名目录里。

## 1. 先说结论

* **起点越好，Krylov 越抗噪声。** 没有噪声时，网络起点比 HF 省 2 个向量（追平 CCSD 3 个对 5 个）。加上采样噪声以后差距变大：噪声 $10^{-5}$ 时 HF 在 10 个向量内追不上 CCSD，网络 5 个就够；噪声 $10^{-4}$ 时 HF 和逐分子拟合都追不上，网络 9 个；噪声 $10^{-3}$ 时谁都追不上，但网络的误差不到 HF 的一半。
* **省掉的向量很值钱。** 一步时间演化（Trotter 步）要 7.4 万到 16 万个双比特门，整个 LUCJ 起点只要 1,400 个。
* **17 轨道（34 比特）的 4 个过渡态上结论一样**：HF 5 个向量、网络 3 个、逐分子优化的上限 2 个；到化学精度 HF 8 个都不够，网络 6 个。加噪声以后差距同样变大。
* **NOQE 本身有潜力，缺的是好的激发参考态。** 激发参考态的关联电路如果直接从 CCSD/MP2 振幅来，NOQE 只比单个 LUCJ 好 2 mHa 左右；但把各个参考态的关联电路针对 NOQE 能量优化以后，4 个过渡态的误差中位数从 CCSD 的 6.9 倍降到 2.0 倍，比单个 LUCJ 优化到收敛（3.8 倍）好将近一倍，而且不需要时间演化。但直接拿 NOQE 能量训练网络（12 月 15 日）没有成功：学到的激发参考态关联电路推广不到新分子。
* **直接拿 2 向量 Krylov 能量训练网络**：没见过的分子上 2 向量能量涨了约 1 个点，但 9 个 FCI 分子追平 CCSD 仍要 3 个向量；29 轨道测试集 66.1%（GRPO 模型 66.5%）。

## 2. 新名词

* **时间演化 Krylov（实时 Krylov）**：真机上没法直接作用 $H^k$（$H$ 不是幺正的），所以用时间演化电路 $e^{-iHk\Delta t}$ 生成 Krylov 向量。每多一个向量，就要多一条演化时间更长、更深的电路。poster 上用的是理想版（$H^k$，Lanczos）；这一部分用的是真机版，并且加了采样噪声。
* **采样噪声、shots**：量子计算机测一个矩阵元要重复测很多次（shots）取平均，$N$ 次的统计误差大约是 $1/\sqrt{N}$。这里的噪声大小 $\varepsilon$ 是相对误差，$\varepsilon = 10^{-3}$ 大约相当于每个重叠矩阵元测 $2\times10^{6}$ 次（哈密顿量矩阵元还要更多）。
* **Trotter 步**：把 $e^{-iH\Delta t}$ 拆成一串能直接做的门；一步就是一组这样的门。步数越多越准，也越深。
* **CX 门**：最常用的双比特门。真机上错误主要来自双比特门，所以数 CX 门大致就是在数成本。
* **NOQE**（nonorthogonal quantum eigensolver，非正交量子本征求解器）：选几个不同的参考行列式，每个配一个 LUCJ 关联电路，得到几个“关联参考态”；在量子计算机上测它们两两之间的重叠和哈密顿量矩阵元，再在经典电脑上解一个小的广义本征值问题。不需要时间演化，也不需要变分优化循环。
* **激发参考态**：和 HF 不同的另一个闭壳层行列式，这里取“两个电子一起从占据轨道跳到空轨道”的那几个（成对双激发），按 CCSD 振幅大小挑最重要的 3 个。
* **NOCI**：只用这几个裸行列式（不加关联电路）的同一套计算，作为最低基线。

## 3. 新工具：GPU 上的精确 FCI 空间计算

* 把项目里已有的 GPU $H\psi$（原来只用于算梯度）改成双精度，一次 Lanczos 就能同时得到：精确 FCI 能量、起点和精确基态的重叠（保真度）、理想 Krylov 曲线、时间演化 Krylov 需要的全部矩阵元。
* 核对过：$H\psi$ 和 PySCF 相对误差 $5\times10^{-16}$；FCI 能量和以前的 CPU 结果差 $10^{-8}$ mHa；保真度完全一致。16 轨道一次 80 步的 Lanczos 约 3 分钟（原来 CPU 上约 1 小时），17 轨道也能做了。

## 4. 带采样噪声的时间演化 Krylov（9 个 FCI 分子）

数字是“追平 CCSD 需要的向量数”（9 个分子的误差中位数不超过 CCSD 误差）；10 个向量内追不上的写“追不上”，括号里是 10 个向量内能达到的最小误差是 CCSD 误差的几倍。

| 噪声 $\varepsilon$ | HF | 逐分子拟合（label） | 网络 + GRPO | + 能量微调 | 逐分子优化（上限） |
|:--|:--|:--|:--|:--|:--|
| 0（无噪声） | 5 | 4 | 3 | 3 | 2 |
| $10^{-6}$ | 10 | 7 | 4 | 4 | 2 |
| $10^{-5}$ | 追不上（1.41） | 9 | 5 | 5 | 2 |
| $10^{-4}$ | 追不上（2.42） | 追不上（1.17） | 9 | 9 | 4 |
| $10^{-3}$ | 追不上（3.96） | 追不上（2.83） | 追不上（1.94） | 追不上（1.59） | 追不上（1.14） |
| $10^{-2}$ | 追不上（7.29） | 追不上（7.92） | 追不上（6.30） | 追不上（5.62） | 追不上（4.05） |

* **为什么差距会变大**：噪声会把基态信号淹没，起点和基态的重叠越大，信号越强；向量越少，噪声被放大得越少。这和 Epperly–Lin–Nakatsukasa 的误差上界说的一致（第五部分第 6 题）。
* **局限**：假设时间演化是精确的（没有 Trotter 误差）；噪声模型是对每个矩阵元加高斯噪声，哈密顿量矩阵元的噪声按谱宽度的一半缩放；“最小误差”是事后挑最好的向量数。

## 5. 门数账

| 分子（量子比特） | LUCJ 起点（CX 门 / CX 深度） | 一个 Trotter 步，DF 秩 50 左右 | 一个 Trotter 步，DF 秩约 100 |
|:--|--:|--:|--:|
| C2H4O 过渡态（32） | 1,396 / 106 | 74,080 / 6,532 | 162,498 / 14,422 |
| C3H4 过渡态（32） | 1,400 / 106 | 77,024 / 6,792 | 153,238 / 13,544 |
| C2H3N 产物（30） | 1,236 / 100 | 65,984 / 6,048 | 107,978 / 10,224 |

* **怎么读**：DF（双因子分解）是把哈密顿量拆成可以直接做的门的一种标准方法，秩越高越准，门越多。LUCJ 是方格连接、不需要 SWAP；Trotter 步的相位部分要全连接，所以表里的数是下限。
* **净账**：从 5 个向量降到 3 个，省掉的是演化时间最长的两条电路，最深的一条至少少 2 个 Trotter 步（15 万到 32 万个 CX 门）；LUCJ 起点每条电路只多 1,400 个。哪怕在没有噪声的容错量子计算机上，这笔账也是赚的。

## 6. 17 轨道的 FCI 分子（34 比特，C2HNO 的 4 个过渡态）

| 起点 | 保真度（中位数） | 追平 CCSD 需要的向量数 | 到化学精度需要的向量数 | 噪声 $10^{-5}$ 时追平 CCSD | 噪声 $10^{-3}$ 时最小误差 |
|:--|--:|--:|--:|:--|--:|
| Hartree–Fock | 0.779 | 5 | 8 个不够 | 追不上 | 3.51 |
| 逐分子拟合（label） | 0.874 | 3 | 7 | 7 | 1.99 |
| 预训练网络 | 0.861 | 4 | 8 | 9 | 2.39 |
| 网络 + GRPO | 0.910 | 3 | 6 | 6 | 1.38 |
| 逐分子优化（上限） | 0.951 | 2 | 5 | 2 | 0.94 |

* 这 4 个过渡态以前没有 FCI，是用新的 GPU 工具第一次算出来的（每个起点一次 100 步 Lanczos）。
* 17 轨道上逐分子拟合离网络更近一些（保真度 0.874 对 0.910），但到化学精度和有噪声时，网络仍然明显更好。
* **要说明的**：GRPO 第二段用这批 C2HNO 分子挑过 checkpoint，所以网络这几行可能偏乐观；HF、逐分子拟合不受影响。

## 7. NOQE

**做法**（9 个 FCI 分子）：参考态 = HF + 3 个成对双激发行列式。每个激发参考态先在自己的轨道顺序下做 CCSD（不收敛就用 MP2 振幅，27 个里只有 4 个 CCSD 收敛），再拟合 LUCJ 关联电路（和 label 同一套设置）；HF 参考态的关联电路分别用网络、逐分子拟合等，比较谁做出来的 NOQE 好。全部在 FCI 空间里精确计算。

| HF 参考态用的关联电路 | 单个 LUCJ | NOQE（2 个参考态） | NOQE（4 个参考态） |
|:--|--:|--:|--:|
| 只用裸行列式（NOCI，4 个） | 29.58（HF） | — | 25.26 |
| Lin 的截断起点 | 26.17 | 22.82 | 20.95 |
| 逐分子拟合（label） | 14.34 | 12.81 | 12.80 |
| 网络 + GRPO | 10.71 | 10.20 | 10.19 |
| 逐分子优化（上限） | 4.82 | 4.81 | 4.80 |

（数字是误差是 CCSD 误差的几倍，9 个分子取中位数。）

* **这样做出来的 NOQE 几乎不比单个 LUCJ 好**：网络起点只多 2 mHa 左右，误差仍是 CCSD 的 10 倍。原因是激发参考态的关联电路很差（它们的能量比 HF 还高 0.4–1.9 Hartree）。
* **NOQE 本身的潜力**：在 4 个过渡态上，从上面的 NOQE（HF 参考态用网络输出）出发，把 4 个参考态的关联电路一起针对 NOQE 能量优化（150 步 L-BFGS，还没完全收敛）：

  | 过渡态 | NOQE（CCSD/MP2 关联电路） | NOQE（优化后） | 单个 LUCJ 优化到收敛 |
  |:--|--:|--:|--:|
  | C2H4O_rxn0724_TS | 10.19 | 2.29 | 4.82 |
  | C3H4_rxn2391_TS | 6.15 | 2.09 | 3.70 |
  | C2H3N_rxn2858_TS | 6.83 | 1.45 | 3.28 |
  | C2H4O_rxn2507_TS | 6.97 | 1.87 | 3.91 |
  | 中位数 | 6.90 | 1.98 | 3.81 |

  在 C2H4O_rxn0724_TS 上，只优化 3 个激发参考态、HF 参考态保持网络输出，也能降到 3.31 倍。
* **结论**：NOQE 的空间主要在激发参考态的关联电路上；网络现在的输出已经是不错的 HF 参考态。优化后的 NOQE 仍在 CCSD 的 1.5–2.3 倍，没追平 CCSD；Krylov 用 3 个向量就能追平，但要深得多的电路。

## 8. 直接拿 Krylov 能量当训练目标

* **做法**：训练目标换成 2 向量 Krylov 能量 $E_2$（$\{\psi, H\psi\}$ 张成的空间里的最低本征值），用伴随法算精确梯度（和有限差分对到 $10^{-8}$），其余设置和能量微调完全一样：从 GRPO 模型出发、18 个 15–16 轨道分子、100 步。
* **挑 checkpoint**：在 9 个 C2HNO 结构上看 $E_2$ 的恢复率；单个分子“2 个向量追平 CCSD”等价于 $E_2$ 低于 CCSD 能量，所以不需要 FCI。第 70 步最好：中位数 97.0% → 97.9%，但 9 个里一个都没有低于 CCSD。

| 起点 | 保真度（中位数） | 2 个向量时误差是 CCSD 误差的几倍 | 追平 CCSD 需要的向量数 | 到化学精度需要的向量数 |
|:--|--:|--:|--:|--:|
| 网络 + GRPO | 0.942 | 2.02 | 3 | 5 |
| + 能量微调 | 0.947 | 1.68 | 3 | 5 |
| + Krylov 能量微调 | 0.947 | 1.80 | 3 | 5 |
| 逐分子优化（上限） | 0.972 | 0.87 | 2 | 4 |

* 有噪声时 Krylov 能量微调略好一点：噪声 $10^{-4}$ 时 8 个向量追平 CCSD（GRPO 模型 9 个）。
* 29 轨道：测试集 66.50% → 66.11%（−0.39 ± 0.21，24 个里 9 个提高），验证集 65.45% → 65.88%（+0.42 ± 0.20）。比能量微调伤得少，但没超过 66.5%。

## 9. 直接拿 NOQE 能量当训练目标（12 月 15 日）

* **有空间**：上面的优化说明，针对 NOQE 能量调好的关联电路能把误差从 CCSD 的 6.9 倍降到 2.0 倍（4 个过渡态的中位数），其中大部分来自激发参考态。
* **怎么让网络给激发参考态出关联电路**：化学坐标架是把固定的、由几何定义的杂化轨道写在分子轨道基下。换一个激发参考态只是把分子轨道重新排序，坐标架的行跟着换就行，其余特征都不变；t2、t1 用激发参考态自己的（CCSD，不收敛就用 MP2）。所以网络不用改结构就能读激发参考态。核对过：用原来的顺序和振幅喂进去，输出和基态完全一样；NOQE 的梯度和有限差分对到 7 位。
* **训练**：和前两次微调一样的 18 个分子、100 步；每个分子 4 个参考态（HF + 3 个激发），损失就是 NOQE 能量。代码 `ccsd_amplitudes/pretrain/rl/noqe_ft.py`。

| 版本 | 9 个 FCI 分子（中位数） | 其中 4 个过渡态 |
|:--|--:|--:|
| 单个 LUCJ（网络 + GRPO） | 10.71 | 7.08 |
| NOQE，激发参考态用 CCSD/MP2 拟合 | 10.19 | 6.90 |
| NOQE，所有参考态都用网络（没训练） | 10.52 | 6.99 |
| NOQE，所有参考态一起训练（第 90 步） | 9.41 | 6.47 |
| NOQE，HF 参考态固定、只训练激发参考态（第 20 步） | 10.46 | 7.06 |
| NOQE，每个分子单独优化（上限） | — | 1.98 |

（数字是误差是 CCSD 误差的几倍；挑 checkpoint 用的是 9 个 C2HNO 结构，和 Krylov 训练那次一样。）

* **一起训练**：涨的几乎全是 HF 参考态本身（只看单个 LUCJ 也从 10.71 降到 9.51），相当于又做了一次能量微调；激发参考态的贡献反而从 0.5 个点降到 0.3 个点。原因是激发参考态在 NOQE 里的权重只有 0.03 左右，它们的梯度被 HF 参考态淹没了。
* **固定 HF 参考态、只训练激发参考态**：训练分子上激发参考态的贡献从 0.7 个点涨到 1.9 个点；但没见过的 17 轨道分子上反而从 0.58 降到 0.42（加大学习率再训 45 步也一样），9 个 FCI 分子上也没有改善。学到的是训练分子特有的东西，推广不出去，和 SFT 那次的失败很像。
* **结论**：NOQE 的空间是真的（每个分子单独优化能到 2 倍），但用现在 18 个分子的数据，网络学不会给激发参考态出“互补”的关联电路。要继续做，需要多得多的训练分子（12 轨道以下精确计算很便宜，可以上千个），或者换一种更好的激发参考态描述。对 poster 和文章来说，QSD 的主线仍然是 Krylov。

## 10. 被问到时怎么答

* **“好的起点到真机上还有用吗？”** *“Under sampling noise the advantage grows. With exact time evolution and Gaussian noise on the Krylov matrices, Hartree–Fock no longer reaches CCSD within ten vectors at a relative noise of 1e-5, while our start needs five; at 1e-3 nothing reaches CCSD, but our error is half of Hartree–Fock's.”*
* **“LUCJ 准备态本身不也要门吗？”** *“About 1,400 two-qubit gates, against 74,000 to 162,000 for a single double-factorized Trotter step of the same molecule. Saving two Krylov vectors removes at least two Trotter steps from the deepest circuit.”*
* **“NOQE 呢？”** *“With references correlated by CCSD or MP2 amplitudes, NOQE barely improves on the single LUCJ state. Optimizing the references' correlators for the NOQE energy cuts the error from about seven to two times the CCSD error (median of four transition states), against 3.8 for the best single LUCJ state. Training our network on the NOQE energy did not generalize yet: the learned excited-reference correlators help the training molecules but not new ones.”*

## 11. 数据边界

1. 9 个 FCI 分子在 GRPO 第一段、17 轨道的 C2HNO 在 GRPO 第二段都用来挑过 checkpoint；HF、逐分子拟合、Lin 的起点不受影响。
2. 时间演化假设精确（没有 Trotter 误差），噪声是简化模型。
3. NOQE 的优化只做了 4 个过渡态，150 步还没完全收敛；激发参考态只试了成对双激发。
4. NOQE 训练只有 18 个训练分子、一个随机种子。

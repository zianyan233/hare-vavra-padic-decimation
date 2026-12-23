# Hare–Vávra (2024) §8 两个公开问题的数学说明

本文简要说明论文 [`paper/main.pdf`](main.pdf) 的研究问题、核心结论、证明思路与已有文献边界。

## 1. 原始公开问题（以正式发表版本为准）

来源：Kevin George Hare 与 Tomáš Vávra，*Self-similar sets and self-similar measures in the $p$-adics*，*J. Fractal Geom.* **11** (2024), 247–287（DOI `10.4171/JFG/154`）。

在 §8（第 284–285 页），作者提出了两个**未编号的开放结构分类问题**：
1. **最大抽样维数问题（Q1）**：在什么更一般的条件下，$p$-adic path set fractal 的数字抽样 $\psi_{j,k}(K)$ 能够达到最大 Hausdorff 维数？（强化正式版 §7 Theorem 7.1 的互素返回长度条件。）
2. **抽样自相似性问题（Q2）**：在什么条件下，$p$-adic 自相似集的数字抽样仍然是 $p$-adic 自相似集？

*(注：arXiv 预印本 `2307.07375` 将抽样放在 §6 且仅讨论条件 (C) 集合的唯一本原类；正式发表版改为 §7 并推广到一般 path set 的 NDFA。)*

## 2. 与已有文献的边界

- **已有结论**：path set 在 $\psi_{j,k}$ 下的封闭性、弱移位不变性、修改版 $k$ 次幂表示、全抽样族 $\mathfrak{D}(\mathcal{P})$ 的有限性，以及右确定表示的统一状态上界 $2^{m+1}-1$（Abram–Lagarias 2014，Abram–Lagarias–Slonim 2021）。
- **本文新增内容**：上述文献未研究抽样 Hausdorff 维数精确公式或 $p$-adic 自相似性分类；本文给出以下精确公式、结构刻画、有限判据与反例。

## 3. 论文主定理与证明思想

1. **Theorem 3.1（精确相位维数公式，完整解答 Q1）**：
   丢弃不可达顶点后，对每个含圈强连通分量 $L$（周期 $h_L$），按相位类 $C_0,\dots,C_{h_L-1}$ 计算离开相位 $i$ 的内部数字集 $E_{L,i}$ 与入口相位偏移集合 $B_L$。对所有 $j \ge 0$ 及所有 $k \ge k_0(G)$（仅依赖于图、与偏移量 $j$ 无关），$\dim_{\mathrm{H},p}\psi_{j,k}(K)$ 精确等于各 $(L, b)$ 上同余于 $j+b \pmod{\gcd(k,h_L)}$ 的相位之 $\log_p |E_{L,i}|$ 平均值最大值。彻底移除了 HV24 Theorem 7.1 的互素返回长度假设。
2. **Theorem 3.4（小步长有限禁字判据）**：
   对任意固定 $j \ge 0$ 和 $k \ge 1$，取 $L$ 内保留首数字的 $k$ 步图 $H_{L,k}$ 与可在时刻 $j+nk$（$n \ge 0$）到达的顶点集 $S_L$。在字母表 $E(L)$ 上做子集构造：最大维数等价于空集 $\emptyset$ 不可达。
3. **Theorem 4.1 & Remark 4.2（有限模覆盖数充要条件）**：
   严格区分四类压缩映射。对允许常值映射（$a=0$）的 HV24 第 247 页字面定义，自相似等价于 $\sup_n h_n < \infty$；对单射线性压缩（$a \ne 0$），非单点集合自相似等价于“无孤立点且 $\sup_n h_n < \infty$”，且上确界等于最小映射数（Remark 4.2 给出 $\{0\} \cup (1+2\mathbb{Z}_2)$ 等孤立点反例）。该定理本质上是射影极限/紧致性刻画，不直接构成映射数无界时的一般终止算法。
4. **Theorem 4.3 & 4.4（饱和进位安全自动机与固定重数判定）**：
   对非单点 path set，进位在 $\{-1,0,1\}$（按符号落在 $\{0,1\}$ 或 $\{-1,0\}$）内闭合并自动保证有限状态；因此任意 $\mathbb{Z}_p$ 平移的带符号自相似自动推出有理平移并满足条件 (C)。将固定时钟替换为永久激活开关（并要求可达圈位于全激活层 $\sigma = 1^N$ 内），即可判定是否存在至多/恰好 $N$ 个映射的条件 (C) 表示（指数 $m_i \ge 1$ 未知；Remark 4.5 以 $\{0\} \cup \{3^k\}$ 检验 $\sigma = 1^N$ 约束的必要性）。
5. **Lemma 5.1 & Theorem 5.3（仿射刚性与 $A_0 + p^L C_D$ 有限圈判据）**：
   当 $p \ge 3$、$D \subseteq \{0,\dots,p-1\}$ 且 $2 \le |D| < p$ 时，$u C_D + c \subseteq C_D$ 强制 $u = +1, c = 0$ 或 $u = -1$（且要求普通整数对称 $\min D + \max D - D = D$）。据此，标记可由普通整数平移 $b + \varepsilon A_0 \subseteq D^L$ 覆盖的块后，自相似（无论是否允许任意单位斜率或常值映射）当且仅当未标记字的 de Bruijn 图无圈。Example 5.4 给出 $p=3, K=2+C_{\{0,1\}}$ 的严格非自相似最大维数抽样反例；Example 5.5 给出 $p=5, D=\{0,1,3\}$ 仅模 $5$ 对称而非普通对称的陷阱反例。
6. **Theorem 6.2 & Remark 6.3（傅里叶衰减算术抽样，自包含）**：
   仅使用有限群 $\mathbb{Z}/p^N\mathbb{Z}$ 上的离散傅里叶反演与分块 $\ell^1$ 估计，证明对任何满足 $|\widehat{\mu}(h/p^n)| \le C p^{-\delta n}$（$\delta > 0, p \nmid h$）的 Borel 概率测度，当 $k \ge k_0(\mu)$ 时对所有 $j \ge 0$ 都有 $\psi_{j,k}(\operatorname{supp}\mu) = A_j + p\mathbb{Z}_p$，具连续 Haar 密度、维数 $1$ 并满足条件 (C)（Remark 6.3 给出 $\delta = 0$ 反例）。

## 4. 独立精确计算验证

脚本：[`verification/verify_hare_vavra.py`](../verification/verify_hare_vavra.py)（纯标准库，零浮点，耗时约 `0.72s`），详见 [`verification/CERTIFICATES.md`](../verification/CERTIFICATES.md)：
- T1（相位公式 vs 精确 Perron–Frobenius）：177 组通过（含 $p=5$ 多周期例与空图拒绝）。
- T2（小步长禁字测试 vs 精确 PF）：239 组通过。
- T3（精确 $h_n$ 覆盖数及 $a=0$ 孤立点反例）：全部通过。
- T4（饱和进位表 522 项 + 完整开关自动机 + 有理平移提取 + `{0}∪{3^k}` 回归）：全部通过。
- T5（$A_0 + p^L C_D$ 有限圈判据 + 有理 IFS 合成检验 + $p=5$ 模对称陷阱：参数对 `{2:30, 3:15, 4:0}`、不同覆盖子集 `{2:3, 3:3, 4:0}`、$h_2=h_3=3$）：全部通过。
- T6（傅里叶分块因子分解 75 项 + $A_j+p\mathbb{Z}_p$ 条件 (C) 36 项 + Remark 6.3 见证 3,390 项 + $\delta=0$ 反例）：全部通过。

## 5. 仍然开放的问题

- 一般 path set 在**映射重数 $N$ 无界**时的条件 (C) 可判定性仍然开放（Theorem 4.4 仅提供半判定）。
- 非 $A_0 + p^L C_D$ 情形下，非带符号单位斜率 $u \in \mathbb{Z}_p^\times \setminus \{\pm 1\}$ 是否可能与条件 (C) 分离仍然开放。
- 将 Theorem 5.3 推广到尾部为一般 sofic / 周期乘积 path set 的抽样集合。

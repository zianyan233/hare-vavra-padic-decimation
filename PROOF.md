# Complete Self-Contained Proofs

All results below are self-contained and require no external unpublished manuscripts. Theorem numbering in the typeset manuscript [`paper/main.pdf`](paper/main.pdf) corresponds as follows: Theorem 1 → Thm 3.1, Theorem 2 → Thm 3.4, Theorem 3 → Thm 4.1, Theorem 4 → Thms 4.3 & 4.4, Theorem 5 → Lem 5.1 & Thm 5.3, Theorem 6 → Thm 6.2.

## Setup
Fix a prime $p$. Let $K \subset \mathbb{Z}_p$ be a **nonempty** $p$-adic path set fractal presented by a finite directed graph (NDFA) $G = (V, E, V_0)$ with edge labels in $\{0, \dots, p-1\}$ and nonempty start-state set $V_0 \subseteq V$ (all states accepting; an infinite word is accepted iff all finite prefixes are accepted). Discard all vertices unreachable from $V_0$. For $j \ge 0, k \ge 1$, set $\psi_{j,k}(a_0, a_1, \dots) = (a_j, a_{j+k}, a_{j+2k}, \dots)$.

We distinguish four notions of $p$-adic linear contraction IFS $\mathcal{F} = \{F_1, \dots, F_N\}$ on $\mathbb{Q}_p$ with attractor $Y = \bigcup_{i=1}^N F_i(Y)$:
1. **Literal Hare–Vávra (p. 247) linear contractions:** $F_i(x) = a_i x + b_i$ with $|a_i|_p < 1$ (allows $a_i = 0$).
2. **Injective (non-constant) linear contractions:** $a_i \in p\mathbb{Z}_p \setminus \{0\}$, i.e., $a_i = p^{m_i} u_i$ with $m_i \ge 1, u_i \in \mathbb{Z}_p^\times$.
3. **Signed linear contractions:** $a_i = \varepsilon_i p^{m_i}$ with $m_i \ge 1, \varepsilon_i \in \{\pm 1\}$, arbitrary $b_i \in \mathbb{Z}_p$.
4. **Condition (C) (Hare–Vávra p. 248):** Signed linear contractions with $b_i \in \mathbb{Z}_p \cap \mathbb{Q}$, $N \ge 2$, and at least two distinct fixed points.

For $Y \subseteq \mathbb{Z}_p$ nonempty and $a \in p\mathbb{Z}_p$, $F(Y) \subseteq Y \implies b = F(x) - ax \in \mathbb{Z}_p$.

---

## Theorem 1 — Exact Eventual Decimation Dimension (Phase Formula)
Let $\mathcal{L}$ be the set of strongly connected components (SCCs) of trimmed $G$ containing at least one directed cycle. Since $K \ne \emptyset$, König's lemma yields an infinite walk in $G$ which eventually stays in one SCC $L \in \mathcal{L}$, so $\mathcal{L} \ne \emptyset$. For each $L \in \mathcal{L}$:
- Let $h_L \ge 1$ be the gcd of lengths of directed cycles in $L$. Partition $L$ into cyclic classes $C_0, \dots, C_{h_L-1}$ so every internal edge in $L$ goes $C_i \to C_{i+1 \bmod h_L}$ (well-defined because every closed walk decomposes into simple cycles). Every vertex in $L$ has out-degree $\ge 1$ inside $L$.
- Let $E_{L,i}$ be the set of labels on internal edges leaving $C_i$ ($|E_{L,i}| \ge 1$), $E(L) = \bigcup_i E_{L,i}$, and $M = \max_{L \in \mathcal{L}} |E(L)|$.
- Let $B_L = \{i - t \bmod h_L : \text{some walk of length } t \ge 0 \text{ from } V_0 \text{ ends in } C_i\} \ne \emptyset$.

Then there exists $k_0 = k_0(G)$ independent of $j \ge 0$ such that for all $j \ge 0$ and all $k \ge k_0$, setting $g_L = \gcd(k, h_L)$,
$$\dim_{H,p} \psi_{j,k}(K) = \max_{L \in \mathcal{L},\; b \in B_L} \frac{g_L}{h_L} \sum_{\substack{0 \le i < h_L \\ i \equiv j + b \bmod g_L}} \log_p |E_{L,i}|.$$
In particular, for $k \ge k_0$, $\dim_{H,p} \psi_{j,k}(K) = \log_p M$ iff some $(L, b)$ satisfies $|E_{L,i}| = M$ for every $i \equiv j + b \pmod{g_L}$; and $\dim_{H,p} \psi_{j,k}(K) = \log_p M$ for all $j \ge 0$ and all sufficiently large $k$ (indeed even for one fixed $j$ and all large $k$) iff some $L \in \mathcal{L}$ satisfies $|E_{L,i}| = M$ for every $0 \le i < h_L$.

**Proof.**
*Upper bound (all $j \ge 0, k \ge 1$):* Write $K = \bigcup_{L \in \mathcal{L}} \bigcup_{T \ge 0} \bigcup_{v \in L} K_{L,T,v}$ where $K_{L,T,v}$ consists of $x \in K$ admitting an infinite walk from $V_0$ that visits $v \in L$ at time $T$ and stays in $L$ for all $t \ge T$. For nonempty $K_{L,T,v}$ with $v \in C_i$, we have $b := i - T \bmod h_L \in B_L$. Choose $n_0 \ge 0$ with $j + n_0 k \ge T$. For $n \ge n_0$, the walk at time $j + nk$ lies in class $\phi(n) = (j + b + nk) \bmod h_L$, so
$$\psi_{j,k}(K_{L,T,v}) \subseteq \{0,\dots,p-1\}^{n_0} \times \prod_{n \ge n_0} E_{L,\phi(n)}.$$
As $n$ runs over one period of length $h_L / g_L$, $\phi(n)$ traverses $\{i \in [0, h_L) : i \equiv j + b \bmod g_L\}$ once. Standard level-$m$ cylinder covers bound $\dim_{H,p} \psi_{j,k}(K_{L,T,v})$ by $\frac{g_L}{h_L} \sum_{i \equiv j+b \bmod g_L} \log_p |E_{L,i}|$; countable stability completes the upper bound.

*Lower bound (all $j \ge 0, k \ge k_0(G)$):* For each $L \in \mathcal{L}$ and $0 \le i < h_L$, the $h_L$-step graph $L^{h_L}|_{C_i}$ is strongly connected and aperiodic (any common cycle divisor $d > 1$ would force $d h_L$ to divide every cycle in $L$). Thus there exists $M_L \ge 1$ such that walks of length $r h_L$ connect any pair of vertices in $C_i$ for all $r \ge M_L$. Setting $N_L = |L| + M_L h_L$, for any $u \in C_r, v \in C_s$ and any $\ell \ge N_L$ with $\ell \equiv s - r \pmod{h_L}$, a walk in $L$ of length $\ell$ connects $u$ to $v$. (Proof: walk in $L$ from $u$ to some $u' \in C_s$ in $\ell_0 < |L|$ steps; then $\ell - \ell_0 \ge M_L h_L$ is divisible by $h_L$, so append a walk in $L^{h_L}|_{C_s}$ from $u'$ to $v$.)

Set $k_0(G) = \max_{L \in \mathcal{L}} (N_L + 1)$ (independent of $j$). Fix $j \ge 0$, $k \ge k_0(G)$, $L \in \mathcal{L}$, and $b \in B_L$. Pick a walk $\gamma$ from $V_0$ of length $t_0$ ending at $u_0 \in C_{i_0} \subseteq L$ with $i_0 - t_0 \equiv b \pmod{h_L}$. Choose $n_0 \ge 1$ with $t_1 := j + (n_0 - 1)k + 1 \ge t_0$, extend $\gamma$ arbitrarily in $L$ for $t_1 - t_0$ steps to a fixed $w_0 \in C_{i_1}$ ($i_1 \equiv b + t_1 \pmod{h_L}$), fixing a decimated prefix $W \in \{0,\dots,p-1\}^{n_0}$. For each $i$ and $d \in E_{L,i}$, choose one internal edge $e_{i,d} = (x_{i,d} \xrightarrow{d} y_{i,d})$ with $x_{i,d} \in C_i, y_{i,d} \in C_{i+1 \bmod h_L}$. For any $(d_n)_{n \ge n_0} \in \prod_{n \ge n_0} E_{L,\phi(n)}$, bridge $w_0 \to x_{\phi(n_0), d_{n_0}}$ and each $y_{\phi(n), d_n} \to x_{\phi(n+1), d_{n+1}}$ in $k - 1 \ge N_L$ steps (phase differences equal $k - 1 \bmod h_L$). Thus $Q = W \cdot \prod_{n \ge n_0} E_{L,\phi(n)} \subseteq \psi_{j,k}(K)$. Equipping $Q$ with the uniform product measure and applying the ultrametric Mass Distribution Principle gives the matching lower bound.

*Corollaries:* Immediate since $|E_{L,i}| \le |E(L)| \le M$; for necessity of eventual maximality, pick large $k \ge k_0(G)$ with $k \equiv 1 \pmod{\operatorname{lcm}_{L \in \mathcal{L}} h_L}$ so $g_L = 1$ for all $L$. $\square$

---

## Theorem 2 — Small-Stride Finite Maximality Test
Under the trimmed, nonempty setup of Theorem 1, fix any $j \ge 0$ and $k \ge 1$. For each $L \in \mathcal{L}$, let $H_{L,k}$ be the directed graph on $L$ with edge $u \xrightarrow{d} v$ iff there is a $k$-edge walk in $L$ from $u$ to $v$ whose *first* edge has label $d$, and let $S_L \subseteq L$ be the set of vertices reachable from $V_0$ in $G$ at some time $j + nk$ ($n \ge 0$). Then $\dim_{H,p} \psi_{j,k}(K) = \log_p M$ iff there exists $L \in \mathcal{L}$ with $|E(L)| = M$ such that the finite-word language of $(H_{L,k}, S_L)$ equals $E(L)^*$ (equivalently, $\emptyset$ is unreachable in the subset-construction DFA of $(H_{L,k}, S_L)$ over alphabet $E(L)$).

**Proof.**
Write $K = \bigcup_{L \in \mathcal{L}} K_L$, so $\dim_{H,p} \psi_{j,k}(K) = \max_L \dim_{H,p} \psi_{j,k}(K_L)$. For each $L$, $S_L$ is nonempty and forward-invariant under $H_{L,k}$. Prepending one fixed witnessing walk per $u \in S_L$ gives $\dim_{H,p} \psi_{j,k}(K_L) \ge \dim_{H,p} X(H_{L,k}, S_L)$; countable union over entry times $j + nk$ and prefixes gives equality. Any $L$ with $|E(L)| < M$ satisfies $\dim_{H,p} X(H_{L,k}, S_L) \le \log_p |E(L)| < \log_p M$.

Fix $L$ with $|E(L)| = M$. If $M = 1$, $S_L \ne \emptyset$ and out-degree $\ge 1$ give $E(L)^*$ and dimension $0$. For $M \ge 2$, let $\mathcal{D}_L$ be the subset-construction DFA over alphabet $E(L)$ starting at $S_L$ with $\emptyset$ deleted. Every state has out-degree in $[1, M]$. If $\emptyset$ is unreachable, König's lemma yields $X(H_{L,k}, S_L) = E(L)^{\mathbb{N}}$, of dimension $\log_p M$. Conversely, if $\dim_{H,p} X(H_{L,k}, S_L) = \log_p M$, the adjacency matrix of $\mathcal{D}_L$ has spectral radius $M$, so some irreducible SCC $Q'$ has spectral radius $M$ and hence every row sum equals $M$. Pick $U_1 \in Q'$; since $S_L$ is forward-invariant under $H_{L,k}$, $U_1 \subseteq S_L$. Thus $\emptyset \ne \delta(U_1, z) \subseteq \delta(S_L, z)$ for all $z \in E(L)^*$, so $\emptyset$ is unreachable. $\square$

---

## Theorem 3 — Finite-Quotient Boundedness Criterion
Let $Y \subset \mathbb{Z}_p$ be nonempty compact, $Y_n = Y \bmod p^n$ ($n \ge 1$). Let $h_n$ be the minimum size of a cover of $Y_n$ by subsets of $Y_n$ that are either singletons or of the form $b + p^m u Y_n \bmod p^n$ ($1 \le m < n$, $b \bmod p^n$, with $u \in (\mathbb{Z}/p^n\mathbb{Z})^\times$ for general linear contractions or $u \in \{\pm 1\}$ for signed contractions).
1. **Injective linear contractions ($a_i \in p\mathbb{Z}_p \setminus \{0\}$):** For nonsingleton $Y$, $Y$ is the attractor of finitely many injective linear contractions (resp. signed contractions) iff $Y$ has no isolated points and $\sup_n h_n < \infty$. When finite, $\sup_n h_n$ equals the minimum number of maps.
2. **Literal Hare–Vávra (p. 247) linear contractions ($a_i \in p\mathbb{Z}_p$, allowing $a_i = 0$):** For any nonempty compact $Y$, $Y$ is the attractor of finitely many literal linear contractions iff $\sup_n h_n < \infty$, with minimum number of maps $\sup_n h_n$.

**Proof.**
Monotonicity $h_n \le h_{n+1}$ follows by reducing a mod-$p^{n+1}$ cover mod $p^n$ ($m = n$ becomes a singleton). For necessity, any $N$-map IFS projects to a size-$\le N$ cover of $Y_n$ (so $\sup_n h_n \le N$); if all maps are injective and $|Y| \ge 2$, every point lies in arbitrarily small injective images of $Y$ and hence is non-isolated. For sufficiency, let $N = \sup_n h_n < \infty$, pad covers to size $N$ by repetition, lift singletons with slope $0$, and pass to a convergent subsequence in $(S_{\mathrm{slope}} \times \mathbb{Z}_p)^N$ ($S_{\mathrm{slope}} = p\mathbb{Z}_p$ or $\{0\} \cup \{\pm p^m : m \ge 1\}$, both compact). For every fixed precision $k$, reducing along subsequence indices $n_r \ge k$ yields $Y_k = (\bigcup_{i=1}^N F_i(Y)) \bmod p^k$, so compactness yields $Y = \bigcup_{i=1}^N F_i(Y)$. This proves (2) (with minimum arity $\le N \le N_{\min}$). For (1), $Y \setminus \bigcup_{a_i \ne 0} F_i(Y)$ is open in $Y$ and contained in the finite set $\{b_j : a_j = 0\}$, hence empty because $Y$ has no isolated points. Thus $\{F_i : a_i \ne 0\}$ (nonempty since $Y$ is infinite) is an injective IFS of size $\le N$ with attractor $Y$, yielding equality with $N_{\min}$. $\square$

---

## Theorem 4 — Saturated Carry Automaton & Fixed-Arity Condition (C) Decision Procedure
Let $Y \subset \mathbb{Z}_p$ be a **nonsingleton** $p$-adic path set fractal with a pruned reachable complete DFA $\mathcal{D} = (Q, q_0, \delta)$ (sink $\bot$; every $q \in Q$ has out-degree $\ge 1$).
1. **Automatic translation rationality:** $Y$ is the attractor of $N$ signed linear contractions $x \mapsto \varepsilon_i p^{m_i} x + b_i$ ($\varepsilon_i \in \{\pm 1\}, m_i \ge 1, b_i \in \mathbb{Z}_p$) iff $Y$ admits a Condition (C) IFS with the exact same $(N, \varepsilon, m)$ and rational translations $b_i \in \mathbb{Z}_p \cap \mathbb{Q}$. In particular, signed self-similarity is equivalent to Condition (C) for all nonsingleton path set fractals.
2. **Fixed-arity decidability with unknown exponents:** For any fixed $N \ge 2$, it is decidable whether $Y$ admits a Condition (C) IFS of size $\le N$ (or exact size $N$ with $N$ distinct maps) with unknown exponents $m_i \ge 1$ and unknown rational translations $b_i \in \mathbb{Z}_p \cap \mathbb{Q}$.

**Proof.**
Fix $N \ge 1$ and $\varepsilon \in \{\pm 1\}^N$. For fixed $m = (m_1,\dots,m_N) \in \mathbb{Z}_{\ge 1}^N$, read a joint digit stream $\vec{\beta}_t = (\beta_{1,t},\dots,\beta_{N,t}) \in \{0,\dots,p-1\}^N$ representing $\mathbf{b} \in \mathbb{Z}_p^N$. Maintain a subset $U(t)$ of tuples $(q_{\mathrm{tgt}}, (q_i, c_i)_{i=1}^N) \in Q \times (((Q \cup \{\mathrm{wait}, \bot\}) \times \{-1,0,1\})^N)$ representing all live target prefixes $w = y_0 \dots y_{t-1}$ in $Y$. On reading $\vec{\beta}_t$ and extending every tuple in $U(t)$ by each $y_t \in \{0,\dots,p-1\}$:
- Target updates to $q'_{\mathrm{tgt}} = \delta(q_{\mathrm{tgt}}, y_t)$.
- For copy $i$: if $t < m_i$, stay $(\mathrm{wait}, 0)$ when $y_t = \beta_{i,t}$, else $(\bot, 0)$. If $t \ge m_i$ and $q_i \ne \bot$ (identifying $\mathrm{wait}$ with $(q_0, 0)$ at $t = m_i$), solve $\beta_{i,t} + \varepsilon_i x + c_i = y_t + p c'_i$ uniquely for $x \in \{0,\dots,p-1\}$ and $c'_i \in \mathbb{Z}$; note $c'_i \in \{0,1\}$ if $\varepsilon_i = +1$ and $c'_i \in \{-1,0\}$ if $\varepsilon_i = -1$ (for all $p \ge 2$). Update $q'_i = \delta(q_i, x)$, and normalize dead-copy carries to $0$.
- Safety condition: reject $\vec{\beta}_t$ if any extension violates $(q'_{\mathrm{tgt}} \ne \bot) \iff (\exists i,\, q'_i \ne \bot)$. Otherwise keep the tuples with $q'_{\mathrm{tgt}} \in Q$ as $U(t+1)$.

By prunedness of $\mathcal{D}$ and compactness, $\mathbf{b}$ produces an infinite safe run iff $Y = \bigcup_{i=1}^N (\varepsilon_i p^{m_i} Y + b_i)$ (if copy $i$ ever maps $x \in Y$ outside $Y$, the first diverging prefix has $q'_{\mathrm{tgt}} = \bot$ and $q'_i \ne \bot$, triggering rejection). Since the state $(U(t), \min(t, \max_i m_i))$ takes finitely many values, nonemptiness yields a lasso (eventually periodic $\vec{\beta}_t$), giving $b_i \in \mathbb{Z}_p \cap \mathbb{Q}$. Since $Y$ is nonsingleton, the surviving maps cannot all share a fixed point, so deduplication yields Condition (C) (and any $N' < N$ pads to $N$ distinct maps via iterates $F_1^{\circ r} \circ F_2$).

For (2), branch over all $\varepsilon \in \{\pm 1\}^N$ and replace the clock by a monotone bit-vector $\sigma \in \{0,1\}^N$ initialized to $0^N$. After each digit step $t \ge 0$ (enforcing $m_i = t + 1 \ge 1$ and ruling out $m_i = 0$), allow any subset of $0$-bits to flip permanently $0 \to 1$, converting $\mathrm{wait} \mapsto (q_0, 0)$ in every tuple of $U(t+1)$. The graph on $(U, \sigma)$ is finite; accept iff there is a reachable directed cycle inside the **all-active stratum $\sigma = 1^N$** (preventing permanently inactive constant-map copies). $\square$

---

## Theorem 5 — Affine Rigidity and Finite Cycle Criterion for $Y = A_0 + p^L C_D$
Let $p$ be prime, $L \ge 1$, $\varnothing \ne A_0 \subset [0, p^L) \cap \mathbb{Z}$, $D \subseteq \{0, 1, \dots, p-1\}$, and $C_D = \{\sum_{r \ge 0} a_r p^r : a_r \in D\}$.

**Lemma (Affine Rigidity):** Assume $2 \le |D| < p$ (hence $p \ge 3$). If $u \in \mathbb{Z}_p^\times$ and $c \in \mathbb{Z}_p$ satisfy $u C_D + c \subseteq C_D$, then either $(u, c) = (+1, 0)$, or $u = -1$, $\min D + \max D - D = D$, and $c = \frac{\min D + \max D}{1 - p}$.

**Proof.** Equal mod-$p^n$ cardinalities $|D|^n$ and compactness give $u C_D + c = C_D$. If $C_D + t = C_D$ for $t = p^r v \ne 0$ ($v \in \mathbb{Z}_p^\times$), examining digit $r$ yields $D + v_0 \equiv D \pmod p$ with $p \nmid v_0$, contradicting $1 \le |D| < p$. Writing $C_D = \bigsqcup_{d \in D} (d + p C_D)$ yields a bijection $\rho : D \to D$ with $\alpha(d) = (ud + c - \rho(d))/p$ satisfying $u C_D + \alpha(d) = C_D$, so $\alpha(d) = c$ by triviality of the stabilizer. Thus $\rho(d) = ud + (1 - p)c$ in $\mathbb{Z}_p$ for all $d \in D$. Picking $d_1 = \max D > \min D = d_2$ forces $u = (\rho(d_1) - \rho(d_2))/(d_1 - d_2) \in \mathbb{Q}$ and $|u|_{\mathbb{R}} \le 1$; applying the same to $u^{-1}$ gives $u \in \{\pm 1\}$. If $u = +1$, shifting finite $D$ gives $c = 0$; if $u = -1$, $s - D = D$ with $s = (1 - p)c \in \mathbb{Z}$ forces $s = \min D + \max D$. $\square$

**Criterion:** Assume $2 \le |D| < p$. Identify $D^L$ with its low-digit-first base-$p$ integers. Let $E_D = \{\pm 1\}$ if $\min D + \max D - D = D$ and $E_D = \{+1\}$ otherwise. Mark every word in $D^L$ belonging to any ordinary-integer translate $b + \epsilon A_0 \subseteq D^L$ ($b \in \mathbb{Z}, \epsilon \in E_D$). Let $\Gamma_{\mathcal{U}}$ be the directed de Bruijn graph of unmarked words (vertices $D^{L-1}$, edges $w_0 \dots w_{L-1}$ from $w_0 \dots w_{L-2}$ to $w_1 \dots w_{L-1}$; single vertex when $L = 1$). Then $Y = A_0 + p^L C_D$ is a $p$-adic self-similar set (under literal p. 247, injective linear, signed, or Condition (C) — all four coincide since $|D| \ge 2$ implies $Y$ has no isolated points) iff $\Gamma_{\mathcal{U}}$ is acyclic.

**Proof.**
Any contraction $F(x) = u p^m x + b$ ($m \ge L, u \in \mathbb{Z}_p^\times, b \in \mathbb{Z}_p$) mapping $Y$ into $Y$ sends each $a + p^L C_D$ into $Y$; applying the Lemma at each $a \in A_0$ forces $u = \epsilon \in E_D$, common tail translation $c(\epsilon)$, and ordinary-integer inclusion $b_0 + \epsilon p^m A_0 \subseteq A_0 + p^L D^m$. Writing $b_0 = a_* + p^L w_0 + p^m \beta$ ($0 \le a_* < p^L, 0 \le w_0 < p^{m-L}, \beta \in \mathbb{Z}$) yields $a_* \in A_0, w_0 \in D^{m-L}$, and $\beta + \epsilon A_0 \subseteq D^L$ as ordinary integers.
- ($\Rightarrow$): Replace a putative injective IFS by its $L$-fold iterate so all $m_G \ge L$. Every $y = a + p^L \sum_{r \ge 0} d_r p^r \in G(Y)$ has marked factor $d_{m_G-L}\dots d_{m_G-1}$. A cycle in $\Gamma_{\mathcal{U}}$ yields an infinite word avoiding all marks, hence a point in $Y \setminus \bigcup_G G(Y)$.
- ($\Leftarrow$): Acyclicity implies that for $R = |D|^{L-1} + L - 1$, every $v = d_0 \dots d_{R-1} \in D^R$ contains a marked factor $d_{r(v)}\dots d_{r(v)+L-1} \in \beta_v + \epsilon_v A_0 \subseteq D^L$ ($0 \le r(v) \le R - L$). The finite family $F_{a,v}(x) = \epsilon_v p^{r(v)+L} x + (a + p^L w_v + p^{r(v)+L}\beta_v + p^{r(v)+2L} c(\epsilon_v))$ ($a \in A_0, v \in D^R$) satisfies Condition (C) (after deduplication, since $Y$ is uncountable) and covers $Y$. $\square$

*(Boundary cases for all primes $p \ge 2$: if $|D| = p$, $Y$ is clopen and satisfies Condition (C); if $|D| = 1$, $Y$ is finite, failing injective/Condition (C), and trivially p. 247 self-similar via constant maps.)*

---

## Theorem 6 — Self-Contained Arithmetic Decimation under Power Fourier Decay
Let $\mu$ be a Borel probability measure on $\mathbb{Z}_p$ with topological support $S = \operatorname{supp}(\mu)$. Suppose there exist $C > 0$ and $\delta > 0$ such that
$$|\widehat{\mu}(h/p^n)| = \left|\int_{\mathbb{Z}_p} e^{-2\pi i (h x \bmod p^n)/p^n}\, d\mu(x)\right| \le C p^{-\delta n} \qquad \forall n \ge 1,\ p \nmid h.$$
Let $A_j = \{a \in \{0,\dots,p-1\} : \pi_j(a) > 0\}$ where $\pi_j(a) = \mu(\{x \in \mathbb{Z}_p : x_j = a\})$. Then there exist $j_0(\mu)$ and $k_0(\mu)$ such that for all $k \ge k_0(\mu)$ and all $j \ge 0$:
1. $(\psi_{j,k})_*\mu$ has a continuous Haar density $f_{j,k}$ satisfying $\|f_{j,k} - p\pi_j(\cdot_0)\|_\infty \le C'(p,C,\delta) p^{-\delta k/2}$ uniformly in $j \ge 0$;
2. $\psi_{j,k}(S) = A_j + p\mathbb{Z}_p$ (and $\psi_{j,k}(S) = \mathbb{Z}_p$ for all $j \ge j_0(\mu)$);
3. $\dim_{H,p} \psi_{j,k}(S) = 1$, and $\psi_{j,k}(S)$ satisfies Condition (C) via $\{x \mapsto p x + (a + pr) : a \in A_j, 0 \le r < p\}$.

**Proof.** Completely self-contained via the elementary geometric-sum bound $\sum_{M=0}^{L-1} |\frac{1}{L}\sum_{r=0}^{L-1} e^{-2\pi i r(M+\alpha)/L}| \le 3 + \log L$ ($\alpha \in (0,1)$), finite Fourier expansion of $\mathbf{1}_{x_j = a}$ on $\mathbb{Z}/p^{j+1}\mathbb{Z}$ (yielding $|\pi_j(a) - 1/p| \le C(3 + j\log p) p^{-\delta(j+1)} \to 0$ and $\pi_{\min}(\mu) = \inf_{j \ge 0} \min_{a \in A_j} \pi_j(a) > 0$), and block-factored $\ell^1$ bound $\sum_{p \nmid h} |c(h)| \le (3 + j\log p)(3 + (k-1)\log p)^R$ on $\Delta_R = p^{R+1}\nu_{j,k}(I(a_0,\dots,a_R)) - p^R\nu_{j,k}(I(a_0,\dots,a_{R-1}))$ at resolution $N_R = j + Rk + 1$. Note $p \mid h$ cancels identically in $\Delta_R$. Summing over $R \ge 1$ yields the uniform bound $O_{p,C,\delta}(k p^{-\delta k}) \le O_{p,C,\delta}(p^{-\delta k/2})$ using $\sup_{j \ge 0} (3 + j\log p) p^{-\delta j} < \infty$. Choosing $k_0(\mu)$ so the error is strictly below $p\pi_{\min}(\mu)$ forces $f_{j,k} > 0$ on $A_j + p\mathbb{Z}_p$ and $f_{j,k} \equiv 0$ off it; compactness and continuity of $\psi_{j,k}$ give $\psi_{j,k}(S) = \operatorname{supp}((\psi_{j,k})_*\mu) = A_j + p\mathbb{Z}_p$, which contains a ball ($\dim_{H,p} = 1$) and is the attractor of the $p|A_j| \ge p \ge 2$ Condition-(C) maps $x \mapsto px + (a + pr)$ (pairwise distinct fixed points $(a + pr)/(1 - p)$). $\square$

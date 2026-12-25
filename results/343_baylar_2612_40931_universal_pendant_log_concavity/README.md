# Universal Strict Log-Concavity and Unimodality of Uniform Hypergraph Pendant Extensions ($b \ge 3$)

**Resolution of the Third Discussion Direction in Section 7 of Lale Baylar (`arXiv:2612.40931v1`, p. 17)**

## 1. Exact Target Problem, Definitions, and Prior-Art Boundaries

- **Target Preprint**: Lale Baylar (Department of Mathematics, Harvard University), *Real-Rootedness via Pendant Extensions and Clique Graphs*, `arXiv:2612.40931v1` (`math.CO`, submitted 21 December 2026, 19 pages; checked 25 December 2026 UTC, `v2` returns 404).
- **Primary-Source Conventions and Mathematical Formulation**:
  - **Hypergraph convention (p. 1)**: Finite, simple, undirected hypergraphs $H = (V, E)$ with distinct hyperedges of size at least $2$ (unless otherwise stated). *(Remark: under the set-intersection strong-independence definition below, singleton/empty set-edges and repeated edges are inert and reduce to the standard class; this does not cover graph conventions forbidding looped vertices from independent sets or incidence-multiplicity constraints.)*
  - **Strong independence polynomial (§§1–2, pp. 3–4)**: A subset $S \subseteq V$ ($n = |V|$) is *strongly independent* if $|S \cap e| \le 1$ for every $e \in E$ (at most one vertex per hyperedge). Baylar writes $I_s(H; x) = \sum_{r \ge 0} s_r(H) x^r$ and uses $\alpha$ for the polynomial degree in the §3 factorization (p. 10); in this note we write $\alpha = \alpha_s(H) := \deg I_s(H; x) \le n$, noting $s_0(H) = 1$, $s_1(H) = n$, and $s_\alpha(H) \in \mathbb{Z}_{\ge 1}$ (when $n = 0$, $I_s(H; x) = 1$ is the vacuous degree-$0$ case).
  - **Reciprocal root radius**: For a real-rooted polynomial $I_s(H; x) = \prod_{i=1}^{\alpha}(1 + r_i x)$ ($r_i > 0$), we define $\rho(H) := \max_i r_i = 1 / \min\{|z| : I_s(H; z) = 0\}$ (the reciprocal of the smallest zero modulus, not the maximum modulus of the zeros themselves).
  - **Uniform all-vertex pendant extension (Construction 3.1, p. 4; Theorem 3.2, p. 5)**: For integers $a \ge 1$ and $b \ge 0$, $H^{[a, b]}$ attaches $b$ hyperedges of size $a + 1$ to **every** vertex $v \in V$ by adjoining $a b$ globally new and distinct auxiliary vertices per parent vertex (the $b$ pendant edges at $v$ share $v$, while all auxiliary vertices are pairwise disjoint). By Baylar's Theorem 3.2 (p. 5),
    $$I_s(H^{[a, b]}; x) = (1 + a x)^{b n} I_s\!\left(H;\, \frac{x}{(1 + a x)^b}\right).$$
  - **Real-rootedness results (Theorems 3.3 & 3.5, pp. 6 & 10; Theorem 4.1, p. 11; Corollary 4.3, p. 12; Proposition 5.2, p. 13)**: Real-rootedness of $I_s(H; x)$ is preserved by $H \mapsto H^{[a,b]}$ for $b \in \{1, 2\}$ (Theorem 3.3), but fails for **every** positive-degree real-rooted input whenever $a \ge 1$ and $b \ge 3$ (Theorem 3.5). Theorem 4.1 (p. 11) credits Galvin–Sharpe (`arXiv:2409.15555`) for linear hyperpaths and Corollary 4.3 (p. 12) treats $b \in \{1, 2\}$; Theorem 5.1 (p. 13) is Chudnovsky–Seymour for claw-free graphs, and **Proposition 5.2** (p. 13, using $I_s(H) = I(K(H))$) establishes real-rootedness whenever every vertex lies in at most two hyperedges.
  - **Target Open Direction (Section 7, third prose paragraph, p. 17)**:
    > *"Third, the sharpness result for the pendant-edge transform, Theorem 3.5, shows that real-rootedness preservation cannot be extended to uniform pendant attachments with $b \ge 3$ in any positive-degree real-rooted case. However, weaker properties such as log-concavity or unimodality may still survive in special cases."*
    *(Note: this is the third prose discussion direction in Section 7; the separate numbered Question 3 later on p. 17 asks about replacing strong independence by weak independence and is a distinct problem not addressed here.)*

- **Explicit Prior-Art Attribution and Scope Boundaries**:
  - **Wang–Zhu (`arXiv:1008.2605`; *Eur. J. Combin.* 32 (2011), 10–20, Prop. 3.1 Eq. (3.6) & Prop. 3.4)** proved log-concavity and unimodality for path/cycle-rooted products via cosine-weighted linear perturbations (with reciprocal roots $< 4$); Prop. 3.4 states the cycle-product formula and the log-concavity check uses the same factor criterion as Prop. 3.1.
  - **Zhu (`arXiv:1309.7673`, Thm. 1.1 & Prop. 3.2(ii))** gave the clique-cover corona product formula in graph language; its log-concavity criterion requires $I(J)/I(J - U)$ to have degree at most $2$, whereas for $J = b K_a$ ($b$ disjoint $a$-cliques) the quotient is $(1 + a x)^b$ of degree $b \ge 3$, so that criterion does not apply.
  - **Pham–Vu (`arXiv:2612.26438v2`, Thm. 1.1)** characterized graphs $J$ for which the corona $G \circ J$ has unimodal independence polynomial over **all** simple base graphs $G$ as precisely $J = K_p - e$ (which has $\alpha(J) = 2$). Because our attachment graph $J = b K_a$ satisfies $\alpha(J) = b \ge 3$, there exist non-real-rooted base graphs $G$ whose extension $G \circ (b K_a)$ is non-unimodal — showing that the real-rooted base hypothesis in Theorem 3 cannot simply be dropped wholesale.
  - **Galvin–Sharpe (`arXiv:2409.15555v5`, Thms. 1.3, 1.5, 1.7)** established real-rootedness and recurrences for linear hyperpaths $P_{n,\ell}$; their spine-only combs attach teeth only to the $n+1$ spine vertices (which coincides with all-vertex attachment only when $\ell = 2$ with one size-$2$ tooth per vertex).
  - **Scott–Sokal (`cond-mat/0309352`, Cor. 5.7, printed p. 63, crediting Shearer)** gave the zero-free polydisc bound $(\Delta - 1)^{\Delta - 1} / \Delta^\Delta$ for simple graphs of maximum degree $\Delta$.
  - **Main Contribution (Theorem 3 & Corollary 3.1)**: Going decisively beyond special-case survival, we prove that **for every finite hypergraph $H$ on $n \ge 1$ vertices whose strong independence polynomial $I_s(H; x)$ is real-rooted with positive degree $\alpha \ge 1$, the uniform all-vertex pendant extension $I_s(H^{[a, b]}; x)$ is strictly log-concave (and hence unimodal) for ALL integers $a \ge 1$ and $b \ge 3$**, with no degree or root-size bound whatsoever.

---

## 2. Main Results

### Lemma 1 (Weak and Both-Strict Log-Concavity Under Convolution)
Let $P(x) = \sum_{i=0}^{d} p_i x^i$ and $Q(x) = \sum_{j=0}^{e} q_j x^j$ ($d, e \ge 0$) be polynomials with strictly positive coefficients on their contiguous supports $[0, d]$ and $[0, e]$ (extended by $p_i = 0$ outside $[0, d]$ and $q_j = 0$ outside $[0, e]$). Define $L_i(P) := p_i^2 - p_{i-1} p_{i+1}$.
1. *(Weak preservation)*: If $L_i(P) \ge 0$ for all $1 \le i \le d - 1$ and $L_j(Q) \ge 0$ for all $1 \le j \le e - 1$, then $P Q$ is log-concave ($L_k(P Q) \ge 0$ for all $1 \le k \le d + e - 1$).
2. *(Both-strict preservation, including degree $0$ and $1$)*: If $P$ and $Q$ are both strictly log-concave on their interiors ($L_i(P) > 0$ for $1 \le i \le d - 1$ and $L_j(Q) > 0$ for $1 \le j \le e - 1$, vacuously true when $d \le 1$ or $e \le 1$), then $P Q$ is strictly log-concave ($L_k(P Q) > 0$ for all $1 \le k \le d + e - 1$).
3. *(Failure of one-strict strengthening)*: Strict log-concavity of only one factor does **not** suffice: e.g., $(1 + 2x + x^2)(1 + x + x^2 + x^3 + x^4) = 1 + 3x + 4x^2 + 4x^3 + 4x^4 + 3x^5 + x^6$ has $L_3 = 4^2 - 4 \cdot 4 = 0$, and $(1 + x)(1 + x + x^2 + x^3) = 1 + 2x + 2x^2 + 2x^3 + x^4$ has $L_2 = 0$.

**Proof.**
1. A positive sequence on a contiguous interval is log-concave iff consecutive ratios $u_{r+1}/u_r$ are weakly decreasing on the support, iff its infinite Toeplitz matrix $T_u(r, c) := u_{r - c}$ is totally nonnegative of order $2$ ($\mathrm{TN}_2$: every $2 \times 2$ minor $u_{r_1 - c_1} u_{r_2 - c_2} - u_{r_1 - c_2} u_{r_2 - c_1} \ge 0$ for $r_1 < r_2, c_1 < c_2$). Since $T_{P Q} = T_P T_Q$, the finite Cauchy–Binet formula yields
   $$L_k(P Q) = \det T_{P Q}\begin{pmatrix} k, k+1 \\ 0, 1 \end{pmatrix} = \sum_{m_1 < m_2} \det T_P\begin{pmatrix} k, k+1 \\ m_1, m_2 \end{pmatrix} \det T_Q\begin{pmatrix} m_1, m_2 \\ 0, 1 \end{pmatrix} \ge 0.$$
2. If $d = 0$ or $e = 0$, scaling by a positive constant multiplies every $L_k$ by its square. For $d, e \ge 1$, the endpoint minors $L_0(P) = p_0^2 > 0$, $L_d(P) = p_d^2 > 0$, $L_0(Q) = q_0^2 > 0$, $L_e(Q) = q_e^2 > 0$ are also strictly positive. For any $1 \le k \le d + e - 1$, pick $j = \min(k, e)$ and $i = k - j$ (so $0 \le i \le d$, $0 \le j \le e$). The single Cauchy–Binet term $(m_1, m_2) = (j, j + 1)$ equals
   $$\det T_P\begin{pmatrix} k, k+1 \\ j, j+1 \end{pmatrix} \det T_Q\begin{pmatrix} j, j+1 \\ 0, 1 \end{pmatrix} = L_i(P)\, L_j(Q) > 0,$$
   while all remaining terms are nonnegative by (1), forcing $L_k(P Q) > 0$.
3. Direct expansion yields the two stated counterexamples. $\square$

---

### Theorem 1 (Exact Single-Factor Log-Concavity vs. Unimodality Dichotomy)
Let $a \ge 1$ and $b \ge 3$ be integers, let $r > 0$ be real, and set $q_{a, b, r}(x) := (1 + a x)^b + r x = \sum_{k=0}^{b} c_k x^k$ and $T(a, b) := \frac{a b(b + 1)}{2(b - 2)}$. Then:
1. $c_0 = 1$, $c_1 = a b + r$, and $c_k = a^k \binom{b}{k}$ ($2 \le k \le b$) are strictly positive, with $L_k(q_{a, b, r}) > 0$ for all $k \in \{1, 3, 4, \dots, b - 1\}$.
2. At index $k = 2$,
   $$L_2(q_{a, b, r}) = c_2^2 - c_1 c_3 = a^3 \binom{b}{3}\bigl(T(a, b) - r\bigr) = \frac{a^3 b(b - 1)(b - 2)}{6}\left(\frac{a b(b + 1)}{2(b - 2)} - r\right).$$
   Thus $q_{a, b, r}(x)$ is **log-concave** iff $r \le T(a, b)$, and **strictly log-concave** iff $r < T(a, b)$.
3. Setting $f(b) := \frac{b(b + 1)}{2(b - 2)}$, we have $f(b) - 5 = \frac{(b - 4)(b - 5)}{2(b - 2)} \ge 0$ for all integers $b \ge 3$ (minimum $5$ attained uniquely at $b \in \{4, 5\}$), and $2(f(b + 1) - f(b)) = \frac{(b + 1)(b - 4)}{(b - 1)(b - 2)} > 0$ for all $b \ge 5$.
4. *(Separate unimodality criterion)*: $q_{a, b, r}(x)$ is **unimodal** unconditionally whenever $a(b - 2) \le 3$, and for $a(b - 2) > 3$ it is unimodal iff $a b + r \le a^2 \binom{b}{2}$. In particular, log-concavity failure does not imply non-unimodality: at $(a, b, r) = (1, 3, 7)$, $q_{1,3,7}(x) = 1 + 10x + 3x^2 + x^3$ has $L_2 = -1 < 0$ yet is unimodal.

**Proof.**
(1)–(2): $L_1 = a^2 \frac{b(b + 1)}{2} + 2 a b r + r^2 > 0$; for $3 \le k \le b - 1$ the triple $(c_{k-1}, c_k, c_{k+1})$ is a scaled binomial triple, so $L_k > 0$. At $k = 2$,
$$c_2^2 - c_1 c_3 = a^4 \frac{b^2(b - 1)^2}{4} - (a b + r) a^3 \frac{b(b - 1)(b - 2)}{6} = \frac{a^3 b(b - 1)(b - 2)}{6}\bigl(T(a, b) - r\bigr).$$
(3): Direct factorization of $b(b + 1) - 10(b - 2) = (b - 4)(b - 5)$ and $(b + 1)(b + 2)(b - 2) - b(b + 1)(b - 1) = (b + 1)(b - 4)$.
(4): The binomial tail $(c_2, \dots, c_b)$ has strictly decreasing ratios with $c_3 / c_2 = a(b - 2)/3$. If $c_2 \ge c_3$ ($a(b - 2) \le 3$), then $c_2 \ge c_3 \ge \dots \ge c_b$ so no valley is possible; if $c_2 < c_3$ ($a(b - 2) > 3$), a strict valley occurs iff $c_1 > c_2$, i.e., $a b + r > a^2 \binom{b}{2}$. $\square$

---

### Theorem 2 (Hypergeometric Second-Difference Bound for Padded Factors)
Let $b \ge 3$ and $N \ge b$ be integers, and let $s \ge 0$ be real. Define the padded factor
$$P_{N, b, s}(y) := (1 + y)^{N - b}\bigl((1 + y)^b + s y\bigr) = \sum_{j=0}^{N} (A_j + s B_j)\, y^j, \qquad A_j := \binom{N}{j}, \quad B_j := \binom{N - b}{j - 1},$$
with $\binom{M}{t} = 0$ for $t < 0$ or $t > M$. Set
$$U(N, b) := \frac{b(N + 1)}{2(b - 2)}.$$
Then $P_{N, b, s}(y)$ is **log-concave** whenever $0 \le s \le U(N, b)$, and **strictly log-concave** whenever $0 \le s < U(N, b)$ (and whenever $N > b$ and $s = U(N, b)$ as well, since the hypergeometric mass at $2$ is then strictly below $1$).
*(At $N = b$, $U(b, b) = T(1, b)$ recovers the exact single-factor cutoff of Theorem 1.)*

**Proof.**
Fix $1 \le j \le N - 1$, and put $v := N - j \ge 1$ and $E := \frac{A_j^2}{A_{j-1} A_{j+1}} - 1 = \frac{N + 1}{j v} > 0$. Setting $f_j := B_j / A_j \ge 0$ ($0 \le j \le N$) and normalizing $L_j(A + s B)$ by $A_{j-1} A_{j+1} > 0$:
$$\frac{L_j(A + s B)}{A_{j-1} A_{j+1}} = E + s\bigl(2(1 + E) f_j - (f_{j-1} + f_{j+1})\bigr) + s^2 \frac{L_j(B)}{A_{j-1} A_{j+1}}.$$
Since $B$ is a shifted binomial sequence, $L_j(B) \ge 0$, and $2 E f_j \ge 0$, giving
$$\frac{L_j(A + s B)}{A_{j-1} A_{j+1}} \ge E - s\, \Delta^2 f_j, \qquad \Delta^2 f_j := f_{j-1} - 2 f_j + f_{j+1}.$$

Write $(z)_d := \prod_{t=0}^{d-1}(z - t)$ for the falling factorial on nonnegative integers $z \in \mathbb{Z}_{\ge 0}$ (with $(z)_0 := 1$, so $(z)_d = 0$ for nonnegative integers $0 \le z < d$), and put $L := b - 1 \ge 2$. Direct factorial cancellation gives $f_j = \frac{j (v)_L}{(N)_b}$ for all $0 \le j \le N$ (including $j = 0$ and $j = N$). Applying $(z + 1)_d - (z)_d = d (z)_{d - 1}$ twice:
$$(j - 1)(v + 1)_L - 2 j (v)_L + (j + 1)(v - 1)_L = j\bigl[(v + 1)_L - 2(v)_L + (v - 1)_L\bigr] - \bigl[(v + 1)_L - (v - 1)_L\bigr]$$
$$= L\bigl[(j - 1)(L - 1)(v - 1)_{L - 2} - 2(v - 1)_{L - 1}\bigr].$$
Dividing by $(N)_b$ gives the exact identity
$$\Delta^2 f_j = \frac{L\bigl[(j - 1)(L - 1)(v - 1)_{L - 2} - 2(v - 1)_{L - 1}\bigr]}{(N)_b}.$$
Dropping $-2 L (v - 1)_{L - 1} \le 0$, dividing by $E = \frac{N + 1}{j v}$, and using $v (v - 1)_{b - 3} = (v)_{b - 2}$ (valid also at $v = 1, b = 3$ since $(0)_0 = 1$), we obtain
$$\frac{\Delta^2 f_j}{E} \le \frac{(b - 1)(b - 2)\, j(j - 1)\, (v)_{b - 2}}{(N + 1)(N)_b} = \frac{2(b - 2)}{b(N + 1)} \cdot \frac{\binom{j}{2}\binom{N - j}{b - 2}}{\binom{N}{b}} \le \frac{1}{U(N, b)},$$
because $\binom{j}{2}\binom{N - j}{b - 2}/\binom{N}{b} \in [0, 1]$ is the hypergeometric probability of drawing exactly $2$ items from the first $j$ in a $b$-element subset of $[N]$ (strictly $< 1$ whenever $N > b$, since the intersection count with a nonempty proper $j$-subset is non-deterministic). Hence
$$\frac{L_j(A + s B)}{A_{j-1} A_{j+1}} \ge E\left(1 - \frac{s}{U(N, b)}\right),$$
yielding log-concavity for $s \le U(N, b)$ and strict log-concavity for $s < U(N, b)$ (and for $s = U(N, b)$ whenever $N > b$). $\square$

---

### Theorem 3 (Universal Strict Log-Concavity and Unimodality for Real-Rooted Pendant Extensions)
Let $I(x) = \prod_{i=1}^{\alpha}(1 + r_i x)$ ($\alpha \ge 1$, all $r_i > 0$) be any polynomial with strictly negative real roots satisfying $\sum_{i=1}^{\alpha} r_i = n \in \mathbb{Z}_{\ge \alpha}$ and $\prod_{i=1}^{\alpha} r_i \ge e^{-1}$ (in particular, $\prod_{i=1}^{\alpha} r_i \ge 1$). Then for **every** pair of integers $a \ge 1$ and $b \ge 3$, the polynomial
$$F_{a, b}(x) := (1 + a x)^{b(n - \alpha)} \prod_{i=1}^{\alpha}\bigl((1 + a x)^b + r_i x\bigr)$$
is **strictly log-concave** on its contiguous support $[0, b n]$, and therefore **unimodal**.

**Corollary 3.1 (Unconditional Resolution for Every Real-Rooted Hypergraph).** *Let $H$ be **any** finite hypergraph on $n \ge 1$ vertices whose strong independence polynomial $I_s(H; x)$ is real-rooted (with degree $\alpha = \alpha_s(H) \ge 1$). Then for **every** pair of integers $a \ge 1$ and $b \ge 3$, the strong independence polynomial $I_s(H^{[a, b]}; x)$ of Baylar's uniform all-vertex pendant extension $H^{[a, b]}$ is **strictly log-concave** and **unimodal** — even though $I_s(H^{[a, b]}; x)$ is never real-rooted by Baylar's Theorem 3.5.*

**Proof of Theorem 3 & Corollary 3.1.**
Rescale $y := a x$ and $s_i := r_i / a > 0$; this multiplies $L_k$ by $a^{2k} > 0$, preserving strict log-concavity identically. For each $r > 0$, define the integer block allocation
$$m(r) := \begin{cases} 0 & \text{if } r < 5, \\ 1 + \left\lfloor \dfrac{r - 5}{4} \right\rfloor & \text{if } r \ge 5. \end{cases}$$
1. **Per-factor strict log-concavity**: Put $N_i := b(m(r_i) + 1)$. By Theorem 1(3), $U(b, b) \ge 5$, and the per-block increment satisfies
   $$U(b(m + 1), b) - U(b, b) = \frac{m b^2}{2(b - 2)} \ge 4 m,$$
   because $b^2 - 8(b - 2) = (b - 4)^2 \ge 0$. For $r_i < 5$, $m(r_i) = 0$ and $s_i = r_i / a \le r_i < 5 \le U(b, b)$. For $r_i \ge 5$, letting $k := \lfloor (r_i - 5)/4 \rfloor \ge 0$ gives $r_i - 5 < 4(k + 1) = 4 m(r_i)$, so
   $$s_i = \frac{r_i}{a} \le r_i < 5 + 4 m(r_i) \le U(b(m(r_i) + 1), b) = U(N_i, b).$$
   By Theorem 2, each padded block $P_{N_i, b, s_i}(y) = (1 + y)^{b m(r_i)}((1 + y)^b + s_i y)$ is **strictly log-concave**.
2. **Global root-budget accounting**: Define $h(r) := r - 1 - \log r$ for $r > 0$. Since $e^{r - 1} \ge r$ with equality iff $r = 1$, we have $h(r) \ge 0$ for all $r > 0$, and strictly $h(r) > 0 = m(r)$ for every $r \in (0, 5) \setminus \{1\}$. For $r \ge 1$, $\psi(r) := \frac{1}{2}(r - 1/r) - \log r$ satisfies $\psi(1) = 0$ and $\psi'(r) = \frac{(r - 1)^2}{2 r^2} \ge 0$, so $\log r \le \frac{1}{2}(r - 1/r)$ and hence
   $$h(r) = r - 1 - \log r \ge \frac{(r - 1)^2}{2 r}.$$
   For every $r \ge 5$, $2(r - 1) > r$ is **strict**, whence
   $$m(r) \le 1 + \frac{r - 5}{4} = \frac{r - 1}{4} < \frac{(r - 1)^2}{2 r} \le h(r).$$
   Thus $m(r) \le h(r)$ for all $r > 0$, with strict inequality $m(r) < h(r)$ whenever $r \ne 1$.
   - If all $r_i = 1$, then $\sum m(r_i) = 0 \le n - \alpha$ immediately.
   - Otherwise, at least one $r_i \ne 1$, so summing yields the **strict** bound
     $$\sum_{i=1}^{\alpha} m(r_i) < \sum_{i=1}^{\alpha} (r_i - 1 - \log r_i) = n - \alpha - \log\!\left(\prod_{i=1}^{\alpha} r_i\right) \le n - \alpha + 1,$$
     whenever $\prod_{i=1}^{\alpha} r_i \ge e^{-1}$ (note we do not claim $e^{-1}$ is optimal). Since both $\sum_{i=1}^{\alpha} m(r_i)$ and $n - \alpha$ are integers, integrality forces $\sum_{i=1}^{\alpha} m(r_i) \le n - \alpha$.
3. **Assembly**: Let $R := (n - \alpha) - \sum_{i=1}^{\alpha} m(r_i) \in \mathbb{Z}_{\ge 0}$. Then
   $$(1 + y)^{b(n - \alpha)} \prod_{i=1}^{\alpha}\bigl((1 + y)^b + s_i y\bigr) = (1 + y)^{b R} \prod_{i=1}^{\alpha} P_{N_i, b, s_i}(y).$$
   Every $P_{N_i, b, s_i}(y)$ is strictly log-concave, and $(1 + y)^{b R}$ is strictly log-concave (or constant $1$ when $R = 0$). Iterating the **both-strict** convolution theorem (Lemma 1(2)) proves strict log-concavity of $F_{a, b}(x)$, hence unimodality. Corollary 3.1 follows immediately because any finite hypergraph $H$ on $n \ge 1$ vertices with real-rooted $I_s(H; x)$ of degree $\alpha \ge 1$ satisfies $\sum r_i = s_1(H) = n$ and $\prod r_i = s_\alpha(H) \in \mathbb{Z}_{\ge 1}$ (and at $x = -1/a$ every factor $(1 + a x)^b + r_i x$ evaluates to $-r_i / a \ne 0$, confirming the exact polynomial form without pole ambiguity even if some input roots equal $-1/a$). $\square$

---

## 3. Complementary Root-Bound Applications and Polynomial-Level Sharpness

1. **Supremum Root Bound for Linear $\ell$-Uniform Hyperpaths $P_{n, \ell}$**: Adopting the auxiliary single-vertex initialization $P_{0, \ell}$ ($I_0 = 1 + x$, which extends Galvin–Sharpe `2409.15555v5` Thm. 1.5 Eq. (5) from $k \ge 3$ down to $k = 2$; cf. the alternative initialization remarked right below their Eq. (5)) and appending $n \ge 1$ hyperedges of size $\ell \ge 2$ along a spine ($n(\ell - 1) + 1$ vertices total), $I_k(x) := I_s(P_{k, \ell}; x)$ satisfies $I_0 = 1 + x$, $I_1 = 1 + \ell x$, and $I_k = (1 + (\ell - 2)x) I_{k-1} + x I_{k-2}$ ($k \ge 2$). Real-rootedness holds by Baylar Thm. 4.1 / Prop. 5.2. For $0 < t \le t_0 := (\sqrt{\ell - 1} + 1)^{-2}$, the characteristic roots $\lambda_+ \ge \lambda_- > 0$ of $\lambda^2 - (1 - (\ell - 2)t)\lambda + t$ satisfy $\lambda_- \le 1/2 < 1$ and $I_1(-t) - \lambda_- I_0(-t) = \lambda_+(1 - \lambda_-)^2 > 0$, inductively forcing $I_k(-t) > 0$ for all $k \ge 0$, so $\rho(P_{n, \ell}) < (\sqrt{\ell - 1} + 1)^2$. Solving $1 - (\ell - 2) t_q = 2\sqrt{t_q}\cos(\pi/q)$ for large $q$ gives $t_q \downarrow t_0$ with $I_q(-t_q) = -t_q^{q/2}(1 - t_q) < 0$, placing a root in $(-t_q, -t_0)$ and confirming $(\sqrt{\ell - 1} + 1)^2$ as the exact supremum. Since $(\sqrt{\ell - 1} + 1)^2 < 5(\ell - 1)$, $P_{n, \ell}^{[\ell - 1, b]}$ already satisfies the unpadded factor cutoff of Theorem 1 (and likewise ordinary paths $P_n$ and cycles $C_n$ ($n \ge 3$) satisfy $\rho < 4 < 5 a$, extending Wang–Zhu Prop. 3.1/3.4 to all $a \ge 1$).
2. **Degree-2 Hypergraphs via Proposition 5.2 and Scott–Sokal**: If every vertex lies in at most two hyperedges, $I_s(H; x) = I(K(H); x)$ is real-rooted by Baylar's Prop. 5.2. Whereas Scott–Sokal Cor. 5.7 (crediting Shearer) gives $\rho(H) \le \Delta^\Delta / (\Delta - 1)^{\Delta - 1}$ for clique-graph maximum degree $\Delta \ge 2$, Theorem 3 removes the $\Delta$ restriction completely for every-vertex extensions $H^{[a, b]}$.
3. **Polynomial-Level Sharpness (Failure Without Root-to-Padding Control)**: With no control relating roots to available padding, log-concavity can fail at the polynomial level; the following examples cannot come from an actual hypergraph. Fix $a = 1, b = 3$, integer $k \ge 0$, and $N := 3k + 3$, and consider
   $$P_{N, 3, r}(x) = (1 + x)^{3k}\bigl((1 + x)^3 + r x\bigr) = \sum_{j=0}^{N} (a_j + r d_j)\, x^j, \qquad a_j := \binom{N}{j}, \quad d_j := \binom{N - 3}{j - 1}.$$
   - At the **last interior index** $j = N - 1$, $a_{N-1} = N$, $a_{N-2} = \binom{N}{2}$, $a_N = 1$, $d_{N-2} = 1$, $d_{N-1} = d_N = 0$, so
     $$L_{N - 1}(P_{N, 3, r}) = N^2 - \left(\binom{N}{2} + r\right) = \frac{N(N + 1)}{2} - r.$$
   - At **every earlier interior index** $1 \le j \le N - 2$, write $v := N - j \ge 2$, $D := N(N - 1)(N - 2)$, $f_j := d_j / a_j = j v(v - 1) / D$, and $E := (N + 1)/(j v) > 0$. Normalizing $L_j(a + r d)$ by $a_{j-1} a_{j+1}$, the constant term is $E > 0$, the quadratic term $r^2 L_j(d)/(a_{j-1} a_{j+1}) \ge 0$, and direct algebraic simplification of the **linear term** gives
     $$2(1 + E) f_j - f_{j-1} - f_{j+1} = \frac{2\bigl[j(v - 2) + v^2 + 2v - 2\bigr]}{D} > 0$$
     (since $j \ge 1$ and $v \ge 2$ imply $j(v - 2) \ge 0$ and $v^2 + 2v - 2 \ge 6 > 0$). Thus every minor $L_j$ ($1 \le j \le N - 2$) is strictly positive for **all** $r \ge 0$.
   - Combining both parts, $P_{N, 3, r}(x)$ is log-concave on the **entire real interval** $0 \le r \le N(N + 1)/2$ (strictly on $[0, N(N+1)/2)$) and fails log-concavity at index $N - 1$ for every $r > N(N + 1)/2$. For $k = 0, 1, 2, 3$, the minimal failing integers are $(k, r^*, \text{fail index}) = (0, 7, 2), (1, 22, 5), (2, 46, 8), (3, 79, 11)$.
   - None of these failing polynomials can arise from a genuine hypergraph: degree $3 n = 3(k + 1)$ forces $n = k + 1$. For fixed $n$, the transform $I \mapsto (1 + x)^{3 n} I(x / (1 + x)^3)$ is injective (if two inputs first differ at degree $h$, their transformed difference has the same nonzero $x^h$ coefficient because $x^h (1 + x)^{3(n - h)}$ starts with $x^h$). Hence the unique preimage is $1 + r x$, whose singleton count for a hypergraph on $n$ vertices would force $r = n = k + 1 \ll N(N + 1)/2$, ruling out every hypergraph preimage. *(Note also that the sufficient numerical hypotheses of Theorem 3 are not individually necessary nor exclusive to hypergraph-realizable inputs: e.g., the non-hypergraph input $(1 + x/2)(1 + 5x/2)$ with $n = 3$ and $\prod r_i = 5/4$ satisfies Theorem 3 directly, and even $(1 + x/2)(1 + 3x/2)$ with $n = \alpha = 2, \prod r_i = 3/4$ already passes Theorem 1 directly.)*

## Independent Zero-Float Verification

`verify_baylar_2612_40931_universal_lc.py` independently verifies (with pure exact integer / `Fraction` arithmetic, zero floats, zero bare `assert`, and 16 true-source physical mutants verified under both `python -B -S` and `python -B -S -O`):
1. **Lemma 1**: Exhaustive convolution verification across positive contiguous-support polynomials (degrees $0..4$), direct Cauchy–Binet checks, and both flat-top one-strict counterexamples.
2. **Theorem 1**: Exact closed-form $L_2$ identity, sharp log-concavity cutoff $T(a, b)$ with rational perturbations, monotonicity $f(b) \ge 5$, unimodality criterion, and the $(1, 3, 7)$ LC-fails-yet-unimodal witness.
3. **Theorem 2**: Exact falling-factorial second-difference identity, hypergeometric probability bound, strictness for $N > b$ at $s = U(N, b)$, and normalized quadratic minors across $3 \le b \le 12$, $b \le N \le 24$.
4. **Theorem 3 & Corollary 3.1**:
   - Exact root-budget verification (including the sharpened $\prod r_i \ge e^{-1}$ relaxation via rational lower bounds for $\log$, allocation discontinuities at $r = 5 + 4t$, repeated roots, and poles at $x = -1/a$);
   - **Exhaustive verification over ALL 2,068 simple labelled hypergraphs on $0..4$ vertices** (edges of size $\ge 2$) and **ALL 1,024 simple labelled ordinary graphs on $5$ vertices** (889 real-rooted, 135 non-real-rooted), testing every real-rooted profile under multiple $(a, b)$ pairs including $(1, 3), (1, 4), (1, 5), (2, 3), (3, 4)$;
   - **Direct combinatorial oracle**: explicit vertex/edge construction of $H^{[a, b]}$ and brute-force counting of strongly independent subsets for concrete hypergraphs (edgeless, complete, disjoint unions, isolated vertices, claw-free, $P_{2,3}$), confirming exact coefficient identity with Baylar's Theorem 3.2;
5. **Section 3 Applications & Sharpness**: Exact linear hyperpath recurrence & supremum root verification, plus exact algebraic verification of the uniform $b = 3$ linear-term positivity identity $2[j(v - 2) + v^2 + 2v - 2] / D > 0$, exact endpoint minors $N(N+1)/2 - r$, and minimal failing integers $(0, 7, 2), (1, 22, 5), (2, 46, 8), (3, 79, 11)$.

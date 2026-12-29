# An Eventual Betti Recurrence Characterizes Golod Rings

**Abstract.** Let $(R, \mathfrak{m}, k)$ be a Noetherian local ring and let $D(t) = 1 - \sum_{j=1}^e h_j(R) t^{j+1}$ be the denominator in Serre's bound for the Poincaré series $P_k^R(t)$ of its residue field. We prove that $D(t) P_k^R(t)$ is a polynomial if and only if $R$ is Golod, answering Question 3.11 of Cường and Kobayashi (*On direct summands of syzygies of the residue field of a local ring*, arXiv:2510.24220v1) affirmatively for every Noetherian local ring: even a single shifted syzygy decomposition with the prescribed Koszul multiplicities forces $R$ to be Golod. The bridge is that an eventual tail of Serre recurrences saturates all tail Koszul diagonals simultaneously and forces one high nonzero syzygy to be a Golod module. A quantitative refinement gives a bounded-window lower bound on the recurrence deficits and proves that whenever $R$ is not Golod, the radius of convergence of $P_k^R(t)$ is strictly larger than the positive root $\rho$ of $D(t)$, without assuming rationality of $P_k^R(t)$. We also establish a weight-zero face obstruction, a reduction to complete depth-zero rings, and an affirmative solution for all Gorenstein local rings toward Question 3.12 of [1] (while the general non-Gorenstein case of Question 3.12 remains open).

## 1. The Eventual Recurrence Criterion and Question 3.11

Let $K$ be the Koszul complex on a minimal system of $e = \operatorname{edim}(R)$ generators of the maximal ideal of $(R, \mathfrak{m}, k)$. For a finitely generated $R$-module $L$, set $h_i(L) = \dim_k H_i(K \otimes_R L)$, $H_L(t) = \sum_{i=0}^e h_i(L) t^i$, and write $P_L(t) = \sum_{i \ge 0} \beta_i^R(L) t^i$ for its Poincaré series over $R$. Put
$$
D(t) = 1 - \sum_{j=1}^e h_j(R) t^{j+1}.
$$
Serre's coefficientwise majorant states that $P_k(t) \preceq (1+t)^e / D(t)$, and $R$ is *Golod* if and only if equality holds ([2, Proposition 3.3.2 & §5.2]).

**Theorem 1.** *For every Noetherian local ring $(R, \mathfrak{m}, k)$, the following conditions are equivalent:*
1. *$R$ is Golod.*
2. *$D(t) P_k(t) \in \mathbb{Z}[t]$.*
3. *For all sufficiently large $d$, the Betti numbers $b_d = \dim_k \operatorname{Tor}_d^R(k, k)$ satisfy $b_d = \sum_{j=1}^e h_j(R) b_{d-j-1}$.*

**Proof.** The implication $(1) \Rightarrow (2)$ and the equivalence $(2) \Leftrightarrow (3)$ follow directly by comparing coefficients (note $D(0) = 1$). If $\operatorname{pd}_R k < \infty$, then $R$ is regular by the Auslander–Buchsbaum–Serre theorem, so $D(t) = 1$, $P_k(t) = (1+t)^e$, and $R$ is Golod (including the case of a field, $e = 0$). Assume henceforth that all syzygies $Z_r = \Omega_R^r k$ in the minimal free resolution of $k$ are nonzero, and assume (3). Fix $s \ge e + 2$ so large that (3) holds for every $d \ge s$, and put $M = Z_s \ne 0$.

Recall the Koszul diagonal chain established in [1, Lemma 3.3 and Corollary 3.7]: for any $d \ge s$ (so $d - e - 1 \ge 1$), set $a_i = h_i(Z_{d-i})$ for $0 \le i \le e + 1$, with $a_{e+1} = 0$. The short exact sequence
$$
0 \longrightarrow Z_{d-i} \longrightarrow R^{b_{d-i-1}} \longrightarrow Z_{d-i-1} \longrightarrow 0
$$
induces via the long exact sequence in Koszul homology the inequalities $a_i \le b_{d-i-1} h_i(R) + a_{i+1}$ for $1 \le i \le e$. For $i = 0$, minimality of the free cover $R^{b_{d-1}} \to Z_{d-1}$ makes the degree-zero map an isomorphism modulo $\mathfrak{m}$, yielding $H_1(K \otimes_R Z_{d-1}) \twoheadrightarrow H_0(K \otimes_R Z_d)$ and hence $a_0 = b_d \le a_1$. Summing along the diagonal gives
$$
b_d \le \sum_{j=1}^e b_{d-j-1} h_j(R).
$$
By (3), equality holds between the two endpoints for every $d \ge s$, so every individual step in every tail diagonal ($d \ge s$) is an equality. The new connecting step is to read off all Koszul Betti numbers of the single high syzygy $M = Z_s$: setting $d = s + i$ ($1 \le i \le e$) and summing the saturated equalities from index $i$ to $e$ yields
$$
h_i(M) = \sum_{j=i}^e b_{s+i-j-1} h_j(R) \qquad (1 \le i \le e).
$$
Since the Betti numbers of $M = Z_s$ are $\beta_i^R(M) = b_{s+i}$, for every $i \ge 1$ the coefficient of $t^i$ in $D(t) P_M(t)$ is
$$
b_{s+i} - \sum_{1 \le j < i} h_j(R) b_{s+i-j-1}
= \sum_{j = i}^e h_j(R) b_{s+i-j-1},
$$
where $h_j(R) = 0$ for $j > e$ (the sum is empty when $i > e$). This equals $h_i(M)$ for $1 \le i \le e$ and $0$ for $i > e$. In degree $0$, the constant term of $D(t) P_M(t)$ is $b_s = h_0(M)$. Therefore $D(t) P_M(t) = H_M(t)$, which is the defining equality for $M$ to be a Golod module.

To deduce that $R$ itself is Golod from the existence of the nonzero Golod module $M$ (Levin and Lescot; see [2, Proposition 3.3.3 and Theorem 5.3.2(1)]), we recall the hyperhomology argument for completeness. The first-quadrant hyperhomology spectral sequence
$$
\operatorname{Tor}_p^R(k, H_q(K \otimes_R M)) \Longrightarrow H_{p+q}(k \otimes_R^{\mathbf{L}} (K \otimes_R M))
$$
yields the coefficientwise comparison $(1+t)^e P_M(t) \preceq H_M(t) P_k(t)$, because $\mathfrak{m}$ annihilates $H_q(K \otimes_R M)$ while $K \otimes_R F$ (for a minimal free resolution $F$ of $M$) resolves $K \otimes_R M$ with zero differentials modulo $\mathfrak{m}$. Multiplying Serre's bound $P_k(t) \preceq (1+t)^e / D(t)$ by the nonnegative polynomial $H_M(t)$ gives
$$
(1+t)^e P_M(t) \preceq H_M(t) P_k(t) \preceq H_M(t) \frac{(1+t)^e}{D(t)} = (1+t)^e P_M(t).
$$
Equality holds throughout. Since $M \ne 0$, we have $H_M(t) \ne 0$, and cancelling $H_M(t)$ in the integral domain $\mathbb{Z}[[t]]$ gives $P_k(t) = (1+t)^e / D(t)$, proving (1). $\square$

**Corollary 2 (Affirmative resolution of [1, Question 3.11]).** *Write $c = e - \operatorname{depth}(R)$. If there exists even a single integer $m \ge 1$ such that*
$$
\Omega_R^{e+1+m} k \cong \bigoplus_{j=1}^c (\Omega_R^{e-j+m} k)^{\oplus h_j(R)},
$$
*then $R$ is Golod.*

**Proof.** Take the $r$-th Betti number of both sides for every $r \ge 0$. Since taking syzygies shifts minimal free resolutions and Betti numbers add over direct sums, we obtain $b_d = \sum_{j=1}^c h_j(R) b_{d-j-1}$ for every $d = e + 1 + m + r \ge e + 1 + m$. By depth sensitivity of Koszul homology ([1, Lemma 3.2]), $h_j(R) = 0$ for all $j > c$, so condition (3) of Theorem 1 holds and $R$ is Golod. $\square$

In particular, for a non-Golod ring the eventual homogeneous Serre recurrence fails infinitely often. Note that mere membership $\Omega_R^{n+1} k \in \operatorname{add}(\Omega_R^0 k, \dots, \Omega_R^{n-1} k)$ as in [1, Question 3.12] does not prescribe the Koszul multiplicities $h_j(R)$, so Theorem 1 does not resolve the general case of Question 3.12.

## 2. Bounded-Window Deficit Bound and Strict Radius Gap

Classical results distinguish Golod from non-Golod rings either by coefficientwise strictness after the first Massey defect ([3, Proposition 6.5]: $b_n < [t^n]((1+t)^e/D(t))$ for all $n$ beyond the defect) or by agreement along an initial finite segment ([4, Corollary 6.10 and Theorem 6.13]). Coefficientwise strictness alone does *not* force a strict gap in radii of convergence or prevent $D(t) P_k(t)$ from being a polynomial: for example, with $e = 2$ and $D(t) = 1 - 2t^2 - t^3 = (1+t)(1 - t - t^2)$, the nonnegative formal series $(1+t)^2/D(t) - t^3/(1 - t - t^2)$ is strictly smaller than $(1+t)^2/D(t)$ in every degree $\ge 3$, yet has the same radius of convergence as $1/D(t)$ and becomes a polynomial upon multiplication by $D(t)$. The next proposition shows that for actual Poincaré series of local rings, the recurrence deficit is quantitatively large in every bounded window of length $q + 1$, forcing a strict separation of radii.

**Proposition 3.** *Suppose $(R, \mathfrak{m}, k)$ is not Golod. Put $P = P_k$, let $q \ge 1$ be the first nonzero coefficient index of $E(t) = (1+t)^e - D(t) P(t)$, and write $\epsilon = [t^q] E(t)$. Then $\epsilon > 0$. Set $s_0 = e + 2$ and define the recurrence deficits*
$$
d_n = \sum_{j=1}^e h_j(R) b_{n-j-1} - b_n \ge 0 \qquad (n \ge s_0).
$$
*Then for every $s \ge s_0$,*
$$
\epsilon b_s \le \sum_{i=0}^q b_{q-i} d_{s+i}.
\tag{1}
$$
*Moreover, the radius of convergence of $P(t)$ is strictly larger than the unique positive real root $\rho$ of $D(t)$.*

**Proof.** Because $R$ is not Golod, the nonnegative series $(1+t)^e / D(t) - P(t)$ is nonzero; multiplying by $D(t)$ (which has constant term $1$) preserves its first nonzero term, so $q \ge 1$ and $\epsilon = [t^q] E(t) > 0$. For any $s \ge s_0$, the unsaturated diagonal inequalities of Theorem 1 give $d_n \ge 0$ for all $n \ge s_0$. For $M = Z_s$, define the polynomial $U_s(t)$ of degree $\le e$ by
$$
[t^i] U_s(t) = \sum_{j = \max(1, i)}^e h_j(R) b_{s+i-j-1} \qquad (0 \le i \le e),
$$
and $[t^i] U_s(t) = 0$ for $i > e$. Those same unsaturated diagonal chains give $h_0(M) = b_s \le b_s + d_s = [t^0] U_s(t)$ and $h_i(M) \le [t^i] U_s(t)$ for $1 \le i \le e$, so $H_M(t) \preceq U_s(t)$. Direct coefficient comparison yields
$$
U_s(t) = D(t) P_M(t) + \sum_{i \ge 0} d_{s+i} t^i.
$$
Combining this with the hyperhomology bound $(1+t)^e P_M(t) \preceq H_M(t) P(t)$ from Section 1 (multiplying $H_M \preceq U_s$ by the nonnegative series $P$) and rearranging gives
$$
E(t) P_M(t) = \bigl((1+t)^e - D(t) P(t)\bigr) P_M(t) \preceq P(t) \sum_{i \ge 0} d_{s+i} t^i.
$$
Since $E(t)$ starts at $\epsilon t^q$ and $P_M(t)$ starts at $b_s$, extracting the coefficient of $t^q$ proves (1).

Because $R$ is not regular, at least one $h_j(R)$ ($j \ge 1$) is nonzero, so $H(x) = 1 - D(x) = \sum_{j=1}^e h_j(R) x^{j+1}$ increases strictly from $0$ to $\infty$ on $[0, \infty)$, and $D(x)$ has a unique positive root $\rho > 0$, which is the radius of convergence of $1/D(t) = \sum_{m \ge 0} H(t)^m$. For $x > 0$ set $B_N(x) = \sum_{i=0}^N b_i x^i$ and $A(x) = \sum_{j=0}^q b_j x^j$. For every integer $N \ge s_0 + q$, multiply (1) by $x^{s+q}$ and sum over $s_0 \le s \le N - q$. Setting $n = s + i$ and $j = q - i$ (so $x^{s+q} = x^n x^j$, $s_0 \le n \le N$, $0 \le j \le q$) and dropping the pairing restriction increases the right-hand side, giving
$$
\epsilon x^q \bigl(B_{N-q}(x) - B_{s_0-1}(x)\bigr)
\le A(x) \sum_{n=s_0}^N d_n x^n
\le A(x) \bigl(-D(x) B_N(x) + B_{s_0-1}(x)\bigr),
$$
where the second inequality bounds each truncated positive shifted sum $\sum_{n=s_0}^N h_j(R) b_{n-j-1} x^n$ by $h_j(R) x^{j+1} B_N(x)$ (valid purely as finite sums with no convergence assumption).

For any $x \in [\rho, \rho + 1]$ and any $m \ge s_0$, the nonnegativity $d_m \ge 0$ gives
$$
b_m x^m \le \sum_{j=1}^e h_j(R) x^{j+1} b_{m-j-1} x^{m-j-1} \le \left(\sum_{j=1}^e h_j(R) (\rho + 1)^{j+1}\right) B_{m-1}(x),
$$
so $B_m(x) \le L B_{m-1}(x)$ with $L = 1 + \sum_{j=1}^e h_j(R) (\rho + 1)^{j+1}$. Iterating $q$ times for $N \ge s_0 + q$ gives $B_N(x) \le C B_{N-q}(x)$ with the uniform finite constant $C = L^q$. Substituting $B_{N-q}(x) \ge B_N(x) / C$ into the partial-sum inequality yields, for every $x \in [\rho, \rho + 1]$ and every $N \ge s_0 + q$,
$$
\delta(x) B_N(x) \le \bigl(A(x) + \epsilon x^q\bigr) B_{s_0-1}(x), \qquad
\delta(x) := \frac{\epsilon x^q}{C} + A(x) D(x).
$$
At $x = \rho$ we have $D(\rho) = 0$ and hence $\delta(\rho) = \epsilon \rho^q / C > 0$. By continuity of $\delta(x)$, there exists a fixed $x_1 \in (\rho, \rho + 1]$ with $\delta(x_1) > 0$. The finite prefix $N < s_0 + q$ needs no negative-index bound, while for all $N \ge s_0 + q$ the partial sums $B_N(x_1)$ are uniformly bounded above by $(A(x_1) + \epsilon x_1^q) B_{s_0-1}(x_1) / \delta(x_1)$. Thus $P(x_1) < \infty$, and the radius of convergence of $P(t)$ is at least $x_1 > \rho$. $\square$

## 3. Face Obstruction, Depth-Zero Reduction, and the Gorenstein Case of Question 3.12

We now record three structural results concerning [1, Question 3.12], which asks whether $\Omega_R^{n+1} k \in \operatorname{add}(\Omega_R^0 k, \dots, \Omega_R^{n-1} k)$ for some $n \ge e$ forces $R$ to be Golod.

**Proposition 4 (Weight-zero face obstruction).** *Let $R$ be a finite-dimensional commutative local $k$-algebra with residue field $k$ admitting a nonnegative $\mathbb{Z}$-grading whose degree-zero subalgebra $S = R_0$ satisfies $k \subsetneq S$ (with $k$ placed in degree $0$). If $\Omega_R^{n+1} k \in \operatorname{add}(\Omega_R^0 k, \dots, \Omega_R^{n-1} k)$ for some $n \ge 1$ (as ungraded $R$-modules), then the indecomposable $S$-module direct summands of all $\Omega_S^r k$ ($r \ge 0$) fall into only finitely many isomorphism classes; in particular their $k$-dimensions are uniformly bounded.*

**Proof.** Put $V = \bigoplus_{i=0}^n \Omega_R^i k$. The hypothesis gives $\Omega_R V \in \operatorname{add}_R(V)$. Since minimal free covers respect finite direct sums, $\operatorname{add}_R(V)$ is closed under taking syzygies; hence $\Omega_R^r k \in \operatorname{add}_R(V)$ for every $r \ge 0$. Restriction of scalars preserves finite direct sums and split projections, so $\Omega_R^r k|_S \in \operatorname{add}_S(V|_S)$ for all $r \ge 0$.

Independently, construct the minimal graded $R$-free resolution $F_\bullet$ of $k$ using homogeneous minimal generators; all free generators have nonnegative weights. Taking the weight-zero component $(F_\bullet)_0$ is exact and yields a free $S$-resolution of $k$, which is minimal because weight-zero entries of $\mathfrak{m}_R$ lie in $\mathfrak{m}_R \cap S = \mathfrak{m}_S$. Thus $\Omega_S^r k$ is the weight-zero component of $\Omega_R^r k$. Since $S = R_0$ preserves weights, the weight-zero component splits off as an $S$-module direct summand of $\Omega_R^r k|_S$. Hence $\Omega_S^r k \in \operatorname{add}_S(V|_S)$ for all $r \ge 0$. Since $V|_S$ has finite length over the finite-dimensional $k$-algebra $S$, the Krull–Schmidt theorem implies that only finitely many isomorphism classes of indecomposable $S$-modules occur as summands of $\Omega_S^r k$. $\square$

**Application to Examples 2.2–2.4 of [1].** Let $S = k[u, v]/(u^a, v^b)$ with $a, b \ge 2$. Then $S$ is an Artinian Frobenius (self-injective) local $k$-algebra (via the nondegenerate pairing extracting the coefficient of $u^{a-1} v^{b-1}$), so its syzygy functor is an equivalence on the stable module category $\underline{\operatorname{mod}}(S)$. Because $\operatorname{soc}(S) \subseteq \mathfrak{m}_S$, every map $k \to F \to k$ factoring through a free $S$-module vanishes, giving $\underline{\operatorname{End}}_S(k) = k$; thus every $\Omega_S^r k$ is stably indecomposable. Moreover, for $r \ge 1$, the minimal syzygy $\Omega_S^r k \subseteq \mathfrak{m}_S F_{r-1}$ cannot have a nonzero free summand (by self-injectivity, any free summand would split out of $F_{r-1}$, contradicting containment in $\mathfrak{m}_S F_{r-1}$). Hence every $\Omega_S^r k$ ($r \ge 1$) is indecomposable. Tensoring the two rank-one periodic resolutions over $k[u]/(u^a)$ and $k[v]/(v^b)$ yields a minimal $S$-resolution of $k$ with $\beta_r^S(k) = r + 1$, so $\dim_k \Omega_S^r k \ge r + 1$ is unbounded in every characteristic. By Proposition 4, none of [1, Examples 2.2–2.4] satisfies the hypothesis of Question 3.12: give $(x, y)$ weight $0$ and $(z, w)$ weight $1$ in Example 2.2 ($a = b = 2$), $(y, z)$ weight $0$ and $x$ weight $1$ in Example 2.3 ($a = b = 3$), and $(x, z)$ weight $0$ and $y$ weight $1$ in Example 2.4 ($a = b = 3$). This clarifies why the repeated individual direct summands observed in [1, Examples 2.2–2.4] do not produce counterexamples to Question 3.12.

**Proposition 5 (Reduction to complete depth-zero rings and the Gorenstein case).** *To prove [1, Question 3.12] affirmatively for all Noetherian local rings, it suffices to treat complete local rings of depth zero. In particular, Question 3.12 has an affirmative answer for every Gorenstein local ring.*

**Proof.** Passing to the $\mathfrak{m}$-adic completion $\widehat{R}$ is faithfully flat with closed fiber $k$, so it preserves minimal free resolutions, syzygy direct-sum decompositions, Koszul homology dimensions, and Golodness. Assume $R$ is complete. As long as $\operatorname{depth}(R) > 0$, every associated prime $\mathfrak{p} \in \operatorname{Ass}(R)$ is strictly contained in $\mathfrak{m}$, and $\mathfrak{m}^2 \subsetneq \mathfrak{m}$ by Nakayama's lemma. Applying generalized prime avoidance to the ideal $\mathfrak{m}$ against the finite union of ideals $\operatorname{Ass}(R) \cup \{\mathfrak{m}^2\}$ (where at most one ideal, $\mathfrak{m}^2$, is non-prime; see [5, Tag 00DS], which holds over arbitrary residue fields, including finite ones), we obtain a regular element $x_1 \in \mathfrak{m} \setminus \mathfrak{m}^2$. Repeating $\operatorname{depth}(R)$ times yields a maximal regular sequence $\mathbf{x} = (x_1, \dots, x_t)$ of elements linear modulo the squares of the successive maximal ideals, with depth-zero complete quotient $S = R / (\mathbf{x})$.

By [1, Proposition 3.1], $R$ is Golod if and only if $S$ is Golod. By [1, Lemma 2.5 and Corollary 2.6], for every $r \ge t$, $\Omega_S^r k$ is a direct summand of $(\Omega_R^r k) \otimes_R S$ (the $j = 0$ summand). Since $\Omega_R^r k \in \operatorname{add}_R(V)$ for $V = \bigoplus_{i=0}^n \Omega_R^i k$, tensoring with $S$ gives $\Omega_S^r k \in \operatorname{add}_S(V \otimes_R S)$ for all $r \ge t$. Including the finitely many summands for $r < t$ and applying Krull–Schmidt over the complete local ring $S$ shows that only finitely many isomorphism classes of indecomposable $S$-modules occur among all $\Omega_S^r k$ ($r \ge 0$). Choosing $u \ge \operatorname{edim}(S)$ strictly larger than the first appearance index of every occurring indecomposable type yields $\Omega_S^{u+1} k \in \operatorname{add}_S(\Omega_S^0 k, \dots, \Omega_S^{u-1} k)$. Thus any counterexample to Question 3.12 produces a complete depth-zero counterexample $S$.

Finally, if $R$ is Gorenstein, then $R$ is Cohen–Macaulay and the depth-zero quotient $S$ is Artinian Gorenstein. If $S$ is a field, then $S$ (and hence $R$) is regular and therefore Golod. If $S$ is not a field, then $S$ is Artinian self-injective with $\operatorname{soc}(S) \subseteq \mathfrak{m}_S$, so the exact same stable-category argument as above (which requires no coefficient field or equicharacteristic assumption) shows that every positive syzygy $\Omega_S^r k$ ($r \ge 1$) is nonzero and indecomposable. Finitely many isomorphism types therefore force $\Omega_S^a k \cong \Omega_S^b k$ for some $1 \le a < b$. By [1, Proposition 2.7], $S$ is a hypersurface ring, hence Golod, and therefore $R$ is Golod. $\square$

## References

1. Đ. T. Cường and T. Kobayashi, *On direct summands of syzygies of the residue field of a local ring*, [arXiv:2510.24220v1](https://arxiv.org/abs/2510.24220v1), 2025.
2. L. L. Avramov, *Infinite free resolutions*, in *Six Lectures on Commutative Algebra*, Progress in Mathematics **166**, Birkhäuser, 1998, pp. 1–118.
3. L. L. Avramov, *On the Hopf algebra of a local ring*, Izv. Akad. Nauk SSSR Ser. Mat. **38** (1974), 253–277 (English transl.: Math. USSR Izv. **8** (1974), 259–284, Proposition 6.5).
4. J. Burke, *Higher homotopies and Golod rings*, [arXiv:1508.03782](https://arxiv.org/abs/1508.03782), 2015, Corollary 6.10 and Theorem 6.13.
5. The Stacks Project Authors, *Stacks Project*, Tag [00DS](https://stacks.math.columbia.edu/tag/00DS) (Prime avoidance with two non-prime ideals).

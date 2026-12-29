# Two Embedded Stabilizers and the Size of a Typical Sylow Double Coset

## Abstract

We resolve both non-abelian conjectures posed in Section 7 of M. Howes (*Limit profiles and cutoff for the Burnside process on Sylow double cosets*, *J. Theoret. Probab.* **39** (2026), article 29; arXiv:2511.01058v1). First, we disprove Conjecture 7.2: the $S_n$-conjugacy type of the right intersection $H \cap x^{-1} H x$ of two Sylow $p$-subgroups does not determine the lumped Sylow–Burnside transition kernel. Indeed, even equality of the actual subgroup $H \cap x^{-1} H x$ fails: we construct explicit counterexamples for every odd prime $p$ already at $n = p^2$ and in all sufficiently large degrees $n$, and for $p = 2$ in every degree $n \ge 16$ (plus a small example in $S_7$). A weighted incidence criterion characterizes strong lumpability exactly and shows that the two-sided stabilizer graph ($H \times H$-conjugacy) and double-normalizer orbits always lump. Second, we prove Conjecture 7.3: for uniformly sampled Sylow $p$-double cosets, we derive the uniform first-order deficit from maximal size simultaneously over all odd primes $3 \le p \le n$,
$$
1 - \frac{Z_0}{Z} = \frac{p^2(p-1)\lfloor n/p \rfloor^2}{(n)_p}\bigl(1 + O(1/n)\bigr),
$$
with an absolute implied constant. At the prime $p = 2$, combining Eberhard's first-moment bound outside the base subgroup with a summable factorial-moment tilt of shared matching edges shows that the limiting proportion of maximal double cosets under orbit sampling is $e^{-1} + O(1/n)$, distinct from the uniform-permutation proportion $e^{-1/2} + O(1/n)$.

## 1. The Transport Information and Incidence Criterion

Let $G = S_n$, $H \in \operatorname{Syl}_p(G)$, $K_x = H \cap x^{-1} H x$, and $J_x = \{(x h x^{-1}, h) : h \in K_x\} \le H \times H$. Write $O_x = H x H$ and $N = N_G(H)$. The Sylow–Burnside Markov chain of Howes [1, equation (1)] starts at $x \in G$, chooses a uniform pair $(g, h) \in J_x$, and then chooses a uniform $y \in G$ satisfying $y h y^{-1} = g$ (a coset of $C_G(h)$ of size $z(h) = |C_G(h)|$). The observable in [1, Conjecture 7.2] is the $G$-conjugacy class of the subgroup $K_x$, without recording how $x$ embeds $K_x$ into the left copy $H$ via the graph $J_x$.

The orbit/class auxiliary-variable factorization for general Burnside chains is prior work of Feng [5, §3.5.3]. We apply it to coarsenings of the double-coset partition and isolate a separating column.

**Theorem 1 (Weighted incidence criterion and positive lumping).** *Index coordinates by conjugacy classes $D$ of $H \times H$ consisting of pairs of $G$-conjugate elements. Write $v_x(D) = |J_x \cap D|$ and $d_D = |D| z(h)$ for $(g, h) \in D$. For any partition of $G$ into unions of double cosets, set $b_B = \sum_{O_y \subseteq B} |O_y| v_y$ for each cell $B$ (summing over one representative per double coset). Then the partition is strongly lumpable for $P$ if and only if, for all $x, x'$ in the same cell, the vector*
$$
\frac{v_x}{|K_x|} - \frac{v_{x'}}{|K_{x'}|}
$$
*is orthogonal to every $b_B$ in the inner product $\langle u, w \rangle = \sum_D u(D) w(D) / d_D$.*

**Proof.** For a fixed pair $(g, h) \in D$, double counting incident pairs $(y, d) \in O_y \times D$ with $d \cdot y = y$ and using transitivity of conjugation on $D$ shows that the number of points in $O_y$ fixed by $(g, h)$ equals $|O_y| v_y(D) / |D|$. Summing the fixed-point contribution over $J_x$ gives $P(x, B) = \langle v_x / |K_x|, b_B \rangle$, establishing both directions. In particular, the partitions by the incidence vector $v_x$, by the $(H \times H)$-conjugacy class of the stabilizer graph $J_x$, and by the pair $(T(x), v_x)$ are all strongly lumpable. Likewise, the double-normalizer orbits $N x N$ are strongly lumpable: replacing $x$ by $a x b^{-1}$ ($a, b \in N$) conjugates $(g, h) \mapsto (a g a^{-1}, b h b^{-1})$ and transports $y \mapsto a y b^{-1}$ bijectively with uniform weights. $\square$

A particularly effective separating target cell is $N$ itself, which is the exact cell $T(y) = [H]_G$ because $K_y \le H$ has order $|H|$ if and only if $y \in N$. Counting transporters inside $N$ yields the exact one-step transition probability
$$
P(x, N) = \frac{1}{|K_x|} \sum_{h \in K_x} \frac{|C_N(h)|}{|C_G(h)|} \mathbf{1}_{x h x^{-1} \sim_N h}.
\tag{1}
$$
Even knowing the exact subgroup $K_x$ (not merely its $G$-conjugacy class) retains no information about the indicator $\mathbf{1}_{x h x^{-1} \sim_N h}$ in (1).

## 2. Explicit Counterexamples to Conjecture 7.2

### 2.1 Odd Primes: Shearing and Twisting a Square ($n = p^2$)

Label $p^2$ points by $(i, j) \in \mathbb{F}_p^2$, and represent the standard Sylow $p$-subgroup $H \le S_{p^2}$ as the permutations $(i, j) \mapsto (i + r, j + a_i)$ with $r \in \mathbb{F}_p$ and $a = (a_0, \dots, a_{p-1}) \in \mathbb{F}_p^p$. Let $U = \{(r, 0) : r \in \mathbb{F}_p\}$ be the cyclic group of pure row rotations $(i, j) \mapsto (i + r, j)$. For any odd prime $p$, define
$$
x(i, j) = (i + j^2, j), \qquad w(i, j) = (m_i j, i), \qquad y = w^{-1},
$$
where $m_0 = 2$ and $m_i = 1$ for $i \ne 0$. Since $p$ is odd, $2 \in \mathbb{F}_p^{\times}$ and $2 \ne 1$, so $x, w, y \in S_{p^2}$.

For $x h = g x$ with $h = (r, a), g = (s, b) \in H$, comparing first coordinates gives $(j + a_i)^2 - j^2 = s - r$ for all $j \in \mathbb{F}_p$. Expanding $2 a_i j + a_i^2 = s - r$ forces $a_i = 0$ for every $i$, hence $r = s$ and then $b = 0$. Thus $K_x = U$ and $x$ centralizes $U$. For $w h = g w$, comparing coordinates gives
$$
m_{i+r}(j + a_i) = m_i j + s, \qquad r = b_{m_i j}.
$$
Comparing coefficients of $j$ gives $m_{i+r} = m_i$ for all $i$; the unique exceptional row $i = 0$ forces $r = 0$, hence $b = 0$ and $m_i a_i = s$ for all $i$. Consequently $K_y = w K_w w^{-1} = U$ as well, while $y$ transports every nonidentity element of $U$ into the base subgroup acting strictly within individual rows. Since the base subgroup is generated by the elements of $H$ that are single $p$-cycles, it is normal in $N = N_G(H)$. Every nontrivial row rotation in $U$ lies outside the base subgroup, so in (1) the indicator equals $1$ for every $h \in U$ at $x$, and equals $0$ for every nonidentity $h \in U$ at $y$. Hence $P(x, N) > P(y, N)$, disproving [1, Conjecture 7.2] for **every odd prime $p$ already at $n = p^2$**, with identical actual right intersection $K_x = K_y = U$.

### 2.2 Embedding into All Sufficiently Large Degrees ($p$ Odd)

Represent $H \in \operatorname{Syl}_p(S_n)$ via the standard Sylow forest whose complete rooted $p$-ary trees correspond to the base-$p$ digits of $n$. Pick one height-two block $B$ of size $d = p^2$, let $M = n - d$, and assume $M \ge \max(100000, 2d)$ (an unoptimized explicit threshold). The restriction of the setwise stabilizer $H_B$ to $B^c$ is a $p$-group, hence contained in some Sylow $p$-subgroup $Q \le S_M$. Extend the local permutations $x, y$ on $B$ by the same uniform random permutation $u \in S_M$ on $B^c$.

Two bad events can occur for $u$: (i) $Q \cap u^{-1} Q u \ne 1$; (ii) some height-two block of $H$ inside $B^c$ is mapped by $u$ onto a height-two block of $H$ inside $B^c$. By the bound of Section 3 below, the probability of (i) is at most $b / (1 - b)$ with $b = 18^p / M^{p-2} \le 18^3 / M < 0.062$. By a union bound, the probability of (ii) is at most $(M/d)^2 / \binom{M}{d} \le (M/9)^2 / (M/9)^9 = (9/M)^7$ since $9 \le d \le M/2$. Their sum is strictly less than $1$, so there exists a single $u \in S_M$ avoiding both.

For this $u$, any element of $K_{\tilde{x}}$ or $K_{\tilde{y}}$ stabilizes the invariant family of height-two blocks, hence stabilizes their unique common member $B$; its restriction to $B^c$ lies in $Q \cap u^{-1} Q u = 1$, and its restriction to $B$ lies in the local intersection $U$. Since $H$ contains the full local Sylow subgroup supported on $B$, both global intersections equal $U$ supported on $B$. The global bottom base (generated by all single $p$-cycles in $H$) is preserved by $N_G(H)$ and still separates every nonidentity transported pair in (1). Thus Conjecture 7.2 fails for every odd prime $p$ and every sufficiently large $n$.

### 2.3 The Prime Two: Every Degree $n \ge 16$ (and $S_7$)

For every $n \ge 16$, the binary Sylow forest of $H \in \operatorname{Syl}_2(S_n)$ has a tree component of size at least $16$. Call a pair of leaves sharing a parent a *cherry* (height $1$). Inside this component, choose two cherries $A_1, A_2$ whose least common ancestor has height $3$, and two cherries $B_1, B_2$ whose least common ancestor has height $4$. Put $U = A_1 \cup A_2$ and $V = B_1 \cup B_2$. Define two starting permutations: the first fixes $U$ pointwise, and the second maps $A_1, A_2$ onto $B_1, B_2$ respectively.

On the $n - 4 \ge 12$ complementary points, the setwise stabilizers $H_U, H_V$ induce $2$-groups, each contained in a Sylow $2$-subgroup of $S_{n-4}$. Because $n - 4 \ge 9$, by [2, Theorem 1.2] (indeed the existence of a trivial intersection in [2, Theorem 2.4], due to Zenkov–Mazurov, already suffices) and conjugacy of Sylow subgroups, there exists a bijection $z : U^c \to V^c$ transporting these two Sylow subgroups into trivial intersection. Under the resulting full permutations, no other common cherry can exist (otherwise its transposition on $U^c$ would lie in the intersection of the two induced $2$-groups on the complements). Hence both right intersections stabilize $U$ and fix $U^c$ pointwise; moreover, an element fixing $U^c$ pointwise cannot swap $A_1$ and $A_2$ because their distinct height-$2$ ancestors each contain a fixed leaf outside $U$. Therefore both permutations share the exact right intersection $K = \langle t_1, t_2 \rangle$, where $t_i$ flips $A_i$.

For $p = 2$, the Sylow $2$-subgroup $H$ is self-normalizing: $N_G(H) = H$ (see [2, eq. (2.3) and Remark 2.3]). All single cherry flips within the chosen tree component are conjugate in $H$, so the identity and $t_1, t_2$ contribute identically to (1) for both starts. By contrast, the double flip $t_1 t_2$ is fixed by the first start, whereas the second start sends it to a double cherry flip whose two supports have least common ancestor height $4 \ne 3$ (a tree-automorphism invariant), so it is not $H$-conjugate to $t_1 t_2$. The exact probability gap is
$$
P(x, H) - P(y, H) = \frac{|C_H(t_1 t_2)|}{4 |C_G(t_1 t_2)|} > 0.
$$
Thus Conjecture 7.2 fails at $p = 2$ for **every $n \ge 16$** (with identical right intersections; at $n = 16$ the exact gap is $1/3{,}742{,}200$).

A smaller counterexample (with $G$-conjugate but distinct right intersections) already occurs in $S_7$: with binary forest blocks $\{0,1,2,3\}, \{4,5\}, \{6\}$ and sibling pairs $01, 23, 45$, the permutations $x = (3\,4)$ and $y = (1\,2)(3\,6)$ have right intersections $\langle (0\,1) \rangle$ and $\langle (4\,5) \rangle$ respectively, centralized by $x$ and $y$, with $|C_H((0\,1))| = 8$, $|C_H((4\,5))| = 16$, and $|C_G((0\,1))| = 240$. Formula (1) yields $P(x, H) = 23/1260 \ne 11/315 = P(y, H)$.

## 3. Uniform Double Cosets at Odd Primes (Proof of Conjecture 7.3)

Let $L = |K_x|$ for $x$ uniform on $S_n$, $q = \lfloor n/p \rfloor$, and $(n)_s = n(n-1)\cdots(n-s+1)$. Since a double coset with intersection order $l$ contains $|H|^2 / l$ permutations, Burnside's orbit-counting identity yields
$$
Z = \frac{n!}{|H|^2} \mathbb{E} L, \qquad
\frac{Z_0}{Z} = \frac{\Pr(L = 1)}{\mathbb{E} L}.
\tag{2}
$$
Moreover, $\mathbb{E} L = \sum_\lambda |H \cap C_\lambda|^2 / |C_\lambda|$ by testing each $h \in H$ for membership in $x^{-1} H x$ (compare [6, Theorems 1 and 3]). Note that in the abelian subrange $n = pk$ ($k < p$, $p \ge 11$), an orbit-sampling lower bound $Z_0 / Z \ge 1 - 2p^4/(p-1)!$ was proved by Howes [1, Proposition 2.3], while [2, Theorems 1.1(a), 3.1, and 3.3] treat point sampling and double-coset size counts (note that [1, Remark 7.4(2)] cites Theorem 1.2 of [2] for point sampling, which is Theorem 1.1(a) in the journal version [2]; regardless of citation numbering, the denominator $\mathbb{E} L$ in (2) requires controlling the expectation, not merely convergence in probability).

**Theorem 2 (Uniform odd-prime orbit deficit).** *As $n \to \infty$, simultaneously for all odd primes $3 \le p \le n$,*
$$
1 - \frac{Z_0}{Z} = \frac{p^2(p-1) q^2}{(n)_p} \bigl(1 + O(1/n)\bigr),
\tag{3}
$$
*with an absolute implied constant. In particular, for any fixed odd prime $p$ the deficit is $(p-1) n^{2-p} (1 + O_p(1/n))$, and Conjecture 7.3 of [1] holds whenever $p, n \to \infty$ (and indeed even for fixed odd $p$ as $n \to \infty$).*

**Proof.** Every element $h \in H$ moves a support of size $s = kp$ ($0 \le k \le q$), a union of $k$ complete bottom blocks of size $p$ (a moved block moves in full, and a stabilized block either is fixed pointwise or undergoes a $p$-cycle). Fixing the $s$-element support, the pointwise stabilizer of its complement injects into a Sylow $p$-subgroup of $S_s$, of order $p^{v_p(s!)} \le p^{s/(p-1)}$. Thus the number $A_s$ of elements of $H$ with support size $s$ satisfies
$$
A_s \le \binom{q}{k} p^{v_p(s!)} \le \left(\frac{e n}{s}\right)^k p^{s/(p-1)}.
$$
For any fixed-point-free $p$-cycle type on $s$ points with $m_i$ cycles of length $i$, the centralizer on the support has size $\prod_i i^{m_i} m_i! \le \prod_i (i m_i)^{m_i} \le s^{\sum m_i} \le s^k$. Summing $|H \cap C_\lambda|^2 \le A_s^2$ over all classes $\lambda$ of support size $s$ (with no partition-count loss) gives total support-$s$ contribution $E_s \le A_s^2 s^k / (n)_s$. Since the geometric mean of the first $s$ descending factors of $n!$ is at least $(n!)^{1/n} \ge n/e$ (valid through $s = n$), we obtain
$$
E_s \le \left(e^{1 + 2/p} p^{2/(p-1)}\right)^s n^{-s + 2k} s^{-k}
\le 18^s n^{-s + 2k} = b^k, \qquad b := \frac{18^p}{n^{p-2}},
\tag{4}
$$
where the constant $18 > 3 e^{5/3}$ covers all odd $p \ge 3$ since $\log p / (p-1)$ decreases for $p > 1$. In particular, whenever $b < 1$, $\Pr(L > 1) \le \mathbb{E}(L - 1) \le b / (1 - b)$.

The support-$p$ elements of $H$ are precisely the $q(p-1)$ single $p$-cycles on the bottom blocks, giving the exact contribution $A := E_p = q^2 (p-1)^2 p / (n)_p$. Put $R := \sum_{k \ge 2} E_{kp}$; then $\mathbb{E} L = 1 + A + R$ and $R \le b^2 / (1 - b)$ for $b < 1$. Let $Y$ be the number of bottom blocks on which $K_x$ contains the full cyclic subgroup of order $p$. Then $\mathbb{E} Y = A / (p-1)$. Any two distinct such shared blocks yield $(p-1)^2$ distinct elements of $K_x$ of support $2p$, distinct across unordered pairs, so $\mathbb{E} \binom{Y}{2} \le R / (p-1)^2$. Moreover, the event $\{L > 1, Y = 0\}$ implies that $K_x$ contains an element of support $\ge 2p$, which has probability at most $R$. Using $Y - \mathbf{1}_{Y > 0} \le \binom{Y}{2}$ gives
$$
\frac{A}{p-1} - \frac{R}{(p-1)^2} \le \Pr(L > 1) \le \frac{A}{p-1} + R.
$$
Writing $D = 1 - Z_0 / Z = (\mathbb{E}(L - 1) + \Pr(L > 1)) / \mathbb{E} L$ from (2), we deduce the quantitative bounds
$$
\frac{p A / (p-1)}{1 + A + R} \le D \le \frac{p A / (p-1) + 2 R}{1 + A + R}.
\tag{5}
$$
For $3 \le p \le n$, we have $q \ge n / (2p)$ and hence $A \ge ((p-1)^2 / (4p)) n^{-(p-2)} \ge n^{-(p-2)} / 3$. Whenever $n \ge 2 \cdot 18^3$, we have $b \le 18^3 / n \le 1/2$, so $R \le 2 b^2$, $R / A \le 6 \cdot 18^6 n^{-1} (18^2 / n)^{p-3} \le 6 \cdot 18^6 / n$, and $A + R \le 2b = O(1/n)$. Dividing (5) by $p A / (p-1) = p^2 (p-1) q^2 / (n)_p$ establishes (3) with an absolute implied constant. (When $n/2 < p \le n$, $q = 1$ and $R = 0$, so $D = [p A / (p-1)] / (1 + A)$ holds exactly; when $p > n$, $H = 1$ and $D = 0$.) $\square$

## 4. The Binary Law under Orbit Sampling ($p = 2$)

Let $p = 2$ and let $A \le H$ be the elementary abelian base subgroup generated by all $m = \lfloor n/2 \rfloor$ cherry flips. The Poisson$(1/2)$ matching statistics for shared edges of two uniform perfect matchings go back to Diaconis and Holmes [7, §3] and were introduced to Sylow $2$-intersections in [2, §4.2] and Eberhard [3]. Crucially, the proof of Eberhard [3, Lemma 3] controls the *first moment* (not merely the high-probability event) of elements outside the base:
$$
\mathbb{E}\, |(H \cap x^{-1} H x) \setminus A| = O(1/n).
$$
By inversion symmetry $x \leftrightarrow x^{-1}$, the same $O(1/n)$ bound holds for $|(H \cap x^{-1} H x) \setminus x^{-1} A x|$. Let $W$ be the number of shared cherries of $A$ and $x^{-1} A x$. Because each element of an elementary abelian cherry base is uniquely determined by its set of disjoint transpositions, $|A \cap x^{-1} A x| = 2^W$. Hence
$$
0 \le \mathbb{E}(L - 2^W) = O(1/n), \qquad |\Pr(L = 1) - \Pr(W = 0)| = O(1/n).
$$
To pass from point sampling to orbit sampling in (2), convergence of $W$ in distribution to $\mathrm{Poisson}(1/2)$ does not suffice because $2^W$ is unbounded; we control the full factorial-moment series directly. Choosing $j$ source cherries and $j$ oriented target cherries gives
$$
t_j := \mathbb{E} \binom{W}{j} = \frac{\binom{m}{j}^2 j! 2^j}{(n)_{2j}} \qquad (0 \le j \le m),
$$
so $\mathbb{E} 2^W = \sum_{j=0}^m t_j$ and $\Pr(W = 0) = \sum_{j=0}^m (-1)^j t_j$. Setting $a = m - j + 1$, the ratio $j t_j / t_{j-1}$ equals $a / (2a - 1)$ for even $n$ and $a / (2a + 1)$ for odd $n$. Every ratio lies in $[0, 1]$, and for $1 \le j \le n/4$ each differs from $1/2$ by $O(1/n)$. Telescoping the product of $j$ factors gives $|t_j - 2^{-j}/j!| = O(j / (n j!))$ for $j \le n/4$, while both tails above $n/4$ are bounded by $2 \sum_{j > n/4} 1/j! = O(1/n)$. Summing yields $\mathbb{E} L = e^{1/2} + O(1/n)$ and $\Pr(L = 1) = e^{-1/2} + O(1/n)$ (the latter also [3, Theorem 1]). Substituting into (2) proves:

**Theorem 3 (Binary orbit-sampling limit).** *For $p = 2$, the proportion of maximal-size Sylow $2$-double cosets in $S_n$ satisfies*
$$
\frac{Z_0}{Z} = e^{-1} + O\!\left(\frac{1}{n}\right).
$$

Note that Theorem 3 does not contradict Conjecture 7.3 (which requires $p, n \to \infty$), and together with Theorem 2 it determines all subsequential limits of $Z_0 / Z$ across arbitrary sequences of pairs $(p, n)$.

## References

1. M. Howes, *Limit profiles and cutoff for the Burnside process on Sylow double cosets*, *J. Theoret. Probab.* **39** (2026), article 29, [doi:10.1007/s10959-026-01488-3](https://doi.org/10.1007/s10959-026-01488-3); [arXiv:2511.01058v1](https://arxiv.org/abs/2511.01058v1), §§1, 2, 7.
2. P. Diaconis, E. Giannelli, R. M. Guralnick, S. Law, G. Navarro, B. Sambale, and H. Spink, *On the number and sizes of double cosets of Sylow subgroups of the symmetric group*, *J. Algebra* **689** (2026), 62–86, [doi:10.1016/j.jalgebra.2025.10.025](https://doi.org/10.1016/j.jalgebra.2025.10.025); Theorems 1.1(a), 1.2, 2.4, eq. (2.3) & Remark 2.3, Theorems 3.1 & 3.3, and §4.2.
3. S. Eberhard, *Intersections of Sylow $2$-subgroups in symmetric groups*, *J. Group Theory*, [doi:10.1515/jgth-2025-0094](https://doi.org/10.1515/jgth-2025-0094); [arXiv:2506.11609v2](https://arxiv.org/abs/2506.11609v2), Theorem 1 and proof of Lemma 3.
4. F. Lisi and L. Sabatini, *Sylow subgroups for distinct primes and intersection of nilpotent subgroups*, *J. Algebra* (2026), [doi:10.1016/j.jalgebra.2026.01.008](https://doi.org/10.1016/j.jalgebra.2026.01.008), Proposition 4.1(i).
5. I. Z. Feng, *The dual Burnside process*, *J. Theoret. Probab.* (2026), [doi:10.1007/s10959-026-01539-9](https://doi.org/10.1007/s10959-026-01539-9), §3.5.3.
6. P. Renteln, *Counting Sylow double cosets in the symmetric group*, *Discrete Math.* **347** (2024), 114109, Theorems 1 and 3.
7. P. Diaconis and S. Holmes, *Random walks on trees and matchings*, *Electron. J. Probab.* **7** (2002), no. 6, §3.

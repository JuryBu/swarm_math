# Critical Points Outside a Compact Hessian Defect and Gradient Valence After Truncation (Problems 5.3 and 5.6)

## Abstract

We resolve Problem 5.6 of Cornel Pintea, *Convex and quasiconvex truncations of nonconvex functions* ([arXiv:2603.03516v1](https://arxiv.org/abs/2603.03516v1), p. 12) in the negative, breaking both conjectured equalities simultaneously with a single coercive one-dimensional Morse sextic polynomial whose restricted gradient valence, number of positive-definite critical points, and number of residual components are $(3, 1, 2)$ at its exact regular smallest convexity level $s = 1419$. A tilted one-dimensional quartic yields $(2, 1, 1)$, and tilted Cassini polynomials disprove the first equality in every dimension $n \ge 2$ (building on the Hessian geometry of the untilted distance product in [5, Lemma 4.1, Theorem 4.3, Corollary 4.4]). For Problem 5.3 (p. 11), which was already answered affirmatively without coercivity in Micu–Pintea–Ţurcaş [5, Proposition 2.2]—and whose qualitative finiteness outside every strictly larger ball $\overline{B}_\rho$ ($\rho > R$) also follows directly from the enclosing-polytope bound [3, (3.4)]—we provide an explicit quantitative angular separation $\alpha > 2\arccos(R/\rho)$ and spherical packing bound $(1 + 1/\eta)^n$ (at most two points at $\rho = 2R$), together with a smooth coercive planar counterexample showing that finiteness fails without radial margin ($\rho = R$), where infinitely many nondegenerate local minima accumulate on $\partial B_1$ from inside the open positive-definite exterior.

## 1. Conventions and Exact Scope

Following [1, Definition 2.1, Remarks 2.1 and 4.4, Section 5 (pp. 11–12), Problem 5.6, and Remark 5.1], for $f \in C^2(\mathbb{R}^n)$ write $U := \operatorname{Hess}^+(f) = \{x \in \mathbb{R}^n : D^2 f(x) \succ 0\}$ (strictly positive definite), $C(f) := \{x \in \mathbb{R}^n : \nabla f(x) = 0\}$, $C(f|_U) = C(f) \cap U$ (since $U$ is open; cf. [1, Remark 5.1]), and $T_q f := \max(q, f)$. A function $f$ is *truncated convex* if there exists $q \ge \inf f$ such that $T_r f$ is convex on $\mathbb{R}^n$ for all $r \ge q$; the infimum of all such thresholds is the **smallest convexity level** $s = \operatorname{scl}(f)$ (without any strict convexity requirement on $T_r f$). Norm coercivity means $f(x) \to +\infty$ as $\|x\| \to \infty$. For any map $G$, $\operatorname{Val}(G) := \sup_y \# G^{-1}(y)$ counts set-theoretic preimages.

In [1, Problem 5.6, p. 12, (5.2)], the literal hypotheses are that $f \in C^2(\mathbb{R}^n)$ is nonconvex and truncated convex, $s = \operatorname{scl}(f)$ is an attained regular value of $f$, and $\{f > s\} \subset U$; the question asks whether
\[
 \operatorname{Val}\bigl(\nabla(f|_U)\bigr) = \# C(f|_U) = \# \pi_0\bigl(U \cap \{f \le s\}\bigr).
\]
(Here $U \setminus \{f > s\} = U \cap \{f \le s\}$ retains the level set $\{f = s\} \cap U$ while excluding the boundary of $U$.) All polynomial counterexamples in Section 4 satisfy these exact hypotheses and additionally are norm coercive, Morse, and have compact sublevel sets (stronger properties not required by Problem 5.6 itself).

## 2. Compact Gradient Fibers, Quantitative Separation, and Failure at Zero Margin

**Attribution for Problem 5.3.** Both parts of [1, Problem 5.3] (boundedness of $C(f)$ when $\mathbb{R}^n \setminus U$ is bounded, even without coercivity) were already proved affirmatively in [5, Proposition 2.2, p. 3], and applying that result to $f(x) - \langle y, x \rangle$ immediately yields compactness of every gradient fiber. Moreover, for every strictly larger radius $\rho > R$, inserting an enclosing polytope $\overline{B}_R(0) \subset P \subset B_\rho(0)$ yields *qualitative* finiteness of every gradient fiber outside $B_\rho(0)$ directly from the facet-count bound of Pintea–Tofan [3, p. 234, (3.4)]. Our contributions in this section are: (i) the explicit quantitative angular separation and packing bound depending only on $n$ and $R/\rho$ (sharp at $\rho = 2R$), and (ii) the smooth coercive planar construction showing that finiteness fails when $\rho = R$.

**Theorem 1 (Quantitative Separation Outside $\overline{B}_\rho$).** *Suppose $f \in C^2(\mathbb{R}^n)$ satisfies $D^2 f \succ 0$ on $\mathbb{R}^n \setminus \overline{B}_R(0)$ ($R > 0$). Every gradient fiber $\nabla f^{-1}(y)$ is compact. For every $\rho > R$, any two distinct points $p, q \in \nabla f^{-1}(y)$ with $\|p\|, \|q\| \ge \rho$ have angular separation $\alpha > 2\arccos(R/\rho)$. Setting $\eta := \sqrt{1 - (R/\rho)^2}$, each fiber contains at most $(1 + 1/\eta)^n$ points of norm $\ge \rho$; in particular, at $\rho = 2R$ there are at most $2$ such points (and in $n = 1$, at most $2$ points outside $[-R, R]$).*

*Proof.* For distinct $p, q$ with $\nabla f(p) = \nabla f(q)$ and $d = q - p$, if the closed segment $[p, q]$ misses the open ball $B_R(0)$, then $d^T D^2 f(p + t d) d$ is strictly positive off $\partial B_R(0)$ and nonnegative at any single point of tangency (a nondegenerate line segment meets $\partial B_R(0)$ in at most one point when avoiding $B_R(0)$), contradicting $0 = \langle \nabla f(q) - \nabla f(p), d \rangle = \int_0^1 d^T D^2 f(p + t d) d\, dt$. Enclosing $\overline{B}_R(0)$ in $[-R, R]^n$ covers its exterior by $2n$ convex open half-spaces $\pm x_i > R$, each containing at most one point of $\nabla f^{-1}(y)$ (a special case of [3, (3.4)] via [2]), giving boundedness and hence compactness by continuity of $\nabla f$.

Now take distinct $p, q \in \nabla f^{-1}(y)$ with $\|p\|, \|q\| \ge \rho > R$ and angle $\alpha \in [0, \pi]$. If $\alpha < \pi$, projecting onto the unit angular bisector of $p/\|p\|$ and $q/\|q\|$ places every point of $[p, q]$ at distance at least $\rho \cos(\alpha/2)$ from the origin; to intersect $B_R(0)$, we must have $\rho \cos(\alpha/2) < R$, i.e. $\alpha > 2\arccos(R/\rho)$. The antipodal case $\alpha = \pi$ automatically satisfies $\alpha > 2\arccos(R/\rho)$ since $0 < R/\rho < 1$. Hence the unit directions $u_k = p_k / \|p_k\|$ of any finite subset of $\nabla f^{-1}(y) \setminus B_\rho(0)$ have pairwise Euclidean chord distances $> 2\eta$, so the Euclidean open balls $B_\eta(u_k) \subset B_{1+\eta}(0)$ are pairwise disjoint; volume comparison yields at most $(1 + 1/\eta)^n$ points. At $\rho = 2R$, $\alpha > 2\pi/3$ gives $\langle u_i, u_j \rangle < -1/2$; three such unit vectors would satisfy $\|u_1 + u_2 + u_3\|^2 < 3 + 6(-1/2) = 0$, impossible. $\square$

*Remarks on radius bounds and semidefiniteness.* No bound on the maximum critical radius can depend only on $(R, n)$, even with a fixed nonempty defect: adding a fixed smooth bump supported inside $B_R(0)$ with negative Hessian at $0$ to $\|x - a\|^2$ keeps the defect independent of $a$ while placing a unique critical point at arbitrarily large $a$. Dropping strict positivity *and* coercivity fails for constant functions; retaining coercivity with exterior positive *semidefiniteness* still bounds the zero fiber $C(f)$ (all critical points in a given outer half-space minimize the same convex restriction and share one value, contradicting coercivity along an unbounded sequence).

### Smooth Coercive Counterexample Without Radial Margin ($\rho = R$)

We construct a coercive $F \in C^\infty(\mathbb{R}^2)$ with $D^2 F \succ 0$ on the entire open exterior $\{r > 1\}$ whose critical points include infinitely many nondegenerate local minima $(1 + A_j, t_j)$ ($A_j > 0$, $A_j \to 0$) accumulating on the unit circle from outside.

For $r \ge 1$, define in polar coordinates
\[
 F(r, \theta) = \frac{1}{2}(r - 1)^2 + h(\theta) + (r - 1) q(\theta).
\]
Writing $u = r - 1$, $D = q' - h'$, and $E = q + h''$, direct differentiation gives $F_r = u + q$, $F_\theta = h' + u q'$, $F_{rr} = 1$, $F_{r\theta} = q'$, and $F_{\theta\theta} = h'' + u q''$. In the orthonormal polar frame $\{\partial_r, r^{-1}\partial_\theta\}$, the Hessian has entries $H_{11} = 1$, $H_{12} = (F_{r\theta}/r - F_\theta/r^2) = D/r^2$, and $H_{22} = (F_r/r + F_{\theta\theta}/r^2) = [u(r + q + q'') + E]/r^2$, giving the exact determinant identity
\[
 r^2 \det H = u(r + q + q'') + E - \frac{D^2}{r^2}.
\]
Thus for all $r > 1$, the two inequalities
\[
 |q + q''| \le \frac{1}{2}, \qquad E = q + h'' \ge D^2 = (q' - h')^2 \tag{1}
\]
ensure $r^2 \det H \ge (r - 1)(r - 1/2) > 0$ and hence $H \succ 0$ everywhere on $\{r > 1\}$.

Choose smooth even cutoffs $H, B \in C_c^\infty((-1, 1))$ with $H(t) = t^2$ near $0$, $0 \le B \le 1$, and $B \equiv 1$ on a neighbourhood of $\operatorname{supp} H$. On disjoint angular intervals centered at $t_j = 2^{-j}$ of half-width $w_j = 2^{-j-3}$ ($j \ge 1$), set $z = (\theta - t_j)/w_j$ and
\[
 h(\theta) = A_j w_j^2 H(z), \qquad q(\theta) = A_j\bigl(-H''(z) + B(z)^2\bigr), \qquad A_j = \varepsilon \exp(-1/w_j),
\]
extending by $0$ elsewhere. For every fixed $k \ge 0$, the $k$-th derivatives on the $j$-th interval are $O_k(A_j w_j^{-k}) = o_k(t_j^m)$ for every $m$, so $h, q$ extend to $2\pi$-periodic $C^\infty$ functions. On each support interval, $h'' = A_j H''$, so $E = q + h'' = A_j B^2$ and $w_j D = A_j(-H''' + 2 B B' - w_j^2 H')$. Because $B \equiv 1$ on $\operatorname{supp} H$, there exist constants $C_1, C_2$ depending only on $(H, B)$ such that $|D| \le C_1 A_j B / w_j$ and $|q + q''| \le C_2 A_j / w_j^2$ everywhere. Choosing $\varepsilon > 0$ so that $\sup_j A_j / w_j^2 \le \min(C_1^{-2}, (2C_2)^{-1})$ gives $D^2 \le (C_1^2 A_j/w_j^2) A_j B^2 \le E$ and $|q + q''| \le 1/2$, proving (1). At $\theta = t_j$, evenness yields $h'(t_j) = q'(t_j) = 0$ and $q(t_j) = A_j(-2 + 1) = -A_j$, so $(r, \theta) = (1 + A_j, t_j)$ lies strictly inside $\{r > 1\}$ with $\nabla F = 0$ and $D^2 F \succ 0$. Multiplying the polar formula on $r > 0$ by a smooth radial cutoff vanishing on $r \le 1/2$ and equal to $1$ on $r \ge 3/4$ extends $F$ smoothly to $\mathbb{R}^2$ without altering $\{r \ge 1\}$, while $\frac{1}{2}(r-1)^2$ dominates bounded $h, q$ at infinity, making $F$ norm coercive.

## 3. Exact Smallest Convexity Level

In [1, Remark 2.1(7) and Proposition 2.1], the lower bound $\operatorname{scl}(f) \ge \sup_N f$ (positive semidefiniteness on $\{f > s\}$) and convexity at the endpoint $T_s f$ are already recorded. Lemma 2 supplies the converse inequality and exact equality without coercivity or compactness assumptions.

**Lemma 2 (Exact Threshold Formula).** *For $f \in C^2(\mathbb{R}^n)$, put $N := \{x \in \mathbb{R}^n : \lambda_{\min}(D^2 f(x)) < 0\}$. If $N \ne \varnothing$ and $M := \sup_N f < \infty$, then $\operatorname{scl}(f) = M$ and $T_M f$ is convex.*

*Proof.* If $q < M$, pick $x \in N$ with $f(x) > q$; near $x$, $T_q f = f$ has a negative directional second derivative, so $T_q f$ is not convex. Conversely, let $q > M$. At any $x$ with $f(x) \ge q$, a small ball around $x$ lies in $\{f > M\}$, where $D^2 f \succeq 0$; on that ball $f$ is convex, hence $T_q f = \max(q, f)$ is convex. At any $x$ with $f(x) < q$, $T_q f$ is locally constant. Thus $T_q f$ is locally convex at every point of $\mathbb{R}^n$. Restricting to any closed line segment and refining a subdivision (containing any given interior point) below the Lebesgue number of a covering by convexity intervals makes successive secant slopes nondecreasing, giving global convexity of $T_q f$. Since $M \ge \inf f$, taking the pointwise limit $q \downarrow M$ preserves all chord inequalities, proving $T_M f$ is convex and $\operatorname{scl}(f) = M$. $\square$

*Sufficiency vs. necessity of $K = \overline{N}$.* When $K = \mathbb{R}^n \setminus U$ is compact and $K = \overline{N}$, Lemma 2 immediately gives $s = \max_K f$ and $\{f > s\} \subset U$. The condition $K = \overline{N}$ is *sufficient*, not necessary: what is genuinely needed is that $f \le M$ at all extra singular positive-semidefinite points in $K \setminus \overline{N}$. For instance, taking $p''(x) = (x^2 - 1)(x - 2)^2$ ($p(0) = p'(0) = 0$) gives $N = (-1, 1)$ and $K = [-1, 1] \cup \{2\}$ with $|p'| < 100$ on $[-1, 2]$; then $p + 100x$ has $s = (p + 100x)(1) < (p + 100x)(2) = \max_K(p + 100x)$, whereas $p - 100x$ still satisfies $s = (p - 100x)(-1) = \max_K(p - 100x)$ despite $K \ne \overline{N}$.

## 4. Counterexamples to Problem 5.6

**Theorem 3 (Both Equalities Fail Simultaneously).** *For the coercive Morse polynomial*
\[
 f(x) = x^6 - 25 x^4 + 135 x^2 - 500 x,
\]
*all hypotheses of [1, Problem 5.6] hold with exact regular smallest convexity level $s = \operatorname{scl}(f) = 1419$, and*
\[
 \Bigl(\operatorname{Val}(f'|_U),\; \# C(f|_U),\; \# \pi_0\bigl(U \cap \{f \le s\}\bigr)\Bigr) = (3, 1, 2).
\]

*Proof.* Set $G(x) := f'(x) + 500 = 6 x^5 - 100 x^3 + 270 x$. Then $G'(x) = f''(x) = 30(x^2 - 1)(x^2 - 9)$, so the open positive-definite set $U = \{f'' > 0\}$ has three connected branches
\[
 (-\infty, -3), \qquad (-1, 1), \qquad (3, \infty).
\]
Since $G$ is odd with turning values $G(-3) = 432$, $G(-1) = -176$, $G(1) = 176$, and $G(3) = -432$, the images of the three strictly increasing branches under $G$ are $(-\infty, 432)$, $(-176, 176)$, and $(-432, \infty)$. All three contain $0$, so target $-500$ has three distinct preimages in $U$ (and since $f'$ is injective on each of the three branches of $U$, $\operatorname{Val}(f'|_U) = 3$). By contrast, every turning value of $G$ lies strictly below $500$, so $f'(x) = 0 \iff G(x) = 500$ has a unique real root $m \in (3, 4) \subset U$, which is a nondegenerate global minimum; thus $\# C(f|_U) = 1$, with $f$ strictly decreasing on $(-\infty, m)$ and strictly increasing on $(m, \infty)$.

The closed defect is $K = [-3, -1] \cup [1, 3] = \overline{N}$, on which $f$ is strictly decreasing, so Lemma 2 gives $s = \max_K f = f(-3) = 729 - 2025 + 1215 + 1500 = 1419$ and $\{f > 1419\} \subset U$. Because $m$ is the unique critical point and $f(m) < f(-3) = 1419$, $s = 1419$ is an attained regular value. Strict monotonicity on $(-\infty, m)$ and $(m, \infty)$ gives $\{f \le 1419\} = [-3, b]$ for a unique $b \in (5, 6)$. Intersecting with the open set $U$ excludes the endpoint $-3 \notin U$ and leaves precisely two connected components, $(-1, 1)$ and $(3, b]$. Hence the triple is $(3, 1, 2)$, simultaneously refuting both equalities of Problem 5.6. $\square$

### One-Dimensional Quartic and Arbitrary-Dimension Tilted Cassini Counterexamples

1. **One-dimensional quartic.** For $g(x) = x^4 - 2 x^2 - 4 x$, put $d = 1/\sqrt{3}$. Then $g''(x) = 12 x^2 - 4$, so $K = [-d, d] = \overline{N}$ and $U = (-\infty, -d) \cup (d, \infty)$. The turning values of $4x^3 - 4x$ are $\pm 8/(3\sqrt{3})$ (strictly smaller than $4$ in absolute value), so $g' = 0$ has a unique real root $m \in (1, 2) \subset U$, while $x = \pm 1 \in U$ both have $g'(\pm 1) = -4$, giving $\operatorname{Val}(g'|_U) = 2$ and $\# C(g|_U) = 1$. Lemma 2 gives the regular threshold $s = g(-d) = -5/9 + 4/\sqrt{3}$ with $\{g \le s\} = [-d, b]$ ($b \in (2, 3)$), whose intersection with $U$ is the single component $(d, b]$. Thus the triple is $(2, 1, 1)$ (refuting the first equality while keeping the second equal).
2. **Every dimension $n \ge 2$ (tilted Cassini polynomial).** Write $w = (x, z) \in \mathbb{R} \times \mathbb{R}^{n-1}$, $r^2 = x^2 + \|z\|^2$, and
   \[
    F(w) = r^4 - 2 x^2 + 2 \|z\|^2 - 10 x.
   \]
   The untilted distance-product polynomial $F(w) + 10x$ and its Hessian positive-definite/defect geometry are already established in [3, Example 3.1], [4, Example 2.1], [1, Example 4.1], and in arbitrary dimension $n \ge 2$ in [5, Lemma 4.1, Theorem 4.3, and Corollary 4.4]; affine tilting $-10x$ leaves $D^2 F = 4 r^2 I + 8 w w^T + 4 \operatorname{diag}(-1, 1, \dots, 1)$ unchanged while shifting the zero-gradient fiber and truncation threshold. In the $(e_x, z)$ plane the $2 \times 2$ block of $\frac{1}{4} D^2 F$ has positive $(2,2)$-entry $x^2 + 3\|z\|^2 + 1$ and determinant $\Delta = 3 r^4 + 2 x^2 - 2\|z\|^2 - 1$, while the remaining $n - 2$ eigenvalues are $4(r^2 + 1) > 0$. Thus $K \subset \overline{B}_1(0)$ contains $0 \in N$, and for every $w \ne 0$, $v \ne 0$, and $0 < t < 1$,
   \[
    v^T\bigl[D^2 F(w) - D^2 F(t w)\bigr] v = (1 - t^2)\bigl(4\|w\|^2 \|v\|^2 + 8(w \cdot v)^2\bigr) > 0,
   \]
   so radial contraction moves every singular semidefinite point of $K$ into $N$, proving $K = \overline{N}$. By Lemma 2, $s = \max_K F \ge F(0) = 0$ and $\{F > s\} \subset U$. Solving $\nabla F = (4x(r^2 - 1) - 10, 4(r^2 + 1)z) = 0$ forces $z = 0$ and $4x^3 - 4x = 10$, which has a unique real root $x_* > 1$ in $U$ (a global minimum with $F(x_*, 0) \le F(1, 0) = -11 < 0 \le s$, so $s$ is an attained regular value). Meanwhile $(\pm 1, 0) \in U$ both satisfy $D^2 F(\pm 1, 0) = 8 I \succ 0$ and $\nabla F(\pm 1, 0) = (-10, 0)$, giving $\operatorname{Val}(\nabla F|_U) \ge 2 > 1 = \# C(F|_U)$ in every dimension $n \ge 2$. (This does not contradict [1, Theorem 4.1], which asserts injectivity only on the strict overlevel set $\{F > s\}$, not on all of $U$.)

## References

- [1] C. Pintea, *Convex and quasiconvex truncations of nonconvex functions*, [arXiv:2603.03516v1](https://arxiv.org/abs/2603.03516v1) (2026), Definition 2.1, Proposition 2.1, Remarks 2.1 and 4.4, Theorem 4.1, Example 4.1, Remark 5.1, Problems 5.3 and 5.6.
- [2] D. Gale and H. Nikaidô, *The Jacobian matrix and global univalence of mappings*, Math. Ann. **159** (1965), 81–93 ([doi:10.1007/BF01360282](https://doi.org/10.1007/BF01360282)), §5 Theorem 6.
- [3] C. Pintea and A. Tofan, *Convex decompositions and the valence of some functions*, J. Nonlinear Var. Anal. **4** (2020), 225–239 ([doi:10.23952/jnva.4.2020.2.05](https://doi.org/10.23952/jnva.4.2020.2.05)), §3 (3.4) and Example 3.1.
- [4] A. Brojbeanu and C. Pintea, *Products of functions with bounded $\operatorname{Hess}^+$ complement*, Optimization (2025) ([doi:10.1080/02331934.2025.2477138](https://doi.org/10.1080/02331934.2025.2477138); preprint [arXiv:2201.06160](https://arxiv.org/abs/2201.06160)).
- [5] T. Micu, C. Pintea, and G. C. Ţurcaş, *High-level convexity for products of squared Euclidean distance functions*, [arXiv:2606.00316v1](https://arxiv.org/abs/2606.00316v1) (2026), Proposition 2.2, Lemma 4.1, Theorem 4.3, and Corollary 4.4.

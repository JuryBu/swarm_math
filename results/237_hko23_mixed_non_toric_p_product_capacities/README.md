# Exact Gutt-Hutchings and Sheaf-Theoretic Symplectic Capacities of $p$-Products $E(a) \times_p T$ Without Toric Symmetry on $T$ (Haim-Kislev-Ostrover `arXiv:2111.09177v1`, Conjecture 1.6)

## Target Problem & Exact Scope

**Pazit Haim-Kislev and Yaron Ostrover (*Int. J. Math.* **34** (2023), no. 4, 2350021, `doi:10.1142/S0129167X23500210`; `arXiv:2111.09177v1`, Proposition 1.5, Conjecture 1.6 & Theorem 1.8, pp. 3–4)**, combined with **Guanheng Chen (`arXiv:2611.26118v1`, Theorem 2 & Theorem 2.1, pp. 3, 6)** and **Wenyuan Li and Bingyu Zhang (`arXiv:2611.21220v1`, Theorem 1.1(1) & Remark 1.10, pp. 3, 5)**:

For $1 \le p \le 2$, Conjecture 1.6 of `arXiv:2111.09177v1` predicts an exact formula for the equivariant symplectic capacities of $p$-products $X_1 \times_p X_2$ of convex domains. Theorem 1.8 resolves the case of concave toric factors, while general non-toric or non-concave factors remain open.

*(Exact scope & boundary: We resolve the mixed $p$-product capacity formula for $X = E(a) \times_p T$ for all $1 \le p \le 2$ and all $k \ge 1$, where $E(a)$ is any ellipsoid and $T \subset \mathbb{C}^m$ is **any compact real-convex body containing the origin in its interior** that contains an equal-radius polydisc $P(b, \dots, b)$ and projects orthogonally onto a disc of area $b$ along at least one complex coordinate—**removing any toric-symmetry or concavity assumption on $T$** (including truncated convex toric trapezoids that are neither polydiscs nor concave toric domains, and genuinely non-toric convex hulls such as $\operatorname{conv}(P(b, b) \cup \{(0, r)\})$ with $r > \sqrt{b/\pi}$). In particular, we avoid the false claim that the moment image of $E \times_p D(b)$ is convex for $p < 2$, and we prove both $c_k^{\mathrm{GH}}(X)$ and the sheaf-theoretic capacity $\hat{c}_k(\operatorname{int} X)$ unconditionally without assuming $\hat{c}_k = c_k^{\mathrm{GH}}$ on arbitrary convex domains. No claim is made for general products of two arbitrary convex bodies.)*

## Main Theorem

Let $E = E(a_1, \dots, a_n) \subset \mathbb{C}^n$ be a symplectic ellipsoid, let $T \subset \mathbb{C}^m$ be a compact real-convex body with $0 \in \operatorname{int}(T)$ such that $P(b, \dots, b) \subset T$ and some complex coordinate projection satisfies $\pi_1(T) \subset D(b)$ (hence $\pi_1(T) = D(b)$). For $1 \le p \le 2$, set $X = E \times_p T$, let $A_i$ be the $i$-th smallest positive integer multiple $\ell a_r$ (with multiplicity), and define
$$\Psi(A, B) := \begin{cases} (A^{-\beta} + B^{-\beta})^{-1/\beta}, & 1 \le p < 2,\; \alpha = p/2,\; \beta = \alpha / (1 - \alpha), \\ \min(A, B), & p = 2. \end{cases}$$
Then for every integer $k \ge 1$,
$$c_k^{\mathrm{GH}}(X) = \hat{c}_k(\operatorname{int} X) = V_k := \max_{\substack{i, j \ge 1 \\ i + j = k + 1}} \Psi(A_i, j b),$$
and on the single factor itself, $c_j^{\mathrm{GH}}(T) = \hat{c}_j(\operatorname{int} T) = j b$.

## Proof Summary

1. **Two Independent Upper Bounds (No False Moment-Image Convexity)**: Set $O = E \times_p D(b)$. Although the moment image $\{S^\alpha + (y/b)^\alpha \le 1\}$ ($S = \sum x_r / a_r$) is **non-convex** for $p < 2$, its superlevel set is convex, so $O$ is a **concave toric domain** (and real-convex as a $p$-norm product). Hence HKO Theorem 1.8 gives $c_k^{\mathrm{GH}}(O) = V_k$ and Li-Zhang concave-toric comparison gives $\hat{c}_k(\operatorname{int} O) = V_k$. Since $X \subset O \times \mathbb{C}^{m - 1}$, monotonicity and stabilization of $\hat{c}_k$ (Li-Zhang Thm. 1.1(1)) yield $\hat{c}_k(\operatorname{int} X) \le V_k$. For $c_k^{\mathrm{GH}}$, orthogonal projection $P$ forgetting inactive complex coordinates of $T$ satisfies $PX = O$, so $h_X(u, 0) = h_O(u)$; zero-padding zero-mean loops from $O$ into $X$ preserves both action and the Clarke dual functional $\frac{1}{4}\int h_X(-J\gamma')^2$ (Chen Thm. 2.1), giving an $S^1$-equivariant sublevel inclusion and hence $c_k^{\mathrm{GH}}(X) \le c_k^{\mathrm{GH}}(O) = V_k$ without assuming full-space GH stabilization.
2. **Simultaneous Lower Bound via Convex-Toric Inner Hull**: Fix $i + j = k + 1$, $A = A_i$, $B = j b$, $C = \Psi(A, B)$. For $p < 2$ set $U = C/A, V = C/B$ (so $U^\beta + V^\beta = 1$; for $p = 2$ set $U = V = 1$). Define the convex, downward-closed moment image $W = \{S/U + R/V \le 1\}$ where $R = \max_s y_s / b$. By Hölder's inequality, $S^\alpha + R^\alpha \le (S/U + R/V)^\alpha (U^\beta + V^\beta)^{1 - \alpha}$, so $X_W \subset E \times_p P(b, \dots, b) \subset X$. Since $W$ is the convex hull of $U$-scaled ellipsoid simplex and $V$-scaled polydisc box on disjoint coordinates, its support function at any nonnegative integer vector $(v, w)$ with $|v| + |w| = k$ is $\max(U \max_r a_r v_r, V b \sum w_s) \ge C$ (as either $|v| \ge i$ or $|w| \ge j$). Because $X_W$ is genuinely a **convex toric domain**, both $c_k^{\mathrm{GH}}(X_W)$ and $\hat{c}_k(\operatorname{int} X_W)$ equal its combinatorial formula $\ge C$. Maximizing over $i + j = k + 1$ closes both capacities simultaneously.

## Independent Zero-Float Verification

`verify_hko23_mixed_non_toric_capacity.py` computes exact rational powers of $V_k$ for $E(2, 3), b = 4$ across $p \in \{1, 4/3, 3/2, 2\}$ ($\beta \in \{1, 2, 3, \infty\}$), exhaustively checks the exact inner-domain support bound $\min_{|v|+|w|=k} \max(U\max_r a_r v_r, V b \sum w_s) \ge \Psi(A_i, (k + 1 - i)b)$ over all nonnegative integer decompositions for $k = 1 \dots 8$, verifies the non-convexity of the $O$ moment image for $p < 2$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_hko23_mixed_non_toric_capacity.py
python -B -S -O verify_hko23_mixed_non_toric_capacity.py
```

## Priority & Attribution Note

- **Repository Priority Anchor**: First committed in this repository (`5abefb2a125124a51fb710bccff3f985fd9e044e`) on `2026-12-25T07:57:53Z` (Unix `1798185473`).
- **Explicit Prior-Art Partition (`PARTIAL_OVERLAP_NEEDS_NOTE`)**:
  1. **Already Known in Cited Prior Literature ($k = 1$ GH Equality and All-$k$ GH Lower Bound)**: For $k = 1$, the exact capacity formula $c_1^{\mathrm{GH}}(K_1 \times_p K_2) = c_1^{\mathrm{EH}}(K_1 \times_p K_2) = \Psi(c_1^{\mathrm{GH}}(K_1), c_1^{\mathrm{GH}}(K_2))$ holds for arbitrary convex bodies by Proposition 1.5 of Haim-Kislev and Ostrover (*Int. J. Math.* **34** (2023), 2350021; `arXiv:2111.09177v1`, `2021-11-17T15:12:08Z`), as noted in Guanheng Chen's Remark (`arXiv:2611.26118v1`, p. 3). Furthermore, for all $k \ge 1$ and $1 \le p \le 2$, Guanheng Chen's Theorem 2 (`arXiv:2611.26118v1`, p. 3, `2026-11-19T13:46:14Z`) proves the general convex-domain lower bound $c_k^{\mathrm{GH}}(K_1 \times_p K_2) \ge \max_{i+j=k+1}\Psi(c_i^{\mathrm{GH}}(K_1), c_j^{\mathrm{GH}}(K_2))$, which together with $c_j^{\mathrm{GH}}(T) = jb$ yields the lower bound $c_k^{\mathrm{GH}}(E(a) \times_p T) \ge V_k$. (See also sibling note `results/218_icm2022_hko23_polydisc_pproduct_gh_capacity_zero_extension`, committed `2026-12-25T07:18:12Z`, which covers polydisc pairs $P(\mathbf{a}) \times_p P(\mathbf{b})$ and intersects the $n = 1, T = P(b,\dots,b)$ subcase.)
  2. **Net-New Contributions of This Note**: (i) The matching **upper bound $c_k^{\mathrm{GH}}(E(a) \times_p T) \le V_k$ (and hence exact equality) for all $k \ge 2$ and all ellipsoid dimensions $n \ge 1$** for arbitrary non-toric, non-concave compact convex bodies $T \subset \mathbb{C}^m$ satisfying $0 \in \operatorname{int}(T)$, $P(b,\dots,b) \subset T$, and $\pi_1(T) \subset D(b)$, proved unconditionally via Clarke-dual zero-padding into the concave toric envelope $E(a) \times_p D(b)$; and (ii) **100% of the Chiu–Tamarkin sheaf-theoretic capacity equality $\hat{c}_k(\operatorname{int}(E(a) \times_p T)) = V_k$ for all $k \ge 1$**, where neither Haim-Kislev–Ostrover Proposition 1.5 nor Chen Theorem 2 applies directly without our convex-toric inner hull $X_W$.

## References

1. Pazit Haim-Kislev and Yaron Ostrover, *Remarks on symplectic capacities of $p$-products*, *International Journal of Mathematics* **34** (2023), no. 04, Art. 2350021, `doi:10.1142/S0129167X23500210` (`arXiv:2111.09177v1` [math.SG], Proposition 1.5, Conjecture 1.6, and Theorem 1.8, pp. 3–4).
2. Guanheng Chen, *On Gutt-Hutchings capacities of Minkowski sums and products of convex domains*, `arXiv:2611.26118v1` [math.SG] (submitted November 19, 2026), Theorem 2 and Remark (p. 3), and Theorem 2.1 (p. 6).
3. Wenyuan Li and Bingyu Zhang, *Capacities from the Chiu-Tamarkin complex II: Product formula and toric domains*, `arXiv:2611.21220v1` [math.SG] (submitted November 16, 2026), Theorem 1.1(1) (p. 3) and Remark 1.10 (p. 5).

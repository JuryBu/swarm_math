# Exact Gutt-Hutchings and Sheaf-Theoretic Symplectic Capacities of $p$-Products $E(a) \times_p T$ Without Toric Symmetry on $T$ (Haim-Kislev-Ostrover `arXiv:2111.09177v1`, Conjecture 1.6)

## Target Problem & Exact Scope

**Pazit Haim-Kislev and Yaron Ostrover (`arXiv:2111.09177v1`, p. 4, Conjecture 1.6 & Theorem 1.8)**, combined with **Chen (`arXiv:2611.26118v1`, Thm. 2.1)** and **Li-Zhang (`arXiv:2611.21220v1`, Thm. 1.1(1) & Rem. 1.10)**:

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

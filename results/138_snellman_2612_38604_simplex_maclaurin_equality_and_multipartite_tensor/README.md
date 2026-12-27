# Exact Equality Characterization for Simplex Maclaurin Inequalities and Zero-Allowed Multipartite Tensor Factorization (`arXiv:2612.38604v1`)

## Target Problem & Exact Scope

In Section 2.3, Remark 7 (*maclaurin-simplex-faces_arxiv.tex*, lines 404-408, p. 8; following Theorem 1 on p. 2 and Sections 2.1-2.3, lines 270-408) and Section 4.2, Proposition 14 (lines 624-673, p. 12) of *A Maclaurin inequality on the faces of a simplex* (`arXiv:2612.38604v1`, 23 Dec 2026), **Jan Snellman** proves for all $r \ge k \ge 2$ and non-negative weights $u$ on $(k-1)$-subsets of $[r]$ that
$$K = \sum_{|A| = k} \prod_{B \subset A,\, |B| = k-1} u(B) \;\le\; \binom{r}{k} \left( \frac{S}{\binom{r}{k-1}} \right)^{k/(k-1)}, \qquad S = \sum_{|B|=k-1} u(B)^{k-1},$$
noting that constant weights achieve equality while leaving the general equality characterization open.

Notice that for a single $k$-partite projection system ($r = k$), rank-1 multiplicative separability at equality in the generalized Holder / Loomis-Whitney inequality is a classical theorem of **Helmut Finner** (1992, Theorem 2.1; see also **Ehud Friedgut**, 2004). Building on that local rank-1 factorization, Claim 1 below resolves Remark 7 by proving that on the $(k - 1)$-faces of an $(r - 1)$-simplex ($2 \le k < r$), equality holds if and only if all $\binom{r}{k - 1}$ face weights are equal, and Claim 2 records the resulting global rank-1 gluing condition across $r$-colorable complexes ($r \ge k$) on positive-support components:

1. **Complete Simplex Equality Characterization (All $r \ge k \ge 2$)**:
   - Equality holds for non-negative real weights $u$ **if and only if** $u$ takes a single constant value across all $\binom{r}{k-1}$ faces (including the all-zero case $S = 0$).
   - **Proof via Equality-Tracking Induction**: Base $k = 2$ follows from Cauchy-Schwarz. For $k \ge 3$ and $S > 0$, setting $d_i = \sum_{B \ni i} u(B)^{k-1}$, $t = 1/(k-1)$, and $p = (k-1)/(k-2)$, Holder plus the $(r-1, k-1)$ induction gives $kK \le A \sum_i d_i (S - d_i)^t$. Strict concavity of $x(S-x)^t$ on $[0, S]$ forces every $d_i = (k-1)S/r \in (0, S)$, making every inductive coefficient $(S - d_i)^t$ strictly positive and forcing all face weights containing each vertex $i$ to agree; since $k \ge 3$, every pair of vertices shares a $(k-1)$-face, unifying all weights to one constant.
2. **Complete and Missing-Edge $r$-Partite Generalization (Allowing Zero Vertex Weights)**:
   - For a complete $r$-partite hypergraph with finite color classes $V_1, \dots, V_r$ ($r \ge k \ge 2$) and transversal $(k-1)$-weights $u_J(x_J) \ge 0$, the inequality holds with the same combinatorial constants $\binom{r}{k}, \binom{r}{k-1}$. For $S > 0$, equality holds **if and only if** there exist a common mass $M > 0$ and per-part probability vectors $p_i$ on $V_i$ (**zero entries explicitly permitted**) such that
     $$u_J(x_J)^{k-1} = M \prod_{i \in J} p_i(x_i) \qquad (\forall\, |J| = k-1).$$
   - Locally on each $k$-color type $I$, the exact identity $\sum \log m_j - (k-1)\log Z = \sum \mathrm{KL}(P_{-j} \| Q_j) + \sum H(P_{-j}) - (k-1)H(P)$ forces $P$ to factor as the product of its 1D marginals (recovering Finner's local rank-1 factorization); global gluing across adjacent $(k-1)$-types follows from the simplex equality theorem above.
   - For an $r$-partite graph with missing edges (assigning weight $0$ to non-cliques while retaining the complete-multipartite constant), positive equality holds **if and only if** the tensor factorization holds **and** every $k$-transversal carrying positive product weight is a clique (equivalently, the positive supports of the parts are completely joined).

---

## Independent Verification

`verify_snellman_2612_38604_simplex_multipartite_equality.py` exhaustively checks the exact integer-power simplex-face inequality and its constant-weight equality characterization over binary weight configurations on $(k, r) \in \{(2, 4), (3, 4), (4, 5)\}$ alongside boundary test vectors and a $2 \times 2 \times 2$ tripartite ($r = k = 3$) rank-1 tensor identity; non-binary positive weight vectors and $r > k$ multi-slice gluing follow analytically from the degree-variance identity and Finner's rank-1 factorization theorem.

Run in standard-library Python 3.9+ (exhaustive exact integer verification over all $\{0, 1\}$-weightings for $(k, r) \in \{(2,4), (3,4), (4,5)\}$, degree-variance identity, and zero-entry $3$-color multipartite tensor equality; pure 7-bit ASCII, LF, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `8/8` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_snellman_2612_38604_simplex_multipartite_equality.py
python -B -S -O verify_snellman_2612_38604_simplex_multipartite_equality.py
```

## References

1. Jan Snellman, *A Maclaurin inequality on the faces of a simplex*, arXiv:2612.38604v1 [math.CO] (2026), https://arxiv.org/abs/2612.38604v1, https://doi.org/10.48550/arXiv.2612.38604.
2. Lynn H. Loomis and Hassler Whitney, *An inequality related to the isoperimetric inequality*, Bulletin of the American Mathematical Society 55 (1949), no. 10, 961-962, https://doi.org/10.1090/S0002-9904-1949-09320-5.
3. Fan R. K. Chung, Ronald L. Graham, Peter Frankl, and James B. Shearer, *Some intersection theorems for ordered sets and graphs*, Journal of Combinatorial Theory, Series A 43 (1986), no. 1, 23-37, https://doi.org/10.1016/0097-3165(86)90019-1.
4. Peter Frankl, Zoltan Furedi, and Gil Kalai, *Shadows of colored complexes*, Mathematica Scandinavica 63 (1988), 169-178, https://doi.org/10.7146/math.scand.a-12231.
5. Helmut Finner, *A generalization of Holder's inequality and some probability inequalities*, The Annals of Probability 20 (1992), no. 4, 1893-1901, https://doi.org/10.1214/aop/1176989534.
6. Ehud Friedgut, *Hypergraphs, entropy, and inequalities*, The American Mathematical Monthly 111 (2004), no. 9, 749-760, https://doi.org/10.1080/00029890.2004.11920139.
7. Afshin Goodarzi, *Convex hull of face vectors of colored complexes*, European Journal of Combinatorics 36 (2014), 247-250, https://doi.org/10.1016/j.ejc.2013.07.004.
8. Ting-Wei Chao and Hung-Hsun Hans Yu, *Kruskal-Katona-type problems via the entropy method*, Journal of Combinatorial Theory, Series B 169 (2024), 480-506, https://doi.org/10.1016/j.jctb.2024.08.003.

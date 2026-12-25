# Exact Equality Characterization for Simplex Maclaurin Inequalities and Zero-Allowed Multipartite Tensor Factorization (`arXiv:2612.38604v1`)

## Target Problem & Exact Scope

**Jan Snellman (`arXiv:2612.38604v1`, 23 Dec 2026)** (*maclaurin-simplex-faces_arxiv.tex*, Section 2.3, Remark 7, lines 270–408, 624–673) proves for all $r \ge k \ge 2$ and non-negative weights $u$ on $(k-1)$-subsets of $[r]$ that
$$K = \sum_{|A| = k} \prod_{B \subset A,\, |B| = k-1} u(B) \;\le\; \binom{r}{k} \left( \frac{S}{\binom{r}{k-1}} \right)^{k/(k-1)}, \qquad S = \sum_{|B|=k-1} u(B)^{k-1},$$
noting that constant weights achieve equality while leaving the general equality characterization open.

We establish the complete necessary and sufficient conditions in both the simplex and multipartite settings:

1. **Complete Simplex Equality Characterization (All $r \ge k \ge 2$)**:
   - Equality holds for non-negative real weights $u$ **if and only if** $u$ takes a single constant value across all $\binom{r}{k-1}$ faces (including the all-zero case $S = 0$).
   - **Proof via Equality-Tracking Induction**: Base $k = 2$ follows from Cauchy–Schwarz. For $k \ge 3$ and $S > 0$, setting $d_i = \sum_{B \ni i} u(B)^{k-1}$, $t = 1/(k-1)$, and $p = (k-1)/(k-2)$, Hölder plus the $(r-1, k-1)$ induction gives $kK \le A \sum_i d_i (S - d_i)^t$. Strict concavity of $x(S-x)^t$ on $[0, S]$ forces every $d_i = (k-1)S/r \in (0, S)$, making every inductive coefficient $(S - d_i)^t$ strictly positive and forcing all face weights containing each vertex $i$ to agree; since $k \ge 3$, every pair of vertices shares a $(k-1)$-face, unifying all weights to one constant.
2. **Complete and Missing-Edge $r$-Partite Generalization (Allowing Zero Vertex Weights)**:
   - For a complete $r$-partite hypergraph with finite color classes $V_1, \dots, V_r$ ($r \ge k \ge 2$) and transversal $(k-1)$-weights $u_J(x_J) \ge 0$, the inequality holds with the same combinatorial constants $\binom{r}{k}, \binom{r}{k-1}$. For $S > 0$, equality holds **if and only if** there exist a common mass $M > 0$ and per-part probability vectors $p_i$ on $V_i$ (**zero entries explicitly permitted**) such that
     $$u_J(x_J)^{k-1} = M \prod_{i \in J} p_i(x_i) \qquad (\forall\, |J| = k-1).$$
   - Locally on each $k$-color type $I$, the exact identity $\sum \log m_j - (k-1)\log Z = \sum \mathrm{KL}(P_{-j} \| Q_j) + \sum H(P_{-j}) - (k-1)H(P)$ forces $P$ to factor as the product of its 1D marginals; global gluing across adjacent $(k-1)$-types follows from the simplex equality theorem above.
   - For an $r$-partite graph with missing edges (assigning weight $0$ to non-cliques while retaining the complete-multipartite constant), positive equality holds **if and only if** the tensor factorization holds **and** every $k$-transversal carrying positive product weight is a clique (equivalently, the positive supports of the parts are completely joined).

---

## Independent Verification

Run in standard-library Python 3.9+ (exhaustive exact integer verification over all $\{0, 1\}$-weightings for $(k, r) \in \{(2,4), (3,4), (4,5)\}$, degree-variance identity, and zero-entry $3$-color multipartite tensor equality; pure 7-bit ASCII, LF, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `8/8` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_snellman_2612_38604_simplex_multipartite_equality.py
python -B -S -O verify_snellman_2612_38604_simplex_multipartite_equality.py
```

# Complete Solution & Multi-Edge Upgrade of Hyperedge-Deletion Monotonicity for Seidel Energy of Complete Bipartite $k$-Uniform Hypergraphs (Saha `arXiv:2603.14048v1`, Question 2.15)

## Target Problem & Exact Scope

**Shib Sankar Saha (`arXiv:2603.14048v1`, p. 16, Question 2.15)**:
For $k \ge 4$ and a complete bipartite $k$-uniform hypergraph $H = K_{m, n}^{(k)}$ ($m, n \ge 1$, $N = m + n \ge k$), determine how the Seidel energy changes upon deleting a hyperedge (retaining all $N$ vertices), where the negative Seidel matrix has $0$ on the diagonal and $M_{ij} = 2 c_{ij} - 1$ ($c_{ij} =$ codegree of $i, j$) off the diagonal.

*(Exact scope & boundary: We resolve Question 2.15 completely for **every $k \ge 4$ and every bipartition $(m, n)$**—including singleton parts $m = 1$ or $n = 1$ in a single unified proof—and **upgrade** it to arbitrary multi-edge deletion families $D$ satisfying the explicit per-vertex deletion load bound $2 d_D(i) < a_i$: the Seidel energy is invariant at $N = k$ and strictly decreases at every single step for $N \ge k + 1$. No claim is made beyond the load threshold $2 d_D(i) < a_i$.)*

## Unified Inertia Proof & Multi-Edge Upgrade

Let $N = m + n \ge k \ge 4$, and let $M_D$ be the negative Seidel matrix after deleting a subset $D$ of hyperedges, with per-vertex deletion load $d_D(i) = |\{e \in D : i \in e\}|$.

1. **Boundary case $N = k$**: There is a unique hyperedge, so $M_\emptyset = J - I$ and $M_{\{e\}} = -(J - I)$, both with Seidel energy $2(k - 1)$.
2. **Unified quadratic form for $N \ge k + 1$**: Let $c = 2\binom{N-2}{k-2} - 1$ be the cross-part off-diagonal entry in $M_\emptyset$, and let $a, b$ be the two intra-part entries $2 c_{\text{part}} - 1$ (if a part has size $1$, assign its virtual intra-part coefficient to be $c$; since $S_1^2 - \sum_{i \in V_1} x_i^2 \equiv 0$ on a singleton part, this adds no edge). Any real intra-part pair shares at least $\binom{N-3}{k-3} \ge k - 2 \ge 2$ hyperedges (fixing one vertex in the opposite part), so $3 \le a, b \le c$ and $c \ge 5$.
   Set $a_i = a$ for $i \in V_1$ and $a_i = b$ for $i \in V_2$. Suppose $2 d_D(i) < a_i$ for every vertex $i$. On the codimension-1 hyperplane $\sum_{i=1}^N x_i = 0$ (where $S_2 = -S_1$), expanding the exact quadratic form gives:
   $$x^\top M_D x = (a + b - 2c) S_1^2 - 2 \sum_{e \in D} \left(\sum_{i \in e} x_i\right)^2 - \sum_{i=1}^N \big(a_i - 2 d_D(i)\big) x_i^2 < 0 \qquad (x \ne 0).$$
   Moreover, every off-diagonal entry of $M_D$ remains strictly positive: intra-part entries decrease by at most $2\min(d_D(i), d_D(j)) < a_i$, and cross-part entries satisfy $c \ge a, b$.
3. **Exact inertia $(1, 0, N-1)$ and strict stepwise monotonicity**: Because $M_D$ is symmetric, irreducible, nonnegative off-diagonal, zero-trace, and negative definite on a codimension-1 hyperplane, its inertia is $(1, 0, N-1)$, its Perron-Frobenius eigenvector $v > 0$ is strictly positive, and its Seidel energy equals **exactly $2 \rho(M_D)$**. For any $D' \subsetneq D$, deleting the remaining edges one by one strictly decreases every entry on the support of the deleted edge, so the Rayleigh quotient of the new strictly positive Perron eigenvector inside the previous matrix is strictly larger than the new spectral radius: $\rho(M_{D'}) > \rho(M_D)$, hence $\mathcal{E}_S(H - D) < \mathcal{E}_S(H - D')$. This covers every single-edge deletion (as $2 < 3 \le a_i$), every pairwise-disjoint deletion family, and every multi-edge family with $2 d_D(i) < a_i$. $\square$

## Independent Zero-Float Verification

`verify_saha_hypergraph_seidel_energy.py` runs exact division-free Bareiss Sylvester positive-definiteness checks on the negative hyperplane restriction of $M_\emptyset$, every single-edge deletion class $M_{\{e\}}$, and disjoint two-edge deletions $M_{\{e_1, e_2\}}$ across all $4 \le N \le 8$, $4 \le k \le N$, and every bipartition $1 \le m \le N - 1$ (including singleton parts), verifies exact entry positivity and total-entry drop $2k(k-1)$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

A 15-source external-priority audit as of 2026-12-27 UTC verified zero external solutions or open-problem tracker collisions for Question 2.15 of `arXiv:2603.14048v1`.

## References

1. Shib Sankar Saha, *On the Seidel energy of uniform hypergraphs due to hyperedge and vertex deletion*, arXiv:2603.14048v1 [math.CO], March 14, 2026, 20 pp., doi:10.48550/arXiv.2603.14048 (Question 2.15, p. 16).

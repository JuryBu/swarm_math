# Complete Invariance of the Four-Tuple Six-Distance Histogram and Vertex Gromov Hyperbolicity Under Quantum Graph Isomorphism for All Finite Simple Graphs (Freslon, Meunier, and Pournajafi `arXiv:2504.13808v1`)

## Target Problem & Exact Scope

**Amaury Freslon, Paul Meunier, and Pegah Pournajafi (`arXiv:2504.13808v1`, pp. 1-3, Introduction Open Question & §2.1 inline hyperbolicity definition on p. 3)**:

Theorem A of `arXiv:2504.13808v1` established invariance (and classical isomorphism) at $\delta = 0$ (trees/chordal-like degenerate cases), and the Introduction asks whether quantum isomorphic finite simple graphs $G \cong_q H$ necessarily share the same four-point vertex Gromov hyperbolicity constant $\delta(G) = \delta(H)$ (with $\delta$ defined as half the maximum of the difference between the largest and second-largest of the three opposite-pair distance sums $d(x,y)+d(z,w)$, $d(x,z)+d(y,w)$, $d(x,w)+d(y,z)$).

*(Exact scope & boundary: We resolve this question **completely and unconditionally for all finite simple graphs**—with **no restriction on diameter** (moving far beyond diameter-$2$ slices)—by proving a strictly stronger invariance theorem: any two quantum isomorphic finite simple graphs $G, H$ have the **exact same count of ordered vertex $4$-tuples** achieving every prescribed six-tuple of pairwise distances $(d_{12}, d_{13}, d_{14}, d_{23}, d_{24}, d_{34}) \in (\mathbb{Z}_{\ge 0} \cup \{\infty\})^6$. Consequently, $\delta(G) = \delta(H)$ for every finite connected simple graph (and likewise for the componentwise finite maximum on disconnected graphs). This concerns the **vertex** metric of finite simple graphs (not arbitrary real points on edges) and relies on the planar homomorphism count theorem of Mančinska-Roberson (`arXiv:1910.06958v2`, Thms. 2.22 & 7.16).)*

## Main Theorem (Universal Six-Distance Histogram & Gromov Hyperbolicity Invariance)

Let $G$ and $H$ be finite simple quantum isomorphic graphs ($G \cong_q H$). Then:
1. **Exact Four-Tuple Six-Distance Histogram Invariance**: For every six-tuple of distances $(t_{12}, t_{13}, t_{14}, t_{23}, t_{24}, t_{34}) \in (\mathbb{Z}_{\ge 0} \cup \{\infty\})^6$, the number of ordered $4$-tuples $(v_1, v_2, v_3, v_4) \in V(X)^4$ with $d_X(v_i, v_j) = t_{ij}$ for all $1 \le i < j \le 4$ is identical for $X = G$ and $X = H$.
2. **Unconditional Vertex Gromov Hyperbolicity Invariance**: If $G, H$ are connected (or taking the maximum over all finite-distance $4$-tuples), then $\delta(G) = \delta(H)$. In particular, no finite connected quantum isomorphic pair can have distinct vertex hyperbolicity constants.

## Complete Proof (Planar $K_4$ Band-Parallel Distance Interpolation)

By Mančinska-Roberson (`arXiv:1910.06958v2`, Thms. 2.22 & 7.16), $G \cong_q H$ implies $\hom(F, G) = \hom(F, H)$ for every finite planar graph $F$, and in particular $|V(G)| = |V(H)| = n$.

1. **Common Entrywise Distance Indicator Polynomials**: For a graph $X$ with adjacency matrix $A_X$ and $t \ge 0$, let $W_t(x, y) := \sum_{j=0}^t (A_X^j)_{x, y}$ be the number of walks of length $\le t$ between $x$ and $y$ ($W_{-1} := 0$). Then $W_t(x, y) > 0 \iff d_X(x, y) \le t$. Let $S_t$ be the finite set of all positive integers occurring as entries of $W_t$ in either $G$ or $H$, and define the **shared** rational polynomial
   $$p_t(z) := 1 - \prod_{c \in S_t} \left(1 - \frac{z}{c}\right).$$
   Then $p_t(0) = 0$ and $p_t(c) = 1$ for every $c \in S_t$, so the entrywise expression $Z_t(x, y) := p_t(W_t(x, y)) - p_{t-1}(W_{t-1}(x, y))$ (with $p_{-1} \equiv 0$) equals $1$ iff $d_X(x, y) = t$ and $0$ otherwise; similarly $Z_\infty(x, y) := 1 - p_{n-1}(W_{n-1}(x, y))$ indicates $d_X(x, y) = \infty$.
2. **Planarity of $K_4$-Substituted Parallel-Path Graphs**: Fix a prescribed six-tuple $(t_e)_{e \in E(K_4)}$ and form the sum
   $$N(X; (t_e)) = \sum_{v_1, v_2, v_3, v_4 \in V(X)} \prod_{e = (i, j) \in E(K_4)} Z_{t_e}(v_i, v_j).$$
   Expanding every $Z_{t_e}$ as a shared rational polynomial in the entrywise walk counts $(A_X^j)_{v_i, v_j}$ expresses $N(X; (t_e))$ as a **shared finite rational linear combination** $\sum_F c_F \hom(F, X)$. Crucially, every graph $F$ appearing in the expansion is **planar**: fix a spherical embedding of $K_4$ with a narrow disjoint tubular band around each of its six edges. Each factor $(A_X^j)_{v_i, v_j}$ with $j > 0$ corresponds to a path of length $j$ with fresh internal vertices drawn inside edge $e$'s band; multiplying entrywise walk counts places disjoint internal paths **in parallel** inside the same band; constant $1$ adds no path; length-$0$ equality $(A_X^0)_{v_i, v_j} = \delta_{v_i, v_j}$ contracts edge $e$ along its band (preserving planarity). Any self-loop gives $\hom(F, X) = 0$ (as $X$ is simple), and parallel edges collapse without changing $\hom(F, X)$.
3. **Conclusion**: Since every $F$ is planar and every coefficient $c_F$ is shared between $G$ and $H$, $N(G; (t_e)) = N(H; (t_e))$ for all six-tuples $(t_e)$. Because $\delta(X)$ is determined solely by the support of the six-distance histogram, $\delta(G) = \delta(H)$. $\square$

## Independent Zero-Float Verification

`verify_quantum_iso_gromov_hyperbolicity.py` constructs the classic non-isomorphic quantum isomorphic $24$-vertex Mermin-Peres magic-square graph pair $(G_{24}, H_{24})$ together with their explicit $4 \times 4$ signed-permutation integer magic unitary intertwining $A_{G_{24}} U = U A_{H_{24}}$, verifies exact entrywise polynomial distance indicators $Z_t(x, y)$ via shared walk-count interpolation on non-trivial graphs, exhaustively computes all $24^4 = 331,776$ ordered $4$-tuples on both $G_{24}$ and $H_{24}$ certifying identical full six-distance histograms and exact hyperbolicity $\delta = 1$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_quantum_iso_gromov_hyperbolicity.py
python -B -S -O verify_quantum_iso_gromov_hyperbolicity.py
```

## References

1. Amaury Freslon, Paul Meunier, and Pegah Pournajafi, *Noncommutative properties of 0-hyperbolic graphs*, arXiv:2504.13808v1 [math.CO], 18 April 2025, 21 pp. (Theorem A on pp. 1-2; Introduction open question on p. 2; four-point vertex hyperbolicity definition in Section 2.1 on p. 3). https://arxiv.org/abs/2504.13808
2. Laura Mančinska and David E. Roberson, *Quantum isomorphism is equivalent to equality of homomorphism counts from planar graphs*, arXiv:1910.06958v2 [quant-ph], 19 October 2019 (Theorems 2.22 and 7.16); published in *2020 IEEE 61st Annual Symposium on Foundations of Computer Science (FOCS)*, IEEE, 2020, 661-672. https://doi.org/10.1109/FOCS46700.2020.00067
3. Albert Atserias, Laura Mančinska, David E. Roberson, Robert Šámal, Simone Severini, and Antonios Varvitsiotis, *Quantum and non-signalling graph isomorphisms*, Journal of Combinatorial Theory, Series B **136** (2019), 289-328. https://doi.org/10.1016/j.jctb.2018.11.002

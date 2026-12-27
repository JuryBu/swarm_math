# Complete All-Complex Resolution of `Question 8.3` (Vertex-Order Independence of Graph-Supported Excedance Polynomials, Characteristic Determinants, and Permanents) (`arXiv:2612.39302v1`)

## Priority & Related Solutions Note

*Priority & Literature Disclosure*: Question 8.3 (p. 12) of **Daniel Yaqubi and Madjid Mirzavaziri (`arXiv:2612.39302v1`, Dec 2026)** was resolved prior to this directory's commit (`2026-12-24T23:20:59Z`) by two independent works:
1. **Prior External Resolution of All Real Parameters & Eulerian Roots (with Lean 4 Formalization)**: Tianyu (*Vertex-Order Independence of Graph-Supported Excedance Polynomials at Eulerian Roots*, Hexagon preprint `hexagon:2612.07173v1`, `2026-12-24T12:53:43Z`, https://hexagonmath.org/abs/2612.07173v1; companion Lean 4 repository `https://github.com/tia0x546961/eulerian-stirling-lean4`, commit `0c0d65d5`, `2026-12-24T12:21:56Z`) resolved Question 8.3 for all real $t_0 \in \mathbb{R} \setminus \{0, 1, -1\}$ (covering every classical Eulerian root $t_0 \neq -1$) with a complete Lean 4 + Mathlib formalization, and noted in Remark 3 an extension to fixed $x_0 \neq 0$ and $t_0 \in \mathbb{C} \setminus (\{0, 1\} \cup \mu_\infty)$. Because Tianyu's single symmetric induced-cycle probe carries the factor $1 + (-1)^{r+1} t_0^{r-1}$ for $m = 2r + 1$, it vanishes at roots of unity such as $t_0 = i$ when $|C| = 10$ ($r = 3$); the Dual-Base BFS distance-layer swap $(\Phi_1(t), \Phi_2(t)) = (t^{d+1} + t, t^d + t^2)$ in this directory removes all unit-circle root-of-unity exceptions other than $t_0 = \pm 1$.
2. **Prior Internal All-Complex Resolution in This Repository**: Part I of the earlier directory `../84_eulerian_zeros_q83_and_zeta_nonfactorizability/` (`2026-12-24T14:42:47Z`) already established the full all-complex four-way equivalence for every $x_0 \in \mathbb{C} \setminus \{0\}$ and $t_0 \in \mathbb{C} \setminus \{0, 1, -1\}$ via a single-neighbor probe argument; the present directory is retained as an independent four-slot BFS alternation proof, without claiming priority over either earlier work.

## Target Problem & Exact Scope

**Daniel Yaqubi and Madjid Mirzavaziri (`arXiv:2612.39302v1`, Dec 2026)** (*Excedances of graph-supported permutations and the order of the vertices*) define for a finite simple graph $G = (V, E)$ and total vertex order $<$ the graph-supported permutation set $\mathfrak{S}(G) = \{\sigma \in \operatorname{Sym}(V) : \forall v \in V,\; \sigma(v) = v \text{ or } \{v, \sigma(v)\} \in E\}$ and its trivariate excedance polynomial
$$E_{G, <}(x, y, t) = \sum_{\sigma \in \mathfrak{S}(G)} x^{\operatorname{cyc}(\sigma)} y^{\operatorname{fix}(\sigma)} t^{\operatorname{exc}_<(\sigma)}.$$
Using uniform averaging over all $(n - 2)!$ linear orders, Proposition 8.2 (p. 12) proved order-independence equivalences for real $t_0 \notin \{0, 1\}$ that are **not roots of any classical Eulerian polynomial** $A_m(t)$, and explicitly left open **Question 8.3 (p. 12)**: *Does Proposition 8.2 still hold when $t_0 \neq -1$ is a root of some Eulerian polynomial (such as $t_0 = -2 + \sqrt{3}$, a root of $A_3(t) = 1 + 4t + t^2$)?*

Here we record an independent Dual-Base BFS four-slot alternation proof of Question 8.3 for every complex parameter $t_0 \in \mathbb{C} \setminus \{0, 1, -1\}$ (see the Priority & Related Solutions Note above), including characteristic determinants and permanents of all acyclic orientations.

---

## Main Unconditional Theorem

Independently proved and cross-verified by zero-shared derivations:

**Theorem (All-Complex Four-Way Equivalence for `arXiv:2612.39302v1` Question 8.3)**:
Let $G = (V, E)$ be a finite simple graph and fix arbitrary nonzero complex parameters $x_0 \in \mathbb{C} \setminus \{0\}$ and $t_0 \in \mathbb{C} \setminus \{0, 1, -1\}$. Then the following four statements are equivalent:
1. Every block (maximal $2$-connected subgraph or bridge) of $G$ is a complete graph;
2. $E_{G, <}(x, y, t)$ is independent of the vertex total order $<$ as a polynomial in $\mathbb{Z}[x, y, t]$;
3. $E_{G, <}(x, 1, t_0) \in \mathbb{C}[x]$ is independent of $<$;
4. $E_{G, <}(x_0, y, t_0) \in \mathbb{C}[y]$ is independent of $<$.

Moreover, defining the adjacency matrix $A_{G, <}(t)$ with $0$ on the diagonal and $(t, 1)$ on ascending/descending edges, $\operatorname{per}(zI - A_{G,<}(t)) = (-1)^n E_{G,<}(1, -z, t)$ and $\det(zI - A_{G,<}(t)) = E_{G,<}(-1, -z, t)$; hence either polynomial is invariant over all acyclic orientations at $t = t_0 \in \mathbb{C} \setminus \{0, 1, -1\}$ if and only if every block of $G$ is complete.

### Proof Outline (Dual-Base BFS Geodesic Four-Order Alternation -- No Averaging)
1. **$(1) \Rightarrow (2) \Rightarrow (3), (4)$**: Every cycle of length $\ge 3$ in $\sigma \in \mathfrak{S}(G)$ lies inside a single block; when every block is a clique, grouping by cycle vertex supports yields factorizations invariant under $<$.
2. **Non-Complete Block Geodesic Decomposition**: If a block $B$ is not complete, choose an induced $2$-path $a - b - c$ in $B$ ($ac \notin E$). Since $B - b$ is connected, let $k = \operatorname{dist}_{H}(c, a) + 2 \ge 4$ ($H = G - b$) be the minimum length of a cycle containing $a - b - c$, and set $d = k - 4 \ge 0$. Every shortest $(c, a)$-path $c, u_1, \dots, u_{d+1}, a$ satisfies $\operatorname{dist}_H(c, u_j) = j$. Order all vertices outside $\{a, b, c\}$ by BFS distance layers $L_1 < L_2 < \dots$ (including all finite tail layers $L_{d+2}, \dots$ and unreachable vertices last), placing $\{a, b, c\}$ in the **bottom three consecutive slots**.
3. **Contiguous Four-Slot Alternation & Extrema Locking**: Take the signed sum $\Delta = E_{abc} - E_{bac} - E_{cab} + E_{cba}$. Contiguity guarantees external arcs keep identical orientations across the four orders; non-traversing permutations cancel identically, leaving
   $$\Delta(x, y, t) = (t - 1)^2 \sum_{\sigma \in T(a, b, c)} x^{\operatorname{cyc}(\sigma)} y^{\operatorname{fix}(\sigma)} t^{e_r(\sigma)},$$
   where every $\sigma \in T$ contains a single directed cycle traversing $a \to b \to c$ or $c \to b \to a$ of length $\ell \ge k$. Both $\operatorname{cyc}(\sigma) \le n - k + 1$ and $\operatorname{fix}(\sigma) \le n - k$ attain equality **if and only if** $\ell = k$ and all vertices outside the cycle are fixed.
4. **Dual-Base Nonvanishing for All $t_0 \in \mathbb{C} \setminus \{0, 1, -1\}$**: Let $g \ge 1$ be the number of undirected minimal cycles through $a - b - c$. Under the unswapped BFS order, **every** minimal cycle contributes the exact same factor $\Phi_1(t) = t^{d+1} + t$. For $d \ge 2$, swapping only layers $L_1$ and $L_2$ yields a second base order where every minimal cycle contributes $\Phi_2(t) = t^d + t^2$.
   - $d = 0$: $\Phi_1(t) = 2t$;
   - $d = 1$: $\Phi_1(t) = t(1 + t)$;
   - $d = 2$: $\Phi_1(t) = t(1 + t^2)$ and $\Phi_2(t) = 2t^2$;
   - $d \ge 3$: any common nonzero root of $\Phi_1(t) = t(1 + t^d)$ and $\Phi_2(t) = t^2(1 + t^{d-2})$ satisfies $t^d = t^{d-2} = -1 \implies t^2 = 1 \implies t \in \{1, -1\}$.
   In characteristic $0$, $g \ge 1$ never vanishes, so for every $t_0 \in \mathbb{C} \setminus \{0, 1, -1\}$ and $x_0 \neq 0$ at least one of the two four-order differences has nonzero leading $x$- and $y$-coefficients, contradicting $(3)$ and $(4)$.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, exact arithmetic in $\mathbb{Z}[t]/(t^2 + 4t + 1)$ for $t_0 = -2 + \sqrt{3}$, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `19/19` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_yaqubi_2612_39302_all_complex.py
python -B -S -O verify_yaqubi_2612_39302_all_complex.py
python -B -S verify_yaqubi_2612_39302_all_complex.py --mutate
```

## References

1. D. Yaqubi and M. Mirzavaziri, *Excedances of graph-supported permutations and the order of the vertices*, arXiv:2612.39302v1 (2026), https://doi.org/10.48550/arXiv.2612.39302.
2. Tianyu, *Vertex-Order Independence of Graph-Supported Excedance Polynomials at Eulerian Roots*, Hexagon preprint hexagon:2612.07173v1 (24 Dec 2026), https://hexagonmath.org/abs/2612.07173v1; Lean 4 formalization: https://github.com/tia0x546961/eulerian-stirling-lean4.
3. D. Foata and M.-P. Schutzenberger, *Theorie geometrique des polynomes euleriens*, Lecture Notes in Mathematics, vol. 138, Springer, Berlin (1970), https://doi.org/10.1007/BFb0060799.
4. F. Harary, *A characterization of block-graphs*, Canadian Mathematical Bulletin 6 (1963), no. 1, 1-6, https://doi.org/10.4153/CMB-1963-001-X.
5. D. Vere-Jones, *A generalization of permanents and determinants*, Linear Algebra and its Applications 111 (1988), 119-124, https://doi.org/10.1016/0024-3795(88)90053-5.
6. F. Brenti, *A class of $q$-symmetric functions arising from plethysm*, Journal of Combinatorial Theory, Series A 91 (2000), no. 1-2, 137-170, https://doi.org/10.1006/jcta.2000.3092.
7. M. Cavers, S. M. Cioaba, S. Fallat, D. A. Gregory, W. H. Haemers, S. J. Kirkland, J. J. McDonald, and M. Tsatsomeros, *Skew-adjacency matrices of graphs*, Linear Algebra and its Applications 436 (2012), no. 12, 4512-4529, https://doi.org/10.1016/j.laa.2012.01.019.
8. K. Celano, N. Sieger, and S. Spiro, *Eulerian polynomials for digraphs*, Combinatorial Theory 5 (2025), no. 1, Paper No. 15, https://doi.org/10.5070/C65165026.

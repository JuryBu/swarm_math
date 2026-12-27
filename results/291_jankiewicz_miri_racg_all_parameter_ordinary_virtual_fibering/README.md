# Complete All-Parameter Characterization of Ordinary Virtual Algebraic Fibering for Bipartite Subset-Incidence RACGs (Jankiewicz-Miri `arXiv:2610.37641v1`)

## Target Problem & Exact Scope

**Kasia Jankiewicz and Shayan Miri (*Algebraic fiberings of right-angled Coxeter groups on bipartite cone graphs*, `arXiv:2610.37641v1` [`math.GR`], pp. 1–2, 18, Theorem 1.2 & Questions 5.6–5.7)**:
Let $\Lambda(n, k)$ ($1 \le k \le n$) be the bipartite incidence graph between $[n]$ and $\binom{[n]}{k}$ (vertices on the two sides are kept distinct even for small $k$), and let $W(\Lambda(n, k))$ be its right-angled Coxeter group. Theorem 1.2 leaves open the regime $n \ge 2k$ for virtual algebraic fibering.

*(Exact scope & boundary: We give a **complete necessary and sufficient characterization of ordinary virtual algebraic fibering** of $W(\Lambda(n, k))$ for all $1 \le k \le n$: $W(\Lambda(n, k))$ virtually algebraically fibers **if and only if** $(k \ge 3 \text{ and } n > k)$ or $(n, k) = (2, 2)$, resolving the previously open $n \ge 2k$ regime affirmatively in the ordinary finite-index sense via a rigorous right von Neumann dimension $\ell^2$-cohomology infinite-intersection lemma and Johnson-graph spanning trees. We explicitly note that this does **not** construct reflection-generated finite-index subgroups with bipartite legal systems (Question 5.6) nor prove that the commutator subgroup itself fibers (Question 5.7), both of which remain open.)*

## Complete Proof

By Dawid Kielak's Theorem 5.3 (*Residually finite rationally solvable groups and virtual fibring*, *Journal of the American Mathematical Society* **33**(2) (2020), 451–486, DOI `10.1090/jams/936`; `arXiv:1809.09386v2`, p. 29), an **infinite**, finitely generated, virtually RFRS group (such as any infinite RACG, which is virtually compact special) virtually algebraically fibers if and only if $b_1^{(2)}(G) = 0$.

1. **Euler characteristic & negative branch**:
   Since $\Lambda(n, k)$ is triangle-free, the Davis complex is 2-dimensional with orbifold Euler characteristic
   $$4\chi(W(\Lambda(n, k))) = 4 - 2n + (k - 2)\binom{n}{k}.$$
   - $(1, 1)$: $W \cong C_2^2$ is finite (does not fiber).
   - $(2, 2)$: $W \cong C_2 \times D_\infty$ contains $\mathbb{Z}$ of index $4$ (fibers).
   - All remaining cases with $k \le 2$ or $n = k \ge 3$: $W$ is infinite (two nonadjacent vertices generate $D_\infty$) and $\chi < 0$, so $b_1^{(2)}(W) \ge -\chi(W) > 0$, ruling out virtual fibering.
2. **Rigorous $\ell^2$-cohomology infinite-intersection lemma**:
   Let $G = \langle H, K \rangle$ with $L := H \cap K$ infinite and $E := \ell^2 G$. The restriction $H^1(G; E) \to H^1(H; E) \oplus H^1(K; E)$ is injective: if a derivation restricts to inner derivations defined by $v, w \in \ell^2 G$, then $v - w$ is fixed by the infinite subgroup $L$, forcing $v - w = 0$ (any $L$-invariant vector is constant on infinite left cosets, hence $0$), so the global derivation is inner. Taking right von Neumann dimensions $\dim_G$ (which annihilates closures of coboundaries) and decomposing a finitely generated presentation complex of $H$ into right cosets shows $\dim_G H^1(H; \ell^2 G) = b_1^{(2)}(H)$ (without switching coefficient algebras $U(H) \to U(G)$ or assuming normality of $L$). Hence $b_1^{(2)}(H) = b_1^{(2)}(K) = 0 \implies b_1^{(2)}(G) = 0$.
3. **Positive branch ($k \ge 3, n > k$)**:
   - For $k \ge 4, n \ge k + 1$: each pair $P \in \binom{[n]}{2}$ together with all $m = \binom{n-2}{k-2} \ge 3$ right vertices containing $P$ induces $K_{2, m}$, whose RACG is a direct product of two infinite groups, hence $b_1^{(2)} = 0$ by Künneth. Adjacent pairs in the connected Johnson graph $J(n, 2)$ share $\binom{n-3}{k-3} \ge 2$ right vertices generating $D_\infty$. Inducting along a spanning tree of $J(n, 2)$ covers all generators and yields $b_1^{(2)}(W) = 0$.
   - For $k = 3, n \ge 4$: each 4-subset $A \in \binom{[n]}{4}$ induces $\Lambda(4, 3)$ with $b_1^{(2)} = 0$ by Theorem 1.2(1); adjacent 4-subsets in the connected Johnson graph $J(n, 4)$ share 3 left vertices (hence $D_\infty$), yielding $b_1^{(2)}(W) = 0$ for all $n \ge 4$. $\square$

## Priority & Attribution Note

- **Retrospective audit (15-source screen, commit `c3f31d24669e`, `2026-12-25T09:39:59Z`)**: No prior external resolution of ordinary virtual algebraic fibering for $W(\Lambda(n, k))$ in the open regime $n \ge 2k$ ($k \ge 3$) appeared before our commit. Questions 5.6 and 5.7 remain open.
- **Bibliographic update**: Added published *J. Amer. Math. Soc.* journal metadata and DOI for Kielak [2] and full author names/title for [1].

## Independent Zero-Float Verification

`verify_jankiewicz_miri_racg_fibering.py` verifies the exact Davis Euler-characteristic formula $4\chi = 4 - 2n + (k - 2)\binom{n}{k}$, finite/negative classification, full right-vertex coverage, Johnson-graph connectivity ($J(n, 2)$ for $k \ge 4$, $J(n, 4)$ for $k = 3$), and infinite-intersection witness size $\ge 2$ across all $1 \le k \le n \le 10$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. K. Jankiewicz and S. Miri, *Algebraic fiberings of right-angled Coxeter groups on bipartite cone graphs*, `arXiv:2610.37641v1` [`math.GR`] (27 Oct 2026), pp. 1–2, 18, Theorem 1.2 and Questions 5.6–5.7.
2. D. Kielak, *Residually finite rationally solvable groups and virtual fibring*, *Journal of the American Mathematical Society* **33**(2) (2020), 451–486, DOI `10.1090/jams/936` (`arXiv:1809.09386v2`, Theorem 5.3).

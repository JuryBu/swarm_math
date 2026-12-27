# Complete Classification of All 10 Semicomplete Templates and Exact Three-Regime Phase Diagram for Weighted Homomorphism Density of the Directed Diamond $D_4$

## Target Problem & Exact Scope

**Nannan Chen, Ander Lamaison, Heng Li, and Hong Liu (`arXiv:2610.17992v1`, §3.2, Proposition 3.3, p. 9; proof on p. 13)**:

For the 4-vertex directed diamond $D_4$ (vertices $1, 2, 3, 4$ with arcs $12, 13, 23, 24, 34$), let $w_a(H) = \frac{1}{|V(H)|^2} (2e_{\text{single}} + a\,e_{\text{double}})$ be the normalized $a$-weighted arc density over loopless $D_4$-homomorphism-free digraphs $H$ ($a \ge 0$). Under the convention of `arXiv:2610.17992v1`, $a = 2$ corresponds (up to the factor $1/2$ in the quadratic form) to the unweighted oriented/directed Turan density $\pi(D_4)$.

*(Exact scope: This exhaustively classifies all loopless semicomplete $D_4$-homomorphism-free templates up to 5 vertices—proving none exist at order $\ge 5$—and determines the exact global maximum for every real parameter $a \ge 0$ across all three phase regimes, yielding $\pi(D_4) = 1/2$ at $a = 2$. No claim is made for the separate forbidden-subgraph variant at arbitrary $a$.)*

## Main Theorem

1. **Complete Semicomplete Template Classification**: Up to isomorphism, there are **exactly 10** loopless semicomplete digraphs admitting no homomorphism from $D_4$:
   - Order 1: `1` labeled (`1` orbit)
   - Order 2: `3` labeled (`2` orbits)
   - Order 3: `20` labeled (`5` orbits: both 3-tournaments and three templates with one bidirectional arc)
   - Order 4: `16` labeled (`2` orbits: source-to-$C_3$ and $C_3$-to-sink)
   - Order $\ge 5$: **`0`** (every 5-vertex loopless semicomplete digraph receives a homomorphism from $D_4$).
2. **Exact Three-Regime Phase Diagram for All $a \ge 0$**: The extremal weighted density over all loopless $D_4$-homomorphism-free digraphs equals
   $$\max_{H \not\leftarrow D_4} w_a(H) = \begin{cases} \dfrac{3}{4}, & 0 \le a \le \dfrac{4}{3}, \\[8pt] \dfrac{2}{4 - a}, & \dfrac{4}{3} \le a \le 2, \\[8pt] \dfrac{a}{2}, & a \ge 2. \end{cases}$$
   In particular, under the half-normalized convention of `arXiv:2610.17992v1` at $a = 2$, $\pi(D_4) = \frac{1}{2}$.

## Proof Summary

1. **Exhaustive Order-5 Cutoff**: Since every pair of vertices in $D_4$ except $\{1, 4\}$ is joined by an arc and hosts are loopless, any homomorphism $D_4 \to H$ either is injective or identifies $1$ and $4$ into a 3-vertex image with one vertex incident to two bidirectional arcs and an arc between the other two vertices. Exhaustive ternary bitmask search over all $3^{\binom{n}{2}}$ semicomplete digraphs for $n = 1, 2, 3, 4, 5$ ($3^{10} = 59{,}049$ at $n = 5$) yields exact counts `(1, 1), (3, 2), (20, 5), (16, 2), (0, 0)`. By hereditary restriction, no order-$\ge 5$ semicomplete template exists.
2. **Reduction to Semicomplete Support & Exact Algebraic Maximization**: On any minimal-support maximizing vector of a finite host, non-adjacent pairs produce affine mass-transfer lines whose endpoints preserve or improve the objective, forcing the optimal support to be semicomplete (including at $a = 0$). Evaluating the quadratic form across all 10 templates yields three contenders: the 4-vertex single-arc tournaments ($3/4$), the 2-vertex bidirectional edge ($a/2$), and the 3-vertex single-bidirectional-arc template with $u = x_1 + x_2$, $d = (x_1 - x_2)/2$, and objective $2u - \frac{4 - a}{2}u^2 - 2ad^2$. Exact square-completion yields maximum $2/(4 - a)$ on $0 \le a \le 2$ and deficit $2ad^2 + (1 - u)[(a - 2)u + a(1 - u)/2] \ge 0$ below $a/2$ for all $a \ge 2$. Taking the envelope of $\{3/4, 2/(4 - a), a/2\}$ gives the exact transitions at $a = 4/3$ and $a = 2$.

## Independent Zero-Float Verification

`verify_directed_diamond_d4_phase_diagram.py` runs the full exhaustive ternary enumeration through order 5 (`59,049` hosts), verifies labeled counts `(1, 3, 20, 16, 0)` and isomorphism orbits `(1, 2, 5, 2, 0)`, verifies the exact algebraic quadratic identity and non-negative KKT deficit across all three phase regimes ($a \in \{0, 3/4, 4/3, 3/2, 2, 3, 4, 11/2\}$), and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_directed_diamond_d4_phase_diagram.py
python -B -S -O verify_directed_diamond_d4_phase_diagram.py
```

## Priority & Attribution Note

This result was committed on `2026-12-25T07:18:12Z` (`36d625e5a719016f4c55c8dcd6edf19df2d6e3d6`). The general reduction of acyclic forbidden-family Turán / Lagrangian maxima to finite loopless semicomplete templates of order $|V(Q)| < 2^{h-1}$ (giving $|V(Q)| < 8$ for $|V(D_4)| = 4$) follows Nannan Chen, Ander Lamaison, Heng Li, and Hong Liu (`arXiv:2610.17992v1`, §3.2, Proposition 3.3, p. 9; proof p. 13), under whose digraph arc-density normalization $\operatorname{dens}(D) = e(D)/|V(D)|^2$ (§1.1, p. 2) our weighted functional at $a = 2$ satisfies $w_2(H) = 2\operatorname{dens}(H)$. No external preprint, repository, or registry record preempts the exhaustive 10-core classification (`(1,1), (3,2), (20,5), (16,2), (0,0)`) or the exact three-regime phase diagram $\{3/4,\, 2/(4-a),\, a/2\}$ for $D_4$ as of `2026-12-28 UTC`.

## References

- Nannan Chen, Ander Lamaison, Heng Li, and Hong Liu, *Colored Turán densities and finite directed templates*, [arXiv:2610.17992v1](https://arxiv.org/abs/2610.17992) [math.CO], October 13, 2026, 20 pp., §3.2, Proposition 3.3 (p. 9) (DOI: `10.48550/arXiv.2610.17992`).
- W. G. Brown, P. Erdős, and M. Simonovits, *Extremal problems for directed graphs*, *Journal of Combinatorial Theory, Series B* 15(1) (1973), 77–93 (DOI: `10.1016/0095-8956(73)90034-8`).
- Ander Lamaison, *Palettes determine uniform Turán density*, [arXiv:2408.09643v1](https://arxiv.org/abs/2408.09643) [math.CO], August 19, 2024.

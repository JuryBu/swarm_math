# Exact Exhaustive Certificate of an 8-Dimensional 15-Vertex Smooth Fano Polytope with Unimodular Defect 2 and No Independent Transversal (Tu `arXiv:2610.26125v1/v2`)

## Target Problem & Exact Scope

**Binnan Tu (`arXiv:2610.26125v1`, Definition 1.2 p. 3, Example 7.3 p. 11, and Question 8.5 p. 13; revised as `arXiv:2610.26125v2`, Definitions 1.1–1.2 p. 2, Theorem A p. 3, Lemma 2.4 p. 5, and Conjecture 2.6 p. 7)**:

The unimodular defect $\operatorname{ud}(S)$ of a smooth Fano polytope $P = \operatorname{conv}(S) \subset \mathbb{R}^d$ counts the minimum number of vertices whose deletion leaves all remaining $d \times d$ minors in $\{0, \pm 1\}$ (allowing rank drop; defined in `v1` Def. 1.2 and `v2` Def. 1.1); the independent unimodular defect $\operatorname{ud}_{\mathrm{ind}}(S)$ (`v1` Def. 1.2; omitted in `v2`, where Def. 1.2 defines semisimple Demazure roots) restricts deletions to independent sets in the 1-skeleton.

*(Exact scope, prior-art note & erratum fix: In `arXiv:2610.26125v1` Example 7.3 (p. 11), Binnan Tu already exhibited a 5-dimensional 9-vertex smooth Fano polytope `F.5D.0052` from the Benjamin Lorenz and Andreas Paffenholz database satisfying $\operatorname{ud} = 2$ and $\operatorname{ud}_{\mathrm{ind}} = \infty$, so the separation phenomenon itself is attributed to `v1` Example 7.3 rather than claimed as new. Furthermore, correcting an earlier misstatement in this README, `arXiv:2610.26125v2` Lemma 2.4 (p. 5) gives only a rank criterion for two vertices to support a semisimple Demazure root (and Theorem A, p. 3 equates $\operatorname{ud}(Q^{\oplus 3}) \le 2$ with the existence of a semisimple Demazure root); whether every smooth Fano polytope satisfies $\operatorname{ud}(Q) \le 2$ remains open as **`v2` Conjecture 2.6 (p. 7)** (checked computationally up to dimension $n \le 9$). Our verified contribution is an explicit, database-free, self-contained **8-dimensional 15-vertex smooth Fano polytope** whose full $\binom{15}{8} = 6435$ eight-by-eight minor spectrum, exact 162 unimodular facets, 495 bases, 63 bad bases, exact 9 two-element hitting sets, cocircuit rank $c^* = 2$, $\operatorname{ud}(S) = 2$, and nonexistence of any independent hitting set ($\operatorname{ud}_{\mathrm{ind}}(S) = \infty$) are exhaustively certified with zero floating-point arithmetic. This does not resolve `v1` Question 8.5 / `v2` Conjecture 2.6 in general.)*

## Explicit 8D 15-Vertex Construction & Certified Invariants

Let $e_1, \dots, e_8$ be the standard basis of $\mathbb{Z}^8$. Take three triangles $\{e_{2i - 1}, e_{2i}, -e_{2i - 1} - e_{2i} + s_i\}$ ($i = 1, 2, 3$) with tail shifts $s_1 = (1, 1)$, $s_2 = (-1, 2)$, $s_3 = (2, -1)$ in the last two coordinates, together with the six-vertex hexagon $\pm(1, 0), \pm(0, 1), \pm(-1, 1)$ embedded in the last two coordinates.

1. **Interior Origin & Smoothness**: A strictly positive linear combination (weight $1$ on all 9 triangle vertices, weights $(1, 1, 1, 3, 3, 1)$ on the six hexagon vertices) sums to $0$, placing the origin strictly in the interior. Exhaustive signed $9 \times 9$ affine orientation tests identify exactly **162 facets**, every facet simplicial (8 vertices) with absolute determinant $1$, and all 15 vertices appearing on facets.
2. **Exact Minor & Transversal Census**: Among all $\binom{15}{8} = 6435$ 8-subsets, absolute determinants $(0, 1, 2, 3)$ occur $(5940, 432, 54, 9)$ times, yielding **495 bases** and **63 bad bases** ($|\det| \in \{2, 3\}$). No single vertex hits all 63 bad bases; the unique minimal hitting sets of size $2$ are the **9** pairs inside the three triangles, each also hitting all 495 bases (hence $c^* = 2$, $\operatorname{ud} = 2$).
3. **No Independent Transversal ($\operatorname{ud}_{\mathrm{ind}} = \infty$)**: Using the exact 1-skeleton induced by the 162 facets, no independent set of size $4$ exists, and every independent set of size $1, 2, 3$ misses at least one bad basis.

## Independent Zero-Float Verification

`verify_tu_8d_smooth_fano_certificate.py` exhaustively evaluates all $\binom{15}{8} = 6435$ exact integer $8 \times 8$ determinants and $9 \times 9$ affine side determinants via memoized Laplace expansion, verifies all 162 unimodular facets, 495 bases, 63 bad bases, 9 two-vertex transversals, nonexistence of any independent hitting set, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_tu_8d_smooth_fano_certificate.py
python -B -S -O verify_tu_8d_smooth_fano_certificate.py
```

## References

1. Binnan Tu, *Unimodular defect and antipodal lattice points of smooth reflexive polytopes*, `arXiv:2610.26125v1` (2026-10-19), Definition 1.2 (p. 3), Example 7.3 (`F.5D.0052`, p. 11), and Question 8.5 (p. 13).
2. Binnan Tu, *Unimodular defect and semisimple Demazure roots of smooth Fano polytopes*, `arXiv:2610.26125v2` (2026-12-19), Definitions 1.1–1.2 (p. 2), Theorem A (p. 3), Lemma 2.4 (p. 5), and Conjecture 2.6 (p. 7).
3. Benjamin Lorenz and Andreas Paffenholz, *Smooth Reflexive Lattice Polytopes*, polymake / polyDB classification database of smooth Fano polytopes up to dimension 8.

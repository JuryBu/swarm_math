# Problem 5.2 of Kipp (`arXiv:2411.08722v2` / *DCG* 76): Sharp Combinatorial Bounds and Incompatible Generic Ranks for Weak Minkowski Summands of Polytopes

## Result Summary

This directory contains a complete resolution of **Problem 5.2** of Christian Kipp, *Shadow Systems, Decomposability and Isotropic Constants* (`arXiv:2411.08722v2`, *Discrete & Computational Geometry* 76 (2026), 1391–1425), concerning the sharp combinatorial lower bound $b(L) = \min_{P \in \mathcal{R}(L)} \dim\operatorname{fwa}(P) = \min \dim\mathcal{S}(Q)$ and whether the minimum is generically attained on the realization space of a polytope combinatorial type:

- **All-Dimension Exact Integer-Sign Formula:** For every realizable $d$-polytope face lattice $L$ on $n$ vertices, $b(L)$ is given by a finite integer-arithmetic formula reading only the vertex–facet incidence table:
  $$
  b(L) = n - \sum_{j=1}^n \mathbf{1}\!\left\{\operatorname{sig} T_j(a^2) + \operatorname{sig} T_j(a) > 0\right\},
  $$
  built from signed maximal-minor dependence rows, the incidence sum-of-squares polynomial $H_j$, and two-scale nested Hermite trace-form signatures ($e \downarrow 0$ strictly before $t \downarrow 0$, handling even nonattained zero infima at infinity without any realizability oracle).
- **Dimension Three (Affirmative Generic Attainment & $3$-Degenerate Gram Formula):** Every $3$-polytope realization arises from a denominator-free integer-polynomial Gram-projection recursion along any $3$-degeneracy order of the planar bipartite vertex–facet graph; the minimum $b(L)$ is given by $n - \sum_{j=1}^n \mathbf{1}\{c_j > 0\}$ (polynomial minor coefficient sums) and is attained on a dense relatively Zariski open (and Euclidean dense) subset of $\mathcal{R}(L)$.
- **Every Dimension $d \ge 4$ (Refutation of Generic Uniqueness via Bent-Equator Bipyramids):** For every $d = 3 + t \ge 4$, the $t$-fold combinatorial bipyramid $L_t$ ($n_t = 8 + 2t$ vertices, $2^{t+3}$ facets; for $d=4$, $10$ vertices, $16$ facets, $f=(10,30,36,16)$) over the $8$-vertex polar of Przesławski–Yost Example 11 satisfies the universal rank bound $\operatorname{rank} A(P) \le \min(4, 8 - q(P))$ ($q(P)$ the equatorial homogeneous rank) and admits **two nonempty, disjoint, relatively Zariski open subsets**
  $$
  U_4 = \{\operatorname{rank} A \ge 4\} \quad (\dim\operatorname{fwa} = 4 + 2t), \qquad
  U_3 = \{q \ge 5\} \cap \{\operatorname{rank} A \ge 3\} \quad (\dim\operatorname{fwa} = 5 + 2t).
  $$
  Every product of a $4 \times 4$ relation minor with a $5 \times 5$ equatorial minor vanishes on $\overline{\mathcal{R}(L_t)}^{\mathrm{Zar}}$, proving that distinct irreducible components carry incompatible generic ranks (both labeled and unlabeled, and on $\mathcal{S}(Q)$ via polarity). An explicit continuous semi-algebraic path ($\lambda h$ flattening to $(q,r)=(4,3)$, then $s: 0 \to 1/10$) joins the two realizations through a common flat rank-$3$ boundary point outside $U_3 \cup U_4$, carefully separating incompatible component generic ranks from topological disconnection.
- **Deduplicated Apex-Stripped Core Bound:** Extending Kipp's observation (p. 22) that pyramid apices do not enter local affine dependences, summing unique stripped core-face dependence dimensions $\dim\operatorname{fwa}(P) \ge n - \sum_{C \in \mathcal{C}(L)}(|V(C)| - 1 - \dim C)$ sharpens the $3$-dimensional cuboctahedron bound from $4$ to the sharp value $6$ and achieves an exact unbounded gap $t = d - 3$ over the connected-component bound on $L_t$.

**Attribution:** Fixed-realization relation matrices are due to Smilansky (1987, Thm. 4.3) and McMullen (1973, Thm. 11); conditional decomposability and projective invariance to Shephard (1963), Kallay (1982, 1984), Przesławski–Yost (2008, Ex. 11, noting Meyer, Kallay, and Smilansky Thm. 6.11(b)), and Wang–Yost (`arXiv:2102.10868`, Thm. 2.2 / *Adv. Geom.* 2026); $3$-polytope rational parameterizations and smoothness to Richter-Gebert (§13.3, Thm. 13.3.3) and Rastanawi–Sinn–Ziegler (`arXiv:2007.00645`, Prop. 4.9, Cor. 4.10, and simple-base Prop. 5.6); apex redundancy to Kipp (`arXiv:2411.08722v2`, p. 22); and multivariate Hermite trace forms to Basu–Pollack–Roy (2006). The contribution here is the explicit $d \ge 4$ disjoint Zariski-open incompatible generic-rank construction $L_t$, the denominator-free $3$-degenerate Gram recursion and coefficient formula, the nested-limit arithmetic formula without feasibility oracle, and the deduplicated core-face bound.

## Contents

- [`proof.md`](proof.md): Self-contained proof covering exact equation verification against Kipp v2 / *DCG*, the all-dimension nested-limit Hermite formula, the $3$-degenerate polynomial Gram recursion, the $d \ge 4$ bent-equator bipyramid counterexample family with common-boundary path analysis, the deduplicated core-face bound, and full historical attribution.
- [`verify_kipp_polytope_fwa_dim.py`](verify_kipp_polytope_fwa_dim.py): Primary zero-dependency pure Python 3.9 exact verifier (exact $3$D polar reconstruction, exhaustive $\binom{10}{4}=210$ $4$D facet certification, $5$D $32$-facet certification, cuboctahedron $\binom{12}{3}=220$ certification, Gram recovery, model trace-form sign tests, and `33/33` single-line physical mathematical mutation kills).
- [`verify_kipp_polytope_fwa_referee.py`](verify_kipp_polytope_fwa_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (full labeled face-lattice and $f$-vector reconstruction, two independent rational perturbations inside each open stratum $U_4$ and $U_3$ plus the flat rank-$3$ common boundary point, reverse Gram recovery in both tie orders and orientations, five Hermite trace-form models including unbounded $H=(xy-1)^2+x^2$, and `38/38` single-line physical mathematical mutation kills).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_kipp_polytope_fwa_dim.py
python -B -S -O verify_kipp_polytope_fwa_dim.py

python -B -S verify_kipp_polytope_fwa_referee.py
python -B -S -O verify_kipp_polytope_fwa_referee.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_kipp_polytope_fwa_dim.py` | `58150620bcab06106fb62828247981afefd8613f2981deee4710472adc4bc236` | `cc1b21c375822ac9` | `33/33` |
| `verify_kipp_polytope_fwa_referee.py` | `655ff99fc6256df71eba4f520c70577cb740c26d1715762594fd70b54d9248aa` | `3e0426e809d3a6a1` | `38/38` |

Total single-line physical mutations killed across both independent verifiers: **`71/71`**.

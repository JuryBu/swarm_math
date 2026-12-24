# Exact Rank-`4` Finite-Type LP Algebra Cluster Graphs (`19, 17, 15, 65, 65`), Explicit `C3 x C5` Product Structure, Frozen `Q[W, W^-1]` Mechanisms, and Explicit `65`-Cluster Isomorphism (`arXiv:2612.37171v1`)

## Target Problem & Exact Scope

**Daisey (`arXiv:2612.37171v1`, Dec 2026)** introduces finite-type Laurent Phenomenon (LP) algebras over coefficient rings with variable freezing to $\mathbb{Q}[W, W^{-1}]$ (`sections/02-preliminaries.tex`, `04-boundary.tex`, `b-catalogue.tex`) and poses open directions in `sections/10-further-directions.tex` regarding higher-rank finite-type cluster graphs, realizable frozen rank-$3$ boundary types (`U001`, `U002`, `U003`), and parameter dependence.

Here we perform **exact multivariate Laurent-polynomial closure** (zero floating-point arithmetic, full $\mathbb{Q}[x_1^{\pm 1}, x_2^{\pm 1}, x_3^{\pm 1}, x_4^{\pm 1}]$ variable keys, recursive primitive pseudo-remainder multivariate GCD, full LP1/LP2 irreducibility certification across all `724` directed mutations) on five concrete rank-$4$ seeds and establish:
1. **Complete Combinatorial Closure & Exact `f`-Vectors of Five Rank-$4$ LP Seeds**:
   - Directed $4$-cycle $(1, 1, 1, 1)$: $C = 19$ (prime), $f = (19, 38, 28, 9)$, ridge cycles `(4, 18, 6, 0, 0)`, frozen faces `1 U001 + 4 U003`;
   - Complete $(1, 1, 1, 1)$: $C = 17$ (prime), $f = (17, 34, 26, 9)$, ridge cycles `(16, 0, 6, 4, 0)`, frozen faces `4 U001`;
   - Mixed $(1+x_4, 1+x_4, 2+x_4, 1+x_3)$: $C = 15 = 3 \times 5$, $f = (15, 30, 23, 8)$, ridge cycles `(5, 15, 3, 0, 0)`, frozen faces `5 U002`;
   - Complete $(2, 3, 5, 7)$: $C = 65 = 5 \times 13$, $f = (65, 130, 84, 19)$, ridge cycles `(0, 42, 30, 12, 0)`;
   - Complete $(1, 2, 3, 4)$: $C = 65 = 5 \times 13$, $f = (65, 130, 84, 19)$, ridge cycles `(0, 42, 30, 12, 0)`.
2. **Explicit Product-Graph Identification for `C = 15` (`C_3 x C_5`) & Dual `U002` Freezing Mechanisms**:
   - Contrary to any assumption that $C = 15$ is non-product, an explicit adjacency-preserving bijection identifies its exchange graph with the Cartesian product **$C_3 \square C_5$** (`5` rows of triangles: `(0,3,4), (1,6,7), (5,11,12), (8,13,14), (2,9,10)`).
   - Over the proper frozen Laurent ring $\mathbb{Q}[W, W^{-1}]$ (where $W$ is a unit while $1 + W, 2 + W$ are non-units), the five `U002` frozen triangular-prism faces split into **four single-constant seeds** and **one all-constant seed** `(1 + W, 1 + W, 2 + W)` (freezing $x_4$).
3. **Explicit `19`-Variable / `65`-Cluster Graph Isomorphism Between Prime `(2, 3, 5, 7)` and Composite `(1, 2, 3, 4)` Constants**:
   - Tracking mutations edge-by-edge from the initial four variables yields an explicit bijection on all `19` cluster variables and `65` clusters preserving every mutation adjacency, proving that primality of distinct constants is **not** necessary for achieving the `65`-cluster graph.

We explicitly do **not** extrapolate these five seeds into an arbitrary-parameter classification, tensor-product algebra theorem, general fiber-connectivity theorem, or $4$-dimensional convex polytopality claim.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `29/29` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_daisey_2612_37171_rank4_lp_clusters.py
python -B -S -O verify_daisey_2612_37171_rank4_lp_clusters.py
```

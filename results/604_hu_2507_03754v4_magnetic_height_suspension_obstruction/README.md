# A Five-Vertex Obstruction to Suspension of Magnetic Height

## Overview

This directory contains a complete negative resolution of Problem 6.4 (the Suspension Problem) in C. Hu, B. Hua, S. Kamtue, S. Liu, F. Munch, and N. Peyerimhoff, *On a magneto-spectral invariant on finite graphs* (`arXiv:2507.03754v4`), together with exact magnetic-height formulas for cliques with one partially joined vertex, a positive suspension theorem for balanced complete bipartite graphs `K_{d,d}`, non-cone height-one triangle chains addressing the secondary example request in Problem 6.7, and a counterexample plus ordinary-girth repair for Proposition 3.7.

## Main Results

1. **Exact cone equality criterion (Lemma 1):** A finite graph `G` satisfies `nu(CG) = nu(G) + 1` if and only if some maximizing magnetic Laplacian `L` and unimodular column `b` satisfy `b perp ker(L - nu(G) I)` and `b^* (L - nu(G) I)^+ b <= n - nu(G) - 1`.
2. **Minimum-order obstruction (Theorem 4):** Among all graphs without isolated vertices (and among connected graphs), the minimum base order with `nu(CG) < 1 + nu(G)` is `n = 5` (cone order `6`). Both `H_{4,1}` (connectivity `1`, heights `(7 - sqrt(33))/2` and `4 - sqrt(6)`) and `H_{4,2}` (connectivity `2`, cone over the paw) fail equality, while every isolate-free graph on `n <= 4` vertices satisfies equality.
3. **Arbitrary prescribed connectivity and exact deficits (Theorem 2 & Corollary 3):** For every `2 <= d < m` satisfying tests (R) or (F), `H_{m,d}` has exact height `d - X(m-1, d)` and satisfies `CH_{m,d} = H_{m+1, d+1}`. Whenever `r = m - d >= 4` and `(r-1)(r-2) >= d + 1`, both heights are exact and the suspension deficit is `X(m, d+1) - X(m-1, d) ~ 1/m > 0`.
4. **Positive suspension and non-cone height-one families (§4):** Using Fourier matrices and Chu quadratic-phase sequences, `nu(C K_{d,d}) = 1 + d - sqrt(d)` for all `d >= 1`. Chains of at least three triangles meeting sequentially at distinct vertices have `nu = 1` with no universal vertex (distinct from the Petersen height and rigidity assertions of Problem 6.7 previously established by Z. He, `10.5281/zenodo.24700974`).
5. **Local cycle counterexample and ordinary-girth repair (Theorem 5):** The paw `H_{3,1}` rooted at its leaf refutes the center-only cycle hypothesis of Proposition 3.7 at `k = 7`, whereas ordinary global girth `>= 2k + 1` (or tree-like `k`-balls modulo outer-sphere edges) preserves the numerical bound `q + 1 - 2*sqrt(q) + (2*sqrt(q) - 1)/k` for all `k, q >= 1`.

## Contents

- `manuscript.md`: Self-contained mathematical paper incorporating all independent referee revisions.
- `verify_suspension_problem.py`: Primary offline pure-stdlib Python 3.9+ verifier (exact arithmetic and 32 physical single-line mathematical mutation checks).
- `audit_verify_magnetic_suspension.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier (exact arithmetic, all 315 continuant vs disjoint-swap minor sequences, isomorphism exhaustion for `n <= 4`, and 34 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_suspension_problem.py
python -B -S -O verify_suspension_problem.py
python -B -S verify_suspension_problem.py --mutate
python -B -S -O verify_suspension_problem.py --mutate

python -B -S audit_verify_magnetic_suspension.py
python -B -S -O audit_verify_magnetic_suspension.py
python -B -S audit_verify_magnetic_suspension.py --mutate
python -B -S -O audit_verify_magnetic_suspension.py --mutate
```

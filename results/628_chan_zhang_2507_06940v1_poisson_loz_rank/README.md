# Quadratic Poisson Brackets with Fixed Central Rank and Unbounded Log-Ozone Order

## Overview

This directory completely refutes **Questions 0.3 and 5.6** of Kenneth Chan, Jason Gaddis, Robert Won, and James J. Zhang, *Log-ozone groups and centers of polynomial Poisson algebras* (*Journal of Algebra* **714** (2027), 620–653; `doi:10.1016/j.jalgebra.2026.10.022`; `arXiv:2507.06940v1`), constructing an explicit family of standard-graded quadratic polynomial Poisson algebras over any field of positive characteristic whose log-ozone group strictly exceeds the rank over the Poisson center by an unbounded factor.

## Main Result

- **Explicit Four-Variable Counterexample in Every Prime Characteristic:** Let `k` be an arbitrary field of characteristic `p > 0` (not assumed algebraically closed or perfect) and `m >= 2`. On the standard-graded polynomial ring `P = k[t, x_1, ..., x_m]` (all variables in degree 1) with quadratic bracket `{x_i, x_j} = 0` and `{t, x_i} = x_i^2`, we prove unconditionally:
  `|loz(P)| = p^m`  (with `loz(P) = { (sum_{i=1}^m a_i x_i) partial_t : a_i in F_p }`)
  and
  `rk_{Z(P)}(P) = p^2`.
  Already at `m = 3` (four variables), `|loz(P)| = p^3 > p^2 = rk_{Z(P)}(P)` refutes Questions 0.3 and 5.6 in every characteristic `p > 0`, and the ratio `p^{m - 2}` grows without bound as `m -> infty`.
- **Structural Mechanism & Finiteness Distinction:** Coupling `m` planar brackets to a single variable `t` keeps the rational symplectic quotient two-dimensional via reciprocal differences `v_i = x_i^{-1} - x_1^{-1} in Z(Frac(P))` (locking `[Frac(P) : Frac(Z(P))] = p^2`), while every coordinate `x_i` contributes an independent additive logarithmic derivation `x_i partial_t`. By contrast, qualitative finiteness of `loz(A)` for any finite-variable polynomial Poisson algebra in positive characteristic already follows from Bonnet's finiteness theorem (`arXiv:math/0602338`, Theorem 1.3).

## Contents

- `manuscript.md`: Self-contained mathematical paper (passed independent zero-code blind referee audit with `0 P0 / 0 P1 / 2 P2`, with explicit left-slot bracket notation, `A_loz` direct-sum clarification with non-directness witness, and explicit acknowledgment of CGWZ Examples 2.15/5.2 mod-2 coincidence at the `m=2, p=2` equality boundary integrated).
- `verify_poisson_loz_rank.py`: Primary offline pure-stdlib Python 3.9+ verifier (1,600 Laurent-monomial vs derivation bracket checks, 256 Jacobi instances including `p=2`, 503 monomial logarithmic labels across `p = 2, 3, 5, 7`, rational canonical kernel and 6 Frobenius central fiber ranks, plus 42 physical single-line mathematical mutation checks).
- `audit_verify_poisson_loz_rank.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier built during blind review (exhaustive census of 60,071 degree `<= 2` nonzero polynomials over `F_2` and `F_3` confirming exact normal counts, generic central rank matrices, non-directness witness check, plus 31 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_poisson_loz_rank.py
python -B -S -O verify_poisson_loz_rank.py
python -B -S verify_poisson_loz_rank.py --mutate
python -B -S -O verify_poisson_loz_rank.py --mutate

python -B -S audit_verify_poisson_loz_rank.py
python -B -S -O audit_verify_poisson_loz_rank.py
python -B -S audit_verify_poisson_loz_rank.py --mutate
python -B -S -O audit_verify_poisson_loz_rank.py --mutate
```

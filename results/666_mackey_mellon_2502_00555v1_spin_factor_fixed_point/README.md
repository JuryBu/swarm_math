# Closed-Ball Fixed Points for Biholomorphic Automorphisms of Infinite-Dimensional Spin Factors

## Summary

This directory resolves the open question posed in M. Mackey and P. Mellon, *Holomorphic mappings and their fixed points on spin factors*, J. Geom. Anal. **35** (2025), Art. 343 (`doi:10.1007/s12220-025-02185-z`, `arXiv:2502.00555v1`), asking whether every biholomorphic automorphism of the open unit ball $B$ of an infinite-dimensional spin factor admits a fixed point in its norm closure $\overline{B}$.

We answer the question **affirmatively and unconditionally** for every spin factor (including nonseparable ones), without assuming strong continuity of a one-parameter semigroup or weak/weak-star continuity of nonlinear Möbius transformations on $B$:

1. Using the real Lorentzian projective quadric chart on $\mathbb{R}^2 \oplus E$ (signature $(2, \dim E)$), every biholomorphic automorphism $g \in \operatorname{Aut}(B)$ lifts to a positive-oriented bounded invertible $b$-isometry $L$ whose projective action agrees with the norm-continuous extension of $g$ to $\overline{B}$.
2. Passing to the weakly compact convex ball $K = \{X : \mathbb{R}^2 \to E : \|X\| \le 1\}$ of real two-column contractions, the fractional-linear graph transform $F(X) = (C + DX)(A + B_0 X)^{-1}$ is weakly continuous on $K$ (avoiding the weak discontinuity of $q(z)$ on $B$), so Schauder–Tychonoff yields an $L$-invariant nonnegative real plane $P$.
3. Analyzing the rank of $b|_P$ (ranks $2, 1, 0$) produces an $L$-invariant complex isotropic line in the closed chart component ($\Delta \ge 0$, $b(w, \bar{w}) \ge 0$), hence a genuine fixed point in $\overline{B}$ (interior in rank 2, boundary in ranks 1 and 0, with a unique conjugate eigenline orientation in the rank-0 nonreal-eigenvalue case).
4. In §4, beyond reproducing the bilateral-shift series for $U \circ g_{te}$ from Mackey–Mellon (arXiv v1, proof of Theorem 4.6), we construct an explicit phase-twisted bilateral shift whose invariant graph is totally isotropic ($X^* X = I$) and produces a mixed boundary fixed point ($0 < |q(z)| < 1$, neither maximal nor minimal tripotent), realized also as a multiplication operator on $L^2(\mathbb{T}; \mathbb{R}^2)$.

## Contents

- `paper.md`: Complete, self-contained proof and explicit infinite-dimensional tests.
- `verify_spin_factor_fixed_point.py`: Exact rational offline verifier checking the closed-ball characterization, projective chart identities, boost/transvection formulas, graph transform preservation, rank 2/1/0 fixed-line extraction, and the phase-twisted mixed boundary fixed point, plus physical single-line mutation suite (`21/21` killed).
- `independent_verify_spin_factor_fixed_point.py`: Independent zero-shared-code offline exact rational verifier with an independent 2D area spin-norm oracle (`625` grid vectors), dual maximal/minimal Möbius checks (`81` cases each), `98` boundary/interior contraction graphs, rank 2/1/0 eigenline cases, exact-tail phase-twisted recurrence (`42` cutoffs), and `32/32` physical single-line mutation kills.

## Verification

Run both independent verifiers under Python 3.9+ (pure standard library, offline, byte-identical under `-B -S` and `-B -S -O`):

```bash
python -B -S verify_spin_factor_fixed_point.py
python -B -S verify_spin_factor_fixed_point.py --mutate
python -B -S independent_verify_spin_factor_fixed_point.py
python -B -S independent_verify_spin_factor_fixed_point.py --mutate
```

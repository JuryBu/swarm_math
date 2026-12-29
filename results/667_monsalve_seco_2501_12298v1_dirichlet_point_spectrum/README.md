# Complete Point-Spectrum Classification of Shifted Multipliers on Weighted Dirichlet Spaces

## Summary

This directory resolves Conjecture 6.1 of M. Monsalve-López and D. Seco, *Towards spectral descriptions of cyclic functions*, Ann. Funct. Anal. **16** (2025), Art. 52 (`doi:10.1007/s43034-025-00446-0`, `arXiv:2501.12298v1`, still listed as open in Santana-Rivero and Seco `arXiv:2611.18044v1`, §6(5)), which conjectured that the operator $V_a = M_{a-z}^* M_{a-z}$ has empty point spectrum for all $a \in \mathbb{C} \setminus \{0\}$ and $\alpha > 0$ on the weighted Dirichlet space with monomial norms $\omega_n = \binom{n+\alpha}{n}$.

We **disprove Conjecture 6.1** and establish the **complete qualitative classification of the point spectrum** across the entire $(\alpha > 0, r = |a| > 0)$ parameter plane:

1. **Immediate Counterexample & Source Errata**: The constant trial function $1$ yields $\langle V_a 1, 1 \rangle = U + \alpha - 2r > U = (1+r)^2$ whenever $\alpha > 2r$ (e.g. $\alpha = 1, a = 1/4$ gives $33/16 > 25/16 = U$), proving an isolated eigenvalue above $U$ and also refuting the upper bound $U + (C_0 - 1)r = 29/16$ of Lemma 4.4(I) (v1 Lemma 4.5(I)). We also note that the general Hilbert–Schmidt Jacobi theorem cited in Theorem 4.3 does not exclude embedded in-band eigenvalues (counterexample $(\mu_{\mathrm{free}} + \delta_0)/2$ via Killip–Simon Theorem 1).
2. **Infinite Exterior Branches**: Using gap-separated triangular tent trials $v_n = (N - |n - 2N|)_+$ (earning $O(1/N)$ excess energy against $O(1/N^2)$ discrete gradient cost), we prove that for every $\alpha > 0, r > 0$, $V_a$ has an infinite simple sequence of eigenvalues above $U = (1+r)^2$ accumulating only at $U$; below $L = (1-r)^2$, it has an infinite simple sequence accumulating only at $L$ when $r > 1$, and none at all when $0 < r \le 1$.
3. **No Embedded or Threshold Eigenvalues**: Using a unimodular one-step transfer-invariant quadratic form $Q_n(y, p) = (p - k_n y/2)^2 + D_n y^2$ on the open band and its normalized counterpart $H_n = Q_n/D_n$ at both degenerate threshold edges $\lambda = U$ (all $r > 0$) and $\lambda = L$ ($r > 1$) — where $D_n \asymp 1/n$ decreases monotonically and the per-step drift loss is summable $O(n^{-3/2})$ — we prove that no point of the closed essential spectrum $[L, U]$ is an eigenvalue.

## Contents

- `paper.md`: Complete, self-contained proof and classical Jacobi/Pollaczek context.
- `verify_dirichlet_point_spectrum.py`: Exact rational offline verifier checking weighted Gram/Jacobi entries, recurrence, ODE residues, characteristic minors, tent Rayleigh forms, threshold transfer invariance, and `29/29` physical single-line mutation kills.
- `independent_verify_dirichlet_point_spectrum.py`: Independent zero-shared-code offline exact algebraic verifier (handling exact irrational orthonormal tent quotients over square-free radical bases and exact $\mathbb{Q}(\sqrt{D_n})$ PSD threshold certificates across 144 interior/edge cases, plus signed 3D multi-tent Gram orthogonality and `34/34` physical single-line mutation kills).

## Verification

Run both independent verifiers under Python 3.9+ (pure standard library, offline, byte-identical under `-B -S` and `-B -S -O`):

```bash
python -B -S verify_dirichlet_point_spectrum.py
python -B -S verify_dirichlet_point_spectrum.py --mutate
python -B -S independent_verify_dirichlet_point_spectrum.py
python -B -S independent_verify_dirichlet_point_spectrum.py --mutate
```

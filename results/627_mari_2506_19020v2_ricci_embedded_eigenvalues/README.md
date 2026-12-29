# A Threshold Eigenfunction at Maximal Spectral Bottom

## Overview

This directory resolves **Question 3** (p. 4) of Luciano Mari, Marcos Ranieri, Elaine Sampaio, and Feliciano Vitório, *Spectral rigidity of manifolds with Ricci bounded below and maximal bottom spectrum* (*Mathematische Zeitschrift* **314** (2026), art. 7; `doi:10.1007/s00209-026-04114-4`; `arXiv:2506.19020v2`), giving an explicit smooth complete 3-dimensional rotationally symmetric pole model with an embedded `L^2` threshold eigenvalue at the maximal spectral bottom `1`, together with an all-dimension exclusion of strictly interior embedded eigenvalues on rotationally symmetric pole models.

## Main Result

- **Theorem 1 (Affirmative Threshold Construction in Dimension 3):** Setting `D = 12 + r^2`, `v(r) = r / D`, `q(r) = v''(r) / v(r) = (2 r^2 - 72) / D^2`, and defining `f` by `f'' = (1 + q) f`, `f(0) = 0`, `f'(0) = 1`, the complete smooth metric `g = dr^2 + f(r)^2 g_{S^2}` on `R^3` satisfies:
  - `Sec >= -1 - 4 / (12 + r^2)` across all radial and tangential two-planes (hence `Ric >= -2 H(r) g` with continuous nonincreasing `H(r) = 1 + 4/(12+r^2) -> 1` and `int_0^infty (H(r) - 1) dr = pi / sqrt(3) < infty`);
  - `u(r) = v(r) / f(r) > 0` is a smooth `L^2(M)` eigenfunction with `-Delta u = u` (`||u||_2^2 = pi^2 / (2 sqrt(3))`);
  - the ground-state identity forces `lambda(M) >= 1` across all angular sectors while radial Weyl sequences yield `[1, infty) subset sigma_ess(-Delta)`, so `sigma(-Delta) = sigma_ess(-Delta) = [1, infty)` and `1 in sigma_p(-Delta)` (an embedded eigenvalue in the explicit sense of `[1, v2, p. 1]`).
- **Proposition 2 (All-Dimension Strict Interior Exclusion on Pole Models):** On any complete smooth rotationally symmetric pole model `dr^2 + f(r)^2 g_{S^{n-1}}` (`n >= 2`) satisfying `(1.4)-(1.5)` and `lambda(M) = (n-1)^2 / 4`, one-sided Riccati comparison plus the two-sided exponential volume bound of `[1, v2, Remark 1.6, first bullet, p. 3]` yield `f(r) e^{-r} -> c in (0, infty)` and `f'/f - 1 in L^1`, turning every spherical harmonic mode at `lambda = (n-1)^2 / 4 + k^2` (`k > 0`) into an `L^1`-perturbed constant oscillator with no nontrivial `L^2` solution.

## Contents

- `manuscript.md`: Self-contained mathematical paper (passed independent zero-code blind referee audit with `0 P0 / 0 P1 / 2 P2`, with explicit v2 Remark 1.4/1.6 citation, infinite-volume end bottom argument, and Konno/Bouclet/Jitomirskaya-Liu/Pinsky distinctions fully integrated).
- `verify_ricci_embedded_eigenvalues.py`: Primary offline pure-stdlib Python 3.9+ verifier (exact polynomial symbolic identities for curvature margins, energy barrier `T'`, radial Laplacian conjugation, ground-state identity, and `n`-dimensional oscillator transform, plus 37 physical single-line mathematical mutation checks).
- `audit_verify_mari_ricci_eigenvalues.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier built during blind review (sparse multivariate rational polynomial checks, two independent exact Taylor/Volterra series solvers to order 53/52/50, Riccati coth comparison, Weyl wavepacket algebra, plus 40 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_ricci_embedded_eigenvalues.py
python -B -S -O verify_ricci_embedded_eigenvalues.py
python -B -S verify_ricci_embedded_eigenvalues.py --mutate
python -B -S -O verify_ricci_embedded_eigenvalues.py --mutate

python -B -S audit_verify_mari_ricci_eigenvalues.py
python -B -S -O audit_verify_mari_ricci_eigenvalues.py
python -B -S audit_verify_mari_ricci_eigenvalues.py --mutate
python -B -S -O audit_verify_mari_ricci_eigenvalues.py --mutate
```

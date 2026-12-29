# A Two-Scale Compactness Test for Differences of Weighted Composition Operators

## Overview

This directory completely proves **Conjecture 5.3** (§5, p. 25) of Jianjun Du, Cezhong Tong, and Zicong Yang, *Difference of weighted composition operators between Hardy and weighted Bergman spaces* (`arXiv:2507.19735v3`, 19 December 2026), removing the auxiliary radial weight-majorant condition `(5.1)` of Theorem 5.2 across all weighted Bergman parameters `alpha > -1`.

## Main Result

- **Unconditional Compactness Equivalence:** Let `alpha > -1`, let `phi, psi : D -> D` and `u, v : D -> C` be analytic, and assume the individual weighted composition operators `C_{u, phi}, C_{v, psi} : H^2 -> A^2_alpha` are bounded. Then the difference `T = C_{u, phi} - C_{v, psi} : H^2 -> A^2_alpha` is compact if and only if both unrestricted boundary integrals `P(z)` and `Q(z)` (equations `(5.12)` and `(5.13)` of `arXiv:2507.19735v3`) tend to `0` as `|z| -> 1`.
- **Two-Scale Truncated Window & Relative Stopping-Time Mechanism:**
  - *Whitney-to-boundary comparison (Lemma 1)*: Dyadic Fourier frequency banding with finite-DFT midpoint aliasing controls both `sum_I h sup_{W_I} |f - F_I|^2` and `sum_I h^3 sup_{U_I} |f'|^2` uniformly by `||F||_2^2`.
  - *Truncated tree embedding (Lemma 3)*: Relative stopping times `|F_L - F_S| > eta |F_S|` with orthogonal nested-partition increments charge separated endpoint differences solely to the first stop strictly below `J` and the last stop above `I`, matching the truncated Carleson window estimate `lambda{I <= K <= J} <= epsilon_K |K|` furnished by `P(z_K)` without requiring vanishing full-window Carleson mass.
  - *Three-grid localization*: Using three dyadic grids shifted by `0, 1/3, 2/3` (`h/3`-separated at every dyadic scale `h < 1`), every pseudohyperbolically separated pair (`rho >= 1/16`) receives a common ancestor `J` with `|J| <= 66 |p - q|`, decomposing `u F_I - v F_{I'} = u(F_I - F_J) - v(F_{I'} - F_J) + (u - v) F_J` while nearby pairs (`rho < 1/16`) are handled directly via `Q` and Lemma 1 without dividing by `rho`.

## Contents

- `manuscript.md`: Self-contained mathematical paper (passed independent zero-code blind referee audit with `0 P0 / 0 P1 / 1 P2`, with the v3 bibliographic title correction integrated).
- `verify_wco_diff_conj53.py`: Primary offline pure-stdlib Python 3.9+ verifier (exact rational checks covering 256 kernel eliminations, 315 window estimates, 1,515 three-grid assignments, 5,988 stopping-time chains, 889 Fourier aliasing checks, 240 polynomial actions, anti-phase and local-vs-full-window counterexamples, plus 36 physical single-line mathematical mutation checks).
- `audit_verify_du_tong_yang_wco_diff.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier built during blind review (exact rational verification of kernel elimination, three-grid boundary separation, nearby/separated geometric bounds, stopping-time energy conservation, Fourier aliasing and area moments, local-vs-full-window Haar stress test, plus 33 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_wco_diff_conj53.py
python -B -S -O verify_wco_diff_conj53.py
python -B -S verify_wco_diff_conj53.py --mutate
python -B -S -O verify_wco_diff_conj53.py --mutate

python -B -S audit_verify_du_tong_yang_wco_diff.py
python -B -S -O audit_verify_du_tong_yang_wco_diff.py
python -B -S audit_verify_du_tong_yang_wco_diff.py --mutate
python -B -S -O audit_verify_du_tong_yang_wco_diff.py --mutate
```

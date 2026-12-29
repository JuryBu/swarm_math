# Ordered Cuts and the Optimal Power for Chebyshev Thresholding

## Overview

This directory contains a complete resolution of Question 1.14 of M. Berasategui, P. M. Berna, H. V. Chu, and A. Garcia, *Lebesgue-type estimates for greedy algorithms in quasi-Banach spaces* (*Rev. Mat. Complut.* 2026; `doi:10.1007/s13163-026-00587-3`; `arXiv:2508.16893v3`), establishing a sharp trichotomy for the optimal exponent linking the quasi-greedy and squeeze-symmetry parameters `(g_m, lambda_m)` to the Chebyshev-Lebesgue constants `L_m^{ch}` and `J_m = max(L_m^{ch}, L_{m+1}^{ch})`.

## Main Results

1. **Optimal linear bound for all Schauder bases (`0 < p <= 1`, Theorem Part 1):** For every Schauder basis of a real or complex `p`-Banach space (`0 < p <= 1`) with basis constant `K`, both parameters obey the exact-order linear inequality
   `max(g_m, lambda_m) <= C(p, K) L_m^{ch}`
   with explicit constants `g_m <= (1 + 3 H^p)^{1/p} L_m^{ch}` and `lambda_m <= (2 H^{2p} + H^p)^{1/p} L_m^{ch}` (`H = 2^{1/p} K`), and no exponent `s < 1` holds uniformly (witnessed by the interleaved basis of `c_0 \oplus_\infty \ell_p`).
2. **Sharp quadratic exponent for Banach Markushevich bases (Theorem Part 2):** There exists a single Banach space with a normalized, point-separating Markushevich basis and normalized biorthogonal functionals such that for every `0 <= s < 2`,
   `limsup_{m -> infty} min(g_m, lambda_m) / J_m^s = infty`,
   matching the published quadratic upper bound and pinpointing `s = 2` as the exact optimal power.
3. **Nonlocally convex Markushevich bases (`0 < p < 1`, Theorem Part 3):** Explicitly credits Berna (`arXiv:2610.05052v1`, Theorem 1.1 & Proposition 5.3), where bounded `J_m` fails to control unbounded `g_m` by any finite power.

## Proof Architecture

- **One Chebyshev test per side (§2):** Uses exact-order padding without assuming monotonicity of `L_m^{ch}`, a negative-competitor splice `u - v = f` across a balanced interval split for `g_m`, and a double-counting overlap pivot sweep for `lambda_m`, avoiding duality and local convexity.
- **Single lacunary Banach Markushevich system (§3):** Recursively defines blocks `H_k` of size `N_k = R_k^2` with `d_k = 1 + sum_{j<k} |H_j|`, `R_k = 2(2 d_k)^k` and norm `max(||x||_infty, sup_j Q_j(x), sup_j D_j(x))`. Isometric evaluation into `\ell_infty` ensures point separation on the completion; signed half-block witnesses yield `g_N >= N/(2 d^2)` and `lambda_N >= N/d^2`, while a three-branch finite residual construction uniformly bounds `L_M^{ch} <= 7 d R` at both `M = N` and `M = N + 1`.

## Contents

- `manuscript.md`: Self-contained mathematical paper incorporating all independent referee revisions.
- `verify_greedy_chebyshev_lebesgue.py`: Primary offline pure-stdlib Python 3.9+ verifier (exact rational checks and 30 physical single-line mathematical mutation checks).
- `audit_verify_greedy_chebyshev_lebesgue.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier (exhaustive 3,424 exact cuts, 1,275 pivot cuts, 960 exact-order split-paddings, multi-scale recursion branches, and 31 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_greedy_chebyshev_lebesgue.py
python -B -S -O verify_greedy_chebyshev_lebesgue.py
python -B -S verify_greedy_chebyshev_lebesgue.py --mutate
python -B -S -O verify_greedy_chebyshev_lebesgue.py --mutate

python -B -S audit_verify_greedy_chebyshev_lebesgue.py
python -B -S -O audit_verify_greedy_chebyshev_lebesgue.py
python -B -S audit_verify_greedy_chebyshev_lebesgue.py --mutate
python -B -S -O audit_verify_greedy_chebyshev_lebesgue.py --mutate
```

# Nonintegral Curvature Exponents Near the Quaternionic Heisenberg Group

## Overview

This directory contains an affirmative resolution of Conjecture 18 of Ye Zhang, *On the lower bound of the curvature exponent on step-two Carnot groups* (*Proc. Amer. Math. Soc.* **153** (2025), 4437–4446; `doi:10.1090/proc/17314`; `arXiv:2504.20005v3`), proving the existence of step-two sub-Riemannian Carnot groups (with left-invariant inner products and Haar measure) having strictly nonintegral curvature exponents `N_CE`.

## Main Results

Consider the real-parameter family `G_a` (`0 < a <= 1`) of Métivier (ideal step-two) Carnot groups on `V \oplus Z = (\mathbb{R} \oplus \mathbb{R}^3) \oplus \mathbb{R}^3` with bracket `[(b, q), (c, p)]_a = b p - c q + a (q \times p)`, extending Zhang's `a = 1/k` sequence to `a = 1` (the quaternionic H-type group, where `N_CE(G_1) = 13`).

- **One-sided continuity and nonintegral interval (Theorem):** There exists `delta > 0` such that `a |-> N_CE(G_a)` is continuous on `[1 - delta, 1]`, equals `13` at `a = 1`, and satisfies
  `13 < N_CE(G_a) < 14` for every `a in [1 - delta, 1)`.
  In particular, `N_CE(G_a)` is nonintegral on `[1 - delta, 1)`, and its image contains a nondegenerate interval with left endpoint `13` (moreover `N_CE(G_a) > 13` holds for every `a in (0, 1)`).

## Proof Architecture

- **Straight-geodesic first variation & Wirtinger minimizing range (§§2–3):** Time reversal yields `j_a(xi, v) = j_a(e^{J_v} xi, -v)`, giving the exact logarithmic derivative `2(1 - a^2)/(1 + a^2) > 0` at `(xi, u) = ((1, e_1)/sqrt(2), -e_1)` for all `a < 1`. A periodic Wirtinger energy estimate guarantees unique minimization on `t < 2 pi`, yielding `N_CE(G_a) > 13` for all `a in (0, 1)`.
- **Transverse crossing at the first H-type conjugate locus without cut-time continuity (§4):** At `a = 1, T = 2 pi`, the full 7-coordinate endpoint differential has a 3-dimensional horizontal kernel `K = xi^perp \oplus 0`. Passing to the mixed symplectic chart `H = (P_K, X_D)` yields `det B_a = (det H) det C` with symmetric `C(T) = 0` and `partial_t C(T) = I_K`, forcing `partial_t log |det B_a| <= O(1) - 1/(2 ||C||) -> -infty` uniformly along any admissible sequence approaching the conjugate boundary.
- **Compact maximization (§5):** The uniform near-conjugate barrier plus the `t < 2 pi` Wirtinger bound locks `N_CE(G_a)` onto the maximum of the continuous objective `F_a` over the fixed compact cylinder `S(V) x S(Z) x [0, T - eta]`, giving continuity on `[1 - delta, 1]` and `N_CE(G_a) < 14`. Distinct from sub-Finsler non-Euclidean norms (Borza–Magnabosco–Rossi–Tashiro 2025) and rank-varying Grushin structures (Albert–Borza 2026).

## Contents

- `manuscript.md`: Self-contained mathematical paper incorporating all independent referee revisions.
- `verify_carnot_curvature_exponent.py`: Primary offline pure-stdlib Python 3.9+ verifier (48 exact algebraic/jet probes and 30 physical single-line mathematical mutation checks).
- `audit_verify_carnot_curvature_exponent.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier (exact Pfaffian/Clifford checks, 21x4 H-type Jacobian certificate, 14x14 symplectic & 6 mixed-crossing probes, 54 Fourier/Wirtinger modes, 12 multi-order jets, and 36 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_carnot_curvature_exponent.py
python -B -S -O verify_carnot_curvature_exponent.py
python -B -S verify_carnot_curvature_exponent.py --mutate
python -B -S -O verify_carnot_curvature_exponent.py --mutate

python -B -S audit_verify_carnot_curvature_exponent.py
python -B -S -O audit_verify_carnot_curvature_exponent.py
```

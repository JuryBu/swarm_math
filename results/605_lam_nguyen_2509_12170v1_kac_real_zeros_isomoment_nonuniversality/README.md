# Moments Do Not Determine the Constant Term in the Mean Real-Zero Count of a Kac Polynomial

## Overview

This directory contains a complete resolution of the atomless non-universality part of Conjecture 1.1 and a negative resolution of Question 1.7 in P. Lam and O. Nguyen, *On the First Non-Universal Term in Random Polynomial Real Zeros* (`arXiv:2509.12170v1`), together with an independent quantitative proof of Lemma 1.6 that closes a quantifier gap in Section 8 of the original preprint.

## Main Results

1. **Unboundedness among smooth compactly supported atomless laws (Theorem 1):** The supremum of the additive Kac real-zero constant `C_X` over symmetric, unit-variance, compactly supported `C^infty` coefficient densities is `+infty`. This settles the atomless non-universality assertion of Conjecture 1.1 without relying on any point mass at zero.
2. **Failure of moment determinacy on all-moment real-analytic laws (Theorem 2):** For every `D > 0`, there exist two symmetric, unit-variance, atomless coefficient distributions with strictly positive densities extending to entire functions and identical moments of every nonnegative integer order (all absolutely finite), whose Kac real-zero constants differ by more than `D`. In particular, `C_X` is not even a single-valued function of the full Hamburger moment sequence on all-moment laws, answering Question 1.7 negatively.
3. **Quantitative near-unit-circle lower bound and repair of Lemma 1.6 (Lemma 3 & Corollary 4):** For conditional Gaussian mixtures `X_k = sqrt(W_k) G_k` with `0 <= W_k <= 1` and `E[W_k] >= q`, whitening the 2D Edelman–Kostlan Gram matrix with geometric weights `(1 - z) z^k` yields an explicit integrated loss bound of at most `sqrt(13)` near `1` and an explicit logarithmic lower bound `c_X >= c_g + E N(F; (0, 1/2)) - log(4/q)/(2 pi) - sqrt(13)`. Specializing `W_k` to `Bernoulli(q)` proves that all three target constants in Lemma 1.6 diverge to `+infty` as `q -> 0+`, avoiding the divergence of uniform `(2 + eps)`-moment ceilings as the atom mass approaches `1`.

## Proof Architecture

- **Near-boundary control (§2):** Exact standardized fourth moment `9 + (1-z)^2/z <= 10` (`z >= 1/2`) of geometric weights bounds `E ||T - I_2||_F^2 <= 13(1-z)/q`, which via `sqrt(det T)/T_{11} >= 1 - 2e` and the arcsine chord inequality controls the shortfall on `(sqrt(1-q), 1)`.
- **Atomless root creation (§3):** Decreasing uniform records among doubly exponential random Gaussian scales force distinct sign changes with asymptotic expectation `>= (3/8)(H_m - 1)`, where `3/8 > 1/(2 pi)` overtakes the interior logarithmic budget; smooth compactly supported truncation then transfers the lower bound via [LN, Theorem 1.5].
- **Parity-dilation Euler product (§4):** Alternating finite subsets `J subset {2, 3, ...}` by parity of `|J|` with weights `R^{-2 sum J}` and dilations `R^{|J|}` multiplies the `k`-th moment difference of two base laws by `prod_{j >= 2} (1 - R^{k - 2j})`, annihilating every nonnegative integer moment while converging weakly back to the two separated base laws with uniform third-moment control as `R -> infty`.

## Contents

- `manuscript.md`: Self-contained mathematical paper incorporating all independent referee revisions.
- `verify_kac_nonuniversal.py`: Primary offline pure-stdlib Python 3.9+ verifier (exact rational checks and 35 physical single-line mathematical mutation checks).
- `audit_verify_kac_nonuniversal.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier (exact rational checks and 38 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_kac_nonuniversal.py
python -B -S -O verify_kac_nonuniversal.py
python -B -S verify_kac_nonuniversal.py --mutate
python -B -S -O verify_kac_nonuniversal.py --mutate

python -B -S audit_verify_kac_nonuniversal.py
python -B -S -O audit_verify_kac_nonuniversal.py
python -B -S audit_verify_kac_nonuniversal.py --mutate
python -B -S -O audit_verify_kac_nonuniversal.py --mutate
```

# When Does an AM-Space Admit a Nonzero f-Algebra Multiplication?

## Overview

This directory completely resolves **Question 4.7** of David Munoz-Lahoz, *f-algebra products on AL and AM-spaces* (*Mathematische Zeitschrift* **313** (2026), article 14; `doi:10.1007/s00209-026-04042-3`; `arXiv:2507.08435v3`, §4, p. 15), asking for a simple intrinsic characterization of real AM-spaces admitting only the zero `f`-algebra product (`W_X = {0}`).

## Main Results

- **Five-Way Intrinsic Characterization Theorem:** For any real AM-space `X` (without assuming an order unit, weak unit, separability, norm attainment, or projection bands), the following are equivalent:
  1. `X` admits a nonzero `f`-algebra product (`W_X != {0}`);
  2. There exist `u, v in X_+` with `v != 0` such that `v \wedge (x - u)^+ = 0` for all `x in (B_X)_+` (equivalently, `p(u) >= ||p||` on every nonzero lattice-homomorphism ray `p in K_X^*` with `p(v) > 0`);
  3. There exist a nonzero norm-closed order ideal `J` and `u in X_+` with `B_J \subseteq [-u, u]`;
  4. Some nonzero norm-closed order ideal `J` of `X` is contained in a principal order ideal `I_u` of `X`;
  5. Some nonzero norm-closed order ideal `J` of `X` is Banach-lattice isomorphic (not necessarily isometrically) to `C_0(L)` for a locally compact Hausdorff space `L`.
- **Singularity-Free Construction & Concrete Distinctions:** From a nonzero weight `F`, multiplying the bounded zero-homogeneous truncation `(F(p)p(a) - delta)^+` by `p(a)` guarantees weak-star continuity at `0` and produces `v in X_+`; conversely, weak-star lower semicontinuity of the norm makes `D = {p in K^* : p(u) >= ||p||}` relatively closed, so `F(p) = p(v)/p(u)^2` (0 where `p(u)=0`) vanishes on a whole neighborhood of every denominator zero and yields an explicit product with `P(u,u) = v > 0`. Section 4 further supplies explicit zero-product spaces `E_I` on `[-1,1]^I` (including separable spaces with quasi-interior points for `I = N` and direct sums `E_I \oplus_\infty E_I` with centre `R^2`), reverse-ratio proportional gluing models, and non-lattice mixed constraints.

## Contents

- `manuscript.md`: Self-contained mathematical paper (passed independent zero-code blind referee audit with `0 P0 / 0 P1 / 2 P2`, both P2 expositional refinements fully integrated).
- `verify_am_space_zero_falgebra.py`: Primary offline pure-stdlib Python 3.9+ verifier (290 finite ray-gluing models, 24 local chart pairs, scalar-block and mixed-relation checks, reverse-ratio gluing weights, plus 32 physical single-line mathematical mutation checks).
- `audit_verify_am_space_zero_falgebra.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier built during blind review (independent rational gluing models, 10 continuous tent families refuting lattice suprema under mixed relations, 14 fresh-axis cylinder escapes, 7 centre-limit checks, reverse-ratio gluing, plus 36 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_am_space_zero_falgebra.py
python -B -S -O verify_am_space_zero_falgebra.py
python -B -S verify_am_space_zero_falgebra.py --mutate
python -B -S -O verify_am_space_zero_falgebra.py --mutate

python -B -S audit_verify_am_space_zero_falgebra.py
python -B -S -O audit_verify_am_space_zero_falgebra.py
python -B -S audit_verify_am_space_zero_falgebra.py --mutate
python -B -S -O audit_verify_am_space_zero_falgebra.py --mutate
```

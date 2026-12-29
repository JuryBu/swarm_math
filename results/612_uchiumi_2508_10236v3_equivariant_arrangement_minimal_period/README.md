# Minimal Periods of Equivariant Characteristic Quasi-Polynomials

## Overview

This directory resolves **Questions 2.10 and 2.12** of R. Uchiumi, *The characteristic quasi-polynomials of hyperplane arrangements with actions of finite groups* (`arXiv:2508.10236v3`; *Journal of Algebra* **715** (2027), 747-779, `doi:10.1016/j.jalgebra.2026.11.016`), and extends the arithmetic criterion to the Burnside orbit-count quasi-polynomial.

## Main Results

Let a finite group `Gamma` act linearly on a lattice `L ~ Z^l` preserving the signed set of nonzero integral defining forms `alpha_1, ..., alpha_n in L^vee`, with mod-`q` complement `M_q` and permutation character `g |-> f_g(q) = |M_q^g|`.

1. **Exact minimal period via surviving fixed-torus layers (Theorem 1):** On each fixed torus `F_g = ker(g - I : T -> T)`, discard bad ambient components contained in some hypertorus `H_i = ker(alpha_i)`. On surviving ambient components `A`, every intersection layer `Y subseteq A` contributes with strict alternating sign `(-1)^(r_g - dim Y) mu(A, Y) > 0`, so no cancellation occurs within a single group element `g` at any degree. Hence `P_g = lcm d(Y)` over surviving layers `Y subseteq A` and `P = lcm_g P_g`, yielding an exact prime-power characterization of `n_Gamma | P`, `P | n_Gamma`, `P = L_0 = lcm(n_A, n_Gamma)`, strict period drop, strict jump, and incomparability.
2. **Coordinate-free finite-dual criterion:** Component orders and survival are tested purely on the finite torsion groups `K_J = Tor(L^vee / ((g - I)^* L^vee + sum_{j in J} Z alpha_j))` via finite characters `tau in Hom(K_J, Q/Z)` nonvanishing on the images of all ambiently torsion forms `I_0` (requiring no injectivity of `K_empty -> K_J`).
3. **Integer Smith-Fourier formula and Burnside orbit cancellation (Theorem 2):** Using exact-order divisor inversion `t_{g,J}(d)` from the Smith normal form of stacked matrices `B_{g,J}`, the degree-stratified signed coefficients `C_{g,k,d}` and orbit averages `bar C_{k,d}` give the exact minimal period and generating-function root-of-unity pole orders for both individual evaluations and the Burnside orbit count `b(q)`, where opposite-sign cancellations across distinct group elements can erase an entire nontrivial period.
4. **Six separating families:** Explicit examples exhibit ambient collapse (`P = 1 < L_0 = 2`), lower-degree raw-order-4 removal on a bad ambient component without killing `f_g`, unbounded mixed prime-power jumps (`P = m`, `L_0 = 1`), complete Burnside orbit period erasure (`P = 2t + 1`, `P_orbit = 1`), jointly witnessed baseline primes (`P = L_0 = 10`), and divisibility incomparability (`L_0 = 2`, `P = 3`).

## Attribution and Scope

The proof of Theorem 1 assembles existing toric-layer and saturation tools on the fixed cokernels—specifically Tran-Yoshinaga (2019, Definition 3.3 and Theorem 4.8 / journal Theorem 4.7) for bad-component deletion and partial layer inversion and Higashitani-Tran-Yoshinaga (2023, Section 6, Claim 6.3 and eq. (6.4)) for degree-by-degree same-sign saturation—together with Uchiumi's fixed-point Smith formula, Chen-Wang's (2012) homogeneous-truncation framework, and standard quasi-polynomial pole-period theory (Beck-Sam-Woods 2008). All conclusions apply to central integral arrangements under integral linear finite-group actions preserving the signed form set.

## Contents

- `manuscript.md`: Self-contained mathematical paper incorporating all independent referee revisions.
- `verify_equivariant_arrangement_period.py`: Primary offline pure-stdlib Python 3.9+ verifier (exact Smith normal form, surviving finite-dual character enumeration, divisor-inverted signed coefficients, Burnside orbit checks across all six separating families and prime-power regimes, and 32 physical single-line mathematical mutation checks).
- `audit_verify_equivariant_arrangement_period.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier (explicit unimodular Smith certificates, finite-dual layer poset Mobius inversion, cyclotomic rational-series pole multiplicity verification, 386,499 direct ambient-tuple evaluations and 1,091 fixed-point/orbit comparisons across 15 families plus nonorthogonal rank-3 stress cases, and 39 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_equivariant_arrangement_period.py
python -B -S -O verify_equivariant_arrangement_period.py
python -B -S verify_equivariant_arrangement_period.py --mutate
python -B -S -O verify_equivariant_arrangement_period.py --mutate

python -B -S audit_verify_equivariant_arrangement_period.py
python -B -S -O audit_verify_equivariant_arrangement_period.py
python -B -S audit_verify_equivariant_arrangement_period.py --mutate
python -B -S -O audit_verify_equivariant_arrangement_period.py --mutate
```

# Small Separating Sets for Quiver Semi-Invariants: A Connectivity Distinction

## Overview

This directory contains a complete resolution of Conjecture 1.8 of J. Elmer, *The separating variety for matrix invariants* (`arXiv:2508.13865v1`; updating Conjecture 4.2 of `arXiv:2211.17088v1`), clarifying the exact role of connectedness in the separating-set characterization of finite and tame representation type for complex quiver semi-invariants.

## Main Results

For a finite quiver `Q` over `\mathbb{C}` and dimension vector `a`, let `R_a = \mathbb{C}[V_a]^{G_a}` be the ring of semi-invariants under the vertexwise special linear group `G_a = \prod_i SL_{a_i}`, let `s(Q, a)` be the minimum cardinality of a (not necessarily homogeneous) separating set in `R_a`, and write `P(Q)` for the condition `s(Q, a) <= dim R_a + 1` for every `a`.

1. **Complete characterization for connected quivers (Theorem (a)):** For a finite connected quiver `Q` (with arbitrary orientation, loops, or multiple arrows), `P(Q)` holds if and only if `Q` has finite or tame representation type. The forward implication follows from Skowronski-Weyman Theorem 1; conversely, every connected wild quiver admits a positive integral vector `d` such that for every `p >= 4`,
   `s(Q, p d) >= dim R_{p d} + p - 1`.
2. **Disproof without connectedness (Theorem (b)):** Every wild (possibly disconnected) quiver fails `P(Q)`. However, a disjoint union of `k` copies of the inward affine `D_4` four-star is tame, yet at the sum `a` of the `k` null roots `(2; 1, 1, 1, 1)` it satisfies `dim R_a = 5k` and exact minimum `s(Q, a) = 6k`. At `k = 2`, the minimum is `12 > 11` even when arbitrary nonhomogeneous, mixed-component separating polynomials are allowed, disproving the unrestricted finite-quiver equivalence.

## Proof Architecture

- **Auxiliary `Sp_4^k` symplectic Gram nullcone & Reynolds-Cech lower bound (§2):** On the doubled space of `k` four-stars, stacking `Y = (A; B)` with `Omega = diag(J, -J)` turns the `6k` bracket differences `b_{ij}(A) - b_{ij}(B)` into algebraically independent generators of `B = \mathbb{C}[V^2]^{Sp_4^k}`, identifying the full separating variety set-theoretically with the `Sp_4^k` nullcone. Splitting `B -> T` via the Reynolds operator injects `H^{6k}_{(z)}(B) != 0` into `H^{6k}_{(z)T}(T)`, forcing arithmetic rank `>= 6k` (distinguishing the sharp mixed-component bound for `k >= 2` from the single-star Dufresne-Kraft corollary).
- **Stable Schur multiples, closed `SL`-orbits, and Luna etale slice transfer (§§3-4):** For any connected wild quiver, Perron spectral radius `> 2` supplies a positive integral vector `d` with `(2I - A) d <= 0` nonzero and a stable Schur representation `W` (no acyclicity hypothesis). At `x = W^{\oplus p}`, the `G`-orbit is proved closed under the vertexwise special linear group via 1-PS weight filtrations and unitriangular determinant-1 lifts. The `G`-normal complement decomposes as `N = \mathbb{C}^{r-1}_{triv} \oplus Mat_p^n` (`n = 1 - q(d) >= 2`), where `H = G_x` has the exact same `PGL_p` conjugation action as `GL_p`. Luna's etale slice theorem identifies the reduced germs of the global and slice separating varieties at `(0, 0)`, transferring Elmer's matrix-conjugation component bound to yield excess `p - 1` for all `p >= 4`.

## Contents

- `manuscript.md`: Self-contained mathematical paper incorporating all independent referee revisions.
- `verify_quiver_separating_variety.py`: Primary offline pure-stdlib Python 3.9+ verifier (minimal wild Cartan/incidence/slice checks, 65,536 binary Gram checks, and 30 physical single-line mathematical mutation checks).
- `audit_verify_quiver_separating_variety.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier (458 doubled Gram/Plucker probes, 729 ternary alternating lifts, 22 wild graphs across 3,720 orientation masks and 23,598 subvector checks, exact `SL/GL` differential ranks, 64 codimension triples, and 33 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_quiver_separating_variety.py
python -B -S -O verify_quiver_separating_variety.py
python -B -S verify_quiver_separating_variety.py --mutate
python -B -S -O verify_quiver_separating_variety.py --mutate

python -B -S audit_verify_quiver_separating_variety.py
python -B -S -O audit_verify_quiver_separating_variety.py
python -B -S audit_verify_quiver_separating_variety.py --mutations
python -B -S -O audit_verify_quiver_separating_variety.py --mutations
```

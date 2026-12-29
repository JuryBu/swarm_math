# A Six-Vertex Criterion for Interpolation in Monoid Nerves

## Overview

This directory completely resolves **Questions 2 and 3** (Section "Remaining questions", p. 7) of Gaga Chakhvashvili, *Beck-Chevalley Conditions in Simplicial Sets* (`arXiv:2507.15341v3`), giving complete algebraic characterizations of when the two-fold cocycle nerve `K(M, 2)` (for a commutative monoid `M`) and the Duskin nerve `N A(M)` of the automorphism 2-category (for an arbitrary monoid `M`) are SS-complexes (span-complete simplicial sets in the sense of Definition 1).

## Main Result

- **Unified Six-Vertex Equivalence:** For any monoid `M` with `H = Aut(M)`, let `P = {(a, h) in M x H : a x = h(x) a for all x in M}` be the graded intertwiner monoid under componentwise multiplication, degree map `partial(a, h) = h`, and action `k . (a, h) = (k(a), k h k^{-1})`. The following are equivalent:
  1. `N A(M)` is an SS-complex (satisfies `B_{pq}(n)` for every `n >= 2` and `0 <= p < q <= n`).
  2. `N A(M)` satisfies the single 5-simplex facet-pair test `B_{03}(5)`.
  3. `P` is cancellative and the two-sided invariant preorder `s <= t <==> t s^{-1} in P` in its Ore group of fractions `G = P P^{-1} = P^{-1} P` has binary Riesz interpolation.
- **Question 2 (Commutative `K(M, 2)`):** Setting `H = 1`, `K(M, 2)` is an SS-complex if and only if `M` is a **cancellative refinement monoid**. Cancellativity (group-embeddability) alone is insufficient: the shortest counterexample is `<2, 3> = N \ {1}` (with lower bounds `0, 1` and upper bounds `3, 4` failing `B_{03}(5)`).
- **Question 3 (General `N A(M)` and Finite Monoids):** When the underlying monoid `M` is finite, `N A(M)` is an SS-complex if and only if its center `Z(M)` is a group (in which case `N A(M)` is automatically Kan); merely assuming `Aut(M)` is finite is insufficient, as witnessed by `M = {(1, 0)} U (S_3 x Z_{>0})`. For infinite noncommutative monoids, `S_3 x N` yields an explicit non-Kan SS-complex.

## Contents

- `manuscript.md`: Self-contained mathematical paper (passed independent zero-code blind referee audit with `0 P0 / 1 P1 / 2 P2`, with the finite-`M` scope clarification and counterexample, Definition 1 vs. Proposition 4 source concordance note, and classical Ore/Goodearl attribution fully integrated).
- `verify_ss_complex_monoids.py`: Primary offline pure-stdlib Python 3.9+ verifier (complete verification across all 19,294 GAP Smallsemi monoid isomorphism/anti-isomorphism classes of orders 2..7, native simplex enumerators for `C_2`, two-element semilattice, left-zero adjoined unit, `S_3`, `C_3`, 630 frame-change/interpolation tests across dimensions 2..8, plus 41 physical single-line mathematical mutation checks).
- `audit_verify_chakhvashvili_ss_complex.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier built during blind review (from-scratch multiplication-table DFS enumeration of orders 2..5 with 4,291 fixed-identity tables, 378 chart/frame tests across dimensions 2..7, direct commutative/noncommutative nerve checks, Heisenberg Ore localization tests, finite-`Aut(M)` counterexample check, plus 45 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_ss_complex_monoids.py
python -B -S -O verify_ss_complex_monoids.py
python -B -S verify_ss_complex_monoids.py --mutate
python -B -S -O verify_ss_complex_monoids.py --mutate

python -B -S audit_verify_chakhvashvili_ss_complex.py
python -B -S -O audit_verify_chakhvashvili_ss_complex.py
python -B -S audit_verify_chakhvashvili_ss_complex.py --mutate
python -B -S -O audit_verify_chakhvashvili_ss_complex.py --mutate
```

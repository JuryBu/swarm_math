# Order Bounds for Nonlinear Picard Orbits in Pre-Riesz-Valued Metrics (Çevik, Problem 7.1)

## Overview

This directory provides a multi-class classification for **Problem 7.1** (`e:prob:matkowski`) of C. Çevik, *Vector metrics with values in pre-Riesz spaces II* (`arXiv:2612.38010v2`), asking for which Archimedean pre-Riesz spaces \(E\) the decreasing-iterate Matkowski property (M) holds in every sequentially complete \(E\)-valued vector metric space.

- **Exact bidirectional classifications (IFF) proved**:
  1. **All Archimedean vector lattices with a strong order unit (complete or incomplete)** (Theorem 6): (M) holds if and only if the order-unit norm is sequentially order-continuous (the converse uses an earliest-start finite lattice join requiring no Dedekind or norm completeness).
  2. **All Banach lattices with a weak unit** (Theorem 5): (M) holds if and only if \(E\) has a strong order unit with sequentially order-continuous order-unit norm (equivalently, every weak unit is strong). In particular, for \(C(K)\) on compact Hausdorff \(K\), (M) holds if and only if \(K\) is an almost \(P\)-space.
  3. **All Banach lattices with the principal projection property (including all Dedekind \(\sigma\)-complete Banach lattices)** (Theorem 7): (M) holds if and only if \(\dim E < \infty\).
  4. **Unrestricted real products \(\mathbb{R}^I\) vs. algebraic direct sums \(c_{00}(I)\)** (Theorem 8 & Proposition 3): \(\mathbb{R}^I\) satisfies (M) if and only if \(I\) is finite (via a nonlinear two-adjacent-budget path control that bypasses the diagonal rigidity of positive linear controls); by contrast, \(c_{00}(I)\) satisfies (M) for every index set \(I\).
- **Infinite-dimensional positive Banach lattices and non-lattice cones**:
  - The quotient Banach lattice \(\ell^\infty/c_0\) satisfies (M) despite containing infinite disjoint positive sequences, disproving the naive conjecture that every infinite-dimensional Banach lattice fails; an uncountable countably-supported quotient modulo \(c_0(I)\) gives a positive Banach lattice with no weak unit.
  - Theorem 2 extends the normal-cone Banach sufficiency theorem of Raja–Vaezpour (2008) by dispensing with lattice operations, norm completeness of \(E\), continuity of \(\varphi\) at zero, and \(\varphi \le \mathrm{id}\), covering all finite-dimensional closed pointed generating cones and real spin factors \(\mathbb{R} \oplus H\) (genuinely non-lattice for \(\dim H \ge 2\)) of arbitrary Hilbert dimension.
- **Scope and attribution**:
  Classical order-theoretic equivalences (Veksler 1973; Hager–van Mill 2015; Çevik `2611.12365`) and the normal-cone Banach sufficiency overlap (Raja–Vaezpour 2008) are explicitly cited and distinguished; no full classification over arbitrary unclassified Archimedean pre-Riesz spaces is claimed.

## Files

- `proof.md`: Complete, self-contained mathematical proof.
- `verify_cevik_2612_38010_prob71.py`: Zero-float, pure Python 3.9 standard-library verification companion (non-tame 2D coupling, Lorentz spin-factor cones, earliest-start finite lattice join vs. full enumeration, weak-unit threshold paths, disjoint band prefixes, two-budget product paths with uniform loss gap, and 28 physical source-code mutations verified in both `-B -S` and `-B -S -O` modes).

## Verification

```bash
python -B -S verify_cevik_2612_38010_prob71.py
python -B -S -O verify_cevik_2612_38010_prob71.py
python -B -S verify_cevik_2612_38010_prob71.py --mutate
python -B -S -O verify_cevik_2612_38010_prob71.py --mutate
```

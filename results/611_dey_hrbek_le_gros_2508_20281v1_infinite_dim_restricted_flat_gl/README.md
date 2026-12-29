# A Residue-Field Test for Direct Limits in Restricted Flat Dimension

## Overview

This directory contains an affirmative resolution of **Question 2.5** of S. Dey, M. Hrbek, and G. Le Gros, *Govorov-Lazard and finite deconstructibility for Gorenstein and restricted homological dimensions* (`arXiv:2508.20281v1`), together with a dimension-free equivalence removing the finite-Krull-dimension hypothesis from their Theorem 5.3 and a lifting theorem across embedded-support ideals producing rings of arbitrarily large finite Cohen-Macaulay defect.

## Main Results

Let `R` be a commutative noetherian ring of **arbitrary** (possibly infinite) Krull dimension. Write `F_n` for the class of modules of large restricted flat dimension at most `n`, `S_n = F_n cap mod R`, and `L_n = varinjlim S_n`.

1. **Affirmative answer to Question 2.5 (Theorem 3):** Over every commutative noetherian ring `R` (without any finite-Krull-dimension or dualizing-module assumption), `L_0 = F_0`; i.e., every module of restricted flat dimension zero is a directed colimit of finitely generated modules of restricted flat dimension zero.
2. **Dimension-free equivalence for Theorem 5.3 (Theorem 4):** In arbitrary Krull dimension, `F_n = L_n` for all `n >= 0` if and only if for every prime `p in Spec R` there exists a finitely generated `W in S_{depth R_p}` with `p in Ass_R W` (equivalently, the simultaneous finite-lifting conditions of Theorem 5.3(ii)).
3. **Lifting across embedded-support ideals (Proposition 5 & Corollary 6):** If `Supp_R I subseteq Ass_R R` (in particular, for any finite-length ideal `I`) and `D = R/I` satisfies the associated-prime condition (e.g., `D` is almost Cohen-Macaulay of arbitrary Krull dimension), then `R` satisfies `F_n(R) = L_n(R)` for all `n >= 0`. Idealizations `D \ltimes k` of regular local rings yield non-almost-CM examples of arbitrarily large Cohen-Macaulay defect.
4. **Honest scope boundaries:** Unconditional existence of associated-prime witnesses in Question 5.8, finite deconstructibility in Question 4.5, and Question 1.6 remain open; Question 3.7 is explicitly credited as negatively resolved by Kimura-Mifune-Otake-Takahashi (`arXiv:2608.08228v1`, Theorem 5.7).

## Proof Architecture

- **Variable per-prime syzygy + Koszul spectral-sequence corner (Lemma 1 & Proposition 2):** Each cyclic module `R/q` has finite restricted flat dimension `t(q)` even when `dim R = infty` (Avramov-Iyengar-Lipman Theorem 1.1). Its `t(q)`-th syzygy lies in `S_0 subseteq S_n`, forcing eventual vanishing of `Tor^{R_q}_i(k(q), Y_q)` for any `Y in S_n^top`. The permanent top-right corner `(a, e - depth R_q)` of the Koszul homology spectral sequence truncates this vanishing uniformly down to `i > depth R_q`. Fixing any prime `p`, every subprime `q subseteq p` has `depth R_q <= dim R_p < infty`, so residue-field flat-dimension detection over the local ring `R_p` (Avramov-Foxby Proposition 5.3.F / Christensen-Iyengar-Marley (4.1)) yields `fd_{R_p} Y_p <= dim R_p`, proving `S_n^top subseteq LF_{<infty}` without any global bound on `t(q)`.
- **Syzygy depth realization (Theorem 4):** Uses the Herbera-Hrbek-Le Gros classification of hereditary Tor-pairs (`L_n = C_g`, `F_n = C_{f_n}`) and explicit finite syzygies `V = Omega^h W` (`h = depth R_p - n`) to certify `g(p) <= f_n(p)` pointwise.

## Contents

- `manuscript.md`: Self-contained mathematical paper incorporating all independent referee revisions.
- `verify_gorenstein_restricted_gl.py`: Primary offline pure-stdlib Python 3.9+ verifier (exact bar-resolution Tor dimensions, 2,430 Koszul homology dimensions on polynomial & embedded-socle rings, and 45 physical single-line structure-constant mutation checks).
- `audit_verify_gorenstein_restricted_gl.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier (30 exact Koszul/spectral-corner cases, 10 syzygy depth-shift tests, 14 embedded-support coordinate-prime witnesses, exact Artinian tensor bar-Tor dimensions `(1, 4, 12, 32)`, and 36 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_gorenstein_restricted_gl.py
python -B -S -O verify_gorenstein_restricted_gl.py
python -B -S verify_gorenstein_restricted_gl.py --mutate
python -B -S -O verify_gorenstein_restricted_gl.py --mutate

python -B -S audit_verify_gorenstein_restricted_gl.py
python -B -S -O audit_verify_gorenstein_restricted_gl.py
python -B -S audit_verify_gorenstein_restricted_gl.py --mutate
python -B -S -O audit_verify_gorenstein_restricted_gl.py --mutate
```

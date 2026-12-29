# Finite Filtered Coresolutions for Generic Symmetric Modules

## Overview

This directory contains an unconditional, all-characteristic affirmative resolution of **Question 8.5** of R. Nagpal, A. Snowden, and T. Yu, *Symmetric modules over the infinite polynomial ring I: nilpotent quotients* (*Forum of Mathematics, Sigma* **14** (2026), e115, `doi:10.1017/fms.2026.10262`, `arXiv:2508.04624v1`).

## Main Result

Let `k` be an arbitrary field (of any characteristic), `s >= 1`, `A = k[x_1, x_2, ...]/(x_i^{s+1} : i >= 1)`, and `B = Mod_{R/h_s}^{gen}` the generic category of smooth `G = union_n S_n`-equivariant `A`-modules modulo torsion. Let `F` be the extension-closed class of objects in `B` admitting a finite filtration by modules `bar Q_s(V)` for finite-dimensional `k[S_n]`-modules `V`, and let `U subseteq F` be the class of finite direct sums of `bar P_{s,n}`.

- **Theorem:** Every finite-length object `M in B` admits a finite exact coresolution `0 -> M -> F^0 -> F^1 -> ... -> F^d -> 0` with `F^i in F` for all `i`, and one may moreover choose every strictly positive term `F^i` (`i > 0`) to belong to `U`.
- **Reconciliation with Remark 8.6:** The nonvanishing 2-periodic self-extensions `Ext^i_B(bar Q_{s,1}, bar Q_{s,1}) = k` for all `i >= 0` do not obstruct finite `F`-coresolutions because `bar Q_{s,1}` is itself an admissible degree-zero term (and the manuscript also records the exact terminal phase `x_i` before augmentation).

## Proof Architecture

1. **Opposite-side relative projective orthogonality (Lemma 1):** Whereas [1, Proposition 7.12] treats `Ext^{>0}(bar Q_{s,m}, bar P_{s,n}) = 0`, we establish the opposite vanishing `Ext^i_B(U, F) = 0` (`U in U, F in F, i > 0`) in every characteristic via derived saturation `Q ~ RS(TQ)` ([1, Theorem 6.8, Proposition 7.1]), free-forgetful adjunction, the exact finite-support Young-orbit direct-sum decomposition of `Q|_G` (requiring no semisimplicity), [1, Proposition 3.7], and locally noetherian Grothendieck direct-sum preservation of injectives in `Rep(G)`.
2. **Filtered-kernel covers inside `F` (Lemma 2):** Over the skew group algebra `D \rtimes S_n` (`D = k[x_1, ..., x_n]/(x_i^{s+1})`), every finite-dimensional `V` admits a finite free cover `(D \rtimes S_n)^a -> V` whose finite-dimensional kernel carries an `m`-adic filtration with `m`-trivial layers. Applying the exact induction functor `G_n` ([1, Section 4.5], where the unaveraged norm identifies coinvariants and invariants naturally on the free label-ordering torsor in every characteristic) and `T` yields `0 -> K -> U -> F -> 0` with `K in F, U in U`; Lemma 1 and the snake lemma extend this by induction to all `F in F`.
3. **Right-to-left pullback normalization (Lemma 3):** Pulling back each positive term `F^j` (`j > 0`) along a Lemma 2 epimorphism `U -> F^j` introduces only a contractible adjacent-degree kernel `K -> K`, replacing all strictly positive terms by objects of `U` without increasing coresolution length.
4. **Extension length bound and composition-series induction (Lemma 4):** For `0 -> X -> Y -> Z -> 0` with normalized coresolutions of length at most `d`, dimension shifting yields `Ext^i(C_Z, F_X) = 0` for all `i > 0`. In particular the lifting obstruction in `Ext^2(C_Z, F_X)` vanishes, allowing the pushout extension along `X -> F_X` to lift along `Z -> F_Z` and reducing the bound on `C_Y` to `d - 1`. Simple objects receive finite coresolutions from [1, Theorems 7.2, 8.2, 5.1(c) and Proposition 3.8], completing induction on composition length.

## Contents

- `manuscript.md`: Self-contained mathematical paper incorporating all independent referee revisions.
- `verify_nsy_filtered_resolutions.py`: Primary offline pure-stdlib Python 3.9+ verifier (306 permutation-character / Young-orbit checks, 112 exact periodic-complex checks, 490 radical-filtration pairings, 15 ordinary-module augmentation slices, 474 normalized arrow complexes over `F_2, F_3, F_5`, 12 fresh-letter invariant slices, and 37 physical single-line mathematical mutation checks).
- `audit_verify_nsy_filtered_resolutions.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier (2,488 label-torsor / unaveraged-norm vs. modular-invariant controls over `Q, F_2, F_3, F_5`, 555 regular-module basis checks, 794 decorations across 59 orbit types, 296 radical-filtration kernel dimensions, 8 pullback/pushout diagram tests, 260 periodic-phase checks catching the printed `x_i^s` terminal phase, and 33 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_nsy_filtered_resolutions.py
python -B -S -O verify_nsy_filtered_resolutions.py
python -B -S verify_nsy_filtered_resolutions.py --mutate
python -B -S -O verify_nsy_filtered_resolutions.py --mutate

python -B -S audit_verify_nsy_filtered_resolutions.py
python -B -S -O audit_verify_nsy_filtered_resolutions.py
python -B -S audit_verify_nsy_filtered_resolutions.py --mutate
python -B -S -O audit_verify_nsy_filtered_resolutions.py --mutate
```

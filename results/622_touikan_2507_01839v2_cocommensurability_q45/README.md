# Dihedral Outer Actions on a Free Group of Rank Two and Common Finite Extensions

## Overview

This directory resolves **Question 4.5** (`qu:virt-free-cocom`) of N. Touikan (with an appendix by A. Minasyan), *On the proofs of Leighton's Graph Covering Theorem, a notion dual to commensurability, and normal virtual retracts* (`arXiv:2507.01839v2`, §4, p. 9), comparing square (`D_4`) and hexagon (`D_6`) symmetries of the rank-two free group `F_2` with respect to co-commensurability (embedding both as finite-index subgroups into a common abstract group).

## Main Results

Let `F = F_2`, `P_4 = D_4` and `P_6 = D_6` be the maximal finite subgroups in `Out(F) = GL_2(Z) = D_4 *_{D_2} D_6`, and `E_i = pi^{-1}(P_i) <= Aut(F)` be their canonical preimages.

- **Part (i) (No Faithful Split `D_6` Action):** Recalling Meskin's theorem (with a transparent geometric verification via rank-two core graph stabilizers), `Aut(F)` contains no element of order 6; thus a faithful semidirect product `F \rtimes D_6` does not exist and `E_6` does not split.
- **Part (ii) (`E_4` and `E_6` Are Not Co-Commensurable):** Even though both `E_4` and `E_6` act properly and cocompactly on the same uncolored trivalent tree (as full symmetry lifts of the barbell and theta graphs), they admit **no** common finite-index overgroup `H` under any abstract embeddings. Any such `H` acts cocompactly with finite stabilizers on a common reduced minimal tree `T`; the rank-two core census (`sum(deg v - 2) = 2` -> rose, barbell, theta, automorphism orders `8, 8, 12`) forces `T` to be trivalent with `H` locally transitive (theta side) and vertex-transitive (barbell side), hence directed-edge transitive. By the maximal `s`-arc stabilization lemma (Tutte / Arnadottir-Lederle-Moller), the `E_4`-involution `u: a -> a, b -> b^{-1}` fixing the axis of `a` lies in the kernel of `H -> Aut(T)`, forcing `b^2` to act trivially on `T`, contradicting the free action of `F`.
- **Part (iii) (Exact Classification for Genuine Semidirect Products):** Fixing any faithful `D_4` action on `F` and any homomorphism `alpha: D_6 -> Aut(F)`, the semidirect product `F \rtimes_alpha D_6` is co-commensurable with `F \rtimes D_4` **if and only if** `alpha(D_6)` has no element of order 3 (yielding explicit opposite answers when `alpha` is unspecified; the positive case embeds both into `E_4 x D_6` with indices 12 and 8).

## Contents

- `manuscript.md`: Self-contained mathematical paper (passed independent zero-code blind referee audit with `0 P0`, and with all 1 attribution P1 and 1 attribution P2 comments fully integrated).
- `verify_cocommensurable_q45.py`: Primary offline pure-stdlib Python 3.9+ verifier (full oriented-edge automorphism census of rose/barbell/theta, integral homology faithfulness, theta order-6 fixed-point obstruction, explicit index 8/12 embeddings inside `D_4 x D_6`, plus 44 distinct single-line physical mutations rejected in both `-B -S` and `-B -S -O`, 88/88 total rejections).
- `audit_verify_cocommensurable_q45.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier built during blind review (independent dart-permutation graph automorphism solver, based barbell word reduction across 256 words, exhaustive index check across all 28 homomorphisms `D_6 -> D_4`, radius-5 trivalent tree `s`-arc propagation across 83 off-axis vertices / 273 steps, plus 37 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_cocommensurable_q45.py
python -B -S -O verify_cocommensurable_q45.py
python -B -S verify_cocommensurable_q45.py --mutate
python -B -S -O verify_cocommensurable_q45.py --mutate

python -B -S audit_verify_cocommensurable_q45.py
python -B -S -O audit_verify_cocommensurable_q45.py
python -B -S audit_verify_cocommensurable_q45.py --mutate
python -B -S -O audit_verify_cocommensurable_q45.py --mutate
```

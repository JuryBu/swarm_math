# A Block-System Criterion for the Hopf-Galois Correspondence in Simple Type

## Overview

This directory contains a complete affirmative resolution of **Conjecture 6.1** of A. Darlington and E. A. O'Brien, *Constructing Hopf-Galois structures and skew bracoids of small degree* (`arXiv:2508.03372v2`), proving that for every nonabelian finite simple group `T` and every finite separable field extension, a Hopf-Galois structure of type `T` admits a bijective Hopf-Galois correspondence if and only if it is almost classically Galois.

## Main Result

Represent a Hopf-Galois structure of type `T` via its left regular subgroup `L = lambda(T)` inside `Sym(T)`, its commuting right regular centralizer `R = rho(T)`, and a transitive subgroup `M <= Hol(T)` with point stabilizer `D = M_1`.

- **Theorem:** If `T` is a nonabelian finite simple group, then every `M`-block system belongs to the image of the Hopf-Galois correspondence if and only if `R <= M` (i.e., the specified Hopf-Galois structure is almost classically Galois). The theorem holds for arbitrary finite separable extensions, not only Galois extensions, and makes no splitting assumption on `Aut(T) -> Out(T)`.

## Proof Architecture

1. **Block-system right-regular criterion (Lemma 1):** For any finite group `T`, an `M`-block system lies in the image of the Hopf-Galois correspondence (matching the Greither-Pareigis / Byott / Martin-Lyons-Truman opposite-law dictionary) if and only if `R` preserves its partition. This immediately establishes sufficiency (`R <= M` implies bijectivity) for all finite types.
2. **O'Nan-Scott regular simple normal-subgroup lemma (Lemma 2):** If a finite primitive permutation group `P` has a regular normal subgroup `S` that is a single nonabelian simple group, then by the O'Nan-Scott theorem (Liebeck-Praeger-Saxl 1988, Section 2, Case 2(b), pp. 395-396, relying on CFSG via Schreier's theorem), `S` cannot be the unique minimal normal subgroup; a second minimal normal subgroup commutes with `S`, is transitive by primitivity, and therefore equals the regular centralizer `C_{Sym}(S) <= P`.
3. **Double application via fibre-product coordinates (Theorem):** Assuming bijective correspondence, `K = LM` has only block systems preserved by both `L` and `R`, which come from normal subgroups of `T`; simplicity makes `K` primitive and Lemma 2 forces `R <= K`. Identifying `Hol(T)` with the fibre product `{(a, b) in Aut(T)^2 : aI = bI}` (`I = Inn(T)`, `L = I x 1`, `R = 1 x I`), `J = M cap R` is normal in `K`. If `J != 1`, primitivity forces `J = R`. If `J = 1`, then `p_1|_M` is injective and `S = M cap (I x I)` is the graph of an automorphism of `I`, normal in `M`, with `I <= p_1(M)`; surjectivity then forces `M` itself to be primitive and `S` regular, so a second application of Lemma 2 to `(M, S)` yields a nontrivial element of `C_M(S)` injecting via `p_1` into `C_{Aut(T)}(I) = 1`, contradiction.

## Contents

- `manuscript.md`: Self-contained mathematical paper incorporating all independent referee revisions.
- `verify_simple_hopf_galois.py`: Primary offline pure-stdlib Python 3.9+ verifier (complete fibre-product enumeration of all `850` literal transitive subgroups of `Hol(A_5)` (`156` both, `694` neither, `0` mismatches) and all `2,280` literal transitive subgroups of `Hol(PSL_2(7))` (`413` both, `1,867` neither, `0` mismatches), independent principal-congruence correspondence verification, and 39 physical single-line mathematical mutation checks).
- `audit_verify_simple_hopf_galois.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier (from-scratch construction of `Aut(A_5)` and `Aut(PSL_2(7))`, independent full enumeration reproducing `850` and `2,280` with `0` mismatches, explicit non-simple controls on `S_3, A_4, C_4, D_8` exhibiting surjective non-almost-classical structures for `S_3` and `D_8`, and 36 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_simple_hopf_galois.py
python -B -S -O verify_simple_hopf_galois.py
python -B -S verify_simple_hopf_galois.py --mutate
python -B -S -O verify_simple_hopf_galois.py --mutate

python -B -S audit_verify_simple_hopf_galois.py
python -B -S -O audit_verify_simple_hopf_galois.py
python -B -S audit_verify_simple_hopf_galois.py --mutate
python -B -S -O audit_verify_simple_hopf_galois.py --mutate
```

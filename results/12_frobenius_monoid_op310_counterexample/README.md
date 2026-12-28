# 19-Element Non-Commutative Frobenius Monoid Witness for Shahzamanian Open Problem 3.10

- **Target Problem**: M. H. Shahzamanian (arXiv:2612.27017v1) Section 3.2 Open Problem 3.10
- **Classification**: Preempted on Literal Existence Question (Independent 19-Element C_2 x C_2 Pure-Init Lean 4.34.1 Witness with Equal 4D Left/Right Socles and Dual Left/Right Stabilizer Ideal Failure)
- **Formal Verification**: Lean 4.34.1 pure Init (24 modules, 304 decls, 213 theorems, 0 custom axioms)
- **Initial Timestamp**: 2026-12-22T00:58:50Z (commit `0e6ccb255ca0`, Unix `1797901130`; author attribution errata `0222e0a06fa7` on `2026-12-27T18:57:53Z`)

## Summary

Constructs an explicit 19-element non-commutative finite monoid with zero `M = H* u H* t u {z}` having abelian unit group `G = C_2 x C_2` (`{0, 1, 3, 4}`), central idempotents `{0, 18}`, nilpotent nonunit ideal `N` (`|N| = 15, |N^2| = 7, |N^3| = 2, |N^4| = 1`), well-defined Section 3.2 orbit quotient `G m = m G` on all 19 elements, 18x18 contracted-algebra Gram matrix `B` of exact determinant `4096 = 2^12` with explicit integer inverse numerator `B W = W B = 4 I_18` (invertible over `Z[1/2]` and every field `K` with `char(K) != 2`), and equal 4-dimensional left and right socles. For character `chi_{10}(u, v) = (-1)^u`, element `a = 6` lies in both the paper's left-stabilizer subset `I_L` and the dual right-stabilizer subset `I_R`, while `9 * 6 = 11 notin I_L` and `6 * 9 = 15 notin I_R`, giving an affirmative witness to Open Problem 3.10.

## Priority, Scope, and Honest Boundaries

1. **External Priority Disclosure (`PREEMPTED`)**: An affirmative answer to M. H. Shahzamanian (`arXiv:2612.27017v1`, `2026-12-16T17:31:20Z`) Section 3.2 Open Problem 3.10 under the exact same Section 3.2 well-defined quotient convention (`G m = m G`) was previously preregistered externally in `the-omega-institute/trureturing` Issue `#45195` (`2026-12-17T16:12:16Z`, `Delta_t = -377,194 s` prior to initial commit `0e6ccb255ca0`, exhibiting a 14-element `C_2 x C_2` Frobenius monoid with `N^4 = {z}` and `13x13` Gram determinant `-256`, plus a Lemma 3.13 proof that nilpotency index 4 is minimal), with follow-up Lean 4.35.0 Reg bindings tracked in Issue `#45202` (`2026-12-17T17:07:04Z`, `Delta_t = -373,906 s`).
2. **Correction of Global Minimality Wording and Sibling Cross-Reference**: As explicitly noted in `FrobeniusMonoidOP310Core_Lean4/README.md` (*"This is an existence witness, not a proof of global minimality"*), `|M| = 19` is minimal only with respect to proper submonoids and nontrivial Rees quotients preserving the 4-dimensional socle of this specific construction, not globally minimal across all Open Problem 3.10 witnesses (`|M| = 14` in `trureturing#45195` under `G m = m G`, and `|M| = 13` with cyclic `G = C_2` and a **symmetric** Frobenius algebra `det = 16` in sibling `results/247_shahzamanian_op310_13_monoid_symmetric_frobenius` under the general Section 3.3 setting). Characteristic 2 is excluded (`det(B) = 2^12`).
3. **Unpreempted Formalization Value**: Standalone zero-Mathlib pure-Init Lean 4.34.1 verification of all 6,859 associativity triples, explicit `B W = W B = 4 I_18` over `Z` and `Q`, arbitrary-ring `Z[1/2]` base-change specialization, exact 4-dimensional left/right socle basis proofs, Fourier/Peirce character-projector multiplicities `(8, 4, 4, 2)`, and simultaneous dual failure of `I_L` and `I_R`.

## Verification Artifacts

- `FrobeniusMonoidOP310Core_Lean4.tar.gz` (25,484 B, SHA-256 `622eb11da14439b3d0d948b0f2cb184135a5383b05805b900d6c8cf918a75ef8`) -- Pure-Init Lean 4.34.1 core, `CAYLEY.txt`, `MATRICES.txt`, and standalone zero-float Python verifier (with bundled standalone zero-float Python verifier).

## References

1. M. H. Shahzamanian, *The Determinant of a Class of Finite Semigroups with Central Idempotents*, preprint (16 Dec 2026), `arXiv:2612.27017v1` [math.RA], https://arxiv.org/abs/2612.27017v1 (Section 3.2, Proposition 3.1 and Open Problem 3.10, pp. 18-21).
2. M. H. Shahzamanian, *The determinant of semigroups of the pseudovariety ECOM*, Journal of Algebra and Its Applications **24** (2025), DOI: `10.1142/s0219498825502731`.
3. Jan Okninski, *Nilpotent Semigroups and Semigroup Algebras*, Journal of Algebra **169** (1994), no. 2, 490-510, DOI: `10.1006/jabr.1994.1322`.
4. I. S. Ponizovskii, *Finite commutative semigroups having Frobenius semigroup algebras*, Mathematical Notes **3** (1968), 256-260, DOI: `10.1007/bf02194644`.
5. `the-omega-institute/trureturing` Issue `#45195`, *Preregister a finite Frobenius monoid for Shahzamanian Open Problem 3.10* (`2026-12-17T16:12:16Z`), https://github.com/the-omega-institute/trureturing/issues/45195 (14-element `C_2 x C_2` prior witness; Reg follow-up Issue `#45202`, https://github.com/the-omega-institute/trureturing/issues/45202).
6. Companion repository entry `results/247_shahzamanian_op310_13_monoid_symmetric_frobenius` (`2026-12-25T08:24:45Z`), 13-element `C_2` symmetric Frobenius witness in the Section 3.3 setting.

# All-Characteristic p >= 5 Wildness of the Higher-Degree Generalized Binomial Nagata Family F_{r,h,c} (Unconditional for p >= 7 and Conditional Characteristic-5 Transfer via Dir 17)

- **Target Problem**: Higher-Degree Generalized Nagata Automorphisms F_{r,h,c} over Arbitrary Fields of Characteristic p >= 5 (extending Shigeru Kuroda, arXiv:2609.14611v2, Theorem 1.6, without p nmid r,n,d or n >= r-1)
- **Classification**: INTERNAL_OVERLAP (Zero External Preemptions; Characteristic-5 Branch Depends on Intra-Repo Dir 17 and Shares Cusp Machinery with Dir 18)
- **Formal Verification**: Zero-float deterministic Python 3.9+ algebraic verifiers and clean-room independent audit (no end-to-end Lean 4 proof of the ternary SU reduction machine in this directory)
- **Initial Timestamp**: 2026-12-22T04:01:15Z (commit `4a1f7b3522c80c0dde0a71c83329cfe5c8b9102c`)

## Summary

Establishes wildness over every field K of characteristic p >= 5 (without perfection assumptions) for the higher-degree division-free generalized binomial Nagata family
F_{r,h,c}(x, y, z) = (x - sum_{t=1}^r C(r, t) y^(r-t) h^(t-1) u^t, y + h u, z),
where Delta = h(z) x + y^r and u = c(z) Delta, for all integers r >= 2, all nonconstant h(z) in K[z] (deg_z h = n >= 1), and all nonzero c(z) in K[z] (deg_z c = d >= 0) -- removing the coprimality conditions p nmid r, p nmid n, p nmid d as well as the degree threshold n >= r - 1. The algebraic identities hold over Z[Y, H, U, V] with zero division by r, t!, or p (including over zero-divisor rings). Keeping fixed ordinary-first lexicographic weight M = 1 flips the initial projection plane between (x, z) and (y, z) across n = r - 1 while preserving the exact integer lattice certificate A = r B - n C across all 6 coordinate permutations, and rules out both standard SU and weak SU pairs via the universal no-Hasse-penalty top-degree Cartier cusp bound. The result is unconditional on Shigeru Kuroda (arXiv:2609.14611v2, Theorem 1.6 / `thm:mainSU`) for all primes p >= 7, and transfers to p = 5 via the characteristic-5 fixed-weight first-move theorem (FM_5).

## Scope and Honest Boundaries

1. **Intra-Repository Dependencies (`INTERNAL_OVERLAP`)**: While the p >= 7 branch invokes Kuroda's public Theorem 1.6 directly, the characteristic-5 branch is not self-contained in this directory: it relies on the characteristic-5 fixed-weight first-move theorem (`FM_5`) archived in `results/17_char5_nagata_automorphism_wildness` (initial commit `0e6ccb255ca05c31ee0a4f92f3e13d2bd5b489a5`, 2026-12-22T00:58:50Z) and shares the universal all-prime Cartier cusp degree bound with `results/18_all_prime_cusp_bound_and_char5_generalized_nagata` (commit `69f917288ffab76f537100c5e32df8b0178c67da`, 2026-12-22T02:28:50Z). Higher-dimensional Route 4B extensions appear in `results/44_highdim_poschar_nagata_route4b_and_kotzig_walecki_13m`.
2. **Finite Algebraic Verification Scope**: Independently checked by a 359-line finite verifier (`69` parameter cases, `828` ordered triples, `23/23` negative controls) and a 1,097-line clean-room verifier (`36` sparse-polynomial cases across F_5/F_7/F_11 including p | r, n, d and 1 <= n < r - 1, `432` six-permutation lattice/SU checks, `5,824` exact-rational char-5 oriented checks, and `18/18` live destructive source mutations).
3. **Open Regimes**: Sharp tame boundary occurs at deg_z(h) = 0 or c = 0. Characteristics p = 2 and p = 3 remain open, and end-to-end Lean 4 formalization of the full ternary positive-characteristic Shestakov-Umirbaev reduction machine remains open.

## Verification Artifacts

- `verify_all_pge5_generalized_nagata_frhc.py` (`14,538` B, SHA-256 `613a7b9acd423423ca51d9c5756b591f71cfce783e31f3401e295d41fea5e74b`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_all_pge5_generalized_nagata_frhc.py`)
- `verify_all_pge5_generalized_nagata_cleanroom_audit.py` (`41,324` B, SHA-256 `c2ae84cb86d9db71e323cb1fb2b384b7aa575f3c1db0abc1a1f4fb3de40841a8`) -- 1,097-line zero-float deterministic Python 3.9+ clean-room verifier (`python3 -B -S verify_all_pge5_generalized_nagata_cleanroom_audit.py`)

## References

1. Shigeru Kuroda, *Nagata's conjecture on a polynomial automorphism in positive characteristic*, arXiv:2609.14611v2 [math.AG] (v1 submitted 2026-09-13; v2 updated 2026-09-23), Theorem 1.6 (`thm:mainSU`) and Theorem 1.10 (`thm:main`). https://arxiv.org/abs/2609.14611v2
2. Masayoshi Nagata, *On Automorphism Group of k[x, y]*, Lectures in Mathematics, Department of Mathematics, Kyoto University, Vol. 5, Kinokuniya Book-Store Co., Tokyo (1972).
3. Ivan P. Shestakov and Ualbai U. Umirbaev, *The tame and the wild automorphisms of polynomial rings in three variables*, Journal of the American Mathematical Society 17(1) (2004), 197-227. https://doi.org/10.1090/S0894-0347-03-00440-5

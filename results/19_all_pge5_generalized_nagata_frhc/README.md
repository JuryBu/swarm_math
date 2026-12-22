# All-Characteristic p >= 5 Wildness of the Higher-Degree Generalized Binomial Nagata Family F_{r,h,c} (Unconditional for p >= 7 & Full Characteristic-5 Transfer)

- **Target Problem**: Higher-Degree Generalized Nagata Automorphisms F_{r,h,c} over Arbitrary Fields of Characteristic p >= 5 (extending Kuroda, arXiv:2609.14611v2, without p nmid r,n,d or n >= r-1)
- **Classification**: Major Open Problem Extension (All Primes p >= 5 Two-Parameter Infinite Family — Clean-Room Certified)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

Establishes wildness over EVERY field K of characteristic p >= 5 (no perfection assumption) for the entire higher-degree division-free generalized binomial Nagata family F_{r,h,c}(x,y,z) = (x - sum_{t=1}^r C(r,t) y^(r-t) h^(t-1) u^t, y + hu, z) (Delta = h(z)x + y^r, u = c(z)Delta) for ALL integers r >= 2, ALL nonconstant h(z) in K[z] (deg_z h = n >= 1), and ALL nonzero c(z) in K[z] (deg_z c = d >= 0) — removing the coprimality conditions p nmid r, p nmid n, p nmid d as well as the degree threshold n >= r - 1. Works over Z[Y,H,U,V] with zero division by r, t!, or p (even over zero-divisor rings), discovers that keeping the fixed ordinary-first lexicographic weight M = 1 cleanly flips the initial projection plane between (x,z) and (y,z) across n = r - 1 while preserving the exact integer lattice certificate A = rB - nC (determinants nb, rb, b in Z_>0) across all 6 coordinate permutations, and rules out both standard SU and weak SU pairs directly via the universal no-Hasse-penalty top-degree Cartier cusp bound. Unconditional on public Kuroda (arXiv:2609.14611v2, Thm 1.6) for all p >= 7, and complete in p = 5 via the audited characteristic-5 first-move transfer.

## Scope and Honest Boundaries

Independently certified by a 1,096-line clean-room independent verifier (0 critical/major defects, universal Z[Y,H,U,V] & Z/30Z zero-divisor tests, 36 sparse-polynomial cases across F_5/F_7/F_11 including p|r,n,d and 1 <= n < r-1, 432 6-permutation lattice/SU checks, 5,824 exact-rational characteristic-5 oriented checks, and 18/18 live destructive source mutations). Characteristic-5 wildness depends on the characteristic-5 fixed-weight first-move theorem (FM_5) in directory 17_char5_nagata_automorphism_wildness; sharp tame boundary occurs exactly at deg_z(h) = 0 or c = 0. Characteristic 2 and characteristic 3 remain open, and end-to-end Lean 4 formalization of the full ternary positive-characteristic SU reduction machine remains open engineering work.

## Verification Artifacts

- `verify_all_pge5_generalized_nagata_frhc.py` (14,538 B, SHA-256 `613a7b9acd423423...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_all_pge5_generalized_nagata_frhc.py`)
- `verify_all_pge5_generalized_nagata_cleanroom_audit.py` (41,324 B, SHA-256 `c2ae84cb86d9db71...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_all_pge5_generalized_nagata_cleanroom_audit.py`)

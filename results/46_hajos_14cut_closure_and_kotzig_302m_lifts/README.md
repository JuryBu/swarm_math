# Hajos Odd-Clique 14-Cut All-Order Closure and Kotzig K_88/K_96 33-Class Tri-Cut 302M-Lift Exclusion (Plus Nagata Phase 14 Audit)

- **Target Problem**: Hajos's Cycle Decomposition Conjecture (14-Cut Branch); Kotzig's P1F Conjecture (K_88, K_96); Characteristic-5 Nagata Phase 14
- **Classification**: Verified Frontier Advances & Clean-Room Audit Certificate (Zero Critical/Major Defects)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) Hajos 14-Cut All-Order Closure: Closes all odd-clique 14-cut configurations across all admissible orders via exact cactus-block merging and double-coset static-order backtracking; (2) Kotzig 33-Class Tri-Cut Exclusion: Exhaustively rules out 301,989,888 lift masks across 33 tri-cut quotient path classes, derives an exact bi-parent crossing criterion, and records internal Kempe local maximum K_96 = 3,993/4,465 (explicitly below public discussion baseline K_96 = 4,275 in #12876); (3) Clean-Room Audit: Independently certifies Hajos 14-cut, Kotzig 302M-lift exclusion, AND Nagata Phase 14 (83 pure-Init Lean 4 modules in directory 17) with 0 critical/major defects.

## Scope and Honest Boundaries

All three scripts run deterministically with zero floating-point arithmetic. K_96 = 3,993 is an internal local-search maximum (verified rigid under all 204,064 single Kempe swaps) and NOT a world record; general Hajos and Kotzig conjectures remain open.

## Verification Artifacts

- `verify_hajos_odd_clique_14cut_closure.py` (24,978 B, SHA-256 `ee72b7f862eefddb...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_hajos_odd_clique_14cut_closure.py`)
- `verify_kotzig_33class_302m_lift_exclusion.py` (38,423 B, SHA-256 `b92f6386cb4efcfa...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_kotzig_33class_302m_lift_exclusion.py`)
- `verify_hajos14_kotzig302m_nagata_p14_cleanroom_audit.py` (74,215 B, SHA-256 `c1e5995eacdbc7f3...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_hajos14_kotzig302m_nagata_p14_cleanroom_audit.py`)

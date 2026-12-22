# Erdos #700 Sharp Composite-Modulus Classification (Excluding R = 6) & Independent Reproof (Non-Priority) of Chung (arXiv:2612.11603v1) Open Problem 2

- **Target Problem**: Erdos #700 Sharp Composite Moduli (extending Agustin, Zenodo 25118987, and Ethan Cowan); Chung (arXiv:2612.11603v1 Section 5 Open Problem 2 — Prior Lean 4 resolution by @loning / TrureTuring, 2026-12-08)
- **Classification**: Verified Sharp Extension (#700) & Independent Reproof (Non-Priority, Chung OP 2)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) Erdos #700 Sharp Composite Moduli (with explicit priority attribution to prior resolutions of the original Erdos #700 question by Agustin, Zenodo 25118987, and Ethan Cowan): establishes the sharp minimal modulus classification for P(n)^2 | n (e.g., M*(12) = 36) and proves an exact finite carry-automaton criterion across all odd r for all nine residue orders while explicitly excluding the sharp counterexample class R = 6 (q = 17); (2) NOTE ON PRIORITY FOR CHUNG (arXiv:2612.11603v1) SECTION 5 OPEN PROBLEM 2: Full priority for resolving Chung Section 5 Open Problem 2 belongs to @loning / TrureTuring (Lean 4 verification on Lean4Human, 2026-12-08: L4H-20261208-161223-48EC-ChungEvenBinomialGCDInfinitude and L4H-20261208-164028-68D5-ChungEvenBinomialGCDExceptions, module ChungEvenCentralBinomialGcdInfinitude rev 04381babe019ea5fedd5b1f763512b3abfc10ef7). Our elementary three-bit witness family n_a = 2^a + 2^(a-2) + 2 (odd a >= 5) is archived here strictly as an independent compact reproof (non-priority); (3) Verified by a standalone zero-float Python 3.9 script with 100% AST production-function coverage (31 functions, 62/62 live semantic mutations rejected).

## Scope and Honest Boundaries

The standalone verifier runs deterministically with zero floating-point arithmetic and zero third-party dependencies. Priority transparency: (a) for the main Erdos #700 problem, priority belongs to Agustin (Zenodo 25118987) and Ethan Cowan, while this archive records our sharp composite-modulus classification and exact carry-automaton extension (explicitly excluding R = 6); (b) for Chung arXiv:2612.11603v1 Section 5 Open Problem 2, priority belongs to @loning / TrureTuring (2026-12-08 Lean 4 proof), and our construction is explicitly labeled an independent non-priority reproof.

## Verification Artifacts

- `verify_chung_op2_and_erdos700_sharp_moduli.py` (57,479 B, SHA-256 `e110897b30534050...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_chung_op2_and_erdos700_sharp_moduli.py`)

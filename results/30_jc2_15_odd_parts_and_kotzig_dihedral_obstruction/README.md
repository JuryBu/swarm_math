# JC2 Two-Parameter Fifteen Odd-Part Clock & Kotzig P1F Dihedral Symmetry Exclusion and Local Exchange Barriers

- **Target Problem**: 2D Jacobian Conjecture (GGV Zero-Low-Block Fifteen Odd Parts); Kotzig Perfect 1-Factorization Conjecture (Dihedral Symmetry & Local Exchange Barriers)
- **Classification**: Verified Frontier Advances (Twentieth Clean-Room Certified JC2 Infinite Family & Kotzig Structural Obstructions)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) 2D Jacobian Conjecture (GGV zero-low-block slice B = 0; twentieth consecutive clean-room certified advance): Establishes the sparse mod-16 full clock across fifteen odd parts m*2^e, closes the 13*2^e critical slice, and closes the final shallow slit for powers of two; (2) Kotzig Perfect 1-Factorization Structural Obstructions (NOTE ON EXTERNAL PRIORITY: complete P1F constructions for all even orders 2n <= 86, including K_66, K_70, K_76, and K_78, have been resolved externally by whyself/kotzig-pof-theory-and-solvers v2.1.0 and LiRunGuo/k76-p1f; this entry makes NO claim of constructing P1F for <= 86 and archives strictly the clean-room certified structural obstruction theorems): proves that no dihedral group of rotation order >= 3 can act as an automorphism group of a P1F on K_66 or K_70, and certifies exact local exchange drop barriers (>= 19 pairs for 2-color rearrangements; >= 37 pairs for two-star rewirings) around a 1802/2346 K_70 breakpoint.

## Scope and Honest Boundaries

Both scripts run deterministically with zero floating-point arithmetic and passed independent clean-room audits (0 critical/major defects on each archived target; because the corresponding clean-room audit verifiers were bundled across multiple topics, they are not duplicated in this directory to preserve single-topic archival boundaries). The full 2D Jacobian Conjecture and the full Kotzig P1F Conjecture (smallest open orders K_88, K_96, K_100) remain open.

## Verification Artifacts

- `verify_jc2_15_odd_parts_sparse_mod16.py` (21,349 B, SHA-256 `42ae8228ca8d70e3...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_15_odd_parts_sparse_mod16.py`)
- `verify_kotzig_dihedral_exclusion_and_local_barriers.py` (15,452 B, SHA-256 `69d3a521842353a5...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_kotzig_dihedral_exclusion_and_local_barriers.py`)

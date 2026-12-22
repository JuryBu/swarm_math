# All-Power Additivity of Matroid Base Polytope Extension Complexity & xc(Delta(2,6)^2) = 24

- **Target Problem**: Minhao Liu (arXiv:2611.33631v2) Section 7.3 Question 3 Part B
- **Classification**: Open Problem (All-Power Family Solved + Exact Record xc(Delta(2,6)^2) = 24)
- **Formal Verification**: Lean 4.34.1 pure Init (26 modules, 569 decls, 418 theorems, 0 custom axioms)
- **Initial Timestamp**: 2026-12-22

## Summary

Unconditionally proves xc(Delta(2,5) x Q) = 9 + xc(Q) for any polytope Q with beta(Q) >= 2/5, yielding xc(Delta(2,5)^t) = 9t for all integers t >= 1 and cross-matroid additivity with F_7, F_7^-, V_8, M(K_4), and Delta(2,4), plus exact xc(M(K_4)^t) = 12t. Further establishes exact xc(Delta(2,6)^2) = rc(Delta(2,6)^2) = 24, general lower bounds max((t+1)n, tn+12) for all n >= 6, t >= 2, and tightened intervals F_7, V_8 in [17,21], F_7^- in [16,20].

## Scope and Honest Boundaries

All-power additivity for Delta(2,5)^t and M(K_4)^t is formalized in the pure-Init Lean 4 core; xc(Delta(2,6)^2) = 24 is certified by an independent zero-float Python verifier. Exact values for Delta(2,6)^t (t >= 3) and non-uniform matroids F_7, F_7^-, V_8 remain open.

## Verification Artifacts

- `MatroidBaseAdditivityCore_R2_Lean4.tar.gz` (44,073 B, SHA-256 `f0a5780dc4bf6b31...`) — Pure-Init Lean 4.34.1 verification core (`tar -xzf MatroidBaseAdditivityCore_R2_Lean4.tar.gz` then `python tools/Accept.py`)
- `verify_matroid_delta26_sq_24.py` (219,321 B, SHA-256 `2c2dd3bcd5dce2a6...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_matroid_delta26_sq_24.py`)

# Unconditional Disproof of Fixed-Characteristic PORC for q-Deformed Graphic Arrangements via Elliptic Curve Coding

- **Target Problem**: Tongyu Nian (arXiv:2612.27943v1) Section 8 Questions (1)-(2)
- **Classification**: Open Problem (Complete Disproof of Q8(2) & Structure Theorems for Q8(1))
- **Formal Verification**: Lean 4.34.1 pure Init (24 modules, 423 decls, 291 theorems, 0 custom axioms)
- **Initial Timestamp**: 2026-12-22

## Summary

Unconditionally refutes the fixed-characteristic PORC conjecture (Question 8(2)) by encoding the smooth elliptic curve E: Y^2 Z = X^3 - X Z^2 over char 5 into a 26-point projective configuration and realizing it as a single K_4-free simple graph G_E whose counting function is |PGL_3(F_q)|(#E(F_q) - 1), excluding PORC behavior modulo any m >= 1 via Z[i]-valuation and Vandermonde elimination. Also establishes clique-gluing and iterated-suspension theorems for Q8(1).

## Scope and Honest Boundaries

The 26-point projective configuration, graph-coding arithmetic, and Z[i]/Vandermonde non-PORC exclusion kernel are formalized in pure-Init Lean 4.34.1.

## Verification Artifacts

- `EllipticNonPORCCore_Lean4.tar.gz` (30,076 B, SHA-256 `e3957b25ed0a890c...`) — Pure-Init Lean 4.34.1 verification core (`tar -xzf EllipticNonPORCCore_Lean4.tar.gz` then `python tools/Accept.py`)

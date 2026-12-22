# Kalai (1974) / Soberón Cascade Conjecture: Full (d, r=2, k=1) and All-(d, r, k=0) Families

- **Target Problem**: Kalai (1974); Soberón (arXiv:2605.21305v2) Conjecture 2
- **Classification**: Classic Open Problem (Two Complete Infinite Families Solved)
- **Formal Verification**: Two Lean 4.34.1 pure Init cores (597 + 611 decls, 353 + 445 theorems, 0 custom axioms)
- **Initial Timestamp**: 2026-12-22

## Summary

Gives elementary unconditional proofs of two complete infinite families of Kalai's 1974 cascade conjecture (Soberón, arXiv:2605.21305v2, Conjecture 2): (1) all dimensions d >= 1 at r = 2, k = 1; and (2) all dimensions d >= 1 and all partition orders r >= 2 (including non-prime-power r) at k = 0.

## Scope and Honest Boundaries

Both pure-Init Lean 4 cores formalize the combinatorial/polytopal induction kernels. General higher-dimensional (r >= 3, k >= 1) cases remain open.

## Verification Artifacts

- `KalaiSoberonPolytopeCore_Lean4.tar.gz` (35,973 B, SHA-256 `2be5c62e587e5bd3...`) — Pure-Init Lean 4.34.1 verification core (`tar -xzf KalaiSoberonPolytopeCore_Lean4.tar.gz` then `python tools/Accept.py`)
- `KalaiAllDRZeroDimCore_Lean4.tar.gz` (48,182 B, SHA-256 `acbdd2362b857575...`) — Pure-Init Lean 4.34.1 verification core (`tar -xzf KalaiAllDRZeroDimCore_Lean4.tar.gz` then `python tools/Accept.py`)

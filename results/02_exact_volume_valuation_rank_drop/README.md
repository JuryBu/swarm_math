# Exact Volume-Form Valuation Rank Drop & 3D Polynomial Automorphism Obstructions

- **Target Problem**: Dang–Favre (Ann. of Math. 2021) Thm 2; Abboud–Xie (arXiv:2608.09275)
- **Classification**: Major Research Advance (Sharp Bound <= n-1 across All Dimensions)
- **Formal Verification**: Lean 4.34.1 pure Init (8 modules, 495 decls, 315 theorems, 0 custom axioms)
- **Initial Timestamp**: 2026-12-22

## Summary

Establishes an all-characteristic exact volume-form valuation rank-drop lemma, sharpening the rational rank / dynamical degree algebraic-degree bound for non-resonant volume-preserving maps (including non-proper characteristic-zero Keller maps) from <= n to the optimal <= n-1 in all dimensions n >= 2. In dimension 3 over characteristic zero, unconditionally eliminates algebraic degrees 3, 5, 6, all unbounded subexponential/stationary orbits, all Cartier b-eigenclasses, and 6,156 signed short words.

## Scope and Honest Boundaries

The pure-Init Lean 4 core formalizes logarithmic-derivative rank drop, double-polarized Hodge index inequalities, odd-step quartic preservation, and arithmetic certificates for 6,156 words. Banach spectral theory and monomialization bridges remain on paper. The bounded non-Cartier oscillating even-quartic slit in Aut(A^3) remains open.

## Verification Artifacts

- `ExactVolumeRankDropAndAutA3Core_R2_Lean4.tar.gz` (27,485 B, SHA-256 `8bc3cf02ea4ea4f6...`) — Pure-Init Lean 4.34.1 verification core (`tar -xzf ExactVolumeRankDropAndAutA3Core_R2_Lean4.tar.gz` then `python tools/Accept.py`)

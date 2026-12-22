# Support-Disjointness Graph Perfection and Odd-Girth Theory for Probability Polytopes

- **Target Problem**: Original Cross-Domain Structural Theory (Polytopes / Zero-Sum Games / Gray Codes)
- **Classification**: Original Structural Theory
- **Formal Verification**: Lean 4.34.1 pure Init (1,823 decls, 1,315 theorems, 628 zero-axiom, 0 custom axioms)
- **Initial Timestamp**: 2026-12-22

## Summary

Establishes a unified structural theory of support-disjointness graphs on probability polytopes: universal perfection in dimensions <= 3 (with direct consequences for zero-sum games and linear programs), sharp 4D zero-sum C_5 obstruction, equational slices in 4D/5D, and logarithmic odd-girth bounds via reflected Gray codes.

## Scope and Honest Boundaries

The Lean 4 core formalizes the baseline perfection, 4D C_5 witness, and reflected Gray-code theorems; extended companion slices remain on paper.

## Verification Artifacts

- `PolytopeOddGirthCore_Lean4.tar.gz` (81,727 B, SHA-256 `5137d5bb2f08925c...`) — Pure-Init Lean 4.34.1 verification core (`tar -xzf PolytopeOddGirthCore_Lean4.tar.gz` then `python tools/Accept.py`)

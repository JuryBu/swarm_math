# Central Slice Closed-Band Baues Isomorphism & Odd-Dimensional Phase Transition

- **Target Problem**: Postnikov (ICM 2018) Problem 10.3; Olarte–Santos (Selecta Math. 2022)
- **Classification**: Open Problem (Infinite Family Solved & Prior Main Theorem Corrected)
- **Formal Verification**: Lean 4.34.1 pure Init (12 modules, 390 decls, 246 theorems, 0 custom axioms)
- **Initial Timestamp**: 2026-12-22

## Summary

Unconditionally proves the full Baues poset isomorphism in the closed band n - d <= k <= d for arbitrary uniform affine configurations (including non-convex, non-cyclic, and coarse/non-regular subdivisions) via a 15-line private (d-1)-ridge cubical-chain proof, settling all three questions of Postnikov ICM 2018 Problem 10.3 in the closed band. Establishes an exact iff classification of non-liftable / non-separable subdivisions in all odd dimensions d >= 3, n >= d+3, 2 <= k <= n-2 (refuting and correcting Olarte–Santos, Selecta Math. 2022, Thm 1.2 / Cor 5.4 / Lem 5.2).

## Scope and Honest Boundaries

The pure-Init Lean 4 core formalizes the cubical chain complex, hidden-cycle vanishing, closed-band private ridge lemma, outer-band Reach classification, and explicit bar-complex certificates. The PL-topological bridge from Euclidean polytope projections to the cubical model is carried by the independently audited mathematical proof; general outer-band Baues homotopy and general even-dimensional Question 5.5 remain open.

## Verification Artifacts

- `CentralSliceClosedBandCore_Lean4.tar.gz` (21,579 B, SHA-256 `4faab2835db80b11...`) — Pure-Init Lean 4.34.1 verification core (`tar -xzf CentralSliceClosedBandCore_Lean4.tar.gz` then `python tools/Accept.py`)

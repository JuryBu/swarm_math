# Graphic Monomial q-Deformation Relative Syzygies: Stabilization Bounds, Wheels, and Non-Hereditary Counterexample

- **Target Problem**: Tongyu Nian (arXiv:2612.28574v1) Section 7 (2)-(3)
- **Classification**: Open Problem (Solved with Explicit Counterexample & Exact Wheel/Cone Spectra)
- **Formal Verification**: Lean 4.34.1 pure Init (24 modules, 307 decls, 182 theorems, 0 custom axioms)
- **Initial Timestamp**: 2026-12-22

## Summary

Proves an input-independent Tor_1 cokernel formula, vertex-cut first-order stabilization bound b(G) <= n-1, signed matching-rank characterization, clique-gluing additivity, and exact q-deformation spectra for all wheels W_m (m >= 4) and iterated suspensions K_a * C_m. Refutes induced-hereditariness at q = 2, 3 via an explicit 7-vertex counterexample (mask 1072030) and demonstrates an F_2 -> F_4 normalized defect phase transition (mask 65468).

## Scope and Honest Boundaries

Stabilization threshold and finite combinatorial witnesses are verified in the pure-Init Lean 4 core; commutative-algebraic Tor_1 bridge is verified on paper.

## Verification Artifacts

- `GraphicMonomialQDefCore_Lean4.tar.gz` (23,758 B, SHA-256 `8fe79d789cb086bd...`) — Pure-Init Lean 4.34.1 verification core (`tar -xzf GraphicMonomialQDefCore_Lean4.tar.gz` then `python tools/Accept.py`)

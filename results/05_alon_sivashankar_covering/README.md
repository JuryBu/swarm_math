# Alon–Sivashankar Top-Residue Infinite Family for All Alphabets b >= 3

- **Target Problem**: Alon–Sivashankar (arXiv:2606.25055v1) Section 5
- **Classification**: Open Problem (Complete Infinite Family Solved)
- **Formal Verification**: Lean 4.34.1 pure Init (560 decls, 474 theorems, 0 custom axioms)
- **Initial Timestamp**: 2026-12-22

## Summary

Unconditionally proves m_b(k) = N_b(k) for all alphabet sizes b >= 3 and all top-residue parameters k = b*q + b - 1, resolving the infinite top-residue family posed in Section 5 of Alon–Sivashankar (arXiv:2606.25055v1).

## Scope and Honest Boundaries

Covers the full top-residue infinite family k = b*q + b - 1 (b >= 3); general non-top residues remain open.

## Verification Artifacts

- `AlonSivashankarTopResidueCore_Lean4.tar.gz` (59,401 B, SHA-256 `be4d4ad19f6bf5d2...`) — Pure-Init Lean 4.34.1 verification core (`tar -xzf AlonSivashankarTopResidueCore_Lean4.tar.gz` then `python tools/Accept.py`)

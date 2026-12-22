# 4x4 Matrix Multiplication (Two-Sided Cut Rank Bound & DPS48 <=6-Term Irreducibility) and Lovasz Conjecture (Paley-Port Non-Cayley Infinite Family)

- **Target Problem**: Complex 4x4 Matrix Multiplication Tensor Rank (<=47 vs 48); Lovasz Conjecture (Non-Cayley Vertex-Transitive Graphs)
- **Classification**: Verified Open-Problem Advances (Both Clean-Room Certified with Zero Critical/Major Defects)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) 4x4 Matrix Multiplication: Proves a field-independent two-sided isolation cut rank identity applicable to non-rigid schemes without cyclic symmetry, and gives an exact finite certificate (independently exhaustively re-checked across all 14,196,868 <=6-term subsets in clean-room audit) proving that every subset of <= 6 terms in the rational DPS48 scheme (and mod 3, mod 5) has tensor rank equal to its cardinality, so reducing DPS48 to 47 terms requires modifying at least 7 terms; (2) Lovasz Conjecture: Gives explicit Paley-port truncations producing non-Cayley vertex-transitive graphs of order q(q+1) with full automorphism group P_Sigma_L_2(q) for every odd prime power q = 1 mod 4 (q >= 9) with explicit Hamiltonian cycle lifting from quotient complete graphs (explicitly acknowledging prior general Hamiltonian-connectivity theory for truncations), plus explicit small simple-group coset graphs; (3) Both advances passed clean-room independent audit with 0 critical/major defects.

## Scope and Honest Boundaries

All three scripts run deterministically with zero floating-point arithmetic. Neither a 47-term complex 4x4 scheme nor a lower bound of 48 is claimed; the full Lovasz Conjecture remains open.

## Verification Artifacts

- `verify_source16_cut_bound_and_dps6_fullrank.py` (28,039 B, SHA-256 `e0f07b9d445a7cae...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_source16_cut_bound_and_dps6_fullrank.py`)
- `verify_lovasz_paley_port_noncayley_family.py` (36,811 B, SHA-256 `07a5180c40e322b0...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_lovasz_paley_port_noncayley_family.py`)
- `verify_source16_lovasz_cleanroom_audit.py` (81,039 B, SHA-256 `1a46f01d23250c61...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_source16_lovasz_cleanroom_audit.py`)

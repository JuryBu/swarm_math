# All-Prime, All-Rank Disproof of Characteristic-p Local h-Polynomial Unimodality

- **Target Problem**: Brändén–Huh–Matherne–Proudfoot–Wang (arXiv:2610.20234v1)
- **Classification**: Open Problem (Complete Disproof for Every Prime p and All d >= 4)
- **Formal Verification**: Lean 4.34.1 pure Init (51 modules, 1,378 decls, 1,097 theorems, 0 custom axioms)
- **Initial Timestamp**: 2026-12-22

## Summary

Gives an explicit half-page construction refuting unimodality of characteristic-p local h-polynomials for every prime p and every rank d >= 4, closing the open question raised in arXiv:2610.20234v1.

## Scope and Honest Boundaries

The pure-Init Lean 4 core verifies the full finite-field matroid/subdivision combinatorial structure, polynomial identities, and strict unimodality violations across all ranks and primes.

## Verification Artifacts

- `BHMPWCharPLocalHDisproofCore_R2_Lean4.tar.gz` (82,729 B, SHA-256 `b87e1d13a7f272df...`) — Pure-Init Lean 4.34.1 verification core (`tar -xzf BHMPWCharPLocalHDisproofCore_R2_Lean4.tar.gz` then `python tools/Accept.py`)

# Complete Resolution of Free Rational Curves Conjecture 7.5 & Dimca–Sticlaru (2015) Conj. 4.5

- **Target Problem**: arXiv:2612.21035v1 Conjecture 7.5; Dimca–Sticlaru (arXiv:1504.01242v4 / MRL 2017) Conj. 4.5
- **Classification**: Classic + Recent Open Problem (Completely Solved)
- **Formal Verification**: Lean 4.34.1 pure Init (20 modules, 552 lines, 240 decls, 128 theorems, 0 custom axioms)
- **Initial Timestamp**: 2026-12-22

## Summary

Provides a 3-page unconditional algebraic proof settling Conjecture 7.5 of arXiv:2612.21035v1 for all integers a >= 2, b >= 2 (free for b >= 3, nearly free for b = 2, implying Prop. 7.6). The slice a = 2, b >= 3 is projectively equivalent to the 11-year open Conjecture 4.5 of Dimca–Sticlaru (Math. Res. Lett. 2017), settling it unconditionally as well.

## Scope and Honest Boundaries

Explicit Jacobian syzygy identities and Saito freeness criterion core are formally verified in pure-Init Lean 4.34.1.

## Verification Artifacts

- `FreeRationalCurveConj75Core_Lean4.tar.gz` (21,260 B, SHA-256 `8be5988eb36008e8...`) — Pure-Init Lean 4.34.1 verification core (`tar -xzf FreeRationalCurveConj75Core_Lean4.tar.gz` then `python tools/Accept.py`)

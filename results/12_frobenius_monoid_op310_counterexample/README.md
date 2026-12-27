# 19-Element Non-Commutative Frobenius Monoid Counterexample to Open Problem 3.10

- **Target Problem**: M. H. Shahzamanian (M. Hossein Shahzamanian C., arXiv:2612.27017v1) Open Problem 3.10
- **Classification**: Open Problem (Complete Disproof via Minimal 19-Element Counterexample)
- **Formal Verification**: Lean 4.34.1 pure Init (24 modules, 304 decls, 213 theorems, 0 custom axioms)
- **Initial Timestamp**: 2026-12-22

## Summary

Constructs an explicit 19-element non-commutative Frobenius monoid M = H* u H*t u {z} with abelian unit group C_2 x C_2, 18x18 rational Gram matrix of determinant 4096, and equal 4-dimensional left/right socles, demonstrating that the induced stabilizer ideal I_chi fails to be a two-sided ideal (for both left and dual right conventions), settling Open Problem 3.10.

## Scope and Honest Boundaries

Multiplication table, associativity (all 6,859 triples), exact Gram inverse B*W = 4I, 324/324 Nakayama pairing, socle equality, and non-two-sidedness are verified in pure-Init Lean 4. General field lifting and submonoid minimality checks are verified by zero-float Python scripts.

## Verification Artifacts

- `FrobeniusMonoidOP310Core_Lean4.tar.gz` (25,484 B, SHA-256 `622eb11da14439b3...`) — Pure-Init Lean 4.34.1 verification core (`tar -xzf FrobeniusMonoidOP310Core_Lean4.tar.gz` then `python tools/Accept.py`)

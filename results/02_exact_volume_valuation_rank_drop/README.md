# Exact Volume-Form Valuation Rank Drop and 3D Polynomial Automorphism Obstructions

- **Target Problem**: Nguyen-Bac Dang and Charles Favre (Ann. of Math. 2021, Theorem 2); Marc Abboud and Junyi Xie (arXiv:2608.09275v1)
- **Classification**: Research Advance (Algebraic Core Verified in Lean 4; Analytic/Birational Bridges on Paper)
- **Formal Verification**: Lean 4.34.1 pure Init (6 math + 2 probe/tool .lean files; 163 math source declarations and 92 source theorems/lemmas; 495 kernel-owned constants in owner.txt; 0 custom axioms)
- **Initial Timestamp**: 2026-12-22 (2026-12-22T00:58:50Z, commit 0e6ccb255ca05c31ee0a4f92f3e13d2bd5b489a5)

## Summary

Establishes an all-characteristic exact volume-form logarithmic-derivative rank-drop kernel aimed at sharpening the rational-rank / algebraic-degree bound for non-resonant volume-preserving maps (including non-proper characteristic-zero Keller maps) from <= n to <= n - 1 for n >= 2, together with 3D polynomial automorphism obstructions in characteristic zero addressing algebraic degrees 3, 5, 6, Cartier b-eigenclasses, and 6,156 signed short words (4,722 strict).

## Scope and Honest Boundaries

The pure-Init Lean 4 core formalizes finite Laurent-series divergence and exactness obstructions, truncated Hahn/Laurent logarithmic-derivative Jacobian residues, double-polarized Hodge-Cauchy inequalities, Schur determinant elimination over `Rat`, odd-step quartic recurrences, and arithmetic certificates for 6,156 signed words. Banach spectral theory, resolution/monomialization bridges, and the reduction of general `Aut(A^3)` dynamics to the formalized algebraic kernels remain paper arguments; the bounded non-Cartier oscillating even-quartic regime in `Aut(A^3)` remains open.

## Verification Artifacts

- `ExactVolumeRankDropAndAutA3Core_R2_Lean4.tar.gz` (27,485 B, SHA-256 `8bc3cf02ea4ea4f64fecd51979dae4037128de8137d247385f740190152bab01`) -- Pure-Init Lean 4.34.1 verification core (`tar -xzf ExactVolumeRankDropAndAutA3Core_R2_Lean4.tar.gz`, then the bundled Python verification script inside the archive, or `python3 tools/Accept.py` with Lean 4.34.1 on PATH).

## References

- N.-B. Dang and C. Favre, "Spectral interpretations of dynamical degrees and applications," *Ann. of Math.* (2) 194 (2021), no. 1, 299-359. DOI: `10.4007/annals.2021.194.1.5` (arXiv:2006.10262).
- M. Abboud and J. Xie, "Dynamical degrees of twisted rational maps," preprint (2026), arXiv:2608.09275v1 (`10.48550/arXiv.2608.09275`).
- H. Bass, E. H. Connell, and D. Wright, "The Jacobian conjecture: Reduction of degree and formal expansion of the inverse," *Bull. Amer. Math. Soc. (N.S.)* 7 (1982), no. 2, 287-330. DOI: `10.1090/s0273-0979-1982-15032-7`.

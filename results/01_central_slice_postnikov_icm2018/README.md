# Central Slice Closed-Band Cubical Core and Odd-Dimensional Phase Transition

- **Target Problem**: Alexander Postnikov (ICM 2018, Problem 10.3); Jorge Alberto Olarte and Francisco Santos (Selecta Math. 2022, Theorem 1.2, Lemma 5.2, Corollary 5.4, Question 5.5)
- **Classification**: Open Problem Core (Abstract Cubical Closed-Band Model Verified; Odd-Dimensional Overlap Witness Identified)
- **Formal Verification**: Lean 4.34.1 pure Init (10 math + 2 probe/tool .lean files; 162 source declarations and 113 source theorems/lemmas; 390 kernel-owned constants in owner.txt; 0 custom axioms)
- **Initial Timestamp**: 2026-12-22 (2026-12-22T00:58:50Z, commit 0e6ccb255ca05c31ee0a4f92f3e13d2bd5b489a5)

## Summary

Establishes an unconditional private (d-1)-ridge cubical-chain model for the closed band n - d <= k <= d and identifies the exact arithmetic overlap with Olarte and Santos (Selecta Math. 2022, Lemma 5.2 / Corollary 5.4), where [2, d - 2] meets the closed band [n - d, d] for odd d >= 5 and n = d + 3 (minimally d = 5, n = 8, k = 3), together with exhaustive finite oriented-wall certificates on small parameters.

## Scope and Honest Boundaries

As documented in the archive's internal README, the pure-Init Lean 4 core formalizes abstract Boolean-cube face strings (`List Mark`), `\partial^2 = 0`, universal private ridges, coefficient recovery, executable level labels, integer polynomial interpolation, and finite height/wall certificates. Not established in Lean 4: geometric Baues poset isomorphism for all coarse/non-regular Euclidean polytope subdivisions, arbitrary-real projection realization of the wall table, or geometric realization of the general odd-dimensional flip/insertion family. General outer-band Baues homotopy and even-dimensional Question 5.5 remain open.

## Verification Artifacts

- `CentralSliceClosedBandCore_Lean4.tar.gz` (21,579 B, SHA-256 `4faab2835db80b111dfae5a4e762200e144aad6eaf66fd668d3217c93fc52ad6`) -- Pure-Init Lean 4.34.1 verification core (`tar -xzf CentralSliceClosedBandCore_Lean4.tar.gz`, then the bundled Python verification script inside the archive, or `python3 tools/Accept.py` with Lean 4.34.1 on PATH).

## References

- A. Postnikov, "Positive Grassmannian and polyhedral subdivisions," in *Proceedings of the International Congress of Mathematicians (ICM 2018)*, World Scientific (2019), pp. 3181-3211. DOI: `10.1142/9789813272880_0177` (arXiv:1806.05307v1).
- J. A. Olarte and F. Santos, "Hypersimplicial subdivisions," *Selecta Math. (N.S.)* 28 (2022), no. 1, Art. 4. DOI: `10.1007/s00029-021-00722-6` (arXiv:1906.05764v1).
- L. J. Billera, M. M. Kapranov, and B. Sturmfels, "Cellular strings on polytopes," *Proc. Amer. Math. Soc.* 122 (1994), no. 2, 549-555. DOI: `10.2307/2161048`.
- L. J. Billera and B. Sturmfels, "Iterated fiber polytopes," *Mathematika* 41 (1994), no. 2, 348-363. DOI: `10.1112/s0025579300007440`.
- J. Rambau and G. M. Ziegler, "Projections of polytopes and the generalized Baues conjecture," *Discrete Comput. Geom.* 16 (1996), no. 3, 215-237. DOI: `10.1007/bf02711510`.

# Support-Disjointness Graph Perfection and Logarithmic Odd-Girth Flow Polytopes

- **Target Problem**: Cross-Domain Structural Theory of Probability-Polytope Support-Disjointness Graphs (Polytopes / Zero-Sum Games / Reflected Gray-Code Flow Networks)
- **Classification**: Structural Theory with Net-New Logarithmic Flow Construction and Lean 4 Core (Partial Overlap on Low-Dimensional / Gale Components)
- **Formal Verification**: Lean 4.34.1 pure Init (66 math + 2 probe/tool .lean files; 953 math source declarations and 784 source theorems/lemmas; 1,823 kernel-owned constants in owner.txt; 0 custom axioms; per-declaration zero-axiom count requires Lean 4.34.1 replay)
- **Initial Timestamp**: 2026-12-22 (2026-12-22T00:58:50Z, commit 0e6ccb255ca05c31ee0a4f92f3e13d2bd5b489a5)

## Summary

Studies the support-disjointness graph on feasible points of a probability polytope `{x >= 0 : sum x_i = 1, A x = b}`: proves odd-hole and odd-antihole exclusion (hence graph perfection via the Strong Perfect Graph Theorem) in dimension <= 3, constructs explicit 4D `C_5` and `C_7` moment-polytope obstructions, verifies 4D low-mark `C_9` Gale-diagram exclusions, and constructs layered binary carry/borrow Gray-code flow polytopes realizing induced odd holes `C_m` in dimension `O(log m)` (e.g., `m = 101` in dimension `34`).

## Prior Art, Classical Foundations, and Honest Boundaries

- **Classical foundations and pre-commit overlap**: (a) The 5x5 regular-pentagon slack-matrix calculation in the bundled Python verifier inside the archive (`rank = 3`, `rectangle_number = 5`, `nonnegative_rank = 5`) reproduces M. Yannakakis's 1991 pentagon slack-matrix theorem (`10.1016/0022-0000(91)90024-y`), while perfection invokes L. Lovasz (1972) and M. Chudnovsky, N. Robertson, P. Seymour, and R. Thomas (2006). (b) An earlier unrefereed GitHub manuscript `ship-ship-1/icm-1994-geom-242` (commit `c9bb5d535d0d`, 2026-12-15T05:40:32Z, -587,898 s, Sections 3-6) already gave paper/Python proofs of `dim <= 3` odd-hole exclusion on `G_x`, the 4D `C_5` two-term positive slack determinant, the 4D `C_7` rank-5 window obstruction, and the 4D `K <= 7` `C_9` Gale exclusion. The `O(log m)` binary carry/borrow Gray-code flow-polytope family, odd-antihole `dim <= 3` completion, and Lean 4.34.1 formalization are net-new.
- **Lean 4 formalization boundaries**: In `PolytopeOddGirthCore/Boundary.lean`, `lowDimOddHole` and `lowDimOddAntihole` deduce contradiction from explicitly supplied geometric rank and Euler planar-incidence records (`smallRank`, `counts`) rather than deriving 3-polytope planarity from raw rational arrays inside Lean. Extended 4D/5D equational companion slices remain on paper.

## Verification Artifacts

- `PolytopeOddGirthCore_Lean4.tar.gz` (81,727 B, SHA-256 `5137d5bb2f08925c24f1c974e51e0c49b8715af5249fbd8a7a834d107351606d`) -- Pure-Init Lean 4.34.1 verification core (`tar -xzf PolytopeOddGirthCore_Lean4.tar.gz`, then the bundled Python verification script inside the archive).

## References

- M. Chudnovsky, N. Robertson, P. Seymour, and R. Thomas, "The strong perfect graph theorem," *Ann. of Math.* (2) 164 (2006), no. 1, 51-229. DOI: `10.4007/annals.2006.164.51`.
- L. Lovasz, "A characterization of perfect graphs," *J. Combin. Theory Ser. B* 13 (1972), no. 2, 95-98. DOI: `10.1016/0095-8956(72)90045-7`.
- M. Yannakakis, "Expressing combinatorial optimization problems by linear programs," *J. Comput. System Sci.* 43 (1991), no. 3, 441-466. DOI: `10.1016/0022-0000(91)90024-y`.
- G. M. Ziegler, *Lectures on Polytopes*, Graduate Texts in Mathematics 152, Springer-Verlag, New York (1995). DOI: `10.1007/978-1-4613-8431-1`.
- C. Savage, "A survey of combinatorial Gray codes," *SIAM Rev.* 39 (1997), no. 4, 605-629. DOI: `10.1137/S0036144595295272`.
- O. L. Mangasarian and H. Stone, "Two-person nonzero-sum games and quadratic programming," *J. Math. Anal. Appl.* 9 (1964), no. 3, 348-355. DOI: `10.1016/0022-247x(64)90021-6`.

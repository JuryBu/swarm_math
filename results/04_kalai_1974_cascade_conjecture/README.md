# Kalai (1974) / Soberon Cascade Conjecture: Discrete and Zero-Dimensional Cores for (d, r=2, k=1) and (d, r, k=0)

- **Target Problem**: Gil Kalai (1974); Pablo Soberon, *Tverberg cores and Kalai's cascade conjecture* (arXiv:2605.21305v2, Conjecture 2)
- **Classification**: Partial Overlap with Net-New r >= 3, k = 0 Family and Lean 4.34.1 Finite/Rational Cores
- **Formal Verification**: Two Lean 4.34.1 pure Init cores (`KalaiSoberonPolytopeCore`: 23 math + 2 probe/tool .lean files, 206 math source decls, 118 source theorems, 597 kernel constants in owner.txt; `KalaiAllDRZeroDimCore`: 21 math + 2 probe/tool .lean files, 291 math source decls, 188 source theorems, 611 kernel constants in owner.txt; 0 custom axioms)
- **Initial Timestamp**: 2026-12-22 (2026-12-22T00:58:50Z, commit 0e6ccb255ca05c31ee0a4f92f3e13d2bd5b489a5)

## Summary

Provides elementary proofs and pure-Init Lean 4.34.1 finite/rational cores for two infinite parameter families of Soberon's Conjecture 2 (arXiv:2605.21305v2): (1) `(d >= 1, r = 2, k = 1)` (`|S| = d + 4` points with `dim T_2(S) <= 1` yielding a Tverberg 3-partition); and (2) `(d >= 1, r >= 2, k = 0)` (`|S| = (r - 1)(d + 1) + 2` points with `dim T_r(S) <= 0` yielding a Tverberg `(r + 1)`-partition, including all non-prime-power `r >= 6`).

## Prior Art, Priority Disclosures, and Honest Boundaries

- **Prior literature and pre-commit overlaps**: (a) Dimensions `d <= 2` were solved in A. Kadari's 1990 M.Sc. thesis (Hebrew Univ. of Jerusalem). (b) The `(d >= 1, r = 2, k = 0)` sub-slice of Family (2) was already proved in Soberon (arXiv:2605.21305v2, Theorem 4 at `t = 1`, 2026-12-05T03:10:30Z). (c) On Family (1) (`n = d + 4`), an earlier unrefereed AI-assisted GitHub manuscript `ship-ship-1/icm-1994-geom-242` (commit `c9bb5d535d0d`, 2026-12-15T05:40:32Z, -587,898 s) independently gave a computation-free Borsuk-Ulam / 3D support-graph proof of `dim T_2(S) <= 1 => T_3(S) != empty` without Lean 4 formalization. Family (2) for `r >= 3, k = 0, d >= 3` (including non-prime-power `r`) is net-new.
- **Lean 4 formalization boundaries**: As stated in both internal READMEs, `KalaiSoberonPolytopeCore` (`shortestLength_three`) combines the rank and Euler branches on explicitly supplied discrete geometric data (with the continuous/topological reduction on paper), and `KalaiAllDRZeroDimCore` formalizes the rational affine/tangent-cone core and integer certificates rather than real Lebesgue covering dimension. General `(r >= 3, k >= 1, d >= 3)` cases remain open.

## Verification Artifacts

- `KalaiSoberonPolytopeCore_Lean4.tar.gz` (35,973 B, SHA-256 `2be5c62e587e5bd3b122f495053a042f413743a6b093652eaf20ac585d4a825a`) -- Pure-Init Lean 4.34.1 core (the bundled Python verification script inside the archive).
- `KalaiAllDRZeroDimCore_Lean4.tar.gz` (48,182 B, SHA-256 `acbdd2362b857575f699fb557e6596ecaef6e91e1eb53d76fa0e6534f13a4ce8`) -- Pure-Init Lean 4.34.1 core (the bundled Python verification script inside the archive).

## References

- P. Soberon, "Tverberg cores and Kalai's cascade conjecture," preprint (v1 2026-05-20; v2 2026-12-05), arXiv:2605.21305v2 (`10.48550/arXiv.2605.21305`).
- H. Tverberg, "A generalization of Radon's theorem," *J. London Math. Soc.* s1-41 (1966), no. 1, 123-128. DOI: `10.1112/jlms/s1-41.1.123`.
- J. Radon, "Mengen konvexer Korper, die einen gemeinsamen Punkt enthalten," *Math. Ann.* 83 (1921), 113-115. DOI: `10.1007/bf01464231`.
- J. R. Reay, "Several generalizations of Tverberg's theorem," *Israel J. Math.* 34 (1979), no. 3, 238-244. DOI: `10.1007/BF02760885`.
- G. Kalai, "Intersection patterns of convex sets," *Israel J. Math.* 48 (1984), 161-174. DOI: `10.1007/BF02761162`.
- G. Kalai, "Combinatorics with a geometric flavor," in *Visions in Mathematics (GAFA 2000)*, Birkhauser (2000), pp. 742-791. DOI: `10.1007/978-3-0346-0425-3_7`.
- I. Barany and P. Soberon, "Tverberg's theorem is 50 years old: A survey," *Bull. Amer. Math. Soc. (N.S.)* 55 (2018), no. 4, 459-492. DOI: `10.1090/bull/1634`.
- I. Barany and G. Kalai, "Helly-type problems," *Bull. Amer. Math. Soc. (N.S.)* 59 (2022), no. 4, 471-502. DOI: `10.1090/bull/1753`.
- P. Schnider, "Enclosing depth and other depth measures," *Combinatorica* 43 (2023), no. 5, 1007-1029. DOI: `10.1007/s00493-023-00045-4`.

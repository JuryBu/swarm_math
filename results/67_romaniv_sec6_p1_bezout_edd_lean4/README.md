# Oleh Romaniv (arXiv:2612.09557v1) Section 6 Problem (1) - Complete Two-Branch Zero-External-Axiom Pure-Init Lean 4.34.1 Resolution

## Target Open Problem
- **Source**: Oleh Romaniv, *Clear Rings, Unit-Regular Stable Range One, and Peirce-Schur Decompositions*, `arXiv:2612.09557v1`, Section 6, **Problem (1)** (companion same-paper resolution alongside Dir 61 for Section 6 Problem (4)).
- **Question**: Over non-commutative two-sided Bezout domains (specifically duo Bezout domains vs. distributive Bezout domains), is the elementary divisor domain (EDD) property equivalent to every full (nonsingular) $2 \times 2$ matrix being non-trivially clear?

## Related Prior & Concurrent Work
- **Prior Mathlib disproof of the distributive Bezout branch only**: `lean4human/L4H-20261214-001639-FA82-RomanivDistributiveBezoutElementaryDivisorCharacterization` (PR #2 merged `2026-12-14T22:52:57Z`, `776,064` seconds prior) formalized a characteristic-0 skew power-series counterexample over $\mathbb{Q}(X)$ with $\sigma(X) = X^{-1}$ for the distributive Bezout branch in `Mathlib` Lean 4.35.0.
- **Prior informal proof of both branches**: `the-omega-institute/trureturing#45744` (comment `2026-12-19T11:14:06Z`, `385,995` seconds prior; issue still open without a merged Lean PR) outlined informal module and valuation arguments for both branches.
- **Distinct net-new contributions of this directory**: (1) the first complete Lean 4 formalization of the positive two-sided duo Bezout $m \times n$ rectangular EDD equivalence (`Romaniv.theorem_1_1_duo_bezout_iff_edd`), (2) the first zero-`Mathlib` pure-`Init` Lean 4.34.1 formalization of both branches, and (3) a distinct characteristic-2 dyadic skew monomial nearly simple chain domain counterexample `Aff.V`.

## Complete Two-Branch Resolution Summary
We settle **both branches unconditionally** in a completely self-contained, zero-external-axiom pure-`Init` Lean 4.34.1 formalization (ZERO `Mathlib`, ZERO `sorry`, ZERO custom axioms, ZERO external existence postulates):

1. **Theorem 1.1 - Two-Sided Duo Bezout Domains (`YES`, ALL Rectangular Sizes `m x n`)**:
   - `Romaniv.theorem_1_1_duo_bezout_iff_edd`: Proves unconditionally for every `DuoBezoutDomain R` (containing ONLY standard ring/domain/two-sided-Bezout/duo axioms, with finite freeness of f.g. left/right submodules and IBN proved from first principles via division-ring rank elimination!) that:
     `EDD R <-> forall A : Mat R 2 2, Full A -> Nonsingular A -> NontriviallyClear A`.
   - Includes full two-sided Ore division ring construction, ordered non-commutative idempotent extraction, singular & nonsingular `2 x 2` diagonalization (`squareCanonical`), and complete `m x n` rectangular induction (`TwoRows -> RowPivot -> Rectangular`) preserving Kaplansky two-sided total divisibility across blocks (`joinCanon`).
2. **Theorem 1.2 - Two-Sided Distributive Bezout Domains (`NO` + Concrete Inhabited Non-Commutative Counterexample!)**:
   - `Romaniv.theorem_1_2_unconditional_counterexample`: Proves the completely unconditional existential
     `exists R, NonCommutative R /\ DistributiveBezout R /\ (forall A : Mat R 2 2, Full A -> NontriviallyClear A) /\ not  EDD R`
     by **explicitly constructing** the concrete non-commutative nearly simple chain domain `Aff.V` inside pure `Init` - formalizing the dyadic-exponent $\mathbb{F}_2$ finite-support skew monomial algebra (`T z = z^2 T != z T`), exact $\mathbb{F}_2$ lattice-box pigeonhole left/right Ore condition, Ore division ring of fractions, rational piecewise-linear valuation action `rationalCoefficientPL`, and exact uniqueness of the proper nonzero two-sided ideal $J$ (`Aff.concreteChain`, `Aff.concreteJ`).

## Independent Verification & Native Windows Reproducibility
- **Pure-Init Lean 4.34.1 Archive**: `RomanivSec6P1_Lean4.tar.gz` (61,031 B, SHA-256 `f3f1e6a0245ed134...`) - 38 Lean modules (`leanchecker OK; 38 modules`), 45 manifest-tracked files (`PRE/POST SHA256SUMS.txt 45/45 bad=0`), `OwnerScan forbidden=0 owned=1161`, `Root axiom reports: 25/25 allowed-only` (standard Lean core axioms only; ZERO custom axioms), `2/2` private-axiom canaries, external typed consumer OK + false-contract `rc=1`, **`69/69` targeted physical Lean mutations rejected at intended declarations**, and `8/8` Python `CheckError`-only finite mutants.
- **Native Windows Bare CP936 Verification** (`PYTHONUTF8=0`, no `PYTHONIOENCODING`, no `ELAN_TOOLCHAIN`, `LEAN_NUM_THREADS=1`, Python 3.11.6):
  - `python -B -S tools/Accept.py`: `rc=0`, `81.969s`, `stdout=359 B` (SHA-256 `ff1196f762adfbd4`), `stderr=0 B`, sentinel `ROMANIV_SEC6_P1_VERIFIED`.
  - `python -B -S -O tools/Accept.py`: `rc=0`, `67.609s`, `stdout=359 B` (SHA-256 `ff1196f762adfbd4`), `stderr=0 B`, **byte-for-byte identical**!
- **Standalone Zero-Float Python Verifier**: `verify_romaniv_sec6_p1.py` (7,114 B, SHA-256 `4ac4c9eec976bef8...`) - dual-mode `-B -S` / `-B -S -O` byte-identical (`204 B`, SHA-256 `ee79fad19da7f65b`, `stderr=0 B`, verifying archive integrity + 576 rational-function skew products + 396 two-sided grid cells + 9/9 `CheckError` mutants).

## Archived Files
- `RomanivSec6P1_Lean4.tar.gz` (61,031 B, SHA-256 `f3f1e6a0245ed134...`) - Extract with `tar -xzf RomanivSec6P1_Lean4.tar.gz` and run `python -B -S tools/Accept.py`.
- `verify_romaniv_sec6_p1.py` (7,114 B, SHA-256 `4ac4c9eec976bef8...`) - Run `python -B -S verify_romaniv_sec6_p1.py` in the directory containing the archive.

## References
- O. Romaniv, "Clear Rings, Unit-Regular Stable Range One, and Peirce--Schur Decompositions", arXiv:2612.09557v1 [math.RA], 6 Dec 2026. https://arxiv.org/abs/2612.09557
- B. V. Zabavsky, O. V. Domsha, and O. M. Romaniv, "Clear rings and clear elements", Matematychni Studii 55(1) (2021), 3-9. https://doi.org/10.30970/ms.55.1.3-9
- N. I. Dubrovin, "Projective limit of elementary divisor rings", Matematicheskii Sbornik 119(1) (1982), 88-95.
- D. Bossaler and F. Siddique, "A generalization of exchange rings", Journal of Algebra and Its Applications (online 2026), Art. 2750206. https://doi.org/10.1142/S0219498827502069
- Y. D. Cahyo and N. P. Puspita, "Some Characterizations of Clear Ideals", Gulf Journal of Mathematics 24(2) (2026). https://doi.org/10.56947/zpz4ss88
- G. Calugareanu, "On Unit Fine Rings", Mediterranean Journal of Mathematics 18(3) (2021), Art. 115. https://doi.org/10.1007/s00009-021-01748-y
- M. Cetin, M. T. Kosan, and J. Zemlicka, "On rings determined by their idempotents and units", Communications in Algebra 51(7) (2023), 2820-2829. https://doi.org/10.1080/00927872.2023.2173762
- J. Ster, "Corner Rings of a Clean Ring Need Not be Clean", Communications in Algebra 40(5) (2012), 1595-1604. https://doi.org/10.1080/00927872.2011.551901
- W. K. Nicholson, "Local Group Rings", Canadian Mathematical Bulletin 15(1) (1972), 137-138. https://doi.org/10.4153/CMB-1972-025-1

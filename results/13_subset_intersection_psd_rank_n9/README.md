# Finite Exact Structural Certificates Toward Real PSD Rank >= 5 for the 9-Element Subset-Intersection Matrix M^(9)

- **Target Problem**: OpenProblemsInNLA Problem PF-01 (Exact real symmetric positive semidefinite rank of subset-intersection matrices)
- **Classification**: Partial Open-Problem Progress -- Finite Exact Certificates (Universal Prose Proof Not Archived Here)
- **Formal Verification**: Zero-float deterministic Python 3.9+ certificate verifier (`python3 -B -S` and `python3 -B -S -O` byte-identical)
- **Initial Timestamp**: 2026-12-22 (`2026-12-22T00:58:50Z`, commit `0e6ccb255ca05c31ee0a4f92f3e13d2bd5b489a5`)

## Problem Definition and Prior External Baseline

For `n >= 5`, let `I_n` be the family of `floor(n/2)`-element subsets of `{1, ..., n}` and `J_n` be the family of `ceil(n/2)`-element subsets of `{1, ..., n}`. OpenProblemsInNLA Problem PF-01 (originating from Fawzi, Gouveia, Parrilo, Robinson, and Thomas 2015, Sec. 9.1, Problem 9.2; see also Vandaele, Glineur, and Gillis 2018, Sec. 4.2) asks for the exact **real symmetric** positive semidefinite rank `rank_psd(M^(n))` of the `binom(n, floor(n/2)) x binom(n, ceil(n/2))` subset-intersection matrix `M^(n)_{I,J} = |I cap J|` (not the unique-disjointness indicator matrix). At `n = 9`, `M^(9)` has size `126 x 126`, ordinary rank `9`, and symmetric complement form `D^(9)_{I,K} = 4 - |I cap K|` (`|I| = |K| = 4`).

**Attribution of prior partial results on OpenProblemsInNLA PF-01**:
- **Matthew J. Colbrook** (`ajt60gaibb/OpenProblemsInNLA` commit `06ec182448`, `2026-09-11T15:38:59Z`) established `rank_psd(M^(5)) = rank_psd(M^(6)) = 4`, the general lower bound `rank_psd(M^(n)) >= 4` for `n >= 5`, and scalar-graph upper constructions giving `rank_psd(M^(n)) <= 5` for `n in {7, 8}` and `rank_psd(M^(n)) <= 6` for `n in {9, 10}`.
- **Sidney Holden** (`ajt60gaibb/OpenProblemsInNLA` commit `d499a398d5`, `2026-09-13T04:10:00Z`, *Structural obstructions for PF-01*) proved the span inequality `a, b >= n` and `a + b <= 10 + n` in `S^4` (forcing an affine factor side at `n = 9`), the Bezout binary quadratic rank-1 factor ceilings `4^3 + 1 = 65` of `70` at `n = 8` and `4^3 = 64` of `126` at `n = 9`, `rank(D^(9) o D^(9)) = 36 > binom(7, 4) = 35`, the span-5 theorem for orthogonal-projection subset sums in `S^4`, 252 block-covering constraints, and the 90-dimensional quartic first-derivative space at `n = 9` (leaving `4 <= rank_psd(M^(9)) <= 6` open in the PF-01 catalog).

## Summary of Bundled Certificates

`verify_psd_rank_n9_ge_5.py` deterministically verifies exact integer and finite-field (`F_101`) combinatorial and linear-algebraic sub-certificates designed to eliminate real size-4 affine factorizations at `n = 9, 10` and constrain `n = 8`:
1. Exact rank-`n` minor, unique complementary zero pattern, scalar-graph identity, and parity submatrix embeddings `M^(n) -> M^(n+1), M^(n+2)` across `5 <= n <= 11`.
2. Boolean 4-cube evaluation rank (`11` after any 3 vertex deletions) and `24`-cube incidence distribution `(24, 6, 4, 6, 24)` on `4`-subsets of `[8]` (`560` incidences, weight lower bound `10`).
3. All `384` bordered diagonal Gram rank cases (`mask in 0..127`, `c in {0, 2, -3}`) certifying 4-point coincidence whenever rank `<= 4`.
4. Two-plane kernel slice normal checks, trace-4 `2 x 2` rank-1 circle intersections, and `315` label-independent face complementary-sum evaluation responses at `n = 9`.
5. Second Walsh moment orthogonality on `{-1, 1}^5` and disjoint-edge pair-distance rank `20` on `binom(8, 2) = 28` edges, plus `n = 8` residual span-pair filtering to `[(8, 10)]` and `24` negative controls.

## Scope and Honest Boundaries

As printed directly by `verify_psd_rank_n9_ge_5.py` (`"PASS finite exact certificates; universal implications are proved in the report"`), the script in this directory verifies **finite exact algebraic and combinatorial certificates only**; the companion prose report bridging these finite certificates to a complete unconditional proof of `rank_psd(M^(9)) >= 5` over all real symmetric factorizations in `S_+^4` is **not** archived in this directory. Exact determination of `rank_psd(M^(n))` for `n >= 7` (including `rank_psd(M^(9)) in {5, 6}` if size 4 is excluded, or `[4, 6]` in the unreviewed catalog baseline) remains open.

## References

- H. Fawzi, J. Gouveia, P. A. Parrilo, R. Z. Robinson, and R. R. Thomas, *Positive semidefinite rank*, Mathematical Programming 153 (2015), 133-177, Sec. 9.1, Problem 9.2, DOI `10.1007/s10107-015-0922-1` (`arXiv:1407.4095`).
- A. Vandaele, F. Glineur, and N. Gillis, *Algorithms for positive semidefinite factorization*, Computational Optimization and Applications 71 (2018), 193-219, Sec. 4.2, DOI `10.1007/s10589-018-9998-x` (`arXiv:1707.07953`).
- M. J. Colbrook, *Factorization submissions (PF-01 partial results)*, `ajt60gaibb/OpenProblemsInNLA` commit `06ec182448` (`2026-09-11`).
- S. Holden, *Structural obstructions for PF-01*, `ajt60gaibb/OpenProblemsInNLA` commit `d499a398d5` (`2026-09-13`).

## Verification Artifacts

- `verify_psd_rank_n9_ge_5.py` (11,049 B, SHA-256 `5633ec6b82fb953ef73b77a2136b97ab83662a6d38107a10429287d23e8b00dc`) -- Zero-float deterministic Python 3.9+ finite exact certificate / regression script (`python3 -B -S verify_psd_rank_n9_ge_5.py`)

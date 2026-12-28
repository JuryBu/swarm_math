# [Non-Priority Finite Integer Certificate Core] 29-Orbit Borel-Fixed Normal-Cone Elimination Kernel Related to Complex 3x3 Matrix Multiplication Border Rank >= 18

- **Target Problem**: Conjectures.io `Math30Catalog.source18` ("Complex 3x3 border rank at least 18", improving the classical Conner-Harper-Landsberg 2023 lower bound `>= 17`)
- **Priority Status**: **PREEMPTED / EXPLICITLY NON-PRIORITY** -- Full credit for the prior end-to-end formal Lean 4 solution belongs to **JenW1N** (`156,294`-line Lean 4 proof submitted `2026-11-19`, approved/paid on Conjectures.io `2026-12-12`, pool update `2026-12-15`)
- **Bundled Package Scope**: Pure-Init Lean 4.34.1 finite integer-coordinate certificate kernel (`23` `.lean` files, `2,470` total lines: `1,426` lines across 21 mathematical modules `MM.lean` + `MM/*.lean`, `1,023` lines in `OwnerScan.lean`, `21` lines in `probes/Consumer.lean`; `0` `sorry`/`admit`/`axiom`/`Classical.choice`/`native_decide`) plus bundled zero-float Python checker `python/verify_an internal pre-publication audit identifier.py`
- **Initial Timestamp**: 2026-12-22 (`2026-12-22T00:58:50Z`, commit `0e6ccb255ca05c31ee0a4f92f3e13d2bd5b489a5`)

## Priority Disclosure and Summary

Full priority for resolving and formally certifying `underline{R}(<3, 3, 3>) >= 18` on `Conjectures.io Math30Catalog.source18` belongs to **JenW1N** (submitted `2026-11-19`, approved `2026-12-12`). Classical background lower bounds on complex `3 x 3` matrix multiplication border rank culminated in Conner, Harper, and Landsberg (2023, DOI `10.1017/fmp.2023.14`, `arXiv:1911.07981`), while apolarity / multigraded Hilbert-scheme foundations follow Buczynska and Buczynski (2021, DOI `10.1215/00127094-2021-0048`) and Mandziuk (`arXiv:2609.12121v1`, Cor. 4.2); see also sibling directory `results/24_vizing_h3_13q28_and_ac03_border_rank`.

This directory archives an independent, compact finite integer-coordinate elimination kernel (`MatrixMul3x3BorderRank18Core_Lean4.tar.gz`) certifying integer linear-algebraic rank and combinatorial normal-cone checks across a 29-orbit Borel-fixed table in pure-`Init` Lean 4.34.1 without `Classical.choice`, paired with `python/verify_an internal pre-publication audit identifier.py` (`37,250` B, dual-mode `-B -S` / `-B -S -O` byte-identical) inside the tarball.

## Scope and Honest Boundaries

1. **No Unconditional Border-Rank Theorem in Lean 4**: Matching the explicit disclosure inside `MatrixMul3x3BorderRank18Core_Lean4/README.md`, this package is a **finite integer-coordinate certificate kernel**, NOT a Lean 4 formalization of the multigraded Hilbert scheme or tensor border rank over `C`. No Lean theorem stating `"underline{R}(<3, 3, 3>) >= 18"` exists in the archive.
2. **External Algebraic-Geometry Bridges Not Bundled**: As printed by `python/verify_an internal pre-publication audit identifier.py` (`"geometric bridges are external"`), the border-apolarity / Slip-polarity reduction over `C` and the internal prose bridge notes referenced in the tarball (an internal pre-publication audit identifier/a245/a249/a252/a254`) are **external and not archived** in this directory.
3. **Toolchain Requirement & Open Exact Value**: Running `tools/Accept.py` inside the unpacked archive requires a local `leanprover/lean4:v4.34.1` (`lean` / `lake`) installation (`python/verify_an internal pre-publication audit identifier.py` runs standalone under Python 3.9+ stdlib). Determining the exact value of `underline{R}(<3, 3, 3>) in {18, 19, 20}` remains open.

## References

- A. Conner, A. Harper, and J. M. Landsberg, *New lower bounds for matrix multiplication and det_3*, Forum of Mathematics, Pi 11 (2023), e14, DOI `10.1017/fmp.2023.14` (`arXiv:1911.07981`).
- W. Buczynska and J. Buczynski, *Apolarity, border rank, and multigraded Hilbert scheme*, Duke Mathematical Journal 170(16) (2021), 3659-3702, DOI `10.1215/00127094-2021-0048`.
- T. Mandziuk, `arXiv:2609.12121v1`, Corollary 4.2 (2026).
- JenW1N, Formal Lean 4 solution (`156,294` lines) to `Conjectures.io Math30Catalog.source18` (`https://conjectures.io/problems/math30catalog-source18`, submitted `2026-11-19`, approved `2026-12-12`).

## Verification Artifacts

- `MatrixMul3x3BorderRank18Core_Lean4.tar.gz` (186,204 B, SHA-256 `0766f9aa9784aa40697790becc1c870c7f71628df613cc6f38f8fe603f19811b`) -- Pure-Init Lean 4.34.1 integer certificate kernel (23 .lean files: 1,426 math lines + 1,023 OwnerScan.lean + 21 Consumer.lean; contains standalone `python3 -B -S python/verify_an internal pre-publication audit identifier.py` and Lean-gated `tools/Accept.py`)

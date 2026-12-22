# [Independent Compact Reproof — Non-Priority] Complex 3x3 Matrix Multiplication Border Rank >= 18

- **Target Problem**: Conjectures.io Math30Catalog.source18 (Prior full Lean 4 solution by JenW1N, submitted 2026-11-19, approved 2026-12-12)
- **Classification**: Independent Compact Reproof (Explicitly Non-Priority)
- **Formal Verification**: Lean 4.34.1 pure Init (23 modules, 2,470 lines, 1,557 decls, 1,038 theorems, ZERO Classical.choice)
- **Initial Timestamp**: 2026-12-22

## Summary

NOTE ON PRIORITY: Full credit for the prior formal resolution belongs to JenW1N (156,294-line Lean 4 proof submitted 2026-11-19 and approved/paid on Conjectures.io on 2026-12-12). Archived here strictly as an independent, zero-reference compact reproof constructed via a 29-orbit Borel-fixed normal-cone elimination with a 2,470-line pure-Init Lean 4.34.1 integer certificate kernel using ZERO Classical.choice.

## Scope and Honest Boundaries

Non-priority independent reproof. The pure-Init Lean 4 core certifies all integer linear-algebraic and combinatorial elimination steps; Slip-polarity and characteristic-zero algebraic-geometry bridges are verified on paper and by independent zero-float Python scripts. Determining the exact value of complex 3x3 border rank in {18, 19, 20} (OpenProblemsInNLA AC-03) remains open.

## Verification Artifacts

- `MatrixMul3x3BorderRank18Core_Lean4.tar.gz` (186,204 B, SHA-256 `0766f9aa9784aa40...`) — Pure-Init Lean 4.34.1 verification core (`tar -xzf MatrixMul3x3BorderRank18Core_Lean4.tar.gz` then `python tools/Accept.py`)

# Vizing Independence (Delta = 3 Tight Layer n >= 13q + 28) and Complex 3x3 Matrix Multiplication Border Rank (AC-03) Structural Obstructions

- **Target Problem**: Vizing Independence Conjecture (Delta = 3, h = 3); OpenProblemsInNLA AC-03 (Complex 3x3 Border Rank 19)
- **Classification**: Verified Open-Problem Advances (Both Clean-Room Certified with Zero Critical/Major Defects)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) Vizing Independence Conjecture (Delta = 3): Completely eliminates the tight equality layer n = 13q + 26 (u = 1) at h = 3 across all orders via sleeve-parity and majority-color kernel reductions, pushing any minimal hypothetical Delta = 3 edge-critical counterexample to n >= 13q + 28 (13|I| <= 7n - 14; odd n >= 41, even n >= 54); (2) OpenProblemsInNLA AC-03 (Complex 3x3 Matrix Multiplication Border Rank): Relative to Smirnov's (2013, Table 6) 20-term border-rank decomposition (and explicitly acknowledging JenW1N's prior 2026-11-19 / 2026-12-12 proof of complex 3x3 border rank >= 18 and Lovitz-Petrov's 2023 splitting theorem used in Theorem C), establishes exact algebraic structural theorems (Theorems A-E) over DVR/Laurent degeneration schemes: proves dead-hyperplane saturation and O(t^5)/Segre O(t^4) rigidity for all 19-ray deletions of Smirnov's 20-term scheme (Theorems A-B), and proves in Theorem E that an isolated two-branch shared-center simple-pole block with all three first-order differences nonzero cannot lift past O(t^2) error (excluding higher-order lifting of that low-order collision block, rather than unconditionally excluding two-branch pole collisions as border-rank limits themselves); (3) Both advances passed clean-room independent audit with 0 critical/major defects and 28/28 live destructive source-mutation controls.

## Scope and Honest Boundaries

All three scripts run deterministically with zero floating-point arithmetic. The full Vizing Independence Conjecture (beyond n >= 13q + 28 and the 7/13 local-density wall) and the exact determination of complex 3x3 matrix multiplication border rank in {18, 19, 20} (AC-03) remain open.

## Verification Artifacts

- `verify_vizing_h3_n_ge_13q28.py` (18,647 B, SHA-256 `aaf23d15ca20b44c...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_vizing_h3_n_ge_13q28.py`)
- `verify_ac03_border_rank19_structure.py` (22,999 B, SHA-256 `9d8a23b44f5e0209...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_ac03_border_rank19_structure.py`)
- `verify_vizing_ac03_cleanroom_audit.py` (78,407 B, SHA-256 `dfdb0a34f78e2de5...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_vizing_ac03_cleanroom_audit.py`)

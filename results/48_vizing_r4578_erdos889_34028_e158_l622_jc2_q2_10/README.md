# Quadruple Verified Sub-Track Pack: Vizing Delta=3 r = 4,5,7,8 Certificates, Conditional Erdos #889 Common-3 Zeroing (34,028), Erdos #158 Finite Witnesses & Capacity Bounds, and JC2 Modular Rank Certificates (q = 2..10)

- **Target Problem**: Vizing's Independence Conjecture (Delta = 3; BCGS 2000 DOI 10.1112/S0024609399006645, Le Chen & Songling Shan arXiv:2606.27131v2); Erdos-Selfridge #889 (Erdos-Selfridge 1967, Ill. J. Math. 11, 428-430); Erdos #158 B_2[2] (Erdos-Sarkozy-Sos 1994, Cilleruelo 2000, Rafik Zeraoulia Zenodo 18452184, Cinna Davis solved-conjectures#1909, FarzanAhmedHossain solved-conjectures#2753); 2D Jacobian Conjecture GGV Slice (Valqui-Guccione-Guccione 2017 DOI 10.1016/j.jalgebra.2016.08.039, arXiv:1401.1784)
- **Classification**: Partial Overlap / Verified Finite Certificates (Post-Commit Forensic Honesty & Scope Reconciliation)
- **Formal Verification**: Independent zero-float deterministic Python verifiers & quadruple clean-room audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) **Vizing Delta = 3 (`n = 13q + 32` local certificates)**: Verifies finite bi-directional Burnside/cap certificates closing row classes `r = 4, 5, 7, 8` and enumerates the `r = 6` catalog (`open: 32` remaining branches). As stated explicitly in `verify_vizing_r4578_and_r6_catalog.py` line 1, this verifies finite certificates and is **not yet a complete proof of `n >= 13q + 34`**. Note: Chen & Shan (`arXiv:2606.27131v2`, `2026-10-30`) independently enumerated all nontrivial 3-critical graphs up to order `24` (including odd order `23`, `782,186` graphs).
(2) **Erdos #889 Common-3 Zeroing (`39,264 -> 34,028`, Conditional)**: Certifies the zeroing of `5,236` common-3 parent rows (`41,704 - 2,440 = 39,264; -5,236 = 34,028`) strictly **conditional on the inherited `A(7,7,7)` 40-consecutive-start frozen 4-center model and dynamic height box `T < 2^93`** (consistent with `results/37_*`, `results/42_*`, and `results/49_*`).
(3) **Erdos #158 (B_2[2] Finite Lower-Bound Witnesses & Star-Forest Capacity Bounds -- Scope Correction)**: `verify_erdos158_exact_L622_and_star_forest.py` certifies **three explicit finite lower-bound B_2[2] witness sequences** (`L = 622 -> 1681/622`, `L = 813 -> 2116/813`, `L = 744 -> 294/113`), small-horizon exhaustive prefix DFS sanity oracles (`limit in {10, 12, 16}`, `673` nodes total), and integer unit-slot star-forest / twin-layer capacity bounds. **Honesty correction**: an earlier README draft claimed an exhaustive `L = 622` prefix frontier (`1.232 billion states, 2,768 seeds`), which is **NOT** executed or certified in the archived scripts (and `INPUT_HASHES` inside `--inputs` retains a legacy non-filename placeholder string). That unarchived external run is retracted from the certified claims of this directory.
(4) **JC2 Supercritical `d = 2q + 1` (`2 <= q <= 10`)**: `verify_jc2_supercritical_q2_10_and_v2b_extension.py` certifies single-prime modular truncated Macaulay full-column-rank matrices (`18` root branches, weight cutoff `W in [16, 66]`) for `2 <= q <= 10`, checks the non-square `3(q + 1)` infinity-fiber condition, and spot-checks `v_2(b) > 2` on `q in {4, 6, 8, 12}, b in {0, 8, -24}`.
(5) **Quadruple Clean-Room Audit**: `verify_quadruple_vizing_e889_e158_jc2_cleanroom_audit.py` independently reproduces all four finite scripts archived in this directory.

## Scope and Honest Boundaries

All five scripts run deterministically with zero floating-point arithmetic. All four parent conjectures (Vizing, Erdos #889, Erdos #158, 2D Jacobian Conjecture) remain open, and the certified Erdos #158 / #889 / Vizing / JC2 claims are strictly bounded to what the archived scripts actually verify as stated above.

## Verification Artifacts

- `verify_vizing_r4578_and_r6_catalog.py` (64,155 B, SHA-256 `3af3d5a91e4d75a9...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_vizing_r4578_and_r6_catalog.py`)
- `verify_erdos889_common3_zeroing_34028.py` (2,703,817 B, SHA-256 `abcb5c6aa8cb929a...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos889_common3_zeroing_34028.py`)
- `verify_erdos158_exact_L622_and_star_forest.py` (15,368 B, SHA-256 `8868a30a471b13e0...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos158_exact_L622_and_star_forest.py`)
- `verify_jc2_supercritical_q2_10_and_v2b_extension.py` (11,695 B, SHA-256 `41b531ee0574274c...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_supercritical_q2_10_and_v2b_extension.py`)
- `verify_quadruple_vizing_e889_e158_jc2_cleanroom_audit.py` (81,858 B, SHA-256 `4c5009f6abb98a9e...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_quadruple_vizing_e889_e158_jc2_cleanroom_audit.py`)

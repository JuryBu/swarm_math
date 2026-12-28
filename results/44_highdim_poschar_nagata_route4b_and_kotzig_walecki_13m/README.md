# Higher-Dimensional Positive-Characteristic Nagata Automorphisms (Route 4B) and Kotzig's P1F Conjecture (Representative Walecki Dipole Witnesses & Local-Move Barriers)

- **Target Problem**: Positive-Characteristic Nagata Wildness in Higher Dimensions (Route 4B; citing Smith 1989 DOI 10.1016/0022-4049(89)90158-8, Shestakov-Umirbaev 2004 DOI 10.1090/s0894-0347-03-00440-5, Kuroda arXiv:2609.14611v2); Kotzig's Perfect 1-Factorization Conjecture for K_88, K_96, K_100 (citing Ihrig 1986 DOI 10.1016/0095-8956(86)90072-9, Cheng-Sgueglia arXiv:2607.09459v1, Maciosowski arXiv:2610.20408v1, Ali Uyar DOI 10.5281/zenodo.24765185, Hanyuan Wang / whyself DOI 10.5281/zenodo.25457703, LiRunGuo/k76-p1f)
- **Classification**: Partial Overlap / Verified Frontier Obstructions & Clean-Room Audit Certificates (Post-Commit External Audit Reconciled)
- **Formal Verification**: Independent zero-float deterministic Python verifiers & cross-directory clean-room audits
- **Initial Timestamp**: 2026-12-22

## Summary

(1) **Higher-Dimensional Positive-Characteristic Nagata Automorphisms (Route 4B)**: Certifies explicit **6-shear** Smith-pair decomposition degree/2-form profiles over F_5 (raw degrees `(0,2,2,2,4,4,4)`, 2-form degrees `(2,4,4,4,6,6,6)`) alongside negative obstructions/barriers over F_25 (non-coordinate pair) and F_3 (spectral collapse barrier); these are structural barriers rather than wildness proofs.
(2) **Kotzig's P1F Conjecture (K_88, K_96, K_100)**: Certifies **single representative dipole Walecki witness masks** (`K_88`: mask `419430` -> `3,053`; `K_96`: mask `1271001` -> `3,525`; `K_100`: mask `205007` -> `3,283`) drawn from the `2^20 + 2^22 + 2^23 = 13,631,488` (~13M, reflected in the directory name) complement-halved dipole mask space for `p in {43, 47, 49}`, together with exact reversal obstructions (`{43: [], 47: [30], 49: []}`) and an internal Kempe local climb reaching `best96 = 3,987/4,465` in this directory (higher internal local climbs `3,991-3,993/4,465` are archived in `results/46_*`). Note: the runtime script checks these single stored witness masks rather than re-enumerating all `13,631,488` masks on the fly.
(3) **Cross-Directory Clean-Room Audit Scripts**: This directory also archives two independent audit scripts covering multiple sibling targets: `verify_highdim_nagata_vizing_e1094_cleanroom_audit.py` audits Nagata Route 4B plus Vizing and Erdos #1094/#1093 (`results/38_*`), while `verify_jc2_e158_kotzig_cleanroom_audit.py` audits Kotzig plus JC2 (`results/40_*`) and Erdos #158 `L = 459` (`results/43_*`).

## External Priority & Attribution Reconciliation

Prior public community baselines on Kotzig P1F (`K_88, K_96, K_100`) predating the `2026-12-22T14:31:24Z` commit are hosted at **`CGandGameEngineLearner/goldbach-proofs/discussions/12876`** (opened by `FED4` on `2026-12-20T14:05:16Z`), where **`@0x7f7f7f7f`** (`#discussioncomment-20596434`, `2026-12-21T14:00:24Z`) posted strictly higher non-Walecki scores `K_88 = 3,654/3,741`, `K_96 = 4,275/4,465`, and `K_100 = 4,669/4,851` (reflected in the script's archive reference table). Additional prior Lean 4 / solver work includes Ali Uyar (`10.5281/zenodo.24765185`, `2026-12-03`), Hanyuan Wang (`whyself/kotzig-pof-theory-and-solvers`, `10.5281/zenodo.25457703`, `2026-12-20`), and `LiRunGuo/k76-p1f` (`2026-12-21`).

## Scope and Honest Boundaries

All four scripts run deterministically with zero floating-point arithmetic. The internal Kempe benchmark (`best96 = 3,987/4,465` here; `3,993/4,465` in `results/46_*`) is strictly below the public discussion baselines and is NOT claimed as a record. Full Kotzig P1F for `K_88/K_96/K_100` and higher-dimensional positive-characteristic Nagata wildness remain open.

## Verification Artifacts

- `verify_highdim_poschar_nagata_route4b.py` (18,388 B, SHA-256 `673836723ad2c296...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_highdim_poschar_nagata_route4b.py`)
- `verify_kotzig_fixed_path_enumeration_and_kempe.py` (32,046 B, SHA-256 `21f3c7034cacb37b...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_kotzig_fixed_path_enumeration_and_kempe.py`)
- `verify_highdim_nagata_vizing_e1094_cleanroom_audit.py` (80,772 B, SHA-256 `82cc9884a6e3b427...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_highdim_nagata_vizing_e1094_cleanroom_audit.py`)
- `verify_jc2_e158_kotzig_cleanroom_audit.py` (73,762 B, SHA-256 `88ef257c5a5b1e84...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_e158_kotzig_cleanroom_audit.py`)

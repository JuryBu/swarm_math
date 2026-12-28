# Hajos Odd-Clique 14-Cut Closure (11 Forest Partitions of h = 7) and Kotzig K_88/K_96 33-Class Tri-Cut Representative Certificates (Plus Static Nagata Phase 14 Archive Check)

- **Target Problem**: Hajos's Cycle Decomposition Conjecture (odd-clique 14-edge-cut branch; Lovasz 1968, Fan-Xu 2002, Girao-Granet-Kuhn-Lo-Osthus 2023); Kotzig's P1F Conjecture (K_88, K_96; Ihrig 1986 DOI 10.1016/0095-8956(86)90072-9, Cheng-Sgueglia arXiv:2607.09459v1, Maciosowski arXiv:2610.20408v1, Ali Uyar DOI 10.5281/zenodo.24765185, Hanyuan Wang / whyself DOI 10.5281/zenodo.25457703); Characteristic-5 Nagata Phase 14 (extending Kuroda arXiv:2609.14611v2)
- **Classification**: Partial Overlap / Verified Frontier Certificates & Static Archive Audit (Post-Commit Forensic Audit Reconciled)
- **Formal Verification**: Independent zero-float deterministic Python verifiers & clean-room audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) **Hajos Odd-Clique 14-Cut Closure**: Closes all `11` integer partitions of `h = 7` (with at most 4 parts, `LIMIT = 20000`, `39` gates, `95,125` backtracking nodes, `0` survivors) across odd-clique 14-edge-cut linear-forest joins (applying to all odd clique orders large enough to embed the deleted 7-edge linear forests across a 14-edge cut; not arbitrary cut sizes).
(2) **Kotzig 33-Class Tri-Cut Representative Certificates & Local Maximum**: Defines `33` canonical tri-cut quotient path classes (`p = 43`: 8 classes, `p = 47`: 16 classes, `p = 49`: 9 classes, whose total mask space has cardinality `8*2^21 + 16*2^23 + 9*2^24 = 301,989,888`) and verifies **one stored representative champion mask per class (33 masks total)** at default runtime (`maxima <= 2623, 3055, 3185`; verifying a full 302M census requires an external `--census` JSON ledger not committed in this repository). Also certifies the internal Kempe local maximum `K_96 = 3,993/4,465` (rigid under all `204,064` single Kempe swaps).
(3) **Clean-Room & Static Archive Audit**: `verify_hajos14_kotzig302m_nagata_p14_cleanroom_audit.py` independently re-verifies the Hajos 14-cut and Kotzig 33-class representative certificates, and performs a **static archive integrity check** (SHA-256 `5ea5c5f2...`, `164` tar members, `83` `.lean` files, and forbidden-token scan for `sorry`/`axiom`/`Classical.choice`) on `../17_char5_nagata_automorphism_wildness/Char5NagataPhase14Kuroda_Lean4.tar.gz` **without invoking the Lean 4 (`lean`/`lake`) kernel**.

## External Priority & Attribution Reconciliation

Prior public Kotzig community work predating `2026-12-22T15:53:38Z` includes **`CGandGameEngineLearner/goldbach-proofs/discussions/12876`** (opened `2026-12-20`), where **`@whyself`** (`#discussioncomment-20580557`, `2026-12-21T01:17:05Z`, plus `10.5281/zenodo.25457703`) introduced `3Z_m` tri-bridge partitioning and **`@0x7f7f7f7f`** (`#discussioncomment-20596434`, `2026-12-21T14:00:24Z`) posted `K_88 = 3,654/3,741` and `K_96 = 4,275/4,465`, strictly above this directory's internal local maximum `K_96 = 3,993/4,465`. The Lean4Human Hajos entry (`L4H-20261222-162535-D47F`, `2026-12-22T16:43:49Z`) postdates this commit by `+3,011 s`.

## Scope and Honest Boundaries

All three scripts run deterministically with zero floating-point arithmetic. `K_96 = 3,993` is an internal local-search maximum and NOT a world record; the full 302M mask exhaustion ledger is not archived in this repo; and the Phase 14 check here is static rather than a Lean kernel build. General Hajos and Kotzig conjectures remain open.

## Verification Artifacts

- `verify_hajos_odd_clique_14cut_closure.py` (24,978 B, SHA-256 `ee72b7f862eefddb...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_hajos_odd_clique_14cut_closure.py`)
- `verify_kotzig_33class_302m_lift_exclusion.py` (38,423 B, SHA-256 `b92f6386cb4efcfa...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_kotzig_33class_302m_lift_exclusion.py`)
- `verify_hajos14_kotzig302m_nagata_p14_cleanroom_audit.py` (74,197 B, SHA-256 `e6e6512d12dc291b...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_hajos14_kotzig302m_nagata_p14_cleanroom_audit.py`)

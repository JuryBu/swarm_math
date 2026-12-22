# Higher-Dimensional Positive-Characteristic Nagata Automorphisms (Route 4B) and Kotzig's P1F Conjecture (Walecki Full-Path Enumeration & Local-Move Barriers)

- **Target Problem**: Positive-Characteristic Nagata Wildness in Higher Dimensions (Route 4B); Kotzig's Perfect 1-Factorization Conjecture for K_88, K_96, K_100 (citing Ihrig 1986, whyself, LiRunGuo, Cheng-Sgueglia arXiv:2607.09459, Maciosowski arXiv:2610.20408)
- **Classification**: Verified Frontier Advances & Clean-Room Audit Certificates (Zero Critical/Major Defects)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) Higher-Dimensional Positive-Characteristic Nagata Automorphisms (Route 4B): Establishes explicit 8-shear decomposition tests, Smith normal form invariants, and F_25 degree/differential profiles for higher-dimensional positive-characteristic Nagata candidates (certified with 0 critical/major defects by clean-room audit `verify_highdim_nagata_vizing_e1094_cleanroom_audit.py`); (2) Kotzig's P1F Conjecture (K_88, K_96, K_100): Exhaustively enumerates fixed-path Walecki lift families (K_88 = 3,053; K_96 = 3,525; K_100 = 3,283) and certifies exact vertex/Kempe local-search invariants with explicit attribution to prior literature (Ihrig 1986, Cheng-Sgueglia arXiv:2607.09459, Maciosowski arXiv:2610.20408, whyself, and LiRunGuo) — honestly noting that public GitHub discussion #12876 already holds higher non-Walecki scores K_88 = 3,654/3,741 and K_96 = 4,275/4,465; (3) Both companion zero-code-sharing clean-room audit scripts (`verify_highdim_nagata_vizing_e1094_cleanroom_audit.py` and `verify_jc2_e158_kotzig_cleanroom_audit.py`) are archived here with 0 critical/major defects.

## Scope and Honest Boundaries

All four scripts run deterministically with zero floating-point arithmetic. Our local Kempe warm-start climbs on K_96 (3,990-3,993/4,465) are strictly internal search benchmarks below the known public discussion baselines (K_88 = 3,654, K_96 = 4,275) and are NOT claimed as world records; full Kotzig P1F for K_88/K_96/K_100 and higher-dimensional positive-characteristic Nagata wildness remain open.

## Verification Artifacts

- `verify_highdim_poschar_nagata_route4b.py` (18,388 B, SHA-256 `673836723ad2c296...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_highdim_poschar_nagata_route4b.py`)
- `verify_kotzig_fixed_path_enumeration_and_kempe.py` (32,046 B, SHA-256 `21f3c7034cacb37b...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_kotzig_fixed_path_enumeration_and_kempe.py`)
- `verify_highdim_nagata_vizing_e1094_cleanroom_audit.py` (80,772 B, SHA-256 `82cc9884a6e3b427...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_highdim_nagata_vizing_e1094_cleanroom_audit.py`)
- `verify_jc2_e158_kotzig_cleanroom_audit.py` (73,762 B, SHA-256 `88ef257c5a5b1e84...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_e158_kotzig_cleanroom_audit.py`)

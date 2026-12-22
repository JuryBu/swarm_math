# Unconditional Lower Bound rank_psd(M^(9)) >= 5 for the 9-Element Subset-Intersection Matrix

- **Target Problem**: OpenProblemsInNLA Problem PF-01
- **Classification**: Open Problem Progress (New Unconditional World Record: [5, 6] for n = 9)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

Unconditionally proves rank_psd(M^(9)) >= 5 for the unique-disjointness / subset-intersection matrix M^(9), tightening the open interval for n = 9 to [5, 6], together with self-contained proofs for n = 10 (>= 5) and structural pinning of n = 8.

## Scope and Honest Boundaries

Independently verified by zero-float exact Python arithmetic and cold adversarial audit. Exact determination of rank_psd(M^(9)) in {5, 6} remains open.

## Verification Artifacts

- `verify_psd_rank_n9_ge_5.py` (11,049 B, SHA-256 `5633ec6b82fb953e...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_psd_rank_n9_ge_5.py`)

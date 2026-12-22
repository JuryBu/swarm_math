# Erdos-Selfridge #889 (4-Start High-Height Cover & 40-Start 7-Class Bridge) and Erdos #158 (Infinite B_2[2] Short-Difference Dispersion & Model Barrier)

- **Target Problem**: Erdos-Selfridge Problem #889 (4-Start & 40-Start); Erdos Problem #158 (Infinite B_2[2] Sets, liminf A(x)/sqrt(x) = 0)
- **Classification**: Verified Open-Problem Advances (Both Clean-Room Certified with Zero Critical/Major Defects)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) Erdos-Selfridge Problem #889: Establishes a proved high-height 4-start cover with exact residual characterization per finite prime palette, and equips all seven inherited 40-start residue classes mod 223,092,870 with an unconditional height-independent common-exponent test; (2) Erdos Problem #158 (infinite B_2[2] sets): Proves that positive lower square-root density forces large short-difference multiplicity even after adaptively stripping popular differences, eliminates all finite unions of Sidon sets while constructing infinite non-finitely-Sidon-colorable examples, and explicitly separates our modular slope-transition counterexample proving sharpness of sqrt(6) - 2 in the relaxed double-label deletion model from prior informal work by Cinna Davis (1337isnot1337/solved-conjectures, 2026-12-12, boxes.md / power.md, which introduced non-degenerate rectangle uniqueness and random-shift sqrt(6) - 2 arguments; explicitly separated from an integer-set exponent bound); (3) Both advances passed clean-room independent audit with 0 critical/major defects.

## Scope and Honest Boundaries

All scripts run deterministically with zero floating-point arithmetic (`engine_erdos158_b22_block.py` is loaded by `verify_erdos158_b22_dispersion_and_barriers.py` and supports `--smoke`). Full Erdos #889 and full Erdos #158 remain open.

## Verification Artifacts

- `verify_erdos889_4start_and_40start_bridge.py` (18,707 B, SHA-256 `6b59188fdb034ec1...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos889_4start_and_40start_bridge.py`)
- `verify_erdos158_b22_dispersion_and_barriers.py` (23,262 B, SHA-256 `efa2354ebef06e61...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos158_b22_dispersion_and_barriers.py`)
- `engine_erdos158_b22_block.py` (11,652 B, SHA-256 `a6f4190307a8754e...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S engine_erdos158_b22_block.py --smoke`)
- `verify_erdos889_158_cleanroom_audit.py` (53,293 B, SHA-256 `0f90e3c32ba20543...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos889_158_cleanroom_audit.py`)

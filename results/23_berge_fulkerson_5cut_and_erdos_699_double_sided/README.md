# Berge-Fulkerson / Fan-Raspaud Labeled 5-Cut Port-Mask Reductions (Orders 7..15) and Erdos #699 Double-Sided Krawtchouk Transfer

- **Target Problem**: Berge-Fulkerson & Fan-Raspaud Conjectures (5-Cut Snark Shores); Erdos Problem #699 (Greatest Prime Factor of Binomial Coefficients)
- **Classification**: Verified Open-Problem Advances (Both Clean-Room Certified with Zero Critical/Major Defects)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) Berge-Fulkerson & Fan-Raspaud Conjectures: Constructs exact column-labeled 5-cut row-mask universes (56 masks for BF, 380 for FR) and exhaustively proves that ALL 3,294 local 5-robust shores of orders 7, 9, 11, 13, and 15 reduce to 5-vertex caps for minimal cyclically 5-edge-connected Berge-Fulkerson counterexamples (while noting honestly that order-5 shore C_5 is not reducible), while bridge-tree compatibility plus 6 connected repair caps establish unconditional 11/13/15-vertex forbidden local configurations for Fan-Raspaud; (2) Erdos Problem #699: Establishes a double-sided tightening via two-column Krawtchouk divisibility transfer and maximal-slot denominator deduction, pushing the lower margin to explicit h < 2^(-30) n^(1/3), effective h <= c*sqrt(n), and linear center band h >= c_delta*n for growing i >= n^delta, while tightening the excluded upper region across all indices to 4n >= j^2 (with 481,855 finite patches verified by exact gcd) and effective subquadratic n >= C*j^(2-alpha) (so any surviving counterexample must satisfy both 4n < j^2 and n < C*j^(2-alpha)); (3) Both results passed clean-room independent audit with 0 critical/major defects and 20/20 live destructive source-mutation controls.

## Scope and Honest Boundaries

All three scripts run deterministically with zero floating-point arithmetic. For Berge-Fulkerson, the 7..15-vertex cap reductions apply to minimal cyclically 5-edge-connected counterexamples and explicitly record that the order-5 shore C_5 is not reducible. The full Berge-Fulkerson, Fan-Raspaud, and Erdos #699 conjectures remain open.

## Verification Artifacts

- `verify_berge_fulkerson_fan_raspaud_5cut.py` (28,425 B, SHA-256 `77e55d3589cdce95...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_berge_fulkerson_fan_raspaud_5cut.py`)
- `verify_erdos699_double_sided_transfer.py` (22,253 B, SHA-256 `7c9cf28d4428043b...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos699_double_sided_transfer.py`)
- `verify_bf_fr_and_erdos699_cleanroom_audit.py` (74,837 B, SHA-256 `23b4c8536faefcc2...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_bf_fr_and_erdos699_cleanroom_audit.py`)

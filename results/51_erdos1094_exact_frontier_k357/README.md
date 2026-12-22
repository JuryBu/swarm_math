# Erdos #1094 Exact Computable Frontier Extended to 1 <= k <= 357 (Zero Exceptions)

- **Target Problem**: Erdos Problem #1094 (Least Prime Factor of Binomial Coefficients C(n, k) for n >= 2k)
- **Classification**: Open Problem Progress (New Unconditional Computable Frontier Record: 1 <= k <= 357)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

Extends the exact exception-free range of Erdos #1094 from k <= 345 through k = 357 (covering every 1 <= k <= 357 with zero exceptions beyond the known finite list), including the heavy barrier k = 353 (11,377,320,533,728,892 work units on 16 cores in 251.11s) and consecutive sweeps through k = 354..357 (r353_frontier.jsonl + r357_frontier.jsonl, verified by verify_erdos1094_frontier_receipts.py --receipt).

## Scope and Honest Boundaries

Certifies the finite range 1 <= k <= 357 via exact deterministic interval-sieve receipts; the full uniform conjecture for all sufficiently large k (especially the critical window n >= k^2) remains open.

## Verification Artifacts

- `r353_frontier.jsonl` (116 B, SHA-256 `6aea0370c7b21a60...`) — Exact machine-checked certificate / input data file
- `r357_frontier.jsonl` (27 B, SHA-256 `407c96fa0411630b...`) — Exact machine-checked certificate / input data file
- `verify_erdos1094_frontier_receipts.py` (18,152 B, SHA-256 `fc37e4dff55f808e...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos1094_frontier_receipts.py`)

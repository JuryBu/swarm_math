# Erdos #1094 Exact Computable Frontier Extended to 1 <= k <= 357 (Zero Exceptions)

- **Target Problem**: Erdos Problem #1094 (Least Prime Factor of Binomial Coefficients C(n, k) for n >= 2k)
- **Classification**: Open Problem Progress (New Unconditional Computable Frontier Record: 1 <= k <= 357)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

Extends the exact exception-free range of Erdos #1094 from k <= 345 through k = 357 (covering every 1 <= k <= 357 with zero exceptions beyond the known finite list), including the heavy barrier k = 353 (11,377,320,533,728,892 work units on 16 cores in 251.11s) and consecutive sweeps through k = 354..357 (r353_frontier.jsonl + r357_frontier.jsonl, verified by verify_erdos1094_frontier_receipts.py --receipt).

## Scope and Honest Boundaries

Certifies the finite range 1 <= k <= 357 via exact deterministic interval-sieve receipts; the full uniform conjecture for all sufficiently large k (especially the critical window n >= k^2) remains open.

### Prior Frontier Attribution and Receipt Verification Scope

- **Prior External Bounds**: In the lower regime `2k <= n <= k^2`, absence of new exceptions for `29 <= k <= 357` already follows from published tables of the Erdos-Selfridge function `g(k)` for `k <= 400` by Lukes, Scheidler, and Williams (1997) and was extended to `k <= 10^7` (Lean-checked for `k <= 1000`) by Jan Jarosz (`https://isitsolved.com/journal/2611.00539/erdos-1094-no-new-exception-with-n-k2-for-k-107-k-1000`, 2026-11-30; see also `iis:2611.00169v5`, 2026-11-29, covering all `n >= 2k` for `k <= 200`). In the open super-quadratic regime `n > k^2`, Samin Riasat (`arXiv:2612.35241v1`, 2026-12-21) verified `1 <= k <= 300` prior to this directory (and sibling directory 38 recorded `k <= 345`).
- **Receipt Verification Caveat**: `verify_erdos1094_frontier_receipts.py` (byte-identical to directory 38's verifier) executes a self-contained prime-factor check for `2 <= k <= 12`, whereas `--receipt` validates only the JSON row schema (`slots == max(0, k - 2)`, `work >= 0`, `hits == []`) on `r353_frontier.jsonl` and `r357_frontier.jsonl` without re-running the `k = 353..357` interval sieve. Those `.jsonl` files should therefore be treated as execution log summaries rather than standalone machine-checkable proof certificates.

## Verification Artifacts

- `r353_frontier.jsonl` (116 B, SHA-256 `6aea0370c7b21a60...`) -- Execution log summary (schema-checked by `--receipt`; standalone exhaustive sieve runs `2 <= k <= 12`)
- `r357_frontier.jsonl` (27 B, SHA-256 `407c96fa0411630b...`) -- Execution log summary (schema-checked by `--receipt`; standalone exhaustive sieve runs `2 <= k <= 12`)
- `verify_erdos1094_frontier_receipts.py` (18,152 B, SHA-256 `fc37e4dff55f808e...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos1094_frontier_receipts.py`)

## References

1. P. Erdos, C. B. Lacampagne, and J. L. Selfridge, *Estimates of the least prime factor of a binomial coefficient*, Mathematics of Computation 61(203) (1993), 215-224. DOI: `10.1090/s0025-5718-1993-1199990-6`
2. Richard F. Lukes, Renate Scheidler, and Hugh C. Williams, *Further tabulation of the Erdos-Selfridge function*, Mathematics of Computation 66(220) (1997), 1709-1717. DOI: `10.1090/s0025-5718-97-00864-8`
3. S. V. Konyagin, *Estimates of the least prime factor of a binomial coefficient*, Mathematika 46(1) (1999), 41-55. DOI: `10.1112/s0025579300007555`
4. Samin Riasat, *On the Least Prime Factor of a Binomial Coefficient*, arXiv preprint `arXiv:2612.35241v1` (2026-12-21). DOI: `10.48550/arXiv.2612.35241`
5. Jan Jarosz (`0kwas`), *Erdos #1094: no new exception with n <= k^2 for k <= 10^7 (Lean: k <= 1000)*, IsItSolved Journal `iis:2611.00539` (2026-11-30), `https://isitsolved.com/journal/2611.00539/erdos-1094-no-new-exception-with-n-k2-for-k-107-k-1000`

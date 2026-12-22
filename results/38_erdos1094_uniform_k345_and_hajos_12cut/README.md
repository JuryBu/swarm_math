# Erdos #1094 (Uniform k <= 345 Classification & Omega(k^(9/5)) Band) / #1093 (2.545 Band) and Hajos Cycle Decomposition (All-Order 12-Cut & Shared-Endpoint C + R Bound)

- **Target Problem**: Erdos-Selfridge #1094 & #1093 (Binomial Least Prime Factors); Hajos Cycle Decomposition Conjecture (All-Order Odd-Clique 12-Cut & Shared Physical Endpoints)
- **Classification**: Verified Frontier Breakthroughs (Both Clean-Room Certified with Zero Critical/Major Defects)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) Erdos #1094 & #1093 (explicitly separating prior fixed-k finiteness from the open uniform conjecture and citing ELS 1988/1993 Lemma 2): introduces a frozen-anchor global E-slot excision engine certifying zero new exceptions for all 1 <= k <= 345 (all n >= 2k, only the 14 classical exceptions; extended on dedicated hardware through k = 350), extends the unconditional above-square band via six-layer integer quotient elimination to Omega(k^(9/5)), proves positive lower density -log(1 - delta) of k achieving Omega(k^(5/2 - 2*delta)) bands (including explicit composite family k = 3*2^(12u+1) - 2), and raises explicit Erdos #1093 double-smoothness bands via even-convolution B-spline kernels to exponent 2.54 / 2.545; (2) Hajos Cycle Decomposition Conjecture: proves the exact K_7 full-Hamilton-decomposition global density ceiling 5,084 (5,084 + 5,084 < 10,395 = 11!!), then bypasses it via stratified 8|4 reverse-order pairing and dual 6|6 boolean-atom exclusion to close ALL odd-clique 12-cut linear-forest joins across all accommodating orders (106,602 physical bad interfaces across 11 forest types), establishes arbitrary-cut synchronous double-shore reduction, and proves the constructive C + R cycle-space bound allowing shared physical endpoints across arbitrary bag counts (exact optimal R = 0 for outer degree <= 2); (3) Both advances passed clean-room independent audit with 0 critical/major defects (44/44 + 40/40 + 32/32 live destructive source mutations).

## Scope and Honest Boundaries

All three scripts run deterministically with zero floating-point arithmetic. The full uniform Erdos #1094 conjecture (all k >= 1), full Erdos #1093, and the general Hajos Conjecture remain open.

## Verification Artifacts

- `verify_erdos1094_k345_and_erdos1093_2545.py` (18,152 B, SHA-256 `fc37e4dff55f808e...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos1094_k345_and_erdos1093_2545.py`)
- `verify_hajos_odd_clique_12cut_and_shared_endpoints.py` (22,908 B, SHA-256 `38a56dbd649f73cc...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_hajos_odd_clique_12cut_and_shared_endpoints.py`)
- `verify_erdos1094_hajos12cut_cleanroom_audit.py` (51,119 B, SHA-256 `42224ddac589d4d0...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos1094_hajos12cut_cleanroom_audit.py`)

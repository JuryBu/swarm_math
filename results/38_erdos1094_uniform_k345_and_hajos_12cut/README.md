# Erdos #1094 (Small-Section Engine, Omega(k^(9/5)) Band, and Receipt Verifier) / #1093 (2.545 Band) and Hajos Cycle Decomposition (All-Order Odd-Clique 12-Cut and Shared-Endpoint C + R Bound)

- **Target Problems**: Erdos-Selfridge #1094 and #1093 (Binomial Least Prime Factors and Smoothness Deficiency); Hajos Cycle Decomposition Conjecture (All-Order Odd-Clique 12-Cut Joins and Shared Physical Endpoints)
- **Classification**: Partial Frontier Advances (Hajos 12-Cut Complete in Script; Erdos #1094 Bundled Script Verifies `k <= 12` / `k <= 35` Directly While Frontier JSONL Receipts Live in Sibling Dir 51)
- **External Priority Status**: PARTIAL_OVERLAP (Samin Riasat `arXiv:2612.35241v1` proved `k <= 300` for `n > k^2` `-69,473 s` earlier; prior #1094/#1093 partial results cited below)
- **Initial Commit Timestamp**: 2026-12-22T12:30:16Z (commit `5aa29b8be6c78f6d0dabcd4b8e062ac20e0494c2`)

## Summary

1. **Erdos #1094 and #1093**: Implements the frozen-anchor E-slot quotient-elimination and B-spline Fourier kernel verifier extending the unconditional above-square band via six-layer integer quotient elimination to `Omega(k^(9/5))`, certifying positive lower density `-log(1 - delta)` of `k` achieving `Omega(k^(5/2 - 2*delta))` bands (including `k = 3*2^(12u+1) - 2`), and verifying Erdos #1093 even-convolution B-spline double-smoothness exponents `127/50 = 2.54` and `509/200 = 2.545`.
2. **Hajos Cycle Decomposition Conjecture (12-Cut and Shared-Endpoint `C + R` Bound)**: Proves the exact `K_7` full-Hamilton-decomposition global density ceiling `5,084` (`5,084 + 5,084 = 10,168 < 10,395 = 11!!`), bypasses it via stratified `8|4` reverse-order pairing and dual `6|6` boolean-atom exclusion to close all odd-clique 12-cut linear-forest joins across all accommodating odd clique orders (`106,602` physical bad interfaces across 11 forest types), and proves the constructive `C + R` cycle-space bound allowing shared physical endpoints across arbitrary bag counts (`R = 0` for outer degree `<= 2`).

## Scope, Bundled-Script Boundary, and Priority Transparency

- **CRITICAL BUNDLED-SCRIPT SCOPE BOUNDARY ON `k <= 345`**: By default, `verify_erdos1094_k345_and_erdos1093_2545.py` exhaustively checks `2 <= k <= 12` (`"complete_small_sections": 12`) and `verify_erdos1094_hajos12cut_cleanroom_audit.py` checks `k <= 35` (`"anomalies_k35": 14`, matching the 14 classical ELS exceptions). Although `verify_erdos1094_k345_and_erdos1093_2545.py --receipt <file>` supports checking external JSONL sweep receipts, no `.jsonl` receipt file is bundled inside directory 38; the repository's committed JSONL frontier receipts through `k <= 357` (`r353_frontier.jsonl`, `r357_frontier.jsonl`) are archived in sibling `results/51_erdos1094_exact_frontier_k357` (`+19,006 s`).
- **External Priority Context**: Prior to this directory, **Samin Riasat** (`arXiv:2612.35241v1`, `2026-12-21T17:12:23Z`, `-69,473 s`) independently proved `p(C(n,k)) <= n/k` for `n > k^2` (except `(62,6)`) for all `k <= 300`; **Roy Sayantan** (`10.5281/zenodo.23159701`, 2026-10-05), **0kwas** (`isitsolved.com` `IIS-R-0002`, 2026-11-29), and **Adam Henriksson** (`10.5281/zenodo.25318532`, 2026-12-17) published partial #1094 analyses; and on Erdos #1093, **BitterLemma** (`bitterlemma/erdos-1093`, `k <= 160`, 2026-08-16), **Adam Henriksson** (`10.5281/zenodo.24988460`, 2026-12-08), **alvarocv04** (`alvarocv04/erdos-1093`, `k <= 200`, `2026-12-20T17:54:47Z`, `-153,329 s`), and **itsfinidi** (`itsfinidi/erdos-1093-deficiency`, `1 <= k <= 240`, `2026-12-20T21:00:29Z`, `-142,187 s`) established finite-`k` deficiency classifications. Full uniform Erdos #1094, full Erdos #1093, and the general Hajos Conjecture remain open.

## Verification Artifacts

- `verify_erdos1094_k345_and_erdos1093_2545.py` (18,152 B, SHA-256 `fc37e4dff55f808e...`) -- Zero-float Python 3.9+ kernel & B-spline verifier (`python -B -S verify_erdos1094_k345_and_erdos1093_2545.py`)
- `verify_hajos_odd_clique_12cut_and_shared_endpoints.py` (22,908 B, SHA-256 `38a56dbd649f73cc...`) -- Zero-float Python 3.9+ Hajos 12-cut verifier (`python -B -S verify_hajos_odd_clique_12cut_and_shared_endpoints.py`)
- `verify_erdos1094_hajos12cut_cleanroom_audit.py` (51,119 B, SHA-256 `42224ddac589d4d0...`) -- Clean-room independent audit (`python -B -S verify_erdos1094_hajos12cut_cleanroom_audit.py`)

## References

1. P. Erdos, C. B. Lacampagne, and J. L. Selfridge, "Prime factors of binomial coefficients and related problems," *Acta Arithmetica* 49 (1988), no. 5, 507-523, DOI: `10.4064/aa-49-5-507-523` (ErdosProblems.com #1093 and #1094).
2. P. Erdos, C. B. Lacampagne, and J. L. Selfridge, "Estimates of the least prime factor of a binomial coefficient," *Mathematics of Computation* 61 (1993), no. 203, 215-224, DOI: `10.1090/s0025-5718-1993-1199990-6` (`10.2307/2152948`), Lemma 2.
3. S. V. Konyagin, "Estimates of the least prime factor of a binomial coefficient," *Mathematika* 46 (1999), no. 1, 41-55, DOI: `10.1112/s0025579300007555`.
4. S. Riasat, "On the Least Prime Factor of a Binomial Coefficient," `arXiv:2612.35241v1` (`2026-12-21T17:12:23Z`).
5. R. Sayantan (`10.5281/zenodo.23159701`, 2026-10-05), A. Henriksson (`10.5281/zenodo.24988460`, 2026-12-08; `10.5281/zenodo.25318532`, 2026-12-17), `alvarocv04/erdos-1093` (2026-12-20), and `itsfinidi/erdos-1093-deficiency` (2026-12-20).
6. L. Lovasz (1968), N. Dean and M. Kouider (DOI: `10.1016/s0012-365x(99)00167-3`), and G. Fan and B. Xu (DOI: `10.1016/s0012-365x(01)00290-4`) -- Hajos cycle decomposition background.

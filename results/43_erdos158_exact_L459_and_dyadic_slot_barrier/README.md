# Erdos Problem #158 (B_2[2] Infinite Sidon-Type Sequences): Exact Prefix Frontier L = 459 and Explicit Dyadic Rational Counterexample Barrier

- **Target Problem**: Erdos Problem #158 (liminf |A cap [1,N]| / N^(1/2) = 0 for infinite B_2[2] sequences; classical references: Erdos-Sarkozy-Sos 1994 DOI 10.1006/jnth.1994.1040, Cilleruelo 2000 DOI 10.1006/jcta.1999.3012, Habsieger-Plagne 2016/2018 DOI 10.1080/10586458.2016.1245640)
- **Classification**: Partial Overlap / Verified Frontier Advance & Obstruction (Post-Commit External Audit Reconciled)
- **Formal Verification**: Independent zero-float deterministic Python verifiers & cross-directory clean-room audits
- **Initial Timestamp**: 2026-12-22

## Summary

(1) **Exact Prefix Frontier L = 459**: Certifies the exact unnormalized finite-prefix upper-bound DP `exact_front(460, 141, 50)` (`50,830,998` states visited at runtime, confirming `F459 = 841/298 > 141/50`, extinction at `L = 460`, and exact table SHA-256 `1affef43664fa735...`, audited in `results/44_highdim_poschar_nagata_route4b_and_kotzig_walecki_13m/verify_jc2_e158_kotzig_cleanroom_audit.py`).
(2) **Explicit Dyadic Rational Barrier**: Constructs an explicit separated dyadic rational unit-sum slot model `A*` (`p in {3, 5, 7, 11}`) demonstrating that pure unit-sum / local slot-counting inequalities alone cannot force `liminf = 0` without genuine integer non-divisibility or cross-scale high-block constraints (audited in `results/40_jc2_all_even_endpoints_and_all_integer_double_line_closure/verify_jc2_midpoint_and_e158_cleanroom_audit.py`).

## External Priority & Attribution Reconciliation

Prior external B_2[2] work predating the `2026-12-22T14:31:24Z` commit includes:
- **Rafik Zeraoulia** (`10.5281/zenodo.18452184`, `2026-02-01T23:01:01Z`): computational study of greedy B_2[2] sequences (no exact `L = 459` frontier);
- **Cinna Davis** (`1337isnot1337/solved-conjectures` PR `#1909`, `2026-12-12T18:45:37Z`): uniform power construction and digit restriction for Erdos #158;
- **FarzanAhmedHossain** (`1337isnot1337/solved-conjectures` PR `#2753`, opened `2026-12-22T09:31:48Z`, merged `11:11:43Z`): Lean 4 formalization of the two-representation B_2[2] construction (note: an earlier draft of this README mistakenly attributed PR `#2753` to `teorth/erdosproblems`, where `#2753` does not exist).

## Scope and Honest Boundaries

Both scripts run deterministically with zero floating-point arithmetic. The full asymptotic Erdos #158 conjecture (`liminf |A cap [1,N]| / N^(1/2) = 0`) remains open.

## Verification Artifacts

- `verify_erdos158_exact_L459_prefix_frontier.py` (22,195 B, SHA-256 `62f5eed2b9cd781e...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos158_exact_L459_prefix_frontier.py`)
- `verify_erdos158_dyadic_unit_sum_slot_barrier.py` (18,230 B, SHA-256 `fb16a1fbc6512000...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos158_dyadic_unit_sum_slot_barrier.py`)

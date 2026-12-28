# Vizing Edge-Critical Delta=4 Local Certificates (n >= 9q + 10), JC2 Linear/Quadratic Low-Blocks, and Erdos #889 Historical 41,704-Parent Checkpoint

- **Target Problem**: Vizing's Independence Conjecture (Delta = 4; citing BCGS 2000 DOI 10.1112/S0024609399006645, Woodall 2011 DOI 10.1002/jgt.20493, Luo-Zhao 2011 DOI 10.1002/jgt.20552, Cao-Chen-Jing-Shan 2022 DOI 10.1002/jgt.22825, Wu-Peng DOI 10.5281/zenodo.25060045); 2D Jacobian Conjecture GGV Slice (Guccione-Guccione-Valqui 2017 DOI 10.1016/j.jalgebra.2016.08.039, arXiv:1401.1784); Erdos-Selfridge Problem #889 (Erdos-Selfridge 1967, Ill. J. Math. 11, 428-430)
- **Classification**: Internal Overlap / Historical Checkpoint & Verified Sub-Track Advances (Post-Commit Forensic Audit Reconciled)
- **Formal Verification**: Independent zero-float deterministic Python verifiers & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) **Vizing Delta = 4 (`n >= 9q + 10`, equivalently `9|I| <= 5n - 5`)**: Certifies `1,060` zero-exception local cores (`r = 1..5`) and `12`-word 4-color local cap certificates supporting `n >= 9q + 10` (algebraically equivalent to `9|I| <= 5n - 5`, since `n = |I| + |T|` and `q = |I| - |T| = 2|I| - n`) for connected **Delta = 4 edge-chromatic-critical graphs** (allowing vertices of degrees 2 and 3 per Vizing's Adjacency Lemma) with `q > 0`. Corrections vs earlier README draft: a 4-regular graph always satisfies `4|I| <= 4|T| => q <= 0` (making "4-regular with q > 0" vacuous), and `9|I| <= 5n - 4` corresponds to `n >= 9q + 8`, not `9q + 10`. The script verifies the finite local core/cap certificates rather than the global discharging reduction; this bound is superseded by `n >= 9q + 12` (`9|I| <= 5n - 6`) in `results/50_*`.
(2) **2D Jacobian Conjecture (GGV Slice)**: Net-new content here covers nonzero linear low-blocks `B = b*t` (`4b^2 = 3`) for even `q >= 4` and odd `q = 3..2500`, plus unique zero-high-block solutions for general quadratic low-blocks at `q = d >= 4`. **Chronological-inversion disclosure**: this directory was committed out of order (`e54b2490`, `+4,934 s` after `6fb70c3d`), so the bundled `B = 0, q = 14, d = 28` and even `q = 2..30` checks are already superseded unconditionally for ALL `B = 0, q >= 2, d <= 2q` by `results/40_jc2_all_even_endpoints_and_all_integer_double_line_closure`.
(3) **Erdos #889 (Historical Intermediate Checkpoint `45,724 -> 41,704`)**: Certifies the intermediate `gcd = 3, J_w = 81` parent-table reduction (`417` matrices, `150` primes) from `45,724` to `41,704` parents. **Chronological-inversion & conditionality disclosure**: this reduction is strictly **conditional** on the inherited `A(7,7,7)` 40-start framework and finite height box (as printed verbatim by the verifier stdout), and is an archived historical bridge already superseded by `results/42_*` (`41,704 -> 39,264`, committed `-4,934 s` earlier) and `results/48_*` (`39,264 -> 34,028`, co-committed at `0 s`). Prior external partial #889 work includes Yi Yu (`10.5281/zenodo.24702131`, `24739112`) and Santibanez-Leal (`23874520`, `24358296`).

## Scope and Honest Boundaries

All four scripts run deterministically with exact integer/rational arithmetic (zero floating-point arithmetic; note `verify_erdos889_41704_parents_and_gcd3_j81.py` uses two exact `Fraction` `/` operators at lines 324-325 and `verify_vizing_d4_jc2_e889_cleanroom_audit.py` is a legacy script retaining a shebang and two section-sign comment symbols). The full Vizing, Erdos #889, and 2D Jacobian conjectures remain open.

## Verification Artifacts

- `verify_erdos889_41704_parents_and_gcd3_j81.py` (1,408,881 B, SHA-256 `122e91ea284ff9df...`) - Deterministic exact-arithmetic Python 3.9+ verifier (`python -B -S verify_erdos889_41704_parents_and_gcd3_j81.py`)
- `verify_vizing_delta4_n_ge_9q10.py` (12,181 B, SHA-256 `ae3f9e5bef72303c...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_vizing_delta4_n_ge_9q10.py`)
- `verify_jc2_even_critical_2_30_and_odd_2500.py` (26,166 B, SHA-256 `a726c9206e41bea1...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_even_critical_2_30_and_odd_2500.py`)
- `verify_vizing_d4_jc2_e889_cleanroom_audit.py` (142,567 B, SHA-256 `b4f217df8429d464...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_vizing_d4_jc2_e889_cleanroom_audit.py`)

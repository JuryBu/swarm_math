# 2D Jacobian Conjecture GGV Slice: All-Integer Supercritical r = 1 Elimination & Uniform Linear Low-Block v_2(b) > 2 (Plus Archival Erdos #700 / Chung OP2 Red-Team Audit)

- **Target Problem**: 2D Jacobian Conjecture GGV Necessary-Equation Slice (Supercritical d = 2q + 1 & Linear Low-Blocks B = b*t; Valqui-Guccione-Guccione 2017 DOI 10.1016/j.jalgebra.2016.08.039, arXiv:1401.1784; GGHV arXiv:2204.14178); bundled archival audit of Erdos #700 (Erdos-Szekeres 1978) and Chan-Liang Chung arXiv:2612.11603v1 Section 5 Open Problem 2
- **Classification**: Partial Overlap (JC2 Component Externally Clear; Bundled Erdos #700 Partial Overlap / Chung OP2 Externally Preempted; Post-Commit Audit Reconciled)
- **Formal Verification**: Independent zero-float deterministic Python verifiers & archival red-team audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) **JC2 Supercritical `d = 2q + 1` Depth `r = 1` Elimination**: Proves at the paper level that `r = 1` is impossible for every integer `q >= 2` via mod-4 exponent splitting and full-layer coupling (forcing supercritical candidates to `r > 1`), and establishes the uniform `(q, d)`-independent linear low-block 2-adic exclusion zone `v_2(b) > 2`. The companion script `verify_jc2_supercritical_r1_and_v2b_gt_2.py` algebraically spot-checks these identities on the finite test grid `q in 2..12` and `b in {0, 8, -24}`.
(2) **Archival Red-Team Audit (`verify_jc2_r1_and_e700_carry_automaton_cleanroom_audit.py`)**: Independently verifies the JC2 `r = 1` and `v_2(b) > 2` checks (`"target1_jc2_r1_verdict": "ALL_INDEPENDENT_CHECKS_PASS"`), AND preserves the historical red-team audit of the pre-patch Erdos #700 / Chung OP2 draft (hence its verbatim stdout `"target2_e700_reproof_verdict": "NEEDS_PATCH"`), which caught the `R = 6, q = 17` (`f(102) = 3`) exception, discovered the minimal `R = 126` carry-drop prime-free counterexample `r = 5,583` (`e = 4`) via a 0-1 BFS carry automaton, and flagged `@loning`'s prior resolution of Chung OP2a (subsequently reflected in `results/39_*`, committed `-4,934 s` earlier in `6fb70c3d`).

## External Priority & Preemption Reconciliation

- **JC2 Supercritical `r = 1` & `v_2(b) > 2`**: Externally clear (`0` prior collisions).
- **Erdos Problem #700 (Partial Overlap)**: Prior external work predating `2026-12-22T15:53:38Z` includes Yi Yu (`10.5281/zenodo.24733426`, `2026-12-01`), Adam Tresmontant (`erdosproblemaday.com`, `2026-11-22`), **Jonathan Agustin** (`10.5281/zenodo.25118987`, concept `25105216`, `2026-12-12T11:08:12Z`, who already classified `f(6r)` including `f(78) = 2, f(102) = 3` and proved sufficient `M_R` while disclaiming minimality, with `0` hits on `R = 126, r = 5,583`), and **Ethan Cowan** (`ecowan/erdos-700-lean`, `2026-12-17T05:11:11Z`).
- **Chan-Liang Chung (`arXiv:2612.11603v1`, `2026-12-07T18:08:45Z`) Section 5 Open Problem 2 (Externally Preempted -- Non-Priority)**: Part (2a) was resolved prior to this archive by **`@loning / TrureTuring`** (`the-omega-institute/trureturing@04381bab`, `2026-12-08T15:09:51Z`; `lean4human/L4H-20261208-161223-48EC`, `16:12:26Z`), and Part (2b) (`delta_q(n) <= 2`) was refuted prior to this archive by **Zixuan He** (`WRS-P008139-v1`, `2026-12-12`, 5-bit infinite family achieving excess 3). No priority is claimed on Chung OP2.

## Scope and Honest Boundaries

Both scripts run deterministically with zero floating-point arithmetic. The JC2 result applies strictly to the GGV necessary-equation slice, and the verifier spot-checks finite grids `q in 2..12`. Full 2D Jacobian Conjecture and Erdos #700 remain open.

## Verification Artifacts

- `verify_jc2_supercritical_r1_and_v2b_gt_2.py` (8,845 B, SHA-256 `1ec29feb527908a8...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_supercritical_r1_and_v2b_gt_2.py`)
- `verify_jc2_r1_and_e700_carry_automaton_cleanroom_audit.py` (53,814 B, SHA-256 `5eb6674025e115da...`) - Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_r1_and_e700_carry_automaton_cleanroom_audit.py`)

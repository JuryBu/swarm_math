# Erdos-Selfridge #889 (4-Start High-Height Cover & 40-Start 7-Class Bridge) and Erdos #158 (Infinite B_2[2] Short-Difference Dispersion & Model Barrier)

- **Target Problems**: Erdos-Selfridge Problem #889 (4-Start Cover & 40-Start 7-Class Bridge); Erdos-Sarkozy-Sos Problem #158 (Infinite B_2[2] Sets, liminf A(x)/sqrt(x) = 0)
- **Audit Classification**: PARTIAL_OVERLAP (prior external work on Erdos #158 sqrt(6) - 2 construction and prefix box restriction in `1337isnot1337/solved-conjectures` PR #1909 at -834,038 s and Lean 4 formalization commit 462ce7ac / PR #2753 at -3,292 s; all four structural theorems here and all Erdos #889 results are net-new)
- **Formal Verification**: Independent zero-float deterministic Python 3.9+ verifiers & clean-room independent audit
- **Initial Commit Timestamp (UTC)**: 2026-12-22T10:26:15Z (1797935175)

## Summary

1. **Erdos-Selfridge Problem #889**: Establishes a proved high-height 4-start cover with exact residual characterization per finite prime palette, and equips all seven surviving 40-start residue classes mod 223,092,870 (extending `results/25_*` and `results/26_*` across `(10^1200, 10^2400]`) with an unconditional height-independent common-exponent test (57/57 production source mutations killed).
2. **Erdos Problem #158 (Infinite B_2[2] Sets)**: Proves that positive lower square-root density forces large short-difference multiplicity even after adaptively stripping popular differences, eliminates all finite unions of Sidon sets while constructing infinite non-finitely-Sidon-colorable B_2[2] examples, and gives a modular slope-transition counterexample proving sharpness of the exponent sqrt(6) - 2 in the relaxed double-label deletion model.
3. **External Priority Disclosure on Erdos #158 (`1337isnot1337/solved-conjectures`)**:
   - In `1337isnot1337/solved-conjectures` (Issue `#1136`, 2026-11-28T16:19:47Z, `delta_sec = -2,052,388 s`), Cinna Davis (PR `#1909`, commit `7ba10fca0da5`, 2026-12-12T18:45:37Z, `delta_sec = -834,038 s`, `results/erdos-158-two-representations/{power.md,boxes.md}`) previously constructed an infinite integer B_2[2] set with `x^(sqrt(6)-2) * exp(-C * sqrt(log x)) <= A(x) <= x^(sqrt(6)-2)` and proved a prefix-cut mutual-information box restriction on any `A(x) >= c * sqrt(x)`.
   - Commit `462ce7ac1da4` (PR `#2753`, 2026-12-22T09:31:23Z, `delta_sec = -3,292 s`, 54m52s before this directory's initial commit) formalized that integer B_2[2] exponent-`sqrt(6)-2` construction (`Erdos158TwoRepresentations.exists_two_representation_set`) and Theorem 1 of `boxes.md` (`Boxes.lean`) in Lean 4 using standard axioms only. (An earlier computational greedy-B_2[2] note also exists at `10.5281/zenodo.18452184`, 2026-02-01.)
   - This directory does NOT claim priority for the `sqrt(6) - 2` integer B_2[2] construction or the `boxes.md` mutual-information theorem; its distinct contributions are adaptive popular-difference-stripping short-difference dispersion, elimination of all finite unions of Sidon sets, non-finitely-Sidon-colorable infinite B_2[2] sets, and the relaxed double-label deletion barrier.

## Primary & Secondary References

- P. Erdos and J. L. Selfridge, "Some problems on the prime factors of consecutive integers," *Illinois J. Math.* 11(3):428-430 (1967), DOI: `10.1215/ijm/1256054564` (Erdos Problem #889).
- P. Erdos, A. Sarkozy, and V. T. Sos, "On Sum Sets of Sidon Sets, 1.," *J. Number Theory* 47(3):329-347 (1994), DOI: `10.1006/jnth.1994.1040` (Problem 9, pp. 346-347; Erdos Problem #158).
- Cinna Davis and Claude, `1337isnot1337/solved-conjectures`, Issue `#1136`, PR `#1909` (`7ba10fca0da5`, 2026-12-12T18:45:37Z), and PR `#2753` (`462ce7ac1da4`, 2026-12-22T09:31:23Z, `lean/Conjectures/Erdos158TwoRepresentations.lean`).

## Scope and Honest Boundaries

All four scripts run deterministically with zero floating-point arithmetic and zero `ast.Div` (`engine_erdos158_b22_block.py` is loaded by `verify_erdos158_b22_dispersion_and_barriers.py` and supports `--smoke`; subsequent intra-repo advances appear in Dirs 34, 42, 43, 45, 48, 49, and 50). Full Erdos #889 and full Erdos #158 remain open.

## Verification Artifacts

- `verify_erdos889_4start_and_40start_bridge.py` (18,707 B, SHA-256 `6b59188fdb034ec1...`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_erdos889_4start_and_40start_bridge.py`)
- `verify_erdos158_b22_dispersion_and_barriers.py` (23,262 B, SHA-256 `efa2354ebef06e61...`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_erdos158_b22_dispersion_and_barriers.py`)
- `engine_erdos158_b22_block.py` (11,652 B, SHA-256 `a6f4190307a8754e...`) -- Zero-float deterministic Python 3.9+ engine (`python3 -B -S engine_erdos158_b22_block.py --smoke`)
- `verify_erdos889_158_cleanroom_audit.py` (53,293 B, SHA-256 `0f90e3c32ba20543...`) -- Zero-float clean-room Python 3.9+ audit (`python3 -B -S verify_erdos889_158_cleanroom_audit.py`, 36/36 mutations)

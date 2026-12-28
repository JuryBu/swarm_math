# Two-Dimensional Jacobian Conjecture (Guccione-Guccione-Valqui Slice): Zero-Low-Block Reductions (Modulo Critical Point q = 14, d = 28 Closed in Dir 45) and Linear Low-Block Macaulay Bounds

- **Target Problem**: Two-Dimensional Jacobian Conjecture (Guccione-Guccione-Valqui Two-Block Obstruction System: Zero-Low-Block `B = 0, d <= 2q` Slice and Linear Low-Block `B = b*t` Macaulay Bounds)
- **Classification**: Partial Structural Reductions & Cross-Directory Clean-Room Audits (Critical Point `B = 0, q = 14, d = 28` Deferred to Sibling Dir 45)
- **External Priority Status**: INTERNAL_OVERLAP (Zero external preemption of the GGV `B = 0` reductions; direct scope correction required against sibling `Dir 45` at `+4,934 s`)
- **Initial Commit Timestamp**: 2026-12-22T14:31:24Z (commit `6fb70c3d31e50c17682e6a8d61a5e01f502e992c`)

## Summary

1. **Zero-Low-Block (`B = 0, d <= 2q`) GGV Reductions**: Combines first-Newton-edge reweighting on even endpoints `d = 2q - 1` (`verify_jc2_all_even_endpoints_and_finite_projection.py`, testing critical batch `q in {6,10,12,18,20,24,26,28,30}` and mixed-prime projections `3 <= q <= 50`), midpoint valuation chains `j_k = 2q - q/2^k` (`verify_jc2_midpoint_chain_and_macaulay_bounds.py`), and `F_4` Gauss parity / shallow-floor checks (`verify_jc2_all_integer_zero_lowblock_d_le_2q_closure.py`, testing dyadic `q = 2^e` chains and odd `q` shallow floors for `3 <= q <= 111`).
2. **Supercritical `r < 1` and Linear Low-Block (`B = b*t`) Bounds**: Eliminates `r < 1` on `d = 2q + 1`, establishes finite Bezout projection (`<= 2^N`) and weighted Macaulay resultant factor-stripping for linear low-blocks `B = b*t`, and bounds root multiplicity `<= 2` on the special odd family.

## Scope Correction (`q = 14, d = 28`) and Cross-Directory Audit Bundling

- **CRITICAL SCOPE CORRECTION**: Earlier prose in this directory overstated unconditional closure across *all* integer `q >= 2` and `d <= 2q` in isolation. In the bundled scripts here, `verify_jc2_all_even_endpoints_and_finite_projection.py` (line 543) omits `q = 14`, and `verify_jc2_all_integer_zero_lowblock_d_le_2q_closure.py` skips even `q` at `d = 2q` (`if d == 2*q and not q%2: continue`); the critical even case `(B = 0, q = 14, d = 28)` is closed separately via quadratic residue-field double blowup in sibling `results/45_vizing_delta4_9q10_jc2_even_critical_and_erdos889_41704` (`+4,934 s`, commit `e54b249013`). Supercritical `d >= 2q + 1` (`r >= 1`), general non-zero low-blocks `B != 0`, and the full 2D Jacobian Conjecture remain open.
- **Bundled Cross-Directory Audits & Hygiene Note**: This directory also archives `verify_jc2_midpoint_and_e158_cleanroom_audit.py` (jointly auditing JC2 midpoint chains and sibling `Dir 43` Erdos #158 dyadic barriers) and `verify_jc2_vizing_erdos889_cleanroom_audit.py` (jointly auditing JC2, sibling `Dir 41` Vizing tight-32 A/C/B2, and sibling `Dir 42` Erdos #889 `39,264` reduction); those two audit files retain legacy `#!/usr/bin/env python3` lines.

## Verification Artifacts

- `verify_jc2_all_even_endpoints_and_finite_projection.py` (18,625 B, SHA-256 `e414cee6494357ee...`) -- Zero-float Python 3.9+ verifier (`python -B -S verify_jc2_all_even_endpoints_and_finite_projection.py`)
- `verify_jc2_midpoint_chain_and_macaulay_bounds.py` (15,404 B, SHA-256 `f980c534b212faf4...`) -- Zero-float Python 3.9+ verifier (`python -B -S verify_jc2_midpoint_chain_and_macaulay_bounds.py`)
- `verify_jc2_all_integer_zero_lowblock_d_le_2q_closure.py` (12,246 B, SHA-256 `5d558e80c2ea31dc...`) -- Zero-float Python 3.9+ verifier (`python -B -S verify_jc2_all_integer_zero_lowblock_d_le_2q_closure.py`)
- `verify_jc2_midpoint_and_e158_cleanroom_audit.py` (60,074 B, SHA-256 `e690bea9260340a5...`) -- Joint JC2 & Erdos #158 clean-room audit (`python -B -S verify_jc2_midpoint_and_e158_cleanroom_audit.py`)
- `verify_jc2_vizing_erdos889_cleanroom_audit.py` (63,528 B, SHA-256 `c79a8142275f043f...`) -- Joint JC2, Vizing (Dir 41) & Erdos #889 (Dir 42) clean-room audit (`python -B -S verify_jc2_vizing_erdos889_cleanroom_audit.py`)

## References

1. O.-H. Keller, "Ganze Cremona-Transformationen," *Monatshefte fur Mathematik und Physik* 47 (1939), 299-306, DOI: `10.1007/BF01695502`.
2. T.-T. Moh, "On the Jacobian conjecture and the configuration of roots," *Journal fur die reine und angewandte Mathematik* 340 (1983), 140-212, DOI: `10.1515/crll.1983.340.140`.
3. J. A. Guccione, J. J. Guccione, and C. Valqui, "The Dixmier Conjecture and the shape of possible counterexamples," *Journal of Algebra* 399 (2014), 581-633, DOI: `10.1016/j.jalgebra.2013.10.011`.
4. C. Valqui, J. A. Guccione, and J. J. Guccione, "On the shape of possible counterexamples to the Jacobian Conjecture," *Journal of Algebra* 471 (2017), 13-74, DOI: `10.1016/j.jalgebra.2016.08.039` (`arXiv:1401.1784v3`).
5. J. A. Guccione, J. J. Guccione, and C. Valqui, "The lower side of the Newton polygon of hypothetical counterexamples to the plane Jacobian conjecture," *Quaestiones Mathematicae* (2026), DOI: `10.2989/16073606.2026.2701437` (`arXiv:1605.09430v2`).
6. F. Santibanez-Leal (`10.5281/zenodo.24358296`, 2026-11-19), D. Kiselev (`10.5281/zenodo.24897336`, 2026-12-07), and `hexagon:2612.06045` (2026-12-22) -- related non-GGV planar Keller / Weyl-pair studies.

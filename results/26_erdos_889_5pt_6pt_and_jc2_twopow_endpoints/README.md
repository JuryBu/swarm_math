# Erdos-Selfridge #889 (Exact 6-Start & 5-Start 3-Vote Window Closures) and JC2 All Power-of-Two Even Endpoints (q = 2^e, e >= 3)

- **Target Problems**: Erdos-Selfridge Problem #889 (5-Start & 6-Start 3-Vote Windows); Two-Dimensional Jacobian Conjecture (GGV Zero-Low-Block Slice B = 0, q = 2^e at d = 2q - 1 and r > 1 at d = 2q)
- **Audit Classification**: INTERNAL_OVERLAP (0/14 external overlaps at initial commit 4fbb8e8d2d54, 2026-12-22T10:26:15Z; internally re-covers and extends `results/25_erdos_889_7pt_8pt_closure_and_jc2_q16` committed at -5,405 s, and is later subsumed on B = 0 by `results/40_jc2_all_even_endpoints_and_all_integer_double_line_closure` at +14,709 s)
- **Formal Verification**: Independent zero-float deterministic Python 3.9+ verifiers & clean-room independent audit
- **Initial Commit Timestamp (UTC)**: 2026-12-22T10:26:15Z (1797935175)

## Summary

1. **Erdos-Selfridge Problem #889**: Sharpens the unconditional 3-vote window max_{0 <= j < w} v_0(n + j) >= 3 from width w = 7 down to:
   - exact **6-start** closure for all integers n >= 214 with lag k <= 384 (tight barrier n = 213, since v_0(m) = 2 across [213..218] and v_0(219) >= 3); and
   - exact **5-start** closure for all integers n >= 4,373 with lag k <= 385 (tight barrier n = 4,372, since v_0(4371) >= 3, v_0(m) = 2 across [4372..4376], and v_0(4377) >= 3),
   relying on the published von Kanel-Matschke 23-smooth S-unit height bound C = 6,313,843,404 and explicit Matveev/finite certificates (also advancing the 40-start 7-class height verification through 10^1200).
2. **Two-Dimensional Jacobian Conjecture (GGV Zero-Low-Block Slice B = 0)**: Introduces the factorial leading-term clock modulo full leading groups to unconditionally eliminate ALL power-of-two even endpoints q = 2^e (e >= 3) at d = 2q - 1 and all r > 1 branches at d = 2q, together with explicit collision exclusions at non-power-of-two q = 20, 24, 48.
3. **Clean-Room Certification**: Both advances passed zero-code-sharing clean-room independent audit with 0 critical/major defects.

## Primary & Secondary References

- P. Erdos and J. L. Selfridge, "Some problems on the prime factors of consecutive integers," *Illinois J. Math.* 11(3):428-430 (1967), DOI: `10.1215/ijm/1256054564` (Erdos Problem #889).
- R. von Kanel and B. Matschke, "Solving S-unit, Mordell, Thue, Thue-Mahler and Generalized Ramanujan-Nagell Equations via the Shimura-Taniyama Conjecture," *Mem. Amer. Math. Soc.* 286(1419) (2023), DOI: `10.1090/memo/1419`, `arXiv:1605.06079` (23-smooth S-unit max c = 6,313,843,404).
- E. M. Matveev, "An explicit lower bound for a homogeneous rational linear form in the logarithms of algebraic numbers. II," *Izv. Math.* 64(6):1217-1269 (2000), DOI: `10.1070/im2000v064n06ABEH000314`.
- O.-H. Keller, *Monatsh. Math. Phys.* 47:299-306 (1939), DOI: `10.1007/BF01695502`; J. A. Guccione, J. J. Guccione, and C. Valqui, *J. Algebra* 471:13-74 (2017), DOI: `10.1016/j.jalgebra.2016.08.039`, `arXiv:1401.1784`.

## Scope and Intra-Repo Overlap Boundaries

- **Intra-repo overlap (`delta_sec = -5,405 s`)**: Re-covers `q = 8, 16` (`e = 3, 4` of `q = 2^e`), the `n >= 214` / `n >= 4,373` sub-ranges of the 7/8-start windows, and the 40-start `mod 223,092,870` base classes from `results/25_erdos_889_7pt_8pt_closure_and_jc2_q16`; pairs simultaneously (`delta_sec = 0 s`) with `results/27_erdos_889_4pt_40pt_and_erdos_158_b22` (`(10^1200, 10^2400]` 40-start bridge) and `results/30_jc2_15_odd_parts_and_kotzig_dihedral_obstruction` (`q = 2^e`, `r = 1` shallow slit); and is later subsumed on B = 0 by `results/40_jc2_all_even_endpoints_and_all_integer_double_line_closure` (`+14,709 s`).
- All three scripts run deterministically with zero IEEE-754 floats (`verify_jc2_twopow_even_endpoints_and_d2q.py` uses exact `fractions.Fraction` division; `verify_erdos889_jc2_twopow_cleanroom_audit.py` has zero `ast.Div`). Pointwise v_0(n) -> infinity (full Erdos #889) and the 2D Jacobian Conjecture remain open.

## Verification Artifacts

- `verify_erdos889_5start_6start_closure.py` (30,452 B, SHA-256 `c5af46bfd3103635...`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_erdos889_5start_6start_closure.py`, ~103s)
- `verify_jc2_twopow_even_endpoints_and_d2q.py` (27,855 B, SHA-256 `68b02a658a92d6e4...`) -- Zero-float exact-rational Python 3.9+ verifier (`python3 -B -S verify_jc2_twopow_even_endpoints_and_d2q.py`, ~36s)
- `verify_erdos889_jc2_twopow_cleanroom_audit.py` (88,154 B, SHA-256 `16973a67ad42be21...`) -- Zero-float zero-Div clean-room Python 3.9+ audit (`python3 -B -S verify_erdos889_jc2_twopow_cleanroom_audit.py`)

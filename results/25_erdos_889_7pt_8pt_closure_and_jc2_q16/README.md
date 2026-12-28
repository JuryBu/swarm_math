# Erdos-Selfridge #889 (Unconditional 7-Start & 8-Start 3-Vote Closures + 40-Start Class Closure) and JC2 Even-Endpoint Closure through q = 16

- **Target Problems**: Erdos-Selfridge Problem #889 (v_0(n) -> infinity); Two-Dimensional Jacobian Conjecture (GGV Zero-Low-Block Slice B = 0, Even Endpoints q = 2..16 & Critical Line d = 2q)
- **Audit Classification**: CLEAN (0/14 external overlaps at initial commit 16078415585a, 2026-12-22T08:56:10Z; advances intra-repo Dirs 14/22 and is later extended by Dirs 26 and 40)
- **Formal Verification**: Independent zero-float deterministic Python 3.9+ verifiers & two clean-room audits
- **Initial Commit Timestamp (UTC)**: 2026-12-22T08:56:10Z (1797929770)

## Summary

1. **Erdos-Selfridge Problem #889**: For v(m, k) = |{p prime : p | (m + k) and p > k}| and v_0(m) = max_{k >= 0} v(m, k), a w-start 3-vote window at n holds when max_{0 <= j < w} v_0(n + j) >= 3. Because v_0(210) >= 4, v_0(m) = 2 for all m in [211..218], and v_0(219) >= 3, n = 211 (width 8) and n = 212 (width 7) are exact tight barriers. This bundle unconditionally closes:
   - the full 8-start 3-vote window for all integers n >= 212 (tight barrier n = 211);
   - the full 7-start 3-vote window for all integers n >= 213 with lag k <= 383 (tight barrier n = 212; 54,780 -> 76 -> 8 -> 0 phase reduction), using the published von Kanel-Matschke 23-smooth S-unit height bound C = 6,313,843,404 (attained at 1,446,484,375 + 4,867,359,029 = 6,313,843,404 for rad(abc) | 223,092,870) and explicit Matveev linear-form-in-logarithms certificates;
   - the 40-start 4-vote square class 24,272,431 mod 223,092,870 completely, with explicit Matveev height certificates on the remaining 7 survivor classes; and
   - a growing-palette saturated-column sufficiency theorem with Y(n) = floor(log log log n / (8 * 3^r)).
2. **Two-Dimensional Jacobian Conjecture (GGV Zero-Low-Block Slice B = 0)**: On the Guccione-Guccione-Valqui canonical zero-low-block slice B = 0 (d = 2q - 1 and d = 2q), eliminates even-q mod-4 pole clocks and even-pole trinomial tops, and establishes a 12-row positive-weight Gauss valuation yielding an O(q log q) quasilinear pole upper bound (q = 16: lower > 43 vs upper = 34) that unconditionally closes q = 16 (completing even endpoints q = 2, 4, ..., 16 on B = 0) together with odd true-top trinomial negative-resonance spheres.
3. **Clean-Room Certification**: Passed two independent clean-room audits with 0 critical/major defects (33/33 and 32/32 destructive source-mutation controls).

## Primary & Secondary References

- P. Erdos and J. L. Selfridge, "Some problems on the prime factors of consecutive integers," *Illinois J. Math.* 11(3):428-430 (1967), DOI: `10.1215/ijm/1256054564` (Erdos Problem #889; OEIS A401013, A401014).
- R. von Kanel and B. Matschke, "Solving S-unit, Mordell, Thue, Thue-Mahler and Generalized Ramanujan-Nagell Equations via the Shimura-Taniyama Conjecture," *Mem. Amer. Math. Soc.* 286(1419) (2023), DOI: `10.1090/memo/1419`, `arXiv:1605.06079`; dataset `bmatschke/solving-classical-diophantine-equations` (`solutions_2_3_5_7_11_13_17_19_23.txt`, 8,828 triples, max c = 6,313,843,404).
- E. M. Matveev, "An explicit lower bound for a homogeneous rational linear form in the logarithms of algebraic numbers. II," *Izv. Math.* 64(6):1217-1269 (2000), DOI: `10.1070/im2000v064n06ABEH000314`.
- O.-H. Keller, "Ganze Cremona-Transformationen," *Monatsh. Math. Phys.* 47:299-306 (1939), DOI: `10.1007/BF01695502`.
- J. A. Guccione, J. J. Guccione, and C. Valqui, "On the shape of possible counterexamples to the Jacobian Conjecture," *J. Algebra* 471:13-74 (2017), DOI: `10.1016/j.jalgebra.2016.08.039`, `arXiv:1401.1784`.

## Scope, External Context, and Intra-Repo Lineage

- All seven scripts run deterministically with zero IEEE-754 floating-point arithmetic (`fractions.Fraction` exact division is used in four JC2 scripts); `C = 6,313,843,404` is imported as a fixed constant from von Kanel-Matschke's published 23-smooth S-unit table.
- Pointwise divergence v_0(n) -> infinity for all integers (full Erdos #889) and the planar 2D Jacobian Conjecture remain open (while dimensions n >= 3 were disproved externally in July 2026 by L. Alpoge). External #889 results on 1-vote exceptions (`IIS-C-7163`, `zenodo.24702130`, `KitaKen1/erdos-889-capital-v1-finite`, post-commit `FGK666/erdos-889-v1-finite` and `davidbp87-droid/erdos-889-v0-ge4-census`) and GGHV `(72, 108)` studies (`arXiv:2612.35861v1`, `zenodo.23023489`) address disjoint subproblems.
- Intra-repo progression: advances `results/14_jc2_complex_trinomials_and_quadrinomials` (odd q = W + 1) and `results/22_erdos_889_single_saturated_column_and_jc2_audit` (single-column 91.05%), and is subsequently extended by `results/26_erdos_889_5pt_6pt_and_jc2_twopow_endpoints` (+5,405 s: 5/6-start, q = 2^e) and `results/40_jc2_all_even_endpoints_and_all_integer_double_line_closure` (+20,114 s: all q >= 2, d <= 2q on B = 0).

## Verification Artifacts

- `verify_erdos889_8start_closure.py` (19,381 B, SHA-256 `84c81555482ecb8e...`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_erdos889_8start_closure.py`)
- `verify_erdos889_7start_and_40start_closure.py` (20,645 B, SHA-256 `76db89fc13314423...`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_erdos889_7start_and_40start_closure.py`)
- `verify_jc2_even_mod4_clock.py` (13,885 B, SHA-256 `1f8c71e755e1cae9...`) -- Zero-float exact-rational Python 3.9+ verifier (`python3 -B -S verify_jc2_even_mod4_clock.py`)
- `verify_jc2_even_pole_trinomial_top.py` (18,481 B, SHA-256 `d4f9e050e93d7423...`) -- Zero-float exact-rational Python 3.9+ verifier (`python3 -B -S verify_jc2_even_pole_trinomial_top.py`)
- `verify_jc2_q16_and_d2q_quasilinear.py` (15,023 B, SHA-256 `0e0fe9934efcea02...`) -- Zero-float exact-rational Python 3.9+ verifier (`python3 -B -S verify_jc2_q16_and_d2q_quasilinear.py`, ~59s)
- `verify_erdos889_8start_and_jc2_cleanroom_audit.py` (55,534 B, SHA-256 `9bfaa55136854b7c...`) -- Zero-float clean-room Python 3.9+ audit (`python3 -B -S verify_erdos889_8start_and_jc2_cleanroom_audit.py`)
- `verify_erdos889_7start_and_jc2_q16_cleanroom_audit.py` (54,894 B, SHA-256 `0c7b02812630e566...`) -- Zero-float exact-rational clean-room Python 3.9+ audit (`python3 -B -S verify_erdos889_7start_and_jc2_q16_cleanroom_audit.py`)

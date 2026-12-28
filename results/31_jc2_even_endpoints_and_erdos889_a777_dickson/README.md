# JC2 Multi-Odd-Part Even Endpoints and Erdos #889 A(7,7,7) 47,856-Class Closure & Dickson Local-Width Barrier

- **Target Problem**: 2D Jacobian Conjecture (Guccione-Guccione-Valqui Zero-Low-Block Slice B = 0, d = 2q - 1); Erdos-Selfridge Problem #889 (Phase A(7,7,7) Residue Hierarchy & Fixed-Width Dickson Obstruction)
- **Classification**: Verified Partial Advances (INTERNAL_OVERLAP with Same-Commit Dirs 32/33/35 and Superseded on JC2 B = 0 by Dir 40; Clean-Room Certified with Zero Critical/Major Defects)
- **Formal Verification**: Independent zero-float deterministic Python 3.9+ verifiers & clean-room independent audit
- **Initial Timestamp**: 2026-12-22T12:06:35Z (commit a48a3fbcb8d011e458148eaaba6cf830a5b27286)

## Summary

(1) 2D Jacobian Conjecture (Keller 1939; Guccione-Guccione-Valqui canonical slice T = B + t^q U at zero low block B = 0, d = 2q - 1, where 3U(U - 1) = 2P(P + Theta(P) + 1) + 3t): Certifies the 2-adic Artin-Schreier valuation clock across 19 odd parts m in {3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 27, 29, 31, 33, 39, 43, 45, 55} for 2-adic exponent e >= 7 (tested explicitly at e in {2, 3, 6, 7, 9} and q = 16 with 680 pivots), plus two-prime residue-field elimination at (q = 22, d = 43) over (p = 97, g = 18) and (p = 103, g = 76) with 1,771-pivot integral Nakayama lift; (2) Erdos-Selfridge #889 (v_0(n) -> infinity; phase A(7,7,7) corresponding to r in {1, 9699691, 38798761, 58198141} mod M = 223,092,870 with L = M/30 = 7,436,429 and height H = 2^7 * 3^7 * 5^7 = 21,870,000,000): Establishes the 115,200-state -> 47,856-class W = 4 residue reduction and proves that, conditional on Dickson's prime k-tuple conjecture (1904), admissible linear forms mod lcm(1..D) * M prevent any fixed finite column width D >= 1 on the 9-prime palette PS = (2..23) from closing all windows purely by local small-prime divisibility; (3) Passed clean-room audit with 60/60 live destructive source mutations.

## Primary References and Prior External/Internal Work

- O.-H. Keller, "Ganze Cremona-Transformationen", Monatsh. Math. Phys. 47 (1939), 299-306, doi:10.1007/bf01695502.
- H. Bass, E. H. Connell, D. Wright, Bull. Amer. Math. Soc. 7 (1982), 287-330, doi:10.1090/s0273-0979-1982-15032-7; T. T. Moh, J. Reine Angew. Math. 340 (1983), 140-213, doi:10.1515/crll.1983.340.140; R. C. Heitmann, J. Pure Appl. Algebra 64 (1990), 35-72, doi:10.1016/0022-4049(90)90005-3.
- J. A. Guccione, J. J. Guccione, C. Valqui, arXiv:1406.0886v3 (2014/2024), arXiv:1605.09430v2 (2016/2017); C. Valqui, J. A. Guccione, J. J. Guccione, J. Algebra 471 (2017), 13-74, doi:10.1016/j.jalgebra.2016.08.039; J. A. Guccione, J. J. Guccione, R. Horruitiner, C. Valqui, arXiv:2204.14178v1 (2022).
- P. Erdos, J. L. Selfridge, "Some problems on the prime factors of consecutive integers", Illinois J. Math. 11 (1967), 428-430, doi:10.1215/ijm/1256054564; Part II, Proc. Washington State Univ. Conf. Number Theory (1971), 13-21 (Erdos Problem #889; OEIS A401013, A401014).
- L. E. Dickson, "A new extension of Dirichlet's theorem on prime numbers", Messenger of Mathematics 33 (1904), 155-161.
- Related external work: github.com/siqiliu-tsinghua/jc2 (2026-12-22T06:45:29Z / pushed 08:16:07Z, Lean 4 proof of 2D JC up to total degree 404 in characteristic 0); Yi Yu, Zenodo doi:10.5281/zenodo.24702076, 10.5281/zenodo.24702093, 10.5281/zenodo.24702130 (2026-12-01, asymptotic density-one intervals for Erdos #889).
- Intra-repo lineage: Same-commit Dirs 33 and 35 generalize the 19-odd-part list to O(log m) for all odd m >= 3 and reduce 47,856 classes to 47,328 parent cells; Dir 40 (+8,689 s) unconditionally closes all B = 0, q >= 2, d <= 2q even endpoints; Dirs 32, 37, 42, 45, 48, 49 refine the A(7,7,7) hierarchy down to 34,010 cells.

## Scope and Honest Boundaries

All three scripts run deterministically with zero floating-point arithmetic (`verify_jc2_even_endpoints_multi_odd_part.py` uses exact `fractions.Fraction` division on line 366; `verify_jc2_erdos889_a777_cleanroom_audit.py` runs in ~125 s and ~1.16 GiB RSS on Python 3.11). The Dickson fixed-width barrier proves modular admissibility unconditionally and requires Dickson's conjecture to realize simultaneous prime values. The full 2D Jacobian Conjecture and full Erdos #889 remain open.

## Verification Artifacts

- `verify_jc2_even_endpoints_multi_odd_part.py` (25,442 B, SHA-256 `74a34d3d82760aa2...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_even_endpoints_multi_odd_part.py`)
- `verify_erdos889_a777_47856_and_dickson_wall.py` (13,325 B, SHA-256 `1ec627c2fdd9b1f2...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos889_a777_47856_and_dickson_wall.py`)
- `verify_jc2_erdos889_a777_cleanroom_audit.py` (63,442 B, SHA-256 `a2734720b6c3cc7f...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_erdos889_a777_cleanroom_audit.py`)

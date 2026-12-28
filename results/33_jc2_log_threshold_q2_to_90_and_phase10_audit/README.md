# JC2 Squared-Coordinate O(log m) Threshold, Finite Even-Endpoint / Odd-Block Probes & Char-5 Nagata Phase 10 Clean-Room Audit

- **Target Problem**: 2D Jacobian Conjecture (Squared-Coordinate Odd-Part O(log m) Threshold & Selected Even Endpoints / B = b*t Probes); Characteristic-5 Nagata Wildness Phase 10 Audit (extending Shigeru Kuroda, arXiv:2609.14611v2)
- **Classification**: Verified Partial Advances (INTERNAL_OVERLAP with Dir 17 and Same-Commit Dir 35, Superseded on B = 0 Even Endpoints by Dir 40; Clean-Room Certified)
- **Formal Verification**: Independent zero-float deterministic Python 3.9+ verifiers & clean-room independent audits
- **Initial Timestamp**: 2026-12-22T12:06:35Z (commit a48a3fbcb8d011e458148eaaba6cf830a5b27286; identifier sanitization commit a2b9947dce4f69da96e6f40f76b7570f04e4d9a8 at 2026-12-22T17:08:30Z)

## Summary

(1) 2D Jacobian Conjecture (Guccione-Guccione-Valqui canonical slice): Introduces the squared-coordinate difference equation W = (U^2 - V^*)/2, compressing the 2-adic exponent threshold for odd parts m >= 3 from linear O(m) to logarithmic O(log m) (e.g., m = 1025 drops from 74 to 17; lowered further to 16 in same-commit Dir 35), verifies 10 selected even endpoints q in {34, 36, 38, 40, 42, 44, 48, 50, 52, 56} plus finite modular fibres at q in {0, 26, 30} and a mod-127 quadratic probe at critical (q = 22, d = 44), and initiates nonzero linear low-block elimination B = b*t (4b^2 = 3); (2) Independent Clean-Room Audits: Certifies the JC2 squared-coordinate threshold (56/56 mutations) and jointly audits the JC2 finite-endpoint script and Characteristic-5 Nagata Phase 10 Kuroda symbolic theorems (36/36 mutations).

## Primary References and Related Work

- O.-H. Keller, "Ganze Cremona-Transformationen", Monatsh. Math. Phys. 47 (1939), 299-306, doi:10.1007/bf01695502.
- J. A. Guccione, J. J. Guccione, C. Valqui, arXiv:1406.0886v3 (2014/2024), arXiv:1605.09430v2 (2016/2017); C. Valqui, J. A. Guccione, J. J. Guccione, J. Algebra 471 (2017), 13-74, doi:10.1016/j.jalgebra.2016.08.039; J. A. Guccione, J. J. Guccione, R. Horruitiner, C. Valqui, arXiv:1708.07936 (Pro Mathematica 33 (2026), 58-110, doi:10.18800/promathematica.202501.003) and arXiv:2204.14178v1 (2022).
- M. Nagata, On Automorphism Group of k[x,y], Lectures in Math., Dept. of Math., Kyoto Univ., No. 5, Kinokuniya, Tokyo (1972).
- I. P. Shestakov, U. U. Umirbaev, J. Amer. Math. Soc. 17 (2004), 181-196 (doi:10.1090/s0894-0347-03-00438-7) and 197-227 (doi:10.1090/s0894-0347-03-00440-5).
- S. Kuroda, "Nagata's conjecture on a polynomial automorphism in positive characteristic", arXiv:2609.14611v2 (v1 2026-09-13, v2 2026-09-23; proves wildness for char k >= 7, leaving char k in {2, 3, 5} open).
- Related external work: github.com/siqiliu-tsinghua/jc2 (2026-12-22T06:45:29Z / pushed 08:16:07Z, Lean 4 2D JC proof up to degree 404 in char 0).

## Scope and Honest Boundaries

All four scripts run deterministically with zero floating-point arithmetic (`verify_jc2_log_threshold_cleanroom_audit.py` uses exact `fractions.Fraction` `/` operators, zero floats). Directory-slug clarification: despite `q2_to_90` in the directory name, the consecutive `q = 2..90` zero-gap and full `(q = 22, d = 44)` closures are verified in sibling Dir 35 (`results/35_jc2_all_q_2mod4_and_erdos889_47328_parents`), whereas Dir 33 checks `q in {0, 22 (mod 127 probe), 26, 30, 34, 36, 38, 40, 42, 44, 48, 50, 52, 56}` (and Dir 40 later closes all `B = 0, q >= 2, d <= 2q`). Archive path note: `verify_jc2_and_phase10_cleanroom_audit.py` searches `cwd`, `cwd/inbox`, `here`, and `here.parent/inbox` (not `../17_char5_nagata_automorphism_wildness/`), so standalone runs report `"phase10_static_audit": "SYNTHETIC_ONLY"` unless `Char5NagataPhase10Kuroda_Lean4.tar.gz` (357,337 B, SHA-256 `fe4b47cdb0dbafb7...`) from Dir 17 is copied or symlinked into the working directory. The full 2D Jacobian Conjecture and unconditional end-to-end Lean 4 Char-5 Nagata wildness remain open.

## Verification Artifacts

- `verify_jc2_even_endpoints_and_odd_blocks.py` (22,363 B, SHA-256 `f1e3bb03cc7ed401...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_even_endpoints_and_odd_blocks.py`)
- `verify_jc2_squared_coord_log_threshold.py` (20,573 B, SHA-256 `5cdc1967945cb68c...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_squared_coord_log_threshold.py`)
- `verify_jc2_and_phase10_cleanroom_audit.py` (82,808 B, SHA-256 `85ccc89bdfa68d6e...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_and_phase10_cleanroom_audit.py`)
- `verify_jc2_log_threshold_cleanroom_audit.py` (65,283 B, SHA-256 `b696b8fd5753a556...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_log_threshold_cleanroom_audit.py`)

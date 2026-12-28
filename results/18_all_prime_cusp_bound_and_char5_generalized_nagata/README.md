# Finite Algebraic Witnesses & Exact Regressions for All-Prime Toric Cartier (r, s)-Cusp Bounds, Characteristic-5 Generalized Nagata Families F_{h,c}, and All-Dimension / Characteristic-3 Controls

- **Target Problem**: Positive-Characteristic `(r, s)`-Cusp Degree Bounds (all primes `p > 0`, coprime `r, s >= 2`) and Generalized Nagata Automorphisms `F_{h,c}` / `sigma_k` in Characteristic 5
- **Classification**: Finite Algebraic Witnesses & Clean-Room Regression Suite (3 Zero-Float Python 3.9+ Verifiers; Prose Proof Manuscript Not Archived Here)
- **Formal Verification**: 3 zero-float deterministic Python 3.9+ scripts (`python3 -B -S` and `python3 -B -S -O` byte-identical)
- **Initial Timestamp**: 2026-12-22 (`2026-12-22T02:28:50Z`, commit `69f917288ffab76f537100c5e32df8b0178c67da`; updated `2026-12-22T05:57:18Z`, commit `8fcecb4142d8536074957323315264b025856a84`)

## Summary of Bundled Finite Witness Suites

Classical characteristic-0 generalized Shestakov-Umirbaev inequalities and Nagata-type wildness theorems were established by Shestakov and Umirbaev (2004) and Kuroda (2008, 2010), and extended to standard Nagata wildness for `char k >= 7` by Kuroda (`arXiv:2609.14611v2`, 2026). This directory archives three zero-float deterministic Python verification and audit scripts testing finite algebraic instances of the determinant-1 toric Cartier-trace `(r, s)`-cusp mechanism across prime characteristics and generalized Nagata families:
1. **All-Prime `(r, s)`-Cusp & Characteristic-5 `F_{h,c}` / `sigma_k` Witness Suite (`verify_all_prime_cusp_and_char5_sigma_k.py`)**: Tests `96` sharp `(r, s)`-cusp degree evaluations `deg P(f, g) >= (N - (r + s) m) delta + m D >= m [(r s - r - s) delta + D]`, `36` two-frame top-degree Cartier traces (including `p = 2` exterior forms and `p | r`, `p | s`, `p | m` cases), `24` rational `p^e`-denominator cleared traces, `24` generalized Nagata polynomial family cases `F_{h,c}(x, y, z) = (x - 2 y u - h u^2, y + h u, z)` (`Delta_h = h(z) x + y^2`, `u = c(z) Delta_h`, nonconstant `h(z) in K[z]`, nonzero `c(z) in K[z]`, including `sigma_k` with `5 | k` where `d/dz(z^k) = 0` in `char 5`), `144` ordered triples, `971` weak exponent pairs, and `21/21` internal mutations.
2. **Clean-Room Independent Audit (`verify_all_prime_cusp_cleanroom_audit.py`)**: Independent `53,693`-byte clean-room audit testing `F_{p^2}`-valued dual-chart Cartier traces across `p in {2, 3, 5, 7}`, imperfect rational-function field `K = F_p(v)` witnesses, rational value-space convex-hull weight projections, sharp tame boundary controls (`deg_z(h) = 0` or `c = 0`), and `16/16` live destructive source mutations.
3. **All-Dimension Positive-Characteristic Cusp & Characteristic-3 First-Step / Counterexample Regressions (`verify_all_dim_poschar_cusp_and_char3_firststep.py`)**: Executes finite exact regressions across arbitrary-dimension toric Cartier basis decompositions (`72` basis checks, `6` Cartier checks, `3` wall checks, `138` power-series checks, `3` cofactor / `4` lift / `2` lex / `6` Nagata / `9` residual checks) together with `40` characteristic-3 tame counterexample checks on `F = (x + A^2 - B^3, A, B)` (`A = x^18 + x^9 + y`, `B = x^12 + z`). See also sibling directory `results/19_all_pge5_generalized_nagata_frhc`.

## Scope and Honest Boundaries

1. **Finite Algebraic Witnesses vs. General Machine Proof**: As stated explicitly in the script headers (`"Finite algebraic witnesses, not a machine proof of the SU existence theorem"` and `"Exact finite regressions, not a machine proof of the general statements"` / `"OK: finite exact tests; no global wildness claim"`), the three Python files in this directory verify **finite exact algebraic witnesses and regression suites**; no general Lean 4 formalization or written prose manuscript is archived inside this directory.
2. **Dependency on Directory 17**: Deducing unconditional wildness of `F_{h,c}` over arbitrary characteristic-5 fields depends on the characteristic-5 fixed-weight first-move reduction in `results/17_char5_nagata_automorphism_wildness` (whose Lean 4 end-to-end closure track `M4_Complete` currently retains 3 `KurodaBlackbox` hypothesis fields: `h_s5_ternary`, `h_s6_inductive`, `h_s7_weak_su`).
3. **Sharp Tame Boundary & Open Characteristics**: When `deg_z(h) = 0` or `c = 0`, `F_{h,c}` is tame. Wildness of Nagata and generalized Nagata automorphisms in characteristics `2` and `3` remains open.

## References

- I. P. Shestakov and U. U. Umirbaev, *Poisson brackets and two-generated subalgebras of rings of polynomials*, J. Amer. Math. Soc. 17 (2004), 181-196, DOI `10.1090/S0894-0347-03-00438-7`; *The tame and the wild automorphisms of polynomial rings in three variables*, J. Amer. Math. Soc. 17 (2004), 197-227, DOI `10.1090/S0894-0347-03-00440-5`.
- S. Kuroda, *A generalization of the Shestakov-Umirbaev inequality*, J. Math. Soc. Japan 60(2) (2008), 495-510, DOI `10.2969/jmsj/06020495`.
- S. Kuroda, *Shestakov-Umirbaev reductions and Nagata's conjecture on a polynomial automorphism*, Tohoku Math. J. 62(1) (2010), 75-115, DOI `10.2748/tmj/1270041028`.
- S. Kuroda, *Nagata's conjecture on a polynomial automorphism in positive characteristic*, `arXiv:2609.14611v2` (`2026-09-23`).

## Verification Artifacts

- `verify_all_dim_poschar_cusp_and_char3_firststep.py` (15,439 B, SHA-256 `9e3931ed7db5041c12d9b68e7d1a6a4ef26c96ba802c46b1065c9e6da2bb272a`) -- Zero-float deterministic Python 3.9+ finite exact certificate / regression script (`python3 -B -S verify_all_dim_poschar_cusp_and_char3_firststep.py`)
- `verify_all_prime_cusp_and_char5_sigma_k.py` (14,820 B, SHA-256 `5b312241c54f0cc2f21cb9ba21e2aa063a13b9e12b3f2be2bc19e471026633e4`) -- Zero-float deterministic Python 3.9+ finite exact certificate / regression script (`python3 -B -S verify_all_prime_cusp_and_char5_sigma_k.py`)
- `verify_all_prime_cusp_cleanroom_audit.py` (53,693 B, SHA-256 `2500b63d40e3aeaa9b1f702f7d79c323cf317e5e32ca3a42472aa2d02a787df4`) -- Zero-float deterministic Python 3.9+ finite exact certificate / regression script (`python3 -B -S verify_all_prime_cusp_cleanroom_audit.py`)

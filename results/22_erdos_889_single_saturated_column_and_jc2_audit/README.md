# Erdos-Selfridge Problem #889: Mod-30030 Single Saturated Column Finite Residue Certificates and Joint Clean-Room Audit with 2D Jacobian Conjecture (2q > 5W)

- **Target Problem**: Erdos-Selfridge Problem #889 (v_0(n) -> infinity, OEIS A401013/A401014); Two-Dimensional Jacobian Conjecture (2q > 5W 2-Adic Slope-Halving Audit)
- **Classification**: PARTIAL_OVERLAP (Prior External Erdos #889 Density-One and Interval Preprints by Yi Yu 2026-11-30..12-02 and Lean V_1=1 Proof by KitaKen1 2026-09-22 Noted; Same-Commit JC2 Split with Intra-Repo Dir 14)
- **Formal Verification**: Zero-float deterministic Python 3.9+ finite residue-table verifiers and clean-room audit (analytic Bang-Zsigmondy step not mechanically formalized)
- **Initial Timestamp**: 2026-12-22T07:19:14Z (commit `0ae39092d9f2aa6c0d050bf6246c79a9342b31ac`)

## Summary

1. **Erdos-Selfridge Problem #889 Finite Palette Tables**: `verify_erdos889_single_saturated_column.py` computes exact smooth-triangle and residue-class partitions modulo `2310 = 2*3*5*7*11` and modulo `30030 = 2*3*5*7*11*13` (together with finite windows `3:8`, `3:9`, `4:40`, `4:41`, `5:328`, `5:329` and `28` internal source-mutation checks). In the 3-vote mod-30030 table `[8086, 12821, 1345, 5090, 2688]`, direct finite witnesses cover `22252 / 30030 = 11126 / 15015` (`74.0992%`, rounded `74.10%`) for `n >= 13,123`, while adjoining the `5,090` single-saturated-column classes yields `27342 / 30030 = 4557 / 5005` (`91.0489%`, rounded `91.05%`) conditionally under an analytic Bang-Zsigmondy cyclotomic primitive-prime-divisor lift beyond an uncomputed large height.
2. **Joint Clean-Room Independent Audit**: `verify_jc2_2q5w_and_erdos889_cleanroom_audit.py` jointly audits the 2D Jacobian Conjecture `2q > 5W` 2-adic slope-halving reduction and the Erdos #889 mod-2310/mod-30030 finite certificates with `24/24` live destructive source-mutation controls.

## Scope and Honest Boundaries

1. **Finite Certificate vs. Analytic Lift**: Neither Python script mechanically proves Bang-Zsigmondy's primitive prime divisor theorem or computes an explicit numerical height threshold for the `4557 / 5005` (`91.05%`) asymptotic density; only the finite residue partitions and explicit `n >= 13,123` (`11126 / 15015 = 74.10%`) table are machine-certified.
2. **Prior External Works on Erdos #889 (`PARTIAL_OVERLAP`)**: Prior to this commit, Yi Yu deposited four Zenodo preprints (`10.5281/zenodo.24699873` on 2026-11-30 proving a density-one asymptotic for short-shift maxima with growing shift window, `10.5281/zenodo.24702076` and `10.5281/zenodo.24702131` on 2026-12-01, and `10.5281/zenodo.24739113` on 2026-12-02), and `KitaKen1/erdos-889-capital-v1-finite` (2026-09-22) formalized in Lean 4 finiteness of `{n : V_1(n) = 1}` (see also postdated `vzhu08/math-results` / `IIS-C-7163` on 2026-12-27 for the sharp exception bound 330). On JC2, `tomato414941/truth-mines` (2026-12-14) formalized the GGHV degree-pair `(72, 108)` exclusion in Lean 4, distinct from the `2q > 5W` 2-adic band audited here.
3. **Intra-Repository Split (`INTERNAL_OVERLAP`)**: This directory contains no standalone primary `jc2_2q5w` script; the primary verifier (`verify_jc2_2adic_2q_gt_5w_and_double_band.py`) resides in `results/14_jc2_complex_trinomials_and_quadrinomials` (updated in the same commit `0ae39092`, `delta_sec = 0`). Eleven follow-on Erdos #889 directories (`25, 26, 27, 31, 32, 35, 37, 42, 45, 48, 49`) and fifteen JC2 sibling directories exist in this repository. Unconditional pointwise divergence `v_0(n) -> infinity` (full Erdos #889) and the full 2D Jacobian Conjecture remain open.

## Verification Artifacts

- `verify_erdos889_single_saturated_column.py` (`13,886` B, SHA-256 `2f4b7158bd63787f38e02bed403d32d81d5c5a04021a4b335003086331aa26a4`) -- Zero-float deterministic Python 3.9+ finite residue verifier (`python3 -B -S verify_erdos889_single_saturated_column.py`)
- `verify_jc2_2q5w_and_erdos889_cleanroom_audit.py` (`69,196` B, SHA-256 `d418d460812d4b5dd63e291929384cfee95922100f0eacd8a0bb3ae6f8407570`) -- Zero-float deterministic Python 3.9+ clean-room verifier (`python3 -B -S verify_jc2_2q5w_and_erdos889_cleanroom_audit.py`)

## References

1. Paul Erdos and John L. Selfridge, *Some problems on the prime factors of consecutive integers*, Illinois Journal of Mathematics 11(3) (1967), 428-430. https://doi.org/10.1215/ijm/1256054564
2. Thomas F. Bloom, *Erdos Problem #889*, Erdos Problems database (`teorth/erdosproblems`, OEIS A401013 and A401014). https://github.com/teorth/erdosproblems
3. Karl Zsigmondy, *Zur Theorie der Potenzreste*, Monatshefte fur Mathematik und Physik 3(1) (1892), 265-284. https://doi.org/10.1007/bf01692444
4. Yi Yu, *Erdos Problem 889: A Density-One Asymptotic for the Short-Shift Maximum*, Zenodo preprint (2026-11-30). https://doi.org/10.5281/zenodo.24699873
5. Yi Yu, *Erdos Problem 889: A Uniform Interval Estimate for New Prime Divisors* and *Poisson Frequencies for Large Prime Divisors of Neighboring Shifts*, Zenodo preprints (2026-12-01). https://doi.org/10.5281/zenodo.24702076 and https://doi.org/10.5281/zenodo.24702131
6. Ott-Heinrich Keller, *Ganze Cremona-Transformationen*, Monatshefte fur Mathematik und Physik 47(1) (1939), 299-306. https://doi.org/10.1007/bf01695502
7. Tzuong-Tsieng Moh, *On the Jacobian conjecture and the configuration of roots*, Journal fur die reine und angewandte Mathematik 340 (1983), 140-212. https://doi.org/10.1515/crll.1983.340.140
8. Harry Appelgate and Hironori Onishi, *The Jacobian conjecture in two variables*, Journal of Pure and Applied Algebra 37 (1985), 215-227. https://doi.org/10.1016/0022-4049(85)90099-4

# Complete Resolution of Yoshizaki (arXiv:2612.09467v1) Question 4.1 on Non-Degenerate Periodic Integer Continued Fractions (Pure-Init Lean 4.34.1)

> **External Priority & Formal Verification Scope Disclosure**: Prior to commit `70a0a15d7383` (`2026-12-23T19:44:48Z`), an informal 5-page affirmative proof of Hyuga Yoshizaki's Question 4.1 (`arXiv:2612.09467v1`) was published by **Zixuan He** (University of Glasgow), *Nondegenerate one-preperiod integer continued fractions at every admissible period length*, WorldResearchState `WRS-P007864-v1` (PDF compiled `2026-12-12T12:09:47Z`, `-977,701 s` earlier; Zenodo deposit `10.5281/zenodo.25124617` / `25124618` created `2026-12-12T12:50:06Z`, `-975,282 s`, removed `2026-12-18` with HTTP 410). Because `WRS-P007864-v1` contains no proof-assistant formalization (and external GitHub tracker issues `the-omega-institute/trureturing#43032`, `#45305`, `#45318` remain open and unmerged), we claim **no priority on the informal mathematical resolution** while retaining this package as the **first public end-to-end pure-`Init` Lean 4.34.1 machine-verified proof** (`13` modules, `520` constants, `0` external axioms).

- **Target Problem**: Hyuga Yoshizaki, *Pre-period independence of periodic integer continued fraction expansions of sqrt(m)*, `arXiv:2612.09467v1` (6 December 2026), Question 4.1 (whether every positive non-square integer `m` whose square root admits a length-`(N, l)` periodic integer continued fraction expansion also admits a non-degenerate length-`(1, l)` expansion of the same displayed period length `l`, implying `M^*_{1, l} = M^*_{N, l}` for all `N, l >= 1`).
- **Classification**: Open Problem (Complete Unconditional Affirmative Resolution for All Non-Square Integers `m >= 2` and All `N, l >= 1`, Including Formalization of Paper Prerequisites Theorem 1.2 and Theorem 1.4 with ZERO External Black-Box Axioms -- Independent Clean-Room Audit + End-to-End Pure-Init Lean 4.34.1 Machine Verification).
- **Formal Verification**: Self-contained pure-Init Lean 4.34.1 archive (`packages: []`, 13 modules: 12 math modules + root entrypoint, 520 package constants, `forbidden = 0`, using at most `propext` and `Quot.sound`, ZERO `Classical.choice`, ZERO `sorry`, ZERO `._unsafe_rec`, 13/13 `leanchecker` kernel replay, 29/29 physical Lean source mutations rejected at their intended declarations, 2/2 private-axiom canaries rejected, external read-only consumer passed, fake-contract negative control `rc = 1`, native Windows bare CP936 verified `48.19s rc=0 stderr=""`, sentinel `YOSHIZAKI_PICF_Q41_VERIFIED`).

## Main Theorems Certified in Pure-Init Lean 4.34.1

All public theorems are stated directly for actual integer-truncation convergent streams (`PICF.actual_truncation`, allowing finitely many projective infinity truncations) without assuming any external real-number library or unproved convergence criterion:

1. **Exact Convergence-Pell Equivalence (`PICF.converges_implies_pell_pos`, `PICF.pell_pos_implies_converges`)**: A periodic integer continued fraction converges to `+sqrt(m)` if and only if its cycle matrix lies in the positive Pell cone (proved directly via integer wedge-product invariance, height descent outside the same-sign cone, and doubling height growth inside the cone).
2. **Paper Prerequisites Formalized from First Principles (`PICF.theorem_1_2`, `PICF.theorem_1_4`)**:
   - **Theorem 1.2 (`normalizeHead`)**: Bilateral Farey-path shortening and unimodular first-column shear extraction normalize any admissible representation to a single preperiod term of the same period length.
   - **Theorem 1.4 (`shortBase`)**: Complete trace/determinant zero-elimination for short periods `l = 1, 2, 3` (reducing a zero-bearing length-3 cycle to length 1 and triplicating a non-zero single word).
3. **Complete Resolution of Question 4.1 (`PICF.yoshizaki_q4_1_nondegenerate`, `PICF.yoshizaki_q4_1_preperiod_independence`)**: For every non-square integer `m >= 2` and all integers `N >= 1`, `l >= 1`,
   - `InM m N l -> InMStar m 1 l` (every length-`(N, l)` representation of `+sqrt(m)` yields a non-degenerate single-preperiod representation of the exact same period length `l`, constructed via cyclic zero-collapse and a 4-branch non-zero sign-flip lift preserving exact all-phase convergence);
   - Preperiod-length independence across all `N >= 1` by single-step cyclic rotation preserving both matrix and non-degeneracy.
4. **Certified Concrete Witnesses**: Explicit Lean proofs for `[0; overline(2, -1, 3)]` (demonstrating that Pell parameters need not both be positive) and cyclic zero-collapse `[1; overline(-3, 0, 3, 0, 2)] -> +sqrt(2)`.

## Included Files

- `YoshizakiPICFQ41_Lean4.tar.gz` (28,532 B, SHA-256 `9177655ae172ffdcb9d51b0601f0410a9405210e0bc9d51c66f4459409bb5bce`) -- Self-contained pure-Init Lean 4.34.1 verification archive (`tar -xzf YoshizakiPICFQ41_Lean4.tar.gz` then `python -B -S tools/Accept.py`).
- `verify_yoshizaki_q41_lean4.py` (5,591 B, SHA-256 `3eb053f54b9b53bc94ca154bd076641c6aee726619f92888082a50e3848b345d`) -- Zero-float deterministic Python 3.9+ standalone verifier matching the archive's internal checks (`781` words, `441` 4-branch lifts, `189` cyclic collapses, `24` phases, 7 production functions with `16/16` `CheckError`-killed source mutations; `python -B -S verify_yoshizaki_q41_lean4.py`).
- `verify_yoshizaki_q41_cold_audit.py` (12,806 B, SHA-256 `3b2a1981a5f944dc375ac3736f20917fae458188bd87a8195d1089031fb569ad`) -- Independent clean-room Python 3.9+ numerical and structural audit verifier (`python -B -S verify_yoshizaki_q41_cold_audit.py`).

## Native Windows Verification Receipt

- `python -B -S tools/Accept.py` (`PYTHONUTF8=0`, `LEAN_NUM_THREADS=1`, Lean `v4.34.1`, Windows Python 3.9): `48.19s rc=0 stderr=""`, stdout `459 B` (SHA-256 `b71b299d39a9e2b7`), `PRE/POST SHA256SUMS 21/21 bad=0`, `PRIV_HITS=0`, `13/13` `leanchecker` kernel replay, `520` constants (`forbidden=0`), `2/2` private-axiom canaries, `29/29` physical Lean mutations rejected, external read-only consumer passed, fake contract `rc=1`, sentinel `YOSHIZAKI_PICF_Q41_VERIFIED`.
- `verify_yoshizaki_q41_lean4.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `103 B` stdout (SHA-256 `0e3c93d1d6e951f6`), `rc=0`, `stderr=""`.
- `verify_yoshizaki_q41_cold_audit.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `576 B` stdout (SHA-256 `08765693b4a5e6a9`), `rc=0`, `stderr=""`.

## References

1. Hyuga Yoshizaki, *Pre-period independence of periodic integer continued fraction expansions of sqrt(m)*, arXiv:2612.09467v1 [math.NT], 6 December 2026. https://arxiv.org/abs/2612.09467
2. Zixuan He, *Nondegenerate one-preperiod integer continued fractions at every admissible period length*, WorldResearchState `WRS-P007864-v1`, 12 December 2026 (PDF `2026-12-12T12:09:47Z`; Zenodo `10.5281/zenodo.25124618` tombstoned 18 December 2026). https://worldresearchstate.com/research/papers/WRS-P007864/v/1/
3. Alan F. Beardon, Mark Hockman, and Ian Short, *Geodesic continued fractions*, Michigan Mathematical Journal 61(1) (2012), 133-150. https://doi.org/10.1307/mmj/1331222851
4. Alan F. Beardon and Ian Short, *A Geometric Representation of Continued Fractions*, The American Mathematical Monthly 121(5) (2014), 391-402. https://doi.org/10.4169/amer.math.monthly.121.05.391
5. Bradley W. Brock, Noam D. Elkies, and Bruce W. Jordan, *Periodic continued fractions over S-integers in number fields and Skolem's p-adic method*, Acta Arithmetica 197(4) (2021), 379-420. https://doi.org/10.4064/aa191001-7-8
6. Ian Short and Mairi Stanier, *Necessary and sufficient conditions for convergence of integer continued fractions*, Proceedings of the American Mathematical Society 150(2) (2022), 617-631. https://doi.org/10.1090/proc/15574
7. Yoshinori Kanamura and Hyuga Yoshizaki, *Some periodic integer continued fraction expansions of sqrt(m)*, arXiv:2208.08347 [math.NT], 2022. https://arxiv.org/abs/2208.08347

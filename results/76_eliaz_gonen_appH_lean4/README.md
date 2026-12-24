# Kfir Eliaz & Rica Gonen (arXiv:2612.35962v1) Appendix H.1 & H.3 — Complete Pure-Init Lean 4.34.1 Seal

## Target Open Problems
- **Source**: Kfir Eliaz and Rica Gonen, *Combinatorial Auctions with Limited Information* (`arXiv:2612.35962v1`, 21 Dec 2026), **Appendix H.1** (Blind Greedy Mechanism, primary TeX lines 1964–1966) and **Appendix H.3** (Reservation Greedy Mechanism, primary TeX lines 2052–2055).
- **Questions**: Determine the exact degree of strategic manipulability (number of bidders whose reports must be known for a manipulator to have a safe, strictly profitable deviation across all legal completions of the remaining bidders) for the Blind Greedy mechanism (`l = 0`, score equal to bid) and the Reservation Greedy mechanism (under both Reading A and Reading B), across all bidder counts $n$ and item counts $m$.

## Complete Resolution Summary
Completely formalized in a self-contained, zero-custom-axiom pure-`Init` Lean 4.34.1 project (`packages: []`, ZERO `Mathlib`, ZERO `sorry`, ZERO `native_decide`, ZERO `partial`, ZERO `._unsafe_rec`), publicly imported via `import EliazGonen.AppH`. All main theorems quantify over an arbitrary Archimedean ordered field with decidable comparison (`EG.OrderedField K`) and valid bundle-scale laws (`BundleScale K`), strictly enforcing the paper's legal input domain (`ValidTape` and `PaperCompletion`, with both truthful and deviant profiles generic):

1. **Appendix H.1 — Blind Greedy Mechanism (`l = 0`, Exact Degree Classification, `blind_headline`)**:
   - Proves the exact degree is **`n`** for $m = 1$ and **`n - 1`** for all $n \ge 2, m \ge 2$ (equals `1` precisely at $n = 2$, matching the exact critical-price mechanism replay and two-item IR counterexample with true value `11`, total payment `17`, net utility `-6`).
   - Proves both the general-field lower bound (`BlindField.blind_l0_ge2_lower`, `blind_neutral_or_strict_loss`) ruling out safe profitable deviations whenever any opponent remains unknown, and the matching full-information profitable witness.

2. **Appendix H.3 — Reservation Greedy Mechanism (Both Readings A & B)**:
   - **Small item counts ($m = 1, 2$, Exact Degree Classification, `res_one_paper`, `res_small_m2_exact`, `reservation_two_headline`)**: For every $n \ge 2$ and every valid scale, proves exact degree **`n`** for $m = 1$ and exact degree **`n - 1`** for $m = 2$ (explicitly closing the equal-singleton-bid subcase via `reservation_two_neutral_or_strict_loss` combined with `res_two_upper_paper_field`).
   - **Majority-bundle disproof for $n \ge 3, m \ge 5$ (`res_large_bundle_disproof_m_ge_5`, `reservation_five_headline`)**: For arbitrary positive, normalized, non-decreasing weights, proves the degree is **at most `n - 2`**, returning both `PaperDegreeWitness ... (n - 2)` and `SingleMajorChange` (single rebid atom covering strictly more than half of all items, all changed valuations on supersets under free disposal).
   - **Majority-bundle disproof for $n \ge 3, m \in \{3, 4\}$ (`res_large_bundle_disproof_m34`, `reservation_three_four_headline`)**: For strictly increasing weights (specifically requiring only $w(m-2) < w(m-1)$), proves the same upper bound **at most `n - 2`** with both `PaperDegreeWitness ... (n - 2)` and `SingleMajorChange`.

3. **Honest Scope Boundary**:
   - Does NOT address the separate grounded-menu question in Appendix H.3, does NOT claim tighter degree bounds below `n - 2` for large bundles, does NOT decide constant weights at $m \in \{3, 4\}$ or the regime $n = 2, m \ge 3$, and does NOT axiomatize real exponentiation or reprove the paper's approximation ratios (paper weights $|S|^l$ are parameterized via `BundleScale K`).

## Native Bare Windows Verification & Reproducibility
- **Archive**: `EliazGonenAppH_Lean4.tar.gz` (`89,573` bytes, SHA-256 `4bd77835c35bc11eaf4e74f43f3f0704086a5c978b578cf2eb5a0b58e8051710`, `67` canonical USTAR members, `SHA256SUMS.txt` `66/66 bad = 0`, `54` business Lean modules + `4` Lean audit files).
- **Companion Standalone Verifier**: `verify_eliaz_gonen_appH.py` (`4903` bytes, SHA-256 `b263cc4c823c58381db0fedcdd4a089190db17792619b40e63c84a5fb872693b`).
- **Native Bare Windows Verification (`CP936`, Python `3.11.6`, `PYTHONUTF8=0`, unset `PYTHONIOENCODING` & `ELAN_TOOLCHAIN`, `LEAN_NUM_THREADS=1`, Lean `4.34.1`, strict serial, 6 cold runs)**:
  - `tools/Accept.py` dual-mode (`-B -S` / `-B -S -O`): `131.2s` / `130.8s`, `rc = 0`, `stderr = 0 B`, byte-identical **`477 B`** stdout (SHA-256 `5668677cf6ed4240`, cross-platform byte-identical to Linux Python 3.9 & 3.12!).
  - Isolated archive-pinning wrapper dual-mode (`-B -S` / `-B -S -O`, internally running both modes serially): `263.7s` / `266.1s`, `rc = 0`, `stderr = 0 B`, byte-identical **`681 B`** stdout (SHA-256 `516fa86fe9b3bad1`).
  - `PRE/POST SHA256SUMS.txt`: `66/66 bad = 0` (`9b8bdd33a457fe27`).
  - `lake build` (`0` warnings) & `leanchecker`: `54/54` modules replayed.
  - `OwnerScan`: `54` owners, `1,360` declarations (`624` private, `546` generated, `forbidden = 0`); standard Lean core axiom union `{Classical.choice, Quot.sound, propext}`; `2/2` private-axiom canaries caught with clean rebuild verified.
  - Typed consumer: `positive = 0`, `false_contract = 1`, `HEADLINES all = PASS`, `mismatch = 4/4`; `50/50` physical Lean source mutations (`42` targeted + `8` switch-input) rejected; finite audit `profiles = 19,178`, `strict = 32`, `mutations = 12/12`.
  - Completion sentinel: `ELIAZ_GONEN_APP_H_VERIFIED`.

```bash
python -B -S verify_eliaz_gonen_appH.py
```

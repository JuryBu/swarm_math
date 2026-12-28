# William T. Dugan, GaYee Park & Jesse Selover (arXiv:2612.29788v1) Conjecture 5.11 - Lean 4.34.1

## Target Open Problem
- **Source**: William T. Dugan, GaYee Park, and Jesse Selover, *A note on enumerating
  permutations by their Rajchgot index*, arXiv:2612.29788v1 (submitted 17 Dec 2026; 19 pp.),
  **Conjecture 5.11** (`arxiv_2026_final.tex`, lines 226-234 on PDF p. 2 and restated at line
  916 on PDF pp. 17-18, Eq. (25)).
- **Corrected Statistic Definition**: For a permutation $w \in S_n$, let $\mathrm{raj}(w)$,
  $\mathrm{inv}(w)$, and $\mathrm{maj}(w)$ denote its Rajchgot index, inversion number, and
  major index, and define $I(w) = \mathrm{raj}(w) - \mathrm{inv}(w)$ and $J(w) =
  \mathrm{raj}(w) - \mathrm{maj}(w)$ (`arxiv_2026_final.tex`, lines 209 and 642; matching
  `Series.lean` lines 48-49). Let $V_{i,j}(x) = \sum_{n \ge 1} |\{w \in S_n : I(w) = i,\, J(w)
  = j\}| x^n$. Conjecture 5.11 asks whether $(2x - 1)^{i+1}(x - 1)^j V_{i,j}(x) \in
  \mathbb{Z}[x]$ for all $i, j \in \mathbb{N}$.
- **Source Coverage & Disclosure**: `arXiv:2612.29788v1` already proves the four base cases
  $(i, j) \in \{0, 1\}^2$ (Theorem 1.2 / Section 5.2, PDF p. 18) and discloses in Section 6.1
  (`arxiv_2026_final.tex`, lines 944-946, PDF p. 18) that the statement and proof of the
  insertion lemma (`lem::insertiona_lemma`) originated from asking OpenAI ChatGPT 5.1 Sol to
  solve Conjecture 5.11.

## Priority & Literature Note
- **Initial Repository Commit**: `06830679894f8ddbeb5dfd5fa4f0c13331fe1861`
  (`2026-12-24T00:50:22Z`).
- **Prior External Proofs (No Priority Claimed)**: Conjecture 5.11 was resolved publicly prior
  to this commit in two external artifacts:
  1. `BurnyCoder/exact-denominator-for-two-rajchgot-statistics` (commit
     `e44bc43e7bca7630c04113948d5a46d715e631c1`, `2026-12-21T10:15:02Z`, `62.59` hours
     earlier), providing a 5-page written proof (`rajchgot.pdf`), a `Mathlib`-based Lean
     4.19.0 formalization (`Raj.conjecture511_ordinary` with numerator degree bound $\deg h
     \le 3i + 2j + 2$), and Python checks:
     https://github.com/BurnyCoder/exact-denominator-for-two-rajchgot-statistics
  2. `the-omega-institute/trureturing` Issue `#46265` (opened `2026-12-21T07:26:03Z`;
     full-quantifier Lean 4.35 Stage A verification reported `2026-12-21T09:24:02Z`, `63.44`
     hours earlier, with degree bound $3i + 2j + 1$):
     https://github.com/the-omega-institute/trureturing/issues/46265
- We credit those prior resolutions in full and retain this entry solely as an independent,
  zero-`Mathlib` pure-`Init` Lean 4.34.1 `List.Perm` fiber-decoration bijection proof.

## Verification Scope Note
- Self-contained pure-`Init` Lean 4.34.1 package (`DuganRajchgotConj511_Lean4.tar.gz`,
  `71,756` bytes, SHA-256 `47b8740a9ce34de45fb04adea9046c4ac435dc848ad5113343d995ce86a112ea`,
  `37` modules, zero `Mathlib`, zero `sorry`, zero `Classical.choice` in source code, standard
  core axiom closure).
- Proves polynomial denominator clearing `(2x - 1)^(i+1) * (x - 1)^j * V_series i j =
  embedPoly h` (`conjecture_5_11_all_ij`) and normalized `(1 - 2x)^(i+1) * (1 - x)^j *
  V_series i j = embedPoly h` (`conjecture_5_11_normalized`) for all `i j : Nat` without
  claiming non-cancellation of denominator factors.

## Complete Resolution Summary
Completely formalized in a self-contained, zero-custom-axiom pure-`Init` Lean 4.34.1 project (`packages: []`, ZERO `Mathlib`, ZERO `sorry`, ZERO `native_decide`, ZERO `partial`, ZERO `._unsafe_rec`), proving Conjecture 5.11 unconditionally for **every $(i, j) \in \mathbb{N}^2$** directly on the genuine permutation generating series `V_series` (not an axiomatized recurrence or finite-table extrapolation):

1. **Universal All-$(i, j)$ Rationality Theorem (`Dugan.conjecture_5_11_all_ij`, `Dugan.conjecture_5_11_normalized`)**:
   - Proves for every `i j : Nat` the existence of an explicit integer polynomial `h` satisfying `(2x - 1)^(i+1) * (x - 1)^j * V_series i j = h` and the normalized positive-constant-term denominator identity `(1 - 2x)^(i+1) * (1 - x)^j * V_series i j = h_norm` (not claiming reducedness of the rational fraction, matching Conjecture 5.11 verbatim).
   - Retains exact closed-form base rows `exact_V_0_0` through `exact_V_0_4` and `exact_V_1_0` alongside the universal all-$(i, j)$ theorem.

2. **Exact Permutation-History Fiber-Decoration Bijection (`layout_spell`, `decorate_accepted`, `true_class_bounds`, `catalog_exact`, `representative_partition`)**:
   - Every genuine permutation insertion history admits a unique canonical split at its last paid upward insertion and frozen prefix before its prior free upward insertion, compressing long minimum runs into at most $j$ unary coordinates and long tail segments into at most $i + 1$ binary coordinates (`true_class_bounds`, proving an explicit finite base-degree bound `1 + (i+j) + (C+1)(i+j)` with `C = i + 1 + max(i, j) + 2 + j`).
   - `decorate_accepted`, `expand_compress`, `compress_expand`, and `catalog_exact` establish an exact lossless bijection between ALL genuine accepted permutations of arbitrary length $n$ and finite-catalog representatives paired with free unary/binary decorations, proved as a genuine `List.Perm` identity `representative_partition` for every $(i, j, n)$ (including $n = 0$).
   - Summing exact geometric fiber series over the duplicate-free finite catalog (`catalog_nodup`, `points_nodup`, `genuine_V_classes`, `classes_clear`, `denominator_of_classes`) unconditionally clears the exact denominator $(1 - 2x)^{i+1}(1 - x)^j$.

## Native Bare Windows Verification & Reproducibility
- **Archive**: `DuganRajchgotConj511_Lean4.tar.gz` (`71,756` bytes, SHA-256 `47b8740a9ce34de45fb04adea9046c4ac435dc848ad5113343d995ce86a112ea`, `45` files, `SHA256SUMS.txt` `44/44 bad = 0`, `37` pure-`Init` Lean 4.34.1 modules).
- **Companion Standalone Verifier**: `verify_dugan_rajchgot_conj511.py` (`3,918` bytes, SHA-256 `a4983f60473557c1e3e6f65ab75832c1248553f4b53b347f8f4d6cb672d8cf10`).
- **Native Bare Windows Verification (`CP936`, Python `3.11.6`, `PYTHONUTF8=0`, unset `PYTHONIOENCODING` & `ELAN_TOOLCHAIN`, `LEAN_NUM_THREADS=1`, Lean `4.34.1`)**:
  - Four independent cold runs:
    - `tools/Accept.py` (`-B -S` / `-B -S -O`): `126.0s` / `127.7s`, `rc = 0`, `stderr = 0 B`, byte-identical `2,953 B` stdout (SHA-256 `a69bb69fc0966aea`);
    - Isolated `verify_dugan_rajchgot_conj511.py` (`-B -S` / `-B -S -O`): `126.6s` / `127.7s`, `rc = 0`, `stderr = 0 B`, byte-identical `3,033 B` stdout (SHA-256 `f82dae5646ddc3d5`, exact `ARCHIVE_SHA256` prefix + `Accept.py` output).
  - `PRE/POST SHA256SUMS.txt`: `44/44 bad = 0` (`7bccc5f0c8bbc1b3`).
  - `lake build` (`0` warnings) & `leanchecker`: `37/37` modules replayed.
  - `OwnerScan`: `1,398` public + `829` private declarations (`forbidden = 0`); standard Lean core axiom union `{propext, Quot.sound, Classical.choice}`; `2/2` private-axiom canaries caught.
  - External typed consumer: `rc = 0`; false-contract control (lowering binary exponent `i+1` to `i`): `rc = 1`; `62/62` physical Lean source mutations rejected at intended declarations; independent zero-float Python verification across `46,233` permutations, `5,912` insertion edges, `10/10` AST mutants, and `6,677` representatives up to $S_8$.
  - Completion sentinel: `DUGAN_RAJCHGOT_CONJ511_VERIFIED`.

```bash
python -B -S verify_dugan_rajchgot_conj511.py
python -B -S -O verify_dugan_rajchgot_conj511.py
```

## References
1. William T. Dugan, GaYee Park, and Jesse Selover, *A note on enumerating permutations by
   their Rajchgot index*, arXiv:2612.29788v1 (2026), https://arxiv.org/abs/2612.29788v1
2. BurnyCoder, *The exact denominator for two Rajchgot statistics* (Lean 4.19.0 formalization
   and PDF proof, 21 Dec 2026),
   https://github.com/BurnyCoder/exact-denominator-for-two-rajchgot-statistics
3. Oliver Pechenik, David E Speyer, and Anna Weigandt, *Castelnuovo-Mumford regularity of
   matrix Schubert varieties*, Selecta Mathematica 30 (2024), Article 66,
   https://doi.org/10.1007/s00029-024-00959-x
4. Anders Claesson, *Generalized Pattern Avoidance*, European Journal of Combinatorics 22(7)
   (2001), 961-971, https://doi.org/10.1006/eujc.2001.0515
5. Richard P. Stanley, *Increasing and decreasing subsequences and their variants*, in
   *International Congress of Mathematicians (Madrid, 2006)*, Vol. I, EMS Publishing House
   (2007), 545-579, https://doi.org/10.4171/022-1/21

# William T. Dugan, GaYee Park & Jesse Selover (arXiv:2612.29788v1) Conjecture 5.11 — Complete Pure-Init Lean 4.34.1 Resolution

## Target Open Problem
- **Source**: William T. Dugan, GaYee Park, and Jesse Selover, *A note on enumerating permutations by their Rajchgot index* (`arXiv:2612.29788v1`, 17 Dec 2026), **Conjecture 5.11**.
- **Question**: For every pair of nonnegative integers $(i, j) \in \mathbb{N}^2$, let $V_{i,j}(x) = \sum_{n \ge 1} v_{i,j}(n) x^n$ be the ordinary generating function counting permutations $w \in S_n$ whose Rajchgot index $\mathrm{raj}(w)$ and inversion number $\mathrm{inv}(w)$ satisfy $\mathrm{raj}(w) = \binom{n}{2} - i$ and $\mathrm{inv}(w) = \binom{n}{2} - i - j$ (equivalently, $I(w) = i$ and $J(w) = j$ in insertion-cost coordinates). Is $V_{i,j}(x)$ always a rational function of $x$ with common denominator $(1 - 2x)^{i+1}(1 - x)^j$ (up to sign, $(2x - 1)^{i+1}(x - 1)^j$), i.e., does there exist an integer polynomial $h_{i,j}(x) \in \mathbb{Z}[x]$ such that
  $$(1 - 2x)^{i+1}(1 - x)^j \cdot V_{i,j}(x) = h_{i,j}(x) \qquad (\forall i, j \in \mathbb{N})?$$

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

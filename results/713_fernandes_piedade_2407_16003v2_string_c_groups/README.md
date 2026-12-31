# Fernandes–Piedade Conjecture 1.2: Intersection Property for All 32 Imprimitive High-Rank Permutation Diagrams

## Problem Statement

Maria Elisa Fernandes and Cláudio Alexandre Piedade (*Journal of Algebra* **689** (2026), 256–296, DOI `10.1016/j.jalgebra.2025.10.017`, `arXiv:2407.16003v2`, Conjecture 1.2) conjectured that every edge-labelled permutation diagram listed in Tables 5–9 (32 families in total, for all permitted degrees $n = 2m$ with $m \ge 7$) represents a string C-group (i.e., satisfies the parabolic intersection property $G_T \cap G_U = G_{T \cap U}$ for all label subsets $T, U$). Prior partial coverage by Cameron–Fernandes–Leemans–Mixer (*J. Algebra* **447** (2016)) settled Table 5(1) ($1$ family), and Piedade–Tranchida (`arXiv:2605.04646v2`, Proposition 5.1) settled Table 9(1,2) and Table 6(13–15) ($5$ families) together with the even-rank case of Table 6(16), leaving $26$ of the $32$ families not fully covered by those two propositions ($25$ unlisted families plus the odd-rank half of Table 6(16)): the odd-rank case of Table 6(16) plus Table 5(2–12), Table 7(17–24), Table 8(25–28), and Table 9(3–4). (Mathematically, Table 5(2) reduces to CFLM's Table 5(1) via column reversal/relabeling, and Table 5(7, 8) follow via the unified orientation-change and central sign automorphism; the remaining genuinely open families—Table 5(3–6, 9–12), odd-rank Table 6(16), Table 7(17–24), Table 8(25–28), and Table 9(3–4)—are settled uniformly alongside them here.)

## Main Results

- **Unified kernel-and-endpoint proof across all 32 families (`manuscript.md`, Sections 1–6)**:
  - **Simultaneous orientation change and central sign automorphism**: One global column-orientation conjugation normalizes all outside masks $O_j = z + e_j + e_{j+1}$ to $z$, and the involutive automorphism $(b, p) \mapsto (b + \operatorname{sgn}(p) z, p)$ of $\mathbb{F}_2^m \rtimes S_m$ equates Table 6(16) with Table 6(14) as marked groups at *every* rank (including odd rank).
  - **Table 5 (rows 1–12, folded ends and odd $m$)**: Uses the standard folded-path column quotient and fixed splitting $V = V_{\mathrm{even}} \oplus \langle z \rangle$ to show that orbit spans $W(D)$ form nested sequences indexed by initial/final label segments.
  - **Tables 6 & 7 (rows 13–24, central braid defects)**: Shows that each horizontal parabolic kernel is $\langle z \rangle$ precisely when the unique sign-change defect $\{i,i+1\}$ is wholly selected and $0$ otherwise, and $z \notin U(A)$ for every proper initial component $A$, yielding full-subset kernel intersection.
  - **Table 8 (rows 25–28, two adjacent braid defects)**: Establishes the exact 4-case kernel array $(0, \langle u \rangle, \langle v \rangle, E(C_D) + \langle v \rangle)$ and proves intersection even when $v \in E(C) + E(F)$ via the even-weight prefix support property of $v$.
  - **Table 9 (rows 1–4, two large blocks)**: Characterizes all consecutive intervals inside $(S_m \times S_m) \rtimes \langle t \rangle$ ($\Delta S(C)$, $S(C) \times S(C \setminus \{v\})$, and $(S(C) \times S(C)) \rtimes \langle t \rangle$) and closes every endpoint intersection, including boundary positions $i = 1$ and $i = r-2$.

## Files

- `manuscript.md` — Complete self-contained mathematical proof for all 32 families and all permitted parameters (revised to address all referee remarks).
- `verify_string_c_groups.py` — Primary offline pure-standard-library deterministic Schreier-Sims and coset-enumeration verifier checking all 32 diagram families across 113 parameter instances (3,056 endpoint intersections, 13,359 cosets, all 6,144 label subsets at degree 14 for signed kernel formulas) with `--mutate` physical single-line mutation self-test (`38/38` kills).
- `independent_verify_string_c_groups.py` — Independent zero-shared-code algebraic verifier operating directly in the semidirect products $\mathbb{F}_2^m \rtimes S_m$ and $(S_m \times S_m) \rtimes C_2$ (without $2m$-point Schreier-Sims): verifies the global orientation conjugation and central sign automorphism (including odd-rank Table 6 row 16 equivalence), exact braid-defect cubes, full $128 \times 128$ subset kernel-intersection tables across Tables 5, 7, and 8 (explicitly certifying the non-distributive $v \in E(C)+E(F)$ regime and a non-prefix weight-2 failure contrast `w_bad`; the odd-weight prefix failure contrast is formally proved in `Dir713Core/Certificates.lean`), and exact two-layer $(S_m \times S_m) \rtimes C_2$ interval group closures, with `--mutate` physical single-line mutation self-test (`24/24` kills).

## Reproducibility

```sh
python -B -S verify_string_c_groups.py
python -B -S -O verify_string_c_groups.py
python -B -S verify_string_c_groups.py --mutate
python -B -S -O verify_string_c_groups.py --mutate
python -B -S independent_verify_string_c_groups.py
python -B -S -O independent_verify_string_c_groups.py
python -B -S independent_verify_string_c_groups.py --mutate
python -B -S -O independent_verify_string_c_groups.py --mutate
```

## Native Windows Lean 4.34.1 Machine Verification (`PARTIAL_LEAN4_CORE`)

- **Scope Boundary (strictly `PARTIAL_LEAN4_CORE`, not end-to-end `FULL`)**: `Dir713Lean4.tar.gz` (`37,539 B`, SHA-256 `4ab32b82a3d9ae60c4c325058ddcdaa288d5f97ea0e79d57a133c5d92f7fc5e4`, `12` source files, ZERO Mathlib) formally certifies **171 public theorems** covering arbitrary-rank semidirect products $\mathbb{F}_2^m \rtimes S_m$ and $(S_m \times S_m) \rtimes C_2$, explicit finite-permutation inversion parity (`Sign.sign_mul`, `Sign.sign_swap`), global alternating-column orientation conjugation & central sign involution `phi` (including odd-rank Table 6 row 16 transport), Table 5 folded-orbit even-space intersection & odd-$m$ direct splitting, Tables 6–7 arbitrary-length horizontal/vertical kernel `iff` and intersection laws, Table 8 four-cell kernel array + normalized parabolic subgroup intersection (`Challenge.actual_table8`), and Table 9 consecutive-interval group closures and endpoint intersections (including $i=1, r-2$). The diagram-to-model identification across all 32 Fernandes–Piedade diagrams remains in `manuscript.md`.
- **Submitted Windows `Lean 4.34.1` Verification Receipt (`LEAN4_NATIVE_PASS`)**: Author-submitted Windows receipt `verify_receipt_Dir713Lean4.json` (`33,699 B`, SHA-256 `987bd7246c2d39e71d1b4c840af990c8152c9a1153150a47a0fa94df880a83b7`, 12-file `tree_sha256` `a8c677971be969f0ef95a5745e8721ea9d87841aa089e6fec88b904d860e2093`; archive `lakefile.toml` specifies `moreLeanArgs = ["-j1", "-DautoImplicit=false", "-DwarningAsError=true", "-Dwarn.sorry=true"]`) records `errors=[]`, `code_hits=[]`, `raw_comment_hits_count=1` (from an English docstring phrase in `Vectors.lean:166`), 115 UTF-8 bytes of Lake info lines in `build.stderr_tail` (no errors/warnings; empty `stderr_tail` on the other three steps), total `15.375s`, and peak commit `519.0 MB`: `lake --wfail build Dir713Core Challenge` (`rc=0`, `10.812s`), `lake --wfail build Challenge` (`rc=0`, `0.157s`), `lake env leanchecker -v Dir713Core` (`rc=0`, `3.406s`), and `lake env leanchecker -v Challenge` (`rc=0`, `0.953s`). (Receipt JSON does not separately encode OS build version, network state, or environment variables.) All `171/171` theorems use strictly standard axioms with **zero `Classical.choice`** (`14` `[]`, `12` `[propext]`, `17` `[Quot.sound]`, `128` `[Quot.sound, propext]`).

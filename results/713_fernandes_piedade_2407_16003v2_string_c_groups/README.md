# Fernandes–Piedade Conjecture 1.2: Intersection Property for All 32 Imprimitive High-Rank Permutation Diagrams

## Problem Statement

Maria Elisa Fernandes and Cláudio Alexandre Piedade (*Journal of Algebra* **689** (2026), 256–296, DOI `10.1016/j.jalgebra.2025.10.017`, `arXiv:2407.16003v2`, Conjecture 1.2) conjectured that every edge-labelled permutation diagram listed in Tables 5–9 (32 families in total, for all permitted degrees $n = 2m$ with $m \ge 7$) represents a string C-group (i.e., satisfies the parabolic intersection property $G_T \cap G_U = G_{T \cap U}$ for all label subsets $T, U$). Prior partial coverage by Cameron–Fernandes–Leemans–Mixer (*J. Algebra* **447** (2016)) handled Table 5(1), and Piedade–Tranchida (`arXiv:2605.04646v2`, Proposition 5.1) covered Table 9(1,2), Table 6(13–15), and the even-rank case of Table 6(16), leaving odd-rank Table 6(16) and the remaining 26 families open.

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
- `independent_verify_string_c_groups.py` — Independent zero-shared-code algebraic verifier operating directly in the semidirect products $\mathbb{F}_2^m \rtimes S_m$ and $(S_m \times S_m) \rtimes C_2$ (without $2m$-point Schreier-Sims): verifies the global orientation conjugation and central sign automorphism (including odd-rank Table 6 row 16 equivalence), exact braid-defect cubes, full $128 \times 128$ subset kernel-intersection tables across Tables 5, 7, and 8 (explicitly certifying the non-distributive $v \in E(C)+E(F)$ regime and odd-weight failure contrast), and exact two-layer $(S_m \times S_m) \rtimes C_2$ interval group closures, with `--mutate` physical single-line mutation self-test (`24/24` kills).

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

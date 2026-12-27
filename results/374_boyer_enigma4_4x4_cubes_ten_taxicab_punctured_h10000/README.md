# Order-Four Magic Squares of Cubes (`Boyer Main Enigma #4`): Ten Taxicab Identities, Punctured Unconditional Exclusion ($H \le 10{,}000$), and Root-Variety Geometry

## Target Problem & Scope Boundaries

This directory studies **Christian Boyer's Main Enigma #4** (order-four magic square of distinct positive cubes, [multimagie.com/English/Enigmas.htm](https://www.multimagie.com/English/Enigmas.htm), EUR 1,000 open prize) and its 15-of-16 punctured subproblem:

> Does there exist a $4 \times 4$ magic square of sixteen pairwise-distinct positive integers whose entries are all cubes (or with at least fifteen distinct cube entries in $\{1^3, \dots, H^3\}$)?

**Honest Scope Statement**:
- We do **not** settle the global existence or nonexistence of a $4 \times 4$ magic square of 15 or 16 cubes, nor do we claim the EUR 1,000 prize.
- Our main computational theorem establishes an **unconditional finite exclusion** without any product-formula, symmetry, or elliptic-curve generator assumption: **there is no $4 \times 4$ magic square of pairwise-distinct positive integers with at least 15 entries in $\{1^3, \dots, 10{,}000^3\}$, regardless of the height, sign, or cube status of the sixteenth entry**. In particular, any 16-cube solution must contain at least two roots $> 10{,}000$.

## Main Results (in `proof.md`)

1. **Exact Signed Presentation & Lossless One-Hole Completion (Lemma 1 & Theorem 2)**:
   - Over $\mathbb{Q}$ and $\mathbb{Z}$, the ten equal line-sum equations on a $4\times 4$ value matrix have exact rank $8$ and are equivalent to ten four-cell taxicab identities $v_i + v_j = v_k + v_l$ (exact minimal dependent subsets of size $\le 4$; full minor $-1$).
   - Deleting any single cell $h \in \{0,\dots,15\}$ leaves $7$ identities (if $h$ is on a principal diagonal) or $8$ identities (otherwise), always of exact rank $7$ covering all $15$ surviving cells, with unique integral completion of $v_h$ (no divisibility obstruction). Under the expanded reversal-centralizing symmetry group preserving both diagonals as a set, all $16$ holes fall into exactly two orbits of size $8$ ($h=0$ and $h=1$).
2. **Exhaustive Punctured Collision-Join Exclusion up to $H = 10{,}000$ (Section 5)**:
   - Supply: $49{,}995{,}000$ unordered distinct-root pairs, $41{,}810$ unordered collisions, and $334{,}480$ oriented taxicab records.
   - Both hole types terminate at zero injective prefixes *before* evaluating the sixteenth cell (`hole 0`: `334480 -> 17690496 -> 414540 -> 25076 -> 328 -> 0 -> 0`; `hole 1`: `334480 -> 17690496 -> 224496 -> 7348 -> 0 -> 0 -> 0 -> 0`).
   - Positive controls: the same punctured engine recovers all `7,040` labelled normal $4\times 4$ squares (including `(416, 0)` and `(464, 0)` out-of-alphabet completions on $\{1,\dots,15\}$) and matches an independent middle-row solver at $H=400$.
3. **Projective Root Variety, Local Smoothness, Brauer-Manin Limitation & High-Genus Fibers (Sections 2–4)**:
   - Over $\overline{\mathbb{Q}}$, the projective root scheme $X \subset \mathbb{P}^{15}$ cut out by eight cubics is an integral normal Cohen–Macaulay complete intersection of dimension $7$, embedding degree $3^8 = 6561$, dualizing sheaf $\omega_X \cong \mathcal{O}_X(8)$, generic cover degree $3^{15}$, and singular locus of exact dimension $4$ (codimension $3$).
   - Explicit Dürer perturbations $1 + p^3 D_j$ satisfy the strict Hensel bound at every prime (including $p=3$) and yield smooth distinct local points everywhere; any finite collection of Brauer classes extending across the smooth neighborhood of the all-ones point fails to obstruct local-to-global points on the distinct-cube open set $U$.
   - Associative and pandiagonal value squares have exact matrix rank $3$; every admissible fixed-two-row fiber requiring $m \in \{7, 8\}$ additional cubes has smooth projective Kummer curve of geometric genus $1 + (m-2)3^{m-1} \in \{3646, 13123\}$ (finite per fixed pair by Faltings).

## Independent Verification & Blind Referee Record

- **Independent Zero-Code Blind Referee**: Passed with **`ACCEPT` (`0 P0 / 0 P1 / 0 P2`)**. The independent referee re-derived the linear algebra, extended symmetry orbits, local lifts, geometric/Kummer invariants, and ran an independent sum-axis banded collision-join across all $49{,}995{,}000$ pairs at $H=10{,}000$, reproducing every prefix count exactly and killing `17/17` physical source mutations in both `-B -S` and `-B -S -O` modes.
- **Standalone Exact Verifier**: [`verify_boyer4_4x4_cubes_h10000.py`](verify_boyer4_4x4_cubes_h10000.py) (100% Python 3.9+ standard library, zero floats, zero true-division AST nodes, zero bare `assert`, ASCII/LF, dual-stream UTF-8 `\n`).

```sh
python -B -S    verify_boyer4_4x4_cubes_h10000.py
python -B -S -O verify_boyer4_4x4_cubes_h10000.py
python -B -S    verify_boyer4_4x4_cubes_h10000.py --mutate
python -B -S -O verify_boyer4_4x4_cubes_h10000.py --mutate
python -B -S    verify_boyer4_4x4_cubes_h10000.py --join 10000
```

## Priority & Attribution Note

- **Audited commit**: `153a90bb2aed9e251d759d59b72a392fb107f1da` (`2026-12-26T19:23:27Z`).
- **Live re-certification of Christian Boyer's `multimagie.com` records (`2026-12-27` UTC)**: Direct HTTP retrieval of `http://www.multimagie.com/English/{Enigmas,News2612,SquaresOfCubes,Morgenstern23}.htm` confirms that **Main Enigma #4** ($4 \times 4$ magic square of distinct positive cubes, EUR 1,000) remains open as of the 14 December 2026 update (`News2612.htm`, which awarded Small Enigma #4b on $6 \times 6$ cubes to N. W. Fraga), confirms Michael Yee's October 2026 product-method search up to $S_3 = uv < 10^{21}$ on `SquaresOfCubes.htm`, and confirms that both `SquaresOfCubes.htm` and `Morgenstern23.htm` carry the $+10^6$ transcription typo `18,249,569,498,449` in place of the exact residual `18,249,568,498,449` verified here.
- **Verification note**: No prior external derivation of the ten-identity rank-7 punctured completion, the unconditional 15-of-16 cube exclusion up to $H = 10{,}000$, or the fixed-two-row Kummer fiber genera ($3646$ and $13123$; cf. also A. Bremner's classical geometric studies of magic squares of powers) was found across S1-S10. Note also that the companion script `verify_boyer4_4x4_cubes_h10000.py --mutate` executes and kills **25/25** physical source mutations in both `-B -S` and `-B -S -O` modes (in addition to the `17/17` mutations in the independent referee's separate script above).

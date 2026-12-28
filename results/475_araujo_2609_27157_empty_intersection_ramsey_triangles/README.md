# Araujo (arXiv:2609.27157v1) Problem 1.1: Empty-Intersection Monochromatic Triangles and Exact Limit h(k)/k -> 3/2

## Problem Statement

Let `h(k)` denote the least integer `n` such that every red/blue colouring of
the edges of the complete graph on all `k`-subsets of `[n]` contains a
monochromatic triangle whose three vertices have empty triple intersection
(`A cap B cap C = empty`). Write `P(n, k)` for this Ramsey property.

In *Monochromatic triangles with empty intersection and Kneser Ramsey numbers*
(`arXiv:2609.27157v1`, *Discrete Mathematics* 350, article 115452,
`doi:10.1016/j.disc.2026.115452`), Igor Araujo improved the earlier bound
`P(7k/3, k)` (proved for `k >= 12` with `6 | k` by Heath, McCourt, Parker,
Schwieder, and Zerbib, `arXiv:2510.25734v2`, Theorem 5) to `P(2k+1, k)` for
all `k >= 2` (Theorem 1.3), and asked the paper's sole open problem:

- **Problem 1.1** (crediting Problem 3 of Heath et al. `arXiv:2510.25734v2`):
  Does `P(2k-1, k)` hold for all sufficiently large `k`?
- **Problem 4** of Heath et al. `arXiv:2510.25734v2`: Determine the sharp
  asymptotic ratio `inf { c : P(floor(ck), k) for large k }`.

## Main Results (`proof.md`)

1. **Full Affirmative Resolution of Problem 1.1 and Exact Asymptotic Limit**:
   `lim_{k -> infty} h(k)/k = 3/2`. In particular, taking `q = 3` (`N/a = 13/7`)
   yields `h(k) <= 2k - 1` for all sufficiently large `k` (`k >= max(a, 7(N+1))`),
   affirmatively resolving both Araujo Problem 1.1 ("for large enough `k`") and
   Heath et al. Problem 3 ("for some large enough `k`"), and determining the
   sharp infimum `3/2` for Heath et al. Problem 4.
2. **Exact Endpoint Failure**:
   For every even `k = 2r >= 2`, `P(3k/2, k)` fails via an explicit avoiding
   colouring on three-part `r`-set partitions, distinguishing the asymptotic
   infimum `3/2` from exact attainment at `n = 3k/2`.
3. **Two Routes for the Core Profile Lemma**:
   - **Short Route (Section 1)**: Ordered equal-bin coarsening decoder applied
     to the homogeneous dual Ramsey theorem (Hubicka-Konecny-Sokic-Todorcevic
     `arXiv:2612.30251v1`, Theorem 2; independently Bourneuf-Kiladjian-Thomasse
     `Hexagon 2612.03457v1`, Theorem 1.2).
   - **Self-Contained Alternative (Sections 4-5)**: Complete finite word
     stabilisation and prefix-balancing argument adapting HKST Theorem 1 and
     Lemma 12 without invoking the full measured-partition theorem.
4. **Finite Supplement (All `k >= 3`, Doubly Independently Certified)**:
   `P(2k, k)` holds for every integer `k >= 3`, and together with explicit
   avoiding colourings on `k = 3, n = 5` and `k = 4, n = 7` (`85` cyclic
   orbits), this gives the exact values `h(3) = 6` and `h(4) = 8`.

## Provenance and Literature Attribution

- The general homogeneous dual Ramsey / group-word stabilisation machinery is
  explicitly credited to Hubicka-Konecny-Sokic-Todorcevic (`arXiv:2612.30251v1`,
  Theorems 1-2, Lemma 12) and Bourneuf-Kiladjian-Thomasse (`Hexagon 2612.03457v1`,
  Theorem 1.2), and is not claimed as new here.
- Earlier related partition work of Ferenczi-Lopez-Abad-Mbombo-Todorcevic
  (`arXiv:1903.05504v3`, Problem 5.24 & approximate Theorem 5.25) and Mijares
  (`arXiv:1907.02675v2`, whose final step `n(X) = n` was challenged in BKT
  Section 1.4) are distinguished explicitly in `proof.md`.
- The ordered two-bit coarsening triangle decoder, blow-up/trimming reduction
  to `lim h(k)/k = 3/2` and `h(k) <= 2k-1`, exact even-`k` endpoint avoiding
  construction, and finite `P(2k, k)` (`k >= 3`) / `h(3)=6, h(4)=8` supplement
  are new and passed independent zero-code blind audit with `0 P0`.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit reported `0 P0` mathematical defects in the
proof of Problem 1.1, `lim h(k)/k = 3/2`, and Sections 4-5, and logged `1 P1`
(absence of author RUP streams in the blind submission bundle) plus `1 P2`
(explicit quantifier/provenance links to Heath et al. Problems 3-4 and Theorem 5).
Both findings are 100% resolved in this directory:

- **P1 closed twice over**: BOTH the author's complete RUP-embedded checker
  (`verify_araujo_2609_27157.py`, `1,063,102` B, `17/32/48` families) AND the
  blind referee's from-scratch independent checker
  (`verify_araujo_2609_27157_referee.py`, `27,484` B, separate `20/34/44`
  families with checked Boolean resolution + direct SAT-free branching tree)
  are deposited here with zero shared code.
- **P2 closed**: Explicit links to Heath et al. `2510.25734v2` Problem 3,
  Problem 4 (infimum vs. attainment), Theorem 5 (`6 | k, k >= 12`), HKST
  `2612.30251v1`, BKT `2612.03457v1`, FLMT `1903.05504v3`, and Mijares
  `1907.02675v2` are integrated into `proof.md`.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_araujo_2609_27157.py` | 1,063,102 | `33a1af0958cfbd729f10582d91878ff154186cafbd94bda9e3a70ad9d77c0162` | Default + `33/33` physical mutations killed byte-identically (`-B -S` == `-B -S -O`, `0 B` stderr) |
| `verify_araujo_2609_27157_referee.py` | 27,484 | `af5d1f7a8f4c4718748527a183dc403e7420ea4f2c22bd9d691cce442a5f06da` | Default full search (`397 B`, SHA-256 `0ae56c8fa64c6864...`, `107,146` conflicts / `140,379` branches) + `40/40` physical mutations (`3,751 B`, SHA-256 `04f4f8fe9dda04cc...`) byte-identical across `-B -S` and `-B -S -O`, `0 B` stderr |

Total independent dual-mode physical source mutations killed: **`73 / 73`** (`0` survivors).

```sh
python -B -S verify_araujo_2609_27157.py
python -B -S -O verify_araujo_2609_27157.py
python -B -S verify_araujo_2609_27157.py --mutations
python -B -S verify_araujo_2609_27157_referee.py --mutations
python -B -S -O verify_araujo_2609_27157_referee.py --mutations
# Full independent finite forcing replay (~15 min per mode on CPython 3.9):
python -B -S verify_araujo_2609_27157_referee.py
```

# Fromentin-Godelle (arXiv:2609.04757v1) Section 4.3: Alternating Breadth and Condition A for Even-Rank Type D Central Powers

## Problem Statement

Let `M` be the classical positive Artin-Tits monoid of even type `D_r` (`r >= 4`),
with fork atoms `sigma_0` (`a`), `sigma_{0'}` (`a'`) meeting `sigma_1`, and stem
`sigma_1, ..., sigma_{r-2}`. For every integer `1 <= i <= r - 3`, consider the
asymmetric two-line parabolic covering

    S_1 = {sigma_{0'}, sigma_1, ..., sigma_i},     S_2 = {sigma_0, sigma_1, ..., sigma_{r-2}},

where the boundary set `S_2 \boxminus S_1` equals `{sigma_0, sigma_{i+1}}`.

In *Alternating decomposition of a product in a spherical type Artin-Tits monoid*
(arXiv record title *Ordering, Artin--Tits group, Garside structure*;
`arXiv:2609.04757v1`, also deposited as `hal-05738204v1`), Jean Fromentin and
Eddy Godelle pose the three-part conjecture at the end of Section 4.3 (PDF p. 19):

1. For `i = 1`, the left atom set `L_*(Delta)` of the top (last-removed)
   alternating normal-form factor equals the full boundary `{sigma_0, sigma_2}`,
   and **Condition A** (`dpt(Delta^{pt}) - 1 = t (dpt(Delta^p) - 1)` for all
   `t >= 1`) holds for all powers `Delta^p`.
2. For `2 <= i <= r - 3`, `L_*(Delta) = {sigma_0}` is a strict subset of the
   two-atom boundary `{sigma_0, sigma_{i+1}}`.
3. Even in this strict-subset regime `2 <= i <= r - 3`, **Condition A** still
   holds for every `p >= 1` and `t >= 1`.

## Main Results (`proof.md`)

1. **Exact Top Alternating Factor of `Delta` (All Even `r >= 4`, `1 <= i <= r - 3`)**:
   Using signed-window sorting for the greedy right parabolic tails, the last
   nontrivial factor removed from `Delta` is `sigma_0 sigma_2` when `i = 1`
   (`k = i + 2 = 3`, so `L_*(Delta) = {sigma_0, sigma_2}`), and `sigma_0` when
   `2 <= i <= r - 3` (`k >= 4`, so `L_*(Delta) = {sigma_0}`).
2. **Exact Closed-Form Breadth and Depth for All Powers `Delta^p` (`p >= 1`)**:
   Without ever collapsing powers into the Coxeter quotient and without assuming
   any minimum-length property of arbitrary alternating factorizations, we prove
   for the unique greedy alternating normal form:

       br(Delta^p) = 2 + p (r - 2),        dpt(Delta^p) = 1 + p (r/2 - 1).

   This simultaneously resolves all three parts of the Section 4.3 conjecture
   unconditionally, including Condition A for every even `r >= 4`, every
   `1 <= i <= r - 3`, and every `p, t >= 1`.
3. **Core-Exterior Separation & Odd-Core Reset Mechanism**:
   Writing `H = Delta (K T)^{-1}`, `C = Delta (F T)^{-1}`, and
   `Q = C H^{-1} = F^{-1} K = K delta(F)^{-1}` (where `K` is the `D_k` core
   fundamental element and `T` is the exterior type-A reversal), `H` transports
   the core by the fork exchange `delta` when `k` is odd and fixes it when `k`
   is even. In odd `k`, the core negative interval shrinks over a cycle of
   length `k - 2` and resets cleanly at `t = 2` without emitting a new `Q`; in
   both parities, the Top-Atom Preservation Lemma guarantees exact single-block
   merges across every adjacent `Q`-interface.

## Provenance and Literature Attribution

- The unique greedy alternating normal form follows Dehornoy
  (`arXiv:math/0702592`, *JPAA* 212 (2008), 2413-2439) and Fromentin-Godelle
  (`arXiv:2609.04757v1`, Definition 3.4 & Proposition 3.5).
- In `arXiv:2609.04757v1`, Lemmas 3.11 and 3.13 already establish that the
  first `S_1`-tail of `Delta^p` equals `Delta_{S_1}^p` and constrain a right
  divisor of the second block; Proposition 4.6 and Corollary 4.7 establish
  conditional breadth propagation when the top left-atom set equals the
  transported boundary (covering `i = 1` once `L_*(Delta) = {sigma_0, sigma_2}`
  is proved, but not `i >= 2`). All prior results are credited explicitly in
  `proof.md`.
- The sole indexed citing paper in OpenAlex (`Martino Lupini`, concept DOI
  `10.5281/zenodo.23125751`, version DOI `10.5281/zenodo.23125752`, 22-page PDF
  inspected in full) studies left-orderability of `E_8` and spherical Artin
  groups; Section 10 (p. 16) explicitly distinguishes its method from the
  Fromentin-Godelle conditions and disclaims determining the exceptional
  alternating decompositions. No prior resolution of the Section 4.3 conjecture
  was located in a 17-source live audit.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned `0 P0`, `0 P1`, and `3 P2` editorial
refinements, all 100% integrated into `proof.md`:

- **P2 #1 (Section 1 breadth convention)**: Explicitly states retention of an
  empty initial `A`-tail for general inputs and the one-entry normal form of
  breadth `1` for the identity, noting that `D^p` has nonidentity first tail
  `F^p` and joins count whole-word blocks.
- **P2 #2 (Section 3 credit)**: Explicitly cites `[FG, Lemmas 3.11 and 3.13]`
  for the first block `F^p` and the second-block right divisor while retaining
  the complete self-contained derivation of the sorted residual `w(X)`.
- **P2 #3 (Sections 4-5 boundary & top-atom preservation)**: Isolates the Final
  Ordinary Boundary Rule and elevates the top-atom preservation argument to an
  explicit two-sentence Top-Atom Preservation Lemma.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_fromentin_godelle_2609_04757v1.py` | 14,201 | `c49722a5ffd9591b2fe8a0e0b0faafa5b7d246dd614c2adefce4d9641e38b390` | Full `D_4` (`192` simples) & `D_6` (`23,040` simples) BFS lattices + `192` positive-power normal-form traces (`r=4,6,8,10`, all `i`, `p=1..12`, stdout `286 B`, SHA-256 `21c2c0ff145d11a0...`) + `47/47` physical mutations killed byte-identically (`102 B`, SHA-256 `b378c77045764e12...`) |
| `verify_fromentin_godelle_2609_04757v1_referee.py` | 15,712 | `71ddc0d8e1cfda25102d3add2191bf1d3ee6311d36f0d5d35320ab9b336af5c3` | Independent `D_4`/`D_6` Hasse lattices (`69,120` covers, `138,240` parabolic residuals, meet/join) + `D_8`/`D_{10}` all `12` coverings & `138` outer-pass residuals (`363 B`, SHA-256 `70c8dbfe842c8069...`) + `41/41` physical mutations killed byte-identically (`1,060 B`, SHA-256 `7838b7bf8f2b946c...`) |

Total independent dual-mode physical source mutations killed: **`88 / 88`** (`0` survivors).

```sh
python -B -S verify_fromentin_godelle_2609_04757v1.py
python -B -S -O verify_fromentin_godelle_2609_04757v1.py --mutations
python -B -S verify_fromentin_godelle_2609_04757v1_referee.py
python -B -S -O verify_fromentin_godelle_2609_04757v1_referee.py --mutations
```

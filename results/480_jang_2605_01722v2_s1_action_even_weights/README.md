# Jang (arXiv:2605.01722v2) Question 1.2: Complete Disproof of Distinct-Point Even-Weight Pairing for Oriented Smooth S^1-Actions in Sharp Dimension 6 (and Dimension 8)

## Problem Statement

Let `S^1` act smoothly on a compact oriented `2n`-dimensional manifold `M` with
isolated (discrete) fixed points. At each isolated fixed point `p`, orient the
`n` real rotation planes so that the integer weights `w_1, ..., w_n > 0` are
positive, and let `m_p(w)` be the multiplicity of weight `w` at `p`.

In *Weights of circle actions on oriented manifolds with isolated fixed points*
(`arXiv:2605.01722v2`, Section 1), Donghoon Jang proves that every positive
weight has even total multiplicity (Theorem 2.2) and that every **odd** weight
pairs at **distinct** fixed points (Theorem 2.5), notes an affirmative answer
for all weights in dimensions `<= 4`, and asks (**Question 1.2**,
`Jang-revision.tex:69-73`):

> For a compact oriented manifold with a circle action having isolated fixed
> points, can every occurrence of an **even** weight always be paired with an
> equal weight at a **different** fixed point?

## Main Results (`proof.md`)

1. **Sharp Negative Answer in Minimal Real Dimension `6` (8-Point and 6-Point Examples)**:
   Construct two explicit smooth compact connected complex `CP^2`-bundles over
   `CP^1`:
   - `A = X((0,1); (0,1,4); (0,1,0))` (6 isolated fixed points, complex orientation);
   - `B = X((0,4); (0,1,2); (0,-1,1))` (6 isolated fixed points, complex orientation).
   Using explicit orientation-reversing (`det = -1` in manifold frames) `S^1`-equivariant
   real orthogonal sphere intertwiners
   - Seam 1 (`A10 -> B00`): `(x, y, z) -> (z, conj(x), y)` (weights `{1,2,4}`);
   - Seam 2 (`A12 -> B02`): `(x, y, z) -> (conj(y), z, x)` (weights `{1,2,4}`),
   we obtain a closed, connected, oriented, smooth **effective** `S^1`-manifold
   of real dimension `6` with **`8` isolated fixed points** whose **only** two
   occurrences of weight `2` both sit at the single fixed point `A11` (`m_{A11}(2) = 2`,
   `m_p(2) = 0` for all `p != A11`). Adding a third seam (`A00 -> B01` via
   `(x, y, z) -> (z, conj(x), y)`) reduces the fixed set to **`6` isolated fixed points**
   with the same property. Because dimension `<= 4` is affirmative, dimension `6`
   is sharp.
2. **Geometric Mechanism & Reconciliation with `arXiv:2202.10190v3` Lemma 4.9**:
   The involution `H = {1, -1}` fixes a four-dimensional component `F` obtained
   by gluing two complex surfaces along the two seams with **opposite**
   restricted sphere degrees (`+1` on seam 1, `-1` on seam 2), forcing `F` to be
   nonorientable with residual `S^1/H` fixed weights `A11:(1,1)`, `B10:(2,3)`,
   `B12:(2,3)`. Moreover, after only the first cross-seam `A10-B00`, the
   10-point intermediate manifold still has orientable isotropy components and
   realizes the exact common-neighbor opposite-sign pattern `(A11:-, A12:+, B02:+)`
   addressed in Jang's earlier `arXiv:2202.10190v3` Lemma 4.9 -- showing that
   input-component orientability does not survive a second geometric self-gluing.
3. **Independent Real Dimension `8` Variant (9 Fixed Points, Signature `-1`)**:
   Gluing `C = X((0,1); (0,1,2,3); (0,0,0,1))` (`CP^3`-bundle over `CP^1`) and
   orientation-reversed `D = X((0,1,4); (0,1,3); (0,0,1))` (`CP^2`-bundle over
   `CP^2`) along four explicit orientation-reversing equivariant seams yields a
   connected closed oriented smooth effective 8-manifold with `9` isolated fixed
   points, signature `-1`, Pontryagin numbers `<p_1^2, [M]> = -25`,
   `<p_2, [M]> = -10` (`7(-10) - (-25) = -45`), and sole double weight `2` at `C12`.
   All 7 cleared-denominator polynomial Atiyah-Singer `G`-signature identities
   and ABBV localization checks pass identically over `Z[t]`.

## Provenance and Literature Attribution

- Multi-point equivariant fixed-point gluings are credited to Jang
  (*J. Geom. Phys.* 219 (2026), 105715, `arXiv:2108.07560v4`, intro & Sec. 3);
  nonorientable isotropy components via orbit surgery are credited to Wiemeler
  (*Algebr. Geom. Topol.* 25 (2025), 2083-2097, `arXiv:2212.01059`); and the
  intermediate-stage comparison with Jang's multigraph framework is explicitly
  reconciled against `arXiv:2202.10190v3` (Sec. 3-4, Lemma 4.9).
- ColdHarvest `CH-121146` indexes Question 1.2 as open / not attempted. No prior
  counterexample to Question 1.2 was located in a 17-source live audit.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned `0 P0`, `1 P1`, and `0 P2`:
- **P1-1 (100% resolved in `proof.md`)**: Added the explicit analysis of the
  10-point intermediate manifold after seam 1 (`A10-B00`), its three intermediate
  component signs `(A11:-, A12:+, B02:+)`, and the exact reconciliation with
  `arXiv:2202.10190v3` Definitions 4.2 & 4.5, Proposition 4.8, and Lemma 4.9.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_jang_2605_01722v2.py` | 11,399 | `341cdbe646b21a44fc8bf67c383fdfabea06121436748033e59cfce066f2933e` | `330` bounded homogeneous actions + 6D/8D bundles, explicit gluing maps, `1,024` multiplicity profiles, 7 polynomial `G`-signature & ABBV checks (`331 B`, SHA-256 `a827c5f6da302226...`) + `48/48` physical mutations killed byte-identically (`82 B`, SHA-256 `085be98ee68d3ba8...`) |
| `verify_jang_2605_01722v2_referee.py` | 15,741 | `069472d35afedc2fea99fff56a005a1504a9c34707098ed1e4ec876ff89e1495` | Independent `29` charts, full `6x6`/`8x8` real intertwiner matrices (`det=-1` in manifold frames, exact `U J_src = J_tgt U`), restricted involution degrees `+1/-1`, exact `Z[t]` `G`-signature & ABBV on all 8 manifolds including 10-point intermediate (`465 B`, SHA-256 `5049233dad18c225...`) + `46/46` physical mutations killed byte-identically (`94 B`, SHA-256 `6ef298248719f4e1...`) |

Total independent dual-mode physical source mutations killed: **`94 / 94`** (`0` survivors).

```sh
python -B -S verify_jang_2605_01722v2.py
python -B -S -O verify_jang_2605_01722v2.py --mutations
python -B -S verify_jang_2605_01722v2_referee.py
python -B -S -O verify_jang_2605_01722v2_referee.py --mutations
```

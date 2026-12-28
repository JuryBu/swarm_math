# Mishra-Paul-Sain-Sohel (arXiv:2607.10353v2) Question 3.36: Exact Maximum Signed Reversal b(Y)-b(X) = 2k-n-1 via Rational Polyhedral Norms with Contractive Cubical Sections

## Problem Statement

For a finite-dimensional real normed space `E`, let `b(E)` denote the minimum
number of open balls avoiding `0` whose union covers the unit sphere `S_E`
(the ball-covering number introduced by Cheng, 2006). Every `m`-dimensional
real normed space satisfies the classical bounds `m + 1 <= b(E) <= 2m`.

In *On the Ball Covering Property of L(X,Y)* (`arXiv:2607.10353v2`, Section 3),
A. Mishra, K. Paul, D. Sain, and S. Sohel note that equality `b(Y) = b(X)` can
occur for subspaces (e.g. `l_1^3`), give a sufficient face-intersection
condition for inheritance (Proposition 3.37), and ask (**Question 3.36**,
`Ball_Covering_Property__BCP_.tex:1101-1114`):

> Can a subspace `Y` of a finite-dimensional real normed space `X` strictly
> require **more** origin-free open balls to cover `S_Y` than `S_X` requires,
> i.e., `b(Y) > b(X)`?

## Main Results (`proof.md`)

1. **Simultaneous Attainment of Both Classical Endpoints for Every `1 <= k < n`**:
   For any integers `1 <= k < n`, set `d = n + k` and `a = 2 / d`, and equip
   `X = R^n` with the rational polyhedral norm
   ```text
   N(x) = max( max_{1 <= j <= n} |x_j|,  a * |x_1 + ... + x_n| ).
   ```
   Let `Y = R^k x {0}^{n-k}` with its induced norm and coordinate projection `P`.
   Then:
   - `N|_Y = ||.||_infty` exactly (since `a * k = 2k / (n + k) < 1`), and
     `||P|| = 1` (so `Y` is a norm-one complemented cubical subspace);
   - **`b(X) = n + 1`** (attaining the universal lower bound), explicitly
     realized by `n + 1` closed balls avoiding `0` with centers
     `c_j = 4n e_j` (`1 <= j <= n`) and `c_0 = -2d (1, ..., 1)` and common
     radius `r = 4n - 1 / (3n + k)`, covering the entire sphere (interiors,
     ridges, and all common facet boundaries) via the positive dependence
     `d f_0 + 2 sum_{j=1}^n f_j = 0`;
   - **`b(Y) = 2k`** (attaining the universal upper bound on `l_infty^k`).
2. **Exact Maximum Signed Difference & Minimal Strict Reversal at `(4, 3)`**:
   Across all real normed isometric inclusions `Y -> X` with `dim X = n` and
   `dim Y = k`, the exact maximum signed gap is
   ```text
   max (b(Y) - b(X)) = 2k - n - 1,
   ```
   which is strictly positive if and only if `2k > n + 1`. The minimal strict
   reversal occurs at `(n, k) = (4, 3)`: `N(x) = max(||x||_infty, (2/7)|sum x_i|)`
   has a 10-facet, 22-vertex unit ball covered by **`5`** explicit closed balls
   (radius `239/15`, origin clearance `1/15`, exact worst-point sphere slack
   `17/195`), while its norm-one complemented 3D cubical hyperplane requires
   **`6`** balls (`b(Y) = 6 > 5 = b(X)`), answering Question 3.36 affirmatively.
   Moreover, choosing `a = 2 / (2n - 1)` simultaneously attains every fixed-rank
   maximum `2j - n - 1` across all proper coordinate sections `1 <= j < n`.
3. **Obstruction Explanation & Smooth-Norm Rigidity**:
   Both oblique facets `f_0 = +/-1` are disjoint from `Y` (`|f_0|_Y <= ak < 1`),
   violating the face-intersection hypothesis of Proposition 3.37 and sending
   the exposed dual functional `f_0` into the strict interior of `B_{Y*}`.
   Conversely, for any smooth ambient norm on `X`, Hahn-Banach forces `Y` to be
   smooth as well, so `b(X) = n + 1`, `b(Y) = k + 1`, and `b(Y) - b(X) = k - n`
   identically (no smooth approximation can preserve a reversal).

## Provenance and Literature Attribution

- The universal bounds `m + 1 <= b(E) <= 2m`, smooth equality `b(E) = m + 1`,
  the exposed-functional criterion, and the cube value `b(l_infty^k) = 2k` are
  explicitly credited to Cheng (*Israel J. Math.* 156 (2006), 111-123) and
  Cheng-Cheng-Shi (*Studia Math.* 192 (2009), Corollaries 2.8-2.9).
- The contribution is explicitly scoped to simultaneous finite minimum
  cardinalities for a single isometric inclusion, distinguishing
  Lin-Zhang-Zhang (2008, opposite direction `b(X) = 2n - 1 => b(Y) = 2n - 2`)
  and Liu-Liu-Lu-Zheng (*J. Funct. Anal.* 283 (2022), non-heredity of countable
  BCP in infinite dimensions). A bibliographic reference to L. Lin (2008,
  *J. Huaibei Coal Ind. Teachers Coll.*, 29(1), 18-22) is disclosed without
  full-text verification; no claim of global historical priority is made beyond
  verified sources.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned `0 P0`, `0 P1`, and `3 P2`
(`MINOR_REVISION`), all 100% resolved in `proof.md`:
- **P2-1**: Explicitly attached Cheng-Cheng-Shi (2009), Corollaries 2.8 and 2.9,
  at the first uses of the exposed-functional criterion and cube covering bound.
- **P2-2**: Scoped the result to simultaneous finite minimum cardinalities for
  a single isometric inclusion, contrasting Lin-Zhang-Zhang (2008) and
  Liu-Liu-Lu-Zheng (2022), and disclosing the unverified Chinese-print citation
  L. Lin (2008).
- **P2-3**: Explicitly wrote `j in {0, ..., n}` at the first sphere-facet
  dichotomy to include the negative oblique facet `f_0(x) = -1` verbatim.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_mishra_2607_10353v2_ball_covering.py` | 11,487 | `4cf64b678e6a353aa6787ea23be50115ac1c7950a74f2f3d433c772e3d410368` | All-rank exact rational facet, polarity, smooth-point exposure, contractive projection, and full-sphere open-ball cover certificates (`213 B`, SHA-256 `ef9f09434d41cf15...`) + `48/48` physical mutations killed byte-identically (`295 B`, SHA-256 `c9c4ea3d4bb9d249...`) |
| `verify_mishra_2607_10353v2_referee.py` | 13,509 | `6f5dcb53265ad1681b7c444376d9964e7807a37868d25318e4eddd2d53378e55` | Independent all-rank symbolic polynomial sign certificates, dual vertex enumeration (`n = 2..5`: `6..12` facets, `6..40` vertices; `(4,3)` exact `10` facets / `22` vertices and worst-point slack `17/195`), signed full-facet covers, and cube lower bound (`535 B`, SHA-256 `c6e5703cef7332bc...`) + `42/42` physical mutations killed byte-identically (`1,165 B`, SHA-256 `a254857914a07e0d...`) |

Total independent dual-mode physical source mutations killed: **`90 / 90`** (`0` survivors).

```sh
python -B -S verify_mishra_2607_10353v2_ball_covering.py
python -B -S -O verify_mishra_2607_10353v2_ball_covering.py --mutations
python -B -S verify_mishra_2607_10353v2_referee.py
python -B -S -O verify_mishra_2607_10353v2_referee.py --mutations
```

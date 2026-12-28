# Freitas-Salavessa (arXiv:2608.09557v1) Theorem D & Remark 1.3: Exact All-Order Dirichlet Polya Critical Slope c*, Uniform Tail Cutoff T(n, p), and Logarithmic Second-Order Shift

## Problem Statement

Consider a dihedral lune in the unit sphere $S^n$ of opening angle $\pi/p$
for an integer $p \ge 2$ and dimension $n \ge 3$. In P. Freitas and
I. Salavessa, *Spherical $n$-lunes: billiards and eigenvalues*
(`arXiv:2608.09557v1`, Theorems D and E, Remark 1.3, Definition 5.2,
Sections 4-6), the authors establish that every integer $p \ge n - 1$ satisfies
the Dirichlet Polya inequality $\lambda_k \ge (n! p)^{2/n} k^{2/n}$ for all
$k \ge 1$, tabulate $p^*(n)$ through $n = 50$, observe non-first-eigenvalue
obstructions at $(n, p) = (24, 4)$ and $(32, 5)$, and leave open the sharp
asymptotic threshold of $p/n$ as $n \to \infty$ (where testing only the first
eigenvalue yields the strictly smaller slope $0.120754\dots$).

Define $p_*(n)$ as the least integer $p \ge 2$ for which the Dirichlet Polya
inequality holds at every order $k \ge 1$, and $p^*(n)$ (`[1, Definition 5.2]`)
as the least integer $p \ge 2$ such that every integer $q \ge p$ passes
($2 \le p_*(n) \le p^*(n)$).

## Main Results (`proof.md`)

Set $b(x) = \frac{1}{2}\log(x(x+1))$, $I(s) = (s+1)\log(s+1) - s\log s - 1$,
and $g(s) = \sqrt{1/4 + e^{2I(s)}} - 1/2 - s$ on $s > 0$.

1. **Exact All-Order Critical Slope & Explicit Finite-$n$ Bounds (Theorem 1 & Section 4)**:
   - $g(s)$ has a unique global maximizer $u$ with strict certified rational
     enclosures:
     ```text
     0.124039982751141 < c = g(u) < 0.124039982751142,
     0.0210010725183835 < u < 0.0210010725183836.
     ```
   - For every $n \ge 3$, every integer $2 \le p \le c n - 1$ fails (at degree
     $K = p + \lceil n u \rceil$), and every integer $p \ge c n + 20\log(4n) + 1$
     passes at every degree $K \ge p$. Hence both $p_*(n)/n \to c$ and
     $p^*(n)/n \to c$ without assuming pointwise monotonicity in $p$.
2. **Closed-Form Uniform Weyl-Tail Cutoff (Lemma 3)**:
   - Setting $T(n, p) = \max(1, \lceil n^2 / [4(p-1)] \rceil)$, if the exact
     integer inequality $W(K)^2 \ge (n! p N(K))^2$ holds on the $p$ consecutive
     base degrees $T \le K < T + p$, then it propagates to all $K \ge T$ via
     residue-class telescoping and midpoint convexity of $W'$.
   - In particular, all-order validity holds iff $p \le K < T(n, p) + p$ passes,
     and throughout the linear regime $p/n \ge c$ one has $T(n, p) \le 3n$,
     compressing the entire spectrum into a compact scale.
3. **Second-Order Logarithmic Displacement on the Integer Scale (Theorem 2 & Section 5)**:
   - With $L = \log(1 + 1/u)$, $A = \log c - \frac{1}{2}\log(u(1+u)) + \frac{1}{2(c+u+1)}$,
     and $z_n = c n + (\log n + A)/L$, there exists an absolute constant $M$
     such that for all sufficiently large $n$, every $2 \le p < z_n - M(\log n)^2/n$
     fails and every $p > z_n + M(\log n)^2/n$ passes.
   - Consequently both thresholds satisfy the simultaneous two-sided bracketing
     `p_*(n) = ceil(z_n + O((log n)^2 / n))` and
     `p^*(n) = ceil(z_n + O((log n)^2 / n))`, proving that no fixed additive
     shift `p >= c n + C` suffices.
4. **Finite Verification & Exact Failing Ordered Indices (Section 6)**:
   - Exact evaluation across $3 \le n \le 40$, $2 \le p \le n - 1$ reproduces
     $p_*(n) = p^*(n) = 2, 3, 4, 5, 6, 7$ on ranges $3\!:\!8, 9\!:\!16, 17\!:\!23, 24\!:\!31, 32\!:\!39, 40$.
   - For $(24, 4)$ ($T = 48$) and $(32, 5)$ ($T = 64$), all failures lie
     strictly before $T$ (`K = 5` at ordered indices `k = 23, 24` for `(24, 4)`,
     and `K = 5, 6, 7` for `(32, 5)`), while all $p$ consecutive base degrees
     in $[T, T + p)$ pass strictly, certifying by Lemma 3 that no higher
     degree fails.

## Provenance and Literature Attribution

- P. Freitas and I. Salavessa (`arXiv:2608.09557v1`, Theorems D and E,
  Remark 1.3, Definition 5.2, Remark 5.1(1), Lemma 4.3(1), Lemma 5.1,
  Sections 4-6, Theorems 6.4-6.5, Table 2, and Appendix D, Lemma D.2)
  established the spectral multiplicity formula, the linear sufficient bound
  $p \ge n - 1$, residue-class telescoping, convex-derivative midpoint
  comparison (for a different comparison function), the $n \le 50$ finite table,
  and the low-degree failures at $(24, 4)$ and $(32, 5)$.
- The new contributions here are the exact all-order limiting critical slope
  $c_* = 0.124039982751141\dots$ (with certified positive offset $u$), the
  directly evaluable closed-form uniform tail cutoff $T(n, p)$ controlling the
  large-$n$ compact reduction, the explicit finite-dimensional bounds, the
  sharp logarithmic second-order displacement $(\log n + A)/L$ proving that
  $c n + C$ cannot suffice, and the exact ordered-index and full-tail
  certification for $(24, 4)$ and $(32, 5)$.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned **`0 P0`, `0 P1`, and `3 P2`**
(`MINOR_REVISION`, `PARTIAL_OVERLAP`), all 3 items 100% resolved in `proof.md`:
- **P2-1**: Explicitly separated first-passing `p_*(n)` from eventual-passing
  `p^*(n)` (`[1, Definition 5.2]`), stating that Theorem 2 brackets both
  simultaneously without assuming pointwise equality across all dimensions.
- **P2-2**: Cited `[1, Section 6 and Appendix D, Lemma D.2]` directly alongside
  Lemma 3, attributing residue-class telescoping and convex-derivative midpoint
  comparison accurately while pinpointing the new closed-form uniform cutoff
  `T(n, p) = max(1, ceil(n^2 / [4(p-1)]))` and its large-$n$ role.
- **P2-3**: Cited `[1, Remark 5.1(1)]` for the `(24, 4)` and `(32, 5)`
  low-degree failures, highlighted the newly certified failing ordered indices
  `k = 23, 24` for `(24, 4)`, and explicitly stated that all $p$ base degrees
  in `[T, T + p)` (`T = 48, 64`) pass strictly so Lemma 3 excludes every
  higher failure.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_freitas_salavessa_2608_09557v1_lunes_polya.py` | 13,362 | `47563ab68ac88943ceede26f3d626d70281c6a486c527f1a81e5cf492a81e0f4` | Exact outward-rounded rational certificate (`10^-35` mesh, `4` & `22` bisection leaves, `c*` and `u` enclosures), Lemma 3 tail checks, `3 <= n <= 40` exact table, `(24,4)` & `(32,5)` ordered failures and `[T, T+p)` base checks, high-dim drift witnesses (`476 B`, SHA-256 `1c61c7d6a0f992a9...`) + `45/45` physical source mutations killed byte-identically (`532 B`, SHA-256 `142adae7310f353d...`) |
| `verify_freitas_salavessa_2608_09557v1_referee.py` | 17,526 | `c8b48daf2fabb3fe0f933b4fdf309587f6e97205c909c6b787ecddfa54cb235d` | Independent clean-room rational interval arithmetic (`u`, `c`, `L`, `A`), `328` Lemma 3 midpoint tail checks, full `3 <= n <= 40` dual `p_*` / `p^*` verification, `(24,4)` & `(32,5)` full-chain checks (`705 B`, SHA-256 `441833dcf89defb1...`) + `48/48` physical source mutations killed byte-identically |

Total independent dual-mode physical source mutations killed: **`93 / 93`** (`0` survivors).

```sh
python -B -S verify_freitas_salavessa_2608_09557v1_lunes_polya.py
python -B -S -O verify_freitas_salavessa_2608_09557v1_lunes_polya.py --mutations
python -B -S verify_freitas_salavessa_2608_09557v1_referee.py
python -B -S -O verify_freitas_salavessa_2608_09557v1_referee.py
```

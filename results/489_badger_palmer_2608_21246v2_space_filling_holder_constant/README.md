# Badger-Palmer (arXiv:2608.21246v2) Question 4.4: Dimension-Independent Holder Constant <= 24 (Supremum) and <= 8*sqrt(15) (Euclidean) for Critical Space-Filling Surjections I^m -> I^(m+1)

## Problem Statement

Let $I = [0, 1]$ and $m \ge 1$. Any $\beta$-Holder surjection
$I^m \to I^{m+1}$ satisfies $\beta \le \alpha := m/(m+1)$. In M. Badger and
K. Palmer, *Space-filling surfaces: sharp Holder continuous parameterizations
from squares to cubes* (`arXiv:2608.21246v2`, Theorem 1.1 and Question 4.4,
`\label{q:constant}`), the authors construct $\alpha$-Holder surjections
$I^m \to I^{m+1}$ for all $m \ge 2$ with supremum-norm Holder constant
$2^{m+2}(2^m - 1)$, and ask:

> Do there exist $m/(m+1)$-Holder maps from $[0, 1]^m$ onto $[0, 1]^{m+1}$
> whose Holder constants are bounded by a universal constant (independent of
> $m$)?

## Main Results (`proof.md`)

We answer Question 4.4 affirmatively in every dimension $m \ge 1$:

1. **Dimension-Independent Supremum-Norm Bound (`<= 24`)**:
   - For $m \ge 2$ with $M = 2^m$, take the translated planar X-shaped
     self-similar set $E \subset I^2$ with digits
     $D = \{(a, b) \in \{0, \dots, M-1\}^2 : b = a \text{ or } b = M - 1 - a\}$
     and its $\alpha$-Holder parameterization $g : I \to E$ (`[1, Prop. 2.1]`,
     $[g]_\alpha \le 4$); the product map $G : I^m \to E^m$ retains
     $[G]_\alpha \le 4$ in $\ell_\infty$.
   - Replace dimension-growing projections with the **sparse chain linear map**
     ```text
     A((u_1, v_1), ..., (u_m, v_m)) = (u_1, u_2 + 2 v_1, ..., u_m + 2 v_{m-1}, v_m),
     ```
     whose rows have disjoint supports, exact operator norms
     $\|A\|_{\infty \to \infty} = 3$ and $\|A\|_{2 \to 2} = \sqrt{5}$
     (independent of $m$), and Gram matrix
     $A A^\top = \operatorname{diag}(1, 5, \dots, 5, 1)$.
   - **Simultaneous Digit Lifting (Lemma 1)**: Reduction of $A$ modulo $M = 2^m$
     is a bijection $D^m \to (\mathbb{Z}/M\mathbb{Z})^{m+1}$ (proved by
     comparing the last differing reflection bit $j$, forcing
     $v_2(b_m - b'_m) = m - j < m$, with an explicit top-down bit-recovery
     inverse).
   - **Full-Torus Coverage & Continuous Folding (Lemma 2 & Section 4)**:
     Signed base-$M$ carry iteration hits every $M^{-k}$-grid point on the
     torus $\mathbb{R}^{m+1}/\mathbb{Z}^{m+1}$, so compactness yields
     $q(A(E^m)) = \mathbb{R}^{m+1}/\mathbb{Z}^{m+1}$. Composing with the
     coordinatewise period-1, globally 2-Lipschitz fold
     $h(t) = 2\operatorname{dist}(t, \mathbb{Z})$ gives a continuous
     surjection $F_m = H \circ A \circ G : I^m \to I^{m+1}$ with
     ```text
     ||F_m(x) - F_m(y)||_inf <= 2 * 3 * 4 * ||x - y||_inf^alpha = 24 ||x - y||_inf^alpha.
     ```
   - For $m = 1$, the classical Hilbert curve satisfies the bound with
     supremum constant $4$ and Euclidean constant $4\sqrt{2}$.
2. **Dimension-Independent Euclidean Bound (`<= 8*sqrt(15) < 32`)**:
   - Applying planar norm comparison ($4\sqrt{2}$), concavity of $t^\alpha$,
     $\|A\|_{2\to 2} = \sqrt{5}$, Euclidean 2-Lipschitz folding, and the
     elementary inequality $m \le (3/2)^{m+1}$ yields
     `||F_m(x) - F_m(y)||_2 <= 8*sqrt(10) * m^(1/(2(m+1))) * ||x - y||_2^alpha <= 8*sqrt(15) * ||x - y||_2^alpha`.

## Provenance and Literature Attribution

- M. Badger and K. Palmer (`arXiv:2608.21246v2`, Proposition 2.1, Theorem 1.1,
  Question 4.4, Section 4.2) constructed the planar X-set parameterization
  with $[g]_\alpha \le 4$ and posed Question 4.4.
- E. V. Shchepin (`arXiv:2610.36766`, Theorem 6) quotiented the 1D sum output
  of R. Stong's projection (`Discrete Comput. Geom.` 20 (1998), 131-138)
  modulo $\mathbb{Z}$, leaving a dimension-dependent factor $2^m - 1$.
- At $m = 2$, $A$ agrees with Stong's 3D matrix up to input/output
  permutations, and the public demonstration `https://mino.mobi/arnold/`
  (accessed 2026-12-28) folds the summed coordinate via a period-2 triangle
  wave for $m = 2$.
- J. C. Lagarias and Y. Wang (`J. London Math. Soc.` 54 (1996), 161-179)
  developed integral self-affine standard digit theory.
- The new contributions here are the all-dimension sparse $(1, 2)$-chain $A$,
  its complete residue bijection modulo $2^m$ onto $(\mathbb{Z}/2^m\mathbb{Z})^{m+1}$,
  full-torus folding, and the resulting dimension-independent supremum (`<= 24`)
  and Euclidean (`<= 8*sqrt(15) < 32`) Holder bounds for every $m \ge 1$.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned **`0 P0`, `0 P1`, and `2 P2`**
(`MINOR_REVISION`, `PARTIAL_OVERLAP`), both items 100% resolved in `proof.md`:
- **P2-a**: Added an explicit *Relation to prior constructions* paragraph in
  Section 3 separating Shchepin's `Theorem 6` 1D cylinder quotient (with
  $2^m - 1$ factor), Stong's $m=2$ matrix, and the $m=2$ `mino.mobi/arnold/`
  triangle-wave folding page (cited with access date `2026-12-28`) from the
  new all-dimension $(1, 2)$-chain, complete residue bijection, and uniform
  Holder bounds.
- **P2-b**: Replaced the ambiguous boundary-point wording in the $m=1$
  Hilbert-curve paragraph with the deterministic cell assignment
  `min(4^k - 1, floor(4^k u))`, eliminating any risk of independently choosing
  non-adjacent closed intervals at shared dyadic endpoints.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_badger_palmer_2608_21246v2_holder_constant.py` | 15,645 | `9f4f31945d1c9ae9409ddba23d8e3b90dd5f386e25f0cd0faa1c6355942156bc` | Exact finite controls (`4,164` words, `4,352` meshes, `768` signed/parity tests, `37,443` curve pairs, `2,000` product pairs, Hilbert quadrants depth `1..5`, Gram matrices `m=1..64`, `2,000` Euclidean samples; `328 B`, SHA-256 `30ac014737284424...`) + `48/48` physical single-line mutations killed byte-identically (`96` fresh subprocesses, `151 B`, SHA-256 `0efd8b788f0d09fa...`) |
| `verify_badger_palmer_2608_21246v2_referee.py` | 13,162 | `a5065f8478aebed016fe3cdcd31c569c9a11f988f8332602bbd14032a7b839fc` | Independent clean-room reconstruction across `m = 1..7` (`6,324` digit tests, `1,755` signed grid & corner witnesses, `1,400` curve pairs, `1,200` product pairs, exact operator norms & `960` squared Euclidean bound; `251 B`, SHA-256 `073e0a1b43cbdd48...`) + `44/44` physical single-line mutations killed byte-identically |

Total independent dual-mode physical source mutations killed: **`92 / 92`** (`0` survivors).

```sh
python -B -S verify_badger_palmer_2608_21246v2_holder_constant.py
python -B -S -O verify_badger_palmer_2608_21246v2_holder_constant.py --mutations
python -B -S verify_badger_palmer_2608_21246v2_referee.py
python -B -S -O verify_badger_palmer_2608_21246v2_referee.py
```

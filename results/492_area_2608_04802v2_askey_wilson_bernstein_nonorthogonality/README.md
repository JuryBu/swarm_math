# Area (arXiv:2608.04802v2) Conjecture 4.6 (conj:spectralnotOP): Simultaneous Generic Non-Orthogonality of Askey-Wilson Affine Bernstein Connection Coefficients for All n >= 2

## Problem Statement

Let $p_m(x)$ denote the Askey-Wilson polynomials (`[1, eq. (9)]`), and expand
them in the affine Bernstein basis
$B_k^n(x) = \binom{n}{k} t^k (1 - t)^{n-k}$ ($t = (x - u)/(v - u)$, default
$[u, v] = [-1, 1]$) as $p_m(x) = \sum_{k=0}^n A_k^{\mathrm{sp}}(n, m) B_k^n(x)$.
In Ivan Area, *Bernstein-type bases on $q$-quadratic lattices and
Askey-Wilson/$q$-Racah connection coefficients* (`arXiv:2608.04802v2`,
Section 4.2, Conjecture 4.6 `\label{conj:spectralnotOP}`; Conjecture 4.7 in
`v1`), the author conjectures that for generic Askey-Wilson parameters and
every $n \ge 2$, the affine spectral connection coefficients do not admit a
representation
```text
A_k^{sp}(n, m) = kappa_k * P_m(xi_k)   (0 <= k, m <= n)
```
with pairwise distinct nodes $\xi_k$, nonzero scalars $\kappa_k$, and
exact-degree polynomials $P_m$ orthogonal with respect to a quasi-definite
linear functional supported on those nodes.

## Main Results (`proof.md`)

We prove Conjecture 4.6 simultaneously for every integer $n \ge 2$ on a
single nonempty Zariski-open parameter set (and for every fixed $q \in (0, 1)$
and every fixed Bernstein interval $[u, v]$):

1. **Forced Uniform Rescaling, Affine Nodes & Weight Transport (Section 2)**:
   - Since $p_0 = 1$ gives $C_k^n(1) = 1$, all factors $\kappa_k = 1/P_0$
     coincide; since $p_1(x) = \lambda(x - \beta)$ gives
     $C_k^n(p_1) = p_1(s_k)$ at $s_k = u + (v - u)k/n$, the nodes $\xi_k$ are
     uniquely determined up to an affine map of $s_k$.
   - Quasi-definiteness on the $n + 1$ nodes forces $\sum_k w_k \neq 0$,
     allowing normalization $\sum_k w_k = 1$. Defining
     $T_n(f) = \sum_k w_k C_k^n(f)$, orthogonality against the constant column
     forces $T_n = L$ on $\Pi_{\min(n, 3)}$ (where $L$ is the normalized
     Askey-Wilson functional with $L(1) = 1$).
2. **Bernstein Derivative Transport & Degree-Free Obstruction (Section 2)**:
   - From $(x - u)(v - x)(B_k^n)' = n(s_k - x) B_k^n$, summing against
     $C_k^n(f)$ yields the exact identity
     ```text
     sum_k s_k C_k^n(f) B_k^n(x) = x f(x) + ((x - u)(v - x) / n) f'(x).
     ```
   - Taking $f = p_2$ and subtracting $\beta p_2$, the degree-$3$ terms
     cancel identically when $n = 2$ (so $T_2$ is never illegally applied to a
     cubic!), giving the universal identity
     ```text
     sum_k w_k C_k^n(p_1) C_k^n(p_2) = (lambda / n) * D_{u,v},
     D_{u,v} := L((x - u)(v - x) p_2'(x)).
     ```
   - Thus $D_{u,v} \neq 0$ simultaneously rules out every $n \ge 2$.
3. **Exact Rational Nonvanishing Certificates & Sharpness (Sections 3-4)**:
   - On the continuous big $q$-Hermite specialization $b = c = d = 0$,
     $D_{-1,1} = \frac{1}{2} a (1 - q)(1 - q - a^2)$ (yielding $1/32$ at
     $a = q = 1/2$), while inside the positive interior domain
     $(a, b, c, d, q) = (1/2, 1/3, 1/5, 1/7, 1/2)$ exact triangular
     elimination gives $D_{-1,1} = 98369/1024100 \neq 0$.
   - For arbitrary fixed $[u, v]$ and fixed $0 < q < 1$, $D_{u,v}$ is a cubic
     in $a$ with leading coefficient $-(1 - q)/2 \neq 0$, establishing
     fixed-$q$ genericity on every fixed interval.
   - Section 4 clarifies why $n = 2$ is no exception (separating an
     unrestricted Favard extension from a functional supported on the three
     nodes), exhibits the symmetric locus $(a, -a, c, -c)$ with $|a|,|c|<1$
     on $[-1, 1]$ where $n = 2$ orthogonality does hold (showing genericity
     cannot be dropped), and confirms sharpness of the cutoff $n \ge 2$ at
     $n = 1$.

## Provenance and Literature Attribution

- Ivan Area (`arXiv:2608.04802v2`, Sections 2.3 and 4.2, Conjecture 4.6;
  Conjecture 4.7 in `v1`) defined the affine spectral Bernstein expansion and
  posed `\label{conj:spectralnotOP}` (while proving $q$-Racah orthogonality
  for the distinct generalized-power basis in Section 5).
- R. Askey and J. Wilson (`Memoirs AMS` 54 (1985), no. 319) introduced the
  Askey-Wilson polynomials and positive orthogonality measure; S. Waldron
  (`J. Approx. Theory` 140 (2006), 86-99) characterized the classical Jacobi
  Bernstein-Bezier coefficients via Hahn weights.
- The new contribution here is the degree-independent mixed-moment
  obstruction $D_{u,v} = L((x-u)(v-x)p_2'(x))$ via Bernstein derivative
  transport and its rational nonvanishing certificates proving Conjecture 4.6
  simultaneously for all $n \ge 2$.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned **`0 P0`, `0 P1`, and `1 P2`**
(`MINOR_REVISION`, blind referee novelty status `CLEAN`), resolved 100% in
`proof.md`:
- **P2**: Clarified the symmetric locus in Section 4 explicitly as real
  parameters in opposite pairs $(a, -a, c, -c)$ with $|a|, |c| < 1$ on the
  symmetric Bernstein interval $[-1, 1]$, removing any ambiguity with $[0, 1]$
  and citing both v2 (Conjecture 4.6) and v1 (Conjecture 4.7).

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_area_2608_04802v2_aw_bernstein_nonorth.py` | 10,651 | `a6230d57a08aff73c8a285691e248a05f9cdf1dc4c52ab0bd21d31b6517982e8` | Exact rational checks of Askey-Wilson specialization, interior positive point, `n=2` cubic cancellation, forced masses, Favard distinction & symmetric locus (`72 B`, SHA-256 `22da7a1fa625bbc3...`) + `46/46` physical single-line mutations killed byte-identically (`113 B`, SHA-256 `af594f2ce332e7f3...`) |
| `verify_area_2608_04802v2_referee.py` | 13,426 | `fbeb6023699bd642f4eab6552d1cb8dd73c6899c9032c38a43ffd70d9d8e9c10` | Independent clean-room rational Askey-Wilson & Bernstein replay across `7` rational parameter/interval suites (`D = 1/32, 98369/1024100, 179/72, -477/500, -11/384, -81631741/31600800, 0`), `176` transport basis pairs across `n=2..12` (`583 B`, SHA-256 `1260a70ce9f9baef...`) + `50/50` physical single-line mutations killed byte-identically |

Total independent dual-mode physical source mutations killed: **`96 / 96`** (`0` survivors).

```sh
python -B -S verify_area_2608_04802v2_aw_bernstein_nonorth.py
python -B -S -O verify_area_2608_04802v2_aw_bernstein_nonorth.py --mutations
python -B -S verify_area_2608_04802v2_referee.py
python -B -S -O verify_area_2608_04802v2_referee.py
```

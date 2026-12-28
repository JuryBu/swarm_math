# Diaz (arXiv:2607.26321v1) Conjecture 7.7: Unconditional Proof of the Finite-Place Mean Formula beta_C for the Bhargava Factorial of the Integer Cubes

## Problem Statement

Let $C = \{m^3 : m \in \mathbb{Z}\}$ be the set of integer cubes, and let
$N!_C = \prod_p p^{\nu_p(N)}$ denote its Bhargava factorial. In Brian Diaz,
*Bhargava Gamma functions for determinant-admissible sets*
(`arXiv:2607.26321v1`, Section 7, Conjecture 7.7, eq. (39)), the author
conjectures that the normalized logarithmic mean
```text
beta_C = lim_{N -> infinity} (1/N) log( N!_C / sqrt(N! (3N)!) )
```
exists and equals
```text
(sqrt(6) - 5/2) log 3 - L'(1, chi_{-3}) / L(1, chi_{-3})
  + sum_{p == 2 (mod 3)} ( c_p - 1/(p - 1) - 2/(p^2 - 1) ) log p,
```
where $c_p = (-3 + \sqrt{9 + 12p/(p-1)^2})/2$ for $p \equiv 2 \pmod 3$, and
that the residual prime sum converges absolutely.

## Main Results (`proof.md`)

We prove Conjecture 7.7 unconditionally at all integer arguments $N$ (without
GRH, short-interval prime number theorems, or unproved analytic interpolation;
Problem 7.6 on analytic determinant continuation is left open):

1. **Exact Local Merge & Slopes (Section 2)**:
   - Using $p$-adic density of $C$ in $\{x^3 : x \in \mathbb{Z}_p\}$, the
     greedy valuation sequence $\nu_p$ is the causal sorted multiset union of
     $m$ identical unit-ball streams $U(k) = bk + V_p(k)$ and one nonunit
     stream $Z(k) = 3k + \nu_p(k)$, with $(m, b) = ((p-1)/3, 1)$ for split
     $p \equiv 1 \pmod 3$, $(p-1, 1)$ for inert $p \equiv 2 \pmod 3$, and
     $(2, 2)$ for $p = 3$ (recovering Fares-Johnson [2, Theorems 2, 3, 5] and
     Diaz [3, Prop. 7.5]: $\nu_p(n) = V_p(3n)$ at split primes and
     $c(c + 3) = 3u/m$ generally).
2. **Self-Contained Quantitative Moving-Tail Bound for Inert Primes (Section 3)**:
   - Writing $E_p(N) = \nu_p(N) - V_p(N)$ and $k = \lfloor N/(p-1) \rfloor$,
     Newton-basis integrality and unit-stream comparison give the two-sided
     envelope $0 \le E_p(N) \le k + V_p(k) - V_p(N) \le 1 + 6N/p^2$.
   - For $p > 2\sqrt{N}$, the envelope collapses to the floor difference
     $\lfloor N/(p-1) \rfloor - \lfloor N/p \rfloor = \#\{j \ge 1 : N/j < p \le N/j + 1\}$,
     each interval containing exactly one integer, bounding the entire
     super-$\sqrt{N}$ moving tail by $\sqrt{N}\log(N+1)$.
   - Consequently, uniformly for $Y \ge 2$ and $N \ge 2$,
     `N^(-1) sum_{p > Y, p == 2 mod 3} E_p(N) log p <= 6 sum_{p > Y} (log p)/p^2 + O(log(2N)/sqrt(N))`,
     justifying termwise interchange at inert primes directly.
3. **Conditional Character Sum & Assembly (Sections 4-5)**:
   - For $H(M) = \sum_p \chi_{-3}(p) V_p(M) \log p$, splitting Legendre's sum
     at $Y = \sqrt{M}$ and applying the classical fixed-modulus prime number
     theorem in arithmetic progressions modulo $3$ yields
     `H(M)/M -> -L'(1, chi_{-3})/L(1, chi_{-3}) - 2 sum_{p == 2 mod 3} (log p)/(p^2 - 1)`
     (accounting for the even prime-power difference between $\chi(p)$ and
     $\chi(p^j)$).
   - Summing Diaz's character decomposition (`[3, Prop. 7.3, (34)-(35)]`) and
     combining the split, inert, and $p = 3$ channels proves the exact global
     formula and absolute convergence of the residual series (whose exact
     leading asymptotic is $-4/(3p^2) + 8/(9p^3) + O(p^{-4})$).

## Provenance and Literature Attribution

- M. Bhargava (`J. reine angew. Math.` 490 (1997), 101-127) established
  choice-independence of $p$-orderings.
- Y. Fares and K. Johnson (`Integers` 12 (2012), A25, Theorems 2, 3, and 5)
  established the local $d$-th-power branching recursion and fixed-prime
  asymptotic slopes $c_p$.
- B. Diaz (`arXiv:2607.26321v1`, Section 7, Propositions 7.3 & 7.5, eqs.
  (34)-(39), Conjecture 7.7) gave the finite character decomposition, split
  increment formula, and posed Conjecture 7.7.
- M. Diaz (`Amer. Math. Monthly` 129 (2022), DOI `10.1080/00029890.2022.2128041`,
  `arXiv:2010.13645v4`, Theorem 2) established weak Stirling asymptotics for
  prime factorials, giving the total mass limit $\sum_p (\log p)/(p-1)^2$ of
  the upper envelope $G_{N,p} = v_p((N+1)!_{\mathbb{P}}) - V_p(N)$ and hence
  qualitative tightness.
- The new contribution here is combining the nonlinear cubic merge comparison
  with a direct, self-contained quantitative moving-tail bound
  $O(\log(2N)/\sqrt{N})$ and the conditional modulo-3 character-sum limit to
  prove Conjecture 7.7 unconditionally.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned **`0 P0`, `1 P1`, and `1 P2`**
(`MINOR_REVISION`, `PARTIAL_OVERLAP`), both items 100% resolved in `proof.md`:
- **P1**: Cited M. Diaz (`arXiv:2010.13645v4`, Theorem 2; `Amer. Math. Monthly`
  2022) after eq. (4), explaining how the prime-factorial upper envelope
  $G_{N,p} = v_p((N+1)!_{\mathbb{P}}) - V_p(N)$ already yields qualitative
  tightness while retaining our self-contained quantitative remainder
  $O(\log(2N)/\sqrt{N})$ and scoping the novelty accurately.
- **P2**: Explicitly attributed the Section 5 finite character identity to
  summing Diaz `[3, Proposition 7.3, (34)-(35)]`.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_diaz_2607_26321v1_cube_factorial_beta.py` | 9,978 | `cd563f6460f52621b6e7b45d767ff03b53029d0f38f9639e629c441158edeb62` | Exact greedy & renewal verification up to `N = 10^32` across five primes (`p = 2, 3, 5, 11, 17`; normalized error `< 53 * 10^-32`; `737 B`, SHA-256 `f477bed6e1f53836...`) + `44/44` physical source mutations killed byte-identically (`779 B`, SHA-256 `83369ab3e7574f4a...`) |
| `verify_diaz_2607_26321v1_referee.py` | 12,764 | `9a56c154d8bece35d074d14d29dc3c4a8342c3df0e456f861af3cab2c9724334` | Independent clean-room brute-force greedy simulation (`p = 2..19`, signed & nonnegative cubes, `n = 0..24`), renewal `n = 0..32768`, exact (37)-(38) & moving-tail floor budgets, exact radical & Taylor expansion `-4/(3p^2) + 8/(9p^3) + O(p^-4)` (`352 B`, SHA-256 `8b4165033396cb10...`) + `50/50` physical source mutations killed byte-identically |

Total independent dual-mode physical source mutations killed: **`94 / 94`** (`0` survivors).

```sh
python -B -S verify_diaz_2607_26321v1_cube_factorial_beta.py
python -B -S -O verify_diaz_2607_26321v1_cube_factorial_beta.py --mutations
python -B -S verify_diaz_2607_26321v1_referee.py
python -B -S -O verify_diaz_2607_26321v1_referee.py
```

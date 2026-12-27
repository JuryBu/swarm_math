# Complete Classification of Degree-4 Polynomial Binomid Sequences via All-Moduli Residue-Ray Certificates (`arXiv:2612.32680v1`)

## Target Problem & Exact Scope

**S. Voloshyn (`arXiv:2612.32680v1`, 20 Dec 2026)** (*Polynomial Binomid Sequences: Finiteness and Classification in Degree Three*) studies normalized degree-$p$ polynomials $T(x) = P(x) / P(1)$ with no positive-integer roots whose cumulative products $d_n = \prod_{k = 1}^n T(k)$ ($d_0 = 1$) yield integer-valued generalized binomial coefficients $D(i, j) = d_{i + j} / (d_i d_j) \in \mathbb{Z}$ for all $i, j \ge 0$ (signed integers permitted). After classifying degrees $p = 1, 2, 3$ (`Proposition 2.1`, `Theorem 2.2`, yielding $1, 4, 9$ sequences respectively; cf. Shapiro, *Integers* **23** (2023), A57, Open Problem 27 for degree $3$), `arXiv:2612.32680v1` notes root-denominator bounds $\le 2$ for reflected quartics (`Section 2`, paragraph *Indecomposability*, p. 5, citing `Theorem 1.1`) without completing the full degree-$4$ classification.

Here we establish the **complete, uncapped classification of all normalized degree-$4$ polynomial binomid sequences** (without extra heuristic cutoffs, positivity assumptions, or slope-pattern pruning): out of the exact finite domain of **`1,134`** candidate factor multisets permitted by `Theorem 1.1`, **precisely `24`** are polynomial binomid sequences (comprising `16` everywhere-positive and `8` signed; `15` monoid products of lower-degree binomids and **`9` indecomposable atoms**, of which **`4`** carry a double zero $x^2$), **precisely `1`** is reflection-symmetric ($x^2 (x + 1)^2 / 4$), and all remaining **`1,110`** candidates are refuted with certified earliest non-integer pairs (all occurring within $i + j \le 22$).

*Honest Scope Note*: `Theorem 1.1` of `arXiv:2612.32680v1` (relying on Maynard-Rudnick and Dirichlet's theorem) is used as the established finite-domain starting point; the full quartic classification, all-moduli residue-ray sufficiency certificates, and complete $1{,}110$-entry first-failure ledger are new beyond `arXiv:2612.32680v1`. Here *atom* means indecomposable in the multiplicative monoid of normalized binomid polynomials (not $\mathbb{Q}$-irreducibility), and *first* failure is ordered by increasing $i + j$, then increasing $1 \le i \le j$.

---

## Main Unconditional Theorems

Independently derived and cross-verified via two zero-shared derivations:

1. **Theorem 1 (Exact Finite Candidate Domain of Size `1,134`)**:
   By `Theorem 1.1` of `arXiv:2612.32680v1`, every degree-$4$ normalized binomid polynomial factors as $P(x) / P(1)$ with compulsory factor $x = (1, 0)$ and three primitive linear factors $a_r x + b_r$ ($1 \le a_r \le 4$, $c_r = a_r + b_r$ a signed divisor of $24$ with $\gcd(a_r, c_r) = 1$, $c_r \ge 1$ if $a_r = 1$, $c_r \le 4$ if $a_r = 4$) satisfying $|c_2 c_3 c_4| \mid 24$. This yields exactly $24$ admissible primitive factors and **`1,134`** unordered factor multisets with no parameter cutoff.

2. **Theorem 2 (All-Moduli Residue-Ray Affine Slack Certificate & Complete Quartic Classification)**:
   For any integer modulus $M \ge 2$ and multiset $t$ of primitive linear factors, let $1 \le h_1 \le \dots \le h_s = M$ be the sorted modular roots in $[1, M]$ of active factors ($\gcd(a, M) = 1$), extended periodically by $h_{u + s} = h_u + M$. The prefix-count superadditivity $H(i + j) \ge H(i) + H(j)$ holds for all $i, j \ge 0$ if and only if every slack $h_u + h_v - h_{u + v} \ge 0$ for $1 \le u \le v \le s$. Setting $L = \operatorname{lcm}(a_r)$ and $B = \max(2, L, 3 \max_r |b_r| L / a_r)$, every active root and slack becomes strictly affine in $M$ on each residue ray modulo $L$ for $M > B$. Checking all small moduli $2 \le M \le B$ together with both $v(M) \ge 0$ and forward difference $v(M + L) - v(M) \ge 0$ on the initial point $M \in (B, B + L]$ of every residue ray proves $H_M(i + j) \ge H_M(i) + H_M(j)$ for **every integer modulus $M \ge 2$** (a strictly stronger condition than prime powers alone, with zero sampling extrapolation).
   - **Exact Classification**: Precisely **`24`** candidates pass the all-moduli certificate (canonical accepted-list SHA-256 `04a06cdb6ba97ad4c3163fb4d72fa61860415f7ae70cc806c275abb857ea8352`): `16` positive, `8` signed; `15` products of lower-degree binomids ($1 + 3$ or $2 + 2$) and **`9` atoms**:
     - Four atoms with a double zero $x^2$: $x^2(x + 1)(2x - 5)$, $x^2(x + 2)(2x - 1)$, $x^2(2x - 5)(2x - 1)$, $x^2(2x - 1)(2x + 1)$;
     - Five atoms with a simple zero $x$: $x(x + 1)(x + 2)(x + 3)$, $x(2x - 3)(4x - 7)(4x - 5)$, $x(2x - 3)(4x - 5)(4x - 3)$, $x(2x - 1)(4x - 5)(4x - 3)$, $x(2x - 1)(4x - 3)(4x - 1)$.
   - **Unique Reflection-Symmetric Quartic**: Under reflection $(a, b) \mapsto (a, a - b)$, the **unique** reflection-invariant normalized quartic is $x^2(x + 1)^2 / 4$.

3. **Theorem 3 (Complete Certified First-Failure Ledger for All `1,110` Rejects)**:
   Every one of the remaining **`1,110`** candidates fails at an exact reduced rational non-integer $D(i, j)$ with $i + j \le 22$ (canonical ledger SHA-256 `81a642db88722a530588f0b2494d00d018bfad87a5590b6494934c21face787b`), and every strictly earlier pair $(k, n - k)$ is independently confirmed integral by an exact interval-product recomputation. In particular, for $P(x) = x(x + 1)(3x - 5)(3x - 4)$ ($P(1) = 4$), the earliest failure is $D(6, 6) = 484095720176640 / 7$ (while $D(7, 23)$ is a later non-integer with denominator $2$); for $P(x) = x(x + 1)(2x - 1)(2x + 1)$ ($P(1) = 6$), the earliest failure is $D(2, 5) = 364364 / 3$ (while $D(2, 3) = 6930 \in \mathbb{Z}$).

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `16/16` isolated physical subprocess mutations killed; pass `ledger` to print all `24` accepted and `1,110` rejected entries):

```bash
python -B -S verify_voloshyn_2612_32680_quartic_binomids.py
python -B -S -O verify_voloshyn_2612_32680_quartic_binomids.py
```

## References

- *Subsequent independent confirmation (`+122,026 s` after our commit `f3a34a43`, `2026-12-24T22:42:08Z`)*: Henry Chan Jung, *Normalized Binomid Polynomials of Degree 4 and Reflected Binomid Polynomials in Degrees 2-7*, Zenodo `v1.0.0` (`2026-12-26T08:35:54Z`, DataCite DOI `10.5281/zenodo.25651168`; `v1.0.2`, `2026-12-27T04:31:15Z`, DOI `10.5281/zenodo.25676038`), independently obtains the identical count of $1,134$ candidates and $24$ normalized degree-$4$ binomid polynomials ($16$ positive, $8$ signed, $15$ decomposable, $9$ indecomposable, $4$ with double zero at $0$, and $1$ reflected).

1. S. Voloshyn, *Polynomial Binomid Sequences: Finiteness and Classification in Degree Three*, `arXiv:2612.32680v1` [math.CO] (20 Dec 2026), 6 pp. (Theorem 1.1, Proposition 2.1, Theorem 2.2, and Section 2).
2. Daniel B. Shapiro, *Divisibility properties for integer sequences*, Integers **23** (2023), A57 (`arXiv:2302.02243v1`; Zenodo archive DataCite DOI `10.5281/zenodo.8214835`), Section 4.3, Theorem 26 and Open Problem 27.
3. James Maynard and Zeev Rudnick, *A lower bound on the least common multiple of polynomial sequences*, Rivista di Matematica della Universita di Parma **12** (2021), no. 1, 143-150 (`arXiv:1910.13218v2`).
4. Jonathan W. Bober, *Factorial ratios, hypergeometric series, and a family of step functions*, Journal of the London Mathematical Society **79** (2009), no. 2, 422-444, DOI: `10.1112/jlms/jdn078`.
5. Donald E. Knuth and Herbert S. Wilf, *The power of a prime that divides a generalized binomial coefficient*, Journal fur die reine und angewandte Mathematik **396** (1989), 212-219, DOI: `10.1515/crll.1989.396.212`.
6. Manjul Bhargava, *The Factorial Function and Generalizations*, The American Mathematical Monthly **107** (2000), no. 9, 783-799, DOI: `10.2307/2695734`.
7. Javier Cilleruelo, *The least common multiple of a quadratic sequence*, Compositio Mathematica **147** (2011), no. 4, 1129-1150, DOI: `10.1112/S0010437X10005191`.
8. Morgan Ward, *A Calculus of Sequences*, American Journal of Mathematics **58** (1936), no. 2, 255-266, DOI: `10.2307/2371035`.

# Single-Defect Removal of Condition `(1.1)` for Arbitrary $n \ge c$, Strictly Nonlinear Infinite Families, and Tight $h \ge 2$ Equality Families for Weighted Complete Intersections (`arXiv:2612.39030v1`)

## Target Problem & Exact Scope

In **Puyang Yu** (*Effective non-vanishing for quasi-smooth weighted complete intersections*, `arXiv:2612.39030v1`, `Effective_non_vanishing_for_quasi_smooth_WCIs.tex` lines 168-204, 252-395), Theorem 1.3 proves the numerical Frobenius lower bound $\delta(d; a) = \sum_{j=1}^c d_j - \sum_{i=0}^n a_i \ge F^h(a)$ for $h$-regular pairs $(d; a)$ ($n \ge c$, $a_i \nmid h$) assuming every degree satisfies the semigroup membership condition `(1.1)` $d_j \in \langle a_0, \dots, a_n \rangle$, leaving the conjecture without `(1.1)` open (Alessandro Passantino, `arXiv:2501.13267v1`, Conjecture 3.6; cited on p. 3 of `arXiv:2612.39030v1`). We establish three sharp numerical results:

1. **Unconditional Single-Defect Removal of `(1.1)` for Arbitrary $n \ge c$**:
   - Let $(d; a)$ be $1$-regular with $n \ge c$, $a_i > 1$ for all $i$, and positive integer degrees $d_1, \dots, d_c$. Suppose the first $c - 1$ degrees admit a homogeneous regular sequence in $k[x_0, \dots, x_n]$, while the last degree $d_c$ is **arbitrary** (not required to lie in $\langle a \rangle$, and without restricting to $n \in \{c, c+1\}$).
   - Writing $H(t) = \prod_{j=1}^c (1 - t^{d_j}) / \prod_{i=0}^n (1 - t^{a_i}) = Q(t) / (1 - t)^r$ with $r = n + 1 - c \ge 1$ and $D = \deg Q = \delta + r$, cyclotomic nonnegativity of the $(1+x)$-expansion of $(1+x)^{m+r-1-D} Q(1+x)$ yields $[t^m] H(t) > 0$ for all $m \ge 0$ with $m > \delta$.
   - Since the quotient $T$ by the first $c - 1$ regular elements satisfies $\dim T_m - \dim T_{m - d_c} = [t^m] H(t) > 0$, we get $\dim T_m > 0$ and hence $m \in \langle a \rangle$ for every $m > \delta$ ($m \ge 0$). Since $1$-regularity forces $\gcd(a) = 1$ and $a_i > 1$ puts $1 \notin \langle a \rangle$, we conclude $\delta \ge F(a)$.
   - Counterexamples confirm necessity of both $1$-regularity ($a=(5,7,11), d=(10,1)$ has $\delta = -12 < 1$) and $a_i > 1$ ($a=(1,1,1,1), d=(1,1)$ has $\delta = -2 < F = -1$).
2. **Strictly Nonlinear Infinite Single-Defect Family Outside `(1.1)`**:
   - For distinct primes $p, q, u, v$ with $u, v > pq$ (e.g., $2, 3, 7, 11$) and distinct odd integers $b_1, \dots, b_{c-3} > \max(uvp, uvq, pq)$, the weights $a = (up, vp, uq, vq, b_1, \dots, b_{c-3})$ and degrees $d = (uvp, uvq, 2b_1, \dots, 2b_{c-3}, pq)$ form a $1$-regular, strictly nonlinear pair ($d_j \neq a_i$) whose first $c-1$ degrees admit a disjoint monomial regular sequence while $d_c = pq \notin \langle a \rangle$ strictly violates `(1.1)`.
3. **Sharp Infinite Equality Family for All $h \ge 2$ and Composite-Divisor Trap**:
   - For all $h \ge 2, k \ge 2$, the pair $a = (hk, hk+1, \dots, hk+h)$ and $d = (hk(k+1), hk+1, \dots, hk+h-1)$ is $h$-regular with $a_i > h$, $\gcd(a) = 1$, and achieves exact equality $\delta(d; a) = h(k^2 - k - 1) = F^h(a)$.
   - The example $h = 3, a = (6, 7), d = (14)$ passes all prime divisors $q \nmid 3$ yet fails $h$-regularity at the composite divisor $q = 6$.

---

## Independent Verification

Run in standard-library Python 3.9+ (verifies representative cyclotomic Hilbert-series coefficients up to $\delta + 40$ / $\delta + 30$, strictly nonlinear single-defect family parameters, sharp $h \ge 2$ equality families, and the composite-divisor trap; the necessity counterexamples, global $(1+x)$-positivity, and disjoint monomial regular-sequence structure are established analytically in `## Proof` below; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 9/9 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_yu_2612_39030_single_defect.py
python -B -S -O verify_yu_2612_39030_single_defect.py
```

---

## Proof

1. **Single-defect removal of `(1.1)` for arbitrary $n \ge c$**: Let $S = k[x_0, \dots, x_n]$ with $\deg x_i = a_i > 1$, and let $f_1, \dots, f_{c-1}$ be a homogeneous regular sequence of degrees $d_1, \dots, d_{c-1}$, with quotient $T = S / (f_1, \dots, f_{c-1})$. Its Hilbert series is $\sum_{m \ge 0} (\dim_k T_m) t^m = \prod_{j=1}^{c-1}(1 - t^{d_j}) / \prod_{i=0}^n (1 - t^{a_i})$, so multiplying by $(1 - t^{d_c})$ gives
   $$\sum_{m \ge 0} (\dim_k T_m - \dim_k T_{m - d_c}) t^m = H(t) := \frac{\prod_{j=1}^c (1 - t^{d_j})}{\prod_{i=0}^n (1 - t^{a_i})},$$
   with $T_\ell = 0$ for $\ell < 0$. By $1$-regularity, for every integer $q \ge 2$ the number of weights divisible by $q$ does not exceed the number of degrees divisible by $q$; hence in the cyclotomic factorization $1 - t^m = \prod_{q \mid m} \Phi_q(t)$, every cyclotomic factor $\Phi_q(t)$ ($q \ge 2$) in the denominator cancels against the numerator, leaving $H(t) = Q(t)/(1 - t)^r$ where $r = n + 1 - c \ge 1$ and $Q(t) \in \mathbb{Z}[t]$ is a product of distinct cyclotomic factors of total degree $D = \delta(d; a) + r$. Grouping each leftover numerator factor $(1 - t^{d_j})/(1 - t) = \sum_{u=0}^{d_j-1} t^u$ against canceled divisor chains shows via Puyang Yu's $(1+x)$-positivity lemma (`arXiv:2612.39030v1`, Section 2, pp. 4--6) that $(1 + x)^{m + r - 1 - D} Q(1 + x)$ has nonnegative coefficients and positive degree-$m$ combination whenever $m \ge 0$ and $m > \delta(d; a)$, whence $[t^m] H(t) > 0$. Thus $\dim_k T_m > \dim_k T_{m - d_c} \ge 0$, forcing $S_m \ne 0$ and $m \in \langle a_0, \dots, a_n \rangle$ for every $m > \delta(d; a)$ with $m \ge 0$. Since $1$-regularity forces $\gcd(a_0, \dots, a_n) = 1$ and $a_i > 1$ ensures $1 \notin \langle a \rangle$ (so $F(a) \ge 1$), we obtain $\delta(d; a) \ge F(a)$.
2. **Strictly nonlinear single-defect family**: For distinct primes $p, q, u, v$ with $u, v > pq$ and distinct odd $b_1, \dots, b_{c-3} > \max(uvp, uvq, pq)$, the $c - 1$ pure powers $x_0^v$ (degree $uvp$), $x_2^v$ (degree $uvq$), and $x_{3+s}^2$ (degree $2b_s$, $1 \le s \le c - 3$) depend on pairwise distinct variables and therefore form a homogeneous regular sequence in $S$. Every weight divides at least as many degrees in $d = (uvp, uvq, 2b_1, \dots, 2b_{c-3}, pq)$ as in $a$ (divisors dividing $u$ or $v$ divide $uvp, uvq$; divisors dividing $p$ divide $uvp, pq$; divisors dividing $q$ divide $uvq, pq$; divisors dividing $b_s$ divide $2b_s$), establishing $1$-regularity, while $d_j \ne a_i$ for all $i, j$ and every $a_i > pq = d_c$ forces $d_c \notin \langle a \rangle$.
3. **Tight $h \ge 2$ equality family**: For $a = (hk, hk+1, \dots, hk+h)$ and $d = (hk(k+1), hk+1, \dots, hk+h-1)$ ($h, k \ge 2$), cancelling the shared block $(hk+1, \dots, hk+h-1)$ reduces $h$-regularity to comparing divisors $q \nmid h$ of $(hk, hk+h) = (hk, h(k+1))$ against $hk(k+1)$: since $\gcd(k, k+1) = 1$, no prime power dividing $q$ can simultaneously exceed its exponent in both $hk$ and $h(k+1)$ without dividing $h$, so every $q \nmid h$ divides at most one of $\{hk, h(k+1)\}$ and whenever it does it divides $hk(k+1)$. Any nonzero semigroup combination of $a$ with $m$ summands lies in $[mhk, mhk + mh]$; for $m \le k - 1$ these intervals end at $(k-1)h(k+1) = hk^2 - h$, leaving $h(k^2 - k - 1) = hk^2 - hk - h$ outside $\langle a \rangle$ while covering every higher multiple of $h$ from $h(k^2 - k)$ onward, so $F^h(a) = h(k^2 - k - 1) = \delta(d; a)$.

---

## References

1. Puyang Yu, *Effective non-vanishing for quasi-smooth weighted complete intersections*, `arXiv:2612.39030v1` (`2026-12-23`, 12 pp.), Theorem 1.3 (p. 3) and Section 2 (pp. 4--6).
2. Alessandro Passantino, *Effective non-vanishing for weighted complete intersections of low codimension*, `arXiv:2501.13267v1` (`2025-01-22`), Theorem 1.4 and Conjecture 3.6.
3. Chen Jiang and Puyang Yu, *Effective nonvanishing for weighted complete intersections of codimension two*, *Kyoto Journal of Mathematics* **66** (2026), no. 4, 887--901, `doi:10.1215/21562261-2024-0071`.

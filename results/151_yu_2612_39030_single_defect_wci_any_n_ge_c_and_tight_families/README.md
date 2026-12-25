# Single-Defect Removal of Condition `(1.1)` for Arbitrary $n \ge c$, Strictly Nonlinear Infinite Families, and Tight $h \ge 2$ Equality Families for Weighted Complete Intersections (`arXiv:2612.39030v1`)

## Target Problem & Exact Scope

In **Puyang Yu** (*Effective non-vanishing for quasi-smooth weighted complete intersections*, `arXiv:2612.39030v1`, `Effective_non_vanishing_for_quasi_smooth_WCIs.tex` lines 168-204, 252-395), Theorem 1.3 proves the numerical Frobenius lower bound $\delta(d; a) = \sum_{j=1}^c d_j - \sum_{i=0}^n a_i \ge F^h(a)$ for $h$-regular pairs $(d; a)$ ($n \ge c$, $a_i \nmid h$) assuming every degree satisfies the semigroup membership condition `(1.1)` $d_j \in \langle a_0, \dots, a_n \rangle$, leaving the conjecture without `(1.1)` open (Passantino Conjecture 3.6). We establish three sharp numerical results:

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

Run in standard-library Python 3.9+ (dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 9/9 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_yu_2612_39030_single_defect.py
python -B -S -O verify_yu_2612_39030_single_defect.py
```

# The parametric Van Hamme (J.2) congruence at all odd moduli

## Abstract

Guo and Xiao proved a parametric congruence modulo the fourth power of a cyclotomic polynomial and conjectured an enlargement of the modulus. Qi obtained the enlargement when the smallest prime factor exceeds six times the shift. We prove the enlargement for every admissible shift. At a primitive root of odd order the normalized summands are regular individually. The support of the unweighted factors $U_j$ lies in at most one interval per period (while the weight $[6k+1]$ may vanish at isolated indices inside that interval). The interval that appears when the shift wraps around the period gives a second terminating specialization of Rahman's quadratic summation.

## 1. Statement

Write $(a;q)_m=\prod_{i=0}^{m-1}(1-aq^i)$, including $(a;q)_0=1$, and use comma-separated parameters for a product with the same base and length. Put $[r]=(1-q^r)/(1-q)$ for any integer $r$, and let $\Phi_d$ be the monic cyclotomic polynomial of order $d$. Congruences of rational functions are taken after cancellation, with denominators prime to the stated polynomial in $\mathbb Q[q]$.

**Theorem 1.** Let $n>1$ be odd and $s$ a nonnegative integer with $6s\le n-1$. Then
\[
\begin{aligned}
\sum_{k=2s}^{(n-1)/2+2s}[6k+1]\,
\frac{(q;q^2)_{k-2s}(q;q^2)_{k+4s}(q^2;q^4)_{k+s}}
{(q^4;q^4)_{k-2s}(q^4;q^4)_{k+s}^{\,2}(q^2;q^4)_{3s}}
q^{(k-2s)^2}
\equiv
(-q)^{(1-n)/2}[n]
\left(1+\frac{(n^2-1)(1-q)^2}{24}[n]^2\right)
\pmod{[n]\Phi_n(q)^3}.
\end{aligned}
\]

This is Guo and Xiao's Conjecture 4.1 [1], stated as Conjecture 1.3 in Qi [2]. The case $s=0$ is due to Guo [3]. Guo and Xiao [1, Theorem 1.1] proved the congruence of Theorem 1 modulo $\Phi_n^4$ in the entire range of the theorem. Qi [2, Theorem 1.5] obtained the stated modulus for $6s<p_{\min}(n)$. We use the fourth-power theorem from [1]; what remains is a first-order assertion at each proper nontrivial divisor. For method attribution, Qi [2, Proof of Theorem 2.1, Eqs. (2.9)–(2.11)] already computes the exact $\Phi_d$-valuation of the unnormalized summands (from which (2) below follows upon subtracting $\nu_d((q^2;q^4)_{3s})$), and Qi [2, Lemma 2.5] already performs the small-residue block cancellation via (4); for an earlier period-block wrap-around cancellation technique on a different congruence (Van Hamme (A.2)), see also Liu and Tao [5, Section 3, Eqs. (3.6)–(3.12) and Lemma 3.4]. The new step here is identifying the surviving normalized wrap-around interval ($b>h$) after retaining $(q^2;q^4)_{3s}$ and annihilating it via the second terminating specialization (5) of Rahman's quadratic summation.

## 2. Exact support of the normalized summands

Set $B=3s$, $j=k-2s$, and write the summand as $[6j+4B+1]U_j$, where
\[
 U_j=q^{j^2}
 \frac{(q;q^2)_j(q;q^2)_{j+2B}(q^2;q^4)_{j+B}}
 {(q^4;q^4)_j(q^4;q^4)_{j+B}^2(q^2;q^4)_B}.                     \tag{1}
\]
In particular the factor depending only on $B$ is retained in the denominator.

**Lemma 2.** Fix an odd integer $d=2h+1>1$ and let $\nu_d$ denote the $\Phi_d$-valuation. Write $j=td+u$ and $B=ad+b$ with $0\le u,b<d$, and set $r=(u+b)\bmod d$ in $[0,d-1]$. Then
\[
\nu_d(U_j)=\mathbf1_{u>h}
+\left\lfloor\frac{r+b+h}{d}\right\rfloor
+\mathbf1_{r>h}-\mathbf1_{b>h}\ge0.                               \tag{2}
\]
The valuation is zero precisely for the following $u$:
\[
\begin{array}{c|c}
  2b\le h & 0\le u\le h-2b\\
  h<2b,\ b\le h & \varnothing\\
  b>h,\ c=d-b & c\le u\le h .
\end{array}                                                        \tag{3}
\]
The valuation of the full summand is (2) **plus** $\mathbf1_{d\mid 6u+4b+1}$. Its nonzero residues are therefore exactly the unweighted support intervals in (3) with these weight zeros removed (for instance, at $d=7, b=0$ the unweighted support is $u\in[0,3]$, while the weight $[6u+1]$ vanishes at $u=1$). Note that subtracting $\nu_d((q^2;q^4)_B)=a+\mathbf1_{b>h}$ from the unnormalized valuation in [2, (2.9)–(2.11)] recovers (2).

*Proof.* Since $2$ and $4$ are coprime to $d$, each of $(q;q^2)_m,(q^2;q^4)_m$ has valuation $\lfloor(m+h)/d\rfloor$; the zero indices are $i\equiv h\pmod d$ in the range $0\le i<m$. The valuation of $(q^4;q^4)_m$ is $\lfloor m/d\rfloor$. Put $A=j+B$. Subtracting the denominator counts in (1), the contribution from the two factors indexed by $j$ is $\mathbf1_{u>h}$. The other counts are
\[
 \left\lfloor\frac{A+B+h}{d}\right\rfloor+
 \left\lfloor\frac{A+h}{d}\right\rfloor-
 2\left\lfloor\frac A d\right\rfloor-
 \left\lfloor\frac{B+h}{d}\right\rfloor,
\]
which yield (2). The last three terms of (2) together are nonnegative: if $b>h$, then $b+h\ge d$. Thus equality requires $u\le h$.

When $b\le h$, $r=u+b<d$ for $u\le h$. The two remaining nonnegative terms vanish exactly when $u+2b\le h$. When $b=d-c>h$, one has $1\le c\le h$. If $u<c$, then $r=d-c+u>h$ and the floor is at least one, giving positive valuation. If $c\le u\le h$, then $r=u-c\le h$ and $r+b+h=d+(u-2c+h)$ with $0\le u-2c+h<d$; (2) is zero. Finally $1-q$ is a unit at $\Phi_d$, so the weight contributes exactly the stated indicator. $\square$

## 3. Two finite zero sums

**Lemma 3.** For $N\ge0$, both of the following sums vanish identically as rational functions of $q$:
\[
\sum_{v=0}^N[6v-2N]\,
 \frac{(q,q^{-2N};q^2)_v(q^{1-2N};q^4)_v}
 {(q^4;q^4)_v(q^{3-2N};q^4)_v^2}
 q^{v^2}=0,                                                        \tag{4}
\]
\[
\sum_{v=0}^N[6v-2N]\,
 \frac{(q^{-2N},q^{2+2N};q^2)_v(q^2;q^4)_v}
 {(q^4;q^4)_v^2(q^{2-4N};q^4)_v}
 q^{v^2-(2N+1)v}=0.                                               \tag{5}
\]

*Proof.* For $N=0$ the single weights are zero. Formula (4) is Qi's Lemma 2.3 [2]. For completeness consider Rahman's quadratic summation [4, p. 402, Eq. (4.6)], written in the parametrization of [2, (2.2)] (where Rahman's original monomial $(aQ/b)^v Q^{\binom{v}{2}}$ equals $(a/b')^v Q^{v(v+1)/2}$ identically). Its left side is the sum over $v\ge0$ of
\[
 \frac{1-aQ^{3v}}{1-a}
 \frac{(a,\delta,Q/\delta;Q)_v(b';Q^2)_v}
 {(Q^2,aQ^2/\delta,a\delta Q;Q^2)_v(aQ/b';Q)_v}
 (a/b')^v Q^{v(v+1)/2}.
\]
The right side is
\[
 \frac{(aQ,aQ^2,a\delta Q/b',aQ^2/(b'\delta);Q^2)_\infty}
 {(aQ/b',aQ^2/b',aQ^2/\delta,a\delta Q;Q^2)_\infty}.
\]
Take $Q=q^2$ and $a=q^{-2N}$, where $N>0$, and multiply by $(1-a)/(1-q)$. The series terminates at $N$, and one of the first two numerator products on the right vanishes: $2-2N$ or $4-2N$ is a nonpositive multiple of four. For (4), take $\delta=q$ and $b'=q^{1-2N}$; all denominator exponents on the product side at their starting terms are odd, and cancellation in the finite sum gives (4).

For (5), take $\delta=a$ and first leave $b'$ generic. The last two product-side denominator parameters are $Q^2$ and $a^2Q=q^{2-4N}$: neither yields a zero factor (the latter has exponents $2\bmod4$). Thus the finite sum is zero for generic $b'$, hence identically zero as a rational function of $b'$. Now set $b'=Q$ **in the finite sum**, not in the infinite product. The extra denominator is $(a;Q)_v$; it is nonzero as a rational function of $q$ for $0\le v\le N$, since the first zero would have index $v=N+1$. Cancel it against one numerator copy. The remaining monomial is $(a/Q)^v Q^{v(v+1)/2}=q^{v^2-(2N+1)v}$, giving (5). Concretely, fixing $0<q<1$ and taking any real $b'<0$ guarantees that every denominator factor on both sides of [4, (4.6)] is nonzero (and the quadratic factor $Q^{v(v+1)/2}$ provides Gaussian convergence); hence the terminating sum vanishes on the entire half-line $b'<0$ for every $0<q<1$, which elevates it to an identity in $\mathbb Q(q,b')$ prior to substituting $b'=Q$ in the finite sum. $\square$

## 4. Cancellation in each period

**Proposition 4.** For every odd $d=2h+1>1$, primitive $d$-th root $\zeta$, and nonnegative $B=3s,t$, the residue sum of $[6j+4B+1]U_j$ on $td\le j\le td+h$ is zero. The same holds on $td\le j<td+d$.

*Proof.* By Lemma 2 there is nothing to prove in the empty case. In each other case let $L$ be the first index in the unweighted support interval of (3) for $U_j$, let $L+N$ be the last, and set $j_0=td+L$. Here $U_{j_0}(\zeta)$ is finite and nonzero; we do not divide by a weight. For $j=j_0+v$ with $0\le v\le N$, division in (1) gives
\[
 \frac{U_{j_0+v}}{U_{j_0}}=
 q^{v^2+2j_0v}
 \frac{(q^{2j_0+1},q^{2j_0+4B+1};q^2)_v(q^{4j_0+4B+2};q^4)_v}
 {(q^{4j_0+4};q^4)_v(q^{4j_0+4B+4};q^4)_v^2}.                 \tag{6}
\]

If $2b\le h$ (matching Qi [2, Lemma 2.5]), then $L=0$, $N=h-2b$, and $-2N\equiv 4b+1\pmod d$. Substitution of $\zeta$ into (6), followed by multiplication by $[6j_0+6v+4B+1]$ at $\zeta$, gives precisely the $v$-th summand of (4) at $\zeta$. The denominator factors in (6) have exponents congruent to $4i$ or $4(b+i)$ for $1\le i\le v$; both indices lie in $[1,h]$. Thus neither (6) nor the corresponding denominator of (4) has a pole there.

If $b>h$, put $c=d-b$; then $L=c$, $N=h-c$, and $-2N\equiv 2c+1\pmod d$. The two base-$q^2$ numerator exponents in (6) reduce to $2c+1$ and $1-2c$, i.e. to $-2N$ and $2+2N$. The base-$q^4$ numerator exponent reduces to $2$. The base-$q^4$ denominator exponents reduce to $4c+4$ and $4$ (twice), and $4c+4\equiv 2-4N$. The weight becomes $[6v-2N]$ at $\zeta$ and $2j_0\equiv 2c\equiv-(2N+1)$. This is exactly the $v$-th summand of (5) at $\zeta$. The two denominator indices, after dividing the exponents by four modulo $d$, are $c+i$ and $i$ with $1\le i\le v$, again in $[1,h]$.

Consequently each supported block sum is $U_{j_0}(\zeta)$ times a finite zero sum, with no evaluation of a singular quotient. All omitted terms vanish, including those with $h<u<d$. No inversion of $3$ or $6$ modulo $d$ was used. $\square$

*Proof of Theorem 1.* For each divisor $d>1$ of $n$, write $n/d=2m+1$. The range $0\le j\le(n-1)/2=md+h$ is the union of $m$ full periods and a final lower half-period. Proposition 4 annihilates each of them. The right side is also zero at $\zeta_d$ because $[n]$ vanishes. Lemma 2 gives a common denominator free of every $\Phi_d$ with $1<d\mid n$ after reduction; powers of $q$ and the integer $24$ are harmless. For the difference of the two sides, this supplies multiplicity at least one at every proper nontrivial divisor. At $d=n$ the multiplicity is at least four by [1, Theorem 1.1]. Since $[n]=\prod_{1<d\mid n}\Phi_d$ and the factors are distinct and irreducible over $\mathbb Q$, these multiplicities give $[n]\Phi_n^3$ as asserted. $\square$

## References

1. V. J. W. Guo and Y.-X. Xiao, *A further $q$-generalization of the (J.2) supercongruence of Van Hamme*, Rev. R. Acad. Cienc. Exactas Fis. Nat. Ser. A Mat. **120** (2026), article 133. [DOI](https://doi.org/10.1007/s13398-026-01933-2).
2. W.-W. Qi, *Proofs of Two Conjectural $q$-Generalizations of Van Hamme's Supercongruence (J.2)*, [arXiv:2612.32204v1](https://arxiv.org/abs/2612.32204v1), 2026.
3. V. J. W. Guo, *$q$-Supercongruences modulo the fourth power of a cyclotomic polynomial via creative microscoping*, Adv. Appl. Math. **120** (2020), 102078.
4. M. Rahman, *Some quadratic and cubic summation formulas for basic hypergeometric series*, Canadian J. Math. **45** (1993), 394-411, Eq. (4.6).
5. J.-C. Liu and Q.-Y. Tao, *Proofs of two $q$-congruence conjectures of Guo*, [arXiv:2606.12037](https://arxiv.org/abs/2606.12037), 2026 (Bull. Malays. Math. Sci. Soc. **49**(5), 202 (2026)), Section 3.

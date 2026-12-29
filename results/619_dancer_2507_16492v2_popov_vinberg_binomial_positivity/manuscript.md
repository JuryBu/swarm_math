# A positive Newton recurrence for the intersection Betti numbers of Popov–Vinberg varieties

**Abstract.** Dancer, Martens and Proudfoot proved that the degree-\(2i\) intersection Betti number of the Popov–Vinberg variety for \(\mathrm{SL}_n\) is polynomial in \(n\) for \(n\ge i\). We prove their conjecture that its coefficients in the basis \(\binom{n-i}{k}\) are nonnegative. The essential observation is that the factors responsible for signs in the parabolic recursion start too late to contribute to the first differences in this range. The resulting recurrence also identifies every vanishing coefficient.

## The stable part of the parabolic recursion

Let \(X_n=\operatorname{Spec}\mathbb C[\mathrm{SL}_n/U]\), where \(U\) is a maximal unipotent subgroup, and write
\[
 P_n(t)=\sum_{i\ge0}c_i(n)t^i,\qquad
 c_i(n)=\dim_{\mathbb Q}\mathrm{IH}^{2i}(X_n;\mathbb Q).
\]
Use the convention \(c_0(0)=1\) for the constant polynomial of degree zero. Set \(d_s=\binom{s+1}{2}-1\), \(f_s(t)=\prod_{h=2}^s(1-t^h)\), and \(R_s(t)=t^{d_s}P_s(t^{-1})\). In particular, \(P_1=R_1=f_1=1\). By [1, Theorem 3.4 and Corollary 4.1], \(\deg P_s<d_s/2\) for \(s\ge2\), and
\[
 P_n-R_n=\sum_{s=1}^{n-1}\frac{f_n}{f_s f_{n-s}}R_s P_{n-s}.
 \tag{1}
\]
We use only these facts and nonnegativity of the ordinary coefficients of \(P_s\), which are dimensions.

For \(s\ge2\) put
\[
 H_s(t)=\frac{R_s(t)}{f_s(t)}=\sum_{j\ge0}h_{s,j}t^j.
\]
Then \(h_{s,j}\in\mathbb Z_{\ge0}\): the reciprocal of \(f_s\) counts partitions into parts from \(2\) through \(s\). Moreover \(h_{s,j}=0\) for \(j<s\). Indeed, each exponent of \(R_s\) is strictly larger than \(d_s/2\), and
\[
 d_s-2(s-1)=\frac{(s-1)(s-2)}2\ge0.
\]

**Lemma 1.** For \(n>i\ge1\),
\[
 c_i(n)-c_i(n-1)=\sum_{s=2}^{i}\sum_{j=s}^{i}h_{s,j}\,c_{i-j}(n-s). \tag{2}
\]

*Proof.* For \(2\le s<n\), the factor \(f_n/f_{n-s}=\prod_{h=n-s+1}^{n}(1-t^h)\) differs from \(1\) only in degrees at least \(n-s+1\). Its error after multiplication by \(H_s P_{n-s}\) thus has order at least \(n+1\). The \(s=1\) summand of (1) is exactly \((1-t^n)P_{n-1}\). Finally \(R_n\) has order at least \(n\). In degree \(i<n\) we may therefore replace the first factor by \(1\), replace the singleton summand by \(P_{n-1}\), and drop \(R_n\). Only \(s\le i\) contribute. This proves (2). ∎

## Nonnegativity in the shifted binomial basis

By [1, Proposition 5.2], for \(n\ge i\) there is a unique expansion
\[
 c_i(n)=\sum_{k=0}^{\lfloor i/2\rfloor}a_{i,k}\binom{n-i}{k}.
\]
Set \(a_{r,\ell}=0\) outside its indicated column range, and use the convention \(\binom{h}{b}=0\) unless \(0\le b\le h\), for \(h\ge0\).

**Theorem 2.** The coefficients \(a_{i,k}\) are nonnegative integers. More precisely, \(a_{0,0}=1\), \(a_{i,0}=c_i(i)\) for \(i\ge1\), and for \(i\ge1\), \(k\ge1\),
\[
 a_{i,k}=
 \sum_{s=2}^{i}\sum_{j=s}^{i}h_{s,j}
 \sum_{\ell\ge k-1} a_{i-j,\ell}
 \binom{j+1-s}{\ell-k+1}. \tag{3}
\]

*Proof.* Let \(C_i(x)=c_i(i+x)\) for nonnegative integers \(x\). Apply (2) with \(n=i+x+1\). Its left side becomes \(C_i(x+1)-C_i(x)\); the summand on the right contains \(C_{i-j}(x+j+1-s)\). This is in the polynomial range because \(j\ge s\). With \(h=j+1-s\), Vandermonde's identity gives
\[
 \binom{x+h}{\ell}=\sum_{b=0}^{\ell}\binom{h}{\ell-b}\binom{x}{b}.
\]
On the left side, the coefficient of \(\binom{x}{k-1}\) is \(a_{i,k}\) by Pascal's identity. Comparing coefficients on the right gives (3). The initial coefficient is \(C_i(0)\), a dimension. Every row used on the right of (3) has index at most \(i-2\), so induction proves the claim. ∎

## The vanishing coefficients

**Corollary 3.** For \(i\ge2\) and \(1\le k\le\lfloor i/2\rfloor\),
\[
 a_{i,k}\ge\binom{\lfloor i/2\rfloor-1}{k-1}.
\]
Among all coefficients in the stated basis, the only zeros are \(a_{1,0},a_{2,0},a_{3,0},a_{4,0}\).

*Proof.* As \(P_2=1\), \(H_2=t^2/(1-t^2)\). Keeping only \((s,j)=(2,2)\) in (3) gives
\[
 a_{i,k}\ge a_{i-2,k-1}+a_{i-2,k}\quad (k\ge1).
\]
The rows for \(i=2,3\) are both \((0,1)\) [1, Corollary 5.4]. Induction by parity and Pascal's identity give the bound.

It remains to study the constant coefficients. At the boundary \(n=i\ge2\), the nonsingleton error in the proof of Lemma 1 still starts in degree \(i+1\); the singleton correction now contributes \(-c_0(i-1)=-1\). Hence
\[
 c_i(i) = c_i(i-1)-1+[t^i]R_i+
 \sum_{s=2}^{i-1}[t^i]H_s P_{i-s}. \tag{4}
\]
For every \(i\ge4\), the contribution \((s,j)=(2,2)\) in this sum is \(c_{i-2}(i-2)\). For even \(i\ge4\), the distinct pair \((2,i)\) contributes \(1\). For odd \(i\ge5\), use \(P_3=1+t^2\): then \(H_3=(t^3+t^5)/((1-t^2)(1-t^3))\), and \((3,i)\) contributes at least \(1\). In both cases this second contribution absorbs the \(-1\) in (4); all remaining terms are nonnegative. Consequently \(c_i(i)\ge c_{i-2}(i-2)\) for \(i\ge4\). The values \(c_i(i)=0\) for \(1\le i\le4\), \(c_5(5)=1\), and \(c_6(6)=6\) are given in [1, Corollary 5.4]. This settles both parities. ∎

**Example.** For \(i=4\), only \(h_{2,2}=h_{2,4}=h_{3,3}=1\) can contribute to (2); the term with \(c_1\) vanishes. Thus \(C_4(x+1)-C_4(x)=c_2(x+3)+1=x+2\). With \(C_4(0)=0\) this gives \(C_4(x)=2\binom{x}{1}+\binom{x}{2}\). In particular the translation in (3) uses \(j+1-s\), not \(j-s\).

## Reference

[1] A. Dancer, J. Martens and N. Proudfoot, *Intersection Cohomology of Popov–Vinberg Varieties*, Transformation Groups **31** (2026), 3689–3709. [Journal article](https://doi.org/10.1007/s00031-026-09982-y); [arXiv:2507.16492v2](https://arxiv.org/abs/2507.16492v2).

# Strict positivity for Hikami's Andrews–Gordon series and the Ahlgren–Kim–Lovejoy partial theta series

**Abstract.** We prove parts (2) and (3) of the positivity conjecture of Goswami, Jha, Kim and Osburn [G, Conjecture 4.1] for Hikami's Andrews–Gordon series and the Ahlgren–Kim–Lovejoy partial theta series (with the canonical Ahlgren–Kim–Lovejoy definition [A, §5.2], equivalently [G, (3.20)]), respectively. The proof starts from the known identities at \(q=1\) and uses Chicharro Gordo's non-strict moment criterion for the reciprocal substitution. In the general colored Hikami family a numerator zero may occur before the second denominator zero: instead of removing the first denominator by itself, we retain a paired factor and bound the loss explicitly. For the partial theta family all numerator zeros cancel. We also note the exact dilation subfamily already implied by Chicharro Gordo's torus-knot theorem, distinguish the canonical Ahlgren–Kim–Lovejoy series from a misprinted exponent in [G, (3.18)] (for which no claim is made), and identify the unsigned binomial transform represented by Table 7 of [G].

## 1. The series and the result

Write \((a;q)_r=\prod_{i=0}^{r-1}(1-aq^i)\), including the empty product. For \(0\le b\le a\), put \({a\brack b}_q=(q;q)_a/((q;q)_b(q;q)_{a-b})\); set this to zero outside that range. The Pascal recurrence \({a\brack b}_q={a-1\brack b}_q+q^{a-b}{a-1\brack b-1}_q\), with boundary values 1, gives a polynomial in \(\mathbb Z[q]\).

For \(m\ge1,\ 0\le\ell<m\), Hikami's series [H, (11)] in the notation of [G, §3.2] is
\[
 X_m^{(\ell)}(q)=\sum_{s_1,\ldots,s_m\ge0}
 (q;q)_{s_m}\,q^{\sum_{i=1}^{m-1}s_i^2+\sum_{i=\ell+1}^{m-1}s_i}
 \prod_{i=1}^{m-1}{s_{i+1}+\mathbf 1_{i=\ell}\brack s_i}_q .             \tag{1}
\]
For \(k\ge1\) the series of Ahlgren, Kim and Lovejoy [A, §5.2] (equivalently [G, (3.20)]) is
\[
 G_k(q)=\sum_{n_k\ge\cdots\ge n_1\ge0}
 (q;q^2)_{n_k}\,q^{n_k+2\sum_{i=1}^{k-1}(n_i^2+n_i)}
 \prod_{i=1}^{k-1}{n_{i+1}\brack n_i}_{q^2}.                             \tag{2}
\]
The case \(k=1\), not the arbitrary multisum, is the classical Ramanujan example. All our substitutions refer to formal expansions at \(q=1\). In (1), fixing \(s_m=r\) bounds all other indices by \(r+1\), since only one upper bound can increase by one. In (2) all indices are at most \(n_k\). Thus each outer coefficient is a polynomial times its displayed Pochhammer factor. Both \((q;q)_r\) and \((q;q^2)_r\) vanish to order \(r\) at 1. This proves that both series give well-defined elements of \(\mathbb Z[[q-1]]\); it does not require \(G_k\) to belong to the Habiro ring.

**Theorem.** Let \(U\) be any series (1) or (2) in the indicated parameter ranges. Every coefficient, including the constant, of each of
\[
 U(1-X),\qquad U\big((1+X)^{-1}\big),\qquad U\big((1-X)/(1+X)\big)
\]
is a positive integer.

For (1) this is [G, Conjecture 4.1(2)]. For (2) (the canonical Ahlgren–Kim–Lovejoy definition matching [G, (3.20)], not the inequivalent literal exponent printed in [G, (3.18)]) the last two substitutions constitute [G, Conjecture 4.1(3)]; the first was already proved in [G, Corollary 3.6]. Part (1) of their conjecture is due to Chicharro Gordo [C, Theorem 2.4]. His theorem also implies both the zero-color slice \(\ell=0\) and a nonzero-color infinite subfamily of (1): setting \(s=2,t=2m+1\) in [C, (2.4)–(2.7)] and multiplying by \(q^{-g_0}\) yields the same Taylor jet at \(1\) as \(X_m^{(0)}(q)\). More generally, putting \(g=\ell+1\), whenever \(g\) divides \(M=2m+1\), write \(t=M/g\) (odd and \(>2\)) and \(a=(t-1)/2\); then the kernel \(\sin(2gy)/(2gy\cos(gty))\) is the zero-color kernel scaled by \(g\), giving the formal identity at \(q=1\)
\[
 X_m^{(g-1)}(q) = g\,X_a^{(0)}(q^g)
\]
(for example, \(X_4^{(2)}(q)=3 X_1^{(0)}(q^3)\)). Under \(q=(1+X)^{-1}\) we have \(q^g=(1+Z)^{-1}\) with \(Z=(1+X)^g-1\), which has nonnegative coefficients and linear coefficient \(g>0\), so [C, Theorem 2.4] implies strict positivity for every pair with \((\ell+1)\mid(2m+1)\) as well. The cases \((\ell+1)\nmid(2m+1)\) are not covered by this dilation reduction. Our proof below handles all \((m,\ell)\) uniformly without using [C, Theorem 2.4] as a base case.

## 2. A sufficient condition for three substitutions

We include a self-contained proof of the non-strict criterion of [C, Lemma 5.1] (which already contains the shifted moments, subset injection, adjacent pairing, and final compositions) to make the endpoint in the inequalities explicit. Suppose
\[
 U(e^{-u})=C e^{\lambda u}\sum_{j\ge0}D_j u^j/j!,\qquad
 C>0,\quad \lambda\ge0,\quad D_0=1 .
\]
Write \(\delta=\lambda-\lfloor\lambda\rfloor\), \(S_j=\sum_{i=1}^j(i-\delta)\). If \(D_j\ge S_jD_{j-1}\) for every \(j\ge1\), then all three expansions in the theorem have strictly positive real coefficients.

Indeed, all \(D_j>0\). Define the linear functional \(L(Y^j)=D_j\) on polynomials and extend it coefficientwise in \(X\). By formal exponentiation with \(u=\log(1+X)\), the reciprocal series is
\(C(1+X)^{\lfloor\lambda\rfloor} L((1+X)^{Y+\delta})\).
The first factor has positive constant and otherwise nonnegative coefficients. For \(r\ge0\), multiply the coefficient of \(X^{r+1}\) in the second by \((r+1)!\). The result is
\[
 L\!\left((Y+\delta)\prod_{i=1}^r(Y-a_i)\right)
 =\sum_{j=0}^r(-1)^{r-j} b_jE_j,\quad
 a_i=i-\delta,\quad E_j=D_{j+1}+\delta D_j,
\]
where \(\sum b_j Y^j=\prod_{i=1}^r(Y+a_i)\). For \(1\le j\le r\) every product in \(b_{j-1}\) uses \(r-j+1\) indices, hence at least one index \(\le j\). Remove its least such index. The removed index and the remaining subset determine the original, so \(b_{j-1}\le S_j b_j\). On the other hand
\[
 E_j\ge S_{j+1}D_j+\delta S_jD_{j-1}
       =S_j E_{j-1}+(j+1-\delta)D_j>S_j E_{j-1}.                     \tag{3}
\]
The positive terms \(b_jE_j\) therefore strictly increase. In the alternating sum, pair downwards from \(j=r\); each pair has positive difference and a possible unpaired term is positive. The \(r=0\) term is \(E_0>0\), and the constant term is 1 before multiplication by \(C\). Equality at \(j=1\) in the hypothesis does not change (3); no strict initial bound is needed. Finally compose the reciprocal series with \(X/(1-X)\) or \(2X/(1-X)\), respectively. Both have nonnegative coefficients and positive linear coefficient, so the contribution from degree \(n\) to degree \(n\) is strictly positive. This proves the criterion. Integrality in the theorem follows independently from §1 since each substitution sends \(q-1\) into \(X\mathbb Z[[X]]\).

## 3. From signed residues to normalized moments

For clarity we explain the passage from a periodic theta kernel to Taylor coefficients. For a real periodic weight \(w\) of period \(P\), mean zero and \(w(0)=0\), set
\[
 F(x)=\sum_{n\ge1}w(n)e^{-nx}
 =\frac{\sum_{r=1}^P w(r)e^{-rx}}{1-e^{-Px}}
 =\sum_{p\ge0} M_p\,(-x)^p/p!
\]
near 0, with the series over \(n\) initially taken for \(x>0\). The quotient is regular at 0 by mean zero. For \(\nu=0,1\) and \(B>0\),
\[
 \sum_{n\ge1} w(n)n^\nu e^{-n^2u/B}
 \ \sim\ \sum_{j\ge0} M_{2j+\nu}\frac{(-u/B)^j}{j!}
 \quad(u\downarrow0).                                                   \tag{4}
\]
This is asymptotic coefficient extraction, not formal termwise summation of powers of \(n\).

Here are the details. With \(B_s(z)\) defined by \(te^{zt}/(e^t-1)=\sum B_s(z)t^s/s!\), expansion of the quotient and \(B_s(1-z)=(-1)^sB_s(z)\) give
\[
 M_p=-\frac{P^p}{p+1}\sum_{r=1}^P w(r)B_{p+1}(r/P).
\]
Set \(h=\sqrt{u/B}\) and \(f(v)=v^\nu e^{-v^2}\). Shifted Euler–Maclaurin on each residue class gives, to arbitrary order,
\[
 \sum_{a\ge0} f((a+r/P)Ph)
 \sim (Ph)^{-1}\int_0^\infty f(v)\,dv
 -\sum_{s\ge1} B_s(r/P) f^{(s-1)}(0)(Ph)^{s-1}/s!.
\]
The usual remainder after order \(L\) is bounded by a constant times \((Ph)^{L-1}\int_0^\infty|f^{(L)}(v)|\,dv\) (bounded periodic Bernoulli remainder); \(L\) may be chosen arbitrarily large. Multiply by \(h^{-\nu}w(r)\) and sum. The integrals cancel, while \(f^{(p)}(0)/p!\) vanishes except at \(p=2j+\nu\), where it is \((-1)^j/j!\). This proves (4).

We use two established identities as inputs; neither a positive-coefficient hypothesis nor a convergence assumption about a Habiro Taylor series is part of them.

* Put \(M=2m+1,\ b=2(\ell+1),\ d=M-b,\ B=8M\). Define \(w\) modulo \(4M\) by \(+1\) at \(\pm(M-b)\), \(-1\) at \(\pm(M+b)\), zero elsewhere. All four classes are distinct as \(0<b<M\). Hikami [H, Theorem 2, (11)–(15)] identifies the formal left side with the full asymptotic expansion on the right:
\[
 X_m^{(\ell)}(e^{-u})\ \sim\ -\tfrac12e^{d^2u/(8M)}
             \sum_{n\ge1} n w(n)e^{-n^2u/(8M)} .                       \tag{5}
\]
In the notation of [G, (3.12)–(3.13)], the weight there is \(-w/2\); there is not an additional factor of \(-1/2\) if one uses their weight. Summing one period gives
\[
 F(x)=\frac{(e^{-(M-b)x}-e^{-(M+b)x})(1-e^{-2Mx})}{1-e^{-4Mx}}
     =\frac{\sinh(bx)}{\cosh(Mx)}.                                      \tag{6}
\]
Write \(K(y)=\sin(by)/(by\cos(My))=\sum_{j\ge0}c_j y^{2j}\). As \(F(iy)=ibyK(y)\), one has \(M_{2j+1}=(-1)^{j+1} b(2j+1)!c_j\). Equations (4)–(5) now give the expansion of §2 with
\[
 C=b/2=\ell+1,\qquad \lambda=d^2/(8M),\qquad
 D_j=\frac{(2j+1)!}{(8M)^j}\,c_j.                                      \tag{7}
\]
In particular \(D_0=1\). The signs from the odd moment, the Gaussian expansion and Hikami's prefactor all matter.

* For (2) put \(M=2k+1\), and define \(w\) modulo \(2M\) to be \(+1\) at \(k,k+1\), \(-1\) at \(-k,-k-1\), zero elsewhere. The identity of [A, §5.2, (5.4) and its reformulation] is an actual identity \(G_k(q)=\sum_{n\ge0}w(n)q^{(n^2-k^2)/M}\) for \(|q|<1\). Equivalently the summands group into \((-1)^r q^{Mr^2+2kr}(1+q^{2r+1})\) for \(r\ge0\), on writing \(n=Mr+k,Mr+k+1\). By [A, §5.2] (using the formal-expansion convention of [A, §2]), this yields the full radial expansion at odd-order roots of unity—in particular at \(q=1\)—matching the formal expansion of the multisum (2); this identification is an input from [A, §5.2], not deduced from local divisibility alone. Thus (4) applies with \(\nu=0,\ B=M\) and exterior factor \(e^{k^2u/M}\). Summing a period gives
\[
 F(x)=\frac{(e^{-kx}+e^{-(k+1)x})(1-e^{-Mx})}{1-e^{-2Mx}}
     =\frac{\cosh(x/2)}{\cosh(Mx/2)} .
\]
If \(K(y)=F(iy)=\cos(y/2)/\cos(My/2)=\sum c_j y^{2j}\), then \(M_{2j}=(-1)^j(2j)!c_j\). Hence
\[
 C=1,\qquad\lambda=k^2/M,\qquad D_j=\frac{(2j)!}{M^j}\,c_j.           \tag{8}
\]

## 4. The Hikami bound

Use Euler's products for sine and cosine. In the variable \(z=(2My/\pi)^2\), the kernel in (7) takes the form
\[
 K(y)=\prod_{h\ge1}\frac{1-z/v_h^2}{1-z/u_h^2}=\sum_{j\ge0}a_j z^j,
 \qquad u_h=2h-1,\quad v_h=2Mh/b .
\]
Since \(b<M\), \(v_h>2h>u_h\). Each ratio has nonnegative Taylor coefficients: its degree \(r\ge1\) coefficient equals \(u_h^{-2r}(1-u_h^2/v_h^2)\). The products converge locally uniformly for \(|z|<1\), by summability of the inverse squares, so all coefficient inequalities pass to the limit.

Retain the \(h=1\) factor separately. Its coefficients are \(1,\gamma,\gamma,\ldots\), with \(\gamma=1-(b/(2M))^2>3/4\) and \(\gamma<1\). Each coefficient from degree 1 onward is at least \(\gamma\) times its predecessor. Convolution with the remaining nonnegative product preserves this inequality: if its coefficients are \(p_j\), then \(a_j=p_j+\gamma\sum_{v=0}^{j-1}p_v\) for \(j\ge1\), \(a_0=p_0=1\). Consequently
\[
 a_j\ge\gamma a_{j-1}>0,\qquad
 \frac{D_j}{D_{j-1}}\ge\frac{M\gamma}{\pi^2}\,j(2j+1).               \tag{9}
\]
Here \(c_j=(2M/\pi)^{2j}a_j\); (9) includes the factorial and scale in (7). For \(m\ge2\) one has \(M\ge5\), and \((2j+1)/(j+1)\ge3/2\) for \(j\ge1\). Thus
\(2M\gamma(2j+1)/(j+1)>45/4>10>\pi^2\).
This makes (9) strictly larger than \(j(j+1)/2\ge S_j\) for every \(j\). We use only the exact bound \(\pi<22/7\), which follows, for example, by polynomial division and integration of \(x^4(1-x)^4/(1+x^2)\) on \([0,1]\): its positive integral is \(22/7-\pi\), and \(484<490\).

For the trefoil case \(m=1,\ell=0\) (matching the \((2,3)\)-torus-knot pairing of [C, §5.2]), we have \(M=3,b=2,v_h=3h\). Cancel all odd multiples of 3 against the odd denominator indices. Pair every remaining numerator index \(6h\) with the distinct remaining denominator index \(6h-1\). The denominator at index 1 remains free. Hence \((1-z)K(y)\) has nonnegative coefficients and \(a_j\ge a_{j-1}\). Replace \(\gamma\) by 1 in (9). For \(j\ge2\), \(2M(2j+1)/(j+1)\ge10>\pi^2\). At \(j=1\), the quadratic Taylor term of \(K\) is \(M^2/2-b^2/6\); directly \(D_1=(3M^2-b^2)/(8M)=23/24\), \(\lambda=1/24\). Thus \(D_1=S_1\) and §2 applies here as well. This completes the proof for (1).

## 5. The partial theta bound

This time \(z=(My/\pi)^2\). Euler's cosine product in (8) cancels every numerator index \(M(2h-1)\) against the same odd denominator index because \(M=2k+1\) is odd:
\[
 K(y)=\prod_{\substack{r\ge1\ {\rm odd}\\ M\nmid r}}(1-z/r^2)^{-1}.
\]
There is still a factor at index 1, since \(M\ge3\). The rest has nonnegative coefficients and constant term 1 (the convergence justification is as above). Thus \(c_j\ge (M/\pi)^2 c_{j-1}>0\) and
\[
 D_j/D_{j-1}\ge M(2j)(2j-1)/\pi^2 .
\]
For \(j\ge2\), \(4M(2j-1)/(j+1)\ge12>\pi^2\), so \(D_j>S_jD_{j-1}\). Direct expansion gives \(c_1=(M^2-1)/8\), hence
\[
 D_1=k(k+1)/M=k-\lambda .
\]
As \(\lambda<k\) and \(k\) is integral, \(k-\lfloor\lambda\rfloor\ge1\); this is precisely \(D_1\ge1-\delta=S_1\). For \(k=1\), \(\lambda=\delta=1/3\), \(D_1=S_1=2/3\), and the reciprocal linear coefficient is \(D_1+\lambda=1\). Higher degrees are strictly positive by (3), not by a nonexistent strict inequality at \(j=1\). This completes the proof.

## 6. A note on the printed definition and tables

In both v2 of [G] and the journal article (p. 12), (3.18) prints \(2n_{k-1}^2+n_{k-1}\), whereas the defining sum in [A, §5.2] has \(2n_{k-1}^2+2n_{k-1}\). Formula (2) is the latter, and is the series giving [G, (3.20)]. The difference is not harmless algebra: for \(k\ge3\), lowering the exponent by \(n_{k-1}\) increases the coefficient of \(X^2\) at \(q=1-X\) by \(k-1\). Indeed only the chains with \(n_k=n_{k-1}=1\) affect this degree; the lower entries are a monotone binary string of length \(k-2\), with \(k-1\) possibilities. At \(q=1\) their Gaussian factors equal 1, and the missing exponent contributes \(X\) in addition to the outer factor \(1-q=X\). Terms with \(n_k\ge2\) can differ only in degree at least 3. Our theorem concerns the canonical family (2) identified by [G, (3.20)] with the Ahlgren–Kim–Lovejoy partial theta identity; it is not a theorem about this different literal variant.

Writing \(U(1-T)=\sum\xi_hT^h\), the reciprocal coefficient for \(n\ge1\) is
\[
 \sum_{h=1}^n(-1)^{n-h}{n-1\choose h-1}\xi_h,
\]
by \(T=X/(1+X)\). This signed formula is printed correctly, unnumbered, between (4.1) and (4.2) of [G]. The reciprocal data for \(G_k\) occur in **Table 7** (journal p. 15), not Table 6 (the latter concerns the fractional-linear substitution for \(X_5^{(\ell)}\)). For instance, at \(k=1\) the first coefficients at \(1-X\) are \(1,1,2,6\), from (2) or [A, §6]. Thus the reciprocal coefficients begin \(1,1,1,3\), not \(1,1,3,11\). All 43 displayed entries of the five rows of Table 7 agree instead with the unsigned transform \(\sum_{h=1}^n{n-1\choose h-1}\xi_h\). Algebraically this makes the substitution \(T=X/(1-X)\), i.e. \(q=(1-2X)/(1-X)\), **not** \(q=(1-X)^{-1}\). This identifies a numerical pattern, not the authors' computational procedure. Neither the table nor any finite computation is used in proving the theorem.

## References

[A] S. Ahlgren, B. Kim and J. Lovejoy, *Dissections of strange \(q\)-series*, Ann. Comb. **23** (2019), 427–442. [Preprint, §§2, 5–6](https://arxiv.org/pdf/1812.02922v1).

[C] D. Chicharro Gordo, *Strange identities for torus knots*, [arXiv:2612.41011v1](https://arxiv.org/pdf/2612.41011v1), Theorem 2.4 and §5.

[G] A. Goswami, A. K. Jha, B. Kim and R. Osburn, *Asymptotics and sign patterns for coefficients in expansions of Habiro elements*, Math. Z. **304** (2023), Article 57. [Journal](https://doi.org/10.1007/s00209-023-03307-5); [arXiv:2204.02628v2](https://arxiv.org/pdf/2204.02628v2).

[H] K. Hikami, *\(q\)-series and \(L\)-functions related to half-derivatives of the Andrews–Gordon identity*, Ramanujan J. **11** (2006), 175–197. [Preprint, Theorem 2](https://arxiv.org/pdf/math/0303250v2).

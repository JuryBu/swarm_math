# A determinant for the local-constancy matrix of Ganguli and Kumar

## Abstract

A binomial matrix over the prime field occurs in Ganguli and Kumar's study of the reduction of crystalline representations. They proved that its image contains the required coordinate vectors on several ranges, and found computationally that the matrix is invertible on the complementary ranges. We give a determinant product on the latter ranges. The calculation extracts one congruence class of powers of a polynomial, removes its two extreme coefficients, and takes Taylor coefficients at one. Frobenius reduces the extraction to two ordinary coefficients. A Newton polynomial then turns the resulting determinant into a Vandermonde determinant. This proves their matrix conjecture and, by their Hecke-operator argument, their monomial conjecture.

## 1. The matrix and the remaining ranges

Use the conventions of Ganguli and Kumar [1, Section 1.5, equations (1.2)--(1.3), Lemma 3.1, equations (3.1)--(3.2), and Section 5] (corresponding in the preprint [1, arXiv v1] to Section 2.6, equations (2.5)--(2.6), Lemma 3.1, equations (3.2)--(3.3), and Section 5). Let \(p\ge5\) be prime, \(2\le b\le p\), \(1\le c\le p-1\), \(s=b+c(p-1)\), and \(r=s+p^t(p-1)d\) with \(t\ge2\), \(d\) a positive integer prime to \(p\). Put
\[
 \epsilon={\bf1}_{b<2c-1}+{\bf1}_{b<2c-2-p},\qquad
 e=\epsilon_1={\bf1}_{b\le2m}+{\bf1}_{b\le2m-(p-1)}.
\]
Here \(1\le m\le c-1-\epsilon\). In particular \(m<p-1\). Put \(k_j=b-m+j(p-1)\). Throughout we reduce modulo \(p\) unless otherwise indicated. For nonnegative upper index, an ordinary binomial coefficient is zero outside its usual range. Later, when a variable or negative upper index is explicitly used in a binomial *polynomial*, it has the falling-factorial meaning.

Note globally that \(e\le\epsilon\) under the standing hypotheses alone: if \(e\ge1\) then \(b\le2m\le2c-2\), giving \(\epsilon\ge1\) and hence \(m\le c-2\); if \(e=2\) then \(b\le2m-p+1\le2c-3-p\), giving \(\epsilon=2\). In particular \(e\le c-m-1\).

Write \(u_i=c-m+i-1\), \(1\le i\le m+1\), and let \(\lambda_i\) be the Lagrange cardinal polynomial at \(u_i\) on the \(m+1\) nodes \(c-m,\ldots,c\). The matrix \(A\) in [1, (5.1)], in precisely the row and column orders used there, is
\[
 A_{i,l}=\sum_{j=e}^{c-1}\lambda_i(j)\binom{r-l}{k_j},
 \qquad 1\le i\le m+1,\quad 0\le l\le m.                 \tag{1}
\]
Indeed, for \(j=c-m-a\) with \(a\ge1\), the product defining the cardinal polynomial gives
\[
 \lambda_i(j)=(-1)^{i+1}\binom{i+a-2}{a-1}\binom{m+a}{i+a-1}.
\]
For \(c-m\le j\le c-1\) it is the Kronecker delta. This is exactly the definition of \(\alpha(i,l)\) in [1, (3.1)] (preprint [1, (3.2)]); the row \(i=m+1\) has no additional delta term. In (1), \(r\) may be replaced by \(s\): every retained exponent is nonnegative and at most \(s-m<p^2\), and \((1+x)^{r-s}\equiv1\bmod x^{p^2}\) in characteristic \(p\).

**Theorem 1.** The image of \(A\) contains the first \(m\) standard basis vectors. On the complement of the ranges proved in [1, Theorem 8.1], \(A\) is invertible, with determinant given by (9) below.

We spell out how the complement is used. In addition to the standing parameter conditions, the remaining cases are [1, Remark 8.3]:
* \(2c-2-p\le b\le2c-4\), \(b/2\le m\le b-1\), \(m\le c-2\);
* \(2c-4-p\le b\le2c-3-p\), \(b/2\le m\le b-1\);
* \(2\le b\le2c-5-p\), with either \(b/2\le m\le b-1\) or \((p+b-1)/2\le m\le c-3\).

These are integer ranges. In the first type of \(m\)-interval one has \(e=1\); in the second type one has \(e=2\). With
\[
 h=b-m+(e-1)(p-1),\quad C=c-e+1,\quad n=h+C(p-1)=s-m,
\]
both types give
\[
                 1\le h\le m,\qquad m+2\le C\le p-1.       \tag{2}
\]
For the first inequality use \(m\le b-1,\ 2m\ge b\) when \(e=1\), and \(2m\ge p+b-1,\ m<p-1\) when \(e=2\). For the second inequality use the global bound \(e\le\epsilon\) proved above, which gives \(C-m=c-e+1-m\ge 2+\epsilon-e\ge 2\) and \(C\le p-1\). The rest of the proof is a calculation under (2).

## 2. From the matrix to a truncated extraction

Let \(P(x)=\sum_{i=0}^m P_i x^i\) over \(\mathbb F_p\). For \(F(x)=(1+x)^nP(x)\) set
\[
 S_P(y)=\sum_{j=1}^{C-1}[x^{h+j(p-1)}]F(x)\, y^j,\qquad
 O_a(P)=[w^a]S_P(1+w)\quad(0\le a\le m).                \tag{3}
\]
Here the old exponent index in (1) is \(e-1+j\). When \(P=(1+x)^{m-l}\), the polynomial \(F\) is the one that produces column \(l\) of (1). Specifically, if \(T_{a,i}=\binom{C-m+i-1}{a}\), then the column of jets \((O_a)\) is \(TA_{\bullet,l}\). This follows by interpolating the degree-\(a\) polynomial \(\binom{j}{a}\) on the shifted nodes \(C-m,\ldots,C\); its values at the original summation nodes are reproduced exactly. Also \(\det T=1\), since these nodes are consecutive and the leading coefficients are \(1/a!\). Thus the jet determinant on the ordered inputs \((1+x)^m,\ldots,1\) is \(\det A\).

To include the two ends \(j=0,C\), put \(D=p+h-C\), so \(n=p(C-1)+D\), \(0<D<p\). In the ring with relation \(x^{p-1}=y\) we have \(x^p=xy\), hence the full extraction is
\[
 [x^h]G(x,y)+y[x^{p-1+h}]G(x,y),\qquad
 G=(1+x)^D(1+yx)^{C-1}P(x).
\]
Here the brackets on the right are taken *before* reducing in \(x\). Indeed \(G\) has \(x\)-degree at most \(p-1+h+m<2(p-1)+h\), and the remainder in the monic relation has unique coefficients in \(\mathbb F_p[y]\). Likewise the original exponents in the residue class start at \(h\) and end at \(n\), because \(\deg F\le n+m<n+p-1\). To obtain (3), subtract \(L+Uy^C\), where
\[
 L=[x^h]F=\sum_i P_i\binom{D}{h-i},\qquad
 U=[x^n]F=\sum_i P_i\binom{n}{i}.
\]
The formula for \(L\) uses \(h<p\) and Frobenius.

## 3. Jets and the two endpoints

Use the binomial polynomial
\[
 B(v)=\sum_{i=0}^mP_i\binom{h-1-v}{i},\qquad Z(v)=B(v)-U .
\]
Since \(n\equiv h-C\bmod p\) and \(i<p\), one has \(U=B(C-1)\). Expand \(1+(1+w)x=(1+x)+wx\). In degree \(a\) of \(w\), the coefficient inside \(G\), after removing \(\binom{C-1}{a}\), is \(x^a(1+x)^{p-1+h-a}P(x)\). The upper extraction at \(p-1+h\) on this expression gives \(B(a)\) by reversing binomial coefficients. For the lower extraction at \(h\) there are three cases. If \(a<h\), put \(v=h-a\ge1\). At degree \(v<p\), \((1+x)^{p-1+v}\) has the coefficients of \((1+x)^{v-1}\). The resulting sum is \(\sum_{i\ge1}P_i\binom{v-1}{i-1}=B(a-1)-B(a)\). If \(a=h\), the lower extraction is \(P_0=B(h-1)\); if \(a>h\), it vanishes. Multiplying the upper extraction by \(1+w\) and subtracting the endpoints now gives
\[
\begin{aligned}
 O_0&=Z(-1)-L,\\
 O_a&=\binom Ca Z(a-1) &&(1\le a<h),\\
 O_h&=\binom Ch Z(h-1)+\binom{C-1}h B(h),\\
 O_a&=\binom{C-1}a Z(a)+\binom{C-1}{a-1}Z(a-1) &&(h<a\le m).
\end{aligned}                                                   \tag{4}
\]
There is a second expression for the low endpoint:
\[
 L=\sum_{k=0}^{h}(-1)^k\binom Ck B(k-1).                     \tag{5}
\]
To see it, invert \(B(h-1-v)=\sum_i P_i\binom vi\) for \(0\le v\le h\). The coefficient of \(B(h-1-v)\) in \(L\) is
\[
 \sum_{i=v}^h(-1)^{i-v}\binom iv\binom D{h-i}
 =[z^{h-v}](1+z)^{D-v-1}
 =\binom{D-v-1}{h-v}.
\]
Writing \(k=h-v\) and reducing gives \(\binom{k-C-1}{k}=(-1)^k\binom Ck\), as required. The generating series proof uses \(\sum_{j\ge0}(-1)^j\binom{v+j}v z^j=(1+z)^{-v-1}\).

Suppose that all the jets vanish. The equations with \(1\le a<h\) first give \(Z(0)=\cdots=Z(h-2)=0\), with no conditions if \(h=1\). Using (5) in \(O_0\), and the alternating partial sum \(\sum_{k=0}^h(-1)^k\binom Ck=(-1)^h\binom{C-1}h\), gives
\[
       \binom{C-1}h U+\binom Ch Z(h-1)=0.                    \tag{6}
\]
Subtracting this equation from the \(h\)-th jet gives \(Z(h)=0\). The higher jets now give \(Z(h+1)=\cdots=Z(m)=0\) successively. Finally \(Z(C-1)=0\) by construction. Thus \(Z\) of degree at most \(m\) vanishes on the \(m+1\) distinct field elements
\[
          C-1,\quad 0,\ldots,h-2,\quad h,\ldots,m.            \tag{7}
\]
Consequently \(Z=0\), and (6) gives \(U=0\). Since the binomial polynomials forming \(B\) have distinct degrees and nonzero leading coefficients, \(P=0\). This proves injectivity, including \(h=1\) and \(h=m\); all binomial pivots used here are nonzero by (2).

## 4. The determinant and the monomials

For the ordered list \(v_0,\ldots,v_m\) in (7), let \(V=\prod_{j<k}(v_k-v_j)\). The input change from the ordered polynomials \((1+x)^m,\ldots,1\) to increasing power coefficients has determinant \((-1)^{m(m+1)/2}\). The Newton evaluation map on the list (7) has determinant \((-1)^{m(m+1)/2}V/\prod_{a=0}^m a!\). Replacing evaluations other than the first by their differences from \(U=B(C-1)\) does not alter that determinant. The resulting coordinates are \(U\), followed by the \(Z\)-values in the order of (7) with the first point omitted. In particular \(Z(h-1)\) depends linearly only on the latter coordinates, not on \(U\): interpolate \(Z\) on (7) with its first value fixed at zero.

For clarity, row operations in (4) reduce \(O_0\), using the rows \(1,\ldots,h-1\), to
\[
 O'_0=(-1)^{h+1}\left(\binom{C-1}h U+\binom Ch Z(h-1)\right).
                                                                  \tag{8}
\]
This follows from (5) without imposing any vanishing hypothesis. Add \((-1)^hO'_0\) to \(O_h\); the resulting row is \(\binom{C-1}h Z(h)\). Only row zero now depends on \(U\). Expanding on the \(U\)-column leaves a triangular matrix with diagonal entries \(\binom Ca\) for \(1\le a<h\) and \(\binom{C-1}a\) for \(h\le a\le m\). Incorporating both basis changes and \(\det T=1\), we obtain, **in \(\mathbb F_p\)**,
\[
 \boxed{\displaystyle
 \det A=(-1)^{h+1}\binom{C-1}h
 \left(\prod_{a=1}^{h-1}\binom Ca\right)
 \left(\prod_{a=h}^m\binom{C-1}a\right)
 \frac{\prod_{j<k}(v_k-v_j)}{\prod_{a=0}^{m}a!}.}             \tag{9}
\]
This is a determinant congruence for the original integer matrix, not an equality with its unreduced determinant. No numerator or denominator factor vanishes in the field: the nodes are distinct in \([0,p-2]\), and all factorial arguments are smaller than \(p\). The complementary cases are exactly those in [1, Theorem 8.1], where the authors already proved the required image statement, not general invertibility. This finishes Theorem 1.

For the monomial assertion, put \(q(j)=x^{r-b+m-j(p-1)}y^{b-m+j(p-1)}\). Under the hypotheses of [1, Conjecture 5.2] let \(\nu=\lfloor\nu(a_p)\rfloor\); one requires \(1<\nu(a_p)<p-1,\ t>\nu(a_p)+c,\ s>2\nu(a_p)\), \(1\le m\le\min(\nu,c-1-\epsilon)\), and \((m,\nu)\ne(\nu,\nu(a_p))\). Because \(e\le\epsilon\) holds globally from the standing hypotheses alone, every column index \(0\le l\le m\) satisfies \(m\le c-1-e\), \(t>\nu(a_p)+c-1\), and \((l,\nu)\ne(\nu,\nu(a_p))\) (vacuous when \(\nu(a_p)\) is nonintegral, and otherwise \(l\le m<\nu\)), so the first assertion of [1, Proposition 4.4] (equation (4.4) in the published edition, equation (4.5) in the preprint) applies directly to every column without invoking the stronger restrictions of its second assertion. Given \(c-m\le j\le c-1\), choose a solution of \(AX=e_{j-(c-m)+1}\) by Theorem 1. Lift its entries to \(p\)-adic integers. The corresponding linear combination of the test functions of [1, Proposition 4.4] isolates the term \([g,q(j)]\) after application of \(T-a_p\), modulo the sum of the induced filtration space and \(\ker P\). Here \(P\) denotes the quotient map of [1], not the auxiliary polynomial above. As in [1, Section 5], this gives \(q(j)\in V_r^{(m+1)}+\ker P\) in the compact-induction notation of [1, Section 1.5] (preprint Section 2.6). This proves Conjecture 5.2 with its own hypotheses; no converse implication is needed.

## Reference

[1] A. Ganguli and S. Kumar, *Determination of certain mod \(p\) Galois representations using local constancy*, Journal de théorie des nombres de Bordeaux **38** (2026), no. 1, 111–161. [DOI: 10.5802/jtnb.1357](https://doi.org/10.5802/jtnb.1357). Preprint: [arXiv:2406.15600v1](https://arxiv.org/abs/2406.15600v1).

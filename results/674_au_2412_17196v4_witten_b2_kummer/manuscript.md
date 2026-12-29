# Two Kummer congruences for the Witten zeta values of type \(B_2\)

## Abstract

For the unscaled four-factor Dirichlet series of type \(B_2\), we prove both the ternary and the binary congruence proposed by Kam Cheong Au. In the ternary case a bounded alternating measure removes one Bernoulli functional. Splitting the other variable at the three roots of a cubic yields an integral restricted power series interpolant up to an exponentially small error. The moving denominators in this construction are removable by the residue theorem for a rational function on the projective line, and by a degree bound. A finite rational certificate then gives the two extra powers of three in the period. In the binary case the boundary term dominates; we obtain the exact valuation of the remaining Bernoulli convolution.

## 1. Statement and finite value formula

Write \(P(x,y)=xy(x+y)(x+2y)\). Let \(X_n=\xi_{B_2}(1-2n)\), where \(\xi_{B_2}(s)\) is the continuation of \(\sum_{x,y\ge1}P(x,y)^{-s}\). This is \(6^{-s}\) times the representation zeta function of \(\mathrm{Spin}(5)\). Throughout \(n\ge1\), \(r=2n-1\), \(K=8n-2\), \(f(z)=(1+z)(1+2z)\), \(C_k=[z^k]f(z)^r\), and
\[
 b_n=\mathrm B(2n,n)=\frac{(2n-1)!(n-1)!}{(3n-1)!}
     =\frac{3}{2n\binom{3n}{n}}.
\]

**Theorem.** \(U_n=3^{1-r}X_n\) is a ternary unit. For \(m\ge2,\ 2n-1\ge m\),
\[
 U_{n+3^{m-2}}\equiv U_n\pmod{3^m}.
\]
Also \(W_n=S_nX_n\), \(S_n=2^{3n+3}n(3n)!/(n!)^2\), is a binary unit, with
\[
 W_{n+2^{m-1}}\equiv W_n\pmod{2^m}\qquad(m\ge3,\ m\le4n-2).
\]
These are Conjectures 4.7A and 4.7B of [1]. We do not address the quinary analogue in type \(G_2\). Unlike the twisted \(p\)-adic multiple \(L\)-functions of Furusho--Komori--Matsumoto--Tsumura [2, Theorem 2.10], which interpolate Euler-depleted sums with characters over unit tuples, the present theorem treats the unscaled diagonal negative-odd-integer values of \(\xi_{B_2}\) directly (complementing the explicit nonpositive-integer formulas for generalized multiple Hurwitz and Witten zeta values of [1] and Rutard [3]).

We use [1, Theorem 4.1] in the following exact form:
\[
 X_n=M+C,\quad
 C=\sum_{k=0}^{2r} C_k\,\zeta(-r-k)\zeta(-3r+k),\quad
 M=\frac{b_n}6(1+2^{-2r-1})\zeta(-4r-1).                 \tag{1}
\]
Here and below the negative integer values are \(\zeta(1-j)=-B_j/j\) for \(j\ge2\), with \(B_1=-1/2\). To verify the closed form in (1), the boundary coefficient in [1] is
\(-[z^h](f^r\log f+g^r\log g)\), \(h=3r+1,\ g(z)=(z+1)(z+2)=2f(z/2)\); its multiplier is \(\zeta(-4r-1)/3\). The constant logarithm in \(g\) cannot contribute. Differentiating \(\binom{s}{h-j}\) at \(s=r\), or integrating the resulting beta coefficient, gives
\[
 [z^h]f^r\log f=
 \int_0^1[t(1-t)(t-2)]^r\,dt+
 2^{2r+1}\int_0^1[t(1-t)(2t-1)]^r\,dt .
\]
Indeed expand the polynomial factor opposite each logarithm; the coefficient of \((1+z)^r\log(1+z)\) at \(h-j>r\) is
\((-1)^{h-j-r-1}\int_0^1t^{h-j-r-1}(1-t)^r\,dt\). The second displayed integral vanishes by reflection and oddness. In the first put \(u=1-t\) and then \(v=u^2\); its value is \(-b_n/2\). The reciprocal term multiplies this by \(2^{r-h}\), proving (1).

## 2. The two functionals at three

Let \(V\) be the rational polynomial functional \(V(Y^j)=B_j\), and \(B_j(\beta)=V((\beta+Y)^j)\). We use \(V(h)=\frac13\sum_{a=0}^2V(h(a+3Y))\), which follows from the Bernoulli distribution identity or its exponential generating function. The von Staudt--Clausen theorem gives \(v_p(B_j)\ge-1\) for \(p=2,3\), including the initial indices; hence \(v_3(B_j(\beta))\ge-1\) for \(\beta\in\mathbb Z_3\). Also
\[
 B_j(\beta)-B_j(0)\in j\mathbb Z_3\quad(j\ge1),            \tag{2}
\]
by the difference identity \(B_j(b+1)-B_j(b)=jb^{j-1}\), telescoping at integers and continuity.

Define a bounded \(\mathbb Z_3\)-valued measure \(\mu\) by giving the class \(a\bmod 3^h\) mass \((-1)^{a-1}/2\), with \(1\le a\le3^h\). The three child masses add to the parent. Restriction to \(3\mathbb Z_3\) is the image of \(\mu\) under \(x\mapsto3x\). Its \(j\)-th moment (\(j\ge1\)) is
\[
 \mu(x^j)=(1-2^{j+1})\zeta(-j).
\]
In fact the exponential generating polynomial sum at level \(h\) is \(e^t(1+e^{3^ht})/(2(1+e^t))\); take coefficientwise limits for the identity. Put \(D=1-2^{2r+1}\), a ternary unit, and define the ordinary polynomial primitive \(F_x(y)=\int_0^y P(x,z)^r\,dz\). Then
\[
 C=-D^{-1}\int_{\mathbb Z_3} V_y(F_x(y))\,d\mu(x).       \tag{3}
\]
To see this, expand \(F_x=\sum C_k x^{3r-k} y^{r+k+1}/(r+k+1)\). The second zeta factor in the convolution is thereby multiplied by \(1-2^{3r-k+1}\). Since \(C_{2r-k}=2^{r-k}C_k\) and the product of the two zetas is preserved by reversing \(k\), the whole sum is multiplied by \(D\).

For \(x\) a unit, the three roots \(A_x=\{0,-x,-x/2\}\) of \(P(x,y)\) represent all classes modulo three. The primitive takes values \(0,0,c x^{4r+1}\), respectively, with
\(c=4^{-(r+1)}b_n\). The second value follows by reflection \(y\mapsto-x-y\). For the third, scale \(y=xt\) and substitute \(u=t(t+1)\) in the primitive up to \(-1/2\); this gives \(\int_0^{-1/4}u^r(1+4u)^{n-1}du=c\). Consequently the three center values averaged equal \(c x^{4r+1}/3\). Moreover
\[
 D^{-1}\int_{\mathbb Z_3} c x^{4r+1}/3\,d\mu(x)=M,       \tag{4}
\]
by the moment formula and \((1-2^{4r+2})/D=1+2^{2r+1}\). Formula (4) is exact over the entire axis, not just over its units.

## 3. An integral analytic interpolant modulo \(3^{2n-1}\)

Let \(R=\mathbb Z_3\langle T\rangle\), the restricted power series in \(T\) with coefficients tending to zero, with its coefficient supremum norm. We prove
\[
 \exists H\in R\quad H(n)\equiv U_n\pmod{3^{2n-1}}\quad(n\ge1).       \tag{5}
\]
We give the details since division by the exponent before interpolation need not preserve integrality.

In exponents and binomials below extend \(r=2T-1\). For \(u\in\mathbb Z_3^\times\) and an integer affine exponent \(a=a_0+a_1T\) of fixed parity \(\epsilon\) at integral \(T\), interpolate \(u^a\) as
\(\omega(u)^\epsilon\exp(a\log(u/\omega(u)))\), where \(\omega(u)\in\{1,-1\}\) is its residue lift. This is in \(R\), uniformly in \(u\), and is constant modulo three in the coefficient norm. For any integral affine \(a\), \(\binom a h\) has norm at most \(3^{v_3(h!)}\). For fixed \(\beta\in\mathbb Z_3\) and \(j=j_0+j_1T\) of fixed parity set
\[
 L_j(\beta)=\sum_{0\le b<3,\ u=\beta+b\in\mathbb Z_3^\times}
 u^j\sum_{h\ge0}\binom jh(3/u)^h B_h .
\]
The inner series converges in \(R\), with term valuations at least \(h-v_3(h!)-1\) for \(h\ge1\), hence \(L_j(\beta)\in R\) uniformly. At nonnegative integer exponents it is the unit part of the distribution identity
\[
 3B_j(\beta)=L_j(\beta)+3^j B_j(\beta'),\qquad
 \beta'=(\beta+b_0)/3,\ \beta+b_0\equiv0\bmod3,\quad 0\le b_0<3.       \tag{6}
\]
At a parameter where \(j=0\), the analytic value is 2 for even parity, 0 for odd parity: the two retained residues have opposite signs. This distinction matters even if that parameter is not an ordinary positive integer.

**Unit \(x\).** For \(\alpha\in A_x\), let \(b_\alpha\) be its representative in \(\{0,1,2\}\), \(\beta_\alpha=(b_\alpha-\alpha)/3\), and put
\[
 A_{\ell,\alpha}(r)=[z^\ell]\{P(x,\alpha+z)/z\}^{r},\qquad j=r+\ell+1.
\]
The quadratic inside the braces has unit constant term \(a\) and integral other coefficients \(b,d\). The definition extends analytically by the finite expansion
\(\sum_{h=\lceil\ell/2\rceil}^{\ell} a^{r-h}\binom rh\binom h{\ell-h} b^{2h-\ell}d^{\ell-h}\).
Its norm is at most \(3^{v_3(\ell!)}\), uniformly in \(x,\alpha\). At an ordinary \(n\), integration about the three roots gives exactly
\[
 3^{1-r}(V_y F_x-cx^{4r+1}/3)
 =\sum_{\ell=0}^{2r}3^\ell\sum_{\alpha\in A_x}
       A_{\ell,\alpha}(r)\,\frac{3 B_j(\beta_\alpha)}{j}.       \tag{7}
\]
Define the analytic right side by replacing \(3B_j\) by \(L_j\) and summing over all \(\ell\ge0\). To prove it is in \(R\), consider \(T_0=-\ell/2\), where \(j=0\). For odd \(\ell\) each \(L_j\) vanishes there. For even \(\ell\), \(T_0\) is an integer and \(r_0=-\ell-1\) is odd, so the powers at this point are the actual negative powers. All \(L_j\) equal 2 and
\[
 \sum_{\alpha\in A_x} A_{\ell,\alpha}(-\ell-1)=0.
\]
These are precisely the residues of \(P(x,y)^{-\ell-1}dy\) at its three finite poles. There is no residue at infinity, by degree. Division by \(j=2(T-T_0)\) therefore does not increase the Gauss norm. Indeed division of a restricted series vanishing at \(t\in\mathbb Z_3\) by \(T-t\) is bounded, by the identity for \((T^h-t^h)/(T-t)\). Thus the analytic summands have valuation at least \(\ell-v_3(\ell!)\), tending to infinity.

For the error estimate in (7), at integral \(n\) write \(B_j(\beta'_\alpha)=B_j+ j z_\alpha\) by (2). When \(\ell\) is even the same residue argument *without the \(L_j\)* gives a norm bound \(3^{v_3(\ell!)}\) for \(\sum_\alpha A_{\ell,\alpha}/j\). When \(\ell\) is odd, \(\sum_\alpha A_{\ell,\alpha}=0\) at each positive \(n\): the two outside-root quadratics are obtained from each other by \(z\mapsto-z\), and the central-root quadratic is even. Since each actual \(A_{\ell,\alpha}\) is integral, (6) shows that each discarded term, after summing its roots, has valuation at least
\(j+\ell-1-v_3(\ell!)\ge r\). The extended terms beyond \(2r\) vanish at positive integer \(n\) (and \(j>0\)).

**Nonunit \(x=3t\).** Let \(c_i(r)=[u^i](2+3u+u^2)^r\), \(j=3r+1-i\). Expanding \(P(x,y)^r=x^r y^{3r}(2+3x/y+(x/y)^2)^r\) gives
\[
 3^{1-r}V_yF_{3t}
 =\sum_{i=0}^{2r}3^i c_i(r)t^{r+i}\frac{3B_j}{j}.          \tag{8}
\]
As before \(c_i\) has norm at most \(3^{v_3(i!)}\). If \(i\not\equiv1\bmod3\), \(j=6T-2-i\) is invertible in \(R\): it has unit constant term and the coefficient of \(T\) is divisible by three. Otherwise \(r_0=(i-1)/3\ge0\) is an integer, and \(c_i(r_0)=0\) by \(2r_0<i\). This remains true after parity interpolation: even if the parity at this point differs from that of the integer \(r_0\), the interpolated factors \(2^{r-h}\) all differ from the ordinary ones by the *same* sign. Thus division by \(j=6(T-(r_0+1)/2)\) costs at most one power of three. In particular \(3^ic_i/j\in R\), with valuation at least \(i-v_3(i!)-1\) in this latter case (\(i\ge1\)), and these valuations tend to infinity.

For unit \(t\) replace \(3B_j\) by \(L_j(0)\) and sum over all \(i\). For nonunit \(t\) approximate the whole expression by zero. Each term dropped from (8) is in \(3^r\mathbb Z_3\): for the nonunit moment in (6) use \(j\ge r+1\) for \(i\le2r\), and for nonunit \(t\) use \(3^r\mid t^{r+i}\) and \(3B_j\in\mathbb Z_3\). For \(i>2r\) the analytic evaluation of \(c_i/j\) vanishes **except possibly at \(i=3r+1\)**. At this exceptional index evaluation is by a removable limit rather than the literal zero. Its contribution has valuation at least \(3r-v_3((3r+1)!)\ge r\), by Legendre's formula (also for \(r=1\)). It is therefore within the claimed error.

Finally \(3^{1-r}c(3t)^{4r+1}/3\in3^r\mathbb Z_3\). For instance \(b_n=\int_0^1u^{2n-1}(1-u)^{n-1}du\) has valuation at least \(-\lfloor\log_3(3n-1)\rfloor\) by termwise integration. This accounts for the nonunit part of (4); it must not be omitted in the exact identities. Combine (3), (4), (7), (8), multiply the analytic expressions by \(-D^{-1}\), and integrate against \(\mu\) (against the pullback \(\mu(t)\) on the nonunit branch). The interpolated \(D\) is a unit in \(R\), being constant nonzero modulo three. All series converge in Gauss norm uniformly in the spatial unit variables. Their coefficients are continuous there: selections of residue representatives are locally constant, and power series, finite sums, and the bounded division used above preserve continuity. Consequently coefficientwise integration against the bounded measure preserves \(R\) and the error bound. This proves (5).

## 4. Finite certificate and infinite periods

For an integral restricted series \(H\), both \(H,H'\) are 1-Lipschitz and \(H(t+h)=H(t)+hH'(t)\bmod h^2\) for \(t,h\in\mathbb Z_3\). The following are exact finite data. Each row lists the common residues of \(U_k,U_{k+d}\), in increasing order of \(k\); repeated blocks are indicated by exponents.

| \(k\) | \(d\) | modulus | common residues |
|---|---:|---:|---|
| 2 through 10 | 1 | 9 | \(7\) repeated 9 times |
| 2 through 28 | 3 | 27 | \((25,25,16)\) repeated 9 times |
| 3 through 11 | 9 | 81 | \(25,43,79,25,16,25,25,70,52\) |

For clarity, the following finite rational algorithm reproduces the entire certificate without any transcendental evaluation. Generate \(B_0=1,\ B_j=-(j+1)^{-1}\sum_{i=0}^{j-1}\binom{j+1}iB_i\), through \(8\cdot31-2\). For each \(k=2,\ldots,31\), put \(r=2k-1\), \(c_{-1}=0,\ c_0=1\); compute
\[
 j c_j=3(r+1-j)c_{j-1}+2(2r+2-j)c_{j-2}\quad(1\le j\le2r).
\]
Use (1) with these \(c_j\) and the rational Bernoulli values, and multiply by \(3^{1-r}\). Reduce each fraction by inverting its reduced denominator at the indicated modulus. The recurrence is the coefficient comparison in \(f(f^r)'=rf'f^r\). These instructions and the displayed input ranges are also a direct reproducible finite proof of the three rows.

Each listed \(k,k+d\) has \(2k-1\) large enough for (5) at its row modulus. The first two rows test all residue classes modulo 9 and 27 respectively; Lipschitz continuity gives these same two period assertions for \(H\) on all of \(\mathbb Z_3\). In particular \(H\equiv7\bmod9\) everywhere. The third row and Taylor's formula at \(h=9\) give \(H'(k)\equiv0\bmod9\) for every \(k\bmod9\). Thus \(H'\) vanishes modulo nine everywhere. For \(m\ge4\), take \(h=3^{m-2}\); both \(hH'(t)\) and \(h^2\) vanish modulo \(3^m\). This gives every stated period for \(H\); (5) transfers it to \(U_n\) precisely in the stated range. The unit assertion follows for every \(n\ge1\) as \(2n-1\ge1\).

## 5. The binary congruence

The boundary part of (1) simplifies to
\[
 S_n M=4(2n-1)!!(1+2^{4n-1})\zeta(1-K).                     \tag{9}
\]
We show \(v_2(C)=-5-v_2(n)-v_2\binom{3n}{n}\), hence \(v_2(S_nC)=4n-2\).

For even \(a\ge2\), let \(J_a=2(1-2^{a-1})B_a\), and put \(J_0=1\). The distribution identity gives \(J_a=\sum_{i=0}^a\binom ai2^iB_i\), also for \(a=0\) with the indicated convention. If \(2^e\mid a-b\), then \(J_a\equiv J_b\bmod2^e\). Indeed Vandermonde's identity and \(\binom h t=(h/t)\binom{h-1}{t-1}\) bound the valuation of \(\binom ai-\binom bi\) from below by \(e-\lfloor\log_2 i\rfloor\) for \(i\ge1\) (interchange \(a,b\) if necessary). The factor \(2^i B_i\) has valuation at least \(i-1\).

Let \(t=2n+k,\ s=6n-2-k\), so \(t+s=K\). For even \(k\) one of \(t,s\) has valuation 1 and the other has valuation \(e\ge2\); relabel so \(2^e\mid t\). For \(n\ge2\), \(e\le\lfloor\log_2(6n-2)\rfloor\le2n-1\), so replacing the depleted \(J\)'s by \(2B\)'s costs nothing modulo \(2^e\). Thus \(2B_t\equiv1\) and \(2B_s\equiv2B_K\bmod2^e\). For odd \(k\) the zeta product is zero and \(ts\) is odd. With \(D_0=\sum_{k=0}^{2r}C_k/(ts)\), it follows that
\[
 C-\tfrac14(2B_K)D_0\in 2^{-3}\mathbb Z_2\qquad(n\ge2).     \tag{10}
\]
Indeed in an even term the numerator after multiplication by \(4ts\) is divisible by \(2^e\), while \(v_2(4ts)=e+3\). For the first index \(n=1\), direct substitution in (1) gives the claimed convolution valuation (indeed \(C=-1/480\)).

Partial fractions give \(KD_0=I_f+I_g\), where \(I_f=\int_0^1[x(1+x)(1+2x)]^r dx\), \(I_g=\int_0^1[x(1+x)(2+x)]^r dx\); use the reversed coefficients for the second integral. In \(I_f\) use \(u=x(x+1)\), giving \(\int_0^2u^{2n-1}(1+4u)^{n-1}du\in\mathbb Z_2\) termwise. In \(I_g\) use \(u=(1+x)^2-1\), giving \(\frac12\int_0^3 u^{2n-1}(1+u)^{n-1}du\). The path from 0 to \(-1\) contributes \(b_n/2\); on the path from \(-1\) to 3 set \(w=u+1\) and integrate the integral polynomial \(w^{n-1}(w-1)^{2n-1}\) from 0 to 4. Each monomial contributes an even integer locally at two before division by two, since \(4^j/j\in2\mathbb Z_2\) for \(j\ge1\). Thus \(D_0-b_n/(2K)\in2^{-1}\mathbb Z_2\). By von Staudt--Clausen \(2B_K\) is odd, so the leading value \((2B_K)b_n/(8K)\) in (10) has valuation \(-5-v_2(n)-v_2\binom{3n}{n}\), strictly below all errors. Legendre's factorial formula gives \(v_2(S_n)=4n+3+v_2(n)+v_2\binom{3n}{n}\), proving the stated valuation after scaling.

In (9), \(4\zeta(1-K)=-2B_K/(4n-1)\) is a unit. Modulo \(2^m\), \(m\le4n-2\), we may discard \(2^{4n-1}\), replace \(2B_K\) by \(J_K\), and drop \(S_n C\). Increasing \(n\) by \(2^{m-1}\) preserves \(4n-1\bmod 2^m\) and \(J_K\bmod 2^m\) by the preceding congruence. The extra odd factors of the double factorial represent every unit modulo \(2^m\) once; their product is 1 for \(m\ge3\), by inverse pairing and multiplication of the four self-inverse residues \(1,-1,1+2^{m-1},-1+2^{m-1}\). This proves the binary assertion.

## References

- [1] Kam Cheong Au, *On single-variable Witten zeta functions of rank two and three*, preprint (2026), Theorem 4.1 and Section 4.2. [arXiv:2412.17196v4](https://arxiv.org/abs/2412.17196v4).
- [2] Hidekazu Furusho, Yasushi Komori, Kohji Matsumoto and Hirofumi Tsumura, *Fundamentals of \(p\)-adic multiple \(L\)-functions and evaluation of their special values*, Selecta Math. (N.S.) **23** (2017), no. 1, 39–100. [DOI](https://doi.org/10.1007/s00029-016-0233-2); [arXiv:1508.07185](https://arxiv.org/abs/1508.07185).
- [3] Simon Rutard, *Values and derivative values at nonpositive integers of generalized multiple Hurwitz zeta functions*, J. Math. Soc. Japan (Advance Publication, July 2026), 1–40. [DOI](https://doi.org/10.2969/jmsj/94769476).


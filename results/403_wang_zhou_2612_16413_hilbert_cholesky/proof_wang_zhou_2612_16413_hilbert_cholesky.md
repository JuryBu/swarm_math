# Odd tangent characters on Hilbert schemes of points: a hook covariance and its Cholesky factor

## Abstract

We evaluate the intersection of two odd tangent Chern characters on the Hilbert scheme of points of a smooth projective complex surface. Its coefficient of the square of the first Chern class is the Gram matrix proposed by Wang and Zhou (Conjecture 2 of `arXiv:2612.16413v1/v2`). Two normalizations in their preprint differ by a factor of two; we specify which matrix the proposed factor decomposes. The calculation takes a derivative transverse to the symplectic torus in the connected affine-plane vertex, identifying the universal geometric coefficient with the top coefficient of a Poissonized Plancherel covariance of even hook moments. A formal filtration of the coherent infinite wedge applied to the hook character of Chen, Möller and Zagier computes that coefficient exactly: the odd oscillator of index \(r\) contributes \(I_0(2u)I_r(2u)/u\). We also invert the squared-binomial factor via a Neumann expansion and the reciprocal Bessel numbers of Carlitz, giving an explicit finite-sum formula, a Riccati proof of strict sign alternation, and three precise errata to the preprint.

## 1. The two normalizations

Put \(d_i=2i-1\), \(N=i+k-1\), and \(K^2=\int_S c_1(TS)^2\). Write
\[
 A_{ik}(S)=\int_{S^{[N]}}\mathrm{ch}_{d_i}(T S^{[N]})\,\mathrm{ch}_{d_k}(T S^{[N]}).
\]
As usual \(\mathrm{ch}_d=\sum_\ell \xi_\ell^d/d!\) in terms of Chern roots. For \(j\le i\) set \(T_{ij}=\binom{d_i}{i-j}^2\), \(b_{ij}=T_{ij}/d_i!\); set both to zero for \(j>i\).

**Theorem 1.** For every smooth projective complex surface and every \(i,k\ge1\),
\[
 A_{ik}(S)=K^2 C_{ik},\qquad
 C_{ik}=(-1)^{i+k}\sum_{j=1}^{\min(i,k)}(2j-1)b_{ij}b_{kj}.                 \tag{1}
\]
In particular no division by \(K^2\) is required when \(K^2=0\). For every finite leading section, \(C=LL^{\mathsf t}\), where \(L_{ij}=(-1)^{i+j}b_{ij}\sqrt{2j-1}\). In the normalization \(B=C/2\) the Cholesky factor is \(L/\sqrt2\).

Wang and Zhou [1] use \(A_{ik}=B_{ik}K^2\) in the **statement** of Theorem 1.4; its **proof** in Section 5.1 instead displays \(B_{ik}=A_{ik}/(2K^2)\). Theorem 1 proves their Conjecture 2 in the former convention. In the latter the literal factorization fails already at \(i=k=1\), since \(S^{[1]}=S\), \(C_{11}=1\), and \(B_{11}=1/2\). The free energy is \(\frac12\sum_{i,k}A_{ik}x_{d_i}x_{d_k}q^{i+k-1}\) in either convention. Its diagonal monomial coefficients are \(A_{ii}/2\), its mixed coefficients \(A_{ik}\), not \(A_{ik}/2\). With \(y_j=\sum_{i\ge j}L_{ij}q^{i-1}x_{d_i}\), this gives \(qK^2\sum_j y_j^2/2\). Here \(x_{d_i}\) are the original odd couplings; using \(x_i\) instead requires a reindexing.

The geometric inputs used below are ordinary Ellingsrud--Göttsche--Lehn universality [2] and fixed-point localization. We give both the short reduction via [1, Theorem 3.3 and Corollary 3.1] and an independent two-surface proof of the needed equivariant statement. In particular, we do **not** invoke Conjecture 2 as input. The vertex-operator approaches of Lehn [3], Li--Qin--Wang [4], and Boissière [5] give useful context; no formula for the desired two-point function is assumed from them. The coherent-state and current calculus used in Section 3 is classical [6--8], and the hook-character identity (5) is a theorem of Chen, Möller and Zagier [11, Thm. 13.5, eqs. (149) and (151)] (cited in [1, v1 lines 636--659]), for which we include a short Maya-diagram derivation. In the Plancherel literature, Panova's proof of Okada's single-moment conjecture [9, Thm. 1] already implies the entire first row \(b_{k1}\) via \(\operatorname{Cov}_\theta(|\lambda|,F)=\theta\partial_\theta\mathbf E_\theta F\) (since \(H_1=|\lambda|\), and triangular back-substitution from \(\prod_{j=1}^{k-1}(h^2-j^2)\) gives \([\theta^k]\mathbf E_\theta H_k=\binom{2k-2}{k-1}\binom{2k}{k}/(2k^2(2k-2)!)\)), whereas general two-point entries with \(i,k\ge 2\) require the full oscillator covariance evaluated below. Our main contributions are the transverse geometric reduction to Plancherel top covariance, the exact all-order single-oscillator evaluation of \(C=LL^{\mathsf t}\), and the closed-form finite-sum inverse of \(T\).

## 2. The anti-diagonal derivative

Let \(a,b\) be *tangent* weights on the affine plane, and let \(s=a+b\). For a partition \(\lambda\) write \(A,\ell,h=A+\ell+1\) for the arm, leg, and hook of a box. Use the tangent roots
\[
 X=(A+1)a-\ell b,\qquad Y=(\ell+1)b-Aa.                                  \tag{2}
\]
Interchanging axes transposes the indexing partitions. Both signs may be reversed together if cotangent coordinate parameters are used. Let \(P_i(\lambda)=\sum_{\square}(X^{d_i}+Y^{d_i})/d_i!\) and \(e_\lambda=\prod_{\square}XY\). Introduce two *separate* variables \(v,w\), even when \(i=k\), and form the coefficient
\[
 V_{ik}(a,b)=[q^N]\partial_v\partial_w\big|_0
 \log\sum_{\lambda}\frac{q^{|\lambda|}}{e_\lambda}
                   \exp(vP_i(\lambda)+wP_k(\lambda)).                       \tag{3}
\]
The logarithm is essential. The disconnected product in an affine patch generally does not vanish.

By [1, Cor. 3.1], applied to the multiplicative tangent factor
\(\exp(v\xi^{d_i}/d_i!+w\xi^{d_k}/d_k!)\), \(ab\,V_{ik}\) is a symmetric polynomial, homogeneous of degree two: the two insertions have total degree \(2N\) and the Euler denominators degree \(2N\). This counting applies to every term of the logarithm as well. Thus \(ab\,V_{ik}=C s^2+Dab\) for constants \(C,D\). At \(a=-b=1\), all denominators are nonzero, \(X=-Y=h\), and both odd insertions vanish for every partition, so \(D=0\).

The universal degree-two polynomial integrates on \(S\) to \(C K^2\). In **ordinary (non-equivariant)** cohomology on any smooth projective surface \(S\), the uninserted series is \(1\) and every single odd insertion \(\int_{S^{[n]}}\mathrm{ch}_{d}(TS^{[n]})\) vanishes for parity/degree reasons, so the ordinary global connected two-point derivative is identically \(A_{ik}(S)q^N\). On a smooth projective toric surface in **equivariant** cohomology, single odd insertions and non-target \(q\)-powers need *not* vanish individually (for example on \(\mathbb P^2\) with homogeneous weights \((0,1,3)\), the tangent weight pairs are \((1,3),(-1,2),(-3,-2)\), giving \(\int^T\mathrm{ch}_5(T\mathbb P^2)=61/90-31/240-55/144=1/6\ne0\), and for \(i=k=2\) the equivariant connected \(q^1\)-coefficient is \(\int^T\mathrm{ch}_3(T\mathbb P^2)^2=49/4\) even though \(N=3\)). Instead, we extract strictly the target coefficient \([q^N]\) of the equivariant connected series: in the disconnected product at \(n+m=N\), the two proper pushforwards to a point have equivariant degrees \(d_i-2n\) and \(d_k-2m\), which are opposite odd integers; hence one is strictly negative and vanishes under proper pushforward. Therefore the equivariant \([q^N]\) coefficient of the logarithm has total equivariant degree zero, coincides with the ordinary integral \(A_{ik}(S)\), and equals the vertex sum \(\sum_p Cs_p^2/(a_pb_p)=C K^2\) by localization. Universality gives the same Chern polynomial on all surfaces, with no \(c_2\)-term. Alternatively [1, Theorems 1.2 and 1.4] already show that only \(K^2\) occurs, so after the local polynomial is determined it suffices to evaluate on \(\mathbb P^2\), where \(K^2=9\).

**An independent localization argument for the universal reduction.** The following proof avoids using equivariant universality. For each \(n\), compose the projective Hilbert--Chow morphism with the map taking an unordered configuration of pairs to the two unordered lists of its coordinates:
\[
 (\mathbb C^2)^{[n]}\longrightarrow \operatorname{Sym}^n(\mathbb C^2)
 \longrightarrow \operatorname{Sym}^n(\mathbb C)\times\operatorname{Sym}^n(\mathbb C).
\]
The second map is finite: in ordered coordinates it is the quotient map associated with the inclusion of the diagonal symmetric group in \(\mathfrak S_n\times\mathfrak S_n\). The coordinate ring of the larger affine space of ordered tuples is finite over the invariants of the product group, and the intermediate invariant algebra is a submodule of that finite module over a Noetherian ring. The final target is a representation with weights \(a,2a,\ldots,na,b,2b,\ldots,nb\) by the elementary symmetric coordinates. Push an equivariant characteristic class along the proper composite *before* localizing; the equivariant (Borel--Moore) pushforward, identified by Poincaré duality on the smooth vector-space target, has polynomial coefficient in \(a,b\). Integrating over the target then divides by its Euler class \((n!)^2(ab)^n\). By functorial localization this gives the same answer as summing (2) over partitions. In particular each unconnected coefficient has poles only on the coordinate axes. Finite products and sums used in \([q^N]\log\) preserve this property.

By total degree and symmetry \(V_{ik}(a,b)=f(a/b)\), where \(f(x)=f(1/x)\) is a finite Laurent polynomial. For either compact toric surface below, factor the full series over its vertices *before* taking the logarithm, using the total tangent Chern character as the sum of the local ones, and extract strictly the \([q^N]\) coefficient. As shown above, every disconnected term at \(n+m=N\) vanishes by negative proper pushforward degree, and the target coefficient \([q^N]\partial_v\partial_w\log\) has total equivariant degree zero after integration; hence it lies in \(\mathbb Q\) (not merely \(\mathbb Q(a,b)\)) and equals the ordinary integral \(A_{ik}(S)\). For \(\mathbb P^1\times\mathbb P^1\) the four pairs \((\pm a,\pm b)\) imply that \(2f(x)+2f(-x)\) is constant. Hence all nonconstant even modes vanish. For \(\mathbb P^2\) with homogeneous-coordinate weights \(0,a,b\),
\[
 f(x)+f\!\left(\frac{-x}{1-x}\right)+f(1-x)=\mathrm{constant}.
\]
If the largest positive Laurent exponent were an odd \(r\ge3\), let \(c_r\ne0\) be its coefficient, also the coefficient at \(-r\). At \(x=0\) the contribution of these two extreme modes to the pole of order \(r-1\) is \(r c_r\), since \(x^{-r}(1-(1-x)^r)=r x^{-(r-1)}+\cdots\). The third vertex is regular and every remaining nonzero exponent has absolute value at most \(r-2\). This is impossible, so \(f=c_0+c_1(x+x^{-1})\). Since (2) gives \(f(-1)=0\), one obtains \(c_0=2c_1\) and \(V_{ik}=c_1(a+b)^2/(ab)\), as claimed. Ordinary universality [2, Thm. 4.2] makes the global coefficient a linear combination of \(K^2\) and \(\int c_2\). Its values on these two test surfaces, with Chern-number vectors \((8,4)\) and \((9,3)\), determine it uniquely. The vertex formula gives \(c_1K^2\) on both. This proves the global reduction using [2] alone together with the fixed-point calculation.

We determine \(C\) by setting \(a=1,\ b=-1+s\). Now \(X=h-\ell s,\ Y=-h+(\ell+1)s\). For all \(i\),
\[
 P_i=s H_i+O(s^2),\qquad
 H_i(\lambda)=\sum_{\square\in\lambda}\frac{h(\square)^{d_i-1}}{(d_i-1)!}.
\]
At \(s=0\), \(e_\lambda=(-1)^{|\lambda|}\prod h^2\). Because both insertions already contain \(s\), the coefficient of \(s^2\) in their normalized covariance uses only these zeroth-order weights and normalization, even in the product of the two means. Set \(\theta=-q\) and define
\[
 {\bf E}_\theta f=e^{-\theta}\sum_{\lambda}
                \theta^{|\lambda|}\frac{f(\lambda)}{\prod_{\square}h(\square)^2}.
\]
This is normalized: the hook-length and regular-representation dimension formulas give \(\sum_{\lambda\vdash n}(\prod h)^{-2}=1/n!\). Comparing the \(s^2\) coefficient in (3) with \(Cs^2/(-1+s)\) yields
\[
 C=(-1)^{N+1}[\theta^N]\operatorname{Cov}_\theta(H_i,H_k).                  \tag{4}
\]
The extra minus sign in this step is the value of \(ab\), not a parity convention for hooks.

## 3. Extracting one exact covariance coefficient

For an integer \(r\ge0\) put
\[
 {\cal I}_r(u)=I_r(2u)=\sum_{b\ge0}\frac{u^{2b+r}}{b!(b+r)!},
 \quad {\cal I}_{-r}={\cal I}_{r},\quad \sigma(z)=e^{z/2}-e^{-z/2}.
\]
Let \(H(z)=\sum_{\square}\cosh(hz)\), so \([z^{d_i-1}]H(z)=H_i\).

**Lemma 2 (hook character; Chen--Möller--Zagier [11, Thm. 13.5, eqs. (149) and (151)]).** Let \(X_\lambda=\{\lambda_j-j+1/2:j\ge1\}\) and let \(E_\lambda(z)=\sum_{x\in X_\lambda} e^{xz}\), interpreted by rational continuation in \(e^{z/2}\). Then
\[
 H(z)=-\tfrac12\big(E_\lambda(z)E_\lambda(-z)+\sigma(z)^{-2}\big).          \tag{5}
\]
*Short Maya-diagram proof.* The holes in the half-integer lattice are \(y_j=j-\lambda'_j-1/2\), \(j\ge1\). A box \((i,j)\) corresponds precisely to an occupied-hole pair \(x_i>y_j\) of difference \(h_{ij}\). At positive integral distance \(h\), the number of pairs in the opposite order exceeds the hook count by \(h\): the difference is \(\sum_x(1_{X_\lambda}(x)-1_{X_\lambda}(x+h))=h\), by the two constant tails. Thus the Laurent series for occupied-minus-hole differences, less its empty-partition value, is \(\sum_\square(e^{hz}+e^{-hz})\). More explicitly, the full generating function is \((\sum_x e^{xz})(\sum_{y\notin X_\lambda}e^{-yz})=-E_\lambda(z)E_\lambda(-z)\); the second equality follows by summing the two geometric tails as rational functions, or by starting from the empty partition and moving finitely many particles. The empty value is \(\sigma(z)^{-2}\). This proves (5). \(\square\)

In the charge-zero wedge write \(|0\rangle\) for the vacuum, \(|\lambda\rangle\) for its orthonormal partition basis, and \(E_{ij}\) for normally ordered matrix units on half-integers. Take
\[
 {\cal E}_m(z)=\sum_x e^{z(x-m/2)}E_{x-m,x}+\frac{\delta_{m0}}{\sigma(z)},
 \qquad \alpha_m={\cal E}_m(0)\quad(m\ne0).
\]
The operator \({\cal E}_0(z)\) acts by \(E_\lambda(z)\) on \(|\lambda\rangle\), including the regularized vacuum value. With these conventions [6, Sec. 2],
\[
 [\alpha_l,{\cal E}_m(z)]=\sigma(lz){\cal E}_{l+m}(z)\quad(l\ne0),\qquad
 [\alpha_l,\alpha_m]=l\delta_{l,-m}.                                      \tag{6}
\]
For the first identity, in the ordinary matrix-unit commutator the two shifted midpoint weights differ by the factor \(e^{lz/2}-e^{-lz/2}\). When \(l+m=0\), the normal-ordering correction for \(l>0\) is the sum of \(l\) exponentials with exponents centered at zero, namely \(\sigma(lz)/\sigma(z)\); antisymmetry gives the corresponding negative shift. Thus the scalar term in \({\cal E}_0\) is necessary. Positive \(\alpha_l\) annihilate the vacuum, and negative ones annihilate the dual vacuum. In charge zero the normal-ordered part of \({\cal E}_0(z)\) has zero constant term.

For a diagonal operator \(D\), putting \(\theta=t^2\), the normalized expectation is
\[
 {\bf E}_{t^2}D=e^{-t^2}\langle0|e^{t\alpha_1}D e^{t\alpha_{-1}}|0\rangle.
\]
Indeed \(\alpha_{-1}\) adds one box with coefficient one, so the coefficient of \(|\lambda\rangle\) in \(e^{t\alpha_{-1}}|0\rangle\) is \(t^{|\lambda|}/\prod h\), by counting standard tableaux. Write \(\langle\cdot\rangle_0\) for vacuum expectation, and define the multiplicative change of operators
\(\Gamma=\mathrm{Ad}(e^{-t\alpha_{-1}})\mathrm{Ad}(e^{t\alpha_1})\).
Commuting the two exponentials across one another contributes \(e^{t^2}\), so \({\bf E}_{t^2}D=\langle\Gamma D\rangle_0\). The same statement applies to products. From (6), the two adjoints shift the index up and down, respectively, both with scalar \(t\sigma(z)\). Hence
\[
 \Gamma{\cal E}_0(z)=\sum_{m\in\mathbb Z}{\cal I}_{|m|}(t\sigma(z))\,{\cal E}_m(z).       \tag{7}
\]
Indeed collecting shift \(m\) in the two exponential series gives exactly the displayed Bessel series. Formula (7) is a formal identity, not a scaling hypothesis.

**Lemma 3 (top covariance).** For \(N=i+k-1\), \(\operatorname{Cov}_\theta(H_i,H_k)\) is a polynomial in \(\theta\) of degree at most \(N\), and
\[
 [\theta^N]\operatorname{Cov}_\theta(H_i,H_k)=
 \sum_{\substack{r>0\\ r\ {\rm odd}}}
 r\,[u^{d_i}]{\cal I}_0(u){\cal I}_r(u)\,[v^{d_k}]{\cal I}_0(v){\cal I}_r(v).          \tag{8}
\]

*Proof.* Substitute \(z=u/t\) in (7) and read the two highest powers of \(t\) coefficientwise in \(u\):
\[
 \Gamma{\cal E}_0(u/t)=t\,a(u)\mathbf1+X(u)+O(t^{-1}),\quad
 a(u)=\frac{{\cal I}_0(u)}u,\qquad
 X(u)=\sum_{m\ne0}{\cal I}_{|m|}(u)\alpha_m.                                  \tag{9}
\]
Here \(t\sigma(u/t)=u+O(t^{-2})\), \(1/\sigma(u/t)=t/u+O(t^{-1})\), and \({\cal E}_m(u/t)=\alpha_m+O(t^{-1})\) for \(m\ne0\). The big-O notation denotes only a bound on the exponent of \(t\), not a statement about analytic convergence. For clarity, before scaling the coefficient of every fixed \(z\)-degree on the right of (7) is a polynomial in \(t\): a pair of shift orders \(a',b'\) creates a factor \(\sigma(z)^{a'+b'}\), and the only pole of a current is a simple pole at mode zero. There are only finitely many shift orders at that degree. The same argument applies to products by allowing each other current its one possible pole. On each finite energy vector the coefficients of the normally ordered currents act by finite sums; on fixed energy mode zero has only finitely many altered occupations. Thus all the vacuum matrix elements, products, and changes of variables above are legitimate coefficientwise; in particular the unscaled covariance coefficients are polynomials. These observations also justify the use of the order bound after multiplication of (9) at independent variables.

Since \(a\) is odd, applying (9) at \(u\) and \(-u\) in (5) leaves, after subtracting vacuum expectation, exactly the following term of order \(t\):
\[
 \Gamma H(u/t)-\langle\Gamma H(u/t)\rangle_0
 =\frac{t\,a(u)}2\{X(u)-X(-u)\}+O(1)
 =t\,a(u)\sum_{m\ {\rm odd}}{\cal I}_{|m|}(u)\alpha_m+O(1).                    \tag{10}
\]
All terms of order \(t^2\) at this stage are scalar and cancel. In particular it would be incorrect to replace either factor in the hook character by its mean before forming the centered product. Vacuum contraction gives \(\langle\alpha_m\alpha_n\rangle_0=m\delta_{m,-n}\) for \(m>0\), and zero for \(m<0\). Thus the coefficient of \(t^2\) in the covariance of \(H(u/t),H(v/t)\) is
\[
 a(u)a(v)\sum_{\substack{r>0\\r\ {\rm odd}}}r\,{\cal I}_r(u){\cal I}_r(v).
\]
No higher power survives. Extracting \(u^{d_i-1}v^{d_k-1}\) on the left gives \(t^{-(d_i+d_k-2)}\operatorname{Cov}_{t^2}(H_i,H_k)\); consequently the coefficient just calculated corresponds to \(t^{d_i+d_k}=t^{2N}\) in the unscaled polynomial. The division by \(uv\) in \(a(u)a(v)\) raises each extraction index by one. This proves (8). \(\square\)

For \(r=d_j\le d_i\), put \(h=i-j\). Convolution and Vandermonde's identity give
\[
 [u^{d_i}] {\cal I}_0(u){\cal I}_{r}(u)
 =\sum_{a=0}^h\frac{1}{a!^2(h-a)!(h+r-a)!}
 =\frac{\binom{2h+r}{h}}{h!(h+r)!}
 =b_{ij}.                                                                    \tag{11}
\]
For \(j>i\) the coefficient vanishes. Equations (4), (8), and (11), with \(N+1=i+k\), prove (1) for all orders. (As noted in Section 1, the special case \(i=1\) or \(k=1\) also follows from Panova [9, Thm. 1] via \(H_1=|\lambda|\).) Each diagonal entry of \(L\) is \(\sqrt{d_i}/d_i!>0\), so every leading section of \(C\), and of \(B=C/2\), is strictly positive definite. In particular
\[
 \det C_{[m]}=\prod_{i=1}^m\frac{2i-1}{((2i-1)!)^2},
 \qquad \det (C_{[m]}/2)=2^{-m}\det C_{[m]}.                                 \tag{12}
\]
These are statements about the universal coefficient matrix, not the signature of \(K^2 C\) when the surface has \(K^2\le0\).

## 4. Inversion of the squared-binomial matrix

Let \(a_0=1\) and define \(a_r\) by
\[
 \sum_{r\ge0}a_r x^r=\left(\sum_{k\ge0}\frac{(-x)^k}{(k!)^2}\right)^{-1}
                     =J_0(2\sqrt x)^{-1}.
\]
Only the indicated rational power series is needed; the square root is notation. The rescaled integers \(A_r=(r!)^2 a_r\) are the classical reciprocal Bessel numbers studied by Carlitz [12]; Theorem 4 embeds them into a single finite sum for the full inverse matrix \(T^{-1}\).

**Theorem 4.** For \(i\ge j\), let \(d=i-j\). The locally finite unitriangular inverse \(M=T^{-1}\) is given by
\[
 M_{ij}=(-1)^d\frac{2i-1}{(2j-1)!}\sum_{r=0}^d
                 a_r\,\frac{(i+j+r-2)!}{(d-r)!}.                              \tag{13}
\]
Here every coefficient may, if desired, be computed without recurrence:
\[
 a_r=\sum_{\substack{m_1,\ldots,m_r\ge0\\ \sum k m_k=r}}
       (-1)^{r+\sum m_k}\,
       \frac{(\sum m_k)!}{\prod_{k=1}^r m_k!(k!)^{2m_k}}.                     \tag{14}
\]
The empty term gives \(a_0=1\). In particular \((-1)^{i-j}M_{ij}\) is a strictly positive integer.

*Proof.* In the divided monomial basis \(e_j(u)=u^{d_j}/d_j!\), identity (11) says \(g_j(u)={\cal I}_0(u){\cal I}_{d_j}(u)=\sum_i T_{ij}e_i(u)\). Thus \(e_j=\sum_i M_{ij}g_i\); this fixes the orientation of the inverse. The classical Neumann expansion [10, Eq. 10.44.4] reads, for \(\nu\ge1\),
\[
 u^\nu=\sum_{k\ge0}(-1)^k
          \frac{(\nu+2k)(\nu+k-1)!}{k!}{\cal I}_{\nu+2k}(u).                  \tag{15}
\]
For a direct proof, the coefficient at \(u^\nu\) is 1. At \(u^{\nu+2m}\), \(m>0\), it is
\(\sum_{k=0}^m(-1)^k(\nu+2k)(\nu+k-1)!/[k!(m-k)!(\nu+m+k)!]\).
Use the elementary beta integral for the factorial ratio. Summing the binomial polynomial reduces the result to
\((m!)^{-2}\int_0^1 (d/ds)(s^\nu(1-s)^{2m})\,ds=0\).
Expand \(e_j/{\cal I}_0(u)=\sum_{r\ge0}(-1)^ra_ru^{d_j+2r}/d_j!\) with (15). Taking the coefficient of the basis element \({\cal I}_{d_i}(u)\) gives (13). Expanding the reciprocal as a geometric series and grouping terms by multiplicity proves (14).

For positivity let \(f=\sum(-x)^k/(k!)^2\), \(D=x\,d/dx\), \(p=-Df/f\). Since \(D^2 f=-xf\), one has \(Dp=x+p^2\) with \(p(0)=0\). Its first coefficient equals 1 and all later coefficients are strictly positive by induction (the term of degree two already contains \(p_1^2\)). Then \(D(f^{-1})=p f^{-1}\) gives \(a_r>0\) for each \(r\). Every summand in (13) has the asserted common sign. Finally \(T\) is unitriangular over the integers, so its inverse on each finite leading section is integral. This proves strict alternating integrality, already stated by Wang and Zhou [1, Prop. 5.2], by another route. \(\square\)

There is a small index correction in [1, Cor. 5.2, p. 37] (v1 line 1425 / v2 line 1440). With the Carlitz reciprocal Bessel numbers \(A_r=(r!)^2a_r\) [12], multiplying the reciprocal relation by \((r!)^2\) gives
\(A_r=-\sum_{k=1}^r(-1)^k\binom rk^2 A_{r-k}\), so \(A_r\) is an integer. For \(d=i-j\) write \(K_{ij}=\sum_{r=0}^d a_r(i+j+r-2)!/(d-r)!\). Each summand is integral: after replacing \(a_r=A_r/(r!)^2\), the factorial ratio is \((2j-2)!\) times a multinomial with parts \(d-r,r,r,2j-2\). Thus \(K_{ij}\) is a positive integer. In fact
\[
 (L^{-1})_{ij}=\sqrt{2i-1}\,K_{ij}\quad (i\ge j);
\]
the square root uses the **row**, not the column. For example \((L^{-1})_{21}=3\sqrt3\), not an integer multiple of \(\sqrt1\). The integrality conclusion for the finite Gram inverse is unchanged, since \((C_{[m]}^{-1})_{jk}=\sum_{i=\max(j,k)}^m (2i-1)K_{ij}K_{ik}\).

Writing \(D_{ii}=(-1)^i/d_i!\), \(E_{ii}=(-1)^i\sqrt{d_i}\) gives \(L=DTE\), so \(L^{-1}=E^{-1}MD^{-1}\). For each finite section \(C^{-1}=L^{-\mathsf t}L^{-1}\), and \((C/2)^{-1}=2C^{-1}\). The inverse of a finite Gram section is intended here: unrestricted multiplication of infinite upper and lower triangular matrices need not converge.

## 5. Numerical cross-checks and textual notes

The proof needs no numerical premise. As an independent check one may use diagonal tangent weights \(w_j-w_p\), \(j\ne p\), at the three coordinate vertices \(p\) of \(\mathbb P^2\). For every triple of partitions of total size \(N\), concatenate all roots (2), calling the resulting multiset \(R\). Its contribution to \(A_{ik}\) is
\[
 \frac{\big(\sum_{r\in R} r^{d_i}\big)\big(\sum_{r\in R}r^{d_k}\big)}
      {d_i!\,d_k!\prod_{r\in R}r}.
\]
There is no logarithm at this compact stage. For \(1\le N\le12\), the companion program sums 18,239 triples with \(w=(0,1,37)\), checking all 42 unordered pairs against \(9C_{ik}\). For \(N\le9\) it repeats the sum with \(w=(3,14,419)\), and independently sums the normalized affine hook covariance to degrees \(N\) and \(N+1\). The normalized local derivative (3) is also checked directly through \(N=6\) at \((a,b)=(1,19),(7,-23),(1,-1)\). For example \(A_{12}=-27/2,\ A_{22}=21\); \(B_{22}=7/6\) in the half convention. As a further check on (13), the second and third rows of \(M\) start with \((-9,1)\) and \((125,-25,1)\), respectively.

Note that both versions of [1] contain two statements numbered Corollary 5.1 (one on p. 34 in the single variable \(x_1\), and the five-variable display on p. 36). Two mixed terms are absent in the five-variable display of [1, Cor. 5.1, p. 36]: in \(F_{q,1}/K^2\) the coefficients of \(x_1x_9q^5\) and \(x_3x_9q^6\) are \(7/160\) and \(-217/2880\), respectively. These are mixed coefficients and must not be halved. Both can already be seen in compact localization through \(N=6\). The other displayed entries agree after accounting for the mixed/diagonal convention.

For version specificity, in the v1 source file the definitions of \(A\), the ordered quadratic exponent and the second normalization are at lines 1362, 1364--1365 and 1370; the five-variable display of Corollary 5.1 (p. 36) is at lines 1379--1382, Conjecture 2 is at 1387--1393, the completed square at 1395--1399, the inverse discussion at 1401--1420, and the column-square-root statement of Corollary 5.2 (p. 37) at line 1425 (printed pp. 35--37). In v2 the corresponding material lies fifteen lines later, including Conjecture 2 at lines 1402--1408 and Corollary 5.2 at line 1440. The factor-of-two issue, the two omitted mixed terms, and the Corollary 5.2 row/column root swap occur in both versions.

## References

1. Z.-L. Wang and J. Zhou, *Hilbert schemes, Chern characters of tangent bundles, and quasimodular forms*, [arXiv:2612.16413v1](https://arxiv.org/abs/2612.16413v1); [v2](https://arxiv.org/abs/2612.16413v2). In particular Theorems 1.2--1.4 and 3.3, Corollaries 3.1, 5.1 (five-variable display, p. 36) and 5.2 (p. 37), and Conjecture 2.
2. G. Ellingsrud, L. Göttsche and M. Lehn, *On the cobordism class of the Hilbert scheme of a surface*, J. Algebraic Geom. **10** (2001), 81--100. [Preprint](https://arxiv.org/abs/math/9904095).
3. M. Lehn, *Chern classes of tautological sheaves on Hilbert schemes of points on surfaces*, Invent. Math. **136** (1999), 157--207. [Preprint](https://arxiv.org/abs/math/9803091).
4. W.-P. Li, Z. Qin and W. Wang, *Vertex algebras and the cohomology ring structure of Hilbert schemes of points on surfaces*, Math. Ann. **324** (2002), 105--133. [Preprint](https://arxiv.org/abs/math/0009132). See also their [work on ideals](https://arxiv.org/abs/math/0208070).
5. S. Boissière, *Chern classes of the tangent bundle on the Hilbert scheme of points on the affine plane*, J. Algebraic Geom. **14** (2005), 761--787. [Preprint](https://arxiv.org/abs/math/0410458).
6. A. Okounkov and R. Pandharipande, *Gromov--Witten theory, Hurwitz theory, and completed cycles*, Ann. of Math. **163** (2006), 517--560. [Article](https://doi.org/10.4007/annals.2006.163.517).
7. A. Okounkov, *Infinite wedge and random partitions*, Selecta Math. **7** (2001), 57--81. [Preprint](https://arxiv.org/abs/math/9907127).
8. A. Borodin, A. Okounkov and G. Olshanski, *Asymptotics of Plancherel measures for symmetric groups*, J. Amer. Math. Soc. **13** (2000), 481--515. [Preprint](https://arxiv.org/abs/math/9905032).
9. G. Panova, *Polynomiality of some hook-length statistics*, Ramanujan J. **27** (2012), 349--356. [Preprint](https://arxiv.org/abs/0811.3463).
10. NIST Digital Library of Mathematical Functions, [Eq. 10.44.4: Neumann-type expansion](https://dlmf.nist.gov/10.44.E4).
11. D. Chen, M. Möller and D. Zagier, *Quasimodularity and large genus limits of Siegel--Veech constants*, J. Amer. Math. Soc. **31** (2018), 1059--1163, Theorem 13.5, eqs. (149) and (151), p. 72. [Preprint](https://arxiv.org/abs/1606.04065).
12. L. Carlitz, *The coefficients of the reciprocal of $J_0(x)$*, Arch. Math. **6** (1955), 121--127. [Article](https://doi.org/10.1007/BF01900214).

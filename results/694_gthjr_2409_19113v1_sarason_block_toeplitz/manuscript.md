# Polynomial Toeplitz data and closed shift-covariant realizations on Hardy spaces

## Abstract

For finite matrix Toeplitz data on a vector Hardy space, with first column in that space, the polynomial operator has a closed extension if and only if its formal coanalytic part, reflected and adjointed, is an entrywise Smirnov function. Whenever this condition holds, the graph closure already satisfies all four Sarason axioms, including backward division at zero. We give a geometric invariant-subspace parameterization of all such extensions, a dual-test maximal construction, and two different realizations of the same polynomial data for every exponent and multiplicity. A bounded analytic part, in contrast, forces uniqueness whenever a realization exists. A maximal row interpretation need not be greatest among all axiomatic realizations.

## 1. Problem and notation

Remark 2.2 of Groenewald, ter Horst, Jaftha and Ran [1, pp. 5–6; arXiv:2409.19113v1, p. 5] asks whether a prescribed block Toeplitz matrix acting on vector polynomials defines an unbounded Toeplitz operator in the Sarason sense and whether such an operator is unique. Having the same boundary symbol in a different definition of unbounded operators does not in itself give the same polynomial action. We fix the polynomial action throughout.

Let \(X=H^p(\mathbb D;\mathbb C^m)\), \(Y=H^q(\mathbb D;\mathbb C^m)\), \(1<p<\infty\), \(q=p/(p-1)\), \(1\le m<\infty\). We identify the dual via \(\langle f,g\rangle=\int_{\mathbb T}g^* f\,dm\), with normalized Lebesgue measure. This identification uses the bounded Riesz projection; an isometric identification is unnecessary. Write \(S f=zf,\ Bf=(f-f(0))/z,\ Eu=u\) for the constant embedding. Then \(S^*=B,\ B^*=S\) under this pairing. The input data are \(m\times m\) complex matrices \(a_j\), \(j\in\mathbb Z\), with \(A(z)=\sum_{j\ge0}a_jz^j\) columnwise in \(X\). Let \(P\) be the vector polynomials and set
\[
 T_0(z^j u)=S^jAu+\sum_{\ell=0}^{j-1} z^\ell a_{\ell-j}u
 \quad(j\ge0),\qquad F(z)=\sum_{n\ge1}a_{-n}^*z^n
\]
with \(F\) initially just formal. A realization is a closed, densely defined extension \(T\) with \(S D(T)\subset D(T)\), \(BTS=T\), and \(Bf\in D(T)\) whenever \(f\in D(T), f(0)=0\). The operator equality includes equality of domains. Since constants belong to the domain, the last axiom is equivalent to full \(B\)-invariance. For the domain of \(BTS\), (iv) also gives \(Sf\in D(T)\Rightarrow f\in D(T)\).

In brief, the results below settle the existence and uniqueness questions for fixed polynomial data as follows: membership of the first column in \(H^p(\mathbb D;\mathbb C^m)\) alone does not guarantee existence; membership of the reflected adjoint negative tail \(F\) entrywise in the Smirnov class \(N^+\) is both necessary and sufficient, and then the closure \(\overline{T_0}\) is automatically the least realization; uniqueness fails in general for every \(1<p<\infty\) and \(m\ge1\), whereas a bounded first column \(A\in H^\infty\) (in particular any rational first column in \(H^p\)) forces uniqueness whenever the data are closable. We do not provide a finite computable test deciding whether nonzero admissible subspaces exist for arbitrary mixed data, nor do we reconstruct a unique boundary symbol from the polynomial matrix.

We use the usual scalar Hardy facts: \(H^s\subset N^+\) for \(s>0\), the inner–outer factorization, closure of the algebra \(N^+\) under sums and products, and the characterization of \(N^+\) as quotients of bounded analytic functions with outer denominator. Powers below use their analytic branches equal to one at zero.

## 2. Existence and the least realization

**Theorem 1.** The following are equivalent:

1. The data have a realization.
2. The polynomial operator is closable (equivalently, has any closed extension).
3. The coefficient test space \(D\) below is norm-dense in \(Y\).
4. The formal series \(F\) is the Taylor series of a matrix with entries in \(N^+\).

When they hold, \(T_{\min}=\overline{T_0}\) is the least realization.

**Proof.** For \(g\in Y\) define \(b_j\in\mathbb C^m\) by \(b_j^*u=\langle T_0(z^ju),g\rangle\) and put \(D=\{g:(b_j)_{j\ge0}\text{ are Taylor coefficients of some }k\in Y\}\). Testing monomials and then finite linear combinations gives exactly \(D=D(T_0^*)\), \(T_0^*g=k\). Reflexivity and the annihilator description of the closed graph give (2) iff (3): the vertical fiber of the graph closure is the annihilator of \(D\). At the level of formal coefficients,
\[
 k=C(A^*g)+Fg,\qquad C(h)(z)=\int_{\mathbb T}\frac{h(\zeta)}{1-z\bar\zeta}\,dm(\zeta).
\]
Indeed the coefficient at \(j\) is \(\int \bar\zeta^j A^*g\,dm+\sum_{\ell<j}a_{\ell-j}^*g_\ell\). The integral exists since \(A^*g\in L^1\). Each scalar component of \(C(h)\) belongs to \(H^s\) for \(0<s<1\): split real and imaginary parts into positive measures and use the kernel \((1+z\bar\zeta)/(1-z\bar\zeta)\), up to an affine change. For a nonzero positive measure the resulting \(U\) has positive real part; \(\cos(\pi s/2)|U|^s\le\Re(U^s)\) and the circular mean of the right side is \(\Re(U(0)^s)\).

Suppose \(D\) is dense. Choose a matrix \(G\) of columns from \(D\) close to the constant identity in \(H^q\) so that \(G(0)\) is invertible. Then \(FG\) is a matrix of \(N^+\) functions by the formula above, in the sense that its formal coefficients have such representatives. Inverting \(G\) initially at zero gives meromorphic bounded-type entries for \(F\) on the disk. For *every* matrix \(L\) with columns in \(D\), \(F\det L=(FL)\operatorname{adj}L\) has entries in \(N^+\), by the identity of germs. For an entry \(c/d\) of \(F\) expressed with bounded analytic numerator and denominator having relatively prime inner factors, the inner factor \(I\) of \(d\) therefore divides the inner factor of every nonzero \(\det L\): clear an outer denominator and use uniqueness of inner factors. Zero entries cause no restriction. Choose such \(L_n\to I_m\) columnwise in \(H^q\). Multilinearity and Hölder give \(\det L_n\to1\) in \(H^{q/m}\), also when the latter has only a quasi-norm. The space \(I H^{q/m}\) is closed, since multiplication by an inner function is isometric on boundary values and \(H^{q/m}\) is complete. Thus \(1\in I H^{q/m}\); inner–outer factorization forces \(I\) constant. This proves (4), including removal of potential poles inside the disk.

Conversely, take a nonzero scalar bounded outer common denominator for the finitely many entries of \(F\), and multiply it by an outer function of boundary modulus \((1+\|A\|)^{-1}\). The logarithm is integrable since \(A\in L^p\). The product \(d\) is bounded outer, \(Fd\in H^\infty\) and \(A^*d\in L^\infty\). Hence \(dP\subset D\) by the coefficient formula and boundedness of the Riesz projection on \(L^q\). Since \(d\) is outer, \(dP\) is dense in \(Y\). This proves (3).

It remains to check both shifts on the graph closure. On \(P\) we have
\[
 T_0S f=S T_0 f+E c(f),\qquad
 T_0B f=B(T_0f-A f(0)).
\]
For the first identity \(c(f)=(T_0Sf)(0)\); the second follows by writing \(f=SBf+Ef(0)\). The second immediately passes to graph limits. For the first, use \(g_1,\ldots,g_m\in D\) whose values at zero form a basis and write \(k_i=T_0^*g_i\). Then
\[
 g_i(0)^*c(f)=\langle Sf,k_i\rangle-\langle S T_0 f,g_i\rangle .
\]
Invert the fixed value matrix to bound \(c(f)\) by the polynomial graph norm. Thus \(f_n\to f,\ T_0 f_n\to h\) imply \(T_0 S f_n\) converges and its limit has backward shift \(h\). This yields (ii), (iii); the backward identity yields (iv) and the converse domain inclusion for (iii). Closedness, density and minimality are immediate. Finally (1) implies (2). \(\square\)

**Two obstructions.** In the scalar case take \(A=0,\ a_{-n}=2^n\). For \(x_n=2^{-n}z^n\), \(T_0x_n=\sum_{j=0}^{n-1}(z/2)^j\) tends uniformly on the circle to \((1-z/2)^{-1}\), whereas \(x_n\to0\). In fact \(D=\{g:g(1/2)=0\}\): the formal adjoint is multiplication by \(2z/(1-2z)\), whose sole interior pole must be canceled; division by \(z-1/2\) is bounded on that vanishing subspace (factor out its Blaschke factor). Even an exponential negative tail suffices. For \(a_{-n}=2^{n^2}\), the rescaled monomial \(2^{-n^2}z^n\) has output tending uniformly to one, since the nonconstant tail is bounded by \(n2^{1-2n}\). Multiplication of the scalar data by \(I_m\) works at every multiplicity.

## 3. Extension parameters and dual maximality

Let \(V=X\oplus X\), \(G_0=\overline{\{(f,T_0 f):f\in P\}}\), \(\pi:V\to Z=V/G_0\), and \(J=\pi(\{0\}\oplus X)\) (not its closure). Define the bounded map
\[
 R(f,h)=(Bf,B(h-A f(0))).
\]
Under the equivalent conditions of Theorem 1, \(R G_0=G_0\): the backward identity gives inclusion, and \((Sf,T_{\min}Sf)\) is a preimage of every graph pair. Write \(r\) for the induced map on \(Z\).

**Theorem 2 (geometric quotient criterion).** All realizations, ordered by graph inclusion, correspond bijectively to the closed linear subspaces \(W\subset Z\) satisfying
\[
                 W\cap J=0,\qquad rW=W .
\]
The graph is \(\pi^{-1}W\). In particular uniqueness holds exactly when no nonzero such \(W\) exists. A greatest realization exists exactly when the closed linear span of all such \(W\)'s itself passes both tests, and then it is represented by that span. This is a geometric quotient criterion determined by the data rather than a finite constructive algorithm on the matrix entries.

**Proof.** Transversality is precisely single-valuedness because \(G_0\) has zero vertical fiber. Density follows from inclusion of \(P\). For any graph \(G\supset G_0\), \(rW=W\) is equivalent to \(RG=G\) by \(RG_0=G_0\). If \(RG=G\), backward invariance follows and, for \((f,h)\in G\), lift it under \(R\) to \((v,t)\in G\). Subtract \((Ev(0),Av(0))\). Its first coordinate becomes \(Sf\), its second has backward shift \(h\): this gives the two forward axioms. Conversely those axioms furnish preimages, and backward division applied to \(f-Ef(0)\), followed by the forward identity, proves \(RG\subset G\). The remaining statements follow from preservation of inclusion. \(\square\)

**Proposition 3 (maximality with specified dual tests).** Suppose \(d\) is scalar bounded outer and \(dP\subset D(T_0^*)\). Then
\[
 T_d=(T_0^*|_{dP})^*
\]
under reflexive duality is a realization and is largest among realizations for which \(dP\subset D(T^*)\). Such \(d\) exists for closable data by Theorem 1. When \(P\subset D(T_0^*)\), \(d=1\) gives the usual maximal row realization: its Taylor coefficients are determined weakly by the transposed polynomial columns. Its maximality concerns those row tests, not arbitrary axiomatic extensions.

**Proof.** A pair \((f,h)\) is in its graph precisely if \(\langle h,g\rangle=\langle f,k_g\rangle\) for all \(g\in dP\), \(k_g=T_0^*g\). The graph is closed and single-valued by density of these tests, and contains \(G_0\). Testing against polynomial inputs, the polynomial backward identity gives
\(k_{Sg}=Sk_g+E e_g,\quad e_g^*u=\langle Au,Sg\rangle\).
Consequently \(R\) preserves the graph: pairing its output coordinate with \(g\) gives \(\langle h-Af(0),Sg\rangle=\langle Bf,k_g\rangle\). For a forward lift \((Sf,Sh+Ec)\), tests \(Sg\) are already satisfied by the identity for \(k_{Sg}\). The \(m\) remaining tests \(d e_j\), for the standard constant basis \(e_j\), uniquely determine \(c\) because \(d(0)\ne0\). Thus \(R\) maps the graph onto itself. Theorem 2 applies. Maximality follows by reversing adjoint inclusion. \(\square\)

**A genuine greatest case.** If a nonzero outer polynomial \(d\) satisfies \(dF\in H^\infty\) and \(|d|\|A\|\in L^\infty\), the operator \(T_d\) is greatest among *all* realizations. In that case uniqueness is equivalent to the single core test \(dP\) graph-dense in \(D(T_0^*)\). Indeed for every realization \(T\), the full backward identity gives \(T^*(Sg)=S T^*g+E e_g\) on \(D(T^*)\), by pairing with \(Tf\). Thus \(d D(T^*)\subset D(T^*)\). On those vectors \(T^*(dg)=C(A^*d g)+dFg\), a bounded function of \(g\in Y\) in the \(Y\)-norm. Approximate arbitrary \(g\in Y\) in norm from the dense adjoint domain and use closedness. Hence \(dY\subset D(T^*)\); Proposition 3 now applies. The core assertion follows by taking adjoints in \(T_{\min}=T_d\).

**Proposition 4 (bounded first column function).** If \(A\in H^\infty\) entrywise and the data are closable, the realization is unique. This includes the rational-data case when the analytic column is rational and in \(H^p\): it has no uncanceled circle pole and hence is bounded.

*Attribution note.* In the scalar case \(m=1\), for every \(1\le s<\infty\), Hadwin, Liu and Nordgren [8, Theorem 4 and Corollaries 3–4] already proved that every closed densely defined operator on \(H^s\) whose graph is invariant under the forward shift is a full multiplication operator with a Smirnov multiplier. After subtracting bounded multiplication by \(A\) and passing to the dual space \(H^q\), both the scalar case of Proposition 4 and the pure coanalytic scalar necessity in Theorem 1 are corollaries of [8] for all \(1<p<\infty\). That theorem does not dispose of general mixed data with \(A\notin H^\infty\) (where the adjoint contains \(C(A^*g)\) and fails to commute with \(S\)), nor is it stated for matrix domains that couple distinct coordinates for \(m\ge2\); the short direct proof below handles arbitrary finite multiplicity \(m\ge1\) uniformly.

**Proof.** Subtract bounded multiplication by \(A\), which preserves the four axioms and leaves pure coanalytic data. For any resulting realization \(T\), the backward identity reads \(TB=BT\) on its whole domain. Therefore \(C=T^*\) has a shift-invariant domain and \(CS=SC\) there. It is a densely defined closed restriction of maximal multiplication by \(F\) on \(Y\), by the coefficient formula. Such a restriction must be the entire multiplier. Indeed its graph is invariant under multiplication by any scalar \(H^\infty\) function: first take polynomials, then their uniform approximation to radial dilates, then use dominated convergence on graph pairs. Choose bounded outer \(d\) with \(dF\) bounded. Approximate \(h\in Y\) in \(Y\) by \(g_n\in D(C)\). Closedness and \(C(dg_n)=(dF)g_n\) put \(dY\) in \(D(C)\). This is a multiplier graph core: take bounded outer \(d_n\) having modulus \(\max(|d|,1/n)\) and the phase of \(d\) at zero. Then \(v_n=d/d_n\) is contractive, \(v_n(0)\to1\) by logarithmic dominated convergence, and \(\|1-v_n\|_2^2\le2(1-\Re v_n(0))\). Thus \(v_n\to1\) in boundary measure and boundedly, so multiplication converges strongly on \(L^q\) (truncate the fixed factor). For every \(h,Fh\in Y\), \(v_n h\in dY\) converges in the multiplier graph norm to \(h\). Thus \(C=M_F\) and \(T=C^*\) is unique. \(\square\)

## 4. Genuine nonuniqueness in every exponent

In the Hilbert-space case \(p=2\), a real-valued \(L^2\) symbol whose minimal and maximal polynomial-matrix Toeplitz operators on scalar \(H^2\) are strictly distinct was already constructed by Hartman and Wintner [9] (see also the exposition in Gérard and Pushnitski [10, Appendix A]); both graphs satisfy the four Sarason shift relations by the polynomial and dual polynomial identities, and coordinate copies immediately extend that \(p=2\) separation to arbitrary \(m\ge1\). The following explicit one-point complex construction treats every conjugate exponent pair \((p,q)\) with \(1<p<\infty\) and every \(m\ge1\) simultaneously.

**Theorem 5.** For every \(p,m\) there are data for which \(T_{\min}\subsetneq T_1\), with both operators realizations, where \(T_1\) denotes the row realization in Proposition 3 for \(d=1\).

**Proof.** First take \(m=1\). Write \(\epsilon=\min(1/p,1/q)/4\), \(\alpha=1/p-\epsilon,\ \beta=1/q-\epsilon\). On the circle use
\[
 \phi=(1-z)^\alpha(1-\bar z)^{\beta-1},\qquad
 f=(1-z)^{-\alpha},\quad g=(1-z)^{-\beta}.
\]
The size of \(\phi\) is \(|1-z|^{-2\epsilon}\), so \(\phi\in L^p\cap L^q\). Also \(f\in X,\ g\in Y\), since \(\alpha p,\beta q<1\) (the power-series branches have the same uniform Hardy bounds, by the usual estimate for \(|1-re^{it}|\)). Let \(a_j=\widehat\phi(j)\), so \(A=P_+\phi\in H^p\). Both polynomial actions \(Uu=P_+(\phi u)\), \(Vv=P_+(\bar\phi v)\) are defined and in duality. Thus \(T_1=V^*\), and \(U^*=T_0^*\). The weak nonnegative coefficients of \(\phi f=(1-\bar z)^{\beta-1}\) are those of 1. Those of \(\bar\phi g=-\bar z(1-\bar z)^{\alpha-1}\) all vanish; here \((1-z)^{-1}=-\bar z/(1-\bar z)\) off \(1\). These two products are in \(L^1\) and the claimed one-sided supports follow from radial \(H^1\) convergence of the respective powers. Testing polynomials gives \(V^* f=1\) and \(U^*g=0\). If \((f,1)\) belonged to the closure of \(U\), duality would give \(1=\langle1,g\rangle=\langle f,0\rangle=0\). This directly separates the graphs with the *same polynomial matrix*. Take identical coordinate copies for arbitrary \(m\). For \(m\ge2\) one even obtains continuously many different graphs: take the scalar row realization on a chosen complex line in \(\mathbb C^m\) and the minimal one on its orthogonal complement. Constant projections commute with both shifts, and the separating vector \(f\) distinguishes distinct lines. \(\square\)

**Remark (row maximal need not mean greatest).** For \(1<p<2\), take purely analytic data \(A=u=(1-z)^{-1/2}\), \(F=0\). The maximal row action is exactly maximal multiplication \(M_A\) by the coefficient test on polynomials. Its graph is closed, contains polynomials, and satisfies the axioms by multiplication. The finite-dimensional enlargement
\[
          G(M_A)+\operatorname{span}\{(u,0)\}
\]
is closed and single-valued, since \(Au=(1-z)^{-1}\notin H^p\). Write \(G\) for it. The additive generator obeys \(Bu-u=((1-z)u-1)/z\in D(M_A)\) and \(A(Bu-u)=-BA\). Thus \(R(u,0)\in G\). For the forward lift, \((S-I)u\in D(M_A)\) with \(A(S-I)u=-1\), hence \((Su,-1)\in G\) and \(R(Su,-1)=(u,0)\). The multiplier graph is already mapped onto itself by \(R\), so Theorem 2 proves that the enlargement is a realization. In particular taking adjoints of formal polynomial row tests is not a universal upper bound on the four axioms.

## 5. Historical scope

Hartman and Wintner [9] (reproduced in [10, Appendix A]) already exhibited a real \(L^2\) symbol whose minimal and maximal polynomial-matrix Toeplitz realizations on scalar \(H^2\) are strictly distinct, and Hartman's subsequent investigation [2] further developed the distinction between minimal and maximal unbounded Toeplitz matrices in Hilbert space. Suárez [3] characterized closed operators commuting with the backward shift in scalar \(H^2\), and Hadwin, Liu and Nordgren [8, Theorem 4 and Corollaries 3–4] extended the characterization of closed shift-invariant graphs as full Smirnov multipliers to scalar \(H^s\) for all \(1\le s<\infty\), covering both the scalar case of Proposition 4 and the pure coanalytic scalar necessity in Theorem 1 across all reflexive exponents. The scalar upper-triangular Smirnov obstruction also appears explicitly in Rosenfeld's dissertation [4, Thm. 6.10], where Rosenfeld credits Suárez [3] immediately prior to the theorem; the factorial matrix and a failure of forward invariance for a series-defined domain occur in [5, Sec. 6]. These results already rule out unconditional existence in the general question. The graph-closure result above does not assert that an arbitrary series-defined domain is shift invariant. Sarason [6] studies analytic and coanalytic symbols and proposes the axiomatic problem; [7, Props. 6.1 and 6.4] compares a rational-symbol operator on a restricted domain (which may exclude constants when poles lie on the circle) with an adjoint restriction and establishes the Sarason property on \(H^2\). Different operators associated with a symbol need not both contain constants. Our conclusions concern fixed polynomial action, and no claim of historical priority is made for the abstract adjoint criterion, the scalar shift-commutant theorems, or the Hilbert-space phenomena.

## References

1. G. J. Groenewald, S. ter Horst, J. J. Jaftha and A. C. M. Ran, A Toeplitz-like operator with rational matrix symbol having poles on the unit circle: matrix representation and spectral analysis, *Afrika Matematika* **36**(2) (2025), article 68, 1–15. DOI: 10.1007/s13370-025-01291-z. arXiv:2409.19113v1.
2. P. Hartman, On unbounded Toeplitz matrices, *American Journal of Mathematics* **85**(1) (1963), 59–78. DOI: 10.2307/2373186.
3. D. Suárez, Closed commutants of the backward shift operator, *Pacific Journal of Mathematics* **179**(2) (1997), 371–396. DOI: 10.2140/pjm.1997.179.371.
4. J. A. Rosenfeld, *Classes of densely defined multiplication and Toeplitz operators with applications to extensions of RKHS's*, Ph.D. dissertation, University of Florida, 2013.
5. J. A. Rosenfeld, The Sarason sub-symbol and the recovery of the symbol of densely defined Toeplitz operators over the Hardy space, *Journal of Mathematical Analysis and Applications* **440**(2) (2016), 911–921. DOI: 10.1016/j.jmaa.2016.03.081.
6. D. Sarason, Unbounded Toeplitz operators, *Integral Equations and Operator Theory* **61**(2) (2008), 281–298. DOI: 10.1007/s00020-008-1588-3.
7. G. J. Groenewald, S. ter Horst, J. Jaftha and A. C. M. Ran, A Toeplitz-like operator with rational symbol having poles on the unit circle III: the adjoint, *Integral Equations and Operator Theory* **91**(5) (2019), article 43. DOI: 10.1007/s00020-019-2542-2.
8. D. Hadwin, Z. Liu and E. Nordgren, Closed densely defined operators commuting with multiplications in a multiplier pair, *Proceedings of the American Mathematical Society* **141**(9) (2013), 3093–3105. DOI: 10.1090/S0002-9939-2013-11753-3.
9. P. Hartman and A. Wintner, The Spectra of Toeplitz's Matrices, *American Journal of Mathematics* **76**(4) (1954), 867–882. DOI: 10.2307/2372661.
10. P. Gérard and A. Pushnitski, Unbounded Hankel operators and the flow of the cubic Szegő equation, *Inventiones mathematicae* **232**(3) (2023), 995–1026. DOI: 10.1007/s00222-022-01176-z.

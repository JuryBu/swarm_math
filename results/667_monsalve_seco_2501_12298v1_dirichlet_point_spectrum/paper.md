# The point spectrum of a shifted Dirichlet multiplier

**Abstract.** Let the squared norms of the monomials be \(\omega_n=\binom{n+\alpha}{n}\), with \(\alpha>0\), and put \(r=|a|>0\). The operator \(V_a=M_{a-z}^*M_{a-z}\) always has infinitely many simple eigenvalues above \((1+r)^2\). Below \((1-r)^2\) it has infinitely many if \(r>1\), and none otherwise. There are no eigenvalues in the closed intervening interval. In particular Conjecture 6.1 of Monsalve-López and Seco is false, already by testing the constant function in the classical Dirichlet space. We give a direct variational proof and use an invariant quadratic form for the recurrence to handle both spectral edges.

## 1. A one-line test

The norm is \(\|h\|^2=\sum_{n\ge0}\omega_n|h_n|^2\), where \(h_n\) are Taylor coefficients. On \(e_n=z^n/\sqrt{\omega_n}\) the shift \(S=M_z\) has weights
\[
 t_n=\sqrt{1+\alpha/(n+1)}.
\]
Thus \(\|S\|=\sqrt{1+\alpha}\). The essential spectrum of \(V_a\) is \([L,U]=[(1-r)^2,(1+r)^2]\) (see below). Yet
\[
 \langle V_a1,1\rangle=1+\alpha+r^2=U+\alpha-2r.
\]
For \(\alpha=1,\ a=1/4\) this is \(33/16>25/16=U\). Consequently the top of the spectrum is an isolated eigenvalue. The number \(33/16\) is a test quotient, not a claimed eigenvalue. This argument alone disproves Conjecture 6.1 of Monsalve-López and Seco [1] (which was still listed as open in Santana-Rivero and Seco [2, §6(5)]). The same example also contradicts the upper bound \(U+(C_0-1)r\) stated in [1, Lemma 4.4(I)] (Lemma 4.5(I) in the arXiv v1 preprint), which yields \(29/16\) at \(\alpha=1,\ r=1/4,\ C_0=2\) whereas \(\max\sigma(V_a)\ge 33/16\). Separately, the general Hilbert–Schmidt Jacobi perturbation criterion cited in [1, Theorem 4.3] controls the exterior discrete spectrum rather than excluding embedded in-band atoms (as shown by Killip and Simon [3, Theorem 1] for \((\mu_{\mathrm{free}}+\delta_0)/2\)); Section 4 below gives a direct proof of the absence of embedded and threshold eigenvalues for the present family. The following theorem describes how widespread the failure is.

**Theorem.** For every \(\alpha>0,\ a\ne0\), the eigenvalues above \(U\) form an infinite simple sequence accumulating only at \(U\). If \(r>1\), those below \(L\) form an infinite simple sequence accumulating only at \(L\); if \(0<r\le1\), there are none below \(L\). No point of \([L,U]\) is an eigenvalue.

## 2. The Jacobi equation

The inner product is linear in the first variable. Thus \(S^*h\) has coefficients \(t_n^2h_{n+1}\) and \(M_{a-z}^*=\bar a I-S^*\). Rotations of the disk are unitary and allow us to take \(a=r\). In orthonormal coordinates \(J=V_r\) has diagonal \(d_n=r^2+t_n^2\) and entries \(-rt_n\) between \(n,n+1\). It is a compact perturbation of the half-line constant Jacobi matrix with diagonal \(1+r^2\) and off-diagonal \(-r\): the diagonal and shift-weight differences tend to zero. The sine transform diagonalizes the latter by \(1+r^2-2r\cos\theta\), \(0<\theta<\pi\). Weyl's theorem gives the stated essential spectrum. Off the band all spectral points are isolated eigenvalues of finite multiplicity. Every eigenspace has dimension at most one by the left-boundary recurrence, and zero is never an eigenvalue since multiplication by \(r-z\) is injective.

Following Monsalve-López and Seco [1, Lemma 3.1 and §6, (6.1)], set \(b=(r^2+1-\lambda)/r,\ d=\alpha/r\) and \(P(z)=1-bz+z^2\). In Taylor coefficients the left boundary is \(h_{-1}=0\) and the eigenvalue equation is
\[
 (n+1+\alpha)h_{n+1}-[(n+1)b+d]h_n+(n+1)h_{n-1}=0.                 \tag{1}
\]
Summing gives
\[
 zP h'+[\alpha-(b+d)z+2z^2]h=\alpha h_0.                        \tag{2}
\]
In particular the forcing term cannot be suppressed. For two distinct roots \(c,1/c\), \(|c|\ge1\), the integrating factor has exponents \(\alpha,\mu,\nu\) at \(0,c,1/c\), where
\[
 \mu=1+\frac{\alpha(r-c)}{r(c^2-1)},\qquad \nu=2-\alpha-\mu .
\]
When \(|c|>1\), the normalized germ \(h_0=1\) gives an eigenfunction exactly if the singularity at \(1/c\) is removable: in that case the ODE extends the germ to \(|z|<|c|\), and its coefficients decay exponentially. Conversely membership gives holomorphy throughout the unit disk. When the roots are distinct and on the unit circle their residues are conjugate with equal real parts \(1-\alpha/2\). Exponents alone do not exclude cancellation in this inhomogeneous equation, and the coalesced roots require a different argument. Section 4 handles both.

## 3. Variational tests at infinity

For nonnegative real \(v\) supported far from the origin, use the sign-alternating vector for the upper test. Since \(t_n\ge1\), its quadratic form minus \(U\|v\|^2\) is at least
\[
 \sum_n(t_n^2-1)v_n^2-r\sum_n(v_{n+1}-v_n)^2 .
\]
Use a triangular tent \(v_n=(N-|n-2N|)_+\) with zero extension. Its squared norm is \((2N^3+N)/3\), and its difference energy is \(2N\). The lower bound divided by \(\|v\|^2\) is at least \(\alpha/(3N+1)-6r/(2N^2+1)>0\) for large \(N\).

For a lower test take the same tent without alternating signs. The exact difference from \(L\|v\|^2\) is
\[
 r\sum_n t_n(v_{n+1}-v_n)^2+
 \sum_n [t_n^2-1-r(t_n+t_{n-1}-2)]v_n^2 .
\]
Only indices away from zero matter here. Since \(t_{n-1}\ge t_n\), the bracket is at most
\((t_n^2-1)[1-2r/(t_n+1)]\). For \(r>1\), take \(N\) large enough that \(t_N\le r\). On the support the bracket is then at most \(-\alpha(r-1)/[(3N+1)(r+1)]\), whereas the positive energy divided by the squared norm is at most \(6r\,t_N/(2N^2+1)\). The quotient is strictly below \(L\) for large \(N\).

Choose arbitrarily many such tents with gaps exceeding one index. Cross terms vanish by tridiagonality, so the corresponding form inequality holds strictly on their whole span except at zero. The variational principle gives arbitrarily many eigenvalues on each indicated side. Compact perturbation and boundedness leave only the corresponding band edge as a possible accumulation point. For \(0<r\le1\), \(\|(S-r)u\|\ge\|Su\|-r\|u\|>(1-r)\|u\|\) for every nonzero \(u\), because all \(t_n>1\). This excludes the lower exterior as well as the lower endpoint in that range.

## 4. No embedded or threshold eigenvalues

Change alternating signs in orthonormal coordinates so that off-diagonal entries are \(+rt_n\). Any real solution \(y\) satisfies
\[
 X_n=(y_n,t_{n-1}y_{n-1}),\qquad
 X_{n+1}=T_nX_n,\quad T_n(y,p)=((k_n y-p)/t_n,t_n y),\quad
 k_n=(\lambda-r^2-t_n^2)/r .
\]
We work on a tail, so \(n\ge1\). The transfer matrix has determinant one and exactly preserves, for this individual step, the quadratic form
\[
 Q_n(y,p)=t_n^2y^2-k_nyp+p^2
 =(p-k_n y/2)^2+D_n y^2,\qquad D_n=t_n^2-k_n^2/4.
\]
A complex eigenvector can be normalized to have real left coefficient; hence real solutions suffice. Inside the open band, \(D_n\) tends to a positive number, so \(Q_n\) is uniformly equivalent to Euclidean norm squared for large \(n\). The coefficients of \(Q_{n+1}-Q_n\) are \(O(n^{-2})\). Thus \(Q_{n+1}(X_{n+1})\ge(1-Cn^{-2})Q_n(X_n)\) on a tail. Its positive product bounds this energy away from zero for every nonzero solution, precluding square summability.

At \(\lambda=r^2+1+2sr\), \(s=\pm1\), put \(u=1/(n+1)\). Exactly,
\[
 k_n=2s-\alpha u/r,\qquad
 D_n=\alpha(1+s/r)u-\alpha^2u^2/(4r^2).
\]
We need the upper edge for all \(r\) and the lower edge only for \(r>1\). In each case \(D_n\asymp 1/n\) and is eventually positive and decreasing. Set \(H_n=Q_n/D_n\). Write \(N_k(X;D)=\|(y,(p-ky/2)/\sqrt{D})\|_2\) for a fixed \(X=(y,p)\). Since \(0<D_{n+1}\le D_n\) on this tail, increasing the denominator gives
\[
 \sqrt{H_{n+1}(X)}=N_{k_{n+1}}(X;D_{n+1})\ge N_{k_{n+1}}(X;D_n)
 \ge N_{k_n}(X;D_n)-\frac{|k_{n+1}-k_n|\,|y|}{2\sqrt{D_n}}
 \ge \left(1-\frac{|k_{n+1}-k_n|}{2\sqrt{D_n}}\right)\sqrt{H_n(X)} ,
\]
by the reverse triangle inequality and \(|y|\le\sqrt{H_n(X)}\). Applying this at \(X=X_{n+1}\) and using that \(T_n\) preserves \(H_n\), the factor lost at step \(n\) is \(O(n^{-3/2})\). The convergent positive tail product implies \(H_n(X_n)\ge c_y>0\). As \(Q_n(X_n)\le C|X_n|^2\), one gets \(|X_n|^2\ge c'_y/n\). On the other hand, if \(y\in\ell^2\), then
\[
 \sum_{n\ge1}|X_n|^2\le (1+\sup_{m\ge0} t_m^2)\|y\|^2<\infty ,
\]
contradicting the harmonic lower bound. This proves the theorem.

**Relation to orthogonal polynomials and classical Jacobi theory.** With \(x=b/2\), (1) matches the type-3 (associated) Pollaczek recurrence of DLMF [4, §18.35.1–2] with \(C=\alpha,\ \ell=1-\alpha/2,\ A=-\alpha/2,\ B=\alpha/(2r)\) (see also Charris, Ismail and Monsalve [5, (5.35)–(5.39)]). Note that the type-3 orthogonality integral [4, §18.35.6] requires \(A>B>-A\), which is incompatible with \(A=-\alpha/2<0<B\); hence the spectral classification cannot simply be read off from the standard positive-parameter orthogonality table. Related classical techniques for Jacobi matrices with Coulomb-scale \(O(1/n)\) perturbations appear in Dombrowski and Nevai [6] (interior absolute continuity and associated Pollaczek coefficients), Luef and Teschl [7] (oscillation criteria for exterior eigenvalue accumulation), and Zlatoš [8] (Szegő-condition phase transitions for Coulomb Jacobi matrices). Our variational and normalized-transfer proofs are self-contained, require no special functions, and do not give closed-form values for individual exterior eigenvalues.

## References

1. M. Monsalve-López and D. Seco, *Towards spectral descriptions of cyclic functions*, Ann. Funct. Anal. **16** (2025), article 52. DOI: 10.1007/s43034-025-00446-0; arXiv:2501.12298v1.
2. J. Airán Santana-Rivero and D. Seco, arXiv:2611.18044v1 (2026), §6(5).
3. R. Killip and B. Simon, *Sum rules for Jacobi matrices and their applications to spectral theory*, Ann. of Math. (2) **158** (2003), no. 1, 253–321. DOI: 10.4007/annals.2003.158.253.
4. NIST Digital Library of Mathematical Functions, §18.35, *Pollaczek Polynomials*, https://dlmf.nist.gov/18.35.
5. J. A. Charris, M. E. H. Ismail and S. Monsalve, *On sieved orthogonal polynomials. X. General blocks of recurrence relations*, Pacific J. Math. **163** (1994), no. 2, 237–267.
6. J. Dombrowski and P. Nevai, *Orthogonal polynomials, measures and recurrence relations*, SIAM J. Math. Anal. **17** (1986), no. 3, 752–759. DOI: 10.1137/0517054.
7. F. Luef and G. Teschl, *On the finiteness of the number of eigenvalues of Jacobi operators below the essential spectrum*, J. Difference Equ. Appl. **10** (2004), no. 3, 299–307. arXiv:math/0109213.
8. A. Zlatoš, *The Szegő condition for Coulomb Jacobi matrices*, arXiv:math-ph/0210053.

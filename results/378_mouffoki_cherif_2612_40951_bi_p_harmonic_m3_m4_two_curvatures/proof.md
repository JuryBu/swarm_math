# Local minimality of Euclidean bi-\(p\)-harmonic hypersurfaces with few principal curvatures

## Abstract

For the bienergy of the \(p\)-tension field, we prove that every three-dimensional bi-\(p\)-harmonic hypersurface in Euclidean four-space is minimal, for every real \(p\ge2\). In every dimension the conclusion holds for hypersurfaces with at most two distinct principal curvatures, without assumptions on their multiplicities. It also holds in dimension four with at most three distinct principal curvatures. No completeness, orientability, or constant-multiplicity assumption on the entire hypersurface is required. On a regular gradient patch with two transverse curvature blocks, a leafwise polynomial forces the transverse curvatures to be constant on each level leaf. The mixed sectional equation then leaves a quadratic polynomial and its derivative along a polynomial vector field. One specialization of their Sylvester determinant works simultaneously for the entire real parameter interval in both low dimensions.

## 1. Statement and conventions

Let \(M^m\) be a smooth immersed hypersurface. For a local unit normal \(\eta\) put \(A X=-\bar\nabla_X\eta\), \(f=\operatorname{tr}(A)/m\), and \(H=f\eta\). Write \(\Delta=\operatorname{div}\nabla\). By bi-\(p\)-harmonicity we mean local criticality of \(\frac12\int_\Omega|\tau_p|^2\) with respect to compactly supported map variations on every relatively compact open domain \(\Omega\subset M\) (keeping the domain metric fixed, with no global finite-energy requirement), where \(\tau_p=\operatorname{div}(|d\iota|^{p-2}d\iota)\). In ambient sectional curvature \(c\), the governing Euler--Lagrange system (originally derived in [9, Theorem 1 and Corollary 2] and [10, Section 2], and restated in [1, Theorem 2.5]) is
\[
 \Delta f=(|A|^2-mc)f+m(p-2)f^3,\qquad
 A\nabla f=-b f\nabla f,\quad b=m/2+p-2.                         \tag{1}
\]
Here \(H\) is the averaged mean curvature vector, not the tension field \(mH\). The sign of the Laplacian is also fixed by the principal-frame expansion in their proof of Theorem 2.6, which establishes the Euclidean surface case. We study Conjecture 2.1 of [1], restricted as follows.

**Theorem 1.** If \(m=3\), every bi-\(p\)-harmonic hypersurface of \(\mathbb R^4\) is minimal, for every real \(p\ge2\).

**Theorem 2.** If \(m\ge2\) and there are at most two distinct eigenvalues of \(A\) at each point, every bi-\(p\)-harmonic hypersurface of \(\mathbb R^{m+1}\) is minimal, for every real \(p\ge2\).

**Theorem 3.** The same conclusion holds for \(m=4\) if at each point there are at most three distinct principal curvatures.

**Corollary 4 (Two-curvature CMC rigidity in space forms).** In any real space form \(N^{m+1}(c)\) (\(m\ge2\), real \(p\ge2\)), every bi-\(p\)-harmonic hypersurface with at most two distinct principal curvatures at each point has locally constant mean curvature (up to local choice of unit normal); in particular it is minimal whenever \(c\le0\), whereas for \(c>0\) any proper CMC hypersurface satisfies \(0<f^2\le c/(p-1)\) as characterized in [10, Corollary 2.4(ii) and Example 2.5].

The new regimes established here are \(p>2\) for \(m\ge3\) (and the non-CMC two-curvature reduction to CMC in curved space forms for \(p>2\)); the surface case \(m=2\) in \(\mathbb R^3\) is [1, Theorem 2.6], and the ordinary \(p=2\) cases are classical.

The converses follow from (1). For \(p=2\), the conclusions are classical: see Dimitrić [2], Hasanis–Vlachos [3], Defever [4], and Fu [5]. Andronic–Fu–Oniciuc [6] revisit resultants in the ordinary space-form problem. Our argument does not assume that the nonvanishing of a polynomial at \(p=2\) persists for other \(p\). Recent general-dimensional work concerning the *ordinary* problem includes [7]; a nonlinear spectral law acting on the tension amplitude, as in [8], is not by definition the bienergy of the \(p\)-tension in (1).

## 2. Regular regions, multiplicities and connection identities

Suppose a nonconstant local \(f\) exists. Then there is a nonempty open patch with \(df\ne0\) and \(f\ne0\): a regular zero cannot have an open neighborhood of zeros. Within this patch choose a point with maximal number of distinct eigenvalues there. Eigenvalue separation and continuity give a smaller patch with constant multiplicities and smooth eigenbundles (by spectral projections around isolated blocks). To rule out the original patch it suffices to rule out each of its allowed maximal numbers. Within a constant-\(f\) patch, (1) gives \(f[|A|^2+m(p-2)f^2]=0\) for \(c=0\). Since \(|A|^2\ge m f^2\), this forces \(f=0\). Thus the regular-patch argument, followed by (1) locally on each component, handles critical points, umbilical boundaries and nonorientability.

Take \(e=\nabla f/|\nabla f|\), write primes for \(e\)-derivatives and \(K=-bf\) for its principal curvature. For any smooth eigenvalue \(\lambda\) of a Codazzi tensor, of multiplicity at least two, \(X(\lambda)=0\) for \(X\) in its eigenbundle. Indeed, take orthogonal unit eigenvectors \(X,Y\) in that bundle and pair \((\nabla_X A)Y=(\nabla_Y A)X\) with \(Y\). The left side is \(X(\lambda)\), the right side zero. Applied to \(K\) this contradicts \(K'=-bf'\ne0\). In particular the umbilical case and every case of a repeated gradient eigenvalue are excluded on this patch. For exactly two curvatures, if the gradient block had size \(r<m\), the trace formula alone would give
\[
 \lambda=(m+rb)f/(m-r),\qquad \lambda-K=m(1+b)f/(m-r).
\]
There is no multiplicity-dependent zero factor; the differential argument, not a division by \(r-1\), rules out all \(r>1\).

The hyperplane \(e^\perp\) is tangent to the level leaves of \(f\). Given \(X\) in a transverse block of curvature \(x\), Codazzi paired with \(e\) gives \(XK=(K-x)\langle\nabla_e e,X\rangle=0\); hence \(e\) is geodesic. Put \(S X=\nabla_X e\) for tangent \(X\) to a leaf. It is symmetric since it is the tangential Hessian of \(f\) divided by \(|\nabla f|\). For unit block vectors \(X,Y\) of curvatures \(x,y\), \(X,Y\perp e\), Codazzi gives
\[
 (K-y)\langle SX,Y\rangle
 =x'\langle X,Y\rangle+(x-y)\langle\nabla_e X,Y\rangle.           \tag{2}
\]
When \(x\ne y\), interchanging \(X,Y\) preserves the right side; symmetry on the left implies \(\langle SX,Y\rangle=0\), and then \(\langle\nabla_e X,Y\rangle=0\). Thus \(\nabla_e\) preserves each block and \(S\) acts there by a scalar \(u\) (compare the analogous transverse commuting-operator reduction in [8, Lemma 2.4] under the opposite sign convention for \(S\)), with
\[
 x'=(K-x)u,\qquad u'=-u^2-Kx.                                    \tag{3}
\]
For the second identity use \(R(U,V)W=[\nabla_U,\nabla_V]W-\nabla_{[U,V]}W\). Since \(\nabla_e e=0\) and \(\nabla_e X\) lies in the block, \(R(e,X)e=(u'+u^2)X\); the Euclidean hypersurface Gauss equation gives \(-KxX\). No derivative of a transverse frame rotation has been discarded. For any smooth function constant on leaves, its prime is constant on leaves as well: for a leaf-tangent \(X\), \([X,e]\) is leaf-tangent because \(e\) is geodesic. This observation applies to \(f\) and its successive primes. In particular, vanishing transverse derivatives of \(f\) do not require any eigenvalues to coincide.

## 3. The two-curvature case in all dimensions

Only the multiplicities \(1,n\), \(n=m-1\), survive §2. Put \(s=3m+2p-4,\ d=m(m+2p-2),\ B=m+2p-4\), so that \(b=B/2\). The transverse curvature is \(x=sf/(2n)\), its gap from \(K\) is \(df/(2n)\), and (3) yields \(u=-\gamma f'/f\), \(\gamma=s/d\). Since \(\Delta f=f''+nu f'\), the normal equation and the Riccati equation (3), respectively, become
\[
 ff''-n\gamma(f')^2-\beta_1 f^4=0,\qquad
 ff''-(1+\gamma)(f')^2+\beta_2 f^4=0,                            \tag{4}
\]
where \(4n\beta_1=nB^2+s^2+4nm(p-2)\), \(4n\beta_2=Bd\). Both are positive. Subtraction gives \(\delta(f')^2=(\beta_1+\beta_2)f^4\), with
\[
 \delta=1-(m-2)\gamma=\frac{2[2p-(m-2)^2]}d .
\]
When \(\delta=0\), positivity is already a contradiction. Otherwise let \(C=(\beta_1+\beta_2)/\delta\). Differentiation of \((f')^2=Cf^4\) and \(f'\ne0\) give \(ff''=2Cf^4\). Substitution in the first equation of (4) gives \(((2-n\gamma)C-\beta_1)f^4=0\). The coefficient equals
\[
 \frac{m^2(2p-1)B(2m+2p-3)}{4n[2p-(m-2)^2]} .                  \tag{5}
\]
For example, to expand (5) without division put \(h_0=d-(m-2)s\), \(B_i=4n\beta_i\). Then \((2d-ns)(B_1+B_2)-h_0B_1=2m^2(2p-1)B(2m+2p-3)\). All numerator factors are strictly positive, so the coefficient (5) is strictly nonzero regardless of the sign of its denominator \(2p-(m-2)^2\). This proves Theorem 2. For \(m=2\) the coefficient is \((p-1)(4p^2-1)/p\); at \((m,p)=(2,2)\) the two positive coefficients \(\beta_1,\beta_2\) are \(10,4\), respectively.

## 4. Why transverse curvatures are constant along the leaves

Suppose the curvatures are \(K,x,y\), with distinct transverse blocks of sizes \(r,t\), \(r+t=n=m-1\), and write \(u,v\) for the corresponding eigenvalues of \(S\). Define
\[
 h=rx+ty=(m+b)f,\quad a=b/(m+b),\quad K=-ah,\quad
 d_0=(3a-1)(1-a)/2.
\]
The allowable range is \(1/3\le a<1\); \(d_0=m(p-2)f^2/h^2\ge0\) follows from \(b=m/2+p-2\). Let \(D=x-y,\ U=ru+tv,\ V=u-v,\ q=rt/n,\ B_0=a+1/n\). The normal equation (1) becomes
\[
 h''+Uh'=(a^2+1/n+d_0)h^3+qD^2 h.
\]
It follows that
\[
 D^2=P+TU,\quad P=[h''/h-(a^2+1/n+d_0)h^2]/q,\quad
 T=h'/(qh)\ne0.                                                  \tag{6}
\]
Both coefficients and their primes are constant on each connected local leaf. By (3) and its \(y,v\) counterpart,
\[
 h'=-B_0hU-qDV,\quad
 D'=-B_0hV-D[U+(t-r)V]/n,\quad
 U'=-U^2/n-qV^2+a h^2.                                          \tag{7}
\]
For clarity, \(x=h/n+tD/n,\ y=h/n-rD/n\), which verifies the trace weights in these expressions.

Here is the elimination that avoids assuming \(e_i(x)=e_i(y)=0\). On a leaf, put \(S_0=P+TU\), \(J=h'+B_0hU\). Since \(D\ne0\), (7) gives \(V=-J/(qD)\). Differentiating (6), using the last two identities in (7) and multiplying by \(S_0\), gives
\[
 E(U)=\frac{2(t-r)}{nq}J S_0 D,\qquad
 E(U)=\left[P'+T'U+T(-U^2/n+ah^2)-2B_0hJ/q+2 S_0 U/n\right]S_0-TJ^2/q. \tag{8}
\]
The left is a cubic in \(U\) with leading coefficient \(T^2/n\). Inserting \(U=(D^2-P)/T\) produces a polynomial in \(D\) of degree six with leading coefficient \(1/(nT)\), whereas the right has degree at most five. Its coefficients are constant on the fixed leaf. Thus \(D\), being continuous and taking values in a finite set on a connected local leaf, is constant there. So are \(x,y\). This also proves the equal-transverse-multiplicity case \(r=t\), where the right side of (8) is zero. There has been no division by \(t-r\), \(x\), \(y\), \(u\), or \(v\).

The tangential restriction of \(A\) is a Codazzi tensor on each leaf: project the Codazzi identity onto the leaf and use \(Ae=Ke\). It has two constant eigenvalues there. Its eigendistributions are parallel for the leaf connection. Indeed, for \(X,Z\) in one and \(Y\) in the other, leaf Codazzi paired with \(Z\) gives \((y-x)\langle\nabla_X^{L}Y,Z\rangle=Y(x)\langle X,Z\rangle=0\); interchange the distributions and use metric compatibility. Thus each mixed plane has intrinsic sectional curvature zero, since \(R^L(X,Y)Y\) is in the \(y\)-distribution. The two Gauss equations, for the leaf in \(M\) (second form \(-S\)) and \(M\) in Euclidean space, now give
\[
                              uv=-xy.                              \tag{9}
\]
Only the *mixed* leaf sectional curvatures have been asserted to vanish; in dimension four the leaf itself need not be flat. The hypersurface normal bundle is a line, so its Ricci equation adds no independent condition. On the codimension-two leaf the normals \(e,\eta\) are parallel for the normal connection, and the two shape operators commute by (2), also satisfying its normal Ricci equation.

## 5. A polynomial vector field and uniform nonvanishing

First consider any open set with \(xy\ne0\); (9) gives \(uv\ne0\). Put \(z=u/x,\ v=-y/z,\ w=z^2,\ X=rx/h,\ Y=1-X,\ \xi=X/r,\ \psi=Y/t\). Parametrize along \(e\) by \(d\tau=h\,ds\), with \(s\) arc length. It is legitimate for either sign of \(h\). From (3),
\[
 z'= (u'x-u x')/x^2=-K(1+z^2),\quad
 h'/h^2=L/z,\qquad L=-(a+\xi)Xw+(a+\psi)Y .
\]
With \({\cal D}=z\,d/d\tau\), the polynomial vector field is
\[
 {\cal D}=g\partial_X+k\partial_w,\quad
 g=-XY[(a+\xi)w+a+\psi],\qquad k=2aw(1+w).                      \tag{10}
\]
Indeed \(x'/h^2=-(a+\xi)\xi z,\ y'/h^2=(a+\psi)\psi/z\); differentiating \(X=rx/h\) and \(w=z^2\) gives (10). Define \(T_0=Xw-Y\), \(C=a^2+X\xi+Y\psi+d_0\). Then \(U/h=T_0/z\), \(h''/h^3=2(L/z)^2+d(L/z)/d\tau\), and (1) yields
\[
 F=2\{2L^2+gL_X+kL_w-a(1+w)L+T_0L-wC\}=0,\qquad
 G=gF_X+kF_w=0 .                                                  \tag{11}
\]
They have \(w\)-degrees at most 2 and 3 respectively. Let \(R_a(X)\) be their padded degree-\((2,3)\) Sylvester determinant in \(w\). If \(F,G\) have a common finite root, this determinant vanishes even at a specialized degree drop: the vector of descending powers of the common root ending in \(1\) is a null vector for the Sylvester matrix.

For \(m=3\) the weights are \((r,t)=(1,1)\); for \(m=4\) we may label the blocks \((1,2)\). With \(X=-1\), formal specialization only, the determinant is as follows:
\[
\begin{aligned}
 R_a(-1)|_{1,1}&=576(a-1)(a+1)^3(a+2)P_3(a),\\
 P_3(a)&=2a^7+87a^6+1260a^5+3583a^4-3258a^3-5895a^2-1620a+81;\\
 R_a(-1)|_{1,2}&=32a(a-1)(a+1)^2P_4(a),\\
 P_4(a)&=36a^8+1101a^7+11077a^6+20157a^5-30291a^4-31457a^3\\
       &\hspace{2cm}-9753a^2-1641a-189 .
\end{aligned}                                                       \tag{12}
\]
Here \(X=-1\) need not be attained on the hypersurface. To reproduce (12) by elementary arithmetic, form \(F,G\) by (10)–(11) **before** setting \(X=-1\). If their descending coefficient rows are \((f_2,f_1,f_0)\) and \((g_3,g_2,g_1,g_0)\), form three right shifts of the first row, then two right shifts of the second, padding each to length five, and expand by permutations. This specifies all coefficients without using a numerical root computation, and is independently reproduced in exact rational polynomial arithmetic by the companion script `verify_bi_p_harmonic_m3.py`.

Both \(P_3,P_4\) are strictly negative on \([1/3,1)\). In \(P_3\), the four highest positive terms are at most \(4932 a^3\); the next two negative terms more than cancel them, and \(81-1620a<0\). In \(P_4\) the four highest terms are at most \(32371 a^4\); subtracting \(30291a^4+31457a^3\) gives a strictly negative number before the remaining negative terms. No exceptional real \(p\) survives. In contrast, for weights \((1,1)\) the specialization \(X=1/2\) has determinant
\[
 -9a^2(a+1)^2(a+2)^2(2a+1)^2(4a-3)^2(a^2+3a-1)/256.
\]
It alone would miss \(a=3/4\); (12) deals with this case as well.

For each fixed allowable \(a\), \(R_a(X)\) is therefore a nonzero polynomial and vanishes on the solution. Continuity along a connected interval makes \(X\) constant. Since \(XY\ne0\), (10) implies \((a+\xi)w+a+\psi=0\) on it. But \({\cal D}w=2aw(1+w)>0\), so both fixed coefficients must vanish, implying \(1=r\xi+t\psi=-na<0\), a contradiction.

It remains to treat transverse zero curvatures. If the region \(xy\ne0\) is nonempty it has just been excluded, hence \(xy=0\) everywhere on the patch. Since \(h\ne0\), after relabeling there is a neighborhood with \(x\ne0,\ y=0\) identically. From \(0=y'=(K-y)v\) obtain \(v=0\), and \(x'=h'/r\ne0\) forces \(u\ne0\) by (3). Now \(z=u/x\ne0,\ X=1\), and every identity (10)–(11) continues to hold directly, with \(Y=0\) and \(v=-y/z=0\), for either value of the nonzero block size \(r\). Write \(b_*=a+1/r>0\). The normal polynomial at \(X=1\) is
\[
 2w[(2b_*^2-a b_*-b_*)w-(a b_*+a^2+1/r+d_0)].
\]
The constant in brackets is strictly negative. Thus a varying positive \(w\) cannot satisfy it; if its linear coefficient is zero there is no root at all. This closes the last branch and proves Theorems 1 and 3 by §2.

## 6. Limits and constant curvature

In any space form, (1) for CMC reduces to \(f=0\) or \(|A|^2+m(p-2)f^2=mc\). Consequently CMC forces minimality when \(c\le0\), while for \(c>0\) proper CMC solutions have \(0<f^2\le c/(p-1)\), with equality precisely at umbilical points. The upper endpoint is attained by a geodesic hypersphere with \(A=\lambda I,\ \lambda^2=c/(p-1)\) (choose radius \(\rho\) with \(\sqrt c\cot(\sqrt c\,\rho)=\lambda\)). The proper-CMC algebraic criterion \(|A|^2+m(p-2)f^2=mc\) and the sharp geodesic-sphere example at \(c=1\) (\(\lambda^2=1/(p-1)\)) are due to [10, Corollary 2.4(ii) and Example 2.5], with the bound \(|H|^2\le1/(p-1)\) also restated in [1, Theorem 2.2]. No general non-CMC curved-ambient conclusion is being inferred: (3) acquires \(-c\) in the second equation, and (9) acquires \(-c\) on its right. What we prove here (Corollary 4) is the **non-CMC reduction to CMC** for all two-curvature hypersurfaces in every space form. The eigenvalue and connection argument of §2 still works (Codazzi is unchanged in a space form), with \(u'=-u^2-c-Kx\). The first equation of (4) acquires \(+mc f^2\) on its left; the second acquires \(-c f^2/\gamma\). Their difference reads
\[
 \delta(f')^2=(\beta_1+\beta_2)f^4-c(m+1/\gamma)f^2 .
\]
If \(\delta=0\), the right is a nonzero polynomial in \(f\), contradicting \(f'\ne0\). If \(\delta\ne0\), write \((f')^2=C f^4+E f^2\) with \(C\) as in §3 and \(E=-c(m+1/\gamma)/\delta\). Differentiation gives \(ff''=2Cf^4+E f^2\). The modified first equation is now a polynomial in \(f\) with leading coefficient (5), again nonzero, contradicting a nonconstant interval of values. Thus with at most two principal curvatures \(f\) is locally constant (up to choice of normal); in particular minimality holds for all \(c\le0\), without global hypotheses. For \(c>0\), equation (1), not minimality, gives the CMC classification condition stated above.

In particular, the theorem for response laws in [8, equation (2.5)] does not apply to (1) merely by setting its exponent equal to \(p\): it applies the scalar Laplacian to a response \(\Phi(\operatorname{tr}A)\) and uses a constant spectral shift, rather than the cubic correction in (1).

Neither the three-principal-curvature case in arbitrary dimension for \(p>2\) nor the general \(p>2\) conjecture follows from the two determinants in (12).

## References

1. K. Mouffoki and A. Mohammed Cherif, [Bi-\(p\)-Harmonic Submanifolds of Space Forms](https://arxiv.org/html/2612.40951v1), arXiv:2612.40951v1 (2026), Theorems 2.5–2.6, Conjecture 2.1.
2. I. Dimitrić, *Submanifolds of \(E^m\) with harmonic mean curvature vector*, Bull. Inst. Math. Acad. Sinica **20** (1992), 53–65.
3. T. Hasanis and T. Vlachos, [Hypersurfaces in \(E^4\) with harmonic mean curvature vector field](https://doi.org/10.1002/mana.19951720112), Math. Nachr. **172** (1995), 145–169.
4. F. Defever, [Hypersurfaces of \(E^4\) with harmonic mean curvature vector](https://doi.org/10.1002/mana.19981960104), Math. Nachr. **196** (1998), 61–69.
5. Y. Fu, [Biharmonic hypersurfaces with three distinct principal curvatures in Euclidean space](https://doi.org/10.2748/tmj/1446818561), Tohoku Math. J. **67** (2015), 465–479.
6. Ș. Andronic, Y. Fu and C. Oniciuc, [On the biharmonic hypersurfaces with three distinct principal curvatures in space forms](https://arxiv.org/abs/2301.09354), arXiv:2301.09354.
7. Y. Fu, M.-C. Hong and D. Yang, [Biharmonic hypersurfaces in space forms](https://arxiv.org/abs/2610.04165v2), arXiv:2610.04165v2 (2026).
8. Z. Wang, [Minimality and Nonlinear Spectral Rigidity of Hypersurfaces in Real Space Forms](https://arxiv.org/html/2610.00214v1), arXiv:2610.00214v1 (2026), §§1–2.
9. A. Mohammed Cherif and K. Mouffoki, [\(p\)-Biharmonic hypersurfaces in Einstein space and conformally flat space](https://doi.org/10.4134/BKMS.b220347), Bull. Korean Math. Soc. **60** (2023), no. 3, 705–715 (arXiv:2111.12003), Theorem 1 and Corollary 2.
10. K. Mouffoki and A. Mohammed Cherif, [On the \(p\)-biharmonic submanifolds and stress \(p\)-bienergy tensors](https://doi.org/10.46298/cm.10289), Communications in Mathematics **31** (2023), no. 1, 117–129, Corollary 2.4(ii) and Example 2.5.

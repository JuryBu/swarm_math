# The dimension scale of the ball Schwarzian univalence radius, and a convex product test

## Abstract

For Oda's vector-valued Schwarzian measured on the diagonal in the Bergman metric of the complex unit ball, we prove that the largest universal univalence radius lies between \(1/(10\sqrt{n+1})\) and \(1/\sqrt{n+1}\), for every \(n\ge2\). In particular its dimension exponent is exactly \(1/2\); its sharp multiplier is not determined. The lower bound comes from treating the zero-order coefficient as a normalized trace via full-matrix operator bounds, estimating the logarithmic derivative of a Jacobian *root*, and testing the density Hessian in recentered coordinates. A second construction gives bounded convex ball images whose Schwarzian norm exceeds that of the Roper--Suffridge strip in every dimension at least four. It does not determine the convex supremum or settle dimensions two and three.

## 1. Normalization and statements

Throughout the paper we assume \(n\ge2\) and write \(B=B^n\), \(N=n+1\), \(\tau=1-|z|^2\). For a locally biholomorphic \(F:B\to\mathbb C^n\), set \(P=(DF)^{-1}D^2F\), \(J=\det DF\), and
\[
 S(v,w)=P(v,w)-N^{-1}\{(d\log J)v\, w+(d\log J)w\, v\}.
\]
Here, for example, \((d\log J)v\) is a scalar. Throughout, \(g_z(v,v)=N(\tau|v|^2+|\langle v,z\rangle|^2)/\tau^2\); \(|v|_g=\sqrt{g_z(v,v)}\).
The norm is \(\sup_{z,v\ne0}|S_z(v,v)|_g/|v|_g^2\), **not** a Hilbert--Schmidt norm and not a norm of the scalar coefficient \(S^0\). Use \(a=\sqrt N\|S\|\). Precomposition by a ball automorphism preserves the norm, since such an automorphism is both projective and isometric. Projective postcomposition on a pole-free image preserves the coefficients. Affine normalization is harmless. See [1,3--5].

**Theorem 1.** For every \(n\ge2\), the largest \(\alpha_n\) such that \(\|S\|\le\alpha_n\) implies injectivity on \(B^n\) satisfies
\[
 \frac1{10\sqrt N}\le\alpha_n\le\frac1{\sqrt N}.
\]
Even outside the literal Roper--Suffridge ansatz there is a noninjective family approaching the upper scale.

**Theorem 2.** For every \(n\ge2\), let \(K(B)\) denote the family of normalized biholomorphisms of \(B^n\) with real-convex image, and set \(M_n=\sup_{F\in K(B)}\|S_F\|\). Then
\[
 \max\left\{1,\frac{16(n-1)}{9(n+1)}\right\}
 \ \le\sqrt N M_n\ \le 2+\frac{4n}{n+1}.
\]
In particular the Roper--Suffridge strip is not extremal if \(n\ge4\). Neither its status in dimensions two and three nor the exact value of \(M_n\) is settled here.

## 2. The normalized contraction at the origin

The projective system of [1,3,5,6] is \(u_{ij}=\sum_k S^k_{ij}u_k+S^0_{ij}u\); its solution space is \(J^{-1/N}\operatorname{span}(1,F_1,\dots,F_n)\). The root exists globally on the ball. Fix a Euclidean unit direction, rotate it to \(e_1\), and put \(L=S(0)(e_1,\cdot)\), \(H(z)=S(z)(e_1,e_1)\). At the origin the diagonal Euclidean norm of the tensor is at most \(a\). Polarization by \(x+y,x-y\) and the parallelogram law show that its mixed Euclidean norm is also at most \(a\); in particular \(\|L\|_{\rm op}\le a\). As recorded in [1] (see the contracted compatibility identity in `Survey_Sf_SCV.tex`, lines 371--374, which also notes the divergence sign in [6, eq. (6)]; cf. [5]), integrability gives
\[
 (n-1)S^0_{11}(0)=\operatorname{tr}L^2-\operatorname{tr}DH(0).
\]
Indeed differentiate the \(11\) equation in direction \(k\) and the \(1k\) equation in direction 1, equate coefficients of \(u_k\), and sum over \(k\); the terms with \(\sum_k S^k_{ik}\) vanish by trace normalization. This also fixes the minus sign of the divergence.

For \(|z|=r\) use the least metric eigenvalue on the output and the greatest on the inputs: \(|H(z)|\le a(1-r^2)^{-3/2}\). Cauchy's integral on \(\zeta\mapsto H(\zeta w)\), \(|w|=1\), with radius \(1/2\) gives \(\|DH(0)\|_{\rm op}\le 2(4/3)^{3/2}a<4a\) (the non-strict inequality \(4a\) works also for \(a=0\)). Neither matrix need be normal; \(|\operatorname{tr}T|\le n\|T\|_{\rm op}\) holds for every matrix. Consequently in every rotated unit direction
\[
 |S^0(0)(v,v)|\le\frac{n}{n-1}(a^2+4a)\le C(a):=2a^2+8a. \tag{1}
\]
What is new here is bounding the full matrices \(L^2\) and \(DH(0)\) in operator norm before dividing by \(n-1\): using entrywise quadratic estimates instead would lose a dimension factor. This bound is used only at the center of a ball chart. No tensorial transformation law for \(S^0\) is presumed.

## 3. The Jacobian root and the density

Fix the normalized family with \(\sqrt N\|S\|\le a\), and put \(A=\sup|d\log J(0)|\) in this family. Note that \(A>0\) automatically: for every \(0<t<1\), the holomorphic fractional-linear map \(F_t(z)=z/(1-t z_1)\) is pole-free on \(B\), affinely normalized at \(0\), and satisfies \(S_{F_t}\equiv 0\), while its logarithmic Jacobian gradient at the origin has length \(Nt>0\). The compactness theorem [1,5] yields an extremal with gradient \((A,0,\ldots,0)\) after unitary and affine normalization. Following the Jacobian-root calculation of [3, eq. (3.6)] and [1] (`Survey_Sf_SCV.tex`, lines 748--752 and 944--952, where the exact derivatives of \(J^{-1/N}\) are written down with looser bounds), the trace-order characteristic equation is
\[
 y^2+S^1_{11}(0)y-S^0_{11}(0)-1=0,\qquad y=A/N.
\]
For clarity, since \(A>0\), the first variation at an extremal of the normalized Koebe transform gives \(\partial_1^2\log J(0)=N\): a ball translation by \(\zeta\) has derivative \(I+O(|\zeta|^2)\) at 0 and logarithmic Jacobian gradient \(-N\bar\zeta\), so the first variation of the squared gradient norm has vanishing real part for every \(\zeta\). Differentiating \(u_0=J^{-1/N}\) in the projective system then gives the displayed equation. Thus \(y^2\le ay+1+C(a)\). If \(a\le1/10\) then \(C(a)\le41/50\) and \(y\le7/5\), by evaluating this quadratic at \(7/5\). For *every* zero-free solution \(u\), \(u\) is a constant times \(J_G^{-1/N}\) for a projective shift \(G\) of \(F\) which is holomorphic on \(B\): take the affine form in \(u=J^{-1/N}\ell(F)\) as denominator and complete it to an invertible homogeneous linear system. Hence
\[
 |du(0)|/|u(0)|\le y .
\]
It is essential here to retain the division of the gradient bound by \(N\).

Let \(\rho_u=|u|(1-|z|^2)^{-1/2}\). On a straight real diameter in a unit complex direction \(v\), \((|u|)''\ge\operatorname{Re}(\bar u\,u_{vv})/|u|\). At the origin the weight has first derivative zero and second derivative one, so
\[
 \rho_u''(0)\ge[1-C(a)-ay]\,\rho_u(0)\ge\rho_u(0)/25. \tag{2}
\]
This is for Euclidean diameter parameter at the center: for unit Bergman speed divide by \(N\) (the geodesic is \(v\tanh(t/\sqrt N)\)). At any other point precompose with a ball automorphism \(\sigma\). The solution becomes \((u\circ\sigma)J_\sigma^{-1/N}\); the resulting density is \(\rho_u\circ\sigma\) since \(|J_\sigma|=((1-|\sigma|^2)/(1-|z|^2))^{N/2}\). The transformed map is still in the same family after affine normalization, and (1)--(2) apply anew. The density of every zero-free solution is strictly convex along every Bergman geodesic. This builds on the density method of [4]; the operator-norm trace bound (1) and the retained \(1/N\) root factor at every center make the smallness requirement dimension-free in \(a\).

*Remark (tighter rational constant).* Keeping the exact rational Cauchy bound \(2(4/3)^{3/2}<25/8\) (since \(256/27<625/64\)) in place of \(4\) gives \(C(a)\le 2(a^2+25a/8)\le 13/16\) for \(a\le 1/8\), whence \(y<23/16\) and \(1-C(a)-ay\ge 1/128>0\). The remainder of the proof is unchanged and yields \(\alpha_n\ge 1/(8\sqrt N)\); we keep \(1/(10\sqrt N)\) in Theorem 1 for simplicity, and neither constant is claimed to be sharp.

## 4. Why the zero-free qualification suffices

For \(0<s<1\) compare the Bergman lengths in \(sB\) and \(B\) at \(|z|=r<s\). The tangential length ratio is \(T=\sqrt{(1-r^2)/(s^2-r^2)}\); the radial length ratio is \(R=sT^2\ge T\). Thus the diagonal norm of a tensor of type \((1,2)\) increases by at most \(R/T^2=s\) in the smaller ball. Equivalently \(\|S_{F(s\,\cdot)}\|\le s\|S_F\|\), since dilation is projective. This check uses *both* input weights.

Choose the unique solution \(u\) with \(u(0)=1,\ du(0)=0\) (the projective system has arbitrary first jet). If it has a zero, let \(s<1\) be the least modulus of any zero, attained at \(s\xi\), \(|\xi|=1\). The function \(u(s\,\cdot)\) is a zero-free solution for the dilated map on the open ball. Its density has a critical point at zero, consequently a strict global minimum there by (2). But along \(t\xi\) as \(t\uparrow1\), \(|u(st\xi)|=O(1-t)\) by interior holomorphicity in the original ball. The density tends to zero, a contradiction. Thus the normalized solution is zero-free on all of \(B\).

For any center \(b\), apply this result to \(F\circ\sigma\), \(\sigma(0)=b\), then undo the transformation. This supplies a zero-free solution \(u_b\) whose density has its unique minimum at \(b\). If \(F(b)=F(c)\), \(b\ne c\), the quotient \(\rho_{u_b}/\rho_{u_c}=|\ell_b(F)/\ell_c(F)|\) is equal at \(b,c\); the two strict minimum inequalities give opposite conclusions. This proves the lower bound. It also explains why a zero-free bound alone cannot simply be applied directly to a solution already known to have two zeros.

The upper bound follows from [1,2] and the classical sharp nonunivalent disk examples [15,16]. Explicitly, put \(W=(1+z)/(1-z)\), \(f_t=(W^{it}-1)/(2it)\) for \(t>0\), using the right-half-plane logarithm. It is normalized, has nonzero derivative, and repeats on the real diameter since \(\log W\) runs through \(\mathbb R\). The classical norm is \(2(1+t^2)\), from \(Sf_t=2(1+t^2)/(1-z^2)^2\). The Roper--Suffridge lift has norm \((1+t^2)/\sqrt N\). The infimum of norms of noninjective maps is not achieved: a double point persists under \(F(s\,\cdot)\) for some \(s<1\), with strictly smaller norm since the infimum is positive. Thus the radius with the **closed** inequality is indeed a largest value.

### A non-Roper--Suffridge test of the upper scale

One can freeze the fiber lift instead of taking the square root of \(f_t'\). Put \(h=(1-z^2)^{-1/2}\) and \(G_t(z,z')=(f_t(z),h(z)z')\). This holomorphic local biholomorphism again has a double point on the axis. For \(t>0\) its fiber factor is not a constant multiple of \(\sqrt{f_t'}\). For any triangular map of this form put \(p=f''/f'\), \(q=h'/h\), \(Q=p-2q\), \(D=q'+q^2-pq\). Direct inversion of its triangular derivative gives
\[
 S(v,v)=Q\{v_1^2 e_1-2v_1v/N\}+D v_1^2(0,z').
\]
Here \(Q=2it/(1-z^2)\), \(D=(1-2itz)/(1-z^2)^2\). The last term at \(t=0\) is the strip tensor. In the rescaled metric \(g/N\), with \(\eta=1-|z|^2\) for the first coordinate and \(\tau=\eta-|z'|^2\), one has \(|dz_1|_*^2=\tau\eta\), \(|e_1|=\sqrt{\tau+|z|^2}/\tau\), and \(|(0,z')|=|z'|\sqrt\eta/\tau\). The three monomials \(v_1^2 e_1,v_1 v,v_1^2(0,z')\) thus have norm at most \(\eta,\eta,\eta^2\) respectively. Using \(\eta\le|1-z^2|\), triangle comparison with the strip gives
\[
 \sqrt N\|S_{G_t}\|\le 1+(4+4/N)t.
\]
In fact the scaled norm is at least 1: at \(z=0\) take \(v\) in direction \(e_1\) and let \(|z'|\uparrow1\); the normalized norm of the last term tends to 1, while that of the \(Q\) term tends to zero there. This is a different fiber ansatz attaining the *limiting scale*, not a strict improvement of the sharp known upper multiplier.

## 5. A product test for convexity

For \(b=3/5,\ c=8/5\), take the disk function \(f(0)=0,\ f'(0)=1,\ f''/f'=p(z)=c/(1-bz)\); explicitly \(f(z)=(1-bz)^{-5/3}-1\). The disk image is bounded and convex: \(\operatorname{Re}(1+zp)>0\) in the disk, since \(\min_{|z|=r}\operatorname{Re}(zp)=-cr/(1+br)>-1\). The classical analytic criterion for disk convexity applies. Consider the zero-power product extension \(F(z,z')=(f(z),z')\) (cf. the general extension framework of [20]), a biholomorphism onto the ball bundle with radius \(R(w)=\sqrt{1-|f^{-1}(w)|^2}\) above \(w\in f(\mathbb D)\). This image is a convex subset of \(\mathbb C^n\cong\mathbb R^{2n}\) if \(R\) is real-concave, by the triangle inequality. The disk convexity of \(f\) alone is not enough.

Set \(z=f^{-1}(w)\), \(r=|z|\). Along any real affine line \(w=w_0+t d\) with \(d\ne 0\), let \(u=z'(t)\ne 0\); then \(z''=-p(z)u^2\). Differentiation gives
\[
 -R R''=|u|^2+(\operatorname{Re}\bar z u)^2/(1-r^2)-\operatorname{Re}(\bar z p(z)u^2).
\]
At \(r=0\) we have \(-R R''=|u|^2>0\) directly for every \(u\ne 0\), so the real Hessian of \(R\) is strictly negative definite at the origin. For \(0<r<1\), writing \(u/|u|=(z/r)e^{i\theta}\), positive semidefiniteness of \(-R D^2 R\) (i.e., real concavity of \(R\)) for every \(\theta\) is equivalent to \(|zp-A|\le1+A\), \(A=r^2/[2(1-r^2)]\), and equivalently
\[
 (1-r^2)|zp|^2-r^2\operatorname{Re}(zp)\le1; \tag{3}
\]
strict inequality in (3) is equivalent to strict positive definiteness of \(-R D^2 R\) (strict concavity of \(R\)). After (3) is multiplied by \(|1-bz|^2\), its slack \(1+(b^2-c^2)r^2+(c^2-bc)r^4+(cr^2-2b)\operatorname{Re}z\) is affine in \(x=\operatorname{Re}z\) at fixed \(r\), so it suffices to check the endpoints \(x=\pm r\), where it factors as
\[
 (1-bx+cx)\big[1-bx-cx(1-r^2)\big].
\]
At \(x=-r\), since \(c=1+b\), the first factor is \(1-r>0\) and the second factor is \(1+r+c r(1-r^2)>0\). At \(x=+r\), the first factor is \(1+r>0\), and the second factor is \(1-(11r-8r^3)/5\): the squared maximum of \((11r-8r^3)/5\) on \([0,1]\) is \(1331/1350<1\), attained uniquely at \(r^2=11/24\), so the second factor is strictly positive on \((0,1)\). Hence strict inequality holds in (3) throughout \(0<r<1\); \(R\) is strictly concave on \(f(\mathbb D)\), and \(F\in K(B)\).

By the product-mapping Schwarzian jet formulas already listed in [1] (`Survey_Sf_SCV.tex`, lines 410--415), on the first axis \(S(e_1,e_1)=p(z)(1-2/N)e_1\). At \(z=1/3\) the radial metric length is \(\sqrt N/(1-r^2)\); therefore \(\sqrt N\|S\|\ge(1-2/N)(1-r^2)p(r)=16(n-1)/(9N)\). The trace subtraction and radial metric are both necessary. This is a one-vector lower bound, not equality for this full tensor norm. The strip lower bound comes from [1,2,8,9]. Comparison is strict already at \(n=4\), with factor \(16/15\) (yielding \(\|S\|\ge 16/(15\sqrt 5)>1/\sqrt 5\)).

For completeness, following the convex norm-order strategy in [1] (`Survey_Sf_SCV.tex`, lines 688--696) and [5, Cor. 3.12], there is an elementary dimension-uniform upper estimate on the scaled norm. Normalize \(F(0)=0,\ DF(0)=I\). For each unit \(v\) the disk map
\[
 \zeta\longmapsto F^{-1}\big((F(\zeta v)+F(-\zeta v))/2\big)
\]
takes values in \(B\) by convexity. It vanishes to second order and its quadratic coefficient is \(D^2F(0)(v,v)/2\). The scalar Schwarz lemma after pairing with unit output covectors bounds the norm of that coefficient by 1. By polarization \(\|P(0)(v,\cdot)\|_{\rm op}\le2\), and \(|d\log J(0)v|=|\operatorname{tr}P(0)(v,\cdot)|\le2n\). In the normalized ball chart the tensor thus has diagonal Euclidean norm at most \(2+4n/N\). The normalized Koebe transform of a convex map still has convex image, so the pointwise estimate gives the global result. Notice that in dimension \(n=2\), the survey [1] (line 694) already gives the tighter explicit upper bound \((2+4(1.761)/3)/\sqrt 3 < 2.52\) (whereas the published 2006 version [5, Cor. 3.12] prints an extra \(\sqrt 2\) factor in its second term, so the two printed constants are distinct). Our uniform bound \(2+4n/N\) is not a proposed sharp upper constant.

## 6. Scope and prior results

To separate prior ingredients from what is new here: the trace contraction identity (with the sign of the divergence), the Jacobian-root equation, the product-extension Schwarzian jet coefficients, the Roper--Suffridge strip norm, and the convex norm-order upper bound strategy are already in [1,2,3,5,6,8,9,20]. The net-new contributions of this note are: (i) bounding the full matrices \(L^2\) and \(DH(0)\) in operator norm before dividing by \(n-1\) to obtain the dimension-free bound (1); (ii) retaining the \(1/N\) Jacobian-root factor at every recentered ball chart to establish \(\alpha_n\ge 1/(10\sqrt N)\) (and \(1/(8\sqrt N)\)) and hence the exact scale \(\alpha_n=\Theta(n^{-1/2})\); and (iii) certifying full real concavity of the bounded product map \(b=3/5, c=8/5\) and showing that its Bergman--Schwarzian norm strictly exceeds the Roper--Suffridge strip for every \(n\ge4\).

More broadly, [4] gives the small-norm density criterion with a sufficient \(n^{-3/2}\) scale; [3] gives the characteristic equation, not the dimension-normalized trace estimate (1); [6,7] concern comparison or Loewner criteria and do not assume precisely our recentered bounds. The RS theorem is exact within its own class [1,2,8]. Classical convexity and linearly invariant orders [9--12] are not statements about this extremal operator norm. Polydisk criteria and strip classifications at infinity [13,14] do not rule out bounded convex counterexamples in the ball. The prescribed pre-Schwarzian problem [17], pluriharmonic operators [18], and trace order of Jacobian-power extensions [19] have different unknowns. The results above decide the dimension exponent, not the exact univalence radius; they reject the strip as extremal in \(K(B^n)\) for \(n\ge4\), leaving \(n=2,3\) and the exact supremum \(M_n\) open.

## References

1. R. Hernández, *The Schwarzian derivative in several complex variables univalence and geometry*, 2026, [arXiv:2610.09133v1](https://arxiv.org/abs/2610.09133v1) (work DOI [10.48550/arXiv.2610.09133](https://doi.org/10.48550/arXiv.2610.09133)).
2. R. Hernández, *The Schwarzian Derivative for Convex Holomorphic Mappings in Several Complex Variables*, 2026, [arXiv:2604.12010v3](https://arxiv.org/abs/2604.12010v3) (work DOI [10.48550/arXiv.2604.12010](https://doi.org/10.48550/arXiv.2604.12010)).
3. M. Chuaqui and R. Hernández, *The order of a linearly invariant family in \(\mathbb C^n\)*, J. Math. Anal. Appl. 398(1) (2013), 372--379, [doi:10.1016/j.jmaa.2012.08.049](https://doi.org/10.1016/j.jmaa.2012.08.049) (preprint [arXiv:1206.0642v1](https://arxiv.org/abs/1206.0642v1)).
4. M. Chuaqui and R. Hernández, *Ahlfors--Weill extensions in several complex variables*, J. Reine Angew. Math. 698 (2015), 161--179, [doi:10.1515/crelle-2012-0098](https://doi.org/10.1515/crelle-2012-0098).
5. R. Hernández, *Schwarzian derivatives and a linearly invariant family in \(\mathbb C^n\)*, Pacific J. Math. 228(2) (2006), 201--218, [doi:10.2140/pjm.2006.228.201](https://doi.org/10.2140/pjm.2006.228.201).
6. R. Hernández Reyes, *Schwarzian derivatives and some criteria for univalence in \(\mathbb C^n\)*, Complex Var. Elliptic Equ. 52(5) (2007), 397--410, [doi:10.1080/17476930601159442](https://doi.org/10.1080/17476930601159442).
7. R. Hernández, *A criterion of univalence in \(\mathbb C^n\) in terms of the Schwarzian derivative*, Stud. Univ. Babeș-Bolyai Math. 67(2) (2022), 421--430, [doi:10.24193/subbmath.2022.2.16](https://doi.org/10.24193/subbmath.2022.2.16).
8. K. A. Roper and T. J. Suffridge, *Convex mappings on the unit ball of \(\mathbb C^n\)*, J. Anal. Math. 65(1) (1995), 333--347, [doi:10.1007/BF02788776](https://doi.org/10.1007/BF02788776).
9. M. Chuaqui, P. Duren and B. Osgood, *Schwarzian derivatives of convex mappings*, Ann. Acad. Sci. Fenn. Math. 36(2) (2011), 449--460, [doi:10.5186/aasfm.2011.3628](https://doi.org/10.5186/aasfm.2011.3628).
10. T. J. Suffridge, *Starlike and convex maps in Banach spaces*, Pacific J. Math. 46(2) (1973), 575--589, [doi:10.2140/pjm.1973.46.575](https://doi.org/10.2140/pjm.1973.46.575).
11. K. Kikuchi, *Starlike and convex mappings in several complex variables*, Pacific J. Math. 44(2) (1973), 569--580, [doi:10.2140/pjm.1973.44.569](https://doi.org/10.2140/pjm.1973.44.569).
12. J. A. Pfaltzgraff and T. J. Suffridge, *Linear invariance, order and convex maps in \(\mathbb C^n\)*, Complex Variables Theory Appl. 40(1) (1999), 35--50, [doi:10.1080/17476939908815207](https://doi.org/10.1080/17476939908815207).
13. M. Chuaqui and R. Hernández, *A condition for univalence in the polydisk*, Comput. Methods Funct. Theory 9(2) (2009), 443--454, [doi:10.1007/BF03321739](https://doi.org/10.1007/BF03321739).
14. F. Bracci and H. Gaussier, *A proof of the Muir--Suffridge conjecture for convex maps of the unit ball in \(\mathbb C^n\)*, Math. Ann. 372(1--2) (2018), 845--858, [doi:10.1007/s00208-017-1581-8](https://doi.org/10.1007/s00208-017-1581-8) (preprint [arXiv:1701.05836](https://arxiv.org/abs/1701.05836)).
15. Z. Nehari, *The Schwarzian derivative and schlicht functions*, Bull. Amer. Math. Soc. 55(6) (1949), 545--551, [doi:10.1090/S0002-9904-1949-09241-8](https://doi.org/10.1090/S0002-9904-1949-09241-8).
16. E. Hille, *Remarks on a paper by Zeev Nehari*, Bull. Amer. Math. Soc. 55(6) (1949), 552--553, [doi:10.1090/S0002-9904-1949-09243-1](https://doi.org/10.1090/S0002-9904-1949-09243-1).
17. R. Hernández, *Prescribing the preSchwarzian in several complex variables*, Ann. Acad. Sci. Fenn. Math. 36(1) (2011), 331--340, [doi:10.5186/aasfm.2011.3621](https://doi.org/10.5186/aasfm.2011.3621) (preprint [arXiv:1006.3526](https://arxiv.org/abs/1006.3526)).
18. I. Efraimidis, Á. Ferrada-Salas, R. Hernández and R. Vargas, *Schwarzian derivatives for pluriharmonic mappings*, J. Math. Anal. Appl. 495(1) (2021), 124716, [doi:10.1016/j.jmaa.2020.124716](https://doi.org/10.1016/j.jmaa.2020.124716) (preprint [arXiv:1912.12619](https://arxiv.org/abs/1912.12619)).
19. J. R. Muir, Jr., *Linear invariance and extension operators of Pfaltzgraff--Suffridge type*, Stud. Univ. Babeș-Bolyai Math. 67(2) (2022), 295--308, [doi:10.24193/subbmath.2022.2.06](https://doi.org/10.24193/subbmath.2022.2.06).
20. I. Graham, H. Hamada, G. Kohr and T. J. Suffridge, *Extension operators for locally univalent mappings*, Michigan Math. J. 50(1) (2002), 37--56, [doi:10.1307/mmj/1022636749](https://doi.org/10.1307/mmj/1022636749).

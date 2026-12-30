# Branch variations and the sharp gradient inequality for spherical H-bubbles

## Abstract

Every degenerate finite-energy spherical bubble of the constant mean curvature system has gradient exponent \(2/3\) in the energy topology, regardless of its ramification orders. A meromorphic vector field with a single simple pole is not a source automorphism, but pushes forward to a genuine rational-map variation at a ramification point. Its pairing with two normal Jacobi fields is a point evaluation. These evaluations jointly separate the extra kernel and control the moduli derivative of a reduced energy. We obtain a matching distance and residual estimate and an explicit sharp perturbation. There is no quartic-leading case for the full local gradient inequality.

## Statement and context

Use the energy on the oriented sphere written in a conformal plane chart as
\[
 E(u)=\tfrac12\int|\nabla u|^2+\tfrac23\int u\cdot(u_x\times u_y).
\]
Unspecified plane integrals use \(dx\,dy\). Let \(X=H^1(S^2;\mathbb R^3)/\mathbb R^3\) have the Dirichlet norm and \(X^*\) its dual norm. Translation-invariant quantities may equivalently be evaluated on representatives. A bubble is a nonconstant critical point. Write \(M\) for its local manifold of same-degree bubbles, modulo translations.

Immediately after exhibiting their degenerate degree-three example in [1, Corollary 6] (v1 Corollary 1.6), Guerra, Lamy and Zemas raise the question of proving optimal Łojasiewicz inequalities for degenerate bubbles [1, p. 274]. Independently, in a conference abstract dated 29 September 2024 [3], Zemas announced ongoing joint work with Guerra and Lamy aiming at optimal Łojasiewicz-type stability estimates in a neighborhood of any single bubble. That abstract does not state a numerical exponent, a functional norm, a squared-distance estimate, arbitrary ramification, or a proof, and the 2025 published article [1] retains the problem as open. The present note does not claim priority of the program announcement; it supplies an explicit sharp theorem, the localized one-pole mixed third variation, and a complete self-contained proof.

**Theorem.** At each degenerate bubble \(\omega\) there are \(C,\epsilon>0\) such that whenever \(\|u-\omega\|_X<\epsilon\),
\[
 |E(u)-E(\omega)|^{2/3}\le C\|E'(u)\|_{X^*},\qquad
 \operatorname{dist}_X(u,M)^2\le C\|E'(u)\|_{X^*}.
\]
The powers \(2/3\) and \(2\), respectively, cannot be decreased. After eliminating the invertible directions the first nonzero homogeneous term of the energy at \(\omega\) is cubic. At nondegenerate bubbles the optimal powers are \(1/2\) and \(1\). The constants are local; no uniformity at the boundary of rational-map space is asserted.

This is a gradient inequality at a saddle, not a lower bound for a positive variational deficit (cf. the sharp quartic positive-deficit inequalities at optimizers in Frank [4] and Frank–Peteranderl [5]).

## The normal kernel

After translation write \(\omega=\pi\circ\phi\), where \(\pi\) is inverse stereographic projection and \(\phi=P/Q\) has degree \(k\). Use the classification and kernel description of Guerra, Lamy and Zemas [1, Theorems 2, 4 and 11, Proposition 9] (in v1: Theorems 1.2, 1.4 and 2.5, Proposition 2.3). In a conformal chart put \(\rho=|\nabla\omega|^2\), the coefficient of a density. Normal Jacobi fields are \(f\omega\) where \(f\) is a real smooth solution of \(\Delta f+\rho f=0\). The three scalar functions \(\ell=b\cdot\omega\) account for the overlap with the tangent to the bubble family modulo translations: the tangential projection of a translation is a conformal target variation. The remaining tangential Jacobi fields are rational-map variations. Choose a linear complement \(Z_0\) to those three functions in the scalar solution space. Thus \(Z=\{[f\omega]:f\in Z_0\}\) complements \(T_\omega M\) in \(\ker E''(\omega)\).

In a chart with all \(n\) distinct branch points \(p_j\) finite, rotate the target first if necessary so that infinity is not a branch value, and put \(D=\prod_j(z-p_j)\). The meromorphic quadratic differential with coefficient
\[
 h_f=f_{zz}-(\log|\omega_z|^2)_z f_z
\]
has at most simple poles at these points. Modulo the three linear functions the map \(f\mapsto h_f\) identifies the real extra kernel with the underlying real space of polynomials \(R\) satisfying
\[
 h_f=R/D,\quad \deg R\le n-4,\quad
 \operatorname{Res}_{p_j}\big((h_f/\phi')\,dz\big)=0\quad\text{for all }j.
\]
These are results of [1] based on Montiel–Ros and Ejiri–Kotani. Both linear spaces include zero. If \(r_j\) is the local mapping degree minus one, then \(|\omega_z|^2=|z-p_j|^{2r_j}b(z)\) with \(b\) smooth and positive. It follows that
\[
 -r_j f_z(p_j)=\operatorname{Res}_{p_j}(h_f\,dz)=R(p_j)/D'(p_j).              \tag{1}
\]
This residue denotes the local simple-pole coefficient in the chosen chart; it is not the zero-period condition above. The jets do not change on adding a linear function of \(\omega\). If all vanish, the quadratic differential is holomorphic on the sphere, hence zero. Thus the jets separate \(Z_0\).

## A localized mixed third variation

Given \(p=p_j\) and \(a\in\mathbb C\), let the real field \(V\) have complex coordinate velocity \(H=a/(z-p)\); it is regular at infinity. Although \(V\) is singular at \(p\), \(d\phi(V)\) is a holomorphic section of \(\phi^*T\mathbb{CP}^1\), because \(d\phi\) vanishes there. This also holds at an infinite branch value by taking a regular target chart. Every such section is a rational-map tangent: the map on polynomial pairs of degree at most \(k\), \((A,B)\mapsto AQ-PB\), has kernel \(\mathbb C(P,Q)\) by coprimality and the degree bound, and hence is onto the sections of \(\mathcal O(2k)\). The affine tangent is \((AQ-PB)/Q^2\). Small real \(s\) in \((P+sA)/(Q+sB)\) give maps of degree \(k\), by openness of the nonzero homogeneous resultant. Write \(T_{p,a}=d\omega(V)\) for the resulting smooth real tangent. We never apply a singular reparametrization to a map.

Write \(C_3=E'''(\omega)\). For real scalar Jacobi fields \(f,g\),
\[
 C_3(T_{p,a},f\omega,g\omega)=8\pi\operatorname{Re}\big(a f_z(p)g_z(p)\big). \tag{2}
\]
Indeed the Hessian on normal variations is \(\int\nabla f\cdot\nabla g-\int\rho fg\). This follows by polarizing the expansion of \(E((1+t f)\omega)\), using \(\omega_x\times\omega_y=-\rho\omega/2\). Differentiate the normal Hessian along the rational-map curve with velocity \(T_{p,a}\). Derivatives of the two test fields contribute zero because their initial values lie in the full kernel. Off \(p\), the derivative of the density is \(\operatorname{div}(\rho V)\): locally the first-order variation is precomposition with the holomorphic flow of \(V\). This identity extends distributionally across \(p\) since \(\rho V=O(|z-p|^{2r_j-1})\) has vanishing boundary flux. For \(f=g\),
\[
 -\int f^2\operatorname{div}(\rho V)
 =4\operatorname{Re}\int \rho f H f_z
 =-8\operatorname{Re}\int H\partial_{\bar z}(f_z^2)
 =8\pi\operatorname{Re}(a f_z(p)^2).
\]
Here \(4f_{z\bar z}=-\rho f\), \(\partial_{\bar z}(1/(z-p))=\pi\delta_p\), and smoothness at infinity precludes a boundary term. Polarization proves (2). Kalvin and Kokotov [2, arXiv:1612.08660, Lemma 6 and (4.2)–(4.5)] give a related eigenvalue-group boundary variation for simple conical branch points. Our one-pole test acts in the rational-map family at arbitrary ramification.

By (1)–(2) the maximum of the absolute diagonal pairings with \(v=f\omega\in Z\), over \(a=1,i\) and all \(p_j\), is at least \(c\|v\|^2\). The two tests detect the real and imaginary parts of \(f_z(p_j)^2\); use compactness of the unit sphere in \(Z\). For actual symmetry generators \(S\) one has \(C_3(S,v,v)=0\) on the kernel: differentiate invariance of the Hessian under the group action (test-field derivatives pair to zero). Thus the test descends modulo source Möbius transformations and target rigid motions; it is essential to retain the *other* rational-map tangents.

## Reduction and estimate

The volume is a continuous cubic polynomial on \(X\) by the compensated Jacobian estimate (Wente's estimate; see [1, Section 1]); hence \(E\) is real analytic. Its Dirichlet-Riesz Hessian is identity plus compact: the remaining first-order term with smooth coefficients maps \(H^1\) continuously to \(L^2\), then compactly to \(H^{-1}\), with constants removed. Its self-adjoint realization is therefore invertible on the orthogonal complement \(Y\) of its kernel.

Let \(s\mapsto m(s)\) parametrize the local rational-map family, \(m(0)=\omega\). Use the chart \(u=m(s)+v+y\) with \(v\in Z,\ y\in Y\); its derivative at zero is an isomorphism. The implicit function theorem solves \(D_yE=0\) as \(y=\eta(s,v)\); \(\eta(s,0)=0,\ D\eta(0,0)=0\). Put \(F(s,v)=E(m(s)+v+\eta(s,v))-E(\omega)\). Since \(m(s)\) is critical with constant energy, \(F(s,0)=0,\ D_vF(s,0)=0\). The Hessian of \(F\) at the origin vanishes, and its third derivative is the restriction of \(C_3\) under the linear identification: all other terms from the chain rule contain \(E'\) or a Hessian paired with a kernel vector.

Let \(A(s)=D_v^2F(s,0)\); it need not vanish away from the origin. In the finite-dimensional moduli dual, (2) gives \(\|D_sA(0)[v,v]\|\ge c\|v\|^2\). Operator-norm continuity preserves this estimate with half its constant for all small \(s\). Taylor expansion only in \(v\), uniformly for small \(s\), gives
\[
 D_sF(s,v)=\tfrac12D_sA(s)[v,v]+O(\|v\|^3),\qquad
 F(s,v)-\tfrac12 D_vF(s,v)[v]=O(\|v\|^3).
\]
Therefore \(\|v\|^2\le C\|DF\|\) and \(|F|\le C\|DF\|^{3/2}\). A nonzero cubic without uniform directional control would not suffice.

Write \(w=y-\eta(s,v)\), \(G=\|E'(u)\|_{X^*}\). Uniform operator-norm closeness of \(D_y^2E\) to its invertible value at zero and integration on the \(w\)-segment give \(\|w\|\le CG\), without requiring a positive Hessian. Bounded chart and second derivatives give \(\|DF\|\le CG\) and \(|E(u)-E(\omega)-F|\le C\|w\|^2\); the latter uses stationarity on the graph. Since \(\eta(s,0)=0\), \(\operatorname{dist}(u,M)\le C(\|v\|+\|w\|)\). Shrinking the neighborhood proves both estimates. When \(Z=0\) the same argument gives the quadratic energy and linear distance estimates, sharp on a line in a Hessian direction with nonzero quadratic form.

## Sharpness and exact example

For \(0\ne v=f\omega\in Z\) choose \(T=T_{p,a}\) with \(C_3(T,v,v)\ne0\). For every kernel vector \(b\), \(C_3(T,T,b)=0\) by twice differentiating the critical equation along the bubble curve and testing against \(b\). One of \(b=v+T,\ v-T\) has nonzero cubic: their cubics differ by \(6C_3(T,v,v)\). On the line \(u_t=\omega+t b\) one has exactly
\[
 E(u_t)-E(\omega)=t^3 C_3(b,b,b)/6,\qquad E'(u_t)=2t^2 b_x\times b_y .
\]
The residual coefficient is nonzero by pairing with \(b\); the distance to \(M\) is comparable to \(|t|\) by transversality. This proves both optimalities. Alternatively, there is a unique \(c\in\mathbb R\) for which \(b=v+cT\) has zero cubic. Its line has exactly constant energy and positive distance to \(M\) for small nonzero \(t\): no absolute energy-gap lower bound by a positive power of distance holds.

For comparison, in the *linear* kernel chart with orthogonal range projection \(P_Y\), the quartic term along \(b\) is
\[
 -\tfrac18\langle q,L_Y^{-1}q\rangle,\qquad q=P_Y C_3(b,b,\cdot)^\sharp ,
\]
where \(L\) is the Dirichlet-Riesz Hessian and \(\sharp\) denotes Riesz representation. Indeed \(\eta(tb)=-t^2 L_Y^{-1}q/2+O(t^3)\); substituting in the exact cubic energy gives the formula. It need not serve as a coercivity criterion here. For a rational-family tangent \(b=T=m'(0)\) this integral is exactly zero: twice differentiating \(E'(m(s))=0\) gives \(q=-L m''(0)\); testing the third derivative of the equation against \(T\) gives \(3C_3(T,T,m''(0))=0\) since \(LT=0\) and \(D^4 E=0\). Thus \(\langle q,L_Y^{-1}q\rangle=E''(\omega)[m''(0),m''(0)]=-C_3(T,T,m''(0))=0\). This reduced quartic must be distinguished from the quartic of a specified trial curve.

For an explicit example we use the degenerate degree-three bubble of Guerra, Lamy and Zemas [1, Corollary 6] (v1 Corollary 1.6), \(\phi=z^2+2/z\), branched at the cube roots of unity and infinity, and construct an explicit rational Jacobi field, rational variation path, and sharp cubic coefficient. Set \(d=z^3-1\), so \(\phi'=2d/z^2\). In this chart \(h=i/d\) is admissible; under \(w=1/z\) the quadratic differential \(h\,dz^2=i\,dw^2/[w(1-w^3)]\) has only a simple pole at \(w=0\). The three components of the Weierstrass integrand \((h/\phi')\big((1-\phi^2)/2,\,i(1+\phi^2)/2,\,\phi\big)\,dz\) admit global single-valued rational primitives via \(J_j'=\phi^j h/\phi'\) (\(j=0,1,2\)):
\[
 J_0=-\frac{i}{6d},\qquad J_1=-\frac{iz^2}{2d},\qquad J_2=\frac{i}{2}\left(z-\frac{3z}{d}\right).
\]
This directly verifies vanishing of all vector periods, including at the infinite branch point, without transporting a scalar residue across a target pole. Setting
\[
 X=\big(\operatorname{Re}(J_0-J_2),\;\operatorname{Re}(i(J_0+J_2)),\;2\operatorname{Re} J_1\big),\qquad f=X\cdot\omega ,
\]
ensures \(X_z=(h/\phi')\big((1-\phi^2)/2,\,i(1+\phi^2)/2,\,\phi\big)\), \(X_z\cdot\omega=0\), and \(X_z\cdot\omega_z=h\). Writing \(w=\bar z\), this yields the explicit real rational Jacobi field
\[
 f(z)=\frac{i(z-w)(3w^2z^2-6w-6z-1)}
 {3\{(z^3+2)(w^3+2)+wz\}} ,
\]
which extends smoothly across infinity (multiplying numerator and denominator by \(|z|^{-6}\)) and satisfies \(4 f_{z\bar z}+\rho f=0\), \(h_f=i/d\), and \(f(\bar z)=-f(z)\). At \(p=1\), (1) gives \(f_z(1)=-i/3\). For \(a=1\) take
\[
 \phi_s=\frac{z^3+2+s(-z^2+2z+2)}{z-s},\qquad T=\left.\frac d{ds}\right|_0\pi(\phi_s).
\]
Oddness gives \(\int\rho f^3=0\); the pure cubic of \(f\omega\) vanishes. Thus \(b=T+f\omega\) has line-energy coefficient \(-4\pi/9\), with zero quartic coefficient. A distinct two-scale family illustrates why a quartic along one path is not the optimal exponent. Put \(\omega_s=\pi(\phi_s)\), \(u_t=(1+t f)\omega_{t^2}\). Since every \(\rho_s\) is even under conjugation, the exact radial expansion gives
\[
 E(u_t)-E(\omega)=\tfrac12t^2\big(\|\nabla f\|_2^2-\int\rho_{t^2} f^2\big)
                =-(4\pi/9)t^4+O(t^6)
\]
by (2). No quartic on a slice obtained by freezing the shape moduli determines the full gradient inequality.

## References

1. A. Guerra, X. Lamy and K. Zemas, On the existence of degenerate solutions of the two-dimensional H-system, *Comptes Rendus. Mathématique* **363** (2025), 271–281. DOI: 10.5802/crmath.731. arXiv:2409.18068v1.
2. V. Kalvin and A. Kokotov, Metrics of constant positive curvature with conical singularities, Hurwitz spaces, and determinants of Laplacians, *International Mathematics Research Notices (IMRN)* **2019** (2019), no. 10, 3242–3264. DOI: 10.1093/imrn/rnx224. arXiv:1612.08660.
3. K. Zemas, Stability of the Möbius group and simple bubbles of the (2-dim) H-system, abstract for the 16th Panhellenic Geometry Conference, National and Kapodistrian University of Athens, 29 September 2024, contribution 837 (`https://conferences.uoa.gr/event/78/contributions/837/`).
4. R. L. Frank, Degenerate stability of some Sobolev inequalities, *Annales de l'Institut Henri Poincaré C, Analyse non linéaire* **39** (2022), no. 6, 1459–1484. DOI: 10.4171/AIHPC/35.
5. R. L. Frank and J. W. Peteranderl, Degenerate stability of the Caffarelli–Kohn–Nirenberg inequality along the Felli–Schneider curve, *Calculus of Variations and Partial Differential Equations* **63** (2024), article 44. DOI: 10.1007/s00526-023-02641-0.

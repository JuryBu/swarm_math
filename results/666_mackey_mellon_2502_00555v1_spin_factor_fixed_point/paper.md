# A closed-ball fixed point for each automorphism of a spin factor

## Abstract

Every biholomorphic automorphism of an infinite-dimensional spin-factor ball fixes a point of its norm closure. Separability is not required. Instead of taking weak limits in the Lie ball, we apply the classical invariant-plane argument for an indefinite orthogonal transformation to a weakly compact ball of real two-column contractions. The resulting plane is not always a point of the closed Lie ball. Nevertheless its restricted form, of rank two, one, or zero, supplies a fixed complex isotropic line in the correct affine chart. This gives an affirmative answer to the question of Mackey and Mellon as a consequence of classical structures.

The distinction between a single transformation and a specified continuous semigroup is relevant here. Stachó [7, Theorem 6.8; 8, Theorem 4.9] treats common fixed points for strongly continuous one-parameter semigroups. A given automorphism is not supplied with such a semigroup. Our argument uses only the one orthogonal lift and does not invoke weak continuity of nonlinear spin-ball automorphisms. We use neither an embedding in a continuous semigroup nor weak-star continuity of the original transvection; the weak-star Schauder observation following (5.1'') of Stachó [7] does not apply to infinite-dimensional spin factors (indeed, for an orthonormal sequence \(e_n\perp e\) in \(E\) and \(0<\rho<1\), \(z_n=\rho e_n\rightharpoonup 0\) weakly and weak-star by reflexivity, yet \(g_{te}(z_n)\rightharpoonup [t+(1-t^2)t\rho^2/(1+t^2\rho^2)]e\ne te=g_{te}(0)\)). For finite-dimensional Cartan domains of type IV, the projective model and closed fixed loci were studied by De Fabritiis [9]; Brouwer's fixed-point theorem supplies existence there, whereas the infinite-dimensional spin ball need not be weakly acted on continuously.

## 1. The closed chart

Let \(E\) be a real Hilbert space, \(H=E_{\mathbb C}\), and let \(j\) denote conjugation. All spin factors in question have this form, taking \(E=\operatorname{Fix}j\). Write \(h(z)=\langle z,z\rangle\) for the squared Hilbert norm (inner product linear in the first variable) and \(q(z)=\langle z,jz\rangle\). The triple product and norm are
\[
 \{x,y,z\}=\langle x,y\rangle z+\langle z,y\rangle x-\langle x,jz\rangle jy,
 \qquad N(z)^2=h(z)+\sqrt{h(z)^2-|q(z)|^2}.
\]
Let \(B=\{N<1\}\). The two nonnegative roots of \(X^2-2hX+|q|^2=0\) have maximum \(N^2\). Consequently
\[
 z\in\overline B\quad\Longleftrightarrow\quad |q(z)|\le1,\quad 2h(z)\le1+|q(z)|^2. \tag{1}
\]
Indeed the second test puts 1 outside or at the ends of the interval between the roots; if both roots are at least 1, their product is at most 1 only when both equal 1. Strict tests characterize the interior.

On \(V=\mathbb R^2\oplus E\) put \(b((u,v,x),(u',v',x'))=uu'+vv'-(x,x')_E\), extended complex bilinearly. Write \(\bar w\) for real conjugation on \(V_{\mathbb C}\), and \(d=u-iv,\ c=u+iv\) for \(w=(u,v,x)\). The projective chart
\[
 W(z)=\big((1+q(z))/2,\ i(1-q(z))/2,\ z\big) \tag{2}
\]
satisfies \(b(W,W)=0,\ d(W)=1\). Conversely every isotropic vector with \(d\ne0\) gives \([w]=[W(x/d)]\), since \(dc=q(x)\). For \(p:V\to\mathbb R^2\) the first-coordinate projection let \(\Delta(w)=\det(p\Re w,p\Im w)\), with the projected vectors as columns. Then
\[
 4\Delta(w)=|d|^2-|c|^2,\qquad
 b(w,\bar w)=(|d|^2+|c|^2)/2-h(x). \tag{3}
\]
Hence (1) identifies the closed ball with the nonzero complex isotropic lines satisfying \(b(w,\bar w)\ge0,\ \Delta(w)\ge0\). Indeed these imply \(d\ne0\): otherwise \(c=0\) and \(h(x)=0\). Their strict counterparts describe \(B\). All signs are independent of representative.

For an interior line, \(\Re w,\Im w\) are orthogonal for \(b\), have equal positive squared length, and project to a positively oriented basis of \(\mathbb R^2\). Their plane is the graph of a strict contraction \(X:\mathbb R^2\to E\): positivity gives strict contraction on each nonzero vector, and the unit circle is compact. Conversely the oriented \(b\)-orthonormal bases \(a_1,a_2\) of any such graph yield the same line \([a_1+ia_2]\), choosing orientation by \(p\). This concerns interior lines only. Equating arbitrary boundary graphs with single boundary points would be incorrect.

## 2. The orthogonal action

Call a bounded invertible real \(b\)-isometry \(L\) positive-oriented if it preserves the above orientation of positive planes. Equivalently, writing it in blocks \(L=(A,B_0;C,D)\) for \(\mathbb R^2\oplus E\), it has \(\det A>0\). In fact, for every contraction \(X\) the map \(A+B_0X\) is nonsingular: no nonzero vector of the nonnegative graph can be sent into the negative definite subspace \(0\oplus E\). Its determinant therefore has constant sign along \(sX,\ 0\le s\le1\). In particular an oriented isometry preserves the open chart component. The induced map \(z\mapsto p_E LW(z)/d(LW(z))\) is holomorphic on \(B\), as is its inverse.

Every \(g\in\operatorname{Aut}(B)\) is obtained in this way. This is the classical orthogonal realization of the Lie ball [2,3]; here are details showing coverage even for arbitrary Hilbert dimension. Given \(g(0)\), its positive graph has a \(b\)-orthonormal basis oriented by \(p\). The graph and the coordinate plane lie in the finite subspace \(\mathbb R^2\oplus\operatorname{ran}X\); their orthogonal complements there are negative definite of the same dimension. Send the coordinate basis to the chosen basis and an orthonormal complement basis to another, extending by the identity on \((\operatorname{ran}X)^\perp\subset E\). The resulting oriented isometry \(L_0\) takes \([W(0)]\) to \([W(g(0))]\). After composing with its inverse the automorphism fixes 0 and hence is a surjective complex linear spin-norm isometry. Indeed Schwarz's lemma on scalar slices gives that the derivative at zero and its inverse are contractions. After stripping off this linear isometry, a first nonlinear homogeneous Taylor term of degree \(m\) would occur in the \(k\)-th iterate with coefficient \(k\) times that term, contradicting the uniform Cauchy estimates on a smaller ball. By the spin-factor isometry theorem [1, pp. 196–197], the remaining map is \(e^{i\theta}O\), where \(O\) is the complexification of a surjective real orthogonal operator on \(E\). It is induced by the block diagonal \((R_\theta,O)\), with \(R_\theta\) the ordinary rotation: \(d(R_\theta p)=e^{-i\theta}d(p)\). Composition gives the required lift \(L\).

For completeness, the cited classification can also be seen directly. The extreme points of \(\overline B\) are precisely \(e^{i\phi}e\), \(e\in E\) a real unit vector. Such points are extreme because \(h^{1/2}\le N\) and the Hilbert unit ball is strictly convex. Conversely multiply a spin unit vector by a phase so that its real and imaginary parts \(x,y\) are orthogonal (diagonalize the real two-by-two Gram matrix by a rotation). Then \(N(x+iy)=\|x\|+\|y\|\) by the norm formula. If both are nonzero this is a nontrivial convex combination of \(x/\|x\|\) and \(iy/\|y\|\). A surjective complex linear spin isometry thus sends each real unit vector to a phase times a real unit vector. For independent real vectors \(e,f\), the real directions of their images are independent (the images are even complex-linearly independent). Since the image of \(e+f\) must also be real up to phase, both coefficients have the same phase modulo \(\pi\); the same conclusion for collinear vectors is immediate. Removing one phase therefore leaves a real isometry on \(E\), onto because its complexification is bijective. This proves the classification used above.

The action agrees with the norm-continuous extension of \(g\) to \(\overline B\). Indeed \([LW(rz)]\), \(r\uparrow1\), tends to \([LW(z)]\). For the limit both inequalities in (3) remain non-strict by continuity; invertibility excludes \(LW(z)=0\), so the denominator is nonzero. Thus a projective fixed point on this closed chart is precisely a fixed point of the continuous extension, not of a different compactification.

## 3. An invariant plane and its isotropic line

**Invariant-plane lemma (the finite-index graph argument).** Every bounded invertible real \(b\)-isometry \(L\) leaves invariant a nonnegative real plane \(P\) of dimension two.

**Proof.** In the operator ball \(K=\{X:\mathbb R^2\to E:\|X\|\le1\}\) give the columns the product weak topology. The ball is a closed subset of the product of two weakly compact Hilbert balls: each condition \(\|Xu\|\le\|u\|\) is weakly closed. Thus \(K\) is a nonempty compact convex subset of a real locally convex space. The graph transform
\[
    F(X)=(C+DX)(A+B_0X)^{-1} \tag{4}
\]
takes values in \(K\), by preservation of nonnegativity and the nonsingularity already shown. It is weakly continuous: the finitely many entries of \(B_0X\) are weakly continuous, so the inverse matrix varies continuously at every \(X\); testing the output columns against a fixed vector of \(E\) gives finite sums of products of continuous scalars. Schauder–Tychonoff supplies a fixed contraction. Equality of its graph and its image gives \(LP=P\). This is the real, index-two case of the classical invariant-semidefinite-subspace argument [4,5]. \(\square\)

**Theorem.** Every biholomorphic automorphism of \(B\) has a fixed point in \(\overline B\).

**Proof.** Choose its positive-oriented lift \(L\) and the invariant graph \(P\). The restriction \(S=L|_P\) is an automorphism of the real plane, orientation preserving because its projected matrix is \(A+B_0X\) with positive determinant. Examine the rank of \(b|_P\).

* Rank two. On the positive definite plane \(S\) is a rotation in a positively oriented orthonormal basis \(e,f\). Thus \(\mathbb C(e+if)\) is invariant, even for \(S=\pm I\). It is isotropic, has positive Hermitian square and positive projected orientation, hence gives a point of \(B\).
* Rank one. The real radical is one-dimensional and \(S\)-invariant. Its nonzero generator \(v\) has \(b(v,v)=0\). The complex line \(\mathbb Cv\) satisfies both inequalities of (3) with equality, and is fixed. Its point is on the norm boundary.
* Rank zero. Every vector of \(P_{\mathbb C}\) is both bilinearly and Hermitian null. If \(S\) has a real eigenline use its complexification as before. Otherwise choose one of its two conjugate eigenlines. For a nonreal eigenvalue the real and imaginary parts of an eigenvector are independent, and their projections are independent because \(P\) is a graph. Conjugation reverses their orientation. Exactly one choice therefore has \(\Delta>0\), giving a fixed point of \(\partial B\) by (1)–(3).

These cases exhaust the possibilities, with no assumption on the translation, its rank, the scalar phase of the linear part, or the spectrum of the underlying orthogonal operator. \(\square\)

## 4. An infinite shift check

We first reproduce the orthogonal-orbit construction of Mackey–Mellon [6, proof of Theorem 4.6 in arXiv v1], specialized to a bilateral shift and \(je=e\); direct substitution here does not assume that a radial weak fixed point is zero. The genuinely different test below uses a nonreal phase.

For \(e\in E\) of norm one and \(0<t<1\), the real boost mixing the first time coordinate \(u\) with the \(e\)-component of \(x\) has diagonal coefficient \((1+t^2)/(1-t^2)\) and off-diagonal coefficient \(2t/(1-t^2)\). In (2) it induces the usual transvection
\[
 g_{te}(z)=te+(1-t^2)\frac{z+tq(z)e}{1+2t\langle z,e\rangle+t^2q(z)}.
\]
Let \(U\) be the bilateral shift on \(\ell^2(\mathbb Z;\mathbb R)\) and \(e=e_0\), and consider the automorphism \(U\circ g_{te}\). Set \(r=(1-t^2)/(1+t^2),\ s=2t/(1+t^2)\).
Then \(z=s\sum_{k\ge1}r^{k-1}U^ke\) is real, has squared norm \(s^2/(1-r^2)=1\), and is orthogonal to \(e\). The fixed-point equation \((U\circ g_{te})(z)=z\) reduces to \(z=rUz+sUe\), which this series (from [6, Theorem 4.6]) satisfies. Thus the lack of point spectrum of a shift does not remove the boundary point of its translated action. The theorem also applies to an arbitrary phase times a shift, or to any orthogonal multiplication operator; in those cases the fixed point is not asserted to have this particular series. There is no implication that arbitrary nonlinear holomorphic self-maps have a fixed point, or that all radial weak limits are fixed.


### A phase-twisted shift and a mixed boundary point

Here is a less degenerate test of the component choice. Take the same shift and let the scalar phase be \(\lambda=e^{i\theta}\), with \(\sin\theta\ne0\). Write \(c_0=(1+t^2)/(1-t^2)\), \(s_0=2t/(1-t^2)\), \(A=R_\theta\operatorname{diag}(c_0,1)\) and \(\ell=(1,0)\). The lift is the boost followed by \((R_\theta,U)\). Look for a graph \(X:\mathbb R^2\to E\) supported on the positive indices, so that its zeroth coordinate vanishes. On this graph the two coordinate projections of the lifted action are \(A\) and \(s_0e_1\ell+UX\). All eigenvalues of \(A\) have modulus greater than one: \(A^*A=\operatorname{diag}(c_0^2,1)\ge I\), and a unit-modulus eigenvector would have vanishing first coordinate, impossible when \(\sin\theta\ne0\). Thus \(A^{-n}\) decays exponentially up to a polynomial factor, and
\[
 Xu=s_0\sum_{n=1}^\infty e_n\,\ell A^{-n}u
 \quad\text{satisfies}\quad XA=s_0e_1\ell+UX .
\]
Since \(s_0^2\ell^*\ell=A^*A-I\), the sum of the first \(N\) squared coordinate functionals is \(I-(A^{-N})^*A^{-N}\) as a quadratic form. Hence \(X^*X=I\); its graph is totally isotropic. In particular the fixed point is not obtained merely by taking a dominant real spectral direction of \(U\).

For \(\theta=\pi/2\), \(v=(1,i\sqrt{c_0})\) satisfies \(Av=-i\sqrt{c_0}\,v\) and has positive orientation. Its chart point \(z=X_{\mathbb C}v/(1+\sqrt{c_0})\) is fixed and satisfies
\[
 q(z)=(1-\sqrt{c_0})/(1+\sqrt{c_0}),\qquad 2h(z)=1+|q(z)|^2.
\]
Here \(0<|q(z)|<1\); this is neither a maximal nor a minimal tripotent. It is a mixed boundary point. The same computations are multiplication-operator tests: realize \(E\) as a real subspace of \(L^2(\mathbb T;\mathbb R^2)\) by sending \(e_n\) to \((\cos n\phi,\sin n\phi)\) for normalized Haar measure. The shift there is multiplication by the rotation through \(\phi\); the displayed real functions are orthonormal even with negative indices. The formulae give fixed points in the full complexified multiplication model as well, since this subspace is invariant and contains the translating vector.

## References

1. F. J. Hervés and J. M. Isidro, *Isometries and automorphisms of the spaces of spinors*, Rev. Mat. Univ. Complut. Madrid **5** (1992), 193–200.
2. E. Vesentini, *Holomorphic isometries of Cartan domains of type four*, Rend. Lincei Mat. Appl. (9) **3** (1992), 287–294.
3. E. Vesentini, *Fixed points and periodic points of semiflows of holomorphic maps*, Abstr. Appl. Anal. **2003** (2003), 217–260, §5, (5.3)–(5.14). DOI: 10.1155/S1085337503203109.
4. M. G. Krein, *On an application of the fixed-point principle in the theory of linear transformations of spaces with an indefinite metric*, Uspekhi Mat. Nauk **5** (1950), 180–190; English translation, Amer. Math. Soc. Transl. (2) **1** (1955), 27–35.
5. E. Kissin, V. S. Shulman and Yu. V. Turovskii, *Pontryagin–Krein theorem: Lomonosov’s proof and related results*, arXiv:2005.02745 (2020), §§1, 3.
6. M. Mackey and P. Mellon, *Holomorphic mappings and their fixed points on spin factors*, J. Geom. Anal. **35** (2025), article 343. DOI: 10.1007/s12220-025-02185-z.
7. L. L. Stachó, *On C₀-semigroups of holomorphic isometries with fixed point in JB*-triples*, Rev. Roumaine Math. Pures Appl. **63** (2018), 211–235.
8. L. L. Stachó, *On C₀-semigroups of holomorphic isometries in spin factors*, Rev. Roumaine Math. Pures Appl. **65** (2020), 511–532.
9. C. De Fabritiis, *Fixed points for automorphisms in Cartan domains of type IV*, Rend. Sem. Mat. Univ. Padova **85** (1991), 161–184.

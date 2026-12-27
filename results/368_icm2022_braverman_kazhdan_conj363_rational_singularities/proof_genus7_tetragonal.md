# Rational singularities of section incidence for tetragonal curves of genus seven

**Abstract.** Let \(C\) be a smooth complex projective curve of genus seven and Clifford index two. We prove that the incidence scheme of projective sections of the degree-zero twists of every stable rank-two bundle of degree thirteen on \(C\) has canonical singularities. The difficult case occurs when a net moves against a pencil. If the projected multiplication tensor occupies only a plane, differentiating an annihilator of the moving net supplies a third coordinate. The ideal of actual minors contains the augmented minor system times just one transversal parameter. This argument includes nets composed with an elliptic double covering.

## 1. The statement and the curve

Throughout, projectivization of a vector space of sections parametrizes lines. We use additive notation for tensor products of line bundles. Put \(K=K_C,\ J=\operatorname{Pic}^0(C)\). Give
\[
 X=\{(\xi,[s]):\xi\in J,\ 0\ne s\in H^0(E\otimes\xi)\}
\]
its cohomological incidence scheme structure: projectivize the space of potential sections in a local two-term complex for universal cohomology and impose the vanishing of the differential on the chosen line.

**Theorem.** Suppose \(g(C)=7,\ \operatorname{Cliff}(C)=2\). For every stable vector bundle \(E\) on \(C\) of rank two and degree thirteen, \(X\) has canonical, hence rational, singularities.

This gives the rational-singularities assertion of [1, Conjecture 3.6(3)], [2, Conjecture B] and [3, Conjecture 1(c)] in this range. Prior results cover low genera (Braverman–Kazhdan [1], Kazhdan–Polishchuk [2, Thms. 4.20, 4.34]), smoothness for general \(E\) [3, Proposition 4], and all-genera local rationality criteria under suspension and kernel-dimension hypotheses [2, Lemmas 4.17–4.18]. We use Debarre's theorem [3, Theorem 2 and Proposition 3]: \(X\) is irreducible, normal and a local complete intersection of dimension seven, in particular Gorenstein. Generality of \(E\), of \(C\), or of any of the series below is not an assumption here.

A line bundle computing the Clifford index can be replaced by its residual so that its degree is at most six. Removing a base point would lower the index while preserving specialness, so a computing series has no base points. For index two the only possibilities are degree four and dimension one, or degree six and dimension two. A generated complete net of degree six has nondegenerate integral plane image. The possibilities (degree of map, degree of image) are \((1,6),(2,3),(3,2)\). The last gives a trigonal pencil, impossible at index two. In the first case the normalization has genus seven and the plane sextic has arithmetic genus ten; its total delta invariant is three, with no requirement of ordinary nodes. Projection from a singular point of multiplicity \(e\) gives a pencil of degree \(6-e\) on the normalization after removal of the common branch divisor. Indeed on each branch the minimal order of two independent linear coordinates at that point is its multiplicity; no other point is common to the lines. Gonality at least four forces \(e=2\). In the double-cover case the cubic must be smooth (a singular cubic would yield a double cover of the line). A degree-two line bundle on that smooth cubic pulls back to a quartic pencil. Conversely a nonhyperelliptic, nontrigonal curve with a generated quartic pencil has index exactly two: Clifford equality excludes zero; index one, after residual exchange, would require a trigonal pencil or a generated plane net of degree five, necessarily birational with image of arithmetic genus six. This proves the equivalence. In particular a degree-six net need **not** have a sextic as its image.

Here are two useful checks on this description. If \(f:C\to D\) is a double covering of an elliptic curve and \(t:C\to\mathbb P^1\) has degree \(j\), a birational product map would have image of numerical class \(2H+jF\) on \(D\times\mathbb P^1\), where \(H=D\times\{\mathrm{pt}\}, F=\{\mathrm{pt}\}\times\mathbb P^1\). Indeed the Picard group splits, \(H^2=F^2=0,\ HF=1,\ K=-2H\). Adjunction gives arithmetic genus \(1+j\). For \(j\le5\) this is less than seven. A nonbirational product must have degree two; its normalization maps with degree one to \(D\), so \(t\) factors through \(f\). This excludes \(j=2,3,5\) and proves that *all* quartic pencils are pullbacks from \(\operatorname{Pic}^2(D)\). The covering algebra splits as \(\mathcal O_D\oplus\eta^{-1}\), with \(\deg\eta=6\) by Euler characteristic, and \(K=f^*\eta\). The projection formula gives precisely two sections for each pulled-back degree-two bundle, and proves injectivity of pullback on \(\operatorname{Pic}^0(D)\). Likewise \(f^*\operatorname{Pic}^3(D)\) supplies complete, generated nets of degree six. There is no birational sextic net on such a curve: projection from a **general smooth point** of a birational plane sextic would give a generated pencil of degree five. Thus these nets all arise from elliptic double covers; a second elliptic double cover inequivalent to \(f\) is impossible, by applying the quartic-pencil factorization to the composites of that cover with the full family of degree-two pencils. Indeed those pencils together separate points of the second elliptic curve (the involution of the pencil of a bundle \(L\) is \(x\mapsto L-x\) in group notation).

For two inequivalent quartic maps on an arbitrary curve in the theorem, if their product map is birational, its image has bidegree \((4,4)\) and arithmetic genus nine, hence total delta two. If the common degree is two, the image has bidegree \((2,2)\), normalization of genus at most one, necessarily one by nonhyperellipticity; common degree four would make the pencils equivalent. Thus one cannot rule out multiple pencils by the product bound. For a quartic pencil \(T\) the multiplication kernel is \(H^0(K-2T)\) by the pencil trick; its dimension is one or two (the eight-dimensional tensor maps into dimension seven and \(\deg(K-2T)=4\)). The tangent dimension of \(W^1_4\) at \(T\) is this kernel dimension minus one: its tangent equations are the entries of first-order cup product, dual to this multiplication. Nothing below replaces this scheme by a reduced finite list.

## 2. The local equations and the discrepancy target

At \(x=(\xi,[s])\), saturate the section and absorb the fixed twist into \(E\) locally, writing
\[
 0\longrightarrow A=\mathcal O_C(D_s)\longrightarrow E\otimes\xi
       \longrightarrow B\longrightarrow0.
\]
Set \(d=\deg A,\ h=h^0(A),\ P=K-B,\ U=H^0(P),\ Q=H^0(B),\
H=H^0(K-A),\ V=H^0(K)\), with \(k=\dim U,\ n=\dim Q,\ m=\dim H\).
Stability and Riemann--Roch give
\[
 0\le d\le6,\quad \deg P=d-1,\quad n=7-d+k,\quad m=6-d+h .
\]
The degree windows are as follows; this is a list of possible numerical values, not an assertion that every pair is realized simultaneously for a fixed curve or bundle.

| \(d\) | \(h\) | \(k\) |
|---|---|---|
|0|1|0|
|1,2,3|1|0,1|
|4|1,2|0,1|
|5|1,2|0,1,2|
|6|1,2,3|0,1,2|

Indeed the least moving degree is four; for any line bundle of degree at most six with at least two sections its residual has at least two, and the Clifford inequality gives \(2(h^0-1)\le d-2\) for a bundle of degree \(d\). When \(k=2\), remove the fixed divisor \(F\) of \(P\), writing \(P=T+F\). At \(d=5\), \(T=P\) is a generated quartic pencil. At \(d=6\), either \(T\) is quartic and \(F\) is one point, or \(T=P\) is a generated quintic pencil. When \(h=3\), both \(A\) and \(K-A\) are generated nets of degree six: a base point would give a net of degree five.

We explain how the local tensor used below controls **all** orders of the actual equations. Vary the twist by a local Picard parameter \(t\), taking \(t=0\) at \(\xi\). Twisting the exact sequence above, one obtains two-term locally free complexes by allowing poles at a sufficiently large auxiliary divisor and taking principal parts there. For both terms the sequence of the three complexes is locally split exact: use the vanishing of first cohomology after adding the auxiliary divisor, and exactness of restriction to it. Cancel invertible differential blocks at zero in the subcomplex and quotient, lifting the elementary changes and cancellations upper triangularly. Thus in a chart of projective section space the incidence equations are
\[
 L(t)s_z+M(t)b=0,\qquad N(t)b=0,\quad b\in Q,                 \tag{1}
\]
where \(s_z\) ranges through the whole affine chart in \(H^0(A)\), centered at \(s\), with \(h-1\) parameters. The diagonal matrices \(L,N\) vanish at zero; \(M(0)\) is the connecting map, of unrestricted rank. Differentiating the line-bundle transition functions shows that the first derivatives of the diagonal differentials are cup product. In particular the \(m\) derivatives of the first group in the Picard variables are the independent vectors dual to multiplication by \(s_z\) on \(H\). Its image is \(I_z=s_z H\subset V\). The first group cuts out a smooth ambient space \(Y\) of dimension \(7+k\); the implicit function theorem supplies coordinates \((p,z,b)\), with \(t(0,z,0)=0\) and, at \(p=b=0\), the \(p\)-differential identifying the \(p\)-space with \(I_z^\perp\). This is a bundle in \(z\), not a fixed annihilator.

The chosen embedded subline \(A\otimes\xi^{-1}\subset E\) gives the fixed factorization locus \(S=(b=0)\) in this chart, smooth of codimension \(n\) in \(Y\). For \(k>0\) blow up \(S\) to \(\pi:Y'\to Y\) with exceptional divisor \(T_0\). Writing \(b=\tau q\) in a projective direction chart, each of the \(k\) remaining equations has the factor \(\tau\), so \(\mathcal I_X\mathcal O_{Y'}=\mathcal O_{Y'}(-T_0)J'\) where \(J'\) is the weak transform ideal; the divided equations on \(T_0\) are \(N(t(p,z,0))q\). Upon scaling \(p\mapsto\epsilon p\) and dividing by \(\epsilon\), their specializations at zero are precisely
\[
  p(u_iq),\qquad p\in I_z^\perp,\quad (u_i)\text{ a basis of } U.   \tag{2}
\]
If the product of these linearized rows is log canonical near \(p=0,z=0\) in every direction, the actual divided row product on \(T_0\) is log canonical there. Indeed the scaled family is holomorphic across \(\epsilon=0\). Smooth Cartier inversion of adjunction [4] makes the pair with that slice added log canonical nearby. At nonzero \(\epsilon\) the family is, after rescaling, a product with a smooth parameter, and the point \(p=0\) is unchanged. Holomorphic row operations depending only on \(z\) apply to the actual equations and their scaled family alike (changing the individual row product while preserving the ideal \(J'\), so we always verify log canonicity directly for the new row product when a row operation is used). The same Cartier inversion releases a smooth parameter fixed in testing the product (one releases the **product divisor**, not a claim about a generic tensor).

Apply Cartier inversion a second time along \(T_0\). The result implies that \(T_0\) together with the weak transform ideal to exponent \(k\) is log canonical, since \(k\min_i w(f_i)\le\sum_i w(f_i)\) for its local generators \(f_i\). This statement is independent of row operations. It holds on a neighborhood of the full exceptional fiber by the tests below; one can shrink algebraically downstairs, since the non-lc locus of this algebraic ideal pair is closed and the blowup is proper. Analytic lc inequalities imply the algebraic ones by analytifying a log resolution. For every divisorial valuation \(w\) with center contained in \(S\) on this neighborhood, writing \(K_{Y'/Y}=(n-1)T_0\) and \(w(\mathcal I_X)=w(T_0)+w(J')\) gives
\[
  A_Y(w)-k w(\mathcal I_X)
  =\big[A_{Y'}(w)-w(T_0)-k w(J')\big]+(n-k)w(T_0)
  \ \ge\ (n-k)w(T_0)\ \ge\ 7-d .       \tag{3}
\]
Here \(A\) is log discrepancy, equal to one plus discrepancy; even when \(d=6\) (where the first blowup ordinary discrepancy coefficient \(n-1-k=0\) vanishes), the bracket is nonnegative by log canonicity of \((Y',T_0;(J')^k)\) and the boundary term contributes \((n-k)w(T_0)\ge1\). Embedded inversion of adjunction for normal local complete intersections [5, Theorem 8.1] gives \(\operatorname{mld}(Z;X)\ge7-d\) for nonempty proper closed \(Z\) contained in this fixed factorization locus. When \(k=0\), (1) already proves smoothness.

## 3. A two-row test

For \(k=2\) the full \(2\times n\) matrix of row functions is
\[
  (p(u_i b_j))_{\substack{1\le i\le2\\1\le j\le n}},\qquad
  q=\sum_{j=1}^n q_j b_j.
\]
Let \(v_i(z,q)\) be its \(i\)-th row after applying it to \(q\), considered as a coefficient vector in \(V/I_z\) before pairing with \(p\). In a frame \((\phi_\alpha(z))\) of \(I_z^\perp\), the entire complementary matrix and its minors are
\[
 C_{\alpha i}(z,q)=\sum_{j=1}^n\phi_\alpha(z)(u_i b_j)q_j,\qquad
 D_{\alpha\beta}= C_{\alpha1}C_{\beta2}-C_{\beta1}C_{\alpha2}
 \quad(\alpha<\beta).                                           \tag{4}
\]
No column is subjected to a connecting-map kernel condition. Saying that no fixed row vanishes identically means that for every nonzero \(u\in U\) the linear map \(q\mapsto uq\bmod I_z\) is nonzero, which in the complementary matrix \(C(z,q)\) is equivalently the absence of a constant nonzero right kernel vector in \(U\). A short matrix below means a linear projection of this actual matrix, whose minor ideal is contained in its full minor ideal.

**Lemma 1 (integrability).** If the norm of the vector of minors in (4) to power \(-2c\) is locally integrable in \((z,q)\) for every \(0<c<1\), the product of the two rows (2) is log canonical. In particular it suffices that the minor ideal contain a function defining a log canonical divisor.

*Proof.* In the \(p\)-variables integrate first against a unit Gaussian. In two unitary coordinates the row forms are \(a p_1,\ b p_1+e p_2\), with \(|ae|=\|v_1\wedge v_2\|\). The Gaussian integral of \(|p_2+\lambda|^{-2c}\) is bounded independently of the translate: bound the Gaussian density by one on a unit disk about the pole and use integrability of the Gaussian outside. Integrating next in \(p_1\) proves the desired bound by a constant times \(\|v_1\wedge v_2\|^{-2c}\) off the proper rank-drop set, which has measure zero. Gaussian density bounds ordinary volume below on compacts. Use Fubini and the integrability characterization of log canonicity by log resolution. For an element of the ideal, its absolute value is bounded above by a local constant times the norm of the minors. We may test on the affine \(q\)-cone: homogeneity identifies the nonzero cone locally with a projective chart times a unit scaling coordinate. \(\square\)

**Lemma 2 (nonsquare minor system).** Let \(M(q):U\to D\) be linear in \(q\), \(\dim U=2\). Assume no nonzero \(u\in U\) is killed for all \(q\) (no constant nonzero right kernel) and that the total span of images has dimension at least three. Then the linear span of the maximal minors contains a nonsquare quadratic form.

*Proof.* A subspace of rank-at-most-one matrices has either common image line or common kernel line: two rank-one tensors with neither factor proportional have rank-two sum, and tensors in either of the two rulings cannot be mixed with different factors in both. Thus the generic rank is two. If all minors were proportional as polynomials, all generic two-planes of images would have the same Plücker point. Their union, and by specialization all images, would lie in a fixed plane. Consequently there are at least two independent quadratic forms among the minors. Two independent squares have nonsquare sum over \(\mathbb C\), proving the assertion. A nonsquare quadratic has rank at least two and defines an lc divisor: diagonalize and, at its vertex, blow up the smooth kernel of codimension equal to its rank (in rank two it already has normal crossings). This includes systems with a common linear factor; their independent cofactors cannot both be that same factor. A common quadratic factor is impossible under the two hypotheses. \(\square\)

For \(k=1\) freeze \(s\) first. A nonzero bilinear form \(p(uq)\) is a quadric of rank at least two and passes the test. Otherwise \(uq=sj(q)\) for an injection \(j:Q\to H\). Some \(y\in H^0(A)\) has \(y j(Q)\not\subset sH\): the span of products of spaces of dimensions \(h,n\) of sections on an integral curve has dimension at least \(h+n-1=m+1\) here. For this bound choose bases with strictly increasing orders of vanishing at one point and use the chain of sums obtained by increasing first one index, then the other. On the slice \(s_z=s+zy\) the actual row (2) is \(-z p(yj(q))\). At \(z=0\) the second factor is a nonzero bilinear form, so Cartier inversion gives lc for the product including \(z\); release the other section variables. This handles all one-row windows.

## 4. Two rows in degrees five and six

Write \(W=\operatorname{im}(U\otimes Q\to V)\); every member \(0\ne u\in U\) has \(\dim(uQ)=n\). If \(P=T+F\) as in Section 2, the evaluation sequence for the generated pencil \(T\), tensored by \(B\), identifies the kernel of multiplication with \(H^0(B-T)\); the fixed section of \(F\) does not affect that kernel.

At \(d=5\) we have \(n=4,\ m=1+h\le3\), and \(\deg(B-T)=4\), hence \(\dim W\ge 8-2=6\). The projection of \(W\) modulo \(I_s=sH\) has dimension at least three and no nonzero row is killed, since \(n>m\). Lemmas 1 and 2 apply on the slice of the given section; release *all* section coordinates by inversion. At \(d=6\), \(n=3,\ m=h\), and \(\deg(B-T)\) is three for a quartic and two for a quintic. Therefore \(\dim W\ge6-1=5\). When \(h\le2\) the same test applies. In both degrees the conclusion does not change when the second pencil is the same as a given quartic pencil, is different from it, or belongs to a positive-dimensional family.

It remains to consider \(d=6,h=3\). We record a feature of the **complete** Petri tensor:
\[
 \dim \operatorname{im}\big(H^0(A)\otimes H\longrightarrow V\big)\ \ge\ 6.       \tag{5}
\]
Choose a generated two-dimensional subspace of \(H^0(A)\) by taking a pencil of lines through a point outside its plane image. If \(K-A\not\simeq A\), the pencil trick gives zero kernel on its tensor product with \(H\), as \(K-2A\) is nontrivial of degree zero. If \(K-A\simeq A\), the symmetric square maps injectively: a nonzero kernel would put the integral nondegenerate image on a conic, giving a trigonal map. This also works for a double cover of a smooth cubic. This proves (5).

**Case I: no fixed row vanishes identically.** If the projection of \(W\) modulo \(I_s\) has dimension at least three, apply Lemma 2. Otherwise its dimension is exactly two, \(\dim W=5\), and \(I_s\subset W\). This is the potentially dangerous case of a single frozen plane determinant, including a square. By (5), choose \(y\in H^0(A)\) and \(\nu\in W^\perp\) such that \(\nu(yH)\ne0\). On the line \(s_z=s+zy\), extend \(\nu\) to a holomorphic \(\nu_z\in I_z^\perp\); the map \(H\to V\) defining \(I_z\) has constant rank. Extend in the same way two forms \(\phi_1,\phi_2\in I_s^\perp\) restricting to a basis of \((W/I_s)^*\). These three covectors are independent at zero and nearby. On **all of \(W\)** the restricted output covector \(\nu_z|_W\) is divisible by \(z\); put \(\psi_z=\nu_z|_W/z\), holomorphic on \(W\) (this divides only the third output covector on \(W\), not the original ideal by saturation, and is not presumed to extend as \(\nu_z/z\) to all of \(V\)). Differentiating \(\nu_z((s+zy)a)=0\) gives
\[
             \psi_0(sa)=-\nu(ya)\qquad(a\in H).
\]
In particular \(\psi_0\) is independent on \(W\) of the old two covectors. Form the following \(3\times2\) projected coefficient matrix (each entry is linear in **all three** components of \(q\)):
\[
 \begin{pmatrix}
 \phi_{1,z}(u_1q)&\phi_{1,z}(u_2q)\\
 \phi_{2,z}(u_1q)&\phi_{2,z}(u_2q)\\
 z\psi_z(u_1q)&z\psi_z(u_2q)
 \end{pmatrix}.                                                       \tag{6}
\]
For the augmented matrix with the last row divided by \(z\), denote its minors by \(D'_{12},D'_{13},D'_{23}\). At \(z=0\) it has total image span three (the products span \(W\)) and it still has no constant nonzero right kernel in \(U\), already by the first two coordinates. Lemma 2 supplies a constant combination \(G_z\) of its three minors whose specialization is a nonsquare quadratic in \(q\). The **undivided** minor ideal of (6) is \((D'_{12}, zD'_{13},zD'_{23})\), so it contains \(zG_z\), even if the old determinant was a square. Inversion along \(z=0\) gives log canonicity of \(zG_z=0\) near every point of that slice: \(G_0\) is lc and not the zero polynomial. Lemma 1 proves lc of the actual row product on this section line; release its complementary section coordinate by Cartier inversion on the product. Thus no assertion about a general point of the net is substituted for the local assertion at the specified one.

**Case II: an entire fixed row vanishes.** Some \(0\ne u\in U\) satisfies \(uQ= sH\), equality by dimension. The latter space has common divisor \(\operatorname{div}(s)\) since \(H\) is generated. Comparing common divisors shows that \(Q\) has a fixed divisor of degree one, say \(p_*\), and \(\operatorname{div}(u)+p_*=\operatorname{div}(s)\), with all multiplicities included. Consequently \(A=P(p_*),\ B=(K-A)(p_*)\) and \(Q=t_*H\) where \(t_*\) is the fixed section of \(p_*\). Identify \(t_*U\subset H^0(A)\), choosing its basis \(s,v\), and complete to a basis \(s,v,y\). For \(q=t_*a\), \(a\in H\), work on the **full** chart \(s_{w,z}=s+w v+z y\). In \(V/I_{w,z}\) the two coefficient vectors are \(-w v a-z y a,\ v a\). Adding \(w\) times the second row to the first preserves the generated ideal \(J'\) (while changing the product divisor, which we now test directly for the new row pair) and leaves the row-adjusted pair \(-z y a,\ v a\). The divided pair \(ya,va\) at \(w=z=0\) has no constant nonzero right kernel: if a nonzero \(t\in\langle y,v\rangle\) had \(tH\subset sH\), equality and the basepoint freeness of \(H\) would imply \(\operatorname{div}(t)=\operatorname{div}(s)\), impossible. Its projected span is the full Petri image modulo \(sH\), of dimension at least three by (5). Lemmas 1 and 2 make the divided row product lc on \(w=z=0\). Set \(w=0\), invert along \(z=0\) to add \(z\) to that divided product, then release \(w\) for the undivided, row-adjusted product. This proves the test in every direction, including those where \(a\) represents a line through a singular or ramified point of the plane image. The argument does not require the two pencils associated to points of a net to be distinct, or any vanishing divisor to be reduced.

## 5. Moving the embedded subline

Let \(\mathcal Q_d\) be the locus of saturated embedded degree-\(d\) sublines \(N\subset E\) in the Quot scheme (use its reduction to compute dimensions). Following the nowhere-vanishing twist argument of Kazhdan–Polishchuk [2, Lemma 4.7] together with Debarre [3, Lemma 7] and Brivio–Verra [7, Thm. 3.5.1], for fixed \(p\in C\), Riemann–Roch and Serre duality give
\[
 h^0(E\otimes\xi(-p))>0\ \Longleftrightarrow\
 h^0(K\otimes E^\vee(p)\otimes\xi^{-1})\ge2 .
\]
Indeed the first bundle has Euler characteristic \(-1\). The second stable bundle has degree thirteen. Its Brill–Noether locus in \(J\) on the right has codimension two by [3, Lemma 7], whose codimension bound builds on Brivio–Verra [7, Thm. 3.5.1] (Theorem 3.20 in the preprint numbering). Allowing \(p\) to vary gives a proper closed subset of \(J\) of dimension at most six, using the properness of \(C\). Over the complementary open every nonzero section of \(E\otimes\xi\) is nowhere vanishing. There is a morphism
\[
 \mathcal Q_d\times C^{(d)}\longrightarrow X,\quad
 (N,D)\longmapsto(\mathcal O(D)N^{-1},[\text{section with divisor }D\text{ in the twisted }N]).
\]
It is injective on geometric points by saturation; the universal subline and divisor give the construction in families. For \(d>0\) its image misses the nonempty open just described. Irreducibility and dimension seven of \(X\) yield \(\dim\mathcal Q_d\le6-d\). In degree six this bounds dimension (so the geometric point set of the finite-type locus \(\mathcal Q_6\) is finite, independently of whether \(W^1_4(C)\) is finite), without determining its exact point count, multiplicities, or nonreduced Quot tangent structure.

Let a prime divisor \(F\) over \(X\) have center \(Z_0\) of generic saturation degree \(d>0\), and log discrepancy \(a_0\). If a general point of \(Z_0\) lies in the smooth locus \(X_{\rm sm}\), the canonical bound \(a_0\ge1\) is automatic; otherwise use the preceding local estimates. On a dense open \(Z_0^\circ\subset Z_0\) saturation gives a morphism to \(\mathcal Q_d\): the quasi-finite injective parameterization above restricts to a birational map on a dominating stratum in characteristic zero, so admits a rational inverse. Let the image dimension be \(b_0\le6-d\), and shrink to a dense smooth open of the image. On a smooth model bearing \(F\), take a dense smooth open of \(F\) smooth over \(Z_0^\circ\) and over this smooth parameter open, disjoint from all other discrepancy divisors. Over a general closed point of the parameter open, a general fiber component in this smooth open of \(F\) maps into \(Z_0^\circ\) and has codimension \(1+b_0\) in the smooth model. The closure \(Z\) of its image in \(X\) stays inside the locus of a single embedded subline, since the image for that fixed subline is the image of the proper \(C^{(d)}\); thus by (3) its minimal log discrepancy near its generic point is at least \(7-d\). Blowing up the closure of this smooth fiber component on the model gives a prime centered on \(Z\) with log discrepancy \(a_0+b_0\) (for \(b_0=0\) use \(F\) itself). Consequently
\[
             a_0\ \ge\ 7-d-b_0\ \ge\ 1 .
\]
One may shrink at the generic points in this calculation; the fixed-subline estimate was needed for centers contained in, not merely meeting, that locus. Degree zero has \(k=0\). Every exceptional prime therefore has nonnegative discrepancy. Canonical Gorenstein singularities in characteristic zero are rational [6]. This proves the theorem.

## References

1. A. Braverman and D. Kazhdan, [Automorphic functions on moduli spaces of bundles on curves over local fields: a survey](https://arxiv.org/html/2112.08139v2), Conjecture 3.6.
2. D. Kazhdan and A. Polishchuk, [Schwartz kappa-densities on the moduli stack of rank 2 bundles near stable bundles](https://arxiv.org/html/2408.10551v3), Conjecture B, Lemmas 4.7, 4.17–4.18, and Theorems 4.20, 4.34.
3. O. Debarre, *On a conjecture of Kazhdan and Polishchuk*, Bull. Soc. Math. France 154 (2026), no. 3, 655–667, DOI 10.24033/bsmf.2928, [arXiv:2411.02069v1](https://arxiv.org/html/2411.02069v1), Theorem 2, Propositions 3 and 4, Lemma 7.
4. O. Fujino, [Log canonical inversion of adjunction](https://arxiv.org/abs/2308.03498), Theorem 1.1.
5. L. Ein and M. Mustaţă, [Jet schemes and singularities](https://arxiv.org/html/math/0612862v2), Theorem 8.1.
6. R. Elkik, [Rationalité des singularités canoniques](https://doi.org/10.1007/BF01393930), Invent. Math. 64 (1981), 1–6.
7. S. Brivio and A. Verra, [The theta divisor of $\mathrm{SU}_C(2)^s$ is very ample if $C$ is not hyperelliptic](https://doi.org/10.1215/S0012-7094-96-08222-8), Duke Math. J. 82 (1996), 503–552, Theorem 3.5.1 (Theorem 3.20 in the preprint version).

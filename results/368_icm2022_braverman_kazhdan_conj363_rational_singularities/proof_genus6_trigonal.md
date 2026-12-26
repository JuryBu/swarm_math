# Rational singularities of section incidence on trigonal curves of genus six

**Abstract.** For every smooth complex trigonal curve of genus six and every stable rank-two bundle of degree eleven, the scheme of lines of sections of its degree-zero twists has canonical singularities. The two Maroni strata require different local calculations. On the unbalanced scroll a frozen pencil can give a square determinant; moving the distinguished section replaces it by a resultant with at worst a simple or double discriminant zero. A Gaussian estimate for two linear equations and a specialization along the fibers of the subbundle parameter space convert these local statements into discrepancy bounds for arbitrary centers.

## 1. The theorem and the scroll

Let \(J=\operatorname{Pic}^0 C\). Write \(X=F_E\) for the incidence scheme of pairs \((\xi,[s])\), where \(\xi\in J\) and \([s]\) is a line in \(H^0(E\otimes\xi)\). We use the cohomology-complex scheme structure, not merely the incidence set.

**Theorem.** If \(C\) is a smooth connected projective complex curve of genus six and gonality three, and \(E\) is stable of rank two and degree eleven, \(X\) has rational singularities.

This proves the rational-singularity assertion of the Kazhdan--Polishchuk conjecture [KP, Conj. B]—also presented in the Braverman--Kazhdan survey [BK, Conj. 3.6(3)] and formulated as [D, Conj. 1(c)]—for every smooth trigonal curve of genus six and **every** stable rank-two bundle of degree eleven. Debarre's Theorem 2 [D] already establishes irreducibility, normality, and the local complete intersection property in dimension six for all stable bundles, while [D, Prop. 4] establishes smoothness (hence rationality) for a *general* stable bundle \(E\) on each fixed curve, and [KP, Lemmas 4.8 and 4.17(i)] treat local smooth and suspension strata; the content of the Theorem is the universal quantifier covering all special stable bundles on both Maroni strata. Because \(X\) is normal and lci (hence Gorenstein), it suffices to prove canonicity by [Elkik]. We use log discrepancies \(A=1+a_{\rm usual}\); canonicity for this Gorenstein variety asks for \(A\ge1\) for every exceptional prime. All dimensions of loci refer to their reduced supports unless otherwise specified.

Write \(T\) for the trigonal line bundle, \(f:C\to\mathbb P^1\) for its morphism, and \(K=K_C\). Two independent trigonal morphisms would map \(C\) birationally to a curve of bidegree \((3,3)\): a nontrivial degree onto the image would divide both threes, and then both projections from the normalization would have degree one. Arithmetic genus four excludes the birational case.

There is no line bundle of degree at most five with three sections. Remove the base divisor and take a general three-dimensional generating subspace (a general projection to the plane avoids the curve as center). For a nondegenerate plane image a nonbirational map in this degree range must be a double cover of a conic, contrary to gonality. A birational image must have degree five with arithmetic genus six, hence is a smooth plane quintic. But for such a quintic \(K=\mathcal O_C(2)\), and any effective divisor of length three imposes three independent conditions on conics. If it is not on a line, linear forms already give the three conditions, and one can multiply by a linear form invertible on its support; if it is on a line, quadratics on that line separate its full length. Thus \(h^0(K-T)=3\) would follow from any fiber, whereas Riemann--Roch gives four. This proof uses scheme lengths, not three distinct points.

Use the classical trigonal scroll construction [M, §§1--3, eq. (1); PV, §§3.2--3.5, 4.7]: the canonical curve lies on a Hirzebruch surface \(\mathbb F_e\) meeting a fiber \(F\) in degree three. Using the negative section \(S^2=-e,\ S F=1,\ F^2=0\), write \(C\sim3S+bF\) and \(K_{\mathbb F_e}=-2S-(e+2)F\). (Maroni's minimal-directrix degree \(j\in\{1,2\}\) relates to the modern scroll invariant by \(e=g-2-2j\in\{2,0\}\); in the positive-section convention \(S_+=S+eF\) of [PV], the same class is \(3S_+ + ((g-3e+2)/2)F\).) Adjunction gives \(10=4b-6e-6\), so \(2b=8+3e\), \(e\) is even, and \(0\le C S=(8-3e)/2\). Thus \(e=0,2\) only. Conversely these two classes are base-point-free with positive intersection with the minimal section; their general members are smooth irreducible. Restriction of \(F\) gives \(T\).

* For \(e=0\), \(C\sim3S+4F,\ K=(S+2F)|_C\). The second ruling gives the generated pencil \(P=K-2T\) of degree four. There is no section of \(K-3T\): restrict \(S-F\), using \(H^1(-2S-5F)=0\) by Serre duality and \(H^1(3F)=0\). Consequently \(h^0(3T)=4\).
* For \(e=2\), \(C\sim3S+7F,\ K=(S+3F)|_C\), and \(C S=1\) gives a single point \(o\). Thus \(K=3T+o,\ K-2T=T(o),\ h^0(3T)=5\). The point \(o\) is fixed in this residual pencil, since its two pullback sections already exhaust the space.

In both cases \(h^0(2T)=3\) by Riemann--Roch and \(h^0(K-2T)=2\). In particular \(\deg(K-3T)=1\) in both cases; the tetragonal residual is \(K-2T\), not \(K-3T\). Every degree-four pencil with a base point is \(T(p)\), with fixed divisor exactly \(p\). For any generated pencil \(P'\) of degree four, the product map \((f,f_{P'})\) is birational since three and four are coprime; the bidegree image has arithmetic genus six, hence is smooth. Adjunction there gives \(K=2T+P'\), proving uniqueness in the balanced case and nonexistence in the unbalanced case. These facts also follow from [LN, Prop. 2.1 and Rem. 2.2]. None requires a fiber of \(f\) to be reduced.

## 2. Numerical sieve

At \(x=(\xi,[s])\), form the saturated sequence
\[
 0\longrightarrow A=\mathcal O_C(D)\longrightarrow G=E\otimes\xi
 \longrightarrow B\longrightarrow0 .
\]
Use \(d=\deg D,\ h=h^0(A),\ k=h^1(B),\ n=h^0(B),\ m=h^1(A),\
 \rho=\operatorname{rank}(H^0(B)\to H^1(A)),\ r=h^1(G)\).
Stability gives \(d\le5\), \(\deg(K-B)=d-1\), and Riemann--Roch gives
\[
 n=6-d+k,\quad m=5-d+h,\quad r=m+k-\rho,\quad h^0(G)=1+r .
\]
Here \(1\le h\le2,\ 0\le k\le2\); \(h=2\) requires \(d\ge3\), \(k=2\) requires \(d\ge4\), and \(k=0\) for \(d=0\). The sharp bound \(r\le4\) and its attainment on *each* curve follow from [LN, Props. 7.2(ii), 7.1(v)] applied to the stable degree-nine bundle \(K\otimes G^\vee\); conversely its dual twist has sections by Riemann--Roch. The bound \(k=2\) is attained on either Maroni stratum: take \(A=\mathcal O(D)\) of degree five, \(B=K\otimes T^{-1}(-p)\), and a nonsplit extension of \(B\) by \(A\). Such extensions exist since \(A-B\) has degree minus one. A destabilizing line would map isomorphically to \(B\), splitting the extension. Thus \(k=3\) and \(K-B=2T\) are outside the stability window.

Here is the exhaustive arithmetic sieve, not a claim of geometric realization for every connecting rank. An entry is the closed integer interval for \(\rho\); for each integer in it \(r=m+k-\rho\) as above. The displayed formulas for \(n,m\) complete every seven-tuple.

| \(d\) | \(h\) | \(m\) | \(k=0\) | \(k=1\) | \(k=2\) |
|---:|---:|---:|:---:|:---:|:---:|
|0|1|6|2..6|--|--|
|1|1|5|1..5|2..5|--|
|2|1|4|0..4|1..4|--|
|3|1|3|0..3|0..3|--|
|3|2|4|0..3|1..4|--|
|4|1|2|0..2|0..2|0..2|
|4|2|3|0..2|0..3|1..3|
|5|1|1|0..1|0..1|0..1|
|5|2|2|0..1|0..2|0..2|

Indeed the endpoints are \(\max(0,m+k-4),\min(n,m)\). There are 33, 28 and 11 candidate tuples respectively for \(k=0,1,2\).

## 3. A blowup criterion with moving section

Put \(V=H^0(K), H=H^0(K-A), D_B=H^0(B), U=H^0(K-B)\). Translate the twist at \(x\) to the origin. Use an auxiliary large effective divisor \(L\): the two-term complex of pushforwards of \(G(L)\to G(L)|_L\) over the Poincare family computes cohomology universally; the same holds for both endpoints, by relative acyclicity. The termwise exact sequence of complexes splits in frames locally. Cancel invertible blocks first in the subcomplex and then in the quotient, using upper triangular changes to clear their mixed entries. The reduced complex has blocks
\[
  \begin{pmatrix} P(t)&M(t)\\0&Q(t)\end{pmatrix},\quad
  P(0)=Q(0)=0,\quad M(0)=\delta .
\]
Here \(\delta\) is the extension connecting map, by taking a lift and applying the differential. The derivatives of the endpoints are cup products, since the first-order changes in line-bundle gluing multiply a section by the deformation cocycle. In the section chart put \(s_z=s+zy\) if \(h=2\), where \(y\) is an independent section; suppress \(z\) if \(h=1\). In the fixed frames the equations are exactly
\[
 P(t)(1,z)^t+M(t)b=0,\qquad Q(t)b=0,\qquad b\in D_B. \tag{1}
\]
With \(I_z=s_z H\subset V\), the \(m\) top rows have independent base differentials by injectivity of multiplication by \(s_z\). They define a smooth \(W\) of dimension \(6+k\). Complete the \(z,b\) to etale parameters with \(6-m\) base parameters \(p\) complementary to the top rows. The projection back to the Jacobian in analytic coordinates is \(t=t(p,z,b)\), with \(t(0,z,0)=0\). Its derivative in \(p\) at \((0,z,0)\) identifies this space with \(I_z^\perp\). A moving linear change of \(p\) is allowed. This presentation eliminates no quotient directions: \(b\) has \(n\), not \(n-\rho\), entries.

Let \(S_N=(b=0)\) locally, where \(N=A\otimes\xi^{-1}\subset E\) denotes the fixed embedded saturation. This locus is smooth of codimension \(n\) in \(W\): it means exactly that the chosen section factors through the fixed subbundle. Blow it up and denote the exceptional divisor by \(T_{\rm ex}\). On every chart \(b=\tau q\), with one component of \(q\) normalized to one, the divided rows and their restrictions are
\[
 G_i=(Q(t(p,z,\tau q))q)_i,\qquad
 G_i|_{T_{\rm ex}}=(Q(t(p,z,0))q)_i . \tag{2}
\]
In particular the latter have no dependence on the extension matrix. For fixed bases \(u_i\) of \(U\), consider on the vector bundle \(p\in I_z^\perp\) the rows
\[
                  L_i=p(u_iq). \tag{3}
\]
If the divisor of their product is log canonical near \((0,0,[q])\), the product of the actual restricted rows in (2) is log canonical there. Indeed replace the restricted rows by \(\epsilon^{-1}(Q(t(\epsilon p,z,0))q)_i\), holomorphic with special fiber (3). By smooth Cartier inversion [F, Thm. 1.1] the total pair with the special fiber added is log canonical near the point. For \(\epsilon\ne0\), the family is locally the product of the actual germ with a punctured parameter after rescaling \(p\), up to units. Hence log canonicity there descends to that germ by product invariance. This uses neither an inference about arbitrary nearby fibers nor truncation of (1). One may first prove (3) at \(z=0\) and release that hyperplane by the same inversion, but in one case below retaining \(z\) is essential.

Suppose this test holds at every point of the exceptional fiber. Inverting along \(T_{\rm ex}\) gives log canonicity with \(T_{\rm ex}\) and the sum of the divided divisors upstairs. No tested row vanishes identically on the exceptional divisor. The algebraic ideal \(\mathfrak a=I_X\mathcal O_{\widetilde W}(T_{\rm ex})\) is generated by the divided rows. The inequality for their sum implies that for \(\mathfrak a^k\), since a sum of orders dominates \(k\) times their minimum. Analytification of an algebraic log resolution of this ideal and the exceptional divisor has the same orders and discrepancies. Thus the closed non-log-canonical locus for this algebraic ideal pair misses the whole fiber; removing its proper image gives a Zariski neighborhood of \(x\). For valuations there centered inside \(S_N\), the relative canonical coefficient \(n-1\) yields
\[
 A_W(v)-k v(I_X)\ \ge\ (n-k)v(T_{\rm ex})\ \ge\ n-k=6-d .
\]
Embedded inversion [EM, Thm. 8.1] for the normal lci \(X\subset W\) now gives
\[
 \operatorname{mld}(Y;X)\ge6-d \tag{4}
\]
for every nonempty proper closed subset \(Y\) contained in \(S_N\) on this neighborhood. Merely meeting \(S_N\) is not enough. The same tests justify scheme-theoretic strict transformation: for one row its restriction is nonzero, and for two rows the restricted divisors cannot share a component (its coefficient would be at least two). At a common zero the sequence starting with \(\tau\) followed by the divided rows is regular in the ambient regular local ring. By permutability \(\tau\) is a nonzerodivisor modulo the divided rows. Their ideal is therefore already saturated by \(\tau\).

## 4. Two linear forms and their minors

We record the analytic estimate underlying the two-row argument. Let \(l_1,l_2\) be holomorphic families of linear forms of a vector variable \(p\in\mathbb C^b\), parametrized by \(q\) (and possibly \(z\)). Suppose on the parameter space a function \(R\), locally a bounded holomorphic linear combination of the minors of the two coefficient vectors, defines a log canonical divisor. Then \({\rm div}(l_1 l_2)\) is log canonical on the total space near the zero section.

In fact fix \(0<c<1\). For independent coefficient vectors of lengths measured in a unitary frame, rotate so that \(l_1=\alpha p_1,\ l_2=\beta p_1+\gamma p_2\); then \(|\alpha\gamma|=\|l_1\wedge l_2\|\) (the norm here is on coefficient vectors). For a standard complex Gaussian \(w\), \(\mathbb E|w+a|^{-2c}\) is bounded uniformly in \(a\): integrate on the unit disk about the pole using bounded Gaussian density, and bound the integrand by one off that disk. Condition first on \(p_1\), integrate in \(p_2\), then integrate in \(p_1\). The Gaussian integral of \(|l_1l_2|^{-2c}\) is at most \(C_c|\alpha\gamma|^{-2c}\le C'_c |R|^{-2c}\). The excluded parameter locus is null since \(R\not\equiv0\). Fubini and the log-resolution change-of-variables criterion (local integrability of \(|R|^{-2c}\) for every such \(c\)) prove the assertion. A positive Gaussian density bounds ordinary integration on compact subsets. The proof works in holomorphic local frames of vector bundles; equality of norms across frames is not required.

Here is a useful criterion with *fixed* \(I\). For the bilinear multiplication tensor \(U\otimes D_B\to V/I\), assume \(\dim U=2\), every nonzero row is a nonzero linear map, and its total image spans at least three dimensions. Then some constant linear combination of its two-by-two minors in \(q\) is a nonzero nonsquare quadratic form. To see generic rank two, recall that a linear space of maps of rank at most one has common image line or common kernel hyperplane. Indeed two nonproportional rank-one tensors whose sum has rank one share one factor, and any third must share that same factor with both. Apply this to the evaluations \(U\to V/I\); both alternatives contradict the hypotheses. If all the minors are proportional, the nonzero Pluecker vector is projectively constant; the images of all generic evaluations lie in one fixed two-plane, hence so does their total span. Thus the linear system of quadrics has dimension at least two as a vector space. Over \(\mathbb C\) a pencil of independent quadrics cannot consist of squares: the sum of independent squares has rank two. This proves the criterion. A quadratic form of rank at least two is reduced and log canonical: rank two is a crossing, and blowing up the vertex subspace of a rank-\(r\) cone resolves it with discrepancy for the pair \(r-1-2\ge-1\). Apply the estimate on the affine cone of \(q\)'s; on \(q\ne0\) normalization to an affine direction chart is a smooth product with a unit scale. In particular no chart or projected-kernel rank is dropped.

For comparison (illustrative only; the minors proof used below works directly for any fixed pair of row bases), in a projected two-by-two block whose dual parameter map lands in the annihilator hyperplane of a single relation represented by a tensor \(D=\left(\begin{smallmatrix}a&b\\ c&d\end{smallmatrix}\right)\) inside the dual of the tensor product, permute to \(a\ne0\). Left multiplication by \(\left(\begin{smallmatrix}1&0\\-c&a\end{smallmatrix}\right)\) and right multiplication by \(\left(\begin{smallmatrix}a&-b\\0&a\end{smallmatrix}\right)\) give diagonal entries \(a^2,a\det D\), and a final column swap places zeros in both diagonal entries for rank one or two. In this *adapted* basis of the two rows and columns (not necessarily in a prescribed pair of row bases), the two independent diagonal coordinate functionals annihilate the relation, producing the diagonal slice \(p_1 q_1,p_2 q_2\). With no relation the same slice is immediate. In the rank-one normal form with one zero matrix entry the two direction charts read \((ta,b+tc)\) and \((a,tb+c)\) for a coefficient matrix with rows \((0,a),(b,c)\). This familiar calculation alone does not cover projected images of smaller dimension. The minors estimate above instead treats fixed row bases and ranks two, one (including contained variation), and zero of evaluation at a direction all at once; it does not require transverse variation at that direction.

## 5. The local tests

If \(k=0\), \(X=W\) is smooth. If \(k=1\) let \(u\) span \(U\). For \(uD_B\not\subset I_0\) the mixed \(p,b\) block of the Hessian in (1) is nonzero and the pure \(p,p\) block is zero: its quadratic is \((d_pt+d_bt)(ub)\) with \(z\) held zero. This gives a nondegenerate two-variable minor and a suspension \(xy+g\) in analytic splitting coordinates. Normality excludes \(g\equiv0\); [KP, Lem. 4.17(i)] gives rationality, hence canonicity for a Gorenstein singularity. The latter implication follows by the equality of pushforwards of dualizing sheaves on a resolution; a local generator cannot have a pole.

For \(uD_B\subset I_0\), necessarily \(h=2,\ n=m,\ uD_B=I_0\) (when \(h=1,\ n=m+1\)). Write \(uq=sj(q)\) with \(j:D_B\simeq H\). In the moving model (3) the row equals \(-z p(yj(q))\). Some \(p_0\in I_0^\perp\) does not annihilate \(yH\), for otherwise \((y/s)H\subset H\), impossible by the characteristic polynomial of a linear endomorphism and nonconstancy of \(y/s\). Extend \(p_0\) to a moving basis of \(I_z^\perp\). On the slice \(p=\lambda p_z\) the row is \(-z\lambda p_z(yj(q))\). The linear functional of \(q\) is nonzero for small \(z\); at any of its projective zeros an affine direction derivative is nonzero. The divisor is simple normal crossings there (also when the hyperplane is absent). Release the remaining coordinates of \(p\) successively by smooth Cartier inversion, dropping the auxiliary boundary each time. This proves (4). In particular all singular nonsuspension cases left to consider have \(d\ge3\).

Suppose \(k=2\). Let \(W_\mu\subset V\) be the image of \(U\otimes D_B\) before projection. A row \(uD_B\) has dimension \(n>m\), by injectivity for nonzero products and the numerical sieve. Thus no row vanishes modulo \(I_0\). The base-point-free pencil trick, with the fixed point removed *before* applying it, gives:

| \(d\) | \(K-B\) | \(n\) | dimension of kernel before projection | \(\dim W_\mu\) |
|---:|:---|---:|:---|---:|
|4|\(T\)|4|\(h^0(K-2T)=2\)|6|
|5|\(P=K-2T\) generated|3|\(h^0(K-2P)=0\)|6|
|5|\(T(p)\)|3|\(h^0(K-2T-p)\)|5, except 4 when \(e=2,p=o\)|

For the generated \(P=S|_C\), the residual is \((2F-S)|_C\), with no sections: \(H^0(2F-S)=0\) and \(H^1(-4S-2F)=0\) by duality with \(H^1(2S)=0\) on \(\mathbb P^1\times\mathbb P^1\); for \(T(p)\) the trick uses the generated \(T\) and the image is multiplied by the fixed section of \(\mathcal O(p)\). The balanced pencil \(K-2T\) is generated, whereas sections of \(T(o)\) vanish at \(o\) and otherwise impose one condition. In the first line \(m\le3\), and in the other two \(m\le2\). Except when \(e=2,p=o,m=2,I_0\subset W_\mu\), the image modulo \(I_0\) therefore has dimension at least three. Section 4 proves (3) with \(z=0\), hence (4), uniformly in \(\rho\) and in the rank at any individual direction.

### The binary resultant at the negative section

In the exceptional case \(B=2T,\ h=m=2\). Put \(U'=H^0(T)\); capitals \(\operatorname{Sym}^j U'\) denote binary polynomials pulled back by \(f\). With \(a_o\) the section cutting \(o\), we have
\[
 D_B=\operatorname{Sym}^2 U',\qquad U=a_o U',\qquad W_\mu=a_o\operatorname{Sym}^3 U'.
\]
Two independent elements of \(I_0\) are \(a_o\) times independent cubics. Their common zero divisor upstairs contains \(D\) of degree five. If their binary gcd has degree \(t\), that divisor has degree exactly \(1+3t\), including multiplicities. Thus \(t=2\); denote the gcd by \(H_0\). The two residual linear factors span \(U'\). Dividing by \(s\) shows \(H=a_{P_0}U'\) for a fixed effective divisor \(P_0=o+f^*{\rm div}(H_0)-D\) of degree two (identifying the respective line bundles). This does not require \(A\) itself to be a composed pencil. Rather,
\[
 I_z=U' g_z,\qquad g_z=a_{P_0}(s+zy)=a_oH_0+z g_1
       \in H^0(K-T)=H^0(2T+o).
\]
Here \(g_1\) is independent of \(a_o H_0\). The last four-space is \(a_o\operatorname{Sym}^2 U'\oplus\mathbb C v\) with \(v(o)\ne0\), since the kernel of evaluation is the three-space from \(2T\). Moreover
\[
 V=a_o\operatorname{Sym}^3 U'\ \oplus\ vU'.
\]
For a nonzero \(u\in U'\), membership \(vu\in a_o\operatorname{Sym}^3 U'\) would make \(v/a_o\) a pullback rational section of \(\mathcal O_{\mathbb P^1}(2)\), by division by \(u\). Such a section has poles in full pullback fibers with multiplicities, so cannot have pole divisor precisely \(o\). This argument includes \(3o\in|T|\). Dimension gives the asserted direct sum.

Define a linear projection on \(V\) to binary cubics, taking \(a_o H\mapsto H\) and \(vu\mapsto Ju\) for a freely chosen binary quadratic \(J\). It sends \(I_z\) to \(U'H_z\), where \(H_z=H_0+z H_1\). Choose \(J\) so that \(H_1\) is independent of \(H_0\): if \(g_1\) has no \(v\) component this already holds, and otherwise \(H_1\) ranges over all quadratics. We thereby obtain a surjection \(V/I_z\to\operatorname{Sym}^3 U'/(U'H_z)\) of two-dimensional **target** near \(z=0\). In a local frame for this quotient the determinant of multiplication by \(q\) from \(U'\) is a holomorphic linear combination of the original minors. It agrees up to a unit with \({\rm Res}(H_z,q)\): choose an affine coordinate \(w\) with the two roots of \(H_0\) finite. Make \(H_z\) monic and reduce modulo this monic quadratic. The classes of \(1,w\) give bases both for \(U'\) in the affine trivialization and for the target of reduction of cubics. The determinant is the norm of the class of \(q\).

We verify that this resultant defines a log canonical divisor in \((z,q)\). If the roots at zero are distinct, they vary holomorphically and evaluation of a variable quadratic at the two roots gives independent linear coordinates, hence a crossing. For a double root translate \(w\) holomorphically so the monic quadratic is \(w^2-\Delta(z)\), and write the remainder of \(q\) as \(A_0+B_0 w\). These are independent linear coordinates in \(q\), completed by its leading coefficient, varying holomorphically. The determinant is \(A_0^2-\Delta B_0^2\). The discriminant along a nonconstant projective line of quadratics has order one or two at the double root: the discriminant is a nonsingular conic containing no line, and normalization to monic and translation only introduce units. Absorb a square root of a holomorphic unit. For order one the divisor \(A_0^2-z B_0^2\) is log canonical: blow up \(A_0=B_0=0\) with multiplicity two in codimension two. In the two charts the strict equations are \(w^2-z\) and \(1-zw^2\); each is smooth where it vanishes and transverse to the exceptional coordinate. The exceptional boundary coefficient is one. For order two the two components \(A_0=\pm z B_0\) are smooth; on either, the other restricts to the reduced crossing \(zB_0=0\), so smooth Cartier inversion applies. This also explains why replacing \(H_z\) by \(H_0\) can be fatal: the fixed determinant at a double root is a square. Section 4 on the moving bundle now proves (3) in the last case. The cone computation descends at every nonzero \(q\); the argument did not replace a ramified divisor with distinct support.

## 6. From a fixed subbundle to moving centers

Let \(\mathcal Q_d\) be the open parameter space of **embedded**, saturated degree-\(d\) line subbundles \(N\subset E\). Its tangent space at such a point is \(\operatorname{Hom}(N,E/N)\) by the graph description of first-order subbundles. We need the following three bounds:
\[
                \dim\mathcal Q_3\le2,\qquad
                \dim\mathcal Q_4\le1,\qquad |\mathcal Q_5|\le3. \tag{5}
\]
For \(d=3\) the tangent line bundle \((\det E)N^{-2}\) has degree five and at most two sections. For \(d=4\) it has degree three and at most one section unless it is \(T\). If a component had dimension at least two, its general point would satisfy \(N^2=(\det E)/T\), so on a dense open \(N\) would have fixed isomorphism class by finiteness of squaring on \(J\). Embeddings of that class lie in \(\mathbb P H^0(E\otimes N^{-1})\). This stable twist has degree three and at most two sections: otherwise wedging three independent sections is injective on their exterior square, since every bivector in dimension three is decomposable and any saturated line has degree at most one and at most one section. But its determinant has at most two sections. This contradiction proves the middle bound. In particular it covers twists for which \(A=T(p)\) as well as the generated pencil on the balanced scroll.

For \(d=5\), fix \(N\) with quotient \(B'\). A second embedded line must map to \(B'(-p)\) for some \(p\), uniquely determined by the image. The class of the nonsplit extension, as a functional on \(H^0(L)\), \(L=K+B'-N\) of degree eleven, must be a nonzero multiple of evaluation at \(p\), by pulling back and dualizing. The lift is unique modulo rescaling: a nonzero map \(B'(-p)\to N\) would be an isomorphism of degree-five lines, so \(L=K(p)\), for which evaluation at \(p\) vanishes. Three distinct such \(p\)'s would give proportional nonzero evaluations, hence \(h^0(L(-p_1-p_2-p_3))=5\), impossible by Riemann--Roch and the absence of a degree-two pencil. This proves (5) without assuming that the degree-five Quot scheme is reduced.

We give the specialization argument since a bound at closed points alone would lose too much in degree four. On the locus of a fixed degree \(d\), saturation defines a rational map from any irreducible center with general point there to \(\mathcal Q_d\), regular on a dense open. One direct construction uses \(\mathcal Q_d\times C^{(d)}\): the universal embedded line and the tautological divisor send \((N,D')\) to the corresponding twist \(\mathcal O(D')/N\) and its section line. This finite-type morphism is one-to-one on geometric points onto the degree-\(d\) locus by uniqueness of saturation and zeros. Over the generic stratum of any reduced irreducible subvariety therein, its inverse is rational (in characteristic zero a generically one-to-one dominant morphism is birational; apply this after stratifying the source over the subvariety). For fixed \(N\), its proper \(C^{(d)}\)-image is closed and agrees locally with the factorization locus \(b=0\) of (1).

Take an exceptional prime \(P_X\) over \(X\), of log discrepancy \(a\) and center \(Z\). If \(Z\) meets a smooth or suspension neighborhood, \(a\ge1\). Otherwise take the dense open with constant \(d\) and regular saturation map as above; \(d=3,4,5\). Write \(t\) for the dimension of the image under that map. For a general closed image point \(N\) choose an irreducible component \(Y\) of the fiber in \(Z\) of dimension \(\dim Z-t\), taking closure when needed. It is contained in the closed factorization locus of \(N\). At a general point of \(Y\), (4) applies to this subvariety locally. Moreover
\[
            6-d\le\operatorname{mld}(Y;X)\le a+t \tag{6}
\]
with all terms taken on the open neighborhood in (4). To justify the second inequality, take a smooth resolution carrying \(P_X\) as a smooth prime with normal crossings discrepancy support. Over a dense smooth open of \(Z\), the dominant map from \(P_X\) is generically smooth with constant general fiber dimension. Above a general point of \(Y\) a general component dominating \(Y\) has codimension \(t\) in \(P_X\), and its generic point is on no other discrepancy divisor: the relative dimension of each horizontal intersection is smaller and vertical exceptional sets can be removed before taking the general fiber in the saturation image. More explicitly, restrict first to the dense smooth locus in \(P_X\) lying off all other divisors where the map to the smooth open in \(Z\) is smooth and surjective after shrinking \(Z\). Choose \(Y\) meeting that open, and take a component of the inverse image of its smooth part there. It is smooth of codimension \(t+1\) in the resolution. Blowing up at its generic point gives one divisor over \(Y\) with log discrepancy \(a+t\); for \(t=0\) use \(P_X\) itself. With the map to a point in place of the saturation fiber, this is the usual inequality \(\operatorname{mld}(x;X)\le a+\dim Z\) for general closed \(x\in Z\), not an equality for arbitrary minimal log discrepancies. The fiber version is stronger here since each such fiber stays inside one \(S_N\).

By (5) the loss \(t\) is at most \(2,1,0\) respectively, strictly less than \(6-d=3,2,1\). Thus every exceptional prime has \(a\ge1\). This proves the theorem in both Maroni strata and for every stable bundle in question.

## References

* [BK] A. Braverman and D. Kazhdan, [*Automorphic functions on moduli spaces of bundles on curves over local fields: a survey*](https://arxiv.org/abs/2112.08139), Conjecture 3.6(3).
* [KP] D. Kazhdan and A. Polishchuk, [*Schwartz kappa-densities on the moduli stack of rank 2 bundles near stable bundles*](https://arxiv.org/html/2408.10551v3), Conjecture B, Lemmas 4.8 and 4.17(i).
* [D] O. Debarre, [*On a conjecture of Kazhdan and Polishchuk*](https://arxiv.org/html/2411.02069v1), Conjecture 1(c), Theorem 2, and Proposition 4.
* [M] A. Maroni, [*Le serie lineari speciali sulle curve trigonali*](https://doi.org/10.1007/BF02418090), Ann. Mat. Pura Appl. 25 (1946), 341--354, §§1--3 and eq. (1).
* [PV] N. Penev and R. Vakil, [*The Chow ring of the moduli space of curves of genus six*](https://arxiv.org/abs/1307.6614), Sections 3.2--3.5 and 4.7.
* [LN] H. Lange and P. E. Newstead, [*Higher rank BN-theory for curves of genus 6*](https://arxiv.org/pdf/1703.09024), Section 2 and Propositions 7.1(v), 7.2(ii).
* [F] O. Fujino, [*Log canonical inversion of adjunction*](https://arxiv.org/abs/2308.03498), Theorem 1.1.
* [EM] L. Ein and M. Mustata, [*Jet schemes and singularities*](https://arxiv.org/abs/math/0612862), Theorem 8.1.
* [Elkik] R. Elkik, [*Rationalite des singularites canoniques*](https://doi.org/10.1007/BF01393930), Invent. Math. 64 (1981), 1--6.

# Cohomology bounds and local equations for the section variety of a hyperelliptic curve of genus five

## Abstract

For a stable bundle of rank two and degree nine on a smooth complex hyperelliptic curve of genus five, the sharp bounds for the dimensions of its spaces of sections and first cohomology are $h^0(E\xi)\le 5$ and $h^1(E\xi)\le 4$ (whereas $h = h^1(B)\le 2$ for the quotient line bundle $B$; any putative stronger bundle bounds $h^0\le 4, h^1\le 2$ are false). We construct an explicit stable extension with tuple $(d,h,k,n,m,\rho,r) = (3,2,2,4,3,1,4)$ on $y^2=1+x^{12}$, refuting as an abstract assertion any forty-row stability classification that omits it (no unpublished draft table is attached or authenticated here). We also compute the exceptional incidence scheme for the pencil-square subbundle by factoring divisors in a canonical linear system with one base point. This gives exact local equations, independent of the branch polynomial, including at two simultaneous ramification points. We determine the corrected list of forty-one positive-obstruction rows. By bounding the dimension of families of embedded sublines and slicing the center of a divisor, we pass from fixed-subline estimates to all centers. We obtain a proof of the rational-singularity assertion in the hyperelliptic genus-five case.

## 1. Notation and two sharp bounds

Let \(\pi:C\to{\mathbb P}^1\) be the double cover, \(H=\pi^*{\cal O}(1)\), and \(i\) its involution. We use additive notation for line bundles. Every incidence variety below carries its natural scheme structure. We have \(K_C=4H\) and \(\pi_*{\cal O}_C={\cal O}\oplus{\cal O}(-6)\). Let \(E\) be stable of rank two and degree nine. Tensoring by a degree-zero line bundle preserves stability, so all bounds below apply to every twist. Write
\[
 F_E=\{(\xi,[s]):\xi\in\operatorname{Pic}^0 C,\quad 0\ne s\in H^0(E\xi)\}/\text{scaling of }s.
\]
At a chosen point absorb the twist in \(E\); let \(A\subset E\) be the saturation of the section, \(B=E/A\), \(d=\deg A\). Stability gives \(0\le d\le4\). Our invariants are
\[
 h=h^1(B),\quad k=h^0(A),\quad n=h^0(B)=5-d+h,\quad m=h^1(A)=4-d+k,
 \quad \rho=\operatorname{rk}\partial_e,\quad r=h^1(E)=m+h-\rho.
\]
Here \(\partial_e:H^0(B)\to H^1(A)\) is induced by the extension class \(e\). In particular \(h^0(E)=r+1\). Clifford's theorem applied to \(K-B\), of degree \(d-1\), gives \(h\le2\).

**Proposition 1.** One has \(h^0(E)\le5,\ h^1(E)\le4\), with simultaneous equality possible on every such curve.

*Proof.* Split \(\pi_*E=\bigoplus_{j=1}^4{\cal O}(a_j)\); Euler characteristic gives \(\sum a_j=-3\). Stability gives \(H^0(E-3H)=0\) (the notation denotes tensoring). Thus \(a_j\le2\). Finite flat duality gives \((\pi_*E)^\vee=\pi_*(E^\vee(6H))\); \(E^\vee(6H-4H)\) has negative slope. Thus \(a_j\ge-3\). With two nonnegative entries their sum is at most three; with three nonnegative entries their sum is at most zero. The cases of at most one or all four nonnegative entries are immediate. This proves the bounds.

Take \(A=2H,\ B=2H(q)\). The extension space is \(H^0(4H(q))^\vee=H^0(4H)^\vee\), using the canonical inclusion. Take for \(e\) evaluation at a point of the binary quartic linear system, i.e. evaluation of quartics at a point of the base projective line. The connecting form on two spaces of binary quadratics is evaluation of their product, hence has rank one. Any destabilizing line must map to the degree-five quotient by an isomorphism, splitting the extension. Thus \(E\) is stable and has five independent sections. \(\square\)

## 2. The numerical filter and a stable missing row

Here is the complete numerical enumeration in compressed form. In each listed window \(k\) takes every integer in the indicated range, \(n,m\) are as above, and **all** \(0\le\rho\le\min(n,m)\) are included. These are necessary arithmetic conditions, not sufficiency for stable realizability.

| \(d\) | \(k\) | number for \(h=0\) | number for \(h=1\) | number for \(h=2\) |
|---|---|---:|---:|---:|
|0|1|6|0|0|
|1|1|5|5|0|
|2|1,2|8|9|0|
|3|1,2|6|7|7|
|4|1,2,3|6|8|9|

Indeed \(k\le1+\lfloor d/2\rfloor\); the bound for \(h\) is \(0\) for \(d=0\) and \(1+\lfloor(d-1)/2\rfloor\) otherwise. Summing the stated intervals gives 76 rows, 45 with \(h>0\). Exactly four of those 45 have \(r=5\), and Proposition 1 excludes them. There is no valid deduction that a fifth row, \((3,2,2,4,3,1,4)\), should also be removed.

**Proposition 2.** The latter row occurs for a stable bundle with a section generating a saturated line of degree three.

*Proof.* Use the smooth projective completion of \(y^2=1+x^{12}\). Put \(p=(0,1)\), \(A=H(p), B=3H\). The extension space is dual to \(H^0(6H-p)\). In the affine trivialization its basis consists of \(x,x^2,\ldots,x^6,y-1\); these seven sections are independent and Riemann–Roch gives dimension seven. The products from \(H^0(K-A)H^0(B)\) span exactly \(x{\mathbb C}[x]_{\le5}\): the factors are \(x{\mathbb C}[x]_{\le2}\) and \({\mathbb C}[x]_{\le3}\). Set \(e(xP)=P(1)\) and \(e(y-1)=0\). The connecting matrix in the displayed monomial bases is the all-ones three-by-four matrix. Thus \(h^0(E)=5\).

A destabilizing line would lift \(B\) or \(B(-u)\) for some \(u\in C\). The former would split the extension. By duality, the latter requires \(e\) to be proportional to evaluation at \(u\) in the *entire* seven-dimensional space. On the displayed six-dimensional product subspace the nonzero projective evaluation specifies \(x(u)=1\) by the degree-five Veronese map: the product linear system after removing its fixed divisor is the base pencil to the fifth power. A point of the fixed divisor gives zero on that subspace, not \(e\). At either point over 1 the last coordinate \(y-1\) is nonzero, since \(y^2=2\). This contradicts the defining value of \(e\). Hence the extension is stable. A nonzero section of \(A\) has saturation \(A\) in \(E\), as \(B\) is locally free. The other entries of the row follow from Riemann–Roch. \(\square\)

Thus the specific list of forty rows is false, even after correcting the meanings of \(h,r\). Forty-one rows pass the sharp bound in the positive-\(h\) part. In fact each of those forty-one rows is realized. The counterexample refutes a classification, not the rational-singularity conjecture.

**Proposition 2a (realizability).** For \(h>0\), the complete table consists of the intervals above intersected with \(r\le4\).

*Proof.* Choose \(A=(k-1)H+D_0,\ K-B=(h-1)H+D_1\), where residual divisors of the required degrees are general with distinct, unramified projected points. Removing pairs gives the desired section dimensions, as explained in Section 4. Let \(t=4-d,\ M=K+B-A\), and let \(T=iD_0+iD_1\). The product space in \(H^0(M)\) is \(s_T{\mathbb C}[x]_{\le C_0}\), \(C_0=m+n-2\), by multiplying binary forms. The restriction map on duals has kernel dimension
\[
 J=13-2d-(C_0+1)=5-h-k.
\]
A destabilizing subline must be \(B(-D)\) with \(\deg D\le t\); equivalently \(e\) belongs to the affine span of evaluations and jets on that length-\(t\) divisor (or a shorter one). This cone has dimension at most \(2t\): the divisor has at most \(t\) parameters, its dual evaluation space at most \(t\). Include zero throughout.

For \(0<\rho<\min(m,n)\), take sums of evaluations at \(\rho\) distinct general base points with nonzero independent coefficients. Vandermonde matrices give rank exactly \(\rho\). Varying nodes and coefficients has differential of rank \(2\rho\), by Hermite interpolation in degree \(C_0\ge2\rho-1\). Their lifts have dimension \(J+2\rho\). For rank zero use \(J\); for full possible rank use \(J+C_0+1\) because maximal rank is nonempty open. If that dimension exceeds \(2t\), some stable lift exists. Substituting the displayed integer ranges leaves precisely the following five cases with \(r\le4\):
\[
 (d,h,k,\rho;J,t)=(1,1,1,1;3,3),\
 (2,1,1,0;3,2),\ (2,1,2,1;2,2),\
 (3,1,2,0;2,1),\ (3,2,1,0;2,1).
\]
For the last two the kernel is a projective line and the unstable curve is the image of \(C\) under the complete linear system \(|M|\), of degree eleven. This system is base-point-free by Riemann–Roch and has nondegenerate image in projective six-space, hence cannot contain a line as a component.

For the rank-zero case with \(t=2\) the kernel is a projective plane. If a functional in it has a minimal supporting divisor of length at most two, isolate the distinct projected points by polynomial interpolation. Away from the finite set of branch values and \(\pi(T)\), a single sheet maps its entire local jet algebra isomorphically onto the jet algebra of the base; multiplication by \(s_T\) is a unit. Thus a projected point outside that finite set can occur in a minimal support only with both its sheets present. This consumes both lengths; requiring cancellation on polynomials fixes the ratio of the two evaluations, giving at most a curve of projective classes. Divisors supported entirely over the fixed finite set have finitely many choices of multiplicities and span at most projective lines. They do not fill the plane.

For either remaining rank-one case fix a general base point \(a\) away from all those exceptional values and restrict to functionals projecting projectively to \(\mathrm{ev}_a\). This fiber off the kernel is affine \(J\)-space. A minimal support of length at most \(t\) must contain a point over \(a\): include \(a\) in the interpolation and separate its value. If the support lies over the finite exceptional set enlarged by \(a\), each of the finitely many possibilities spans at most projective dimension \(t-1<J\). Otherwise a moving projected point requires both sheets, by precisely the preceding argument. It is impossible when \(t=2\). When \(t=3\) the support consists exactly of one point over \(a\) and the two over the moving point. Normalize its contribution at \(a\) to one. Cancellation at the moving point leaves one free coefficient, hence dimension at most two including the moving point, less than \(J=3\). The interpolation invoked here merely prescribes jets at projected supports of total length at most \(t\) and, if necessary, a further value at \(a\); in these cases \(C_0\ge t\). Nonreduced support on one unramified sheet is covered by the jet argument. This proves stable realizability throughout. \(\square\)

**Proposition 3.** There are at most four saturated degree-four sublines of \(E\), counting distinct embeddings up to scalar, not scheme multiplicities.

*Proof.* Fix one, \(L\), and write \(B_0=E/L,\ M=K+B_0-L\). Any other is \(B_0(-u)\) under projection. Two embeddings of the same degree-four line \(N\) differ only by a scalar: the stable bundle \(G=E(-N)\) has degree one; two independent sections either generate a line of degree at most zero, which is impossible, or their wedge vanishes at a point where a nonzero linear combination vanishes. The latter would yield a positive-degree subline of \(G\). Distinct points cannot be linearly equivalent in degree one. For the resulting distinct \(u_j\), \(H^0(M(-u_j))\) lies in the fixed kernel of the nonzero extension functional. Since \(h^0(M)=5\), each such subspace is the same hyperplane (a base point cannot occur). Thus \(h^0(M-\sum u_j)\ge4\). A line bundle of degree at most five cannot have four sections, by Riemann–Roch and Clifford. Hence there are at most three such points. \(\square\)

## 3. What inversion of adjunction actually says

Fix the *embedded* line \(A\), and let \(S\) denote the locus of sections of its twists in \(F_E\), locally at the point under consideration. This locus is smooth: it is locally \(C^{(d)}\), by sending the section to its zero divisor. A useful local presentation comes from algebraic two-term cohomology complexes of the Poincaré twists of \(A,E,B\). For example, after choosing a local Poincaré bundle, twist by a sufficiently large fixed effective divisor and take evaluation on it; the resulting locally free complexes are compatible with the short exact sequence. Split their degreewise exact sequences locally and remove invertible submatrices on source and target simultaneously. The upper equations in a projective section chart have the form
\[
 U(t)(1,z)^{\mathsf T}+M(t)b=0,
\]
and the lower equations are \(V(t)b=0\). Here \(t\) is a Jacobian coordinate, \(z\) accounts for \(k-1\) internal section directions, and **all** \(n\) quotient coordinates \(b\) are retained. The derivative of the upper equations in \(t\) has rank \(m\): its dual is injective multiplication by the nonzero section \(s\) on \(H^0(K-A)\). Thus the upper equations define a smooth ambient \(W\); \(S=(b=0)\) has codimension \(n\) in it. The remaining \(h\) equations define \(X=F_E\) locally. Debarre's theorem guarantees the required normal complete intersection structure. No division by a connecting-matrix minor is used.

Blow up \(S\) in \(W\), with exceptional divisor \(T\). Write \(\mathfrak b=I_X{\cal O}_{\widetilde W}(T)\) for the weak transform ideal, and \(I_Z=\mathfrak b{\cal O}_T\). The scheme \(Z\) is the incidence of a pair of nonzero sections of \(A\xi,B\xi\), projectivizing each. In particular it is independent of \(e\). Scheme-theoretically it is the fiber
\[
 \{(D,D')\in C^{(d)}\times C^{(9-d)}:\ {\cal O}(D'-D)=B-A\}.
\]
This follows functorially: an effective relative Cartier divisor determines a line bundle with a section up to multiplication by a unit from the base, and conversely. Moreover, whenever a coordinate elimination produces a closed subscheme germ abstractly isomorphic to the incidence subscheme $Z$ inside a smooth ambient germ of the same dimension $6 = 4 + (3-1)$ (and with the projective coordinates valid on the local ring), lifting the quotient isomorphism to a map of smooth local rings whose differential matches cotangent spaces and complements the linear part of the ideal yields—by Nakayama's lemma and the complex-analytic inverse function theorem—an ambient analytic isomorphism identifying the embedded ideals, and hence preserving the log canonicity of $(T, I_Z^2)$ without applying intrinsic inversion directly to an unverified normal $Z$. Since \(D+iD\sim dH\), replacing \(D\) by \(iD\) identifies the fiber with factorizations of the divisors in \(|B-A+dH|\). The latter is a projective four-space; the addition map on symmetric products is finite, flat (source and target smooth of the same dimension), and surjective. Thus \(Z\) is pure of dimension four. The weak-transform equations form a regular sequence along \(T\), and their quotient is flat in the exceptional parameter there: the \(h\) restrictions cut out the expected codimension on the smooth divisor \(T\). In particular the weak and strict transforms agree locally there.

For an **ambient** divisorial valuation \(v\) centered over \(S\), the exact comparison is
\[
 A(v;W,I_X^h)=A(v;\widetilde W,T+\mathfrak b^h)+(n-h)v(T).
\]
It follows from the relative canonical coefficient \(n-1\) and ideal factorization with one copy of the exceptional parameter. For \(h=2\) the shift is \(n-2\); for \(h=1\) it is \(n-1\), **not** \(n-2\). If \((T,I_Z^h)\) is log canonical, hypersurface inversion gives nonnegativity of the first term near the relevant part of \(T\). Thus the bound is \(n-h=5-d\) when \(v(T)\ge1\). Embedded inversion for the normal lci \(X\) compares **minimal log discrepancies along proper closed subsets**, not the same divisor on two different function fields. See Ein–Mustaţă, Theorem 8.1, with trivial lci-defect ideal, and Kawakita. These statements concern algebraic pairs including ideal exponents. The schemes and blowups above are algebraic; coordinates on a smooth curve or its separated sheets below can equivalently be taken étale-locally, or in analytic germs of these algebraic pairs. Analytifying an algebraic log resolution preserves its discrepancy and ideal orders. A formal exponential by itself is not an algebraization argument.

## 4. Retaining the section directions

We record a uniform method for checking the exceptional ideal, including the lower-rank windows. Throughout this section, the degeneration center retains all projective directions $[v]$ above $|A|$ with zero normal parameter (so the limit $(f, [v], u=0)$ corresponds to a constant section along the normal slice). One distinguishes strictly between slices with fixed $f$ (valid away from base-point collisions) and slices where roots move (mandatory whenever a moving root collides with a marked residual point, in which case the corresponding factor cannot be set to zero prematurely and one works with the full leading-coefficient ideal rather than closed-point equations). Put \(a=k-1,\ c=h-1\) for \(h>0\). Write the divisors for \(A\) as \(aH+D_0\), and \(K-B=cH+D_1\), with no conjugate pairs in either residual divisor. This description follows by removing fibers: a function on a hyperelliptic curve of degree at most five that does not factor through the pencil would give a birational image in \({\mathbb P}^1\times{\mathbb P}^1\) of bidegree \((2,e)\), of arithmetic genus \(e-1<5\). Fixed residual divisors therefore do not move. Let \(P_0,P_1\) be the polynomials for their projected roots **with multiplicity**. Choose infinity avoiding all relevant roots; work near a monic moving polynomial \(f\) of degree \(a\) representing the chosen section inside \(|A|\). Put \(S_f=P_0 f\).

The normal slice to \(|A|\) in \(C^{(d)}\) has tangent image in \(H^1({\cal O})\) the annihilator of multiplication by the section on \(H^0(K-A)\). Indeed the differential of the Abel map is dual to restriction of differentials to the effective divisor. In the binary quartics the annihilated subspace is exactly the multiples of \(S_f\). Thus a normal variable is a functional \(\lambda\) on \(R_f={\mathbb C}[x]/(S_f)\), including jets at repeated roots. The differential of the obstruction of a quotient section is its cup product with the Abel displacement. By dual multiplication the first normal equations on \(T\), retaining \(f\), are
\[
 \lambda(x^j P_1 v\bmod S_f)=0,\qquad 0\le j<h,\qquad [v]\in{\mathbb P}({\mathbb C}[x]_{\le n-1}).
\]
This uses \(K-A=(m-1)H+iD_0\) and \(B=(n-1)H+iD_1\). It is independent of the rank of \(\partial_e\). Along fixed \(f\) and projective section directions the zeroth obstruction vanishes. The indicated normal degeneration is the algebraic deformation to the normal cone of the smooth pencil stratum (locally choose regular parameters transverse to it). Divide the equations by the deformation parameter once. Wherever their restrictions are a regular sequence, the family of their common zero schemes is flat there, by the regular-sequence criterion. Log canonicity of the special ideal pair suffices near a point of the zero section: apply lower semicontinuity of the log canonical threshold for ideals in a smooth characteristic-zero family to the constant section of the parameter space, and use the scaling isomorphism for nonzero parameter. Equivalently use inversion on the special Cartier fiber and generic restriction on an embedded resolution. A smooth slice with log canonical restricted ideal suffices, by repeated hypersurface inversion; the restricted ideal must have the specified codimension. These arguments do not require the absence of even-order terms in a Čech parametrization.

**One equation.** If \(S_f\nmid P_1\), take a one-dimensional normal slice \(\lambda=p\lambda_0\) detecting a nonzero coefficient of \(v\). At the given \(f\) the equation is \(p\) times a nonzero linear form in the projective \(v\)'s, hence is reduced normal crossings. If \(S_f\mid P_1\), then \(a\ge1\) and \(P_1=S_f L\) with \(\deg L=a-1\). Move \(f\) in the affine line \(f+\epsilon\). Modulo \(P_0(f+\epsilon)\) the remainder of \(P_1\) is that of \(-\epsilon P_0L\), which is nonzero to first order since \(f\nmid L\). Select a local functional detecting that coefficient at \(v=1\). The equation on this slice is \(p\epsilon\) times a linear form in \(v\) nonzero as a form at \(\epsilon=0\). Where this form vanishes it gives another independent local coordinate by differentiation in a projective direction. This handles all \(h=1\) windows on the exceptional divisor, including moving, repeated roots.

**Two equations away from the pencil-square case.** Here \(d=3,4\) and \(P_1\) has degree zero or one. Cancel common factors with the modulus (unused functional coordinates are smooth factors). If the residual algebra at a fixed \(f\) has two distinct support points, choose two evaluation functionals. Row operations give \(p\,v(x_1),q\,v(x_2)\); the independent linear forms in the projective coordinates give log canonicity of the ideal with exponent two. Indeed the product divisor of the two equations is reduced normal crossings and \(2\min(\alpha,\beta)\le\alpha+\beta\). If a single residual point has length at least three, absorb the unit factors, use local coordinate \(x\) centered there and take only the constant- and second-coefficient functionals. After subtracting the root from the second row the equations are \(p v_0+q v_2,\ q v_1\), with \(v_j\) the coefficients up to order two. The divisor \(q v_1(p v_0+q v_2)=0\) is log canonical along \(q=0\) by inversion on \(q=0\), where the restriction of the other factors is \(v_1 p v_0\). The \(v_j\) are independent as linear forms since \(n\ge3\). This suffices over the zero normal section. For \(k=1\) the residual length is at least three.

For \(k=2\) first cancel \(\gcd(P_0,P_1)\) before moving the single root of \(f\). The residual fixed polynomial has degree one or two. If a fixed root and the moving root are distinct, use evaluations at both; the moving evaluation may acquire a single factor \(z\) if it meets the unremoved linear \(P_1\). The resulting independent-coordinate products remain reduced normal crossings. If all roots coincide, the length-three case applies unless the residual fixed polynomial has degree one; here the remaining \(P_1\) is a unit (or constant). Up to choices of coordinates the algebra is \({\mathbb C}[x]/(x(x+z))\); multiplication by \(x\) yields the first model below. This argument includes the case where the moving root, rather than a fixed root, is the simple root of a double-plus-simple divisor. For \(k=3,d=4\), two distinct roots away from the marked fiber again work; a double root away from it gives the second model below. The marked cases are handled exactly in the next section.

In the two models write the quotient remainder \(R+Sx\); its coefficients are independent linear coordinates on the affine cone of quotient sections because restriction of degree at least one polynomials onto a length-two subscheme is onto. On projective space, near the vanishing of both they are independent affine coordinates after division by a complementary linear form. The equations are
\[
 pR+qS,\quad q(R-bS) \qquad\text{or}\qquad
 pR+qS,\quad -p dS+q(R-bS)
\]
for modulus \(x(x+b)\) or \(x^2+b x+d\), respectively. Blow up \(R=S=0\). Divide both equations once by the exceptional parameter. On \(S=uR\) the first divided equation eliminates \(p=-qu\); on \(R=uS\) it eliminates \(q=-pu\). On that smooth hypersurface the boundary including the exceptional divisor is, respectively,
\[
 Rq(1-bu),\quad -Spu(u-b);
 \qquad Rq(1-bu+du^2),\quad -Sp(u^2-bu+d).
\]
Each is a normal-crossing product locally: in the third expression any root has \(u\ne0\) and the derivative in \(b\) is nonzero; in the fourth the derivative in \(d\) is one. In the second \(u,u-b\) are independent. These charts also describe the open set where \(R\) or \(S\) was already a unit (or one can use the same ratios there). By hypersurface inversion and the minimum inequality the exceptional ideal with exponent two is log canonical. In this computation the blowup has relative canonical coefficient one and the two pulled-back equations have one exceptional factor each; hence exactly one exceptional boundary must be retained after division.

## 5. Exact factorization at the marked double fiber

Suppose \(A=2H,\ B=2H(q)\). Then the linear system in Section 3 is \(|K(q)|\). It consists exactly of \(q+\pi^*Q\), with \(Q\) any binary quartic divisor. The following computations take place in this actual linear system; they require no deformation of a smooth curve to a singular curve.

First let the chosen section of \(A\) have a double fiber over \(\pi(q)\). Move that base point to zero. If \(q\) is ramified, take a local parameter \(t\) with \(x=t^2\). The degree-four divisor near \(4q\) is described uniquely by its monic polynomial
\[
 D(t)=U(t^2)+tV(t^2),\qquad U=x^2+b x+d,\quad V=a x+c.
\]
The incidence condition is \(D(t)\mid tQ(t^2)\). This is exact for the entire projective space of quartics, including vanishing top coefficients: other zeros of the quartic need not lie in the chosen disk. The quotient is a polynomial of degree at most five, uniquely \(U'(t^2)+tV_2(t^2)\), both terms having coefficients of \(x\)-degree at most two. Its even-product equation is \(U U'+xV V_2=0\); the odd-product equation recovers \(Q\). Consequently \(U'\) is uniquely eliminated and the only condition is \(U\mid xV V_2\), with \([V_2]\in{\mathbb P}^2\). Each step is polynomial division by a monic polynomial, hence works over local base rings, not only on points.

If \(q\) is unramified, the moving divisor of degree four near \(2q+2i(q)\) has monic degree-two equations \(U_+,U_-\) on the two sheets, using \(x\) on each. Take \(q\) on the plus sheet. Divisibility now reads \(U_-\mid Q,\ U_+\mid xQ\). Put \(Q=U_- V_2\) and write \(U_-=U_++ax+c\). We obtain the very same condition \(U\mid x(ax+c)V_2\), now with \(U=U_+\). No assumption on the other branch points has appeared. The coordinate choices can be implemented étale-locally: at a branch point rescale a uniformizer by the square root of a regular unit in the local étale extension. At disjoint clusters the product decomposition of symmetric powers is étale, and divisor restrictions commute with this base change.

Write \(V_2=k_0 U+l x+m_0,\ s=c-ab,\ W=m_0-b l\). Dividing by \(U\) gives the exact two equations
\[
 H_1=s W-a d l,\qquad H_2=-d\{a W+(s+ab)l\}.
\]
Both projective coordinate changes are triangular of determinant one (order the coordinates by decreasing degree). In particular this computation has not fixed one projective chart. The weights of \((a,s,b,d,l,W)\) on the \(k_0=1\) chart are \((1,3,2,4,2,4)\) in the ramified presentation and \((1,2,1,2,1,2)\) in the unramified presentation. The equation degrees are respectively \((7,9)\) and \((4,5)\). In these coordinates no branch-polynomial coefficient occurs at *any* order. This is a coordinate-invariant substitute for assuming an unverified filtration on a specific system of Abel coordinates.

For the weights above the families are constant after the indicated exact changes of coordinates; alternatively the homogeneous complete intersection has a flat weighted deformation to itself. No universal upper bound on perturbation weights in arbitrary coordinate systems is required.

Here is a resolution computation on the affine cone of projective coordinates, away from its vertex in \((k_0,l,W)\). Suppress \(k_0\), a free variable. The normal hypersurface \(sW=adl\) is regular in codimension one: its singular set has \(s=W=0\) and at least two of \(a,d,l\) zero, hence has codimension at least three in the hypersurface. Blow up the ideal \((s,a)\) on this hypersurface. On the \(a\)-chart one has \(s=u a,\ uW=dl\); blow up \((u,d)\) there. Its support is empty on the overlap with the other chart when \(u=0\), so the second operation glues with the identity there. The other first chart has \(a=u s,\ W=u d l\). The resulting three smooth charts give, in order,
\[
\begin{array}{c|c}
 (s,l)=(vda,vW) & -a W d(1+v b+v^2 d)\\
 (s,d,W)=(ua,vu,vl) & -l a u v(u+v+b)\\
 (a,W)=(us,udl) & -l s d(1+u b+u^2d).
\end{array}
\]
The right column is the pullback of \(H_2\). Both morphisms are small: the first can have positive-dimensional fiber only along \(s=a=W=dl=0\); the second is the ordinary small resolution along the vertex \(u=W=d=l=0\) times smooth parameters. Each exceptional fiber over these loci has dimension at most one, and neither exceptional set contains a divisor. The hypersurface is Gorenstein, so the composite is crepant. On the first and third charts a zero of the last factor has nonzero derivative in \(b\) (respectively \(v\) or \(u\)); on the middle chart that derivative is one. The products are therefore locally products of four, five or four independent parameters, omitting unit factors. The two remaining projective charts are covered by the same homogeneous calculation: passage from the punctured cone to projective space is a smooth multiplicative-group torsor. By inversion first on \(H_1\) and then by the ideal versus product inequality, the exceptional ideal with exponent two is log canonical above the entire fiber.

## 6. Two distinct fibers, including two ramification points

Suppose the degree-four divisor consists of the fiber over \(\pi(q)\), counted once, and another, distinct fiber. The two length-two clusters are separated. Each cluster lies over a monic quadratic norm \(N_j(x)\): for two unramified sheets with coordinates \(\alpha,\beta\) it is \((x-\alpha)(x-\beta)\), and for a ramified divisor with equation \(t^2+u t+v\), it is \((x+v)^2-u^2 x\) in the translated coordinate \(x=t^2\). The quadratics are relatively prime near the chosen point. The Chinese remainder theorem gives projective linear coordinates on quartics: the coefficient of \(N_1N_2\) and the two linear remainders \(l_jx+m_j\), using a translated \(x\) at each point. Division and the inverse use only the unit resultant of the two norms.

At an unmarked unramified cluster the conditions are \(Q(\alpha)=Q(\beta)=0\); eliminate \(m\) to get \(l(\alpha-\beta)=0\). At an unmarked ramified cluster reduce \(lt^2+m\) modulo \(t^2+ut+v\); the remainder is \(m-lv-lut\), yielding \(lu=0\). At a marked unramified cluster the conditions are \(\alpha Q(\alpha)=Q(\beta)=0\), hence \(l\alpha(\alpha-\beta)=0\). Finally, at a marked ramified cluster one divides \(t(lt^2+m)\) by \(t^2+ut+v\); the remainder is \(luv+(m+l(u^2-v))t\), yielding \(luv=0\). The monic norm is zero modulo the corresponding local divisor, so using the linear remainders here loses no condition, even on a nonreduced base.

Thus on all projective charts the ideal is
\[
 (l_1 A_1 A_2,\ l_2 A_3),
\]
where the three \(A_j\) are independent local coordinates in the smooth four-dimensional divisor base. The homogeneous coordinates are the unused quartic coefficient and \(l_1,l_2\). The product divisor is normal crossings. This covers *all four* combinations of ramification of the two fibers. In particular the often-suppressed case where both fibers are ramified is not an additional assumption.

For comparison, consider a first-order presentation \(t_2 w+t_1 z e,\ z(t_1 w+(t_2-u t_1)e)\), with \(w=ue-d_1,\ e=1+d_1\), at the chart with \(d_2=1,\ u=w=1\) at the origin. Eliminating \(t_2\) leaves \(-t_1 z(d_1+z e^2/w)\). The last factor has partial derivative one in the *free* direction \(d_1\); setting \(d_1=0\) before testing crossings creates a spurious double factor. The direction \([d_1:d_2]=[0:1]\) is not a single point of the projective plane if the third homogeneous coordinate is free. The exact cluster calculation proves the full-ideal result without extrapolating a jet at one value of that free coordinate. The reported arithmetic cancellation \(1/3-(1-c)/2+(1-3c)/6=0\) and the determinants of the two triples \((t,d_1+z,t+z)\), \((t,z,d_1+z)\) in coordinates \((t,z,d_1)\) are indeed zero, minus one, and one, respectively. These numerical facts alone would not show that a transverse Taylor expansion is uniform along an entire positive-dimensional center.

## 7. The Čech check and its scope

With an unramified infinity, \(y^2=f_{12}(x)\), use the preimages of the two standard affine charts. The intersection is affine. In the coordinate ring on it the even part is Laurent polynomials and the odd part is \(y\) times Laurent polynomials. Modulo the two chart rings, all even powers disappear, and the only surviving odd exponents of \(x\) are \(-1,\ldots,-5\), since \(y x^{-6}\) is regular at infinity. Thus the formal transition \(\exp(yT)\), \(T=\sum_{j=1}^5 t_j x^{-j}\), gives formally étale parameters by its differential. Its even and odd coefficient series are \(\sum f^j T^{2j}/(2j)!\) and \(\sum f^j T^{2j+1}/(2j+1)!\), multiplying the second by \(y\). The completion is in the parameter ideal: the untruncated exponential is **not** a Laurent polynomial. The preceding incidence construction supplies the algebraic geometry, rather than treating a formal exponential as a regular function on an algebraic overlap.

One can check independently the proposed ramified initial coefficients by the following triangular computation. Write \(\Gamma=\exp(\sum_{j=1,3,5,7,9}t_j U^j)\). Start with \(F=1+z U^2+d U^4\). In order \(j=5,6,7,8,9\), cancel \([U^j]\Gamma F\) by inserting its negative as \(t_j\) for odd \(j\), or as the coefficient of \(U^j\) in \(F\) for even \(j\). At each step the pivot is one and previous coefficients are unchanged. Start next with \(F'=v_0+v_2 U^2+v_4 U^4\); cancel its upper coefficients at 6 and 8 the same way, keeping the five times fixed. Put \(G_i=[U^{5+2i}]\Gamma F'\) for \(i=1,2\). A compact recipe to check the polynomials by hand is \(E_0=1,\ j E_j=\sum_{l\le j}l t_l E_{j-l}\) for the coefficients of \(\Gamma\), then convolution with \(F,F'\). The result has the following short form:
\[
 s=t_3-t_1^3/3,\quad b=z+t_1^2/2,\quad D=d+s t_1+t_1^2b/2+t_1^4/8,\quad e=t_1^2/2-b,
\]
\[
 l=v_2+ev_0,\quad W=v_4+e v_2+(s t_1+3t_1^4/8-t_1^2 b/2+b^2-D)v_0,
\]
\[
 G_1=sW-t_1Dl,\qquad G_2+bG_1=-D(t_1W+(s+t_1 b)l).
\]
The triangular cancellation includes *both* even upper coefficients for each input. This is an initial-semigroup calculation; equality to all orders for an arbitrary smooth curve in these same Abel coordinates does not follow from it. Section 5 proves the required actual incidence ideal in different, algebraic coordinates.

## 8. Moving centers

For a fixed \(E\) write \(Q_d\) for the open Quot scheme of saturated embedded sublines of degree \(d\). The following dimension bound concerns **embeddings**, not only their images in the Picard variety.

**Proposition 4.** \(\dim Q_2\le2,\ \dim Q_3\le1\).

*Proof.* Write \(L\subset E\), \(N=\det E-2L\). The tangent space to \(Q_d\) is \(H^0(N)\), by the graph description of a first-order subline. Its map to the tangent space of the Picard variety at \(L\) is, up to sign, the connecting map
\[
 H^0(N)\longrightarrow H^1({\cal O})
\]
for the extension \(0\to{\cal O}\to E(-L)\to N\to0\). Indeed a graph on two trivializing charts changes the transition of the subline by the upper-right extension cocycle multiplied by the graph section. The tangent of \(L\mapsto N\) differs by the nonzero scalar \(-2\).

If a component exceeds the proposed dimension, Clifford bounds its general tangent dimension by three for \(d=2\), or two for \(d=3\). Equality with the component dimension follows. At a general smooth point of the reduced component its tangent is then the full graph tangent space. In the two cases \(N=tH(p)\) with \(t=2\) or \(1\) respectively: degree five with three sections, or degree three with two, gives exactly that description by the hyperelliptic pencil decomposition. The point \(p\) is unique. Thus the image of the tangent map to the Picard variety lies in the tangent line to the translated Abel curve, the functional of evaluation at \(p\) on \(H^0(K)\). This remains true if the Picard image is constant. Set \(\alpha=\pi(p)\), and let \(l_\alpha\) be a binary linear form vanishing there. Writing \(e\in H^0(K+N)^\vee\), Serre duality now gives
\[
 e\bigl(s_p l_\alpha {\mathbb C}[x]_{\le t+3}\bigr)=0:
\]
multiply all the degree-\(t\) forms times \(s_p\) by degree-four forms vanishing at \(\alpha\). Homogenization is understood. This calculation uses only the product subspace, not a claim that it is all of \(H^0(K+N)\).

When \(d=2\) the annihilated subspace is exactly \(H^0(K+N-p-\pi^*(\alpha))\) under its natural inclusion, since \(K+N-p-H=5H\) and all quintics are even. Thus \(N(-p-\pi^*\alpha)\simeq H\) lifts to \(E(-L)\). Its image in \(E\) has degree four and is saturated by stability. Hence \(L+H\) belongs to the finite set of Proposition 3, so \(L\) cannot vary in the Picard variety. When \(d=3\), \(K+N-H=K(p)\) and \(H^0(K(p))=s_pH^0(K)\). The annihilation gives a lift of \(N(-\pi^*\alpha)={\cal O}(p)\). Now \(L'=L(p)\) is one of the finitely many degree-four lines; the identity \(2L'=\det E-H+p\) fixes \(p\) for each \(L'\), hence fixes \(L\) as well.

For completeness the fiber over a fixed \(L\) is open in \({\mathbb P}H^0(E(-L))\). Its dimension is at most two when \(d=2\) and at most one when \(d=3\). To see this, split \(\pi_*E(-L)\) (meaning \(\pi_*(E\otimes L^{-1})\)). In degree five the four summands have total degree \(-7\) and lie in \([-4,1]\); in degree three their total is \(-9\) and they lie in \([-5,0]\). These inequalities follow by the same stability and finite duality argument as Proposition 1. In the first case there cannot be three nonnegative entries, and any two nonnegative entries sum to at most one. In the second case there cannot be three zeros. Thus neither constant-Picard family has the dimension required for a contradiction. \(\square\)

**Theorem.** Let \(C\) be a smooth hyperelliptic projective curve of genus five over the complex numbers. For every stable bundle \(E\) of rank two and degree nine, \(F_E\) has rational singularities.

*Proof.* Let \(P\) be an exceptional divisor over \(F_E\), centered along \(Z\), and work at a general point of its center. Outside the singular locus there is nothing to check. The saturation degree of the universal section is constant on a dense open subset of \(Z\). On a further dense open it defines a morphism to \(Q_d\) for the **untwisted** subline of the fixed bundle \(E\): use the saturated subline over the function field and spread out its quotient, shrinking by flatness and local freeness. For \(d=4,3,2\) the image dimension \(b\) is at most \(4-d\), by Propositions 3 and 4. Take a general irreducible fiber of this morphism, with closure \(Z'\). Near its generic point it lies in a single \(S\) for one fixed embedded subline. All projective directions over this locus were covered in Sections 4–6; the estimate of Section 3 gives \(\operatorname{mld}_{Z'} F_E\ge5-d\) at its generic point. Here \(h\) is its general value, or the locus is smooth. This estimate includes the case \(Z'\) is a point.

We spell out the center comparison (noting first that for $h=0$, the singular locus is empty and $A_X(P)\ge 5-d$ follows directly from smooth codimension). On a smooth resolution carrying \(P\), first restrict $P\to Z\to Q_d$ over a dense smooth open subset of the image (of dimension $b$), then take an irreducible component $D\subset P$ of codimension $b$ dominating a general geometric fiber component $Z'$ of $Z\to Q_d$; its generic point automatically avoids all other exceptional divisors $P_i$ (if $P\cap P_i$ dominates the image it remains a proper closed subset of the general fiber, and otherwise its image misses the general point). At a general point of a component dominating \(Z'\) the map to the image parameter is smooth by generic smoothness, and no other exceptional divisor is present there. The component has codimension \(b\) in \(P\). Blowing up its closure, locally at its generic point, produces a divisor \(P'\) centered on \(Z'\) with \(A_{F_E}(P')=A_{F_E}(P)+b\); this is the ordinary smooth-center blowup formula. If \(b=0\) use \(P\) directly. Hence \(A_{F_E}(P)\ge5-d-b\ge1\).

For \(d=1\), normality gives \(\dim Z\le3\), as \(\dim F_E=5\) and \(Z\) lies in the singular locus. Use the same blowup comparison with a general closed point of \(Z\) in place of a Quot fiber: the lower bound there is \(4\), so \(A_{F_E}(P)\ge4-\dim Z\ge1\). For \(d=0\), \(h=0\) and the point is smooth. This proves canonical singularities. A normal lci in characteristic zero is Gorenstein, and canonical singularities are rational. \(\square\)

The theorem proved in this file is limited to the smooth complex hyperelliptic genus-five case (distinct from the previously published theorems for $g=2$ and non-hyperelliptic $g=3$ in Kazhdan–Polishchuk). Combined conditionally with the independently audited proofs in this archive for all smooth curves of genus $g\le 4$ (`proof.md`, `proof_genus4.md`) and all smooth non-hyperelliptic curves of genus $g=5$ (`proof_genus5_4gonal.md`, `proof_genus5_trigonal.md`), it completes all smooth complex projective curves of genus $g\le 5$. Nothing in the argument settles genus $g\ge 6$ or positive characteristic.

## References and distinctions

- Alexander Braverman and David Kazhdan, [Automorphic functions on moduli spaces of bundles on curves over local fields: a survey](https://arxiv.org/abs/2112.08139v2), ICM 2022, Conjecture 3.6(3).
- David Kazhdan and Alexander Polishchuk, [Schwartz \(\kappa\)-densities on the moduli stack of rank 2 bundles near stable bundles](https://arxiv.org/abs/2408.10551v3), Conjecture B, Theorems 4.20 and 4.34. Their [later paper](https://arxiv.org/abs/2601.14557v2) concerns an \(L^2\) property over local non-archimedean fields.
- Olivier Debarre, [On a conjecture of Kazhdan and Polishchuk](https://arxiv.org/abs/2411.02069), Theorem 2 (irreducibility, normality, local complete intersection, dimension).
- Lawrence Ein and Mircea Mustaţă, [Jet schemes and singularities](https://arxiv.org/abs/math/0612862), Theorem 8.1; see also Masayuki Kawakita, *On a comparison of minimal log discrepancies in terms of motivic integration*.
- Qianyu Chen, Bradley Dirks, Mircea Mustaţă and Sebastián Olano, [V-filtrations and minimal exponents for locally complete intersection singularities](https://arxiv.org/abs/2208.03277v3), *Journal für die reine und angewandte Mathematik*. For the rationality criterion use Qianyu Chen, Bradley Dirks and Mircea Mustaţă, [The minimal exponent and \(k\)-rationality for local complete intersections](https://arxiv.org/abs/2212.01898v2), *Journal de l’École polytechnique — Mathématiques*. For reduced lci of pure codimension \(h\), rationality is detected by minimal exponent strictly greater than \(h\); equality of the log canonical threshold to \(h\) alone is weaker.

# Section incidence on a smooth plane quintic

## Theorem

Let \(C\subset\mathbf P^2_{\mathbf C}\) be a smooth quintic and \(E\) a stable vector bundle on \(C\) of rank two and degree eleven. Give
\[
X=F_E=\{(\xi,[s]):\xi\in\mathrm{Pic}^0 C,\;[s]\in\mathbf P H^0(E\otimes\xi)\}
\]
its incidence scheme structure. Then \(X\) has canonical singularities and hence rational singularities.

This is the plane-quintic case of [BK, Conj. 3.6(3)], [KP, Conj. B], and [D, Conj. 1(c)]. We use [D, Thm. 2; see also Prop. 3]: \(X\) is an irreducible normal local complete intersection of dimension six. In particular it is Gorenstein. [D, Prop. 4] proves smoothness for general stable \(E\) on a fixed \(C\); here neither \(C\) nor \(E\) is general. Log discrepancy is denoted by \(A_X(v)\), so the desired lower bound is **one**, not a strict inequality. The argument below is independent of assertions for other curves of genus six.

## 1. Linear series and the numerical windows

Write \(H=\mathcal O_C(1)\), and use additive notation for line bundles. Adjunction gives \(g=6,\ K=2H\); restriction identifies lines with \(H^0(H)=T\) and conics with \(V=H^0(K)=\mathrm{Sym}^2T\), of dimensions three and six. Indeed the ideal of \(C\) is generated in degree five and \(H^1(\mathbf P^2,\mathcal O(j))=0\). By [LN, §2, (2.5) and Rem. 2.2], the least degrees of linear series of dimensions one, two and three are \(4,5,8\), respectively; the tetragonal pencils are exactly the generated \(H(-p)\), with \(p\in C\). These come from lines through \(p\), removing one scheme-theoretic copy of \(p\). In particular \(C\) is neither hyperelliptic nor trigonal and its Clifford index is one. For uniqueness of the degree-five net, if \(h^0(A)=3,\deg A=5\), then \(A\) is generated since no degree-four net exists. For every \(q\) one has \(A(-q)=H(-p_q)\) for some \(p_q\). Thus \(q+p_{q'}\sim q'+p_q\); these effective degree-two divisors coincide since there is no degree-two pencil. Taking \(q'\ne q\) forces \(p_q=q\), and \(A=H\). This argument does not require any reduced line section.

At a point of \(X\), translate the twist to the origin and put \(G=E\otimes\xi\). Saturate its section:
\[
 0\longrightarrow A=\mathcal O_C(D)\longrightarrow G\longrightarrow B\longrightarrow0.
\]
Here \(D\) is the zero divisor in the saturated line. Write \(d=\deg D,\ h=h^0(A),\ k=h^1(B),\ n=h^0(B),\ m=h^1(A),\ \rho=\mathrm{rank}(\delta:H^0(B)\to H^1(A)),\ r=h^1(G)\). Stability gives \(d\le5\). Riemann--Roch and duality give
\[
 \deg(K-B)=d-1,\qquad n=6-d+k,\qquad m=5-d+h,\qquad r=m+k-\rho .
\]
In particular \(k=3\) is impossible: even degree four supports no net. \(k=2\) requires \(d=5,\ K-B=H(-p)\); then \(B=H(p)\), and its three sections come from \(H\). The degree-nine stable \(K\otimes G^\vee\) has \(r\) sections: [LN, Props. 7.2(ii), 7.1(v)] give emptiness of \(B(2,9,5)\) and nonemptiness of \(B(2,9,4)\), respectively. Thus \(r\le4\) and four occurs on each such curve. The dual twist back has \(1+r\) sections. There is no assertion that every extension has maximal section count.

The following gives all necessary arithmetic seven-tuples: for each row and column take every integer \(\rho\) in the indicated inclusive range and insert \(n=6-d+k,\ r=m+k-\rho\). These are candidates, not claims that every rank is realized. The bounds used are \(0\le\rho\le\min(n,m)\), \(r\le4\) and the line-series restrictions above.

| \(d\) | \(h\) | \(m\) | \(k=0\) | \(k=1\) | \(k=2\) |
|---:|---:|---:|:---:|:---:|:---:|
|0|1|6|2–6|—|—|
|1|1|5|1–5|2–5|—|
|2|1|4|0–4|1–4|—|
|3|1|3|0–3|0–3|—|
|4|1|2|0–2|0–2|—|
|4|2|3|0–2|0–3|—|
|5|1|1|0–1|0–1|0–1|
|5|2|2|0–1|0–2|0–2|
|5|3|3|0–1|0–2|1–3|

The column sizes are \(31,27,8\). In the last \(k=2\) entry, choose coordinates \(x,y,w\) with \(p=[0:0:1]\), \(A=H,\ B=H(p)\). The extension space is \(H^0(K(p))^*=V^*\) via the natural inclusion on sections. Selecting the \(w^2\)-coefficient gives a nonzero functional inducing a rank-one symmetric connecting form on \(T\); its kernel is \(\langle x,y\rangle\). The extension is stable: a line of degree at least six must map isomorphically to \(B\) and split it. With \(s=x\) one obtains the actual tuple \((5,3,2,3,3,1,4)\). On elimination of the connecting pivot \(w\), the surviving top equations constrain the dual \(x^2,xy\) directions, killing the mixed base/kernel part of the first bottom row, not its entire quadratic. In fact the pivot column has leading term minus the dual \(xw\) coordinate; its product with the first bottom row contributes minus the square of that coordinate on the pure base slice. We will **not** infer a suspension or any other analytic type from this incomplete mixed block.

## 2. A local discrepancy criterion

Set \(J=\mathrm{Pic}^0 C,\ D_B=H^0(B),\ U=H^0(K-B),\ H_A=H^0(K-A)\). Let \(N=A-\xi\subset E\) be the fixed *embedded* saturation. Distinguish the two notions of minimal log discrepancy: \(\mathrm{mld}_{\subset Y}\) is the infimum over divisors with center contained in the closed set \(Y\), whereas \(\mathrm{mld}_{\eta_Y}\), for irreducible \(Y\), requires center exactly \(Y\).

Use the same Poincaré twist and sufficiently large auxiliary effective divisor on \(C\) for \(A,G,B\). Pushing down the evaluation complexes for the twists by this divisor gives locally free two-term complexes computing the cohomology of all three families, compatibly with every fiber. Indeed the positively twisted terms have vanishing first direct image, and the restrictions to the auxiliary divisor are finite over the base. They form a termwise exact sequence, locally split in frames. Cancel unit blocks in the subcomplex and quotient, clearing off-diagonal entries against these blocks by triangular operations (equivalently split off each contractible identity summand). The remaining differential is
\[
 \begin{pmatrix}P(t)&M(t)\\0&Q(t)\end{pmatrix},\qquad
 P(0)=Q(0)=0,\quad M(0)=\delta .
\]
The last equality is the connecting map computed by applying the differential to a lifted quotient cocycle. The first derivatives of \(P,Q\) are the line-bundle cup products: the first-order transition functions are multiplied by \(1+\epsilon t_{ij}\), and the obstruction cocycle for a section \(v\) is \(t_{ij}v\). Thus in dual coordinates they pair \(t\in V^*\) against the relevant products of sections.

In the chart of \([s]\), let \(s_z=s+\sum_{i=1}^{h-1}z_i y_i\) with \(s,y_i\) a basis of \(H^0(A)\). Write the coordinates for the quotient part as \(b\in D_B\). The actual equations, before any expansion, are
\[
 P(t)(1,z)^t+M(t)b=0,\qquad Q(t)b=0.                         \tag{1}
\]
The \(m\) top equations cut out a smooth ambient \(W\): at \(b=t=0\) the \(t\)-derivatives are independent, being dual to multiplication by \(s_z\). Its dimension is \(6+(h-1)+n-m=6+k\). Retaining **all \(n\) entries of \(b\)**, use parameters \((\lambda,z,b)\), with \(6-m\) free base coordinates \(\lambda\). The eliminated base variables define \(t=t(\lambda,z,b)\); \(t(0,z,0)=0\) and \(d_\lambda t(0,z,0)\) identifies the free base with \(I_z^\perp\subset V^*\), where \(I_z=s_zH_A\). These are analytic coordinates on a smooth algebraic chart; \(W\) itself is cut out by the algebraic top blocks. The locus \(S_N\) where the section factors through \(N\) is exactly \(b=0\), smooth of codimension \(n\) in \(W\). It is contained in \(X\).

Here is the criterion we need when \(k>0\). Blow up \(S_N\) in \(W\), with exceptional divisor \(T_e\). Write \(b=\tau q\) on a chart of its directions, normalizing one coordinate of \(q\) to one. Dividing each bottom row once by \(\tau\) gives \(G_i=(Q(t(\lambda,z,\tau q))q)_i\). On \(T_e\) these are \(g_i=(Q(t(\lambda,z,0))q)_i\), independent of the extension matrix. The linear model in the free base directions is the family
\[
 L_i=\lambda(u_i q),\qquad \lambda\in I_z^\perp,\quad (u_i)_{1\le i\le k}
 \text{ a basis of }U,                                         \tag{2}
\]
whose coefficient matrix \(M(z,q)\) in the free variables \(\lambda\) is precisely the free-base Jacobian \(d_\lambda G|_{\tau=\lambda=0}\). If the divisor of \(\prod_i L_i\) is log canonical near every point \((0,0,[q])\), then for every closed \(Y\subset S_N\) in a suitable Zariski neighborhood of the original point,
\[
                         \mathrm{mld}_{\subset Y}(X)\ge 6-d.   \tag{3}
\]

For the proof, in a trivialization of the free base use the holomorphic rows \(g_i(\epsilon\lambda,z,q)/\epsilon\), extending at zero by (2). The central restriction is the assumed log canonical product. Inversion of adjunction along the smooth Cartier divisor \(\epsilon=0\) [F, Thm. 1.1], followed by removal of that boundary, gives log canonicity upstairs near the specified point. For small \(\epsilon\ne0\) the total pair is locally the product of the actual pair with a smooth parameter, by invertible rescaling. At \(\lambda=0\) this proves log canonicity of \(\prod g_i\) near the desired point, by product invariance (or direct pullback of a log resolution). The same Cartier inversion releases any auxiliary smooth coordinate slice on which we verify (2); it is used only when the restricted product is not identically zero. Applying it along \(T_e\) now proves log canonicity of \(T_e+\sum \mathrm{div}(G_i)\) near the fiber. The ideal \(\mathfrak b=I_X\mathcal O_{\widetilde W}(T_e)\) is generated by the \(G_i\); the sum of orders dominates \(k\) times their minimum. Hence the ideal pair \((\widetilde W,T_e;\mathfrak b^k)\) is log canonical there. The ideal and \(T_e\) are algebraic; an algebraic log resolution analytifies with the same orders and discrepancies. Its non-log-canonical locus is closed and misses the entire fiber. Removing its proper image downstairs gives a Zariski neighborhood as claimed. This reasoning transfers log canonicity from the linearized coefficient matrix \(M=d_\lambda G|_{\tau=\lambda=0}\) to the nonlinear divided rows \(G_i\) via the two Cartier inversions of adjunction; it does not assert an exact identity between the minors of \(M\) and any nonlinear equations off \(\tau=\lambda=0\).

For a divisorial valuation with center contained in \(S_N\) one has \(v(T_e)\ge1\), so
\[
 A_W(v)-k v(I_X)
 = A_{\widetilde W}(v)-v(T_e)-k v(\mathfrak b)+(n-k)v(T_e)
 \ \ge\ n-k=6-d.
\]
Here the relative canonical coefficient of the blowup is \(n-1\). Embedded inversion of adjunction [EM, Thm. 8.1, lci specialization] for \(X\subset W\) of codimension \(k\) gives (3). All ideals used are full ideals. In particular, where the divided rows vanish, their restrictions on \(T_e\) have no common divisor when \(k=2\), since the product is log canonical. For \(k=1\) the restriction is not identically zero. Thus \(\tau,G_1,\ldots,G_k\) form a regular sequence there; by permutation their ideal after division has no \(\tau\)-torsion. No extra exceptional component of a strict transform has been used. For \(k=0\), \(X=W\) is smooth and (3) follows directly by blowing up the smooth center of codimension \(n=6-d\) (or from the usual discrepancy bound at a smooth center).

## 3. One residual equation

Let \(k=1,\ U=\mathbf C u\). If \(uD_B\not\subset I_0\), freeze \(z=0\) for the linear test (2) only. This is a nonzero bilinear form in independent vector variables \(\lambda,q\). It is a quadratic of rank at least two, hence log canonical: rank two gives two transverse hyperplanes, and in higher rank one can blow up the smooth vertex, in codimension equal to the rank, with multiplicity two. The strict transform is smooth and transverse to the exceptional divisor. Working first on the vector cone and then at \(q\ne0\) descends to the direction chart by removing the smooth nonzero scaling parameter. Releasing \(z\) gives (3). Alternatively the actual Hessian of (1) has a nonzero \(\lambda,b\) entry and zero pure \(\lambda,\lambda\) block; their two-variable minor is nondegenerate. Analytic splitting gives \(xy+f\) with \(f\ne0\) by normality. This is the suspension of [KP, Lem. 4.17(i)].

Suppose now \(uD_B\subset I_0=sH_A\). This is impossible for \(h=1\), since \(n=m+1\). For \(h=2\) or 3 write \(uq=sj(q)\) with \(j:D_B\hookrightarrow H_A\). We claim that for some section \(y\) independent of \(s\) there exists \(t_0\in I_0^\perp\) with \(t_0(yj(D_B))\ne0\).
* If \(h=2\), \(n=m\) and \(j\) is onto. Otherwise \(yH_A\subset sH_A\); multiplication by the nonconstant rational function \(y/s\) would preserve the finite-dimensional nonzero space \(H_A\) of rational sections. Its characteristic polynomial would annihilate \(y/s\) in \(\mathbf C(C)\), which is impossible.
* If \(h=3\), then \(A=H,\ H_A=T,\ n=2\). The plane \(j(D_B)\) contains a linear form not proportional to \(s\). For any \(y\) independent of \(s\), its product with that form is not divisible by \(s\) in the ternary polynomial ring. As conics restrict injectively, that product is not in \(sT\).

Restrict temporarily to \(s_z=s+v y\) and choose a nowhere-zero holomorphic section \(t_v\) of \(I_v^\perp\) through \(t_0\). On the line \(\lambda=\ell t_v\), the equation (2) is exactly
\[
                        -v\ell\,t_v(yj(q)).
\]
The last linear functional of \(q\) stays nonzero near \(v=0\). On the vector cone it is a coordinate after a moving change of \(q\)-frame; its projectivized zero, when present, is transverse in the direction coordinates. Thus the displayed divisor is simple normal crossings. Release the other free base coordinates, and also the second section coordinate when \(h=3\), by the smooth Cartier inversions of §2. This works for unequal \(n,m\) in the net case; no surjectivity of \(j\) was assumed there.

## 4. Two residual equations

We first record an integrability estimate for the linear model (2). Let \(M(\theta)\) be the \((6-m)\times 2\) matrix of coefficients of the linear forms \(L_1,L_2\) in the free base variables \(\lambda\) (equivalently \(d_\lambda G|_{\tau=\lambda=0}\)), varying holomorphically with parameters \(\theta=(z,q)\) in a local frame. Under an adapted frame change \(M'=AMB\) with invertible holomorphic target-frame matrix \(A\) and invertible \(2\times 2\) column-change matrix \(B\), the exterior square transforms by \(\bigwedge^2 M'=(\bigwedge^2 A)(\bigwedge^2 M)\det B\), so the \(2\times 2\) minors in any two local frames are holomorphic linear combinations of one another on relatively compact charts. If some bounded holomorphic combination \(R(\theta)\) of the \(2\times 2\) minors of \(M(\theta)\) has log canonical divisor and is not identically zero, then \(\mathrm{div}(L_1L_2)\) is log canonical. Indeed, off a proper analytic subset the two columns of \(M\) are independent. By unitary rotation take \(L_1=a w_1,\ L_2=b w_1+c w_2\), with \(|ac|=\|\bigwedge^2 M\|\). For \(0<e<1\), and a standard complex Gaussian variable, \(\mathbb E|w+t|^{-2e}\) is bounded uniformly in \(t\), by splitting into the unit disk at the pole and its complement. Integrating first in \(w_2\) conditional on \(w_1\), then in \(w_1\), bounds the Gaussian integral by \(C_e|ac|^{-2e}\le C'_e|R|^{-2e}\). Gaussian density is bounded below on compact subsets. Fubini and the log-resolution integrability criterion, for all \(e<1\), give log canonicity of \(\mathrm{div}(L_1L_2)\) on the total space (which §2 then transfers to the nonlinear divided rows \(G_1,G_2\)). A product or determinant known only at generic parameters would not suffice.

Here \(d=5,\ U=H^0(H(-p)),\ D_B=H^0(H(p))\). Identify \(D_B=T\) via inclusion and \(U\) with the plane of linear forms through \(p\) via multiplication by the canonical section of \(\mathcal O(p)\). Then \(u q\) is the ordinary conic product, and \(UD_B\) spans the five-dimensional subspace of conics vanishing at \(p\).

**The fixed-section cases \(h=1,2\).** Here \(m=h\le2\). A nonzero row has three-dimensional image before projection, so is not zero modulo \(I_0\); the total projected image spans at least \(5-m\ge3\). For clarity, these two statements imply the linear system spanned by the \(2\times 2\) minors of \(M(0,q)\) in \(q\) has **vector-space dimension at least two**. If at every \(q\) the map \(U\to V/I_0\) had rank at most one, the linear space of evaluation maps would have a common image line or a common kernel line. Indeed a sum of two rank-one tensors still has rank one only if they share a factor; a third tensor compatible with two independent ones must share the common factor. Both alternatives contradict the two statements about projected images. If rank two occurs but all minors are proportional, the projective wedge would be constant for generic \(q\), so all their images would lie in a single two-plane. By density the total span would be at most two, again impossible. Among the minor combinations is therefore a nonsquare nonzero quadratic: a pencil of independent squares also contains their sum, of rank two. The resulting quadratic divisor is log canonical by §3. Apply the estimate at \(z=0\), descend from the cone of \(q\)'s to direction charts, and release any section parameter. This gives (3).

**The moving net \(h=3\).** Now \(I_z=s_zT\). Put \(T_z=T/\langle s_z\rangle\); there is a canonical identification
\[
                         V/I_z=\mathrm{Sym}^2 T_z .
\]
In other words we restrict conics to the *whole plane line* \(s_z=0\), not just to its intersection divisor on \(C\). Work in coordinates \(p=[0:0:1]\), \(T=\langle x,y,w\rangle,\ U=\langle x,y\rangle\). If \(s(p)\ne0\), normalize the moving line as \(w+v x+t y\). Modulo this form write \(\bar q=a x+b y\); \(a,b\) are two independent coordinates of \(q\) in a frame varying with \((v,t)\), completed by its \(w\)-coefficient. The two product columns of the adapted linearized coefficient matrix \(M'(z,q)\), in the basis \(x^2,xy,y^2\), are \((a,b,0)^t,(0,a,b)^t\); the minor of the first and last rows is \(ab\).

If \(s(p)=0\), change the basis in \(\langle x,y\rangle\) so that \(s=x\). Use the full section chart \(s_z=x+v y+t w\). In \(T_z\) we have \(x=-v y-t w\); write \(\bar q=a y+b w\). Explicitly \(q=c x+d y+e w\) yields \(a=d-cv,\ b=e-ct\), so \(a,b,c,v,t\) are holomorphic coordinates on the parameter cone. The two columns of \(M'(z,q)\) in the frame \(y^2,yw,w^2\) are
\[
 \begin{pmatrix}
 -v a & a\\
 -v b-t a & b\\
 -t b & 0
 \end{pmatrix}.
\]
The three \(2\times 2\) minors of \(M'(z,q)\) are **exactly \(t a^2,t ab,t b^2\)**. Explicitly, the rank of \(M'(z,q)\) drops along two loci: on \(t=0\) the rank is **one** whenever \((a,b)\ne(0,0)\) and **zero** at \((a,b)=(0,0)\); off \(t=0\) the rank is **two** except along the diagonal \(q\parallel s_z\) (where \(a=b=0\) and the rank is again **zero**). The middle minor \(t ab\) is a reduced simple-normal-crossings equation on the parameter cone, including at \(a=b=t=0\) (which meets the diagonal \(q\parallel s_z\)). If \(s(p)\ne0\), the analogous equation is just \(ab\). By the exterior-square frame-change formula above, \(t ab\) (respectively \(ab\)) is a bounded holomorphic combination of the \(2\times 2\) minors of the original linearized coefficient matrix \(M(z,q)=d_\lambda G|_{\tau=\lambda=0}\). These divisors are log canonical on the total parameters; the integrability estimate applies to \(L_1 L_2\) (and §2 transfers it to \(G_1,G_2\)), without assuming transverse variation of either row at any fixed \([q]\). On \(q\ne0\) one can again remove the scalar factor to pass to any normalized direction chart. Freezing \(t=0\) in the second chart would kill **all** the minors; retaining the transverse parameter for the pencil of lines through \(p\) is essential. This proves (3) in all remaining windows, including every allowed connecting rank \(1,2,3\). It uses neither a genericity hypothesis on the pair of lines nor a reduced fiber of the plane-section linear system. In particular \(5p\in|H|\), a bitangent, and any collinear triple (with or without higher contact) require no separate limiting argument.

## 5. Embedded subbundles and arbitrary centers

Denote by \(Q_d(E)\) the open part of the Quot scheme parametrizing saturated embedded line subbundles of degree \(d\). The nowhere-vanishing sections form a nonempty open \(U^\circ\subset X\): apply [KP, Lem. 4.7] using Conjecture C(i) as proved by Brivio--Verra ([D, Lem. 7]); [KP, Lem. 4.8] gives smoothness there since the quotient is invertible of degree eleven after twisting back and its relevant \(H^1\) vanishes. For \(1\le d\le5\), the map
\[
 Q_d(E)\times C^{(d)}\longrightarrow X\setminus U^\circ,\qquad
 (N,D')\longmapsto (\mathcal O(D')-N,[s_{D'}])
\]
is induced by the universal subline and divisor and is geometrically injective, since both the saturation and the zeros of the section are intrinsic. The target has dimension at most five by irreducibility and dimension six. Hence \(\dim Q_d(E)\le5-d\). This is a consequence of known results, not a new bound; compare [BV, Prop. 3.10], which bounds the *Picard image* of families admitting maps from the prescribed lines. Keeping the embedding matters. The restriction \(d>0\) matters too: \(Q_0\) maps to \(U^\circ\), not its complement, and has dimension six.

In particular \(\dim Q_3\le2,\ \dim Q_4\le1,\ \dim Q_5\le0\). More precisely,
\[
                         \#\,Q_5(E)(\mathbf C)\le3.             \tag{4}
\]
This counts points, not their scheme lengths. The uniform upper bound (4) is also precisely [LNa, Prop. 4.2] for every rank-two bundle with Segre invariant \(s(E)=1\) on a curve of genus \(g\ge3\) (with only the subsequent remark in [LNa] specializing to a generic count of one); the following self-contained argument proves (4) directly here without relying on maximal-subbundle counting, and the sharpness construction below attains three on every fixed smooth plane quintic. If \(N\) is one such subline, write \(B'=E/N\). A second one maps to \(B'(-p)\) for some \(p\). Its existence requires the nonzero extension class in \(H^0(L)^*,\ L=K+B'-N\), to be proportional to a *nonzero* evaluation at \(p\): pull back by \(B'(-p)\hookrightarrow B'\) and dualize. There is at most one lift up to scalar. Otherwise \(B'(-p)\simeq N\) by equality of degrees; but then \(L=K(p)\) has zero evaluation at \(p\). Here \(h^0(L)=6\). Three distinct points giving lifts would impose a total of just one condition on \(H^0(L)\), so \(h^0(L(-p_1-p_2-p_3))=5\). Riemann--Roch would give two sections for its residual of degree two, impossible. This proves (4) for *special* extension classes too (see also the remark after [BV, Prop. 3.10]).

All three displayed bounds are sharp, as bounds over stable \(E\) on the fixed \(C\); the examples need not be the same \(E\).
* In degree three take the dual span \(F=(\ker(T\otimes\mathcal O\to H))^\vee\), of degree five. It is generated by \(T^\vee\) with \(H^0(F^\vee)=0\). A destabilizing subline would leave a generated quotient of degree at most two, necessarily trivial by gonality, a contradiction. In \(\mathbf PT^\vee\) the section directions having a zero form the image of the line-kernel directions of \(T^\vee\otimes\mathcal O\to F\), hence have dimension at most one. The other directions define distinct embedded trivial sublines. Twisting by a degree-three line gives the required two-dimensional family.
* In degree four let \(F\) be the positive elementary modification of \(\mathcal O^2\) at three distinct points along three distinct constant directions. Locally it adjoins the chosen vector divided by a local uniformizer, so \(\deg F=3\). A saturated line in \(F\) has the same generic direction as a saturated line \(L_0\) in \(\mathcal O^2\); its degree can exceed \(\deg L_0\) by at most one per modification, and only if the directions agree in that fiber. For a constant direction the increase is at most one; otherwise \(-\deg L_0\ge4\) by the nonconstant map \(C\to\mathbf P^1\) of directions. Thus \(F\) is stable. Every constant direction other than the three gives an embedded trivial subline; twist by a degree-four line.
* In degree five take distinct \(p,q,r_0\in C\) and \(B'=N(p+q-r_0)\), with \(\deg N=5\). The degree-one class \(B'-N\) is not effective, by uniqueness of degree-two divisors in their classes. Thus \(L=K(p+q-r_0)\) is generated: a base point \(v\) would give \(L=K(v)\) by Riemann--Roch. Its subspace through \(p+q\) is \(H^0(K(-r_0))\) of dimension five. Evaluations at \(p,q\) therefore give the same projective *nonzero* extension class. Its extension is stable by the degree-one gap. Both \(B'(-p)\) and \(B'(-q)\) lift; the lifts are saturated since their saturations otherwise destabilize. Together with \(N\) these are three distinct embedded sublines. No genericity of the quintic is involved.

Finally fix a prime divisor \(P\) over \(X\) with irreducible center \(Z\), and write \(a=A_X(P)\). On a dense open of \(Z\) the zero degree \(d\) is constant and the saturation map to \(Q_d(E)\) is regular. To see the latter without assuming a universal splitting, restrict the preceding incidence map to the preimage of \(Z\) in the fixed degree, take a dominating irreducible component, and pass to reduced structures. It is generically one-to-one and dominant onto the generic stratum in characteristic zero, hence birational there. The same observation applies for \(d=0\). If \(d=0\) the center meets the smooth locus, so \(a\ge1\).

For \(d>0\), let \(b\) be the dimension of the image of the saturation map. Over a general closed image point \(N\) choose a component with closure \(Z'\subset Z\) of general fiber dimension \(\dim Z-b\). It is contained in the closed locus of sections factoring through \(N\), since that locus is the image of the proper \(C^{(d)}\) for fixed \(N\); it agrees locally with \(S_N\). Apply (3) near a general point of \(Z'\). Since divisors with exact center \(Z'\) are a subset of those with centers contained there, this gives \(\mathrm{mld}_{\eta_{Z'}}(X)\ge 6-d\).

For the converse comparison, take a smooth model carrying \(P\) with simple-normal-crossings discrepancy support. Remove from \(P\) its intersections with other discrepancy divisors and shrink to where the map \(P\to Z\) is smooth onto a smooth dense open (generic smoothness). Shrink the image of the saturation map so a general fiber component meets this open of \(Z\), taking such a component as \(Z'\). Over a smooth open of this component the inverse image in the chosen open of \(P\) has codimension \(b\) in \(P\). Take a component dominating \(Z'\). At its generic point this is a smooth center of codimension \(b+1\) in the model, meeting no other discrepancy divisor. For \(b>0\) blowing it up gives a divisor with exact center \(Z'\) and log discrepancy \(1+b+(a-1)=a+b\); for \(b=0\) use \(P\). Consequently
\[
              6-d\ \le\ \mathrm{mld}_{\eta_{Z'}}(X)
                       \ \le\ A_X(P)+b,\qquad
              A_X(P)\ \ge\ 6-d-b\ \ge\ 1 .
\]
The last inequality uses the *embedded* bound \(b\le5-d\), not a dimension bound on the class of \(N\) alone. This includes centers of all dimensions and does not assert the existence (or nonexistence) of an exceptional divisor with log discrepancy one (nor does it prove terminality). It proves canonicity. Rationality follows from [E]. \(\square\)

## References

* [BK] A. Braverman and D. Kazhdan, *Automorphic functions on moduli spaces of bundles on curves over local fields: a survey*, ICM 2022, Conj. 3.6(3), [arXiv:2112.08139v2](https://arxiv.org/abs/2112.08139v2).
* [KP] D. Kazhdan and A. Polishchuk, *Schwartz \(\kappa\)-densities on the moduli stack of rank 2 bundles near stable bundles*, Conj. B and Lemmas 4.7, 4.8, 4.17(i), [arXiv:2408.10551v3](https://arxiv.org/abs/2408.10551v3).
* [D] O. Debarre, *On a conjecture of Kazhdan and Polishchuk*, Conj. 1(c), Thm. 2, Prop. 4, Lem. 7, [arXiv:2411.02069v1](https://arxiv.org/abs/2411.02069v1).
* [BV] S. Brivio and A. Verra, *On the theta divisor of \(SU(2,1)\)*, Internat. J. Math. 10 (1999), 925–942, Prop. 3.10 and following remark, [preprint](https://arxiv.org/pdf/alg-geom/9711017).
* [LN] H. Lange and P. E. Newstead, *Higher rank BN-theory for curves of genus 6*, §2, (2.5), Rem. 2.2 and §7, Props. 7.1(v), 7.2(ii), [arXiv:1703.09024v3](https://arxiv.org/abs/1703.09024).
* [LNa] H. Lange and M. S. Narasimhan, *Maximal subbundles of rank two vector bundles on curves*, Math. Ann. 266 (1983), 55–72, Prop. 4.2 (uniform bound for \(s(E)=1, g\ge3\), printed p. 62), [DOI](https://doi.org/10.1007/BF01458704).
* [F] O. Fujino, *Log canonical inversion of adjunction*, Thm. 1.1 (complex analytic category), [arXiv:2308.03498](https://arxiv.org/abs/2308.03498v1).
* [EM] L. Ein and M. Mustaţă, *Jet schemes and singularities*, Thm. 8.1 (for a normal lci the defect ideal is trivial), [arXiv:math/0612862v2](https://arxiv.org/pdf/math/0612862).
* [E] R. Elkik, *Rationalité des singularités canoniques*, Invent. Math. 64 (1981), 1–6, [DOI](https://doi.org/10.1007/BF01393930).

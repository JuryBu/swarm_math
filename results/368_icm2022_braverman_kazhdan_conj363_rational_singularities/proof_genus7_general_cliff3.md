# Rational singularities of the section incidence scheme on a pentagonal curve of genus seven

**Abstract.** For a smooth complex projective curve of genus seven and Clifford index three, and every stable rank-two bundle of degree thirteen, the incidence scheme of lines of sections of its degree-zero twists has canonical, hence rational, singularities. There is only one degree in which two local equations survive elimination. We treat it by retaining the entire three-dimensional quotient space, including the columns that do not lift to sections of the extension. The Petri tensor need not be injective. In the most degenerate directional charts the maximal minors have a common factor; resolving that factor, rather than taking a fixed determinant, suffices. The argument is pointwise on the given curve and does not use deformation to a general curve.

## 1. The theorem and its numerical range

Let \(K=K_C\), \(J=\operatorname{Pic}^0(C)\), and use projectivization of lines. For a vector bundle \(E\) let \(X=\mathscr F_E\) parametrize \((\xi,[s])\), with \(\xi\in J\) and \(0\ne s\in H^0(C,E\otimes\xi)\), with its section-incidence scheme structure.

**Theorem.** If \(C\) is smooth, connected, projective over \(\mathbb C\), of genus seven and gonality at least five, and \(E\) is stable of rank two and degree thirteen, then \(X\) has canonical singularities. In particular it has rational singularities.

This is the rationality assertion of Braverman–Kazhdan, Conjecture 3.6(3), Kazhdan–Polishchuk, Conjecture B, and Debarre, Conjecture 1(c), under the indicated hypotheses [1–3]. We use Debarre's Theorem 2: for any such stable bundle in degree \(2g-1\), \(X\) is irreducible, normal, lci and of dimension \(g\). In particular \(K_X\) is Cartier. We use the characteristic-zero implications canonical \(\Rightarrow\) rational and Gorenstein rational \(\Rightarrow\) canonical [7].

First, gonality at least five is equivalent here to Clifford index three. By the Brill–Noether existence theorem (not generic smoothness), \(W^1_5\ne\varnothing\) on *every* genus-seven curve, since \(\rho(7,1,5)=1\) [6]. At gonality at least five this pencil has no base point. Conversely a pencil of degree at most four contributes Clifford index at most two, by Riemann–Roch. To exclude a smaller index at gonality five, replace a contributing bundle by its residual if necessary so its degree is at most six. If it has two sections, the assertion follows from gonality. If it has at least three sections and degree at most five, imposing one point gives a pencil of degree at most four after removal of fixed points. The only remaining possibility is degree six with a generated net: remove any fixed divisor, and in a generated system take a general three-plane of sections without common zero (the incidence of three simultaneous zeros has positive codimension). The nondegenerate image in the plane has degree times mapping degree equal to six. A triple cover of a conic gives a pencil of degree three; a double cover of a cubic gives degree at most four by passage to its normalization, of genus at most one. For a birational sextic the plane arithmetic genus ten exceeds seven; lines through a singular point cut out a pencil of moving degree at most four, since the base length on the normalization is at least the multiplicity, at least two. This exhausts the possibilities; in particular the pentagonal pencil is complete. No genericity within the gonality-five locus is implicit.

Fix \(x=(\xi,[s])\), put \(G=E\otimes\xi\), and saturate the image of its section:
\[
0\longrightarrow A=\mathcal O(D)\longrightarrow G\longrightarrow B\longrightarrow0 .
\]
Use \(d=\deg D,\ h=h^0(A),\ k=h^0(P)\) where \(P=KB^{-1}\), \(m=h^1(A),\ n=h^0(B)\). Stability gives \(0\le d\le6\), hence \(\deg P=d-1\le5\); the notation \(P\) does not assume effectivity. With \(\rho\) the rank of the connecting map and \(r=h^1(G)\),
\[
 m=6-d+h,\qquad n=7-d+k,\qquad r=m+k-\rho,\qquad h^0(G)=1+r .
\]
For degree \(\le6\), two sections imply at least two residual sections by Riemann–Roch, so the Clifford inequality applies. The full sieve of necessary \((h,k)\) is:

| \(d\) | \(h\) | \(k\) |
|---|---|---|
| 0 | 1 | 0 |
| 1, 2, 3, 4 | 1 | 0, 1 |
| 5 | 1, 2 | 0, 1 |
| 6 | 1, 2 | 0, 1, 2 |

A degree-six pencil is either generated or a generated pentagonal pencil plus a single base point. For reference, the known bound \(r\le4\) (which already follows from the rank-two Clifford index results of Lange–Newstead [8, Prop. 3.8]) admits a self-contained wedge proof independent of higher-rank Clifford theory: the stable bundle \(F=KG^\vee\) has degree eleven and \(h^0(\det F)\le6\) since its residual has degree one. If \(F\) has five independent sections, the projective kernel of their wedge map has dimension at least three in \(\mathbb P^9\), so it meets \(\operatorname{Gr}(2,5)\), of dimension six. Two independent sections then lie in a saturated line of degree at least five and at most five by stability. That line and its degree-six quotient have at most two sections apiece, a contradiction. The elementary rank sieve is therefore \(\max(0,m+k-4)\le\rho\le\min(n,m)\); these are necessary windows, not existence claims for specific extensions.

## 2. A full-column presentation and a discrepancy estimate

Translate \(x\) to lie over the origin of the twisting parameter. Write \(H=H^0(KA^{-1})\), \(I=sH\subset V=H^0(K)\), \(U=H^0(P)\), \(L=H^0(B)\). In particular \(\dim I=m\). Tensor the exact sequence by the Poincaré family. A common sufficiently large divisor \(T_0\) on \(C\) represents each derived pushforward by the two vector bundles of sections of \(G(T_0)\) and of its restriction to \(T_0\), and similarly for \(A,B\). This follows from relative acyclicity and finite flat base change on \(T_0\). The resulting sequence of complexes is termwise exact and locally split. Cancel the identity summands first in the subcomplex, then in the quotient, using block-triangular frame operations to clear the corresponding mixed entries. The remaining two-term differential in frames of the central cohomology spaces is
\[
\begin{pmatrix}U_A(t)&M(t)\\0&V_B(t)\end{pmatrix},\quad
 U_A(0)=V_B(0)=0,\quad M(0)=\delta:L\longrightarrow H^* .
\]
In \(J\) the tangent covectors are identified by Serre duality: for \(t'\in V^*\), \(dU_A(t')a\) evaluated on \(\eta\in H\) is \(t'(a\eta)\), and \(dV_B(t')q\) evaluated on \(u\in U\) is \(t'(uq)\). Indeed the first-order obstruction to lifting a section through a twist with cocycle \(1+\epsilon t'_{ij}\) is its product with \(t'_{ij}\).

In the affine section chart let \(a(z)=(1,z)\) in a basis beginning with \(s\); \(z\) is absent when \(h=1\), and \(s_z=s+zy\) otherwise. With \(b\in L\) the scheme is exactly
\[
 U_A(t)a(z)+M(t)b=0,\qquad V_B(t)b=0. \tag{1}
\]
The first \(m\) equations define smooth \(W\): their base differential is restriction to \(I\), surjective by injectivity of multiplication by \(s\). Choose complementary coordinates \(p\) from the base, tangent to \(I^\perp\), giving local parameters \((p,z,b)\) on \(W\) with \(\dim W=7+k\). We may take algebraic étale coordinates and use their analytic inverses for calculations. Write \(t=t(p,z,b)\); \(t(0,z,0)=0\). On \(W\) the locus \(S=(b=0)\) is smooth of codimension \(n\), contained in \(X\). Its meaning is that the section factors through the *fixed embedded* subbundle \(N=A\otimes\xi^{-1}\subset E\) and its twists. For any \(u\in U\) the initial quadratic form of the corresponding bottom equation is
\[
 (p+t_b)(ub),\qquad t_b(s\eta)=-\langle\delta b,\eta\rangle. \tag{2}
\]
Here \(p\) also denotes its linear image in \(I^\perp\), and \(t_b\) denotes the linear base response to \(b\). There are no first derivatives in the bottom equations. For \(k=0\) this proves smoothness; for \(k>0\) they cut out the normal lci \(X\) of codimension \(k\). Eliminating \(\rho\) quotient pivots instead would leave only \(n-\rho=1+r-h\) free quotient coordinates. We do not discard those pivots in (1).

We give a criterion for centers **contained in \(S\)**. Blow up \(W\) along \(S\), with exceptional divisor \(T\). In a projective direction chart write \(b=\tau q\). The weak transform \(J'\) of \(I_X\) is generated by \(G_i=(V_B(t(p,z,\tau q))q)_i\); the original equations pull back to \(\tau G_i\). Suppose at each \([q_0]\) over \(x\) one can take a constant row basis for which the sum of the divisors of \(G_i|_T\) is log canonical on \(T\). This is a test on the **actual restrictions**. Smooth Cartier inversion of adjunction [5] gives log canonicity with boundary \(T+\sum_i\operatorname{div}G_i\) upstairs; the restrictions are proper divisors and \(T\) is not a component of any \(\operatorname{div}G_i\). For any divisorial valuation, \(k\min\nu(G_i)\le\sum_i\nu(G_i)\). This yields log canonicity of the fixed algebraic pair \((\widetilde W, T; (J')^k)\), which is independent of any direction-dependent choice of row basis. The non-lc locus of this fixed weak-ideal pair is closed, as is seen on an algebraic log resolution whose discrepancies agree after analytification. Since the blowup is proper, projecting this closed non-lc locus of \((\widetilde W, T; (J')^k)\) downstairs misses \(x\) and can be deleted in a neighborhood of \(x\). For centers in \(S\) in that neighborhood, \(\nu(T)\ge1\); using \(K_{\widetilde W/W}=(n-1)T\) gives
\[
 A_W(\nu)-k\nu(I_X)
 \ge (n-k)\nu(T)\ge 7-d. \tag{3}
\]
Here \(A\) denotes *log* discrepancy; this is not only the discrepancy of \(T\).

For every nonempty proper closed \(Y\subset X\) contained in this fixed \(S\) on the indicated open, Ein–Mustaţă [4, Thm. 8.1] yields
\[
 \operatorname{mld}(Y;X)=\operatorname{mld}(Y;W,I_X^k)\ge 7-d. \tag{4}
\]
Indeed the ambient is smooth over \(\mathbb C\); \(X\) is closed, reduced, irreducible and normal of codimension **\(k\)**; \(X\) is lci so \(K_X\) is Cartier and the level-one non-lci ideal is the unit ideal. The additional boundary in their theorem is empty. Centers need not be closed points; one takes closed subsets in the chosen open (closures after shrinking). The algebraic ideal is that of (1) after the top equations have been removed, not the ideal of a single chosen minor. In applications of smooth Cartier inversion below, the ambient and slicing divisor are smooth, the remaining divisors effective Cartier, and their restrictions proper, so the different is ordinary restriction. A restriction with simple normal crossings, including a product of distinct coordinates, is log canonical. One may release several slice coordinates successively by adding each slicing hyperplane, applying inversion, then dropping it.

## 3. One equation, including the rank-one cohomology case

Suppose \(k=1\), with generator \(u\). If \(uL\not\subset I\), (2) has a mixed block \(I^\perp\times L\) of rank \(\dim uL-\dim(uL\cap I)\ge1\). Its pure \(p,p\) block vanishes, so its Hessian has rank at least two, independently of the \(b,b\) block. The complex splitting lemma gives \(xy+g\) in separate coordinates. The remaining function is not identically zero, by analytic normality of \(X\). This suspension is rational by [2, Lemma 4.17(i)], hence canonical on a neighborhood. For \(h=1\), \(n=m+1\) and multiplication by \(u\) is injective, so this always applies.

In the remaining case \(h=2,\ n=m,\ uL=I\), necessarily \(d=5\) or 6. Let \(j:L\to H\) be the isomorphism \(q\mapsto uq/s\). On the \(b\)-space alone (2) is \(-\langle\delta b,j(b)\rangle\). The associated bilinear pairing \((b,c)\mapsto\langle\delta b,j(c)\rangle\) is symmetric: by Serre duality it evaluates the extension class on \(bj(c)=cj(b)\). Its rank is \(\rho\). Thus \(\rho\ge2\) already implies a suspension. In particular when \(r=1\), \(\rho=m=n\ge2\). This verifies the rank-one cohomology case without applying the last conclusion of [2, Lemma 4.18] outside its additional kernel hypothesis.

For every \(\rho\) we also have the divisor test in §2 in the equality case. There exists \(T'\in I^\perp\) not annihilating \(yH\): otherwise \(yH\subset sH\), and multiplication by the nonconstant rational function \(y/s\) preserves the nonzero finite-dimensional space \(H\) of rational sections. Its characteristic polynomial would vanish on that function, an impossibility. The moving spaces \((s_zH)^\perp\) form a vector bundle; extend \(T'\) to a frame beginning with \(T'_z\). Along \(b=0,p=0\) the tangent \(p\)-space identifies with this annihilator by differentiation of (1). Use the frame for moving analytic \(p\)-coordinates, retain its first coordinate \(\lambda\) and set the rest to zero. Then \(t=\lambda T'_z+O(\lambda^2)\) on the slice. The exceptional row is \(\lambda H'\), with
\[
 H'|_{\lambda=0}=T'_z(uq)=-z\,T'_z(yj(q)).
\]
The last linear functional on \(L\) is nonzero near \(z=0\); where it vanishes projectively its affine-chart differential in \(q\) is nonzero. Thus this restriction is smooth or a transverse crossing, including points where both factors vanish. Inversion at \(\lambda=0\) proves log canonicity of \(\lambda H'\); release the remaining slice coordinates. This proves (4). Freezing \(z\) from the outset here would lose the displayed factorization.

## 4. Two equations: the directional tensor

Now \(d=6,\ k=2,\ n=3,\ m=h\le2\). The bundle \(P=KB^{-1}\) is a generated pencil of degree five. Distinguish two multiplications. For \(H^0(A)\otimes H^0(P)\to H^0(AP)\) a single section of \(A\) gives an injection. When \(h=2\), the kernel is \(H^0(A/P)\) by the evaluation sequence of \(P\); here and below a quotient of line bundles means tensoring by the inverse. The kernel is zero unless \(A=P(p)\), in which case it has dimension one and the relation is alternating on the shared pencil, with its common base section retained. Indeed \(\deg(A/P)=1\). If \(A=P'(p)\) with \(P'\ne P\), equality to \(P(p')\) would force \(p=p'\) by uniqueness of the base divisor, then \(P'=P\). A generated \(A\) cannot equal \(P(p)\).

The controlling tensor for (1) is instead \(\mu:U\otimes L\to V\), \(\mu(u\otimes q)=uq\). The evaluation sequence \(0\to P^{-1}\to U\otimes\mathcal O_C\to P\to0\), tensored by \(B\), identifies its kernel with \(H^0(K/P^2)\), of degree two and hence dimension at most one. A nonzero relation has tensor rank two, since no product of two nonzero sections on an integral curve is zero. Neither Petri generality nor a restriction on which pentagonal pencil occurs is needed.

**Directional lemma.** Let \(U,L\) have dimensions two and three. Suppose \(\ker(\mu:U\otimes L\to V)\) is zero or a line of rank-two tensors. For any \(I\subset V\) of dimension one or two and \([q_0]\in\mathbb P L\), a basis \(x,y\) of \(U\) can be chosen so the divisor sum of the two functions
\[
                 p(xq),\quad p(yq)
\]
is log canonical near \((0,[q_0])\) in \(I^\perp\times\mathbb P L\), in a local trivialization.

*Proof.* Put \(j_0=\dim(I\cap Uq_0)\). For \(j_0=0\) the two \(p\)-differentials are independent. For \(j_0=1\), take \(xq_0\in I,\ yq_0\notin I\). The second equation is smooth. On that hypersurface the mixed derivative of the first, in \(p\in(I+\langle yq_0\rangle)^\perp\) and \(\dot q\in L/\langle q_0\rangle\), is \(p(x\dot q)\). Indeed the first row vanishes identically at \(q=q_0\), and the smooth row solves for one \(p\)-coordinate, with correction of order two in coordinates adapted to its tangent space. There are no pure terms in this two-dimensional Hessian minor. If the mixed derivative is nonzero, split off \(ab\). The divisor \(ab+g\) is log canonical even if \(g=0\): restrict to the \(a,b\) plane and release the other coordinates. Invert along the smooth second equation.

If the mixed derivative is zero, \(xL\subset I+\langle yq_0\rangle\); dimensions force equality and \(\dim I=2\). Write \(yq_0=xq_2\), and choose \(q_3\) so \(I=\langle xq_0,xq_3\rangle\); then \(q_0,q_2,q_3\) form a basis. The one relation just found is the only one. Put \(q=q_0+v q_2+w q_3\). The rows read \(va,\ a+vc+we\), where \(a,c,e\) are independent coordinates dual to \(xq_2,yq_2,yq_3\) modulo \(I\). Their maximal minors as forms in these coordinates are \(v^2,vw,0\), with common factor \(v\). On the smooth second row the first becomes \(-v(vc+we)\). On \(v=0\) the second factor restricts to \(we\); inversion on \(v=0\), then on the original smooth row, proves the assertion. This alternative cannot occur when \(\dim I=1\).

For \(j_0=2\), \(I=Uq_0\). In \(L'=L/\langle q_0\rangle\) use coordinates \(v,w\) for the deviation from \(q_0\). The rows are \(M(p)(v,w)^t\); the only relations among the four entries of \(M\) are the projection of \(\ker\mu\), since \(\mu^{-1}(I)=U\otimes q_0+\ker\mu\). If present the projected relation is nonzero (otherwise the original had rank one). Under row and column basis changes a single projected relation has rank one or two. Blow up \(v=w=0\), codimension two; both rows have multiplicity one along it, also in the rank-one case. The exceptional divisor with coefficient one and the divided rows give the crepant boundary.

For independent entries the coefficient matrix of the two functions in the four \(p\)-entries has rows \((v,w,0,0),(0,0,v,w)\). For a rank-two relation take a symmetric matrix of entries, giving rows \((v,w,0),(0,v,w)\). In both cases the maximal minors span \(v^2,vw,w^2\), so at every projective direction the two divided \(p\)-differentials are independent, and are transverse to the exception. For a rank-one relation take rows of \(M\) equal to \((0,a),(b,c)\). The coefficient minors span \(vw,w^2\) with the common factor \(w\); rank drops at precisely \(w=0\) in the direction line. In the charts \((1,t),(t,1)\) the divided rows are \(ta,b+tc\) and \(a,tb+c\), respectively. At common zeros their component factors, together with the exceptional parameter, are distinct members of a coordinate system (replace \(b\) by \(b+tc\) or \(c\) by \(tb+c\)). This proves log canonicity also over the zero direction \(v=w=0\) of the unblown chart. These exhaust the cases. \(\square\)

For \(h=1\) only \(j_0=0\) and the first \(j_0=1\) case are possible. For \(h=2\) the proof allows every position of \(I=sH\); in particular it includes both possible behaviors of the other multiplication \(H^0(A)\otimes U\). It does not infer log canonicity from generic matrix rank.

**Passage to the actual equations.** On \(T\) first set \(z=0\) if present. Choose the row basis of the lemma at the prescribed \([q_0]\). Introduce the analytic family of divided rows
\[
 \epsilon^{-1}(V_B(t(\epsilon p,0,0))q)_i .
\]
They extend across zero, since \(t(0,0,0)=0\); there their values are precisely the two functions of the lemma by the cup-product formula. Their product thus cuts a proper lc divisor on the zero fiber. Smooth Cartier inversion makes the total divisor lc near \((0,0,[q_0])\) after dropping the parameter hyperplane. On the punctured family the coordinate change \((\epsilon,p)\mapsto(\epsilon,\epsilon p)\) identifies this pair with the fixed two actual row divisors times a smooth parameter (multiplication by units does not matter). Taking any sufficiently small nonzero \(\epsilon\) at \(p=0,q=q_0\) proves log canonicity of the fixed row pair there, by the product description, not an inference about arbitrary fibers of an lc pair. Release \(z\) by inversion if necessary. Thus §2 applies with \(n-k=1\). This argument retains the higher Taylor terms and does not substitute the normal cone for the original equations.

## 5. Moving centers and conclusion

For fixed \(E\), let \(Q_d\) be the open Quot scheme of its saturated embedded line subbundles of degree \(d\). For \(d>0\) one has \(\dim Q_d\le 6-d\) when nonempty, including distinct embeddings of the same abstract line. Here are the details, following the nowhere-vanishing open-locus strategy of Kazhdan–Polishchuk [2, Lemma 4.7] combined with Debarre [3, Lemma 7] and Brivio–Verra [9, Thm. 3.5.1]. For fixed \(p\), \(E'=KE^\vee(p)\) is again stable of rank two and degree thirteen. Riemann–Roch and Serre duality say \(h^0(E\xi(-p))>0\) exactly when \(h^0(E'\xi^{-1})\ge2\). Debarre's Lemma 7 (building on Brivio–Verra [9, Thm. 3.5.1] for Brill–Noether loci of line bundle classes in \(J\); note that Brivio–Verra bounds twists in \(J\) rather than directly bounding the embedded Quot scheme \(Q_d\)) gives codimension two for this locus in \(J\) for each \(p\). Letting \(p\) vary gives dimension at most six in \(J\). A general twist has a nowhere-vanishing section, since \(h^0(E\xi)\ge1\). The locus of pairs with a zero is closed in \(X\) by properness of \(C\), hence of dimension at most six by irreducibility. There is a morphism
\[
 Q_d\times C^{(d)}\longrightarrow X,\qquad
 (N,D')\longmapsto(\mathcal O(D')N^{-1},[s_{D'}]).
\]
The universal inclusion and divisor define it up to the harmless projectivization scalar. It is injective on geometric points since saturation recovers the embedded \(N\) and the zero divisor recovers \(D'\). Its image is in that proper locus, proving the bound \(\dim Q_d\le 6-d\). In particular \(Q_6\) has zero-dimensional support if nonempty; no bound on the number of points is asserted. For fixed \(N\) the image \(S_N\) of \(C^{(d)}\) is closed by properness; its local underlying set is precisely the \(S\) of (1), since a nonzero section factoring through a saturated line has that saturation.

Let \(D_*\) be an exceptional divisor over \(X\) with irreducible center \(Z\) and log discrepancy \(a\). If a general point of \(Z\) lies in the canonical open locus of \(X\) (in particular, if a smooth or suspension germ occurs at any point of \(Z\), without needing to stratify "nonsuspension" as an algebraic condition), then \(a\ge1\) immediately. Otherwise every point of \(Z\) is governed by the nonsuspension one-row or two-row test above. Shrink a dense open \(Z^\circ\subset Z\) so that the saturation degree and cohomological ranks are constant and the assignment \(z'\mapsto N(z')\in Q_d\) is a morphism (the preceding quasi-finite geometrically injective incidence restricts to a birational map onto each characteristic-zero reduced image stratum, hence admits a rational inverse on a dense open; equivalently, extract the zero divisor at the generic point and spread the saturated inclusion). Here \(d=5\) or 6. Let \(\ell\) be the dimension of the image of this morphism. If \(\ell=0\), \(Z\) lies generically in a fixed \(S_N\), and (4) gives \(a\ge7-d\).

If \(\ell>0\), work on a smooth resolution carrying \(D_*\), on a dense smooth open of \(D_*\) away from all other discrepancy divisors where the composite to the smooth locus of the saturation image is dominant and smooth (in characteristic zero). Pick a general fiber component over a general closed point of the saturation image, chosen so that the generic point of this smooth fiber component maps into the good open \(Z^\circ\) and lies on no other discrepancy divisor; this fiber component has codimension \(\ell\) in \(D_*\) and codimension \(\ell+1\) in the ambient resolution. Blowing up its closure at its generic smooth point (without claiming that the entire closure is smooth) produces an exceptional prime of log discrepancy \(a+\ell\) over \(X\), since the ambient center has codimension \(\ell+1\) and lies with multiplicity one in \(D_*\). Its center downstairs is generically contained in the fixed \(S_N\), and its generic point hits the good open \(Z^\circ\), so applying (4) on a neighborhood of a general closed point of its image gives
\[
    a+\ell\ge 7-d,\qquad \ell\le 6-d,\qquad a\ge1 .
\]
This accounts for movement of the embedded subline separately from the local section parameter \(z\). It uses a single *selected* divisor over the smaller center, not an equality of minimal log discrepancies under specialization. Thus every exceptional divisor has nonnegative ordinary discrepancy. The theorem follows. \(\square\)

## References

1. A. Braverman and D. Kazhdan, *Automorphic functions on moduli spaces of bundles on curves over local fields: a survey*, Conjecture 3.6(3), [arXiv:2112.08139v2](https://arxiv.org/pdf/2112.08139v2).
2. D. Kazhdan and A. Polishchuk, *Schwartz \(\kappa\)-densities on the moduli stack of rank 2 bundles near stable bundles*, Conjecture B and Lemmas 4.7, 4.17–4.18, [arXiv:2408.10551v3](https://arxiv.org/html/2408.10551v3).
3. O. Debarre, *On a conjecture of Kazhdan and Polishchuk*, Bull. Soc. Math. France 154 (2026), no. 3, 655–667, DOI 10.24033/bsmf.2928, Conjecture 1, Theorem 2 and Lemma 7, [arXiv:2411.02069v1](https://arxiv.org/html/2411.02069v1).
4. L. Ein and M. Mustaţă, *Jet schemes and singularities*, Theorem 8.1, [arXiv:math/0612862v2](https://arxiv.org/pdf/math/0612862).
5. O. Fujino, *Log canonical inversion of adjunction*, Theorem 1.1 (including the complex analytic form), [arXiv:2308.03498](https://arxiv.org/html/2308.03498v1).
6. W. Fulton and R. Lazarsfeld, *On the connectedness of degeneracy loci and special divisors*, Acta Math. 146 (1981), 271–283, introduction (existence theorem of Kempf and Kleiman–Laksov), [authors' copy](https://www.math.stonybrook.edu/~roblaz/Reprints/Fulton.Laz.Conn.Degen.Loci.Spec.Divisors.pdf).
7. R. Elkik, *Rationalité des singularités canoniques*, Invent. Math. 64 (1981), 1–6, [DOI](https://doi.org/10.1007/BF01393930); J. Kollár and S. Mori, *Birational Geometry of Algebraic Varieties*, Cambridge University Press (1998), §5.
8. H. Lange and P. E. Newstead, *Clifford indices for vector bundles on curves*, Proposition 3.8, [arXiv:1703.09024v3](https://arxiv.org/abs/1703.09024).
9. S. Brivio and A. Verra, *The theta divisor of \(\mathrm{SU}_C(2)^s\) is very ample if \(C\) is not hyperelliptic*, Duke Math. J. 82 (1996), 503–552, Theorem 3.5.1, [DOI](https://doi.org/10.1215/S0012-7094-96-08222-8).

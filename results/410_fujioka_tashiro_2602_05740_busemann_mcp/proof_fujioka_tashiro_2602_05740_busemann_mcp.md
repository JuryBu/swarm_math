# Radial embeddings and manifold points in Busemann spaces with the measure contraction property

## Abstract

We give an affirmative argument for Problem 8.1 of Fujioka and Tashiro. The issue is to find a first manifold point without imposing a Hausdorff reference measure or geodesic completeness. On a small compact convex ball we choose the highest degree in which an open set has nonzero reduced singular homology. One degree higher, a relative class has nonempty local support (via a finite-cover relative Mayer-Vietoris detection argument analogous to Huang's local-homology detection). Radial contractions close to the identity preserve that support near one of its points, using the closed neighborhood retract local-homology injection of Kleiner and Leeb (reproved self-containedly here with fixed \(\mathbb F_2\) coefficients). Iterating the contractions towards nearby centers gives an open set of topologically inner points. Local geodesic extension there allows the manifold theorem for geodesically complete neighborhoods to be applied.

## 1. Statement and conventions

**Theorem.** Let \(X\) be a nonempty locally Busemann space in the sense of Fujioka and Tashiro, with a locally finite, locally positive Borel measure satisfying local \(\mathrm{MCP}(K,N)\), where \(K\leq 0\) and \(1\leq N<\infty\). If \(X\) is not a singleton, it contains a manifold point of positive integer dimension. In particular the conclusion holds without assuming that the measure is Hausdorff measure or that geodesics can always be extended. A singleton is a manifold of dimension zero.

Consequently, in the nonsingleton case, \(X\) is a topological manifold with boundary, in a single dimension \(n\leq N\); its manifold interior is geodesically convex, has full reference measure, and is its \(n\)-regular locus. This last assertion is the application of [FT, Corollary 5.11], not a new proof of that corollary.

The source of the question is [FT, v3, §8, Problem 8.1, PDF p. 37, source label \(\mathtt{prob:mfd}\), lines 2205–2208]. Section 7 of this version concerns almost flat structure. The following conventions matter.

* [FT, §§2.1–2.3, lines 379–395, 401–407, 416–426, 447–451]: the ambient space is complete and geodesic, hence connected, and admits neighborhoods whose restricted metric is Busemann convex. Geodesic extension is an additional condition, distinct from completeness of the metric. Radial maps on a Busemann neighborhood are single-valued, continuous, and \(t\)-Lipschitz.
* [FT, §2.4, lines 468–489, 503–518, Definition 2.5 and Remark 2.6]: the metric-measure convention includes separability; local positivity means every nonempty open ball has positive measure, so its support is all of \(X\). In a uniquely geodesic neighborhood, \(\Phi_t^p(x)\) is at distance \(t d(p,x)\) from \(p\). For \(K=0\), all base points, all measurable \(A\) with \(0<m(A)<\infty\), and all \(0\leq t\leq1\), the requirement is \(m(\Phi_t^p A)\geq t^N m(A)\). For \(K<0, N>1\), the integrand multiplying \(dm(x)\) is \(t[\sinh(tu)/\sinh(u)]^{N-1}\), \(u=d(p,x)\sqrt{-K/(N-1)}\); in [O, Definition 2.1, p. 808] the quotient \(0/0\) at \(u=0\) is set to \(1\) (while continuous extension gives \(t\), total factor \(t^N\)), and for \(K\leq 0, N=1\) the entire power factor is read as \(1\) so the total coefficient is simply \(t\) (never substituting \(N=1\) into the denominator \(N-1\)). Because any nontrivial geodesic neighborhood is atomless ([O, Corollary 2.6]), the diagonal convention at \(u=0\) does not affect the integral, and on a singleton both forms hold trivially. We use the cited structural consequences, which cover all \(N\geq 1\), rather than evaluating the \(N>1\) integrand at \(N=1\). Local MCP is imposed on convex neighborhoods with the restricted metric and measure. No globalization of MCP is used.
* [FT, §3.1, lines 641–651]: a manifold point has a neighborhood homeomorphic to \(\mathbb R^n\). Neither the metric-measure convention nor Problem 8.1 explicitly excludes a singleton. The notation for the positive-dimensional strata is introduced separately at lines 1150–1156. If a strictly positive manifold dimension is required, the nonsingleton proviso in our statement is necessary. As usual an existence problem about a metric measure space presupposes a nonempty space.

The proof uses one consequence of the measure estimate for geometry and two for size. First, [FT, Proposition 3.8, lines 803–812], following Kapovitch–Ketterer, gives genuine nonbranching, not just uniqueness of the shortest segment between its two endpoints. Second, local MCP yields local doubling, proper small closed balls and Hausdorff dimension at most \(N\) [FT, lines 510–518; O, Theorem 5.1 and Corollary 2.7]. Thus small balls have finite covering dimension, by the classical topological-dimension bound by Hausdorff dimension for separable metric spaces. This does not identify their dimension with \(N\).

## 2. A top-degree support on a compact ball

Unless indicated otherwise all chains are finite singular chains with coefficients in \(\mathbb F_2\), and \(|c|\) denotes the union of images of the simplices with nonzero coefficient in \(c\), after cancellation. Such a carrier is compact. A tilde denotes reduced homology.

Choose a nondegenerate compact closed metric ball \(Q=\overline B_X(a,R)\) so small that \(Q\) is convex and its restricted metric is Busemann, and that it lies in a local MCP neighborhood. To see that these conditions may be used together, first take neighborhoods at \(a\) for both conditions and then a closed ball sufficiently far inside their intersection. Shortest segments between points of the smaller ball cannot leave the larger neighborhood by the triangle inequality, and Busemann convexity keeps them in the smaller ball. Compactness follows from local properness; nondegeneracy follows by following a shortest segment from \(a\) to another point of \(X\). Write \(D=\operatorname{diam} Q>0\). All references to open sets in Sections 2–4 are relative to \(Q\).

The ball \(Q\) is contractible by radial contraction. It is locally contractible, since smaller relative balls, being intersections of convex balls in the chart, are convex. Its finite covering dimension gives a Euclidean embedding by the Menger–Nöbeling theorem. In this embedding \(Q\) is compact and locally contractible, hence a Euclidean neighborhood retract by the ENR criterion [H, Appendix, Theorem A.7]. Fix an embedding \(i:Q\hookrightarrow\mathbb R^M\) with an open neighborhood \(E\) and a retraction \(\rho:E\to i(Q)\). For each open \(W\subset Q\), \(i(W)\) is a retract of the open Euclidean set \(\rho^{-1}(i(W))\). The homology of \(W\) therefore injects into that of this open set, which vanishes in degrees greater than \(M\) (open Euclidean sets admit triangulations of dimension \(M\)). This supplies a *uniform finite* upper bound independent of \(W\).

Let
\[
 d=\max\{j\geq1:\ \widetilde H_{j-1}(V)\ne0
               \text{ for some open }V\subset Q\}.
\]
The set is nonempty since two disjoint nonempty open balls give a disconnected open set. Finiteness follows from the preceding bound. In particular, for every open \(W\subset Q\),
\[
 H_d(W)=0,\qquad H_{d+1}(Q,W)=0. \tag{1}
\]
The second identity follows from the exact sequence of the pair and the contractibility of \(Q\). There is no need to identify \(d\) with the covering dimension.

Choose \(V\) witnessing the maximum. By contractibility and \(d\geq1\), the reduced long exact sequence identifies \(H_d(Q,V)\) with \(\widetilde H_{d-1}(V)\). Take \(c\in C_d(Q)\) representing a nonzero class, with \(|\partial c|\subset V\). Put
\[
 S_c=\{z\in Q\setminus|\partial c|:\ [c]\ne0
                            \text{ in }H_d(Q,Q\setminus\{z\})\}.
\]

**Lemma 1 (detection).** \(S_c\cap(Q\setminus V)\ne\varnothing\), and \(S_c\) is closed in \(Q\setminus|\partial c|\).

**Proof.** This finite-cover Mayer–Vietoris detection on a compact ball is the finite-chain counterpart of the local-homology detection mechanism in [Hu, Definition 3-1 and proof of Lemma 3-2, pp. 2299–2301] (which uses \(\mathbb Z/2\) coefficients, finite covers of compact fibers, and relative Mayer–Vietoris injectivity one degree below vanishing). For open \(A,B\subset Q\) the relative Mayer–Vietoris segment is
\[
 H_{d+1}(Q,A\cup B)\longrightarrow H_d(Q,A\cap B)
       \longrightarrow H_d(Q,A)\oplus H_d(Q,B).
\]
For clarity, the diagonal and difference maps give a short exact sequence of chains from \(C_*(Q,A\cap B)\) through \(C_*(Q,A)\oplus C_*(Q,B)\) to \(C_*(Q)/(C_*(A)+C_*(B))\). Subdivision for the open cover of \(A\cup B\) identifies the homology of the last quotient with the relative homology for \(A\cup B\). By (1), the second arrow in the display is injective. Induction gives joint detection on finite intersections of open sets.

Suppose for every \(z\in Q\setminus V\) the local class were zero. Then \(c=\partial e_z+b_z\) for some chains in \(Q\) with \(|b_z|\) missing \(z\). Choose a closed relative neighborhood \(K_z\) of \(z\) missing both \(|b_z|\) and \(|\partial c|\); compactness of those carriers permits this choice. The class of \(c\) vanishes relative to \(A_z=Q\setminus K_z\). Finitely many interiors of \(K_z\) cover the compact set \(Q\setminus V\). For those finitely many indices, \(A=\bigcap A_z\) contains \(|\partial c|\) and lies in \(V\). The class of \(c\) relative to \(A\) vanishes by joint detection, so its image relative to \(V\) vanishes, a contradiction. Finally, any relation \(c=\partial e+b\) with \(|b|\) missing a point continues to hold relative to the complements of all points in a sufficiently small neighborhood disjoint from \(|b|\) and \(|\partial c|\). This gives the asserted relative closedness. \(\square\)

## 3. An injection for closed neighborhood retracts

**Lemma 2 (local specialization of Kleiner–Leeb [KL, Lemma 6.1.2]).** Let \(Y\subset Q\) be closed and let \(r:O_0\to Y\) be a retraction from an open neighborhood. For every \(y\in Y\), inclusion induces an injection
\[
       H_d(Y,Y\setminus\{y\})\longrightarrow H_d(Q,Q\setminus\{y\}).
\]

**Proof.** This is the local specialization \(U=Q\setminus\{y\}\) of [KL, Lemma 6.1.2, pp. 172–173] (which applies in any regular space whose open pairs have vanishing homology above degree \(d\), a hypothesis verified here from (1) and the pair exact sequence); we record the self-contained fixed-\(\mathbb F_2\) proof for completeness. Represent a class in the kernel by \(a\in C_d(Y)\); then \(|\partial a|\) misses \(y\), and \(a=\partial e+b\) in \(Q\) with \(|b|\) missing \(y\). Choose \(s>0\) so that \(A=Q\setminus\overline B_Q(y,s)\) contains \(|b|\) and \(|\partial a|\). Replace \(O_0\) by \(O=\{u\in O_0:d(u,r(u))<s/2\}\). This is open, contains \(Y\), and \(r(O\cap A)\subset Y\setminus\{y\}\).

The absolute cycle \(a-b\) is carried by \(O\cup A\); by (1), \(H_d(O\cup A)=0\), so this cycle bounds *there*. Thus the class of \(a\) vanishes in \(H_d(O\cup A,A)\). Open-cover excision identifies that group with \(H_d(O,O\cap A)\) via inclusion. Applying the retraction of pairs \((O,O\cap A)\to(Y,Y\setminus\{y\})\) proves that the original class vanishes. It was not necessary to retract all of \(Q\setminus\{y\}\) into \(Y\setminus\{y\}\). \(\square\)

## 4. Radial transport into a neighborhood

For \(x\in Q\) and \(0<t<1\) let \(h=\Phi_t^x:Q\to Q\). This is an embedding. Indeed, equal images give equal distances to \(x\); unless both endpoints are \(x\), the shortest paths from \(x\) agree on a nondegenerate initial segment by uniqueness there. Nonbranching then forces equality of the paths, since their lengths agree. Continuity and compactness prove the assertion. In particular \(Y=h(Q)\) is closed and is a neighborhood retract in \(Q\). Explicitly, \(i\circ h^{-1}:Y\to\mathbb R^M\) extends coordinatewise to a continuous map \(F:Q\to\mathbb R^M\) by Tietze extension; on the open set \(F^{-1}(E)\), \(h\circ i^{-1}\circ \rho\circ F\) retracts onto \(Y\).

Take \(p\in S_c\setminus V\) from Lemma 1. Choose \(b>0\) with \(\operatorname{dist}(p,|\partial c|)>4b\). The boundary cannot be the zero chain, since \(Q\) has trivial positive-degree homology and \(c\) is nonzero relative to \(V\). Fix \(0<t<1\) so close to 1 that \((1-t)D<b\), the same \(t\) for every center in \(Q\). For any \(x\in Q\), every point of \(|\partial c|\) travels less than \(b\) during the homotopy \(\Phi_s^x,\ t\leq s\leq1\). Hence this boundary track misses \(B_Q(p,2b)\). The singular prism identity gives
\[
       [h_*c]=[c]\quad\text{in }H_d(Q,Q\setminus\{w\})
               \quad (w\in B_Q(p,2b)). \tag{2}
\]

If \(z\in S_c\) and \(h(z)\in B_Q(p,2b)\), the homeomorphism \(Q\to Y\) takes the nonzero local class at \(z\) to a nonzero class of \(h_*c\) at \(h(z)\) in \(Y\). Lemma 2 preserves this class in \(Q\), and (2) shows \(h(z)\in S_c\). Now fix any \(x\in B_Q(p,b)\) as center and start at \(z_0=p\). The iterates \(z_j=h^j(p)=\Phi_{t^j}^x(p)\) lie on the segment from \(p\) to \(x\) in \(B_Q(p,b)\); they converge to \(x\). Each lies in \(S_c\) by the preceding implication. Lemma 1 gives \(x\in S_c\). We have proved
\[
                         B_Q(p,b)\subset S_c. \tag{3}
\]
The order of this argument is important. No radial map has been assumed open or surjective, nor is the measure of \(S_c\) used. It is the inclusion on local homology *after embedding* that permits transport in (2).

## 5. Passage to an open locally extendible region

The open ball \(B_X(a,R)\) is dense in \(Q\): a boundary point is approached along its radial segment from \(a\). Thus \(B_Q(p,b)\cap B_X(a,R)\) contains a nonempty \(X\)-open ball \(U\) with closure inside this intersection, chosen small enough to be convex in the original chart. For \(w\in U\), (3) gives nonzero \(H_d(Q,Q\setminus\{w\})\). Excision identifies it with \(H_d(B_X(w,s),B_X(w,s)\setminus\{w\})\) for all sufficiently small \(s>0\), since \(w\) is in the ambient interior of \(Q\). The small ball is contractible, so \(\widetilde H_{d-1}(B_X(w,s)\setminus\{w\})\ne0\). The punctured ball is not contractible. This is precisely a topologically inner point in [FT, §3.1, lines 641–648].

By [FT, Proposition 3.4, lines 654–660], each \(w\in U\) is geometrically inner: segments ending at \(w\) can be extended past it. In particular a terminal segment of any nonconstant local geodesic with endpoint in \(U\) extends a positive distance beyond that endpoint inside \(U\); take a short extension, since \(U\) is open. The same argument applies to the opposite endpoint. The enlarged curve is a local geodesic because it coincides with the original curve before the final short segment and with its geodesic extension across the junction. Thus \(U\) is locally geodesically complete. This does **not** say that its metric is complete or that all geodesics of \(X\) extend indefinitely.

Apply [FG, Definition 2.2, Theorem 1.5] to \(U\) with the restricted metric. It is connected (indeed convex), separable, locally compact, locally geodesically complete and locally Busemann nonpositively curved. Definition 2.2 imposes no global metric completeness. There is no geodesic tripod in \(U\): an isometric tripod would give two shortest paths with a common nondegenerate initial arm and different terminal arms. Consequently [FG, Theorem 1.5] makes \(U\) a topological manifold. Alternatively [FG, Theorem 1.1] already gives a Euclidean open patch in a nontrivial GNPC space. Since \(U\) is open in \(X\), this is the required point. A nonempty open ball in a nontrivial geodesic space contains a segment of positive length; consequently its manifold dimension is not zero. The global assertion now follows from [FT, Corollary 5.11, lines 1392–1397]. \(\square\)

## 6. Comparisons and sharp distinctions

1. The noncollapsed theorem [FT, Theorem 1.5, lines 225–229] requires MCP for \(\mathcal H^n\) with the *matching* parameter \(n\). Its seed theorem is [FT, Theorem 5.13], using finite upper density, almost extension under radial contraction, uniqueness of tangents, and the Magnabosco–Mondino–Rossi rectifiability theorem (lines 1409–1499 and 1682–1706). Such density need not be finite in the present setting: Lebesgue measure on a line has infinite upper \(N\)-density for \(N>1\). Our proof never makes a tangent limit. The CAT case already follows by the separate argument in [FT, Remark 5.20, lines 1708–1711]. Both underlying topological tools in Sections 2–3 have direct prior precedents: [KL, Lemma 6.1.2, pp. 172–173] establishes top-degree local-homology injectivity for closed neighborhood retracts in general regular spaces with open-pair vanishing above degree \(d\), and [Hu, Definition 3-1 and proof of Lemma 3-2, pp. 2299–2301] uses \(\mathbb Z/2\) finite-cover relative Mayer–Vietoris detection on compact fibers (compare also [BKS, §3] for locally finite homology supports in proper piecewise Euclidean CAT(0) 2-complexes). What is new here is coupling these two known tools to a single fixed finite relative chain \(c\) under iterated radial embeddings \(\Phi_t^x\) in a nonbranching locally Busemann ball, yielding an open locally extendible neighborhood without tangent cones or density hypotheses.
2. A true branch is excluded by [FT, Proposition 3.8] in any dimension, for an arbitrary admissible full-support measure. On a book of \(m\ge3\) Euclidean half-spaces with a common wall and constant positive page weights, one can also see the multiplicity loss explicitly for \(\mathrm{MCP}(0,N)\) (and locally for any fixed \(K<0\)). Write the model as \(\mathbb R^j\times T_m\) with the Euclidean product metric and \(T_m\) the star of \(m\) rays. Base the contraction at height \(P\) on a lightest page, with tangential coordinate zero. Take a common box of tangential side 2 and radial interval \([1,2]\) on each other page. For \(t<1\) and \((1-t)P>2t\), all images coincide on the base page, with tangential side \(2t\) and radial interval \([(1-t)P-2t,(1-t)P-t]\). The image-to-source mass ratio is \(t^{j+1}w_{\min}/\sum_{i\ne\min} w_i\le t^{j+1}/(m-1)\), strictly less than \(t^N\) for \(t\) sufficiently close to 1 at any fixed finite \(N\), directly violating \(\mathrm{MCP}(0,N)\). Set \(P=3/(1-t)\); for any fixed \(K<0\), fixing such \(t,P\) with strict margin and rescaling all distances by \(\lambda\downarrow 0\) keeps the mass ratio unchanged while the \(K<0\) comparison factor on the bounded source box converges uniformly to \(t^N\), so local \(\mathrm{MCP}(K,N)\) also fails on arbitrarily small seam neighborhoods. This explicit computation concerns the indicated product weights, not arbitrary Borel measures. Nor does an embedded topological letter Y, by itself, give a metric tripod.
3. For \(k\ge0\), the weighted ray \(([0,\infty),|\cdot|,x^k dx)\) satisfies \(\mathrm{MCP}(0,k+1)\): for \(p,x\ge0\) the density after the affine change of variables is \(t((1-t)p+tx)^k\ge t^{k+1}x^k\) for \(t>0\) (the \(t=0\) case is immediate). Equality holds when \(p=0\). The endpoint has no two-sided extension, but every positive point is a manifold point. For the two-sided density \(|x|dx\), use \(p=-1,\ t=1/2,\ A=[1,1+h]\). Its image is \([0,h/2]\); the masses are \(h^2/8\) and \(h+h^2/2\). Their ratio tends to zero as \(h\downarrow0\), contrary to \(2^{-N}\) for any finite \(N\). A common dilation localizes the obstruction at zero. This is the example already recorded by [FT, Example 2.7, line 500]. Removing a null spine or concentrating the measure on a proper closed subset of the ambient space is not a way around the full-support hypothesis.

## References

* [FT] T. Fujioka and K. Tashiro, [*Busemann and MCP*, arXiv:2602.05740v3](https://arxiv.org/abs/2602.05740v3). References to line numbers are to the distributed file named main.tex, including comments and blank lines; theorem numbers are those of the [official preprint PDF](https://arxiv.org/pdf/2602.05740v3).
* [FG] T. Fujioka and S. Gu, [*Geodesically complete Busemann spaces of nonpositive curvature*, arXiv:2612.16269v1](https://arxiv.org/html/2612.16269v1). In particular §1.1, Theorems 1.1 and 1.5, and §2.3, Definition 2.2.
* [O] S. Ohta, [*On the measure contraction property of metric measure spaces*](https://ems.press/journals/cmh/articles/1473), Comment. Math. Helv. **82** (2007), 805–828 (Definition 2.1, p. 808; Corollary 2.6; Corollary 2.7; Theorem 5.1).
* [KL] B. Kleiner and B. Leeb, [*Rigidity of quasi-isometries for symmetric spaces and Euclidean buildings*](https://www.numdam.org/item/PMIHES_1997__86__115_0/), Publ. Math. Inst. Hautes Études Sci. **86** (1997), 115–197 (in particular Lemma 6.1.2, pp. 172–173).
* [Hu] J. Huang, [*Top-dimensional quasiflats in CAT(0) cube complexes*](https://msp.org/gt/2017/21-4/gt-v21-n4-p09-p.pdf), Geom. Topol. **21** (2017), 2281–2352 (in particular Definition 3-1 and proof of Lemma 3-2, pp. 2299–2301).
* [BKS] M. Bestvina, B. Kleiner and M. Sageev, [*Quasiflats in CAT(0) complexes*](https://math.nyu.edu/~bkleiner/quasiflat.pdf), §3.
* [H] A. Hatcher, [*Algebraic Topology*](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf), §§2.1–2.2 and Appendix A (in particular Theorem A.7, p. 525).
* R. Engelking, [*Dimension Theory*](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/engelking.pdf), Chapter 1 (Theorem 1.11.4, Euclidean embedding for separable finite-dimensional metrizable spaces).

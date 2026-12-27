# Four subspaces inside endomorphism algebras of Gorenstein-projective tau-tilting modules

**Abstract.** A representation-finite string algebra can have a basic Gorenstein-projective \(\tau\)-tilting module with representation-infinite ordinary endomorphism algebra. This answers Problem 5.4 of Liu and Xin [1] negatively over every algebraically closed field of arbitrary characteristic. One family has \(n\ge 10\) simples (starting at dimension 70): four mutually orthogonal uniserials map to a fifth module, and their corner endomorphism algebra is the hereditary four-subspace algebra. A second family has six simples (starting at a 19-dimensional ordinary endomorphism algebra): a square-zero radical endomorphism of a projective supplies the fourth distinguished line inside an eight-dimensional quotient of a four-summand corner. No minimality among all string algebras is asserted.

## 1. Statement and elementary tools

Fix an algebraically closed field \(k\) of arbitrary characteristic. All modules are finite dimensional. Write \(C_n\) for the quiver with arrows \(i\to i+1\) modulo \(n\), \(J\) for its arrow ideal, and \(\Lambda(n,L)=kC_n/J^L\). Write \(I(a,r)\) for the **right** module with consecutive basis positions \(0,\ldots,r-1\) at residues \(a,\ldots,a+r-1\); the outgoing arrow moves a basis vector to the next one, or to zero at the end. Here \(1\le r\le L\). We also write \([a,b]=I(a,b-a+1)\) for a lifted interval and \(P_a=I(a,L)\). A basic support \(\tau\)-tilting module is the module component of a pair \((T,Q)\) with \(Q\) projective, \(\operatorname{Hom}(T,\tau T)=\operatorname{Hom}(Q,T)=0\), and \(|T|+|Q|=n\), where bars count nonisomorphic indecomposable summands. In both constructions \(Q=0\).

**Theorem.** Each of the following admits a basic Gorenstein-projective \(\tau\)-tilting right module \(T\) with representation-infinite ordinary endomorphism algebra \(\operatorname{End}(T)\):

1. \(\Lambda(n,7)\) for every \(n\ge10\);
2. \(\Lambda(6,6q+3)\) for every \(q\ge2\).

Each input algebra is monomial, with one incoming and one outgoing arrow at every vertex, hence a string algebra. It is Nakayama: the indecomposables are precisely the \(nL\) modules \(I(a,r)\) [2, Prop. 2.2] (with our increasing labels along arrows, reversing the decreasing label convention of [2]). Moreover the projectives have pairwise distinct simple socles \(S_{a+L-1}\), and \(P_a\) is the corresponding indecomposable injective (the dual of the left projective of paths ending there, with the dual basis reversed). Thus the algebra is self-injective. Every module is Gorenstein-projective: splice a projective resolution and an injective coresolution; the terms are projective and applying \(\operatorname{Hom}(-,\Lambda)\) preserves exactness. No assumption about preservation of Gorenstein-projectivity by completion is needed. These are not classical tilting modules: over a self-injective algebra, finite projective dimension implies projectivity, by splitting a finite resolution from its last projective syzygy. Our modules contain short nonprojective summands.

**Shift calculus.** A basis of \(\operatorname{Hom}(I(a,r),I(b,s))\) consists of maps indexed by integers
\[
  \max(0,s-r)\le d<s,\qquad b+d\equiv a\pmod n.
\]
The map of shift \(d\) sends source position \(i\) to target position \(i+d\), interpreted as zero off the right end. Indeed the image of the generator must have the correct degree and be annihilated by the length-\(r\) path. Allowed shifts give distinct basis vectors (compare [2, Lem. 2.4] for the nonvanishing criterion; the explicit shift count gives exact multiplicity). Composable shifts add; the product vanishes if the sum reaches the last target's length. The Auslander--Reiten translate of \(I(a,r)\) is \(I(a+1,r)\) when \(r<L\), and zero for \(r=L\), by [2, Prop. 2.2] with reflected labels. Independently, the minimal projective presentation for \(r<L\) is \(P_{a+r}\to P_a\to I(a,r)\to0\), the first map given by the length-\(r\) path. Applying [3, Prop. 2.4(b)] over the opposite algebra (to match our right-module convention, without changing \(\tau\)), the vanishing of \(\operatorname{Hom}(Y,\tau I(a,r))\) is equivalent to surjectivity of that path from \(Ye_a\) to \(Ye_{a+r}\).

In particular, a chain of nested nonprojective intervals is mutually \(\tau\)-compatible if the spanning interval and its one-step translate together lie in a window of at most \(n\) consecutive integers. In this window there are no residue aliases. A nonzero map from \([a,b]\) to \([c+1,d+1]\) would require \(c+1\le a\le d+1\le b\), impossible for nested \([a,b]\), \([c,d]\): either \(a\le c\) or \(b\le d\). A projective with top outside all translated intervals is compatible as well, since \(\operatorname{Hom}(P_i,Y)\simeq Ye_i\).

**Passing from a corner to the full algebra.** If \(U\) is a direct summand of \(T\), then \(E=\operatorname{End}(U)=eBe\) for its projection in \(B=\operatorname{End}(T)\). For finite-dimensional left \(E\)-modules \(V\), the functor \(Be\otimes_E V\) is fully faithful: the adjunction unit is the isomorphism \(V\simeq e(Be\otimes_E V)\) (since left multiplication by \(e\) splits \(Be\) as a right \(E\)-module with image \(E\)). It therefore preserves indecomposables and reflects isomorphisms without assuming exactness or flatness of \(Be\). In particular an explicit infinite family for a quotient of \(E\) gives one for \(B\), by inflation and then induction. This is the corner principle of [1, Lemma 5.1]. We describe **left** modules of endomorphism algebras so that an arrow for \(U_i\to U_j\) acts in the same direction (note that readers comparing [5] should keep in mind that [5] writes maps in traversal order). Vector-space duality \(D=\operatorname{Hom}_k(-,k)\) gives the equivalent right-module assertion. We never treat \(eBe\) as a quotient of \(B\).

## 2. A hereditary corner in a ten-simple example

The corner has five vertices. Take \(n\ge10,L=7\). Choose the projectives \(P_i\) with \(i\notin\{4,5,6,7,8,9\}\), and adjoin the six intervals
\[
  [6,6],\ [5,6],\ [5,7],\ [4,7],\ [4,8],\ [3,8].
\]
Their direct sum with the chosen projectives is \(T\). These intervals are nested, and all their translates lie in \([4,9]\). Section 1 gives \(\tau\)-rigidity; the \(n-6+6=n\) distinct summands prove \(\tau\)-tilting.

Consider its summand \(U\) with centre \(P_0=[0,6]\) and the four leaves
\[
  P_3=[3,9],\quad [4,8],\quad [5,7],\quad [6,6].
\]
The leaves are strictly nested at both ends, so no two distinct leaves have a map in either direction. Each maps to \(P_0\) in dimension one: the shifts are \(3,4,5,6\), respectively. No leaf contains vertex 0, so none receives a map from \(P_0\). Each endomorphism space at a single vertex has dimension one. This exhausts all 25 Hom blocks, not only their stable quotients. The nine-dimensional corner \(E=\operatorname{End}(U)\) is the hereditary path algebra of four arrows towards a common sink (type \(\widetilde{D}_4\)); there are no composable nonidentity arrows.

Using the classical ordered four-subspace family of Bernstein--Gel'fand--Ponomarev [6, p. 18], give the sink space \(k^2\), the four leaves \(k\), and use as the images of the four ordered arrows the lines through
\[
  (1,0),\ (0,1),\ (1,1),\ (1,\lambda),\qquad \lambda\in k\setminus\{0,1\}.
\]
Fixing the first three lines forces a scalar at the sink and the same scalar at their sources. The fourth arrow forces either equality of parameters or zero scalar. Thus each representation is a brick, and different parameters are not isomorphic. There are infinitely many parameters even over an algebraic closure of a finite field. Section 1 induces this family to \(\operatorname{End}(T)\). At \(n=10\), the input has dimension \(10\cdot7=70\), and the shift count gives \(\dim B=34\).

## 3. A six-vertex family: the fourth line comes from a loop

Set \(n=6,\ L=6q+3,\ q\ge2\). Take \(P=P_4\) and the five short intervals \(V_j\) in this order:
\[
 [6,6],\quad[5,6],\quad[5,7],\quad[4,7],\quad[4,8].
\]
Their translates stay in \([5,9]\), missing \(4\bmod6\). The combined window \([4,9]\) has six vertices. The same compatibility argument proves \(T=P\oplus\bigoplus_{j=1}^{5}V_j\) is basic Gorenstein-projective \(\tau\)-tilting, of full support.

Take \(U=P\oplus V_1\oplus V_3\oplus V_5\), with the three leaves indexed by \(i=1,2,3\) in that order. The shift calculation yields the entire corner:

- \(\operatorname{End}(P)=k[x]/(x^{q+1})\), with \(x\) the shift by six. The three leaves have scalar endomorphisms and vanish pairwise under Hom.
- There is one \(b_i\) from leaf \(i\) to \(P\), of shift \(L-i\); \(xb_i=0\). Out of \(P\) there is only \(a:P\to V_5\), of shift zero; \(ax=0\).
- Writing compositions in functional order, \(ab_i=0\) for every \(i\), and \(b_3a=x^q\). These exhaust the products other than powers of \(x\), identities, and zero products dictated by endpoints.

Indeed the top of \(P\) is 4, contained only in the largest leaf; the socle of \(P\) is at 0, contained in all three. Their lengths \(1,3,5\) give precisely the three shifts stated. Thus \(E\) has dimension \(q+8\). Killing \(a\) and \(x^2\) gives an eight-dimensional quotient \(D\) with one loop \(x\), three incoming arrows \(b_i\), and all length-two paths zero. The inequality \(q\ge2\) matters: at \(q=1\) one has \(b_3a=x\), so killing \(a\) also kills \(x\) and drops the quotient to dimension seven; for \(q\ge2\), the surviving eight independent classes are the four idempotents, \(x\), and the three \(b_i\).

At the centre of \(D\) put \(k^3=W\oplus k e_3\), \(W=\langle e_1,e_2\rangle\). Put \(x e_3=e_1\), \(xW=0\). Three one-dimensional outer spaces map to the lines spanned by \(e_2,\ e_1+e_2,\ e_1+\lambda e_2\) in \(W\), respectively (with \(\lambda\in k\setminus\{0,1\}\) for four distinct lines). The relations hold. Any endomorphism preserves the additional distinguished line \(kx e_3=k e_1\) and the plane \(\ker x=W\). As in the four-line mechanism of [6], preservation of the first three distinguished lines (including \(k e_1\)) forces a scalar \(t\) on \(W\); commutation with \(x\) forces the action on \(e_3\) to be \(t e_3+w\), \(w\in W\). The outer maps then force \(t\) on the leaves. Thus its endomorphism ring has residue field \(k\) and square-zero radical \(W\); it is local, *not* a field. An isomorphism between parameters must have \(t\ne0\), whence the last line forces their equality. Inflation and corner induction give infinitely many indecomposables of the full ordinary endomorphism algebra. This proves the theorem.

## 4. The ordinary endomorphism algebra at \(q=2\)

For a fully explicit presentation, index the six summands by \(0=P,1=V_1,\ldots,5=V_5\). The following is its **map quiver**, with shifts in parentheses:
\[
 x:0\to0\ (6),\quad a:0\to5\ (0),\quad b:1\to2\ (1),\quad c:2\to0\ (13),\\
 d:3\to2\ (0),\quad f:3\to4\ (1),\quad g:4\to0\ (12),\quad h:5\to4\ (0).
\]
In the following relations words record arrows in order of traversal, e.g. \(ahg=g\circ h\circ a\). With path multiplication by function composition this presents \(B\); with path multiplication by left-to-right concatenation it presents \(B^{\rm op}\):
\[
 xa=cx=ca=gx=ga=xxx=0,\qquad xx=ahg,\qquad dc=fg.
\]
Here the displayed list is a convenient generating set of relations rather than a minimal one (in traversal notation \(xxx=(ahg)x=ah(gx)=0\) already follows from \(xx=ahg\) and \(gx=0\)); omitting the redundant generator \(xxx\) leaves the quotient algebra and its dimension unchanged. For direct verification, the Hom dimension matrix, with sources as rows, is
\[
\begin{pmatrix}
3&0&0&0&1&1\\1&1&1&0&0&0\\1&0&1&0&0&0\\
1&0&1&1&1&0\\1&0&0&0&1&0\\1&0&0&0&1&1
\end{pmatrix}.
\]
The arrows are precisely the nonidentity basis maps giving a basis of the radical modulo its square (note that \(a,d,h\) have shift zero while still lying in the radical because their endpoints are distinct summands). To check the presentation by hand, the nonzero words of length two before identifications are \(xx,ah,bc,dc,fg,hg\), and the only nonzero length-three word is \(ahg\). No word of length four survives modulo the relations. Modulo the two identifications there are \(6+8+6+1-2=19\) distinct basis maps (identities included); in particular no missing relation can reduce the dimension further. This ordinary algebra is the one for which the infinite family was constructed, not the stable endomorphism algebra.

## 5. Scope and relation to prior work

Liu and Xin [1, Thm. 5.3] prove the positive result under the \(G\)-condition. Our cyclic truncations have complementary perfect paths of every positive length less than \(L\) (the unique continuation of a path to length \(L\) is its perfect successor, and these form a permutation of nontrivial paths), hence they violate the \(G\)-condition. Closely related to our setup, Liu and Xin [1, Example 6.3] already use a self-injective cyclic Nakayama algebra \(kC_3/J^{3m+1}\), complementary perfect paths, a full-support Gorenstein-projective \(\tau\)-tilting module, and a mixed-length binomial relation in the ordinary endomorphism algebra to demonstrate nonmonomiality outside the \(G\)-condition, without resolving representation type. Likewise, the Cohen--Macaulay Auslander counterexamples of [4, Remark 4.4] (internal numbering of `arXiv:2303.06645v1`, pointing to Examples 3.6 and 3.17) concern the additive generator of all Gorenstein-projectives rather than a basic support \(\tau\)-tilting module, and the stable-gentleness theorem of [5] does not control the projective corner used here. The distinguishing step of the present note is realizing the classical four-line configuration [6] inside \(\tau\)-compatible ordinary endomorphism corners—directly as a hereditary \(\widetilde{D}_4\) corner in \(\Lambda(n,7)\) and via the loop-supplied fourth line \(\operatorname{im}(x)\) in \(\Lambda(6,6q+3)\)—yielding representation-infinite ordinary endomorphism algebras. It gives upper bounds of six vertices and dimension 70 for the two *separate* minimization questions, not an example attaining both simultaneously.

There is also an immediate general lower bound of two simples, which is a specialization of the local-algebra classification in Adachi--Iyama--Reiten [3, Example 6.1] (showing that the only basic support \(\tau\)-tilting modules over a local algebra are \(A\) and \(0\)). For completeness over a basic local representation-finite algebra \(A\): any nonprojective nonzero module \(T\) has a minimal projective presentation with nonzero first projective term \(A^b\) (\(b>0\)) whose differential has entries in \(\operatorname{rad} A\). Applying \(\operatorname{Hom}(-,T)\) lands in \((T\operatorname{rad}A)^b\subsetneq T^b\) by Nakayama's lemma, ruling out \(\tau\)-rigidity by [3, Prop. 2.4(b)]; the remaining basic choices \(T=A\) and \(T=0\) have representation-finite endomorphism algebras \(A\) and \(0\).

## References

1. Y.-Z. Liu and Z. Xin, *Endomorphism algebras of Gorenstein-projective modules over string algebras*, 2026, [arXiv:2610.00937v1](https://arxiv.org/abs/2610.00937v1) (Lemma 5.1, Theorem 5.3, Problem 5.4, and Example 6.3).
2. T. Adachi, *The classification of \(\tau\)-tilting modules over Nakayama algebras*, J. Algebra **452** (2016), 227--262, [doi:10.1016/j.jalgebra.2015.12.013](https://doi.org/10.1016/j.jalgebra.2015.12.013) (preprint [arXiv:1309.2216v3](https://arxiv.org/abs/1309.2216v3), Proposition 2.2 and Lemma 2.4; our cycle labels increase rather than decrease along arrows).
3. T. Adachi, O. Iyama and I. Reiten, *\(\tau\)-tilting theory*, Compos. Math. **150** (2014), 415--452, [doi:10.1112/S0010437X13007422](https://doi.org/10.1112/S0010437X13007422) (preprint [arXiv:1210.1036v4](https://arxiv.org/abs/1210.1036v4), Proposition 2.4(b) applied to \(A^{\rm op}\) and Example 6.1).
4. Y.-Z. Liu and C. Zhang, *On String Algebras and the Cohen--Macaulay Auslander Algebras*, Appl. Categ. Structures **32** (2024), art. 17, [doi:10.1007/s10485-024-09779-8](https://doi.org/10.1007/s10485-024-09779-8) (preprint *The Cohen-Macaulay Auslander algebras of string algebras*, [arXiv:2303.06645v1](https://arxiv.org/abs/2303.06645v1); internal references Theorem 4.3, Remark 4.4, and Examples 3.6, 3.17 refer to v1).
5. J. Schröer and A. Zimmermann, *Stable endomorphism algebras of modules over special biserial algebras*, Math. Z. **244** (2003), 515--530, [doi:10.1007/s00209-003-0492-4](https://doi.org/10.1007/s00209-003-0492-4) (preprint [arXiv:math/0208150v1](https://arxiv.org/abs/math/0208150), Theorem 1.1; maps written in traversal order).
6. I. N. Bernstein, I. M. Gel'fand and V. A. Ponomarev, *Coxeter functors and Gabriel's theorem*, Uspekhi Mat. Nauk **28** (1973), no. 2 (170), 19--33; English transl., Russian Math. Surveys **28** (1973), no. 2, 17--32, [doi:10.1070/RM1973v028n02ABEH001526](https://doi.org/10.1070/RM1973v028n02ABEH001526) (four-subspace one-parameter family, p. 18).

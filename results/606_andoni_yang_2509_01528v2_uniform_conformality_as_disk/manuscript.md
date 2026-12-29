# Round small spheres and asymptotic similarities on the disk

## Abstract

For a topological embedding of the open unit disk in the plane, asymptotically equal image radii on each small relative sphere, uniformly in its center, imply asymptotic symmetry at every fixed distance ratio. No global quasisymmetry, bounded image, boundary extension, or orientation hypothesis is required. In particular, the two questions of Andoni and Yang have affirmative answers in the unit-disk setting. The proof uses round inner balls to obtain compactness, tangent pairs of balls to recover midpoints, and three interior distance measurements to control points approaching the boundary of a rescaled disk.

## 1. Statement

Write \(D=\{z\in\mathbb C:|z|<1\}\). For an embedding \(f:D\to\mathbb C\), define \(H_f(x,r)\) as the supremum divided by the infimum of \(|f(y)-f(x)|\) on \(\{y\in D:|y-x|=r\}\). No entire-circle requirement is imposed. All radii below may be restricted to \(0<r<1\); every such sphere is nonempty at every center. On a relative sphere a bound \(H\le K\) is equivalently the pairwise bound in both orders. This avoids requiring either extremum to be attained. On complete circles compactly contained in the domain, both are attained.

**Theorem.** For an embedding \(f:D\to\mathbb C\) the following conditions are equivalent.

1. \(H_f(x,r)\to1\) as \(r\downarrow0\), uniformly in \(x\in D\).
2. The condition (1.4) of Andoni and Yang holds at \(t=1\).
3. The same condition holds for every \(t>0\): given \(t,\varepsilon>0\) there is \(\delta>0\) such that distinct \(x,a,b\in D\) in a common ball of radius \(\delta\), with \(|a-x|\le t|b-x|\), satisfy \(|f(a)-f(x)|\le(1+\varepsilon)t|f(b)-f(x)|\).

For \(f:D\to G\) conformal onto a bounded Jordan domain, these are also equivalent to \(\partial G\) being a symmetric quasicircle.

A shrinking common ball and a shrinking diameter give the same sequence criterion: the diameter of a radius-\(\delta\) ball is at most \(2\delta\), and a triple of diameter \(s>0\) lies in a ball of radius \(2s\) centered at one of its members. Condition 3 implies 2; condition 2 implies 1 by applying it at equal radii in both orders, using the ball centered at \(x\). The work is to prove \(1\Rightarrow3\).

## 2. Elementary ball estimates

We use only the usual planar topological fact that an embedding of an open planar set into the plane is open (invariance of domain). For a closed ball \(\overline B(p,s)\) inside the domain of an embedding \(F\), let \(M(p,s)\) and \(m(p,s)\) be the largest and smallest target distances from \(F(p)\) on its boundary. Then
\[
 B(F(p),m(p,s))\subset F(B(p,s))\subset \overline B(F(p),M(p,s)).
\]
Indeed the boundary of the open image ball is the image of the source circle, by compactness of the closed ball and the homeomorphism onto its image. A segment from \(F(p)\) to a missing nearer point would cross that boundary. The maximum distance on the compact image is attained on the boundary, since distance from a fixed point has no local maximum in a planar open set.

Suppose \(H_F\le K\) at all centers and radii in the following comparisons, with \(K\ge1\). When \(\overline B(p,2s)\) lies inside the domain,
\[
 M(p,2s)\le(1+K)M(p,s),\qquad
 M(p,s)\le {K\over K+1}M(p,2s).                                      \tag{1}
\]
For the first inequality take \(y\) on the outer circle, let \(w=(p+y)/2\), and compare the equal source radii from \(w\) to \(y,p\). For the second choose \(w\) on the inner circle with \(|F(w)-F(p)|=M(p,s)\). The image of \(B(w,s)\subset B(p,2s)\) contains the ball centered at \(F(w)\) of radius \(m(w,s)\ge M(p,s)/K\), because \(p\) is a boundary point of that ball in the source. Taking the supremum along the ray from \(F(p)\) through \(F(w)\) gives \(M(p,2s)\ge M(p,s)+M(p,s)/K\). Finally, if \(|q-p|\le s\), containment of balls and the triangle inequality give
\[
 M(q,s)\le 2M(p,2s)\le2(1+K)M(p,s).                                  \tag{2}
\]

## 3. The normalized limit

Take any sequence of distinct triples with shrinking diameter and \(|a_n-x_n|\le t|b_n-x_n|\) for fixed \(0<t<\infty\). Put \(r_n=|b_n-x_n|>0\). Translate \(x_n\) to the origin, rotate its outward radial direction to the positive real axis (choose any direction at zero), and divide lengths by \(r_n\). Write \(\rho_n=|x_n|\). In these coordinates the source is
\[
 U_n=\{z:|\rho_n+r_n z|<1\}.
\]
Pass to a subsequence on which \((1-\rho_n)/r_n\to\lambda\in[0,\infty]\) and the normalized \(a_n,b_n\) converge; their norms are at most \(t\) and exactly 1 respectively. For \(\lambda=\infty\) every compact subset of \(\Omega=\mathbb C\) is eventually interior to \(U_n\) by the triangle inequality. For finite \(\lambda\), \(\rho_n\to1\); expanding the square gives
\[
 \Re z < {1-\rho_n^2\over2\rho_n r_n}-{r_n|z|^2\over2\rho_n}.
\]
Thus compact subsets of \(\Omega=\{\Re z<\lambda\}\) are eventually contained in \(U_n\), and every bounded convergent sequence of points of \(U_n\) has its limit in \(\overline\Omega\).

Following the general blow-up normalization and rigidity paradigm (compare Matsuzaki and Tao, Section 3.3, in the quasiline setting), normalize the target by the unique direct similarity taking the images of \(o=-3\) and \(o+i\) to \(0\) and \(i\); denote the resulting maps on \(U_n\) by \(F_n\). Both anchors belong to \(\Omega\), even when \(x_n\) tends to its rescaled boundary. On every fixed bounded range \(0<s\le R\) of normalized radii, the equal-distance comparison factor tends to one, uniformly in centers and directions whenever the compared points belong to \(U_n\). This is exactly condition 1 at physical radii \(r_n s\). In particular, we may use \(K=2\) on every such range for all sufficiently large \(n\).

**Compactness.** On compact subsets of \(\Omega\) a subsequence converges locally uniformly to a continuous map \(F\). Here are details to exclude any hidden normal-family assumption. For a compact \(T\subset\Omega\) take the compact convex hull of \(T\cup\{o\}\), and choose \(0<h<1/4\) so its closed \(4h\)-neighborhood lies in \(\Omega\). This neighborhood, together with \(\overline B(o,1)\), is eventually inside \(U_n\). At \(o\), \(M_n(o,h)\le M_n(o,1)\le2\) by normalization and the ball estimates. Any \(p\) in the hull is reached from \(o\) in at most a fixed \(N\) steps of length at most \(h\) along the joining segment. Formula (2) bounds \(M_n(p,h)\) by \(2\cdot6^N\) throughout the hull. Summing the increments along the same path bounds \(|F_n(p)|\) uniformly. By (1),
\[
 M_n(p,2^{-k}h)\le (2/3)^k\,2\cdot6^N
\]
uniformly there. This proves equicontinuity on \(T\); apply Arzelà–Ascoli on a compact exhaustion and take a diagonal subsequence. In particular \(F(o)=0\) and \(F(o+i)=i\).

**Midpoint rigidity.** Take distinct \(u,v\) with \(s=|u-v|/2\) such that the closed balls of radius \(s\) at both points lie in \(\Omega\); write \(w=(u+v)/2\). Their open balls are disjoint; the two open image balls inscribed in \(F_n(B(u,s))\) and \(F_n(B(v,s))\) are therefore disjoint as well. Hence
\[
 |F_n(u)-F_n(v)|\ge m_n(u,s)+m_n(v,s)
 \ge {\lvert F_n(u)-F_n(w)\rvert+\lvert F_n(w)-F_n(v)\rvert\over K_n},
\]
where \(K_n\to1\). Centering the equal-radius comparison at \(w\) also shows that the two summands in the numerator have equal limits. In the limit the ordinary triangle inequality gives the reverse bound, so \(F(w)=(F(u)+F(v))/2\), including the case that the common radius vanishes.

Around every point take a ball \(B(p,h)\) whose closed triple-radius ball is in \(\Omega\). Every pair \(u,v\in B(p,h)\) satisfies the preceding hypothesis. Repeated bisection and continuity show that \(F\) preserves all convex two-point combinations there. On any nondegenerate triangle in the ball it therefore agrees with the affine map determined by the three vertices, by decomposing barycentric combinations into two-point combinations. Such triangles cover the ball by their interiors. Affine maps agreeing on an open overlap coincide; connectedness gives one affine map \(F(z)=Az+c\) on all of \(\Omega\). Equal source radii have equal image radii there, by passage to the limit in condition 1. Applying this to small multiples of \(e_1,e_2\) and then \(e_1+e_2,e_1-e_2\) shows that the two columns of \(A\) have equal length and are perpendicular. The normalization excludes \(A=0\). Thus \(F\) is the restriction of a similarity \(S\) of the whole plane, direct or opposite. No injectivity or openness of the limit was assumed.

## 4. Recovering moving boundary points

The preceding compactness is interior only. Let \(z_n\in U_n\) tend to any finite \(z\in\overline\Omega\). We claim \(F_n(z_n)\to S(z)\), including when \(z\in\partial\Omega\). Interior convergence handles \(z\in\Omega\). Otherwise choose three noncollinear interior points \(c_1,c_2,c_3\). For each fixed \(c=c_j\), compare \(z_n\) to the point
\[
 w_n=c-|z_n-c|
\]
to the left of \(c\) on its horizontal line. Its limit \(w=c-|z-c|\) belongs to \(\Omega\); a compact neighborhood of \(w\) contains \(w_n\) and lies inside \(U_n\) eventually. The two points have exactly the same source distance from \(c\), a bounded normalized radius, even if most of that circle is not inside \(U_n\). Condition 1 in both orders and local uniform convergence give
\[
 |F_n(z_n)-F_n(c)|\longrightarrow |S(w)-S(c)|=|S(z)-S(c)|.
\]
If the two compared points coincide the comparison is automatic. One such measurement bounds \(F_n(z_n)\); all three pin down every cluster point as \(S(z)\), since subtracting squared distances to three noncollinear centers gives two independent linear equations. This proves the claim without taking boundary values of the original embedding.

Apply the claim to the normalized triple \(0,A_n,B_n\to0,A,B\). Since \(|B|=1\), the limit target denominator \(|S(0)-S(B)|\) does not vanish. Along the extracted subsequence the target ratio therefore tends to \(|A|/|B|=|A|\le t\), even if \(A=0\). If condition 3 failed, there would be a fixed \(t,\varepsilon>0\) and shrinking triples with all target ratios greater than \((1+\varepsilon)t\), which this subsequence argument precludes. This proves the theorem for arbitrary planar disk embeddings.

## 5. The boundary and the two questions

For a bounded Jordan target, Theorem 1 of Andoni and Yang directly identifies full asymptotic symmetry of a conformal disk map with a symmetric quasicircle boundary. Thus the necessity in their first question follows, as does the converse by their Corollary 2. The radial transfer of asymptotic symmetry from the open disk to the boundary circle already appears in Andoni and Yang, Section 3.3, Theorem 3 (multiplying three circle points by a common \(s<1\), applying interior estimates, and letting \(s\uparrow1\), after which Brania and Yang, Theorem 3.2 yields the symmetric quasicircle). For self-contained completeness, the short-arc calculation below gives a direct verification of the symmetric quasicircle criterion from the boundary estimates without claiming a new boundary characterization; by the Carathéodory boundary theorem a conformal bijection to a bounded Jordan domain extends homeomorphically to the closed disk.

Let \(u,v\) be the source boundary points corresponding to target endpoints \(f(u),f(v)\). If these target endpoints coalesce, \(|u-v|\to0\) by uniform continuity of the inverse extension. The image of the shorter circular arc from \(u\) to \(v\) has diameter tending uniformly to zero, while the complementary arc contains a pair of antipodal points whose target separation is bounded below by compactness and injectivity on the circle. Thus the image of the short arc is the smaller-diameter target arc. Choose any \(w\) on that short arc. The source sum \((|u-w|+|w-v|)/|u-v|\) lies between 1 and the short arc length divided by its chord, which tends to 1. On any sequence, extract limits \(\alpha,\beta\ge0\) for the individual ratios; they sum to 1. Apply full asymptotic symmetry centered at \(u\), with any fixed \(t>\alpha\), and centered at \(v\), with any fixed \(t'>\beta\), then send \(\varepsilon\) to zero and \(t,t'\) down to the limits. (If \(w\) is an endpoint, there is nothing to prove.) The limsup of the normalized target sum is at most \(\alpha+\beta=1\), and its liminf is at least 1 by the triangle inequality. Since \(w\) was arbitrary, this is precisely the uniform smaller-arc criterion for a symmetric quasicircle.

In the unit-disk setting, the second question is answered in the full planar embedding class, not just for holomorphic maps or for maps already known to be quasisymmetric (the implication does not extrapolate to arbitrary metric spaces: for instance, the identity from the Euclidean real line to the real line with square-root distance satisfies the equal-radius condition at \(t=1\) while sending ratio \(1/4\) to \(1/2\) at every scale). This is not an assertion that genuinely nonconformal planar distortion can satisfy the hypothesis: equal-radius control also forces infinitesimal linear dilatation one at every interior point, the classical metric characterization of conformality up to orientation. The proof did not assume or require this characterization.

## Historical context and references

The metric-space terminology of quasisymmetry is due to Tukia and Väisälä. Gardiner and Sullivan studied symmetric structures on curves; Brania and Yang characterized symmetric quasicircles by asymptotic symmetry of appropriate boundary parametrizations. Pommerenke gives the classical boundary theory and equivalent descriptions of asymptotically conformal Jordan curves. Neither the compactness above nor the boundary-point step invokes quasisymmetry as an input.

Matsuzaki and Tao, Theorem 1.1, identify EWAS, WAS, and AS for quasisymmetric embeddings of the real line in the plane. Their Theorems 1.2–1.4 concern quasilines; the target-asymptotically-conformal version in the noncompact setting requires uniform continuity. Their Theorem 4.1 is for a quasisymmetric homeomorphism between two bounded quasicircles, at least one already asymptotically conformal. Methodologically, Section 3.3 of Matsuzaki and Tao likewise passes to normalized limits of shrinking triples and derives an affine limit by rigidity. The distinction here is that compactness is obtained directly from inscribed image balls without any quasisymmetry input, midpoint rigidity is derived in two dimensions from tangent ball pairs, and moving boundary values are recovered via three interior anchors. Their theorems concern curves rather than the open disk, and are not invoked to supply quasisymmetry or boundary regularity of an unknown target.

- Y. Andoni and S. Yang, *On asymptotically symmetric embeddings and conformal maps*, Mathematika **72** (2026), no. 3, e70112. [Fixed preprint](https://arxiv.org/abs/2509.01528v2); [journal](https://doi.org/10.1112/mtk.70112).
- K. Matsuzaki and F. Tao, *Weak Asymptotic Symmetry of Quasisymmetric Embeddings on Quasilines*, [arXiv:2609.19733v1](https://arxiv.org/abs/2609.19733v1), 2026.
- A. Brania and S. Yang, *Asymptotically symmetric embeddings and symmetric quasicircles*, Proc. Amer. Math. Soc. **132** (2004), 2671–2678.
- F. Gardiner and D. Sullivan, *Symmetric structures on a closed curve*, Amer. J. Math. **114** (1992), 683–736.
- Ch. Pommerenke, *Boundary Behaviour of Conformal Maps*, Springer, 1992.
- P. Tukia and J. Väisälä, *Quasisymmetric embeddings of metric spaces*, Ann. Acad. Sci. Fenn. Ser. A I Math. **5** (1980), 97–114.

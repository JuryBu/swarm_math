# A parity obstruction for the balanced genus of a sphere bundle over the circle

## Abstract

Within the ambient range \(d\ge3\), the proposed value \(4+3(d-3)2^{d-2}\) for the balanced genus of \(S^{d-1}\times S^1\) holds in every even dimension \(d\ge4\) and in dimension three, but is strictly too small in every odd dimension \(d\ge5\). In particular, the balanced genus of \(S^4\times S^1\) lies between 53 and 60, not 52. The obstruction combines the vertex gap for balanced triangulations of sphere bundles with a facet bound obtained by passing to cyclic covers. The argument also identifies the unique minimizing simplicial complex for the bundle realizing the proposed value in each dimension \(d\ge5\).

## 1. The invariant and the result

Write \(n=d+1\) for the number of colors. A balanced triangulation is a finite simplicial complex whose vertices are properly colored with \(n\) colors, one of each in every facet. Its dual graph has one vertex for each facet; two facets sharing a ridge are joined by an edge colored by the missing color. Fix a cyclic order \(C\) on the colors. The regular embedding surface has this graph as its one-skeleton and a disk for every bicolored cycle of consecutive colors. Put \(\rho_C=1-\chi/2\) for this surface; in the orientable case this is its genus, and otherwise it is half its nonorientable genus. The balanced genus \(\mathcal G_M\) minimizes \(\rho_C\) over the orders and balanced triangulations of \(M\) [1]. This minimum is not taken over colored pseudotriangulations.

Set
\[
 T_n=4+3(n-4)2^{n-3}.
\]

**Theorem.** For \(d\ge3\), the equality \(\mathcal G_{S^{d-1}\times S^1}=T_{d+1}\) holds if and only if \(d=3\) or \(d\) is even. In odd dimensions \(d\ge5\) the left side is strictly larger. More generally, in dimension \(n-1\ge5\), exactly one of the two standard \(S^{n-2}\)-bundles over \(S^1\) has balanced genus \(T_n\). It is the trivial bundle for odd \(n\), and the nonorientable bundle for even \(n\). Its unique minimizer up to simplicial isomorphism is the three-block complex described below.

This disproves Conjecture 6.4 of Basak and Sarkar [1]. Our new contribution is the balanced-genus obstruction, the resulting parity classification of equality, and the explicit interval for \(S^4\times S^1\); the underlying minimal complexes, ordinary face vectors, and link-summation facet inequalities build directly on Goff–Klee–Novik [4], Klee–Novik [2], and Zheng [3] as credited below. No exact value for the opposite-parity bundle in high dimensions is claimed.

## 2. From vertices to genus

For a fixed triangulation let \(v,e,p\) be its numbers of vertices, edges and facets. Let \(r_{ij}\) count faces with precisely the colors other than \(i,j\). Such faces are in bijection with the cycles in the subgraph on edge colors \(i,j\): facets containing one such face are arranged in a ring about it, and following the two colors does not change that face. Each ring has length at least four because the link is a simplicial circle colored with two colors. For fixed \(i,j\) the rings partition the \(p\) facets. Thus \(r_{ij}\le p/4\). There are \(np/2\) edges in the dual graph, so the surface Euler formula gives
\[
 \rho_C=1+\frac{(n-2)p}{4}-\frac12\sum_{\{i,j\}\in C} r_{ij}
 \ \ge\ 1+\frac{(n-4)p}{8}.                                      \tag{1}
\]
This is the counting bound of [1, Lemma 3.2].

**Lemma.** A balanced triangulation of a closed connected \((n-1)\)-manifold with connected finite covers of unbounded degree satisfies
\[
                     np\ge(2^n-2)v.                                 \tag{2}
\]

*Proof.* For a balanced normal \((n-1)\)-pseudomanifold the edge form of the balanced lower bound theorem [2, Theorem 3.4] is
\[
                2e\ge3(n-1)v-2n(n-1)\quad(n\ge3).
\]
Indeed, this is \(2h_2-(n-1)h_1\ge0\) with \(h_1=v-n\) and \(h_2=e-(n-1)v+\binom n2\). Summing over vertex links as in the proof of [2, Theorem 6.6] (and matching the affine facet inequality of Goff–Klee–Novik [4, Theorem 5.3] for balanced doubly Cohen–Macaulay complexes, in particular vertex links), we spell out its facet consequence for balanced normal pseudomanifolds:
\[
        p\ge a_n v + b_n,\qquad a_n=(2^n-2)/n,\quad b_n=4-2^n .
\]
For \(n=2\) this is equality for a cycle. Inductively, apply the result with \(n-1\) colors to each vertex link. Each edge contributes two link vertices and every facet contributes \(n\) link facets. Hence
\[
 np\ge a_{n-1}\,2e+b_{n-1}v
 \ge \bigl(3(n-1)a_{n-1}+b_{n-1}\bigr)v-2n(n-1)a_{n-1}.
\]
The coefficient of \(v\) is \(2^n-2\) and the constant is \(n(4-2^n)\), as required. Links remain balanced normal pseudomanifolds, so the induction applies throughout.

Lift the triangulation and its coloring to a connected \(t\)-sheeted cover. Because every closed simplex is contractible, its preimage consists of \(t\) homeomorphic sheets; by unique lifting, two lifts of a simplex sharing a vertex must coincide and lifts of distinct simplices intersect in at most one common face, so the lifted \(t\)-sheeted cover remains a genuine balanced simplicial complex with all simplex counts scaled by \(t\) and unchanged vertex links. Thus \(tp\ge a_n tv+b_n\). Divide by \(t\) and pass along unbounded cover degrees. This proves (2). The corresponding covering argument for edges appears already in [2, Theorem 3.9]. Both sphere bundles here have the required covers, obtained by pulling back along degree-\(t\) covers of the base circle. \(\square\)

**Vertex gap.** For \(n\ge6\), each balanced triangulation of either sphere bundle has either \(3n\) vertices or at least \(3n+2\). In the first case it is isomorphic to the complex \(B_n\) of Klee and Novik. These are established structural results, not conclusions from facet counts: the lower bound \(3n\) is [2, Proposition 6.1]; uniqueness at \(3n\) and impossibility at \(3n+1\) are [3, Theorems 3.6 and 4.6] (where [3] writes \(d\) for our color count \(n\)). Note that [3, Theorem 3.6] assumes only rational \(\beta_1\ne0\) and \(\beta_2=0\); both bundles satisfy the stronger condition \(\beta_1=1,\ \beta_2=0\), as the fiber \(S^{n-2}\) has dimension at least four. Thus the hypotheses of the uniqueness statement hold.

If \(v\ge3n+2\), equations (1) and (2) imply
\[
 \rho_C\ \ge\ 1+\frac{n-4}{8}\frac{(2^n-2)(3n+2)}{n}\ >\ T_n
 \qquad(n\ge6).                                                     \tag{3}
\]
Indeed strictness is equivalent to
\[
    (n-4)\left(\frac{2(2^n-2)}{n}-6\right)>24.
\]
The left side equals \(88/3\) at \(n=6\); it increases, since both positive factors increase (compare \(n(2^{n+1}-2)\) with \((n+1)(2^n-2)\)). No arrangement of bicolored cycles can reverse (3).

## 3. The complexes at the vertex gap

Give position \(i\) the three vertices \(x_i,y_i,z_i\) of color \(i\). The facets of \(B_n\) are exactly the words of length \(n\) using exactly two of \(x,y,z\), with subscripts determined by position. This is the balanced sphere bundle of [2, Theorem 6.3 and Remark 6.4], orientable (and the product) for odd \(n\), nonorientable for even \(n\). Geometrically its three pieces are cross-polytope boundaries with two opposite facet interiors removed, joined along the boundary spheres in a cycle.

As already recorded in [3, Lemma 3.1] for the ordinary face numbers of \(B_n\), there are \(p=3(2^n-2)\) facets; moreover, for any fixed set of \(n-2\) positions there are \(3(2^{n-2}-2)\) nonconstant two-letter words and three monochromatic words, all extending to facets, so \(r_{ij}=3(2^{n-2}-1)\) for every pair. Substitution in (1), before the inequality, gives \(\rho_C=T_n\) for **every** cyclic order. The coloring does not introduce a further choice: the graph is complete \(n\)-partite with three vertices in each part, so every proper \(n\)-coloring is obtained by renaming colors. Together with (3) and the vertex gap this proves the theorem for \(n\ge6\). For \(d=3,4\) the product values \(4,16\) were already proved in [1, Theorems 1.1–1.2 and Remark 5.13]. \(\square\)

## 4. How far above 52?

For \(S^4\times S^1\), \(n=6\), the exceptional complex \(B_6\) is nonorientable; the product needs at least 20 vertices. Equation (2) gives \(6p\ge62\cdot20\), hence \(p\ge207\), indeed \(p\ge208\) because the dual edges of a fixed color pair up its vertices. Then (1) gives genus at least 53. One does not need a search through triangulations to exclude 52.

An explicit upper bound comes from [2, Theorem 6.7] with two additional vertices. Here are the construction and the cycle count. Start with the three two-letter cross-polytope blocks in cyclic order \(xy,yz,zx\). In the \(xy\)-block replace the square on the last two colors \(a=n-1,b=n\) by the hexagon
\[
        u_a,\ u_b,\ x_a,\ x_b,\ y_a,\ y_b,\ u_a.
\]
Take its join with the \(n-2\) pairs \(\{x_i,y_i\}\) on the other colors (each pair is a discrete zero-sphere). Glue a punctured \(yz\)-block as before. At the remaining seam on the \(x\)-side there are two choices: the ordinary facet \(X=(x_1,\ldots,x_n)\), or the neighboring facet \(X'=(x_1,\ldots,x_{n-1},u_b)\). In the final block the \(z\)-facet is attached to the preceding \(z\)-facet and the opposite facet is identified, color for color, with the chosen \(X\) or \(X'\); the two copies of each gluing facet are deleted. These are the two sphere bundles of [2, Theorem 6.7]. Changing the last seam to an adjacent facet reverses the orientability choice. Both have identical counts below, so it suffices that one is the product.

Relative to \(B_n\), the replacements add \(2^{n-1}\) facets. For a color set missing two ordinary colors the extra two hexagon edges contribute \(2\cdot2^{n-4}\) new faces; if exactly one special color is missing its partner has one extra vertex, giving \(2^{n-3}\) new faces. If both are missing the change is zero. The seam correction to each such proper flag count is the same in both constructions: at each of three joins the two copies of the corresponding proper subface count once. In the quotient realization, the three unpunctured blocks have pairwise vertex intersections precisely equal to the three gluing facets (\(Y\), \(Z\), and \(X\) or \(X'\)) with empty triple intersection, and the two removed facets in each block are vertex-disjoint; consequently, the punctured blocks meet pairwise strictly along the full boundary of the corresponding seam facet, and the admissible gluings introduce no further identifications of faces or multiple edges. Thus all \(r_{ij}\) increase by \(2^{n-3}\) except \(r_{ab}\), which is unchanged. Choosing a cyclic order in which \(a,b\) are not consecutive maximizes their sum; one exists for \(n\ge4\). It yields the minimum for this model:
\[
                    T_n+(n-4)2^{n-4}.                               \tag{4}
\]
Making them consecutive increases this by \(2^{n-4}\). At \(n=6\) this gives a product with 218 facets and minimum genus 60. Consequently \(53\le \mathcal G_{S^4\times S^1}\le60\). The upper endpoint is a construction, not a claim of optimality.

## References

1. B. Basak and S. Sarkar, *Embeddings of edge-colored dual graphs of balanced 3- and 4-manifolds*, Annals of Combinatorics, [doi:10.1007/s00026-025-00799-2](https://doi.org/10.1007/s00026-025-00799-2); [arXiv:2503.06133v2](https://arxiv.org/abs/2503.06133v2).
2. S. Klee and I. Novik, *Lower bound theorems and a generalized lower bound conjecture for balanced simplicial complexes*, Mathematika 62 (2016), 441–477, [doi:10.1112/S0025579315000297](https://doi.org/10.1112/S0025579315000297); [arXiv:1409.5094v2](https://arxiv.org/abs/1409.5094v2). Numbering here follows arXiv v2.
3. H. Zheng, *Minimal balanced triangulations of sphere bundles over the circle*, SIAM Journal on Discrete Mathematics 30(2) (2016), 1259–1268, [doi:10.1137/15M1023841](https://doi.org/10.1137/15M1023841); [arXiv:1505.05598v2](https://arxiv.org/abs/1505.05598v2). Numbering follows arXiv v2 (where \(d\) denotes our \(n\)).
4. M. Goff, S. Klee and I. Novik, *Balanced complexes and complexes without large missing faces*, Ark. Mat. 49(2) (2011), 335–350, [doi:10.1007/s11512-009-0119-z](https://doi.org/10.1007/s11512-009-0119-z); [arXiv:0907.1669](https://arxiv.org/abs/0907.1669).

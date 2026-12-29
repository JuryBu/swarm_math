# The double-star bound for complete frameworks: equality in dimension four and failure in dimension five

## Abstract

For a complete graph in a maximum-norm space, the algebraic connectivity of a well-positioned framework is the smallest Fiedler value of its monochrome graphs. Let $T_d$ be the double star on $2d$ vertices with equal sides. We prove
$$
a(K_8,\ell_\infty^4)=a(T_4)=3-\sqrt7,\qquad
a(K_{10},\ell_\infty^5)>3/10>a(T_5).
$$
The first assertion follows from a capacity constraint on edges between tree centers. The second follows from an integer framework consisting of two cyclic orbits of five points. In particular, the proposed equality in all dimensions $d\ge4$ is false. We do not determine the maximum in dimension five.

## 1. Frameworks and double stars

Write $a(H)=\lambda_2(L_H)$ for the second smallest eigenvalue, counting multiplicity, of the combinatorial Laplacian of a graph on a specified vertex set. A placement in $\mathbb R^d$ is well-positioned in the maximum norm if each edge has a unique coordinate of greatest absolute displacement. Color the edge by that coordinate, and let $G_c$ have all vertices and the edges of color $c$. For $d \ge 2$ and any graph $G = (V, E)$ with $|V| \ge d + 1$ (the domain of Section 3.2, Lemma 4.5, and Theorem 4.6 of [1]; all complete graphs $K_{2d}$ considered below satisfy $|V| = 2d \ge d + 1$), the maximum-norm algebraic connectivity is
$$
a(G,\ell_\infty^d)=\max_p\min_c a(G_c),
$$
where only well-positioned placements are used. Indeed, the edge derivative of the norm is a signed difference in the winning coordinate. Grouping the columns of the rigidity matrix by coordinate therefore makes its Gram matrix a direct sum of the monochrome Laplacians. Each summand has a constant vector in its kernel; the $(d+1)$st eigenvalue of the direct sum is the smallest of the second eigenvalues, including when it vanishes. Only finitely many colorings occur. This is the maximum-norm formula of Cruickshank, Dewar and Kitson [1, Theorem 4.6 in the preprint].

In $T_d$ the two adjacent centers have degree $d$ and each supports $d-1$ leaves. The characteristic polynomial is
$$
x(x-d)(x-1)^{2d-4}\big(x^2-(d+2)x+2\big).
$$
To see this, leaf differences within each side give the $1$-eigenspace of dimension $2d-4$. On vectors constant within each leaf block, exchanging the two sides splits the four-dimensional quotient. The symmetric block has eigenvalues $0,d$, and the antisymmetric block, in center and leaf values, is represented by $\left(\begin{smallmatrix}d+1&-(d-1)\\-1&1\end{smallmatrix}\right)$. Hence $a(T_d)$ is the smaller root of the displayed quadratic.

For completeness, $d$ copies of $T_d$ are geometrically realizable. For $i=1,\ldots,d$ let $q_i$ have component $4$ in position $i$, component $1$ in positions $j>i$, and component $-1$ in positions $j<i$. Use the points $\pm q_i$. The antipodal edge for $i$ has color $i$. For $i<j$, the edge from $s q_i$ to $t q_j$ ($s,t\in\{-1,1\}$) has absolute differences $5,3$ in positions $i,j$ if $s=t$, and $3,5$ if $s=-t$. Other differences are at most $2$. Each color thus has its antipodal edge between the centers, and one leaf at each center from every other pair. This proves the lower bound in [1, Lemma 4.18].

## 2. An obstruction in four coordinates

Any coloring of $K_{2d}$ with positive minimum monochrome Fiedler value has $d$ spanning trees: each graph is connected and the total number of edges is exactly $d(2d-1)$. At each vertex their degrees sum to $2d-1$, so no individual degree exceeds $d$. A vertex attaining $d$ in one tree is a leaf in every other.

Here is a useful consequence. Suppose one can mark a vertex of degree $d$ in each tree, and let $\ell_i$ count the leaf neighbors of the marked vertex in tree $i$. The $d$ marks are distinct. An edge between two marks cannot belong to any tree in which both are leaves: a spanning tree on more than two vertices has no adjacent leaves. In its own tree a mark can join a foreign mark only at a leaf. Counting edges of the complete graph induced by the marks yields
$$
\binom d2\le \sum_{i=1}^d \ell_i.\tag{1}
$$
This inequality does not require geometric realizability.

We next identify the only eight-vertex, degree-at-most-four trees that can have $a(T)>1/3$. If a tree contains a path on six vertices, then $a(T)\le a(P_6)=2-\sqrt3<1/3$. Indeed, attaching a leaf does not increase $a$: extend a mean-zero minimizing Rayleigh vector by its value at the attachment vertex and subtract its new mean. The numerator is unchanged and the squared norm increases by $n x_v^2/(n+1)$, where $n$ was the old order. Any tree containing $P_6$ grows from it by leaf attachments.

In the remaining case there is a root at distance at most two from every vertex. If it has $k$ neighbors with respective numbers $b_i$ of children, $2\le k\le4$, $0\le b_i\le3$, and $\sum b_i=7-k$. Up to reordering, the possibilities and the shifted determinants are:
 
| $k$ | Child counts | $\det(3L_T-I)$ |
|---:|:---|---:|
| 2 | 3,2 | 1408 |
| 3 | 3,1,0 | 436 |
| 3 | 2,2,0 | 688 |
| 3 | 2,1,1 | 76 |
| 4 | 3,0,0,0 | $-176$ |
| 4 | 2,1,0,0 | 112 |
| 4 | 1,1,1,0 | $-95$ |

These small determinants can be reproduced without constructing matrices: write $t_i=2-3b_i/2$. Eliminating all grandchildren (each pivot is $2$) gives
$$
2^{7-k}\left((3k-1)\prod_i t_i-9\sum_i\prod_{j\ne i}t_j\right).
$$
Indeed the diagonal of a child before elimination is $3(b_i+1)-1$ and each grandchild subtracts $9/2$. Since $3L_T-I$ has a negative eigenvalue on constants, a positive determinant forces at least two negative eigenvalues. Only the two rows with negative determinants can exceed $1/3$. The first of these is $T_4$. The other, call it $S$, is a degree-four star with three of its four edges subdivided once. For comparison, $a(S)=(3-\sqrt5)/2>a(T_4)$. In fact, deleting its center leaves three identical rooted two-vertex branches and a single leaf; their Dirichlet blocks have minimum eigenvalue $(3-\sqrt5)/2$. Interlacing bounds $\lambda_2(L_S)$ below by this number, and opposite copies of its branch eigenvector on two arms give equality.

Were the minimum of four colors strictly greater than $a(T_4)=3-\sqrt7>1/3$, all four trees would therefore be copies of $S$. Notice that [1, Remark 4.21] already recorded the reduction of the $d=4$ equality to ruling out a decomposition of $K_8$ into four copies of $H_8 = S$ (in its Figure 6 list of eight trees, the drawing $H_2$ in fact has diameter $5$ and is already excluded by the $P_6$ bound above). Our center-edge capacity inequality (1) now completes this reduction: each copy of $S$ has one marked degree-$4$ center with only $\ell_i = 1$ adjacent leaf, so (1) would read $6 \le 4$. This excludes even an abstract edge-disjoint packing of $K_8$ by four copies of $S$. Together with the double-star placement, it proves the asserted equality $a(K_8, \ell_\infty^4) = a(T_4)$ for $d=4$.

## 3. Five cyclic colors

Index vertices by $A_j,B_j$ and coordinates by $c$, with $j,c\in\mathbb Z/5$. Put
$$
u=(6,2,1,8,4),\quad v=(6,1,6,0,1),\qquad
p(A_j)_c=u_{j-c},\quad p(B_j)_c=v_{j-c}.
$$
Adding one to all vertex subscripts also adds one to the winning coordinate. The 45 unordered pairs fall into the following nine orbits. Each row gives the five absolute differences in coordinate order:

| Pair | Absolute differences | Winner |
|:---|:---|---:|
| $A_0,A_1$ | 4,2,4,7,1 | 3 |
| $A_0,A_2$ | 5,2,2,3,6 | 4 |
| $B_0,B_1$ | 5,5,1,6,5 | 3 |
| $B_0,B_2$ | 0,0,6,5,1 | 2 |
| $A_0,B_0$ | 0,3,8,5,1 | 2 |
| $A_0,B_1$ | 5,2,7,1,4 | 2 |
| $A_0,B_2$ | 0,3,2,0,2 | 1 |
| $A_0,B_3$ | 6,2,7,5,1 | 2 |
| $A_0,B_4$ | 5,4,2,0,4 | 0 |

Every maximum is strict. Number $A_0,\ldots,A_4,B_0,\ldots,B_4$ as $0,\ldots,9$. The color-zero graph $U$ has edges
$$
09,\ 13,\ 23,\ 36,\ 38,\ 39,\ 46,\ 58,\ 78.
$$
It is connected, with nine edges, hence a tree. All other colors are translates. To compare the Fiedler values exactly, in this vertex order the consecutive leading principal determinants of $10L_U-3I$, including the empty one, are
$$
1,\ 7,\ 49,\ 343,\ 6321,\ 44247,\ 309729,\
-840007,\ -5880049,\ -22693223,\ -11414991.
$$
These are integer determinants with diagonal $10\deg_U(i)-3$ and off-diagonal $-10$ on edges. The pivots in symmetric elimination are ratios of successive entries, so exactly one is negative and none vanish. Congruence preserves inertia. Consequently $\lambda_2(L_U)>3/10$. As a second description, its characteristic polynomial is
$$
x(x-1)^2(x^2-3x+1)(x^5-13x^4+56x^3-95x^2+57x-10).
$$
For $T_5$ the quadratic is $x^2-7x+2$, whose value at $3/10$ is $-1/100$. Thus $a(T_5)<3/10$. Taking the minimum over the five colors of this particular placement and then the maximum over all placements proves the strict inequality. No assertion about the behavior in every larger dimension is needed for the counterexample.

## Reference

[1] J. Cruickshank, S. Dewar and D. Kitson, *Algebraic connectivity in normed spaces*, Linear Algebra and its Applications **739** (2026), 10–42. [DOI](https://doi.org/10.1016/j.laa.2026.03.009); [preprint, version 1](https://arxiv.org/abs/2508.00134v1), Conjecture 4.20.

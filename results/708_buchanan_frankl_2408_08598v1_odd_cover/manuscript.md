# A triangle need not save a biclique in an odd cover

## Abstract

We answer negatively Question 2 of Buchanan, Clifton, Culver, Frankl, Nie, Ozeki, Rombach, and Yin [1] on strict subadditivity of the odd biclique cover number. Let $D = K_3 \times K_3$ be the direct (tensor) product graph on a $3\times 3$ array in which two cells are adjacent exactly when they differ in both coordinates. The binary adjacency ranks of $D$ and a triangle $K_3$ are $4$ and $2$, respectively, while their odd cover numbers are $3$ and $2$; thus the rank lower bound is tight for neither summand. Yet their disjoint union $D+K_3$ requires $5 = 3+2$ bicliques. More generally, the same additivity $b_2(D+C_{2m+1}) = m+4 = 3 + b_2(C_{2m+1})$ holds for $D$ and every odd cycle $C_{2m+1}$ ($m\ge 1$). The obstruction is the incompatibility of two kinds of row dependence when the covering space has only one radical direction available.

## 1. The example

An *odd cover* of a simple graph $G$ is a family of complete bipartite graphs (bicliques) on subsets of $V(G)$ whose edge sets have symmetric difference equal to $E(G)$. The two shores of each biclique are disjoint; individual bicliques need not be subgraphs of $G$. Write $b_2(G)$ for the minimum size of an odd cover of $G$, $r(G)$ for the rank of its adjacency matrix over $\mathbb F_2$, and $+$ for disjoint union. Concatenating covers shows that $b_2$ is subadditive, and the alternating-rank lower bound gives $b_2(G) \ge r(G)/2$ [1, Eq. (1)]. Buchanan et al. ask whether $b_2(G+H) < b_2(G)+b_2(H)$ must always hold when the rank bound $r/2$ is tight for neither $G$ nor $H$ [1, Sect. 3.1, Question 2].

Let $D = K_3 \times K_3$ have vertices $(s,i)$ for $s,i\in\{1,2,3\}$, where $(s,i)$ and $(t,j)$ are adjacent if and only if $s\ne t$ and $i\ne j$. Its adjacency matrix is $P\otimes P$, where $P$ is the adjacency matrix of $K_3$. The three rows of $P$ sum to zero over $\mathbb F_2$ and any two are independent, so $r(K_3)=2$, $r(D)=4$, and $r(D+K_3)=6$.

**Theorem.** The odd cover numbers of $D$, $K_3$, and $D+K_3$ are $3$, $2$, and $5$, respectively.

For the upper bounds, we use the shore-indicator encoding of odd covers introduced in [2, Definition 3.2 and Proposition 3.3]: write each vertex label as $(x,y)$ with $x,y\in\mathbb F_2^k$ recording its memberships in the first and second shores of the $k$ bicliques. Put $e_i\in\mathbb F_2^3$ for the $i$-th standard basis vector and $\widehat e_i=\mathbf 1+e_i$. Assign to the three vertices in column $i$ ($i\in\{1,2,3\}$) the labels
$$
 a_i=(e_i,0),\qquad b_i=(0,\widehat e_i),\qquad c_i=(e_i,\widehat e_i).
$$
For each vertex and each coordinate $h\in\{1,2,3\}$, at most one shore indicator is $1$ (since $e_i$ and $\widehat e_i$ have disjoint supports); explicitly, the $h$-th biclique has disjoint nonempty shores $X_h=\{a_h,c_h\}$ and $Y_h=\{b_i,c_i : i\ne h\}$. Writing $\delta'_{ij}=[i\ne j]=e_i\cdot\widehat e_j=\widehat e_i\cdot e_j$ over $\mathbb F_2$, the cross-pairing $B((x,y),(x',y'))=x\cdot y'+y\cdot x'$ vanishes on pairs in the same row: for $(a_i,a_j)$ and $(b_i,b_j)$ both terms vanish, while for $(c_i,c_j)$ with $i\ne j$ the pair is covered by two bicliques and cancels modulo $2$ ($\delta'_{ij}+\delta'_{ij}=0$). For vertices in different rows, the cross-pairing equals $\delta'_{ij}$, precisely indicating distinct columns. Thus $b_2(D)\le 3$. A triangle is not a biclique, whereas a two-leaf star together with the edge between its leaves gives $b_2(K_3)=2$ (cf. [2, Theorem 5.1]). Concatenation gives $b_2(D+K_3)\le 5$.

## 2. Two incompatible dependencies

On $E=\mathbb F_2^k\oplus\mathbb F_2^k$, consider the split quadratic form $q(x,y)=x\cdot y$ and its nondegenerate alternating polar form $B((x,y),(x',y'))=x\cdot y'+y\cdot x'$ (this quadratic-form and polarization framework for shore vectors was also used for complete graphs in Huang, Yang, and Chen [3, §3.2, Theorem 8]). In a $k$-biclique odd cover, pointwise shore-disjointness gives $x_{v,h}y_{v,h}=0$ for every coordinate $h$, so in particular $q(p_v)=0$, and $B(p_v,p_w)$ is the adjacency indicator of $v,w$.

Write $W=\operatorname{span}\{p_v : v\in V(G)\}\subseteq E$ and let $R=W\cap W^\perp$ be the radical of $B|_W$, with $d=\dim R$. Pulling back $B|_W$ via the surjection $\mathbb F_2^{V(G)}\twoheadrightarrow W$ sending basis vectors to $p_v$ yields the adjacency matrix of $G$, so $\operatorname{rank}(B|_W)=r$. Hence $\dim W=r+d$, while $R\subseteq W^\perp$ gives
$$
 d\le \dim W^\perp=2k-\dim W=2k-r-d,
$$
and therefore $d\le k-r/2$.

If $S\subseteq V(G)$ is an *even core*—meaning every vertex of $G$ has an even number of neighbors in $S$—then $p_S=\sum_{v\in S}p_v$ satisfies $B(p_S,p_w)=0$ for all $w\in V(G)$, so $p_S\in R$. Expanding $q(p_S)$ inductively via $q(u+v)=q(u)+q(v)+B(u,v)$ with $q(p_v)=0$ counts each unordered pair inside $S$ once, giving
$$
 q(p_S)=|E(G[S])|\pmod 2.
$$
For a perfect cover ($k=r/2$, so $R=0$), this recovers the even-core obstruction of [1, Corollary 5]. Here we work one biclique above the rank bound ($d\le 1$), combining the radical quadratic value with the stronger pointwise shore-disjointness condition (note that $q(p_v)=0$ alone is weaker than pointwise disjointness, e.g., $x=y=(1,1)$).

**Array lemma.** It is impossible for an odd cover of $D$ (even inside a disjoint union $D+H$) to have label sum zero on each of the three rows and three columns of $D$.

*Proof.* In any single biclique coordinate $h$, the incidences of either shore on $D$ form a $3\times 3$ binary matrix with even sum in every row and every column. Any two nonzero such matrices have intersecting supports. Indeed, each nonzero row has weight $2$, and a single nonzero row is impossible because its two active columns would have weight $1$. If two rows are nonzero, they must occupy the same two columns, forming a $2\times 2$ rectangle of weight $4$; any two $2\times 2$ rectangles in a $3\times 3$ array share at least one row and one column, hence a cell. If three rows are nonzero, the weight is $6$, so its sum with any other nonzero weight ($\ge 4$) exceeds $9$ and their supports again intersect. Applying this to the two pointwise-disjoint shores of the $h$-th biclique, at least one shore must be empty on $D$. Consequently no biclique covers any edge inside $D$, a contradiction. $\square$

Each of the six array lines (rows and columns) of $D$ is an independent set whose vertices have $0$ neighbors in that line from the same line (and from any other component) and $2$ neighbors from each cell in the other two lines. Hence every array-line sum lies in $R$ and has $q(p_L)=0$. If $D$ admitted a $2$-biclique cover, then $r(D)=4$ would force $d\le 0$, so $R=0$ and all six line sums would vanish, contradicting the Array lemma. Thus $b_2(D)=3$.

Now suppose $D+K_3$ admitted an odd cover of size $k\le 4$. Since $r(D+K_3)=6$, we have $d\le 4-3=1$. The vertex set $S$ of the $K_3$ component is an even core with $3$ internal edges, so $p_S\in R$ satisfies $q(p_S)=1$; in particular $p_S\ne 0$ and $R=\{0,p_S\}$. The unique element of $R$ with quadratic value $0$ is therefore $0$, forcing all six array-line sums of $D$ to vanish. The Array lemma gives a contradiction, proving $b_2(D+K_3)=5$. $\square$

## 3. An infinite family

The same mechanism yields an infinite family of non-strictly-subadditive pairs. Suppose $H$ is a graph satisfying $b_2(H)=r(H)/2+1$ that contains an even core $S\subseteq V(H)$ with an odd number of internal edges. Then
$$
 b_2(D+H)=3+b_2(H).
$$
Indeed, concatenation gives $b_2(D+H)\le 3+b_2(H)=r(H)/2+4$. If $D+H$ had a cover of size $k\le r(H)/2+3=(4+r(H))/2+1$, then $d=\dim R\le 1$, while $p_S\in R$ has $q(p_S)=1$ (since $S$ remains an even core in $D+H$), forcing all six array-line sums of $D$ to vanish and contradicting the Array lemma.

In particular, take $H=C_{2m+1}$ ($m\ge 1$) with $S=V(H)$. Over $\mathbb F_2$ the adjacency rank is $r(C_{2m+1})=2m$, the full vertex set is an even core with $2m+1$ edges, and $b_2(C_{2m+1})=m+1$ by [2, Theorem 5.1] (extended to unions of cycles in [1, Theorem 8]). Hence
$$
 b_2(D+C_{2m+1})=m+4=b_2(D)+b_2(C_{2m+1})\qquad(m\ge 1),
$$
with neither summand attaining the rank lower bound.

## References

[1] C. Buchanan, A. Clifton, E. Culver, P. Frankl, J. Nie, K. Ozeki, P. Rombach, and M. Yin, *On Odd Covers of Cliques and Disjoint Unions*, Journal of Graph Theory **114** (2027), no. 1, 14–28; first published online 6 July 2026. DOI: [10.1002/jgt.70091](https://doi.org/10.1002/jgt.70091); [arXiv:2408.08598v1](https://arxiv.org/abs/2408.08598v1).

[2] C. Buchanan, A. Clifton, E. Culver, J. Nie, J. O'Neill, P. Rombach, and M. Yin, *Odd Covers of Graphs*, Journal of Graph Theory **104** (2023), no. 2, 420–439. DOI: [10.1002/jgt.22970](https://doi.org/10.1002/jgt.22970); [arXiv:2202.09822](https://arxiv.org/abs/2202.09822).

[3] T. Huang, J. Yang, and Y. Chen, *Odd covers for complete graphs and complete 3-graphs*, [arXiv:2607.07448v1](https://arxiv.org/abs/2607.07448v1) (2026).

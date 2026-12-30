# Sparse sets at the linear threshold in triangle-free graphs

## Abstract

Let $T_k(j)$ be the least order that forces a set of $j$ vertices inducing maximum degree at most $k$ in every triangle-free graph. We prove $T_k(k+i)=k+2i-1$ for all integers $2\le i\le k$, settling Conjecture 5.1 of Ekim, Erdem, and Gimbel in full generality. The proof distinguishes whether two vertices of degree greater than $k$ are adjacent. At order one below the threshold, every extremal graph is bipartite. For fixed $p=i-1$ and sufficiently large $k\ge \max\{p+1,\lfloor p^2/4\rfloor\}$, we characterize all extremal graphs by a staircase bound on the missing-edge degrees of their smaller part; their reduced missing-edge bipartite types (with distinguished sides and isolated rows retained) stabilize once $k\ge \max\{p+1,\lfloor p^2/4\rfloor,\binom{p}{2}-p\}$, lifting previously computed initial counts to the entire diagonals $i=2,3,4,5,6$.

## 1. The threshold

Graphs are finite, simple, and undirected. A vertex subset $S$ of a graph $G$ is *$k$-sparse* if $\Delta(G[S])\le k$, and *$k$-dense* if every vertex of $G[S]$ has at most $k$ non-neighbours in $S$. Write $N(v)$ for the open neighbourhood of $v$.

Demirci, Ekim, Gimbel, and Yıldız [1, Theorem 5.5 of the preprint `arXiv:1912.03705`] determined the bipartite defective Ramsey number $R_k^{\mathrm{BIP}}(a,j)=2j-k-1$ for $k\ge 2$, $a\ge 2k+3$, and $k+2\le j\le 2k$. In any bipartite graph, every $k$-dense set can contain at most $k+1$ vertices on each side (since vertices on the same side are pairwise non-adjacent), so no $k$-dense $a$-set exists when $a\ge 2k+3$. Thus their result gives the threshold $2j-k-1$ for forcing a $k$-sparse $j$-set in bipartite graphs across the linear regime $k+2\le j\le 2k$.

Ekim, Erdem, and Gimbel [2, Conjecture 5.1] conjectured that the same formula holds for all triangle-free graphs: for every pair of integers $2\le i\le k$, $T_k(k+i)=k+2i-1$ with $K_{i-1,k+i-1}$ extremal. In [2], they already established the lower bound $K_{i-1,k+i-1}$ for all $2\le i\le k$, proved the first three diagonals $i=2,3,4$ (Theorems 3.3, 3.7, and 3.8), completely classified the extremal graphs on the first two diagonals (Theorem 3.3 shows that $K_{1,k+1}$ is the unique extremal graph for $i=2$, and Theorem 3.7 shows that $K_{2,k+2}$ and $K_{2,k+2}-e$ are the only two extremal graphs for $i=3$), and recorded finite initial counts in [2, Table 1] together with structural stabilization observations after Conjecture 5.1. We now give a unified proof of the upper bound for all $2\le i\le k$.

**Theorem 1.** For all integers $2\le i\le k$,
$$T_k(k+i)=k+2i-1,$$
and the complete bipartite graph $K_{i-1,k+i-1}$ is extremal.

**Proof.** Put $j=k+i$. As noted in [2], the complete bipartite graph $K_{i-1,k+i-1}$ has $j+i-2$ vertices, and every $j$-set meets the smaller part while taking at least $j-(i-1)=k+1$ vertices from the larger part, forcing a vertex of induced degree greater than $k$.

Now let $G$ be a triangle-free graph of order $j+i-1=k+2i-1$, and set $H=\{v\in V(G):d_G(v)>k\}$. If two vertices $u,v\in H$ are adjacent, then $N(u)$ and $N(v)$ are disjoint independent sets: a common neighbour would form a triangle with $uv$, and an edge inside either neighbourhood would form a triangle with $u$ or $v$. Since $|N(u)|\ge k+1$ and $|N(v)|\ge k+1\ge i$, we may pick $k$ vertices from $N(u)$ and $i$ vertices from $N(v)$. The resulting $j$-set induces a bipartite graph with parts of sizes $k$ and $i\le k$, so its maximum degree is at most $k$.

Otherwise $H$ is an independent set. If $|H|\le i-1$, then at least $(k+2i-1)-(i-1)=j$ vertices lie outside $H$, and all of them have degree at most $k$ in $G$, so any $j$ of them form a $k$-sparse set. If $|H|\ge i$, choose $i$ vertices from $H$ together with any $k$ remaining vertices of $G$. Each chosen vertex in $H$ has neighbours only among the at most $k$ chosen vertices outside $H$, while every chosen vertex outside $H$ already has degree at most $k$ in $G$. In every case we obtain a $k$-sparse $j$-set. Monotonicity for larger orders follows by passing to an induced subgraph. $\square$

*(Note that the upper range $i\le k$ is essential: for $j=k+i\ge 2k+1$, every $j$-set in $K_{j-1,j-1}$ meets both parts with larger part at least $\lceil j/2\rceil\ge k+1$, forcing $T_k(j)\ge 2j-1>2j-k-1$.)*

## 2. Extremal structure and diagonal stabilization

Fix $p=i-1$, so $1\le p\le k-1$ and $j=k+p+1$. An extremal graph has $k+2p$ vertices and no $k$-sparse $j$-set.

**Proposition 2.** In every extremal triangle-free graph of order $k+2p$, the vertices of degree greater than $k$ form an independent set $H$ of size $p$, and its complement $L=V(G)\setminus H$ of size $k+p$ is also independent.

**Proof.** The adjacent-pair argument of Theorem 1 uses only the degrees of $u,v\in H$, not the order of $G$, so $H$ is independent. If $|H|\ge p+1$, choosing $p+1$ vertices from $H$ and $k$ remaining vertices yields a $k$-sparse $j$-set; if $|H|\le p-1$, then $|L|\ge k+p+1=j$ yields a $k$-sparse $j$-set inside $L$. Hence $|H|=p$ and $|L|=k+p$. Finally, suppose $xy$ were an edge in $L$. Retain all $p$ vertices of $H$ together with $x,y$ and any $k-1$ further vertices of $L$ (possible since $|L|=k+p\ge k+1$). Because $G$ is triangle-free, no vertex of $H$ is adjacent to both $x$ and $y$, so each vertex of $H$ has at most $1+(k-1)=k$ neighbours in the chosen $j$-set; vertices of $L$ already have degree at most $k$ in $G$. This contradiction proves that $L$ is independent. $\square$

Represent any spanning subgraph of $K_{p,k+p}$ by its $p$ small-side *rows* (vertices of $H$) and $k+p$ large-side *columns* (vertices of $L$). Let $d_1\ge\cdots\ge d_p$ be the numbers of *missing* edges (non-adjacencies) in the $p$ rows, sorted in nonincreasing order.

**Theorem 3.** Suppose $k\ge p+1$ and $k\ge\lfloor p^2/4\rfloor$. A triangle-free graph of order $k+2p$ is extremal if and only if it is a spanning subgraph of $K_{p,k+p}$ whose sorted row missing-edge counts satisfy
$$d_t\le p-t\qquad(1\le t\le p).$$

**Proof.** By Proposition 2 it suffices to test spanning subgraphs of $K_{p,k+p}$. Any $j$-set takes $t$ rows with $1\le t\le p$ and $b=j-t=k+p+1-t$ columns. Each selected column has induced degree at most $t\le p<k$. A selected row has induced degree at most $k$ precisely when at least $r=b-k=p+1-t$ of its missing columns are included among the $b$ chosen columns.

If $d_t\le p-t=r-1$ for every $1\le t\le p$, then any choice of $t$ rows includes a row with at most $d_t<r$ missing columns in the entire graph, so no $k$-sparse $j$-set exists. (This sufficiency direction holds for all $k\ge p+1$, without the quadratic bound.)

Conversely, suppose $d_t\ge r$ for some $1\le t\le p$. For each of the first $t$ rows, choose $r$ of its missing columns. Their union has at most $tr$ columns, and
$$(t-1)r=(t-1)(p-(t-1))\le \lfloor p^2/4\rfloor\le k,\qquad\text{so}\qquad tr\le k+r=b.$$
Since $b\le k+p$, we may enlarge this union arbitrarily to $b$ columns. Together with the first $t$ rows, these $b$ columns form a $k$-sparse $j$-set. $\square$

Given a spanning subgraph of $K_{p,k+p}$ satisfying the criterion of Theorem 3, define its *reduced missing-edge bipartite graph* as the bipartite graph with distinguished row side (of size $p$, retaining all isolated rows) and column side (consisting only of columns having at least one missing edge), where an edge joins row $r$ to column $c$ whenever $(r,c)$ is *missing* in the original graph. Isomorphisms of reduced missing-edge graphs are required to preserve the row side and the column side. Indeed, in the original graph every row has degree at least $(k+p)-(p-1)=k+1$ while every column has degree at most $p\le k$, so ordinary graph isomorphisms of the original extremal graphs automatically preserve the bipartition sides. (Retaining the side distinction in the reduced graph is essential: for $p=4$, the $3\times 3$ missing-edge block with row supports $\{a,b,c\},\{a\},\{b\}$ plus one isolated row and its transpose plus one isolated row are isomorphic as uncolored graphs, yet have row defect sequences $(3,1,1,0)$ and $(2,2,1,0)$, yielding non-isomorphic extremal graphs for every $k\ge 5$.) Up to side-preserving isomorphism (i.e., row and column permutations), the reduced missing-edge graph together with $k$ uniquely determines the original graph.

**Corollary 4.** For fixed $p\ge 1$, the set of side-preserving isomorphism types of reduced missing-edge graphs—and hence the total number of extremal triangle-free graphs of order $k+2p$ up to isomorphism—is constant for all
$$k\ge\max\left\{p+1,\ \lfloor p^2/4\rfloor,\ \binom{p}{2}-p\right\}.$$

**Proof.** Under $d_t\le p-t$, the total number of missing edges is at most $\sum_{t=1}^p (p-t)=\binom{p}{2}$, so at most $\binom{p}{2}$ columns contain a missing edge. Whenever $k+p\ge \binom{p}{2}$ and $k\ge\max\{p+1,\lfloor p^2/4\rfloor\}$, every admissible reduced missing-edge graph embeds into $k+p$ columns, and padding with complete columns recovers precisely the extremal graphs of Theorem 3. $\square$

For $1\le p\le 5$, the stabilization threshold $\max\{p+1,\lfloor p^2/4\rfloor,\binom{p}{2}-p\}$ equals $p+1$, covering the entire diagonal $k\ge p+1$. While [2, Theorems 3.3 and 3.7] had already classified all extremal graphs on the first two diagonals ($i=2,3$, counts $1$ and $2$) and [2, Table 1] computed the finite initial counts $1,2,7,46,723$ at $k=i=2,3,4,5,6$, Corollary 4 proves that these exact counts persist uniformly across all $k\ge i$ along each of the five diagonals $i=2,3,4,5,6$.

**Example 5.** Immediate column-by-column stabilization fails in general once $p\ge 6$, showing that the quadratic assumption of Theorem 3 cannot be dropped unconditionally. Take $p=6$, $k=7$ ($n=19, j=14$). Form a spanning subgraph of $K_{6,13}$ in which one row is complete and each of the other five rows misses a disjoint pair of columns (using $10$ of the $13$ columns). Any $14$-set takes at least one row. Taking the complete row forces it to see at least $8$ retained columns; taking $t\le 4$ incomplete rows requires each to miss at least $7-t\ge 3$ retained columns, impossible since each misses only $2$; taking all $5$ incomplete rows leaves $9$ retained columns, too few to cover all $10$ disjoint missing columns. Thus this graph is extremal at $k=7$. Appending one complete column and raising $k$ to $8$ ($n=20, j=15$) destroys extremality: the $5$ incomplete rows together with their $10$ missing columns form a $15$-set of maximum degree $8$.

## References

1. Y. E. Demirci, T. Ekim, J. Gimbel, and M. A. Yıldız. *Exact values of defective Ramsey numbers in graph classes*. Discrete Optimization **42** (2021), 100673. DOI: `10.1016/j.disopt.2021.100673`; preprint `arXiv:1912.03705`.
2. T. Ekim, B. N. Erdem, and J. Gimbel. *Sparse sets in triangle-free graphs*. Mathematica Bohemica **151**(3) (2026), 385–405. DOI: `10.21136/MB.2025.0079-24`; preprint `arXiv:2406.03290v2`.

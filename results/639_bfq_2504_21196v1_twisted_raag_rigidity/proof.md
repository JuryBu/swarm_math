# Rigidity of satellite-free special mixed graphs

## Abstract

A finite mixed graph records both commuting and Klein-bottle relations. We prove that if every head of an arrow is a sink and no such sink has a satellite, then the associated abstract group determines the mixed graph. The proof recovers the underlying simple graph, with the arrow tails distinguished, from a canonical filtration on cup products in degrees one and two. The heads are marked by a character detected by crossed homomorphisms. A change of basis in the resulting exterior graph tensor can affect a marked vertex only along a neighborhood domination; the satellite condition excludes exactly the relevant off-diagonal changes.

## 1. Statement

Graphs are finite, simple and without loops, with at most one edge of either kind on each unordered pair. The presentation of $G=T(\Gamma)$ has the vertices as generators, a relation $ab=ba$ for each undirected edge, and $aba=b$ for each arrow $a\to b$. In the latter relation **the head conjugates the tail to its inverse**. A graph is special if every edge at a head points into that head. Write $N(v)$ for the open neighborhood, ignoring directions. A satellite of a nonisolated sink $w$ is a nonneighbor $v\ne w$ with $\varnothing\ne N(v)\subseteq N(w)$. An isolated vertex can neither have nor be a satellite.

**Theorem.** Suppose $\Gamma$ is special and has no satellites. If $T(\Gamma')\cong T(\Gamma)$ for any finite mixed graph $\Gamma'$, then $\Gamma'$ and $\Gamma$ are isomorphic as mixed graphs.

The converse (rigidity implies absence of satellites) and the Droms subclass are treated by Blumer, Foniqi and Quadrelli [1]. The theorem here addresses their Conjecture 1.5; neither recursive cone decompositions nor the absence of induced squares or four-vertex paths is assumed. We do not assert that an abstract isomorphism must permute the conjugacy classes of the original generators.

## 2. The canonical marking

Let $V=H^1(G;\mathbf F_2)$ and use additive notation for characters in $V$. The coordinate functions on the generators form a basis $x_i$: every relator has even exponent sums. In particular $n=\dim V$ is the number of vertices. Associate to $s\in V$ the sign character $\chi=(-1)^s$. The space of maps $d:G\to\mathbf C$ satisfying $d(gh)=d(g)+\chi(g)d(h)$ is intrinsic; these are crossed homomorphisms themselves, not their quotient by principal ones. Prescribe $X_a=d(a)$ freely on a free generating set. Factoring through the presentation imposes one equation per edge:
$$
\begin{array}{ll}
(1-\chi(b))X_a+(\chi(a)-1)X_b=0 & (a\text{---}b),\\
(1+\chi(a)\chi(b))X_a+(\chi(a)-1)X_b=0 & (a\to b).
\end{array}
$$
These conditions are sufficient because $\chi$ factors through $G$ and the relators normally generate the kernel. The dimension is $n$ precisely when each row is zero. Thus an undirected edge forces both signs positive, while an arrow forces its tail positive and its head negative. The set $\Sigma$ of characters attaining dimension $n$ is nonempty exactly for a special graph. In that case
$$
\Sigma=s_0+I,\qquad s_0=\sum_{w\text{ a head}}x_w,\qquad
 I=\langle x_i:i\text{ isolated}\rangle .
$$
In particular, an abstract isomorphism transports the affine set $\Sigma$ and its translation space $I$ (and forces any competitor $\Gamma'$ to be special; note that isomorphism-invariance of being special is already proved in Blumer, Foniqi and Quadrelli [1, Lemma 7.4], distinct from the general signatures of [1, Definition 2.1]; what the full-dimension crossed-homomorphism locus adds here is the intrinsic affine head-marking $\Sigma = s_0 + I$ used in Section 5). When no arrows occur, $s_0=0$; free factors arising from isolated vertices require no special conventions.

## 3. An exterior graph tensor from group cohomology

For $W=H^2(G;\mathbf F_2)$ denote the cup product by $\mu:V\times V\to W$. There is a basis $e_{ij}$ indexed by edges such that
$$
x_i x_j=\begin{cases}e_{ij}&\{i,j\}\in E,\\0&\text{otherwise},\end{cases}
\quad(i\ne j),\qquad x_i^2=\sum_{i\to j} e_{ij}.                 \tag{1}
$$

Indeed, the presentation complex has $|E|$ two-cells and can be made a classifying space by attaching cells of dimension at least three, giving $\dim W\le|E|$. Each edge presentation (torus or Klein bottle group) maps to $G$ by its generators, whether or not one uses injectivity. Restrict cohomology to these edge groups. For each of them the two coordinate classes have nonzero product. In the torus both squares vanish. In the Klein bottle the head class lifts to an integral class and squares to zero; the tail class has no lift to a $\mathbf Z/4$ character, since twice its value must vanish. Its square is nonzero by the mod-two Bockstein identity $\beta x=x^2$ for degree one. The mixed product is nonzero by mod-two Poincaré duality: the head is nonzero and has zero square, so it pairs nontrivially with the other basis vector. Here both surfaces are aspherical. The edge products in $G$ consequently restrict to the individual coordinate units in the sum of the $|E|$ one-dimensional spaces. The upper bound is attained and restriction is injective; checking the remaining products edgewise gives (1).

Because mod-$2$ cup product is graded-commutative, $xy=yx$ for degree-one classes over $\mathbf F_2$, so $(x+y)^2=x^2+y^2$ and $x\mapsto x^2$ is $\mathbf F_2$-linear. Put $F=\ker(x\mapsto x^2)$. By (1), $F$ is the span of the non-tails: squares of distinct tails are nonempty sums on disjoint edge sets. In a special graph the heads belong to $F$, so $\Sigma\subset F$. Filter $V$ by $F\subset V$ and $W$ by
$$
W_0=\langle FF\rangle\ \subseteq\ W_1=\langle FV\rangle\ \subseteq\ W_2=W .
$$
Multiply on the associated graded spaces, giving $\bar V=F\oplus(V/F)$ of weights zero and one, respectively, and $\bar W=W_0\oplus W_1/W_0\oplus W/W_1$: replacing a weight-one representative $x$ by $x+f$ ($f\in F$) changes its product with a weight-zero class only inside $W_0$ and its product with another weight-one class only inside $W_1$, so the graded product is well-defined and intrinsic without choosing any splitting of $V\twoheadrightarrow V/F$. The successive layers of $\bar W$ have bases indexed by edges with zero, one and two tail endpoints, respectively. Indeed this follows directly from (1), since squares of non-tails vanish. Every tail square in (1) is in $W_1$ (its targets are non-tails), and therefore its weight-two square vanishes. Distinct vertices have product the edge basis vector if adjacent, and zero if not. Thus on $\bar V$ the product is alternating, and
$$
K=\ker(\bigwedge^2\bar V\longrightarrow\bar W)
  =\langle x_i\wedge x_j:\ i\ne j,\ \{i,j\}\notin E\rangle.       \tag{2}
$$
In (2) the symbol $x_i$ for a tail means its class modulo $F$. For the related restricted Lie algebra in characteristic two, see [4, Corollary 4.6 and Example 4.11]; (1) here concerns the group itself. The marking $\Sigma$ lives in the actual weight-zero summand, not in a noncanonical lift. Consequently an abstract group isomorphism yields an invertible weight-preserving linear isomorphism of the pairs $(\bar V,K)$ carrying $\Sigma$ to $\Sigma'$ (reversing the group isomorphism if necessary).

## 4. A linear lemma with distinguished vertex colors

For a simple graph $L$ with vertices partitioned into colors, use one basis vector per vertex and let $K_L$ be the span of its nonedge wedges. An isomorphism of these data is linear, preserves the color summands, and takes $K_L$ onto the other nonedge space. The following elementary argument works over an arbitrary field, including $\mathbf F_2$. The relationship between graph isomorphism and exterior nonedge spaces is classical; see [2, 3] and Dani and Mainkar [5, Sections 3–4 and Theorem 4.2] (where the matrix-unit, coherent-component, and block-triangular structure of graph Lie-algebra stabilizers already appears over $\mathbf R$) for antecedents on uncolored ordinary graphs. Mainkar [2] works away from characteristic two, and none of these precedents supply the arbitrary-field, vertex-colored, marking-preserving factorization needed here; we give a direct self-contained proof valid over every field, including $\mathbf F_2$.

Define $i\preceq j$ if the vertices have the same color and $N(i)\setminus\{j\}\subseteq N(j)$. This is a preorder. For transitivity, take distinct $i,j,k$ with $i\preceq j\preceq k$. A neighbor $u$ of $i$ distinct from $k$ is forced to neighbor $k$ by the two inclusions unless $u=j$. In that exceptional case $i$ neighbors $j$, hence $i$ neighbors $k$ by $j\preceq k$, and then $k$ neighbors $j$ by $i\preceq j$, as needed. Cases of equal indices are immediate.

**Lemma.** Any isomorphism $A$ of the colored nonedge data can be written $P H$, where $P$ is a color-preserving graph isomorphism represented by a permutation matrix, and both $H,H^{-1}$ have entries only at positions $(i,j)$ with $i\preceq j$ in the source graph.

**Proof.** For any operator $M$ on the vertex space let $D_M(u\wedge v)=Mu\wedge v+u\wedge Mv$. Among color-preserving operators, the condition $D_M K_L\subseteq K_L$ says precisely that $M_{ij}$ vanishes unless $i\preceq j$. In fact for a nonedge $j,k$ an edge term $i\wedge k$ in $D_M(j\wedge k)$, with $i\notin\{j,k\}$, has coefficient $\pm M_{ij}$ and cannot be canceled by a term containing $j$. These are all obstructions. Denote this pattern algebra by $B_L$. Multiplication respects the pattern by transitivity. Its invertible matrices and their inverses have the pattern: order the equivalence classes of the preorder in a linear extension, and use diagonal blocks and strictly triangular blocks (or Cayley–Hamilton for the inverse).

Every invertible matrix in $B_L$ preserves the nonedge space under its exterior square. To see this, such matrices are generated by allowed off-diagonal additions, invertible diagonal scalings, and changes of basis within equivalence blocks. Block changes are themselves generated by elementary operations with both positions allowed. After normalizing the invertible diagonal blocks, eliminate the allowed strict triangular entries by row additions in triangular order; all intermediate products respect the pattern, and the diagonal is one. Each allowed addition $x_j\mapsto x_j+c x_i$ preserves every nonedge wedge modulo $K_L$: if $j,k$ are nonadjacent, so are $i,k$ unless $i=k$, which contributes zero. Its inverse is the opposite addition. Thus the claimed preservation is equality.

It suffices first to factor $A=H'P$, with $H'$ a pattern unit in the target. Naturality of $D$ conjugates $B_L$ to $B_{L'}$. The coordinate projectors in the source give, by conjugation, $n$ nonzero orthogonal idempotents $Q_i$ in $B_{L'}$ summing to the identity, each with image the line of $Ax_i$. Projection onto a diagonal equivalence block is an algebra homomorphism. On each block the images of these idempotents give a direct sum decomposition, so the sum of their ranks over all indices and blocks is $n$. Each $Q_i$ contributes to some block: otherwise it would be strictly triangular by blocks, hence nilpotent, impossible for a nonzero idempotent. It follows that each $Q_i$ contributes rank one on exactly one block $C_i$, with exactly $|C|$ indices assigned to each $C$. A column of $Q_i$ from block $C_i$ has nonzero component there for some choice of column; all its nonzero entries lie in equivalence blocks $C$ satisfying $C\preceq C_i$ in the block partial order (not merely preceding $C_i$ in an arbitrary linear extension). Since this column spans the image, the same support restriction holds for $Ax_i$. The block has the color of $i$.

Choose any bijection of the assigned indices with the vertices of each block, and let $P$ be the resulting permutation. Then $H'=AP^{-1}$ is an invertible target pattern matrix. Since both $H'$ and $A$ preserve the appropriate nonedge spaces, $P$ takes the source nonedges bijectively to the target nonedges. It is a colored graph isomorphism. Applying this factorization instead to $A^{-1}$ and inverting gives the lemma. $\square$

## 5. Rigidity

Apply the lemma with the two colors given by the weights in (2). If $w$ is a head, every neighbor of $w$ is a tail. Thus a distinct, nonisolated vertex $i$ of the same color as $w$ is not adjacent to $w$. If $i\preceq w$ it satisfies $\varnothing\ne N(i)\subseteq N(w)$, making it a satellite. This is excluded. Consequently column $w$ of a source pattern unit is supported only at $w$ and at isolated vertices. Columns of isolated vertices are supported on isolates, since no nonisolated vertex is adjacent to an isolate or has empty neighborhood. The unit and its inverse therefore preserve $I$; each head line in $F/I$ is fixed and, over $\mathbf F_2$, its nonzero point is fixed. In particular $Hs_0=s_0\pmod I$.

Choose the isomorphism $A$ from Section 3, with $A\Sigma=\Sigma'$. Write $A=P H$ on the source as in the lemma. Since a graph isomorphism permutes isolated vertices, $P I=I'$. It follows that $P s_0=s_0'\pmod{I'}$. Neither side has an isolated coordinate, so they are equal. Hence $P$ takes the set of heads exactly to the set of heads. In a special graph the underlying graph and that set determine every arrow: the edges at such a vertex point toward it, and all remaining edges are undirected. This proves the theorem. $\square$

## Priority scope note

Public bibliographic and open-problem registry checks conducted on 2026-12-29 UTC (arXiv, OpenAlex, Crossref, DataCite, zbMATH Open, MathDB `#368229` listed open with zero solutions, World Research State, Palomar, HexagonMath, clopen.solutions, Left to Solve, theses.fr, and GitHub issue records) did not locate a prior proof of Conjecture 1.5 of [1] for general satellite-free special mixed graphs. Access to the publisher's online-first PDF of [1] (`doi:10.4171/GGD/1024`) and some restricted catalog interfaces (e.g. Zenodo search API) was paywalled or HTTP 403 at inspection time, so no claim of absolute priority against inaccessible texts is made.

## References

1. S. Blumer, I. Foniqi and C. Quadrelli, *Droms theorems for twisted right-angled Artin groups*, arXiv:2504.21196v1 (2025); Groups, Geometry, and Dynamics, online first (2026), doi:10.4171/GGD/1024.
2. M. G. Mainkar, *Graphs and two-step nilpotent Lie algebras*, Groups, Geometry, and Dynamics 9 (2015), 55–65, doi:10.4171/GGD/305. The general graph tensor and basis-change principle are antecedents, not rigidity results for twisted Artin groups.

3. K. H. Kim and F. W. Roush, *Homology of certain algebras defined by graphs*, Journal of Pure and Applied Algebra 17 (1980), 179–186.
4. S. Blumer, *Restricted graph Lie algebras in characteristic two*, arXiv:2507.07627, doi:10.46298/cm.17062.
5. S. G. Dani and M. G. Mainkar, *Anosov automorphisms on compact nilmanifolds associated with graphs*, Transactions of the American Mathematical Society 357 (2005), 2235–2251, [doi:10.1090/S0002-9947-04-03711-0](https://doi.org/10.1090/S0002-9947-04-03711-0).

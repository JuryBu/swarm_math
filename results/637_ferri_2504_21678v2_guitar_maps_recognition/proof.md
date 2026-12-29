# Recognizing composites and inverses of reflection guitar maps

## Abstract

A binary guitar map is a permutation of a Cartesian square whose columns are specified right translations. Column membership alone does not characterize such maps: representatives of the columns must satisfy a simultaneous lifting condition. We compute the exact cardinality of the set of lifts using partial permutations on a graph, path transports, and fixed points. For non-degenerate base solutions the edge maps are permutations before restriction. For involutive right non-degenerate solutions there is a profile-free version without edge coloring. The construction works over arbitrary finite or infinite sets and allows non-bijective reflections. On a finite set there is an independent second formula by elimination of local integer-valued factors.

## 1. Sources, arrows, and hypotheses

Write composition from right to left. A braided set is a set $X$ with an endomorphism $r:X^2\to X^2$ satisfying $r_{12}r_{23}r_{12}=r_{23}r_{12}r_{23}$ on $X^3$. Write $r(a,b)=(s_a(b),d_b(a))$. Right non-degeneracy means every right translation $d_b$ is a bijection; left non-degeneracy means every left translation $s_a$ is a bijection; non-degeneracy means both. Invertibility of $r$ and involutivity $r^2=1$ are separate assumptions. Put $K=1\times k$. A right reflection is any function $k:X\to X$ with $KrKr=rKrK$; $k$ need not be bijective or involutive. Its binary guitar map is
$$F=J_r(k),\qquad F(a,b)=(d_{k(b)}(a),b).$$
The subscript matters. Whenever $F$ is bijective (in particular whenever $r$ is right non-degenerate, or more generally whenever each column $d_{k(b)}$ is a bijection), define the twisted solution $r'=FrF^{-1}$.

In the terminology of Ferri [1, Section 3], it is the binary map $J^{k;2}$—not the entire sequence of intertwiners $J^{k;n}$ of Lebed and Vendramin [2]—that is a Drinfeld twist; the triple map associated to $J^{k;3}$ plays a different role. A set-theoretic Drinfeld twist consists of bijections $F:X^2\to X^2$ and $\Phi,\Psi:X^3\to X^3$ satisfying $F_{12}\Psi=F_{23}\Phi$, $\Psi r_{12}=r_{12}\Psi$, and $\Phi r_{23}=r_{23}\Phi$. Theorem 3.2 of [1] establishes this twist structure for $J_r(k)$ under the full non-degeneracy hypothesis on $r$. Question 3.7 of [1] (`quest:composing_guitar_maps`, p. 8) asks which compositions and which inverses of guitar maps are again guitar maps for some reflection. The question concerns equality of the binary maps, not equality of chosen ancillary triple data, conjugacy classes, or group reflections of a skew brace.

Assume throughout the arrow formulas below that the base solution is right non-degenerate (so every $d_b$ is invertible and every guitar map $F=J_r(k)$ is bijective; in Section 2, the pure fiber-counting theorem itself requires only the coordinate maps $s_a,d_b$ and the specified family $A$ of bijections). If $A=(A_b)_{b\in X}$ is a family of permutations of $X$, put $F_A(a,b)=(A_b(a),b)$. The following two instances of **one** recognition problem have the correct sources and targets:

* For a reflection $h$ of $r'=FrF^{-1}$, test $F_A$ **at $r$**, with
$$A_b=d_{h(b)}d_{k(h(b))}^{-1}d_{k(b)}.\tag{1}$$
* For the reverse arrow from $r'$ back to $r$, test $F_A$ **at $r'$**, with $A_b=d_{k(b)}^{-1}$.

Indeed, $F^{-1}(a,b)=(d_{k(b)}^{-1}(a),b)$ and the outer factor $F$ in $FrF^{-1}$ preserves the second coordinate, so the twisted right translations are $d'_b=d_b d_{k(b)}^{-1}$; composing $J_{r'}(h)$ with $J_r(k)$ on column $b$ therefore yields $d'_{h(b)}d_{k(b)}=d_{h(b)}d_{k(h(b))}^{-1}d_{k(b)}$.

**Remark on two printed orderings in [1].** Equation (1) matches the statement of Lemma 3.5 in [1], whereas Corollary 3.6 of [1] prints $d_{h(b)}d_{h(k(b))}^{-1}d_{k(b)}$ with $h(k(b))$ in place of $k(h(b))$; Example 1 below shows that this is a genuine mathematical difference rather than a convention change. Separately, while Lemma 2.2(ii) of [1] correctly gives $F^{-1}$ as the binary part of the inverse twist, its printed ancillary triple factors $F_{12}^{-1}\Psi^{-1}F_{12}$ and $F_{23}^{-1}\Phi^{-1}F_{23}$ have inverted conjugation order: composing with Lemma 2.2(i) requires $F_{12}\Psi^{-1}F_{12}^{-1}$ and $F_{23}\Phi^{-1}F_{23}^{-1}$, as already proved at the end of Theorem 2.2 in Ghobadi [3]. Our recognition problem depends only on the binary maps $F$ and $F^{-1}$, never on the printed triple formula of Lemma 2.2(ii).

Independently, if one asks instead whether $F^{-1}$ is realized as a guitar map at the *original* base $r$, one tests the same inverse columns $A_b=d_{k(b)}^{-1}$ at $r$. For two guitar maps both formed at $r$, their ordinary product has columns $d_{h(b)}d_{k(b)}$ and is not the compatible twist product in general. For a compatible word of arbitrary finite length, one multiplies the successive column permutations computed in their successive twisted bases and tests the resulting column family at the initial base.

## 2. A cardinal recognition invariant

Work in ordinary set theory with choice (ZFC). Fix any braided set $(X,r)$ with coordinate maps $r(a,b)=(s_a(b),d_b(a))$ (neither invertibility nor left non-degeneracy of $r$ is required here) and any family $A=(A_b)_{b\in X}$ of bijections of $X$; all objects below are constructed purely from $(X,r,A)$. Define the column fibers $D_b=\{t\in X:d_t=A_b\}$. An empty fiber $D_b=\varnothing$ gives count zero. For any $a,b\in X$ form four *known* indices
$$p=s_a(b),\quad u=d_b(a),\quad w=A_b(a),\quad z=A_u(p).\tag{2}$$

For $t\in D_b$ form its **profile** $P(t)=(s_{s_a(t)})_{a\in X}$, a tuple of unary operations on $X$ (not a tuple of values of a prospective reflection). At $b$ let $\mathcal P_b=\{P(t):t\in D_b\}$ be the set of distinct profiles so obtained. Run the construction below for each profile selection $\pi\in\prod_{b\in X}\mathcal P_b$. Put $E_b=\{t\in D_b:P(t)=\pi_b\}$. Identical profiles are taken only once, so distinct profile selections yield disjoint candidate sets.

Form a directed multigraph with vertex set $X$. For each ordered pair $(a,b)\in X^2$ draw two directed edges with the displayed binary relations between their endpoint values:
$$\begin{array}{rcll}
 b\to z&:& y=A_w s_a(x),& x\in E_b,\ y\in E_z,\\
 u\to w&:& s_p(x)=\pi_b(a)(y),&x\in E_u,\ y\in E_w .
\end{array}\tag{3}$$
Parallel edges, reversed edges, and loops are genuine constraints (a loop requires $x=y$ to satisfy the relation). If the base is left non-degenerate, these relations are restrictions of the global permutations $A_w s_a$ and $\pi_b(a)^{-1}s_p$; in particular each edge is already a partial bijection and requires no edge-color choice.

In the general case without left non-degeneracy, partition each nonempty edge relation $R\subseteq E_i\times E_j$ into disjoint partial matchings. Fix a well-order $<$ on $X$; color each pair $(x,y)\in R$ by the pair of ordinals
$$\big(\operatorname{ot}\{v:(x,v)\in R,\ v<y\},\ \operatorname{ot}\{u:(u,y)\in R,\ u<x\}\big).$$
Two pairs sharing the same $x$ and distinct $y$ receive distinct first coordinates, and two pairs sharing the same $y$ and distinct $x$ receive distinct second coordinates; hence every nonempty color class is the graph of a partial bijection, and the nonempty color classes partition $R$ into a set (by Replacement). If $R$ is already a partial bijection, use a single color class. An empty edge relation contributes zero. Choose one nonempty color class per directed edge; write $M_e$ for its partial bijection, using its partial inverse $M_e^{-1}$ when traversing $e$ in reverse.

On each undirected connected component $C$ of the multigraph choose a root $o\in C$ and a spanning tree. For each $v\in C$ let $T_v$ be the composite of the partial maps $M_e^{\pm 1}$ along the unique finite tree path from $o$ to $v$, with $T_o=\mathrm{id}$. Form the subset $H_C\subseteq E_o$ of elements $t\in E_o$ passing two purely unary tests:

1. For every $v\in C$, $T_v(t)$ is defined and belongs to $E_v$.
2. For every directed edge $e:i\to j$ in $C$, $M_e(T_i(t))$ is defined and equals $T_j(t)$.

With total permutations the second test is the fixed-point test for $T_j^{-1}M_eT_i$; in the partial case the definedness clause is essential. Tree edges automatically pass once their domains have been checked. Define the cardinal
$$N_r(A)=\sum_{\pi}\ \sum_{(M_e)}\ \prod_C |H_C|.\tag{4}$$

**Theorem.** The map $F_A$ is the binary guitar map $J_r(m)$ for some right reflection $m:X\to X$ of $r$ if and only if $N_r(A)\ne0$. More precisely, (4) equals the exact cardinality of the set of all realizing right reflections, on finite and infinite sets alike. In particular, for right non-degenerate $r$, equation (1) at $r$ and the inverse columns $d_{k(b)}^{-1}$ at $r'$ give necessary and sufficient recognition criteria for compatible compositions and inverses.

*Scope remark.* Equation (4) is a general cardinal recognition invariant; it is not claimed to be a polynomial-time complexity bound or a decidability algorithm on infinite sets. When the profile map $P$ is injective on every fiber $D_b$, selecting $\pi$ bijectively encodes candidate column representatives; saying that the sums do not require a precomputed list of reflections means only that the invariant is built directly from $(X,r,A)$, not that it strictly reduces worst-case search complexity.

**Proof.** Any function $m:X\to X$ with $J_r(m)=F_A$ must satisfy $m(b)\in D_b$ for all $b\in X$. Under that constraint, expand both sides of $MrMr(a,b)=rMrM(a,b)$ (with $M=1\times m$) from right to left using $d_{m(v)}=A_v$:
$$
 MrMr(a,b)=\big(s_p(m(u)),\ m(A_u(p))\big),\qquad
 rMrM(a,b)=\big(s_{s_a(m(b))}(m(w)),\ A_w s_a(m(b))\big).
$$
Equating coordinates shows that $m$ induces a unique profile tuple $\pi_b=P(m(b))$ and satisfies precisely both edge relations in (3) for every $(a,b)\in X^2$. Conversely, membership $m(b)\in E_b$ together with (3) for all $(a,b)$ yields both coordinates of the reflection equation and all columns $d_{m(b)}=A_b$.

For any realizing reflection $m$, its profile tuple $\pi$ is uniquely determined, and for each directed edge $e:i\to j$ the pair $(m(i),m(j))$ belongs to a unique color class $M_e$ because the coloring partitions the edge relation disjointly. Once $\pi$ and $(M_e)$ are fixed, on each connected component $C$ the value $t=m(o)\in E_o$ uniquely forces $m(v)=T_v(t)$ along the finite spanning-tree path to every $v\in C$, and $t$ must pass tests 1 and 2. Conversely, any choice of $t_C\in H_C$ independently across all components defines $m(v)=T_v(t_C)\in E_v$ satisfying every directed edge (tree and non-tree, including loops and parallel or reversed edges). Thus the disjoint union counted by (4) is in canonical bijection with the set of all realizing right reflections. Neither finiteness, surjectivity of $m$, nor invertibility of $r$ is used. The bijection also proves independence of the chosen well-order, edge partitions, roots, and spanning trees. For $X=\varnothing$, there is one empty profile, one empty coloring, and an empty product, giving $N_r(A)=1$ for the unique empty reflection. $\square$

A transparent special case is a right rack solution $r(a,b)=(b,d_b(a))$. Here $s_a=\mathrm{id}_X$ for all $a$, so there is a unique profile. On the first edges $b\to A_{d_b(a)}(b)$ the transport is $A_{A_b(a)}$, and on the second edges $d_b(a)\to A_b(a)$ it is the identity. Thus a single uncolored product of root intersection sizes suffices even for an infinite rack. At the opposite extreme, when $t\mapsto d_t$ is injective, every fiber $D_b$ has cardinality at most $1$; a uniquely forced candidate still must pass both edge relations.

**Involutive simplification.** If $r^2=1$ and $r$ is right non-degenerate, Lebed and Vendramin [2, Theorem 3.1(2)] prove that equality of the second coordinates in the reflection equation already implies the full reflection equation. One may therefore drop the profiles and the second family of edges. Moreover, the first edge relation on $D_b$ is automatically a restriction of a global permutation without assuming left non-degeneracy: from $r(a,t)=(s_a(t),w)$ with $d_t=A_b$, applying $r$ again and reading the second coordinate gives $d_w(s_a(t))=t$, so $s_a(t)=d_w^{-1}(t)$ and the first edge is $y=A_w d_w^{-1}(x)$. A single uncolored product of root counts now suffices. This uses, rather than reproves as new, the one-component theorem of [2].

## 3. Independent finite elimination

On a finite set $X$ there is a second integer-valued formula requiring neither profiles, spanning trees, nor left-action bijectivity. Assign to each vertex $b\in X$ a variable $t_b$ ranging over $D_b$. For each $(a,b)\in X^2$ attach a $\{0,1\}$-valued indicator factor on $(z,b)$ enforcing $t_z=A_w s_a(t_b)$ and a $\{0,1\}$-valued indicator factor on $(u,b,w)$ enforcing $s_p(t_u)=s_{s_a(t_b)}(t_w)$, where repeated indices denote the same variable. Also attach the constant-$1$ unary factor on each $D_b$ (accounting for isolated vertices). To eliminate a vertex $i$, multiply all factors whose scope contains $i$, sum the product over $t_i\in D_i$, and replace those factors by the resulting table on the union of their remaining variables. After eliminating all vertices in any order, the product of the remaining scalar constants equals $N_r(A)$: by distributivity each elimination sums out one variable from the global indicator product whose unit-weight assignments are precisely the realizing reflections. Standard variable elimination itself is classical (see e.g. Dechter [5]); here it provides an independent numerical decision criterion directly from $(r,A)$.

## 4. Separating examples

Encode a map on $\{0,\ldots,n-1\}^2$ by listing $nc+d$ in lexicographic input order where the output is $(c,d)$. Unary maps are listed by their output values. Each finite certificate below can be verified directly by brute-force enumeration and by the two formulas in Sections 2 and 3.

1. **Correct order matters.** For $n=3$ take
   $r=[0,3,6,1,8,5,2,7,4]$, $k=[0,1,1]$, $h=[0,0,1]$.
   The three columns of the compatible composite (1) are $(1_X,(1\;2),(1\;2))$ in cycle notation, with four reflection lifts: $[0,1,1],[0,1,2],[0,2,1],[0,2,2]$. Replacing $k(h(b))$ by $h(k(b))$ yields $(1_X,(1\;2),1_X)$ and zero lifts. (This base $r$ is isomorphic to the twisted solution in Example 2 via the relabeling $2\mapsto 0, 0\mapsto 1, 1\mapsto 2$.)
2. **Columns present but no inverse lift.** For $n=3$ take $r=[0,3,7,1,4,6,5,2,8]$ and $k=[2,2,2]$. The twisted base is $r'=[4,1,6,3,0,7,2,5,8]$, and every inverse column is $(0\;1)$. Here the base solution $r$, constant reflection $k$, and twisted solution $r'$ are the $0$-indexed relabeling ($1,2,3\mapsto 0,1,2$) of Lebed and Vendramin [2, Examples 1.4 and 3.4]; the new conclusion is that although every inverse column $(0\;1)$ occurs among the right translations $((0\;1),(0\;1),1_X)$ of $r'$, the reverse arrow $F^{-1}$ admits **no** realizing reflection at $r'$. Indeed, each $D_b=\{0,1\}$, while the first edge of (3) at $a=b=2$ is a loop at vertex $2$ acting by $(0\;1)$, which has no fixed point in $\{0,1\}$.
3. **Compatible composition need not be a guitar.** For $n=4$ set $r=[0,4,8,13,1,5,9,12,2,6,15,11,7,3,14,10]$, $k=[0,1,2,2]$, $h=[3,3,2,2]$. The compatible composite has columns $((0\;1),(0\;1),(2\;3),(2\;3))$ and multiplicity zero; the swapped-order expression misleadingly has two lifts ($[0,1,2,2]$ and $[1,0,2,2]$). The four source translations of $r$ are $1_X,1_X,(2\;3),(0\;1)(2\;3)$, so $(0\;1)$ is absent from the column image. Thus this is an image obstruction, distinct from the lifting obstruction in Example 2.
4. **Infinite family.** For commuting permutations $s,d$ on an arbitrary set $X$, the permutation solution $r(a,b)=(s(b),d(a))$ has just one binary guitar map $F=d\times 1_X$, since every right translation equals $d$ and $\mathrm{id}_X$ is a reflection. Its twist $r'(a,b)=(ds(b),a)$ has right translations $1_X$, so every compatible second guitar map is the identity. Consequently every compatible composition equals $F$ and is a guitar map at $r$, whereas the reverse arrow $F^{-1}=d^{-1}\times 1_X$ is a guitar map at $r'$ if and only if $d=1_X$. Testing $F^{-1}$ at the original base $r$ instead succeeds if and only if $d^2=1_X$. Taking $d$ to be a transposition separates the two tests on any set of cardinality at least $2$.

## Priority scope note

Public bibliographic and open-problem registry checks conducted on 2026-12-29 UTC (arXiv, OpenAlex, Crossref, DataCite, zbMATH Open, Zenodo, theses.fr, HexagonMath, clopen.solutions, Left to Solve, and GitHub issue records) did not locate a published general recognition criterion solving Ferri's Question 3.7. The full PDF of Ferri's 2026-12-09 doctoral thesis (`hdl:2318/2173171`, Chapter 1) was inaccessible (HTTP 403) at the time of inspection, so no claim of absolute priority against unpublished or restricted texts is made.

## References

[1] D. Ferri, *Reflections and Drinfeld twists for set-theoretic Yang–Baxter maps*, [arXiv:2504.21678v2](https://arxiv.org/abs/2504.21678v2), especially Lemma 2.2, Theorem 3.2, Lemma 3.5, Corollary 3.6, and Question 3.7; *Annali di Matematica Pura ed Applicata* 205 (2026), 3213–3243, [doi:10.1007/s10231-026-01703-2](https://doi.org/10.1007/s10231-026-01703-2).

[2] V. Lebed and L. Vendramin, *Reflection equation as a tool for studying solutions to the Yang–Baxter equation*, [arXiv:2008.01752](https://arxiv.org/abs/2008.01752), especially Sections 1 and 3 (Examples 1.4, 3.4 and Theorem 3.1(2)).

[3] A. Ghobadi, *Drinfeld twists on skew braces*, [arXiv:2105.03286](https://arxiv.org/abs/2105.03286), Theorem 2.2.

[4] A. Albano, M. Mazzotta, and P. Stefanelli, *Reflections to set-theoretic solutions of the Yang–Baxter equation*, [arXiv:2405.19105](https://arxiv.org/abs/2405.19105).

[5] R. Dechter, *Bucket elimination: A unifying framework for reasoning*, Artificial Intelligence 113 (1999), 41–85, [doi:10.1016/S0004-3702(99)00059-4](https://doi.org/10.1016/S0004-3702(99)00059-4).

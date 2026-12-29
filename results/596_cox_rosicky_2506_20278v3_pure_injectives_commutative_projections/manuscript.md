# Pure embeddings split for actions of two commuting projections

## Abstract

Let $D$ be the four-element Boolean meet monoid. Every pure embedding of $D$-sets splits, although the class of these embeddings is not cofibrantly generated. Equivalently, $D$ is a left absolutely equationally compact monoid whose pure monomorphisms fail to be cofibrantly generated. This answers Question 5.5 of Cox, Feigert, Kamsma, Mazari-Armida and Rosický affirmatively, already for a one-object category. The splitting uses only the reflection of a binary incidence relation and of nonemptiness. A bound on the number of old neighbours of a new vertex gives an independent proof of failure of cofibrant generation. In contrast, bipartite multigraphs and zero-product four-element monoid acts fail to have enough pure injectives, and for presheaves on posets the converse to those authors' sufficient condition does hold.

## 1. The question and the example

Cox, Feigert, Kamsma, Mazari-Armida and Rosický [1, Question 5.5] ask:

> Is there a presheaf category with enough pure injectives such that the pure monomorphisms are not cofibrantly generated?

(An earlier preprint version [1, `arXiv:2506.20278v1`, Example 5.5] asserted that pure embeddings split for presheaves on the span $L \leftarrow E \to R$, i.e. bipartite multigraphs; that claim was withdrawn in `v2`, `v3`, and the published version [1], where the question is left open. Section 4 explains why that default-edge rule fails and proves that bipartite multigraphs in fact lack enough pure injectives.)

We use the convention of [1]: $\mathrm{Set}^{C}$ means covariant functors from a small category $C$ to sets. In the usual contravariant notation these are presheaves on $C^{\mathrm{op}}$. An embedding is **pure** when it reflects the solvability of finite systems of equations with parameters from its source, including systems without parameters. Equivalently it reflects positive primitive (pp) formulas. A **pure injective** is an object to which every map out of the domain of a pure embedding extends across that embedding. Having **enough** means that every object embeds *purely* into such an object. A class is **cofibrantly generated** if it is obtained from a set of maps and isomorphisms by pushouts, transfinite compositions and retracts of arrows.

Write $D=\{1,p,q,z\}$, with $p^2=p$, $q^2=q$, $pq=qp=z$; thus $z$ is a zero of the monoid. The function induced by $z$ on an act need not be constant. A left $D$-act is a set with two commuting idempotent self-maps $p,q$. The empty act is included. We work in ZFC.

**Theorem 1.** The pure embeddings of $D$-acts are precisely the split embeddings. Every $D$-act is pure injective, but pure embeddings of $D$-acts are not cofibrantly generated.

In classical universal-algebraic terminology [4, 6], the statement that every $D$-act is pure injective says precisely that $D$ is a **left absolutely equationally compact monoid** (equational compactness holds for systems in arbitrarily many variables over every left $D$-act). This sits strictly outside existing classifications: Banaschewski [3] characterized equational compactness for group acts and showed failure for the free two-generated monoid (which lacks the zero-product relations of the comparison monoid $S$ in Section 4); Normak [5] characterized *left absolutely $f$-equationally compact* monoids (systems in finitely many variables, satisfied by both $D$ and the negative example $S$, whereas his Corollary 2 requires absolute $1$-purity, which fails for $\{z,p,q\} \subset D$ via $px=p \land qx=q$); Normak's survey [6, §4, Problem 1(1)] left the full classification of left absolutely equationally compact monoids open and discussed only $1$-self-compactness of the regular act of a semilattice [6, p. 113], not arbitrary acts; and Mahmoudi–Ebrahimi [7, Theorem 2.5, Remark 2.6, Theorem 3.1] treated projection algebras whose idempotents are linearly ordered under the product order (where every monomorphism is pure), whereas $p,q \in D$ are incomparable and not every monomorphism of $D$-acts is pure.

The one-object category $D$ is not locally linearly preordered: neither arrow $p$ nor $q$ factors through the other, since $Dp=\{p,z\}$ and $Dq=\{q,z\}$. Thus the failure of cofibrant generation follows immediately from [1, Theorem 5.1]. We also prove it independently in Section 3.

## 2. Exactly which extensions split?

For an act $T$, put
$$
E_T(u,v)\quad\Longleftrightarrow\quad (\exists x\in T)\;(px=u\ \land\ qx=v).
$$
The base point of $x$ is $b=zx$. Both projections preserve this base point; $b$ is fixed by both. The left vertex $u=px$ has endpoint pair $(u,b)$; the right vertex $v=qx$ has endpoint pair $(b,v)$. Thus both mixed incidences with the base vertex have canonical witnesses.

**Proposition 2.** For a subact $A\subseteq T$, the following are equivalent:

1. The inclusion is pure.
2. If $T$ is nonempty, $A$ is nonempty; and $E_T\cap(A\times A)=E_A$.
3. There is an equivariant retraction $T\to A$.

*Proof.* The formulas $\exists x\;(x=x)$ and $E(u,v)$ give $1\Rightarrow 2$. Suppose 2 holds. If $A$ is empty then $T$ is empty. Otherwise choose a fixed point $a_*=za$ with $a\in A$. For each pair in $E_A$, choose a witness in $A$. Define $r(x)=x$ on $A$. For $x\notin A$, write $b=zx,u=px,v=qx$, and use the following table.

| Condition | Value of $r(x)$ |
|---|---|
| $b\notin A$ | $a_*$ |
| $b\in A$; both endpoints old | the chosen witness for $(u,v)$ |
| $b\in A$; only $u$ old | $u$ |
| $b\in A$; only $v$ old | $v$ |
| $b\in A$; neither endpoint old | $b$ |

If the base is new, its entire fibre misses $A$, and the whole fibre goes to $a_*$. In an old-base fibre, an old vertex is fixed. For a new left vertex $u$, its pair is $(u,b)$, so the fourth row gives $r(u)=b$; for a new right vertex $v$, its pair is $(b,v)$, so the third row gives $r(v)=b$. The base itself is fixed. The pair of $r(x)$ is therefore $(r(u),r(v))$ in every row: for an old pair this is how the witness was chosen; for a mixed pair it follows from the canonical incidences above; for two new endpoints it is $(b,b)$. Thus $r$ commutes with $p,q$ and is an equivariant retraction. This proves 3. Finally, composing a solution in $T$ with a retraction gives one in $A$, proving $3\Rightarrow1$. ∎

To extend $h:A\to I$ along a pure embedding, identify the embedding with a subact inclusion and take $hr$. This works for every $I$, not just when $A=I$. The identity of each $I$ then witnesses the existence of enough pure injectives. Not every inclusion is pure: $\{z,p,q\}\subset D$ in the regular act lacks the old pair $(p,q)$, which the unit realizes in $D$.

## 3. A direct size obstruction to generation

Fix an infinite cardinal $\kappa$. Consider the class of split inclusions $A\subseteq T$ such that each $u\in pT\setminus A$ has at most $\kappa$ old neighbours, i.e. at most $\kappa$ distinct $v\in A$ with $E_T(u,v)$. Include arrows isomorphic to these inclusions.

**Lemma 3.** This class contains the isomorphisms and is closed under pushout, transfinite composition and retracts.

*Proof.* Pushouts of split inclusions are split. Push out $A\subseteq T$ along an arbitrary map $A\to A'$. The underlying pushout is $A'\sqcup(T\setminus A)$, since colimits of acts are computed in sets. A new left vertex is the image of a unique $u\in pT\setminus A$: it is fixed by $p$, and no distinct elements of $T\setminus A$ are identified. Any witness for an old neighbour of this vertex comes from $T$, not from $A'$; its right endpoint in $T$ must belong to $A$. Thus all old neighbours are images of old neighbours of $u$.

In a smooth chain of split inclusions, each stage is a retract of the union. Starting at that stage, at each successor compose the previous map with a chosen retraction, and at each limit take the union of the compatible maps. A new vertex first occurs at a successor stage. Every neighbour in the initial stage is already a neighbour there at that successor stage: apply a retraction from the final union to the successor stage to a witnessing edge. The bound for that single step bounds all neighbours from the initial stage. The composite also splits.

For an arrow retract $i:A\to T$ of $j:B\to V$, the arrow section sends vertices outside $i(A)$ outside $j(B)$, since the arrow retraction would otherwise put them in $i(A)$. Old neighbours inject into old neighbours of the image vertex, by naturality and injectivity of the section on domains. Retracts of split monomorphisms split: compose the arrow section on codomains, a left inverse of $j$, and the arrow retraction on domains. ∎

Given a putative generating set, choose $\kappa$ at least as large as every codomain in it. All its members would be pure, hence split by Proposition 2, and satisfy the bound of Lemma 3. To contradict it, take $A=\{b\}\cup\{v_i:i\in I\}$ with $|I|>\kappa$. Specify the projection pairs of $b,v_i$ as $(b,b),(b,v_i)$. Adjoin a vertex $u$ with pair $(u,b)$ and elements $x_i$ with pairs $(u,v_i)$. The maps are idempotent and both composites are constant $b$. The extension splits by fixing $A$ and taking $u\mapsto b,\ x_i\mapsto v_i$. It has too many old neighbours at $u$. This proves Theorem 1 without invoking the classification theorem.

## 4. Comparison with graphs

For the category freely generated by $L\leftarrow E\to R$, diagrams are bipartite multigraphs; for the parallel pair $E\rightrightarrows V$, they are directed multigraphs. In either case the **support graph** has an adjacency wherever the corresponding edge fibre is nonempty. A pinned graph is a graph with specified images for some vertices. Homomorphisms need not be injective; bipartite maps must respect the two parts.

**Lemma 4 (pinned graph test).** An inclusion of multigraphs $A\subseteq B$ is pure exactly when every finite pinned graph mapping to the support of $B$ with pins in $A$ maps to the support of $A$ with those same pins. A multigraph $T$ is pure injective exactly when every pinned graph with pins in $T$ maps to its support whenever every finite subgraph does, respecting its inherited pins.

*Proof.* Quotient a system of incidence equations by the required vertex and edge equalities on their respective sorts. Unequal constants forced equal make the system inconsistent, a condition unchanged under embedding. An edge variable pinned to an old edge pins both endpoints; other edge variables require only adjacency, since a representative in each nonempty fibre can be chosen independently. Introduce endpoint variables even for an unconstrained edge and keep isolated vertex variables. This gives precisely the graph problem. Conversely, each required adjacency is an existential edge with specified endpoints. This proves the finite test, including reflection of nonemptiness of each sort.

For the arbitrary-size test, we recall the classical equivalence between pure injectivity and equational compactness (cf. Banaschewski–Nelson [4]): equational compactness means that every finitely solvable system over $T$ has a solution in $T$. Such a $T$ is pure injective: write down the operation diagram of an extension $A\subseteq B$, pinning old elements to their prescribed images under $A\to T$. If the inclusion is pure, every finite part is solvable in $A$ before mapping to $T$. A simultaneous solution gives the extension. Conversely, a finitely solvable system over $T$ has a solution in an ultrapower of $T$: index by finite fragments and extend the filter of upper cones to an ultrafilter. Choose local solutions and fill unused coordinates arbitrarily in the sorts used by variables (include trivial self-equalities for those variables when testing finite solvability). Each equation holds on an ultrafilter-large set. The diagonal embedding is pure, since representatives of witnesses for a finite system in the ultrapower solve it in a coordinate where all equations hold. A pure-injective $T$ retracts this embedding, giving a solution in $T$. Empty sorts stay empty. The argument also proves that objects finite in each sort are pure injective: their diagonal maps to ultrapowers are isomorphisms. ∎

The failure of enough pure injectives for directed multigraphs is Borceux and Rosický's Example 2.7(1) [2]. The loopless complete digraph on countably many vertices embeds purely in such a digraph of every larger size, by renaming finitely many indices while fixing the parameters. A map from the larger graph to a smaller target identifies two vertices and forces a loop. No pure extension of the countable graph can have one.

For bipartite multigraphs (the span $L\leftarrow E\to R$), the withdrawn default-edge rule of [1, `arXiv:2506.20278v1`, Example 5.5] already fails on a finite split (hence pure) extension: starting with two disjoint edges and adjoining a parallel copy of one of them, mapping the new edge to the other old edge fails to preserve endpoints. That finite example only rules out a particular retraction formula, not the existence of retractions in general. There is no literal loop in a two-sorted bipartite graph, so to show that no pure embedding into a pure injective exists at all, we construct a parameter-definable obstruction.

**Proposition 5.** Bipartite multigraphs do not have enough pure injectives.

*Proof.* For an infinite set $I$, form a simple bipartite graph $H_I$. On the left take data vertices $U_i,V_i$, on the right $M_i,N_i$, for $i\in I$. The data edges are precisely
$$
U_iM_i,\qquad V_iM_i,\qquad V_iN_i,\qquad U_jN_i\quad(j\ne i\ \text{in the last family}).
$$
For each of the four letters $P$, add two distinct marker vertices on the opposite side, each joined to all $P_i$ and to nothing else. Being a common neighbour of the two $P$-markers defines precisely the $P$-vertices in $H_I$. Write this pp formula as $P(t)$. Let $F(a,b)$ require $U(a),U(b)$ and a walk $a,m,v,n,b$ with $M(m),V(v),N(n)$. This is pp over the eight fixed markers: existentially quantify $m,v,n$ and an edge for each adjacency. On $U_i,U_j$ it says exactly $i\ne j$: the first three links force $m=M_i,v=V_i,n=N_i$, and the last one requires $j\ne i$. Hence $\exists a\,F(a,a)$ is false in $H_I$.

Fix $I$ countably infinite. For every $J\supseteq I$, the inclusion $H_I\to H_J$ is pure: a finite assignment in $H_J$ uses finitely many indices (include endpoints of edge values); inject them into $I$ fixing the old indices of all parameters. Keeping markers fixed gives an assignment preserving all the required equalities and incidences. If $H_I$ embedded purely in a pure injective $T$, choose $|J|>|T(L)|+|I|$ and extend the embedding to a map $H_J\to T$. Two $U$-vertices would have the same image. The preservation of pp formulas would give $\exists a\,F(a,a)$ in $T$ over the images of the old markers, contrary to purity. ∎

**Corollary 6.** For a small poset $P$, $\mathrm{Set}^{P}$ has enough pure injectives exactly when every principal upper set is a chain.

*Proof.* Sufficiency is [1, Corollary 1.3]. Otherwise choose $x\le y,z$ with $y,z$ incomparable. Extend $H_I$ to a $P$-diagram. At $t\not\ge x$ take the empty set. At $t\ge x$, use respectively the edge set, the left part, the right part or a singleton, according as neither of $y,z$ is below $t$, only $y$ is, only $z$ is, or both are. Within a case the maps are identities; changes of case use the endpoint maps or the unique map to the singleton (and the unique maps out of empty sets). This defines a functor since the only competing nontrivial composites from nonempty sets end at a singleton. Its values at $x,y,z$ recover the original span. Finite index renaming preserves all operations, so the inclusions for $I\subseteq J$, $I$ infinite, remain pure. The same pp formula on the original three sorts gives the contradiction of Proposition 5. ∎

For comparison, let $S=\{1,p,q,z\}$ have every product of two nonidentity elements equal to $z$. The negative example transfers to $S$-acts. Take the disjoint union of the vertices and edges of $H_I$ with a new point $b$. On an edge put $p=\text{left endpoint},q=\text{right endpoint}$; on every vertex and on $b$ both functions have value $b$. Then $p^2=q^2=pq=qp$ is constant $b$. The support relation $E$ adds only $(b,b)$ to the oriented bipartite incidence relation. The two-marker colour tests therefore still select exactly the data of the specified letter (with the appropriate orientation), and the finite-renaming and cardinal arguments remain valid. Both $S$ and $D$ have incomparable principal ideals (and both are left absolutely $f$-equationally compact in the sense of [5]), but only the idempotent projections of $D$ supply the mixed incidences used in Proposition 2.

## References

1. S. Cox, J. Feigert, M. Kamsma, M. Mazari-Armida and J. Rosický, [Cofibrant generation of pure monomorphisms in presheaf categories](https://doi.org/10.1016/j.aim.2026.111010), *Advances in Mathematics* **497** (2026), 111010. [arXiv:2506.20278v3](https://arxiv.org/pdf/2506.20278v3) (withdrawn span example in [v1](https://arxiv.org/pdf/2506.20278v1), Example 5.5).
2. F. Borceux and J. Rosický, [Purity in algebra](https://www.math.muni.cz/~rosicky/papers/PURITY.pdf), *Algebra Universalis* **56** (2007), 17–35, Example 2.7(1).
3. B. Banaschewski, [Equational compactness of G-sets](https://doi.org/10.4153/CMB-1974-003-2), *Canadian Mathematical Bulletin* **17** (1974), 11–18.
4. B. Banaschewski and E. M. Nelson, *Equational compactness in equational classes of algebras*, *Algebra Universalis* **2** (1972), 152–165.
5. P. Normak, [Absolutely $f$-equationally compact monoids](https://doi.org/10.1007/s00233-005-0534-9), *Semigroup Forum* **72** (2006), 481–487.
6. P. Normak, [Absolutely equationally compact monoids](https://kodu.ut.ee/~vlaan/psacg/Normak.pdf), in *Proceedings of the Conference on Semigroups, Acts and Categories with Applications to Graphs*, Tartu (2008), 108–114.
7. M. Mahmoudi and M. M. Ebrahimi, [Purity and equational compactness of projection algebras](https://doi.org/10.1023/A:1011254510186), *Applied Categorical Structures* **9** (2001), 381–394.

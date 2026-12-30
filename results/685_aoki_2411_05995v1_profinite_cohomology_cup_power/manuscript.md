# The least size of a locally profinite space with a nonzero cup power

**Abstract.** For every positive integer $d$, the least weight and the least cardinality of a locally profinite space admitting a nonzero $d$-fold product of degree-one mod-two sheaf cohomology classes are both $\aleph_d$. One can use the same class in every factor. We take the free simultaneous sign quotient of a punctured product of one-point compactifications. A finite parity functional detects the cup power after the exceptional sets of all hypothetical coboundary terms have been avoided simultaneously. The general lower bound is classical: it is a consequence of Wiegand's dimension bound and also follows from the surjective form of Goblot's theorem. Everything is in ZFC.

## The question

Locally profinite means locally compact Hausdorff with a basis of compact open sets; cohomology is ordinary sheaf cohomology of the indicated constant sheaf. Aoki's Theorem A [A] realizes a nonzero degree-$d$ class at cardinality $\aleph_d$; the theorem does not say it is decomposable. Theorem C of [A] realizes a $d$-fold degree-one product at cardinality $\aleph_{2d-1}$. Its examples have the same weight as cardinality. Aoki asks in Question 2.14 whether this last bound is optimal. Schachner [S, Corollary 2.5 and Section 6] supplies the complementary vanishing criterion for top cohomology of individual punctured products and distinguishes this from the cup-product question.

**Theorem.** For $d\ge1$ there is a locally profinite space $Y$, with $|Y|=w(Y)=\aleph_d$, and a double-cover class $u\in H^1(Y;\mathbf F_2)$ such that $u^d\ne0$. Conversely, a locally profinite $V$ of weight or cardinality less than $\aleph_d$ has $H^d(V;A)=0$ for every discrete abelian group $A$. Thus the bound in Theorem C is optimal only for one factor.

## Signed coordinates

The unquotiented punctured product already occurs in Wiegand [W, proof of Theorem 4.1, pp. 292–293] and Aoki [A, Definition 2.1]. We use an equivariant variant of Aoki’s finite-exception thinning [A, Lemma 2.10]. The quotient, transition functions, and parity test are the additional steps needed for cup powers.

Set $D_i=\aleph_i\times\{0,1\}$ with the discrete topology, for $0\le i\le d$. Write $D_i^+$ for its one-point compactification and $s_i$ for the second coordinate on $D_i$. On $P=\prod_{i=0}^d D_i^+$ let $\tau$ simultaneously interchange the two signs in each factor, fixing each point at infinity in its respective factor. The only fixed point in $P$ is the all-infinity corner. Delete the corner to obtain $E$, and put $Y=E/\langle\tau\rangle$.

The compact quotient $P/\langle\tau\rangle$ is Hausdorff: two disjoint finite orbits have disjoint invariant neighborhoods. Invariant clopen sets form a neighborhood basis of every orbit: inside any invariant open neighborhood take a clopen neighborhood of one point and add its translate. Consequently this quotient is profinite, and $Y$ is its complement of one point. The orbit map on $E$ is a double cover: around a point with coordinate $i$ finite one selects the unique representative with $s_i=0$. The quotient is open, so images of a basis give $w(Y)\le\aleph_d$. There are $\aleph_d$ free orbits of tuples with every coordinate finite, each isolated in the quotient. Thus $w(Y)\ge\aleph_d$ and $|Y|\ge\aleph_d$; the opposite cardinality bound follows from the finite product formula.

Let $V_i$ be the open of orbits with coordinate $i$ finite. Each nonempty intersection $V_I=\bigcap_{i\in I}V_i$ (with $I$ nonempty) is a disjoint union of profinite spaces: choosing $i_0\in I$ and sign zero there identifies it with the product of the indicated discrete coordinates for $i\in I$ (one sign fixed), times the compact product of the remaining factors. A profinite space has exact global sections for abelian sheaves: to lift a section of a quotient sheaf, choose local lifts and refine a finite open subcover by a finite disjoint clopen partition. The same holds on a disjoint union by taking products. By the Leray acyclic-cover criterion [T, Lemma 20.11.6, Tag 01ET], the finite cover $(V_i)$ computes sheaf cohomology via its full-index Čech complex. Restricting full-index Čech cochains to strictly increasing index tuples gives a quasi-isomorphism to the ordered Čech complex [T, Lemma 20.23.6, Tag 01FM] that is compatible with the Alexander–Whitney cup product (without assuming alternating cochains are closed under the full-index product). Under this comparison, the Alexander–Whitney formula [T, Section 20.25, Tag 01FP, (20.25.3.2), Tag 07MB] induces the ordinary derived-global-sections sheaf cup product [T, Lemma 20.31.4, Tag 0FKV].

On $V_i\cap V_j$ the transition function between our two sign-zero sections is $c_{ij}=s_i+s_j$ in $\mathbf F_2$. This is a well-defined function of the orbit, although neither sign alone is. The identities $c_{ij}+c_{jh}=c_{ih}$ give the cocycle of the double cover. Its $d$-fold product is represented on the full intersection by the invariant function
$$
a(x)=\prod_{i=0}^{d-1}(s_i(x)+s_{i+1}(x)).
$$
It is the indicator of alternating sign words.

## Thinning a putative boundary

Suppose $a$ is a coboundary. In top degree the Čech differential has precisely $d+1$ face terms. Pulling their sections back from the quotient, we get $a=\sum_{i=0}^d b_i$ on $\prod_iD_i$, where each $b_i$ is invariant under simultaneous sign change and extends continuously over the face with the $i$-th coordinate allowed to be infinity and all others finite. For a fixed tuple of the other coordinates the $i$-th slice is therefore constant outside a finite subset of $D_i$. These subsets need not be uniform in the other coordinates.

We choose one two-point orbit $O_i\subset D_i$ at a time, in order $i=d,d-1,\ldots,0$. When choosing $O_i$, let coordinates above $i$ range over their already chosen pairs, and coordinates below $i$ over their entire discrete sets. For every such assignment remove the finite exceptional set of the $i$-th slice of $b_i$ and its translate. For $i>0$ there are at most $\aleph_{i-1}$ assignments, hence at most $\aleph_{i-1}$ points removed. For $i=0$ there are only finitely many assignments, so only finitely many points removed. The complement in $D_i$ contains a full orbit. On the resulting cube $\prod_i O_i$, each $b_i$ is independent of sign $i$. Choices made later only restrict the domains on which earlier independence was secured.

Identify this cube with $\{0,1\}^{d+1}$, with deck transformation simultaneous complementation. For any invariant function on it define $L$ to be the sum of its values over the *orbits*, once per orbit, in $\mathbf F_2$. Flipping bit $i$ induces a fixed-point-free involution on the orbit set: flipping one bit is neither the identity nor simultaneous complementation when $d+1\ge2$. Thus each $b_i$, being independent of that bit, has $L(b_i)=0$. But the two alternating words constitute exactly one orbit, so $L(a)=1$. This contradiction proves $u^d\ne0$. The finite sign cube is used on the hypothesized boundary, not as a finite topological subspace with positive sheaf cohomology. Without the quotient the two alternating words would cancel.

If distinct, even linearly independent, classes are desired, take the disjoint union of $Y$ and $d$ copies of the example in degree one. Let the $j$-th class restrict to $u$ on $Y$, to the nonzero class on the $j$-th copy, and to zero on the other copies. The restrictions show independence, and the product on $Y$ is still $u^d$. Neither size increases.

## The lower bound

Wiegand [W, Theorem 2.3, p. 291] proved that a locally profinite space covered by at most $\aleph_m$ compact sets has sheaf cohomological dimension at most $m$, for arbitrary abelian sheaves. A space of cardinality at most $\aleph_m$ is covered by that many singletons; a space of weight at most $\aleph_m$ is covered by that many compact opens, as explained below. This already gives the lower bound. Here is its derived-limit interpretation.

For any locally profinite $V$, let $I$ be the directed poset of its compact open subsets. For a discrete abelian group $A$, put $G_K=C(K,A)$; restriction to a smaller compact open set is split surjective by extension by zero. We justify the comparison
$$
H^j(V;A)=\varprojlim\nolimits_I^j G_K .
$$
For $K\in I$, let $P_K$ be the extension by zero to $V$ of the constant integral sheaf on $K$. Its Hom into a sheaf $F$ is $\Gamma(K,F)$, an exact functor as above, so $P_K$ is projective. Resolve the constant integral sheaf on $V$ by the augmented ordered chain complex whose term in degree $p$ is the sum of $P_{K_0}$ over strict chains $K_0\subsetneq\cdots\subsetneq K_p$. Faces omit one term; omission of the first uses $P_{K_0}\to P_{K_1}$. At $v\in V$ this is the augmented simplicial chain complex of the directed poset of compact opens containing $v$, which is acyclic: the finite support of any cycle can be coned to an upper bound in the nerve. Applying Hom into the constant sheaf $A$ gives the normalized Roos complex of $G$, whose degree-$p$ term is $\prod_{K_0\subsetneq\cdots\subsetneq K_p} G_{K_0}$ and whose first face map is the restriction $G_{K_1}\to G_{K_0}$ while the remaining faces drop an index without changing $K_0$. This computes the derived inverse limits, for example by the same chain resolution of the constant integral diagram by sums of representable free abelian diagrams in the inverse diagram category.

For an infinite cardinal $\lambda$, if $w(V)\le\lambda$, then $V$ has at most $\lambda$ compact opens: a compact open is a finite union of elements of a fixed basis. Alternatively, if $|V|\le\lambda$, choose a compact open neighborhood for each point. Finite unions from this cover form a cofinal subfamily of $I$, since each compact open has a finite subcover. Thus either hypothesis gives $\operatorname{cof}(I)\le\lambda$. The surjective form of Goblot's theorem [V, Theorem 2.4 in the preprint; C, Theorem 2.5] gives $\varprojlim^jG=0$ for all $j\ge r+1$ whenever $\operatorname{cof}(I)=\aleph_r$ ($r\ge 0$); hence if $\operatorname{cof}(I)\le\aleph_m$ is infinite, writing $\operatorname{cof}(I)=\aleph_r$ with $r\le m$ yields $\varprojlim^jG=0$ for all $j\ge m+1$, while a finite cofinal family in a directed poset admits an upper bound (hence a largest element in $I$) and exact inverse limit. Taking $\lambda=\aleph_{d-1}$ (so $m=d-1$ and $j=d$) proves the assertion, including $d=1$. This uses surjectivity, not the weaker arbitrary-system vanishing range $j\ge m+2$.

In particular, the product of finitely many copies of a space of weight $\aleph_1$ cannot yield a nonzero degree-two class, regardless of nonzero first cohomology on its factors. No Künneth injectivity for noncompact spaces is invoked.

## References

[A] Ko Aoki, *On cohomology of locally profinite sets*, Proceedings of the London Mathematical Society (3) **132** (2026), no. 5, e70159. [DOI](https://doi.org/10.1112/plms.70159); [preprint](https://arxiv.org/abs/2411.05995v1).

[C] Matteo Casarosa, *Nonvanishing derived limits without scales*, Archive for Mathematical Logic **65** (2026), no. 2, 177–191; first published online in 2025. [DOI](https://doi.org/10.1007/s00153-025-00996-z); [preprint](https://arxiv.org/abs/2404.08983).

[S] Mark Schachner, *Computational techniques for sheaf cohomology of locally profinite sets*, preprint, version 3 (2026), [arXiv:2602.02976v3](https://arxiv.org/abs/2602.02976v3), [arXiv DOI](https://doi.org/10.48550/arXiv.2602.02976).

[T] The Stacks Project Authors, *Cohomology of Sheaves*, [Tag 01ET](https://stacks.math.columbia.edu/tag/01ET) (Lemma 20.11.6), [Tag 01FM](https://stacks.math.columbia.edu/tag/01FM) (Lemma 20.23.6), [Tag 01FP](https://stacks.math.columbia.edu/tag/01FP) (Section 20.25, including [Tag 07MB](https://stacks.math.columbia.edu/tag/07MB)), and [Tag 0FKV](https://stacks.math.columbia.edu/tag/0FKV) (Lemma 20.31.4).

[W] Roger Wiegand, *Some topological invariants of Stone spaces*, Michigan Mathematical Journal **16** (1969), no. 4, 289–296. [DOI](https://doi.org/10.1307/mmj/1029000311).

[V] Boban Veličković and Alessandro Vignati, *Non-vanishing higher derived limits*, Communications in Contemporary Mathematics **26** (2024), no. 7, 2350031; first published online in 2023. [DOI](https://doi.org/10.1142/S0219199723500311); [preprint](https://arxiv.org/abs/2107.03787v1).

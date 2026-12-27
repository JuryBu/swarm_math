# Bi-orders and rigid stabilizers on rooted trees

## Abstract

A branch group has generalized torsion, as does each of its finite-index subgroups. By contrast, we construct a countable bi-orderable weakly branch group acting on the binary tree. Its layers are abelian groups of shears; ordered centers, not the finite vertices that contain them, index the shear coefficients. This separates the two alternatives in Question 7 of Fariña-Asategui, Merladet Urigüen and Ng under their stated definitions. The positive example is not finitely generated. We also give a three-conjugate identity in the specific ternary automaton group of those authors and a uniform family of identities in their growing GGS subgroups.

## 1. The distinction

All trees here are rooted and locally finite, with at least two successors at every vertex. Write $R_v$ for the group elements fixing everything outside the subtree at $v$. On a level $L$ put $R_L=\prod_{v\in L}R_v$; this is an internal direct product, not the full level stabilizer. Following [1, §2.2], a faithful, level-transitive action is weakly branch if the rigid groups are nontrivial on every level, and branch if $R_L$ has finite index on every level. By level transitivity all rigid vertex stabilizers on a given level are conjugate. A bi-order is a strict total order invariant under multiplication on either side.

**Theorem A.** No branch group is virtually bi-orderable. Indeed, every finite-index subgroup contains a nonidentity element a finite product of whose conjugates is the identity.

**Theorem B.** There is a countable, non-finitely-generated bi-orderable weakly branch subgroup of the automorphism group of the rooted binary tree.

The definitions and Question 7 of [1] have no finite-generation hypothesis. We explicitly separate what is proved for the witness $W$ of Theorem B (countable, non-finitely-generated, bi-orderable, faithful, level-transitive, weakly branch on the binary tree) from properties not analyzed or not established here: Theorem B does not decide the finitely generated variant, nor does it establish self-similarity, finite-automaton presentation (distinct from self-similarity), RFRS-plus-finite-generation, or weak regular branching. Theorems A and B distinguish genuine branching from weak branching even without restrictions on generators. Neither theorem presupposes any answer to a branch-membership test for a particular automaton group.

## 2. A periodic conjugation obstruction

Use right actions, $x^g=g^{-1}xg$ and $[x,g]=x^{-1}x^g$. Recall the general algebraic power-commutator obstruction to bi-orderability due to Naylor and Rolfsen [2, Lemma 3.2 and Prop. 3.3]: if $x^{g^q}=x$ while $x^g\ne x$ for some positive integer $q$, then $y=[x,g]\ne1$ satisfies
$$
\prod_{j=0}^{q-1}y^{g^j}
=\prod_{j=0}^{q-1}(x^{g^j})^{-1}x^{g^{j+1}}
=x^{-1}x^{g^q}=1.
$$
The indicated order of the factors matters; the cancellations do not require commutativity. In a bi-order all these conjugates would have the same strict sign, which is impossible. Distinct disjoint supports give a convenient test for $x^g\ne x$.

Suppose $g$ moves a vertex $v\in L$, $R_v\ne1$, and $g^q\in R_L$. Factor $g^q=\prod_{w\in L} s_w$, where each $s_w\in R_w$ denotes the **embedded rigid component** supported below $w$ (not an abstract subtree section). If $s_v\ne1$, take $x=s_v$; otherwise take any $1\ne x\in R_v$. In both cases every other factor centralizes $x$ and the factor at $v$ is either $x$ or $1$, so $x^{g^q}=x$, while $x^g$ is supported below the distinct vertex $v^g$, giving $x^g\ne x$. This proves the obstruction from just one level and one power. If $R_L$ has finite index such a power always exists, for example by the permutation action on its finite coset space. In contrast, a power fixing $L$ need not have its individual rigid factors in the group.

*Proof of Theorem A.* The group $G$ is infinite by transitivity on levels of unbounded size, so each finite-index level product $R_L$ is infinite. Because level transitivity conjugates all finitely many factors $R_w$ ($w\in L$) onto one another, if any $R_v$ were finite then all of them and hence $R_L$ would be finite, a contradiction; thus every $R_v$ is infinite. For any finite-index subgroup $H\le G$, each intersection $S_v=H\cap R_v$ has finite index $[R_v:S_v]\le[G:H]$ in $R_v$ and is therefore infinite (in particular nontrivial). Define the internal product of intersected factors $S_L=\prod_{w\in L} S_w\le H$ (not merely $H\cap R_L$, whose factors need not individually lie in $H$). Then $[H:S_L]\le[G:S_L]=[G:R_L]\prod_{w\in L}[R_w:S_w]<\infty$. Choose $1\ne g\in H$ and a vertex $v$ moved by $g$ (by faithfulness), and take $q\ge1$ with $g^q\in S_L$. Applying the intrinsic rigid-factorization step above inside $H$ with $S_v$ and $S_L$ produces a commuting-power pair $(x,g)$ in $H$ and hence generalized torsion via [2, Prop. 3.3]. No transitivity of $H$ is required. ∎

Another sufficient condition, independent of finite index, is a moved vertex $v$ where a return power $g^q$ fixes the entire subtree pointwise and $R_v\ne1$. This recovers the two-cycle, trivial-sections criterion of [1, Thms. 6 and 13]. The return section may also be nontrivial if it centralizes a nontrivial available rigid element. Merely having conjugate elements on disjoint subtrees is insufficient: one must control the return (compare the related use of powers in rigid level stabilizers for Engel elements in [3, §4]).

## 3. A weakly branch action without generalized torsion

### Binary digits and radial functions

Let $X=\prod_{i\ge1}\mathbb Z_2$, with $\mathbb Z_2$ the additive group of 2-adic integers. Write $(i,k)$ for bit $k\ge0$ of coordinate $i\ge1$ (least significant first). Enumerate these pairs in increasing order of $(i+k,i)$. This makes $X$ the boundary of a binary rooted tree: a level-$L$ vertex prescribes the first $L$ bits. For $r\ge1$ equip $X_r=\mathbb Z_2^r$ with the stream obtained by deleting coordinates $>r$ from this enumeration. Restricting a prefix always gives a prefix of the restricted stream. A coordinate earlier than $j$ has at least as many bits read as coordinate $j$ in any such prefix involving $j$: its bit of the same significance occurs sooner.

For $j\ge2$ and $a\in\mathbb Z^{j-1}\subset X_{j-1}$, let $l(z,a)$ be the common-prefix length in the restricted stream of $X_{j-1}$, infinite at equality. Define the integer-valued function
$$
 F_{j,a}(z)=
 \begin{cases}
 2^{l(z,a)} & j\le l(z,a)<\infty,\\
 0 & \text{otherwise}.
 \end{cases}
$$
If $z,z'$ agree in their first $N$ bits, the function values are congruent modulo $2^N$: either they diverge from $a$ at the same earlier bit, or both values are multiples of $2^N$. The same argument works at the center, where the function is zero. Its support in the sense “nonzero locus” lies inside the $j$-bit cylinder at $a$. It is locally constant away from $a$ but not at $a$.

### Actions and normal forms

Start with $W_1=\mathbb Z$ translating coordinate one. For $j\ge2$ let $M_j$ be the additive group of finite integral combinations of the constant function $1$ and the functions $F_{j,a}$. Its elements act on $X_j$ by
$$
 (z,t)\longmapsto (z,t+f(z)),\qquad z\in X_{j-1},\quad t\in\mathbb Z_2.
$$
Let $W_j$ be generated by these shears and $W_{j-1}$ acting on the first coordinates and fixing the last one. All are prefix isometries. To see this inductively for a shear, take a prefix in $X_j$ with $N$ bits of the first $j-1$ coordinates and $d$ bits of coordinate $j$. Then $N\ge d$, by the bit order. Agreement in the prefix gives equal $f$ modulo $2^d$; adding it preserves agreement of the last coordinate modulo $2^d$. The inverse shear satisfies the same condition. For an old element apply the induction hypothesis to the restricted prefix. Thus each transformation and its inverse preserves every prefix equivalence; in particular common-prefix lengths are unchanged. Extending by the identity on extra coordinates gives the same conclusion on $X$.

Each transformation preserves the integral center set $\mathbb Z^j$ in both directions. On that set it also preserves the ordinary lexicographic order: at the first coordinate where two input vectors differ, the applied translation is identical since it depends only on earlier, equal coordinates. This order is not a proposed order on the finite levels or on the compact topology. An old transformation $h$ consequently conjugates the shear at $a$ to the shear at $a^h$, since it preserves common-prefix lengths exactly. It fixes the constant shear under conjugation.

The displayed generators of $M_j$ are a free abelian basis. Indeed, in a putative zero combination, fix one center $a$ in the finite support. Near $a$ all other functions are constant. Compare the relation at $a$ and at a point whose first divergence from $a$ is arbitrarily late: the singled-out function changes from zero to a nonzero power of two. A nonzero integer times that power is nonzero in $\mathbb Z_2$. Thus its coefficient vanishes. Repeating and evaluating the remaining constant proves independence. Since a nonzero shear gives a nonidentity action and old transformations act faithfully on $X_{j-1}$, this proves $W_j=M_j\rtimes W_{j-1}$ as an actual group of transformations, with no hidden kernel.

### The cone

Index the constant by a symbol smaller than every center; order the centers by their usual lexicographic order on $\mathbb Z^{j-1}$. Declare a nonzero $f\in M_j$ positive if its coefficient at the largest index in its finite support is positive. Either $f$ or $-f$, but not both, is positive. For two positive functions the higher leading index survives, or their positive coefficients add at a common leading index. Hence their sum is positive. All $W_{j-1}$ permutations of the basis preserve this sign.

Order $W_1$ as usual. Inductively set $P_j$ equal to the elements projecting to $P_{j-1}$, together with the positive elements in the kernel $M_j$. Every nonidentity element is in exactly one of $P_j,P_j^{-1}$ by testing its projection and, if trivial, its kernel sign. Products of positives are positive: when both projections are trivial this is the kernel check just made; otherwise the projection is positive. Conjugation preserves $P_j$ by induction on the projection or, in the kernel, by invariance of the leading coefficient sign under the old group and commutativity of the kernel. The splitting restricts this order to exactly the old one. Thus $P=\bigcup_j P_j$ in $W=\bigcup_j W_j$ has $PP\subseteq P$, $P\cap P^{-1}=\varnothing$, $W=P\sqcup\{1\}\sqcup P^{-1}$ and $P^h=P$ for every $h\in W$. For the last equality put the two elements in a common finite stage and also apply invariance under $h^{-1}$. This is a bi-order, not merely a left order.

### Rigid stabilizers and transitivity

Every coordinate admits an independent constant integer translation. Given two words of length $L$, solve the finitely many coordinate congruences by taking as translation the difference of their residues. Thus $W$ is level-transitive. Given a length-$L$ cylinder $C$, take $j\ge2$ larger than $L$ and larger than the coordinate index of each of the first $L$ bits. These bits still form the first $L$ bits in $X_{j-1}$. Choose an integral center $a$ agreeing with them. The shear $F_{j,a}$ fixes every point outside $C$, since there the common-prefix length is $<L<j$. It is nontrivial: take any $z$ agreeing with $a$ for precisely $j$ bits, so it adds $2^j$ to coordinate $j$. The first $L$ bits are untouched. A rooted tree automorphism fixing the complementary boundary pointwise fixes every vertex outside the descendant subtree of $C$ (including its ancestors). Hence this is a nontrivial rigid element for every vertex. Every stage is countable, and the strictly increasing union is not finitely generated: a finite list lies in one stage and fixes all later coordinates. This proves Theorem B. ∎

There are two important traps in attempting this construction. A fixed level has no invariant linear order on its transitive finite set of vertices. Here it is a different ordered set, the integral centers, that controls the coefficients. As an illustrative warning (not a claim about every conceivable indicator construction), replacing the radial kernels by naive cylinder indicator functions can admit periodic conjugations when a cylinder is moved around a finite orbit. The single non-locally-constant point distinguishes each center and prevents spurious linear dependencies.

## 4. Two explicit negative families

### A three-factor identity on the ternary tree

In [1, §4.1] write $a,b,c$ for $a_1,a_2,a_3$ respectively. With right actions and $s=(1\,2\,3)$ the recursions are $a=(a,b,1), b=(1,b,c)s, c=(a,1,c)$. The section rule is $(uv)|_i=u|_i v|_{i^u}$. In particular $[a,c]=1$ since all corresponding first-level sections commute. Put
$$
 g=a^{-1}b=(a^{-1},1,c)s,\quad h=[a,b],\quad t=a^{b^{-1}},\quad u=[a,t],\quad x=[a,(u^{-1})^{t^{-1}}].
$$
Now $g^3|_1=a^{-1}c=(1,b^{-1},c)$, so the return section at $11$ is identity; the successive images of $11$ are $21,31,11$. The first-level computations $t=(b,1,cac^{-1})$ and $u=(h,1,1)$ already appear in [1, proof of Lemma 22]. Our additional steps localize one level deeper and close the return identity: the relation $[a,b^{-1}]=(h^{-1})^{b^{-1}}$ implies $t=a[a,b^{-1}]$ and $[a,t]=[a,[a,b^{-1}]]$, whence $(u^{-1})^{t^{-1}}=([a,b^{-1}],1,1)$ and $x=(u,1,1)$ has section $h$ at $11$ and trivial elsewhere at level two. Finally $h\ne1$: the sections at $1$ of $ab$ and $ba$ are $a$ and $b$, whose root permutations differ. For $y=[x,g]$, the supports of $x,x^g$ are disjoint and $x^{g^3}=x$, so
$$
 y\ne1,\qquad y\,y^g\,y^{g^2}=1.
$$
For example $1121^y=1122$ (meaning the vertex with digits $1,1,2,1$). The identity holds on the infinite tree by the exact return section, not by testing a truncated tree.

### Growing GGS subgroups

We use the notation of [1, §§5.1–5.2, Thms. 24–25] (the growing GGS construction and branching input trace back to Skipper and Thillaisundaram [4, §3]). Put $D_n=p^{m_n}$ with $p$ prime and $m_n$ strictly increasing. At stage $n$, $a_n$ is the rooted $D_n$-cycle (all sections trivial). The first $D_1-1$ sections of $b_n$ are $a_{n+1}^{e_t}$, its last section is $b_{n+1}$, and intervening sections are trivial. The vector is as allowed in [1]; set $Y=\{t:p\nmid e_t\}$, and assume $i\in Y$, $j=D_1-i\notin Y$. Both indices are distinct ordinary positions, never the directed last position. Write $G_n=\langle a_n,b_n\rangle$, $H_n=\langle a_n b_n,G_n'\rangle$. The latter, not the entire ambient GGS group, is the RFRS branch subgroup in the source.

Choose $k\equiv i-j\pmod {D_n}$, and let $g=[b_n,a_n^k]\in G_n'\le H_n$. It fixes the first level, and its section at $i$ is the rooted permutation $a_{n+1}^{e_j-e_i}$, since conjugation by the rooted shift selects coordinate $i-k=j$. The exponent is prime to $p$. Thus $g$ moves vertex $i1$, but $g^{D_{n+1}}$ fixes the entire subtree at $i$. For a completely specified rigid element take $x$ with section $[a_{n+2},b_{n+2}]$ at $i1$ and identity elsewhere at that level. Its membership in $G_n'$ follows from two applications of the direct-product inclusion in [1, Thm. 24(ii)]; it is a section description, not a proposed word for a generic vector. The commutator is nonidentity: invariance of $b_{n+2}$ under the transitive rooted cycle would force all its sections equal, whereas positions $i,j$ give unequal powers of $a_{n+3}$ modulo $p$. We have now specified $g,x$ in $H_n$ and proved
$$
 1\ne[x,g],\qquad \prod_{m=0}^{D_{n+1}-1}[x,g]^{g^m}=1.
$$
No minimality for the number of factors is asserted. These identities and Theorem A are consistent with left-orderability; the sign obstruction requires invariance on both sides.

## References

[1] J. Fariña-Asategui, J. Merladet Urigüen and A. Ng, *RFRS branch and weakly branch groups*, [arXiv:2612.40770v1](https://arxiv.org/html/2612.40770v1), 24 December 2026. Question 7 and §2.2 specify the existence problem and the conventions; Lemma 22 computes $t$ and $u$ in $G_3$; Theorems 6 and 13 supply the two-cycle trivial-section comparison; §4.1 and Theorems 24–25 give the concrete groups.

[2] G. Naylor and D. Rolfsen, *Generalized torsion in knot groups*, Canad. Math. Bull. **59**(1) (2016), 182–189, DOI `10.4153/CMB-2015-004-4`, Lemma 3.2 and Proposition 3.3 (general power-commutator obstruction to bi-orderability).

[3] G. A. Fernández-Alcober, M. Noce, and G. M. Tracey, *Engel elements in weakly branch groups*, J. Algebra **554** (2020), 54–77, DOI `10.1016/j.jalgebra.2020.03.003`, §4 (a related, distinct use of powers in rigid level stabilizers for Engel elements).

[4] R. Skipper and A. Thillaisundaram, *GGS-groups acting on trees of growing degrees*, Comm. Algebra **54**(1) (2026; online 2025), 365–392, DOI `10.1080/00927872.2025.2525388`, [arXiv:2405.20961](https://arxiv.org/abs/2405.20961), §3 (provenance of the growing GGS family).

The constructions and proofs above are mathematical arguments, not a claim of priority over all literature.

# Pointed partition representations and a smallest bad ideal

## Abstract

Call a finite lattice representable if it is the congruence lattice of a finite algebra whose basic operations are unary with image of size two. We prove that the pentagon $N_5$ is a universal direct-product multiplier for this class. We also determine the least cardinality of a representable lattice having a nonrepresentable ideal: it is **12**, with no upper bound assumed on the cardinality of putative representing sets. The upper witness is a 12-element cap $I\oplus\mathbf1$ realized on six points by seven two-valued transformations (and on every carrier of size at least six), while the nonrepresentability of $I$ itself is proved by an explicit hand-checkable four-variable normal-form obstruction (independently replicated by an exhaustive 96-embedding check). The lower bound for orders at most ten combines a relative-representation characterization, a pointed-wedge reduction, and a complete integer enumeration of abstract lattices through order ten. We also note the failure of an unqualified subdirect-product converse and record an effective edge-saturation criterion on the operation side. The main theorems resolve Problems 38 and 39 of Dormán, Kátai-Urbán, Horváth, and Waldhauser [1] (with supplementary remarks on Problems 40 and 45).

## 1. Term intervals, relative representations, and caps

Write $P(X)=\operatorname{Eq}(X)$, $\widehat I=I\oplus\mathbf1$ for adjoining a strictly new greatest element, and $R$ for the class of finite congruence lattices of finite 2-valued unary algebras (as in [1, Def. 1], constants are excluded while the empty operation family is permitted, so a singleton carrier with empty family realizes the trivial lattice). Throughout, lattices and representing sets are finite and nonempty.

For a bounded lattice term $t$, let $t^-,t^+$ denote its disjunctive and conjunctive normal forms modulo distributivity. For a bounded embedding into $P(X)$, the concrete interval criterion—originally established in equivalent form by Bandelt [2, Cor. 3] and reformulated in [1, Cor. 13, 15]—is exact: the image equals $\operatorname{Con}(X;F)$ for some $F\subseteq T_2(X)$ if and only if, for every input tuple, the entire **ambient** interval $[t^-(\bar x),t^+(\bar x)]$ in $P(X)$ lies in the image. Call such an interval a *term interval*. Constant normal forms yield singleton intervals; nonconstant monotone Boolean functions have normal forms with nonempty monomials and nonempty clauses.

Say a finite lattice $I$ has a **relative representation** if it admits a bounded embedding into a finite product of partition lattices satisfying the same term-interval containment condition inside the product. Trivial (one-element) factors can be omitted when $|I|\ge 2$.

**Lemma 1.** $\widehat I\in R$ if and only if $I$ has a relative representation. Images of projections onto any group of coordinates of a relative representation are again relatively represented; in particular, projections onto single coordinates belong to $R$.

*Proof.* A representation of $\widehat I$ in $P(X)$ sends $1_I$ to some $\tau<1_X$. The principal ideal below $\tau$ in $P(X)$ is naturally isomorphic to the product of the partition lattices on the $\tau$-blocks, and evaluating nonconstant monotone normal forms on elements below $\tau$ commutes with this identification. The image restricted below $\tau$ is the full ideal $I$, giving the forward direction.

Conversely, given a relative representation of $I$ in $\prod_j P(X_j)$, form the disjoint union $X=\bigsqcup_j X_j$ with block partition $\tau$; if there is only one factor, adjoin an extra singleton block so that $\tau<1_X$. Embed $I$ below $\tau$ and map the cap element to $1_X$. In any term test on $\widehat I$, substitute the Boolean constant $1$ for every coordinate receiving $1_X$. In both normal forms, deleting neutral factors, absorbing constants, and dropping subsumed clauses or monomials uses only bounded lattice identities (not distributivity in $P(X)$): the reduced normal forms either both collapse to the same ambient bound, or are the normal forms of a single nonconstant monotone Boolean function on the remaining variables. In the latter case both endpoints lie below $\tau$, where the relative interval criterion applies; in the former they coincide. For projections, lift any input tuple from the projected image to $I$, and given an ambient partition between the projected endpoints, fill all forgotten coordinates with their lower endpoints; the product interval condition yields a preimage in $I$. $\square$

Equivalently, $I$ is relatively representable if and only if there exist jointly separating bounded surjections $I\twoheadrightarrow Q_j\in R$ such that for every term interval $[u,v]$ arising from evaluations in $I$, the image of $[u,v]$ is the **full** Cartesian product of the projected intervals in the $Q_j$. Necessity is Lemma 1; sufficiency follows by choosing ordinary representations of the $Q_j$ and invoking their term-interval criteria coordinatewise.

Subdirectness alone is insufficient, even existentially: the lattice $K=\{(a,b)\in M_3^2 : a\le b\}$ is a subdirect product of two copies of $M_3$ of cardinality $12$. The diagonal copy of $M_3$ shares the bounds of $K$, and the lower and upper ternary medians of its three atoms evaluate to $0_K$ and $1_K$. Hence any relative representation would force $K$ to coincide with a full finite product of partition lattices. Since the nontrivial Bell numbers below $15$ are $2$ and $5$, the only products of Bell numbers below $15$ are $1,2,4,5,8,10$, excluding $12$. Thus $\widehat K\notin R$ on any finite carrier.

**Minimum reduction.** Let $L\in R$ be a smallest lattice having a nonrepresentable ideal $I$. Every ideal in a finite lattice is principal; by [1, Thm. 24], $\widehat I\in R$, and since $I$ is proper we have $|\widehat I|\le |L|$. Minimality forces $|L|=|\widehat I|$, so $L=\widehat I$ up to isomorphism. Moreover, in *any* representation of such a cap $\widehat I$ on $X$, the block partition $\tau$ of $1_I$ must have at least two blocks of cardinality $\ge 3$. Otherwise the ambient ideal below $\tau$ is a product of at most one partition lattice of size $\ge 3$ and a finite Boolean lattice, which is itself in $R$ by [1, Thm. 32]. Composing the outer representation of that product with the relative representation of $I$ yields an ordinary representation of $I$: any ambient partition in a term interval first pulls back into the product and then into $I$, contradicting $I\notin R$. Therefore every representation of a minimal bad cap requires $|X|\ge 6$.

## 2. Wedges and a universal multiplier

Identify one marked point in $X$ with one in $Y$, writing $s$ for the fused point in $X\vee Y$. Define
$$W(\rho,\sigma)\in P(X\vee Y)$$
by retaining the blocks of $\rho$ and $\sigma$ and fusing their two $s$-blocks. Restriction recovers both coordinates, and $W\colon P(X)\times P(Y)\to P(X\vee Y)$ is a bounded lattice embedding: a cross pair $(x,y)\in X\times Y$ is equivalent in $W(\rho,\sigma)$ iff $x\mathrel{\rho} s$ and $s\mathrel{\sigma} y$ (giving meet preservation), and any path joining $x$ to $y$ in the transitive closure passes through $s$ (giving join and bound preservation).

**Safe interval lemma.** Let $a\le c$ in $P(X)$ and $b\le d$ in $P(Y)$. If the $s$-block is identical in $a$ and $c$, or identical in $b$ and $d$, then every partition $\theta\in P(X\vee Y)$ with $W(a,b)\le \theta\le W(c,d)$ equals $W(\theta|_X,\theta|_Y)$.

*Proof.* Suppose the $s$-block on $Y$ is unchanged from $b$ to $d$. If $x\in X$ and $y\in Y$ are $\theta$-related, then $W(c,d)$ places $y$ in the $s$-block of $d$, which equals the $s$-block of $b$, so $W(a,b)\le\theta$ already forces $y\mathrel{\theta} s$; by transitivity $x\mathrel{\theta} s$, hence $(x,y)$ lies in $W(\theta|_X,\theta|_Y)$. The reverse inclusion is immediate from transitivity, and the $X$-fixed case is symmetric. $\square$

**Theorem 2.** *For every $L\in R$, the direct product $L\times N_5$ belongs to $R$. In particular, the pentagon $N_5$ is a nondistributive finite universal multiplier for $R$ (answering Problem 39 of [1] affirmatively).*

*Proof.* Represent $N_5$ on $\{1,2,3,4\}$ with long chain $0 < a < b < 1$ given by $a=(34)$, $b=(12)(34)$, and complement $c=(13)(24)$ (omitted blocks are singletons), as in [1, Appendix B]. Collapsing the single covering interval $[a,b]$ yields the four-element Boolean lattice, which is distributive. Consequently, for every term evaluation in $N_5$, the pair $(t^-,t^+)$ is either equal or strictly $(a,b)$. Because no partition lies strictly between $(34)$ and $(12)(34)$ in $P(\{1,2,3,4\})$, this verifies the term-interval criterion directly, and at both $a$ and $b$ the block containing $3$ is $\{3,4\}$.

Given any representation of $L\in R$ on $X$ (including the singleton carrier for the trivial lattice), mark any point of $X$ and form the wedge $W\colon L\times N_5\hookrightarrow P(X\vee \{1,2,3,4\})$ fusing the marked point of $X$ with $3$. For every term interval in $L\times N_5$, the $N_5$-coordinate fixes the block of $3$, so the safe interval lemma implies that every intermediate partition in $P(X\vee\{1,2,3,4\})$ is the wedge of its restrictions to $X$ and $\{1,2,3,4\}$, which lie in the respective represented intervals of $L$ and $N_5$. By [1, Cor. 13], the full realizing family $F\subseteq T_2(X\vee\{1,2,3,4\})$ consists explicitly of all two-valued selfmaps (both orientations of each unordered distinct output pair $p$) whose two-block kernel cut $k$ satisfies that every target wedge partition refines $k$ or identifies $p$; no constants, projections, or higher-rank operations are needed. $\square$

The accompanying standalone verifier confirms exact congruence closure across all ambient partitions for $C_1\times N_5$, $C_2\times N_5$, $C_3\times N_5$, $M_3\times N_5$ (on $6$ points), and $N_5\times N_5$ (on $7$ points), replicating [1, Ex. 35]. By contrast, $M_3^2\notin R$ because its spanning diagonal median would force the entire ambient partition lattice, whereas $25$ is not a Bell number.

**Pendant lemma.** For $Q\in R$, set
$$T(Q)=\bigcap_{\chi\colon Q\twoheadrightarrow\mathbf2}\chi^{-1}(1),$$
with the empty intersection interpreted as $Q$. Then $Q$ admits a pointed representation in which the marked block stays fixed across every term interval $[a,b]$ with $b\notin T(Q)$.

*Proof.* Start with any representation of $Q$ and mark a point. Enumerate all bounded surjections $\chi\colon Q\twoheadrightarrow\mathbf2$. For each $\chi$ in turn, attach a new vertex to the currently marked point when $\chi(x)=1$ and leave it isolated when $\chi(x)=0$, then move the mark to the new vertex. Each attachment is the wedge of the previous representation with $P(\{0,1\})$ along the graph of $\chi$. Since $\mathbf2$ is distributive, $\chi$ is constant across every term interval, so the safe interval lemma preserves representability inductively. If $b\notin T(Q)$, then $\chi(b)=0$ for some $\chi$, cutting that pendant edge at both $a$ and $b$; every subsequent pendant edge has identical status at $a$ and $b$, so the final marked block is fixed on $[a,b]$. $\square$

In particular, any $Q\in R$ with $T(Q)=\{1_Q\}$ has no strict term interval ending in $T(Q)$ (as all $\chi$ agree on endpoints), giving a broader sufficient condition for universal multipliers.

## 3. A twelve-element cap and a hand-checkable obstruction

Label $M_3$ by $\{0,1,2,3,4\}$ with bottom $0$, atoms $1,2,3$, and top $4$. Inside $M_3^2$ consider the 11-element induced sublattice
$$I=\{00,01,02,03,04,11,22,14,24,34,44\},$$
where $ij=(i,j)$. Representing each $M_3$ factor on three points ($0,1,2,3,4$ mapped to the discrete partition, the three pair merges $01,02,12$, and the indiscrete partition) on disjoint triples $\{0,1,2\}$ and $\{3,4,5\}$, and adjoining $1_{\{0,1,2,3,4,5\}}$ as the cap, yields $\widehat I=I\oplus\mathbf1$ of cardinality **12**. In zero-based one-line notation on $\{0,1,2,3,4,5\}$, the seven two-valued maps
$$000111,\quad 000222,\quad 000333,\quad 000444,\quad 000555,\quad 335333,\quad 343333$$
realize $\widehat I$ exactly. Checking all $\operatorname{Bell}(6)=203$ partitions verifies that $\operatorname{Con}(\{0,\dots,5\};F)$ equals precisely these $12$ partitions; equivalently, all $19$ two-block kernel/output-pair profiles preserving $\widehat I$ generate the exact same $12$-element closure.

**Proposition 3.** *$I\notin R$, irrespective of the cardinality of the representing set.*

*Proof.* Write $t=04$. Both intervals $[00,t]$ and $[t,44]$ are isomorphic to $M_3$, so evaluating the lower and upper ternary medians on their three relative atoms forces both ambient intervals in any representation $I\hookrightarrow P(X)$ to be full diamonds of size $5$. By the block-product formula below $t$ and $\operatorname{Bell}(3)=5$, the partition representing $t$ must have exactly one block of size $3$ and all remaining blocks singletons. Above $t$, the ambient interval is the partition lattice on the blocks of $t$, which has size $5$ only when $t$ has exactly $3$ blocks. Thus $|X|=5$, with $t$ normalized to $012\mid 3\mid 4$.

Set $A=03$, $B=11$, $C=22$, and $D=34$ in $I$, writing juxtaposition for meet. Consider the two four-variable monotone Boolean normal-form pairs (where each CNF clause is a minimal hitting set of the listed DNF monomials):

| DNF ($t^-$) | CNF ($t^+$) | Evaluated interval in $I$ |
|---|---|---|
| $AB \vee AC \vee BC \vee BD$ | $(A\vee B)(B\vee C)(A\vee C\vee D)$ | $[01,14]$ |
| $AB \vee AC \vee BC \vee CD$ | $(A\vee C)(B\vee C)(A\vee B\vee D)$ | $[02,24]$ |

Each evaluated interval in $I$ is a four-element Boolean square: $[01,14]=\{01,04,11,14\}$ and $[02,24]=\{02,04,22,24\}$. In the five-point normalization $t=012\mid 3\mid 4$, both lower endpoints $01$ and $02$ merge a single pair inside the triple $\{0,1,2\}$, leaving three blocks inside $\{0,1,2\}\cup\{3\}$ or $\{0,1,2\}\cup\{4\}$. If the upper atom $14$ above $t$ merged one of the external singletons $\{3\}$ or $\{4\}$ into the triple $\{0,1,2\}$, then inside that four-point block of $14$ the lower partition $01$ would have three blocks, making the ambient interval $[01,14]$ in $P(X)$ isomorphic to $P(\{1,2,3\})$ of cardinality $5\neq 4$, contradicting term-interval containment. Hence $14$ must merge the two external singletons $\{3,4\}$ (giving $012\mid 34$). By the exact same argument on $[02,24]$, the distinct upper atom $24$ is also forced to be $012\mid 34$, a contradiction. Thus $I\notin R$ on any finite carrier.

*Independent computational replication.* Normalizing $t=012\mid 3\mid 4$, assigning the lower and upper diamond triples in all $6\times 6$ ways, and testing all $52\times 52$ candidates for $(11,22)$ yields exactly $96$ bounded lattice embeddings $I\hookrightarrow P(\{0,1,2,3,4\})$. In every one of the $96$ embeddings, the rank-two profile double closure strictly enlarges the image (with closure excess in $\{1,2\}$), and every embedding violates term-interval containment on at least one of the two squares $[01,14]$ and $[02,24]$ (specifically, $24$ violate only $[01,14]$, $24$ violate only $[02,24]$, and $48$ violate both). $\square$

**Spectrum of $\widehat I$ (remark on Problem 40 of [1]).** By the minimum reduction, $\widehat I$ has no representation on fewer than $6$ points. Appending any number of singleton blocks beneath the cap in the relative representation on $\{0,1,2\}\sqcup\{3,4,5\}$ leaves the lower product unchanged up to trivial factors, and Lemma 1 restores the universal top on the enlarged carrier. Hence the spectrum of representable carrier sizes for this specific 12-element witness $\widehat I$ is precisely $\{6,7,8,\dots\}$ (this determines the spectrum of one lattice, not a classification of spectra for all lattices in $R$).

## 4. Unrestricted lower bound through order ten

**Theorem 4.** *Every finite lattice $D$ of cardinality at most $10$ that admits a relative representation belongs to $R$, with no cardinality bound assumed on the representing set. Consequently, the global minimum in Problem 38 of [1] is **12**.*

*Proof.* Proceed by induction on $|D|$. Given a relative representation of $D$, keep an inclusion-minimal subfamily of coordinates separating all elements of $D$; by Lemma 1, forgetting coordinates preserves relative representability. If a single coordinate separates $D$, then $D\in R$ directly. Otherwise split off one coordinate from the complementary coordinates, producing two proper relatively representable quotients $P,Q$ of $D$, which belong to $R$ by induction. Let $\alpha,\beta$ be their kernel congruences; then $\alpha\wedge\beta=0$. Every forced term interval $[u,v]$ in $D$—and therefore every subinterval of a forced interval—maps onto the full Cartesian product of its projected intervals in $P\times Q$.

Choose the pointed representations of $P$ and $Q$ furnished by the pendant lemma. For any pair $u\le v$ contained in a term interval of $D$, the wedge representation of $P\times Q$ is safe on $[u,v]$ whenever either projection is constant on $[u,v]$, or at least one of the projected upper endpoints lies outside $T(P)$ or $T(Q)$. In that case, both coordinate restrictions of any intermediate partition lie in the respective projected intervals, and rectangle fullness places that pair back inside the image of $D$. Thus $D\in R$ whenever no unsafe pair survives.

To test abstractly whether $u\le v$ lies in *some* term interval of $D$ on *some* input tuple, enumerate $D=\{d_0,\dots,d_{n-1}\}$ once as the full tuple. Then $u\le v$ is enclosed by a normal-form interval **if and only if**
$$\forall S\subseteq D:\qquad \bigwedge S\le u \quad\text{or}\quad v\le \bigvee(D\setminus S). \tag{1}$$
Indeed, repeated variables are substitutions and unused variables are permitted. On the full tuple, the winning upset $\{S\subseteq D:\bigwedge S\le u\}$ has DNF $\le u$, and its CNF is $\ge v$ precisely under (1) by the complement rule for losing sets; conversely, any witnessing term forces (1) via its winning and losing sets (using bounded identities for empty sets).

We run an exact pure-integer census of all abstract lattices of orders $1$ through $10$, archived in the companion verifier `verify_2valued_congruence_lattices.py` (which uses no floating-point arithmetic, no third-party libraries, and no hash-only isomorphism checks):

| Order | Isomorphism types | Candidates | Unordered splits | Residual after pendant test |
|---:|---:|---:|---:|---:|
| 1 | 1 | 0 | 0 | 0 |
| 2 | 1 | 0 | 0 | 0 |
| 3 | 1 | 0 | 0 | 0 |
| 4 | 2 | 0 | 0 | 0 |
| 5 | 5 | 0 | 0 | 0 |
| 6 | 15 | 0 | 0 | 0 |
| 7 | 53 | 1 | 1 | 0 |
| 8 | 222 | 3 | 8 | 0 |
| 9 | 1,078 | 11 | 53 | 0 |
| 10 | 5,994 | 41 | 345 | 1 |

Conventions and verification steps:

1. *Complete lattice generation:* Removing a coatom of a finite lattice leaves a lattice; conversely, every $(n+1)$-element lattice arises by inserting a fresh coatom below $1$ above a nonempty downset $J$ of non-top elements whose intersection with each old non-top principal ideal is principal. Deduplication compares exact canonically relabeled order matrices (iterated lower/upper color refinement followed by permutation within nontrivial color cells, suppressing only genuine twins).
2. *Congruence splits:* Principal congruences of all cover pairs are generated by closing equivalences under meet/join translations, and all congruence joins are enumerated. Only separating unordered pairs $\{\alpha,\beta\}$ ($\alpha\wedge\beta=0$) on the fixed labeled canonical representative with two proper nondistributive quotients are retained (`Splits` counts unordered kernel pairs on the canonical labeled representative, not automorphism orbits; `Candidates` counts isomorphism types retaining at least one split with a simultaneous strict change after necessary filters).
3. *Necessary relative filters:* In any relative representation, every strict subinterval satisfying (1) must be isomorphic to a product of partition lattices, forcing its cardinality in orders $\le 10$ to lie in $\{2,4,5,8,10\}$. For any simultaneous strict pair, rectangle fullness forces $|[u,v]|=|[u/\alpha,v/\alpha]|\cdot|[u/\beta,v/\beta]|$. These necessary filters discard only lattices or splits that cannot arise from any genuine relative representation.
4. *Pendant elimination and the unique order-10 residual:* Computing $T(P)$ and $T(Q)$ from all proper prime filters eliminates every candidate split through order $10$ except **one** order-10 lattice type. In the coordinate encoding inside $M_3^2$ (with $M_3=\{0,1,2,3,4\}$ as in §3), this unique residual is the 10-element sublattice
$$\{00,\ 01,\ 02,\ 03,\ 13,\ 04,\ 24,\ 34,\ 14,\ 44\}.$$
Its sole simultaneous strict pair is $03 < 14$, projecting to $0<1$ in the left copy of $M_3$ and $3<4$ on the right. Representing the left $M_3$ on $\{0,1,2\}$ with atom $1$ merging $\{0,1\}$ and marking the isolated point $2$ keeps the marked block $\{2\}$ fixed across $0<1$. Thus the $3+3-1=5$-point wedge is safe and directly yields an ordinary representation of this residual (confirmed verbatim by exact five-point congruence closure in the verifier).

Hence every relatively representable lattice of order at most $10$ belongs to $R$. By the minimum reduction, any bad ideal counterexample of order $\le 11$ would yield a relatively representable, nonrepresentable lattice of order $\le 10$, impossible. Together with Proposition 3 and the 12-element witness $\widehat I$, the minimum in Problem 38 is exactly **12**. $\square$

## 5. An effective operation-side saturation criterion (remark on Problem 45)

Problem 45 of [1] asks for an intrinsic characterization of the Galois-closed subsets of $T_2(X)$ (the sets of two-valued unary operations fixed by $\operatorname{Pol}_2\operatorname{Con}$). Combining two classical ingredients—the rank-two preservation characterization (a two-valued map with two-block kernel cut $k$ and distinct output pair $p$ preserves an equivalence $\theta$ iff $\theta\le k$ or $p\in\theta$, cf. [1, 2]) and standard principal-congruence generation by elementary translations—yields a direct edge-saturation test that avoids iterating over all partitions of $X$:

For each unordered pair $e$ of distinct points in $X$, initialize a symmetric graph $D(e)=\{e\}$ and repeatedly apply two Horn closure rules until stabilization:
1. *Translation rule:* if any current edge $f\in D(e)$ crosses the kernel cut $k$ of an operation in $F$ with output pair $p$, add $p$ to $D(e)$;
2. *Transitivity rule:* if two edges of a triangle lie in $D(e)$, add the third edge.

With the diagonal adjoined, the stabilized relation $D(e)$ is precisely the principal congruence $\Theta_F(e)$ generated by $e$: every added edge is forced in any congruence containing $e$, and the stabilized relation is preserved by every map in $F$. Consequently, a two-valued map with kernel cut $k$ and distinct output pair $p$ belongs to $\operatorname{Pol}_2\operatorname{Con}(X;F)$ **if and only if** $p\in D(e)$ for every pair $e$ crossing $k$ (necessity tests $\Theta_F(e)$; sufficiency uses that any congruence $\theta\not\le k$ contains some crossing pair $e$ and hence $\Theta_F(e)\subseteq\theta$). Thus the Galois-closed subsets of $T_2(X)$ are precisely the families containing both orientations of every passing profile $(k,p)$ and no others (on $|X|<2$, no profiles exist and only the empty family is fixed).

This Horn/edge-saturation presentation is an effective necessary-and-sufficient decision criterion rather than an enumeration up to isomorphism or a claim of a historically new theory of invariant operations; it agrees with direct partition-based Galois closure across all $2^9=512$ profile families on $3$ points and a $94$-family deterministic test bank (empty, full, all $42$ singletons, and $50$ multi-rule profiles) on $4$ points in `verify_2valued_congruence_lattices.py`.

## References

[1] M. Dormán, K. Kátai-Urbán, E. K. Horváth, and T. Waldhauser, *Congruence lattices of 2-valued unary algebras*, [arXiv:2610.33305v1](https://arxiv.org/abs/2610.33305v1), 23 October 2026. Section, theorem, and problem numbers refer to this version.

[2] H.-J. Bandelt, *On congruence lattices of 2-valued algebras*, in *Contributions to Universal Algebra* (Proc. Colloq. Szeged, 1975), Colloq. Math. Soc. János Bolyai **17**, North-Holland, Amsterdam, 1977, pp. 27–31.

## Lean 4 Formalization (`Dir430Lean4.tar.gz`)

- `Dir430Lean4.tar.gz`: Self-contained Lean 4.34.1 pure-Init (`PARTIAL_LEAN4_CORE`, 7 production modules + `Challenge.lean`, 21 exported theorems) formalization proving the universal `L x N_5` multiplier construction for arbitrary finite 2-valued unary algebras, the explicit 6-point 7-map 12-element cap lattice, universal interval forcing and quotient `Fin 5` bijection contradiction showing non-representability of the 11-element lattice over arbitrary finite nonempty carriers, and exact identification as a proper principal ideal of the 12-element cap (scope limited to `PARTIAL_LEAN4_CORE` establishing minimum order <= 12; does not formalize the exhaustive <= 10-element abstract lattice census). Verified on native Windows via `lake --wfail build Dir430Core Challenge` and `lake env leanchecker -v` with zero `sorry` and standard axioms only.

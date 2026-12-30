# Syndetic insertion and actions without stationary Radon measures

## Abstract

Let a countably infinite discrete group carry a probability law whose support generates it as a semigroup. We construct a nonempty, locally compact, second countable Hausdorff group space with no nonzero stationary Radon measure. The construction can exclude a countable collection of prescribed laws at once. On a finitely generated group a single space excludes every nondegenerate finitely supported law, symmetric or not. The key is an insertion lemma for finite injective products: one coordinate can be enlarged from a left-syndetic reserve, with no collisions. Compactness of normalized positive superharmonic functions converts each reserve into a finite block with uniformly large mass. This answers the necessity question of Alhalimi, Hutchcroft, Pan, Tamuz and Zheng, not their separate question concerning existence for co-compact actions and infinitely supported laws.

## The result

Throughout, a law on a countable discrete group is nondegenerate if its support generates the group as a semigroup. For a left action, stationarity means that the pushforwards satisfy $\lambda=\sum_s\mu(s)s_*\lambda$. Co-compact means that the translates of some compact set cover the space.

**Theorem.** For every countably infinite group $G$ and every countable family of nondegenerate laws on $G$, there is a nonempty, zero-dimensional, locally compact, second countable, $\sigma$-compact Hausdorff space $X$ with an action of $G$ by homeomorphisms such that:

1. The action is not co-compact.
2. For every law in the given family, the only stationary positive Radon measure on $X$ is zero.
3. If $G$ is finitely generated, the same $X$ may also exclude all nondegenerate finitely supported laws, not merely a specified countable list of them.

There is no symmetry or moment condition on a prescribed law. We do not claim a space uniform over all infinitely supported laws. Nonemptiness is essential; a discrete orbit alone would supply a nonzero invariant counting measure. The proof applies equally to atomic and nonatomic measures of arbitrary total mass.

The Stone-space criterion at the end adopts the scheme of Alhalimi et al. [1, Section 3.4] (adapting the idea of [1, Lemma 3.5] directly via forward translates $gK_n$ rather than copying its $g^{-1}K_n$ notation), building on the reverse-ordered injective-layer and invariant-measure precedent of Matui and Rørdam [2, Lemma 4.2 and Proposition 4.3]. The new ingredient is to produce infinitely many collision-free layers via a left-syndetic reserve that simultaneously yields large mass for every positive superharmonic test function. The reserve construction below does not require free words, a cyclic quotient, or the existence of any element of infinite order.

## A syndetic set of insertions

Write $UVW=\{uvw:u\in U,v\in V,w\in W\}$. A subset $S$ is left-syndetic if $G=FS$ for some finite set $F$. In an infinite group, removing finitely many points from a left-syndetic set leaves it left-syndetic: the original finite translates miss at most finitely many points after the removal; each missing point is covered by one more translate.

**Insertion lemma.** Let $U,E,V$ be nonempty finite subsets of an infinite countable group, with $1\in E$, such that the product map $U\times E\times V\to G$ is injective. There is a left-syndetic set $S$, disjoint from $E$, for which $U\times(E\cup S)\times V\to G$ is still injective. Any additional finite forbidden set may be deleted from $S$.

*Proof.* Set $D=(U^{-1}U)\setminus\{1\}$ and $C=(VV^{-1})\setminus\{1\}$. Injectivity at the middle coordinate $1$ says $D\cap C=\varnothing$. For a proposed middle coordinate $a$, its fiber comprises exactly $|U||V|$ distinct values if and only if $a^{-1}Da\cap C=\varnothing$. This follows by rearranging $uav=u'av'$. Once two coordinates $a,b$ are distinct, their fibers overlap only if
$$
 b=(u')^{-1}u\,a\,v(v')^{-1}
$$
for some $u,u'\in U$ and $v,v'\in V$. Hence the undirected graph of overlapping fibers on distinct coordinates has maximum degree at most $\Delta=|U|^2|V|^2$.

Let $D_0$ consist of the elements of $D$ with finite conjugacy class in $G$. The intersection $H$ of their centralizers has finite index (take $H=G$ if the set is empty). For $d\in D\setminus D_0$, the $H$-conjugacy class of $d$ is infinite: a finite $H$-orbit would yield a finite $G$-orbit by decomposing $G$ into finitely many cosets.

We record why, for any positive integer $m$, one can choose $m$ distinct $t_i\in H$ such that the values $t_i^{-1}dt_i$ are distinct for each fixed $d\in D\setminus D_0$. In an infinite transitive $H$-set $Y$ the permutation action on $\ell^2(Y)$ has no nonzero invariant vector. This is also true of a finite direct sum of such spaces. The closed convex hull of the orbit of any vector in this sum contains zero: its unique point of least norm is fixed by every isometry of the action (existence and uniqueness follow from completeness and the parallelogram identity). Fix the uniform left action on every summand: $h\delta_y=\delta_{hyh^{-1}}$ on each conjugacy-class coordinate and $h\delta_1=\delta_h$ on the left regular coordinate on $H$. Pair each conjugacy-class coordinate with the indicator of the finite set of previously attained values $\{t_j^{-1}dt_j\}$, and pair the regular coordinate with the indicator of the finite set of inverses $\{t_j^{-1}\}$ of the previously chosen elements. The sum of the pairings is a nonnegative integer for every $h\in H$; by the convex-hull conclusion, some $h\in H$ makes the sum zero. Setting $t_i=h^{-1}$ simultaneously avoids all previously chosen elements and all previously attained conjugates $t_j^{-1}dt_j$. If there are no infinite conjugacy classes in the list, the regular-action coordinate alone suffices. (Alternatively, this finite simultaneous avoidance step also follows from Neumann's finite coset-covering lemma [4, §§1–2], since each forbidden equation $t^{-1}dt=y$ defines at most one coset of the infinite-index centralizer $C_H(d)$.)

Take $L=8\Delta$ and $m=L+|D||C|$. Put $P=\{t_1,\ldots,t_m\}$. For every $x\in H$, at least $L$ elements $a=tx$ of $Px$ have an injective fiber. Indeed $a$ centralizes $D_0$, and for fixed $d\in D\setminus D_0$ at most $|C|$ of the distinct $t^{-1}dt$ belong to $xCx^{-1}$.

Choose a maximal pairwise disjoint collection $Px_j$ in $H$; a greedy enumeration suffices. From each block keep exactly $L$ coordinates with injective fibers. We can choose one retained coordinate from each block so that no two chosen fibers overlap. This is a standard independent-transversal argument (compare Haxell [3]); a short local-lemma proof with a nonoptimal constant follows. First consider any finite set of blocks. Choose uniformly and independently in them. For each interblock conflict edge the event of selecting both its ends has probability $p=1/L^2$. It is independent of the whole family of events not involving its two blocks, and is adjacent to at most $d_*=2L\Delta$ other events. With $z=1/(4L\Delta)$,
$$
 z(1-z)^{d_*}\ \ge\ z(1-d_*z)\ =\ 1/(8L\Delta)\ \ge\ p.
$$
For completeness, the finite local lemma here follows by induction on the number of events conditioned away. The conditional probability of one event after avoiding any set of others is at most $z$: first condition on avoiding the non-neighbors, which leaves its probability $p$ unchanged, and divide by the conditional probability of avoiding the neighbors. If there are any such neighbors this denominator is at least $(1-z)^{d_*}$ by the chain rule and the induction hypothesis; if there are none, use independence directly. The same induction ensures positivity of all conditioning events. Thus avoiding all the bad edges has positive probability. In the countable case compactness of the product of the finite choice sets gives a choice avoiding every edge, since each finite collection of constraints has just been shown satisfiable.

Denote the chosen points by $S_0$. Maximality of the disjoint blocks gives $H\subset P^{-1}P\{x_j\}$, and $\{x_j\}\subset P^{-1}S_0$. Multiplying on the left by finite coset representatives shows that $S_0$ is left-syndetic in $G$. Only finitely many $a$ have $UaV$ intersecting $UEV$, since $U,E,V$ are finite. Delete them and any further finite exclusions. The surviving fibers are internally injective, mutually disjoint, and disjoint from the original fibers. This proves the lemma. $\square$

## A compact family of tests

For a law $\mu$ let $P_\mu f(g)=\sum_s\mu(s)f(s^{-1}g)$. Consider nonnegative finite functions normalized by $f(1)=1$ with $P_\mu f\le f$ pointwise. This larger superharmonic class is useful even though stationarity ultimately gives equality.

For each $a$ choose $k$ with $p=\mu^{*k}(a)>0$. Iteration gives $f(g)\ge p f(a^{-1}g)$. In particular all normalized functions have strictly positive lower bounds and finite upper bounds at each fixed coordinate, using paths to both $a$ and $a^{-1}$. The class is closed in this product of compact intervals: each finite partial sum of $P_\mu f(g)$ is bounded by $f(g)$, and these inequalities are closed. This argument works for infinite support without continuity of infinite convolution sums. The class is compact.

Every function in the class has infinite sum over $G$. If it were summable, summation and nonnegativity would give $\sum_g P_\mu f(g)=\sum_g f(g)<\infty$, so the nonnegative differences all vanish. A nonzero summable function attains a positive maximum. Harmonicity propagates that maximum along the inverses of the supporting steps, hence everywhere, contradicting infinitude. If $S$ is left-syndetic, then $\sum_{s\in S}f(s)=\infty$: for finite $F$ with $G=FS$, the iterated inequality bounds $f(as)\le c_a f(s)$ for each $a\in F$, by taking a path to $a^{-1}$. Thus a finite sum on $S$ would imply a finite sum on $G$.

There is consequently a finite $T\subset S$ with $\sum_{t\in T}f(t)>1$ simultaneously for the whole compact class: the open conditions indexed by finite subsets of $S$ cover it; take the union of the finitely many subsets in a finite subcover.

For simultaneous finite-support laws use a finite semigroup-generating support $A$ and an integer $q\ge |A|$. Allow all laws supported on $A$ with each atom there at least $1/q$. Their parameter simplex is nonempty and compact, and all iterated coordinate bounds just used are uniform, using fixed words in $A$ of length $k$ and replacing $p$ by $q^{-k}$. The joint space of pairs $(\mu,f)$ with $P_\mu f\le f$ is closed in a compact product, hence compact. Each pair still has infinite mass on $S$, so the same finite-subcover argument applies. There are only countably many such pairs $(A,q)$ with $q\ge |A|$, and these nonempty families exhaust all finitely supported nondegenerate laws. For each prescribed infinitely supported law use the single-law class separately.

## Assembling the layers

We construct sets $A_i\ni1$ with the product map $A_n\times\cdots\times A_1\to G$ injective for each $n$. The order is important: the next layer multiplies on the left. Each $A_i$ will have infinite sum for every test function in each class just described. Write $B_n=A_n\cdots A_1$. We impose in addition, for each $n$ and finite $F\subset G$, the requirement $B_{n+1}\not\subset FB_n$.

Start with all coordinates equal to $\{1\}$. At any finite time only finitely many differ from this singleton. Schedule each coordinate and nonempty test-class pair infinitely often, interleaving one step for every pair $(n,F)$ in the extra requirements. At every stage the finite product of the currently active coordinates, in decreasing order, is injective. In an update to coordinate $i$, let $U$ be the product of the higher coordinates and $V$ the product of the lower ones, using $\{1\}$ for empty products. The existing tuple injectivity shows that each outer product separately is injective and that $U\times A_i\times V$ is injective. Apply the insertion lemma at this slot.

We explain how extra requirements are preserved. For a previously chosen witness $b\in B_{n+1}\setminus FB_n$ keep all elements of $F^{-1}\{b\}$ permanently out of $B_n$. There are only finitely many such prohibitions at a finite stage. When enlarging coordinate $i\le n$, the equation $uav=c$ for a prohibited $c$, with $u,v$ ranging over the current higher and lower factors *inside* the product $B_n$, rules out only finitely many $a$. If $i>n$ there is no restriction. These finite deletions from the reserve ensure all preceding witnesses persist.

At a test step add a finite subset of the remaining reserve having mass greater than one for every function in the specified compact class. The subset is disjoint from the current coordinate. At a witness step enlarge coordinate $n+1$ by one reserve element $b$ outside the currently finite set $FB_n$; this leaves $B_n$ unchanged. Since all coordinates contain $1$, $b\in B_{n+1}$. Register the new prohibitions. Both types of step preserve tuple injectivity, including after all identity coordinates not yet used are appended. In the increasing union, every collision or violation of a fixed-element prohibition would already occur at some finite stage. Thus all the required injectivities and witnesses persist, and the infinitely many disjoint payments of mass greater than one give $\sum_{a\in A_i}f(a)=\infty$ for every test. This is the sole use of the diagonal construction; the complete reserve is never installed as a layer.

## The space and the measure obstruction

Take the Boolean algebra of subsets of $G$ generated by $gB_n$ for all $g,n$. It is countable and invariant under left translation. Its Stone space $Y$ is compact Hausdorff with a countable clopen base: it is the closed set of Boolean homomorphisms to $\{0,1\}$ taking the unit to one, in the corresponding product of two-point spaces. Write $[B]$ for its clopen set of homomorphisms taking $B$ to one. Evaluation at any group element gives a point; in particular inclusions and disjointness of these clopens faithfully reflect the underlying sets. Translations act by homeomorphisms with $g[B]=[gB]$. Put
$$
 K_n=[B_n],\qquad X=\bigcup_{n,g}gK_n\subset Y.
$$
This is a nonempty invariant open set: evaluation at $1$ belongs to $K_1$. It is locally compact, Hausdorff, second countable, and a countable union of compact clopens. The restricted action is continuous since $G$ is discrete. The sets $K_n$ increase. Any compact subset of $X$ lies in finitely many translates of a single $K_n$, by the defining open cover. If its translates covered $X$, then the translates of this $K_n$ would cover $K_{n+1}$, and compactness would give a finite subcover. This contradicts the preserved witnesses $B_{n+1}\not\subset FB_n$. Thus the action is not co-compact.

If $\lambda$ is a stationary Radon measure and $K=K_n$, then $h(g)=\lambda(gK)$ is a nonnegative finite left $\mu$-harmonic function. Indeed
$$
 h(g)=\sum_s\mu(s)\lambda(s^{-1}gK).
$$
If $h(1)>0$, normalization places $h/h(1)$ in the applicable test class. Left-layer injectivity makes $aK_n$, $a\in A_{n+1}$, disjoint compact subsets of $K_{n+1}$. Their total mass is infinite by the construction, although $\lambda(K_{n+1})<\infty$. Therefore $h(1)=0$. Nondegeneracy and the nonnegative harmonic equation give $h(g)=0$ for every $g$. The countable cover of $X$ now gives $\lambda(X)=0$. This proves the theorem. $\square$

## References

[1] M. Alhalimi, T. Hutchcroft, M. Pan, O. Tamuz and T. Zheng, “Infinite stationary measures of co-compact group actions,” *Bulletin of the London Mathematical Society* **57** (2025), no. 12, 4096–4110. [DOI](https://doi.org/10.1112/blms.70198); [author preprint, version 3](https://arxiv.org/abs/2410.23600v3).

[2] H. Matui and M. Rørdam, “Universal properties of group actions on locally compact spaces,” *Journal of Functional Analysis* **268** (2015), no. 12, 3601–3648. [DOI](https://doi.org/10.1016/j.jfa.2015.01.022); [preprint](https://arxiv.org/abs/1312.6027).

[3] P. E. Haxell, “A note on vertex list colouring,” *Combinatorics, Probability and Computing* **10** (2001), no. 4, 345–347. [DOI](https://doi.org/10.1017/S0963548301004758).

[4] B. H. Neumann, “Groups covered by finitely many cosets,” *Publicationes Mathematicae Debrecen* **3** (1954), nos. 3–4, 227–242. [DOI](https://doi.org/10.5486/PMD.1954.3.3-4.07).

# Minimal obstructions to one-sided degeneracy in tournaments

> **Prior-Art Note (added 2026-12-27):** Independent post-commit auditing identified prior public resolution of `arXiv:2611.36340v1` Question 2.4 in ColdHarvest entry **CH-182704** ([https://coldharvest.io/catalog/182704](https://coldharvest.io/catalog/182704), `2026-12-26`, ~11.6 hours prior to this directory's initial commit `aa8dced6`), which independently established the terminal-component criterion (Theorem 1), layered generative construction, order-10 single-deletion failure family, and exact $k=2$ census `13,707`. No priority is claimed for those overlapping items; the uncollided additions below are Theorem 2 (complete maximum-order $M=\binom{k+3}{2}$ classification) and Theorem 3 (gapless order spectrum and $\log|\mathcal{F}_k|=\Theta(k^3\log k)$ asymptotics).

## Abstract

For each integer $k\ge1$, the orders of the minimal tournaments that are not $k$-in-degenerate form exactly the integer interval from $2k+3$ to $\binom{k+3}{2}$. We give a generation theorem in terms of the vertices of critical indegree, a single terminal strong component, and a peeling order of the remainder. At maximum order the incidence pattern is a family of disjoint stars, but the critical tournament need not be strong. The number of isomorphism types is $2^{\Theta(k^3\log k)}$ as $k\to\infty$. For $k=2$ there are exactly **13,707** types: 3 of order seven, 198 of order eight, 3,174 of order nine, and 10,332 of order ten. We give a reproducible isomorph-free generation rule, as opposed to a list of names. Reversing all arcs gives the out-degenerate result.

## 1. Background and notation

A tournament is a finite orientation of a complete graph. We write $A\to B$ if every vertex of $A$ sends an arc to every vertex of $B$. Write $d^-_T(v)$ for indegree, and $T-X$ for deletion. A tournament is **$k$-in-degenerate** when each nonempty induced subtournament has a vertex of indegree at most $k$. Equivalently one can repeatedly delete a vertex with at most $k$ remaining in-neighbors until nothing is left. The reversed deletion order has at most $k$ in-neighbors preceding each vertex. Conversely the last vertex in any restricted such order witnesses the induced-subtournament condition.

Let $\mathcal F_k$ consist of the minimal nonmembers up to isomorphism. Rundström, Spirkl, Vitorino and Xing [1, §2, question following the one-sided degeneracy corollary] ask for these obstructions for $k\ge2$. The upper and lower **inequalities** and the underlying critical-out-neighbor necessity are not new: [1, Lemma 2.1] uses the observation that every vertex sends an arc to the critical layer to derive $2k+3\le n\le\lfloor(2k+5)^2/8\rfloor$, and Xing [2, §3.1, Lemma 3.2, Theorem 3.3 and Corollary 3.4] gives the reversed-arc version and exact integer bound $\binom{k+3}{2}$, including its two maximizing critical-set sizes. Likewise, the complete six-tournament classification for $k=1$ is already established prior work: [1, §2] cites earlier unpublished joint work of Vitorino and Xing with David Evangelista and Xinyue Fan, and Xing [2, Appendix A, pp. 53–54, Figs. 22–23] explicitly lists the six out-degenerate obstructions (whose reversals give the six in-degenerate ones). Our contribution is the terminal-component sufficiency and generative characterization, attainability and the entire order spectrum, the complete equality-case classification, the asymptotic count, and the complete $k=2$ classification (our $k=1$ counts serve solely as a reproduction check). No priority assertion is needed for any proof below.

## 2. A single kernel test and a generation theorem

Put $S=\{v:d^-_T(v)=k+1\}$, $R=V(T)\setminus S$. When $S$ is nonempty its strong components are linearly ordered: between any two distinct components all arcs go the same way, and the acyclic condensation is a tournament, hence transitive. Denote the last component by $C$. Every vertex of $S$ reaches every vertex of $C$ inside $S$.

**Theorem 1 (terminal-component criterion).** A tournament belongs to $\mathcal F_k$ if and only if all the following hold:
1. Its minimum indegree is at least $k+1$ and $S$ is nonempty.
2. Every vertex, **including each vertex of $S$**, sends an arc to $S$.
3. $T-C$ is $k$-in-degenerate.

**Proof.** Failure of degeneracy gives an induced subtournament of minimum indegree at least $k+1$. By minimality it is the whole tournament. In $T-u$, some surviving vertex has indegree at most $k$. Its whole-tournament indegree must have been exactly $k+1$, and the lost arc was from $u$. This proves the second condition and supplies a critical vertex (compare [1, Lemma 2.1] and the out-degree analogue [2, Lemma 3.2]). The last condition follows by heredity and properness.

Conversely (the new sufficiency direction), delete an arbitrary $u$. If $u\in S$, designate $u$ as the initial missing critical vertex (root); otherwise peel a critical out-neighbor of $u$ and take it as the root. Whenever a critical vertex is missing, each of its not-yet-deleted critical out-neighbors has indegree at most $k$ and can be peeled. Ordering the vertices of $S$ reachable from the root by their shortest directed-path distance from the root inside $S$ (each vertex at positive distance has an in-neighbor at one smaller distance, while any already-absent vertex at distance zero is simply skipped), every vertex of $C$ is peeled in turn. What remains is an induced subtournament of $T-C$ and so peels completely. Every one-vertex deletion, hence every proper induced subtournament, is degenerate. The original tournament is not. $\square$

The theorem replaces *all* deletion tests by one peeling order after deleting a canonically identifiable component. In particular it has the following generative form, which uses no unknown forbidden family. Choose a nonempty tournament $A$ on $S$, with each vertex having a critical-side out-neighbor (that is, positive outdegree in $A$), and a tournament $H$ on disjoint $R$, which may be empty. Assign to each $r\in R$ a **nonempty** subset $B_r\subseteq S$. Orient $r\to v$ precisely when $v\in B_r$. Keep the data if:
- each $v\in S$ belongs to exactly $k+1-d^-_A(v)$ of the $B_r$;
- $d^-_H(r)+|S|-|B_r|\ge k+2$ for every $r$;
- on $(S\setminus C)\cup R$ there is an order in which each vertex has at most $k$ in-neighbors later in the order. Here $C$ is the last strong component of $A$.

These are precisely the members of $\mathcal F_k$. Indeed, the first two degree conditions make $S$ the **actual** critical set; the rest are exactly Theorem 1. When $A$ is strong the order condition is simply degeneracy of $H$. Two accepted data sets describe isomorphic tournaments exactly when isomorphisms on the two parts preserve the incidence subsets: the parts are determined by degrees. Thus even when the parts have nontrivial automorphisms this description specifies which outputs must be identified.

## 3. Size, equality and every intermediate order

Write $s=|S|$ and $f(s)=(k+2)s-\binom{s}{2}$. The average indegree is $(n-1)/2$, giving $n\ge2k+3$. Every member at that order is $(k+1)$-regular; conversely every such regular tournament belongs to $\mathcal F_k$, since on at most $2k+2$ vertices some vertex has indegree at most $k$. The cyclic tournament on $2k+3$ vertices, each beating its next $k+1$ cyclic successors, witnesses existence.

Counting the arcs entering $S$ from $R$ gives
$$|R|\le (k+1)s-\binom{s}{2},\qquad n\le f(s).$$
The discrete difference $f(s+1)-f(s)=k+2-s$ shows that only $s=k+2,k+3$ maximize $f$, with $M=\binom{k+3}{2}$. This is the known size estimate [1, Lemma 2.1; 2, Thm. 3.3, Cor. 3.4], since $(2k+5)^2=8M+1$.

**Theorem 2 (all maximum-order obstructions).** Choose $s\in\{k+2,k+3\}$ and a tournament $A$ on $s$ vertices having no sink and maximum indegree at most $k+1$. Give $v\in S$ a fiber of $k+1-d^-_A(v)$ vertices of $R$. Each member of a fiber beats its owner and loses to all other vertices in $S$. Choose a tournament $H$ on $R$. The complete, nonredundant-in-critical-parts conditions are:
- if $s=k+2$, $H$ has minimum indegree at least one; for $s=k+3$ no additional degree restriction is needed;
- the tournament obtained by deleting the last strong component of $A$ has a $k$-peeling order.

Exactly these data, identified by part isomorphisms preserving ownership, give the obstructions of order $M$. In particular $H$ must be $k$-in-degenerate. When $A$ is strong this is all the peeling condition says; otherwise degeneracy of $H$ alone need not suffice.

**Proof.** Equality forces both $s$ to maximize $f$ and every vertex of $R$ to send exactly one arc into $S$. The fiber sizes follow. From Theorem 1 each vertex in $S$ has positive outdegree in $A$, and each vertex $r\in R$ must have total indegree $s-1+d^-_H(r)\ge k+2$. These are precisely the stated constraints. Conversely the fiber sum gives $n=f(s)=M$, the declared $S$ really is the degree class $k+1$, and Theorem 1 applies. $\square$

**Examples and cautions.** A strong tournament of each order $s\ge3$ exists: take a directed Hamilton cycle and orient the remaining pairs arbitrarily. For $s=k+3$ such a tournament has maximum indegree at most $s-2=k+1$. Take it for $A$ and take transitive $H$. This attains $M$ for every $k$. For $s=k+2$, choose strong $A$ and a directed Hamilton cycle completed on $|R|=(k+1)(k+2)/2\ge3$ vertices by orienting all pairs in forward linear order except for the arc from last to first. This $H$ has positive minimum indegree and is 1-in-degenerate: in any induced set the first vertex has at most one later in-neighbor.

There are nonstrong **actual** critical sets at maximum order for every $k$. For $s=k+3$, take a single source $x$ dominating a strong $(s-1)$-vertex tournament, and transitive $H$. The kernel deletion leaves only $x$ and $H$. Peeling $H$ in its transitive order costs each vertex at most one incoming arc from $x$, so the deletion is $k$-in-degenerate. In contrast a transitive $H$ used with a strong seed of size $k+2$ has a source which is itself critical in the final graph. The seed still yields an obstruction but is *not* its degree-defined critical set.

For a nonstrong example where the kernel condition fails, take $k=2$, $A=x\to C_3$ and $|R|=6$. Start with a cyclic regular tournament on $\{x\}\cup R$. The three vertices beating $x$ are its fiber; assign the other three singly to the three cycle vertices. Retain the six-vertex tournament on $R$ and orient all cross arcs by the fiber rule. Then $S=V(A)$ is the actual critical set, $H$ is automatically 2-in-degenerate, and all capacities are satisfied, but deletion of $C_3$ leaves the regular seven-vertex obstruction. The ten-vertex tournament is not minimal.

Here is a convenient construction lemma which does not require the seed to be the whole critical set. If $A$ is strong, each of its vertices has total indegree $k+1$, each $r$ sends an arc into $A$ and has total indegree at least $k+1$, and $H$ is $k$-in-degenerate, then the result is minimal. A deletion reaches and removes all of $A$ by the path argument in Theorem 1, and the remainder peels. In particular a regular $(2k+1)$-vertex seed with one private attacker per seed vertex accepts *every* tournament on the $2k+1$ attackers: every induced subtournament of $H$ has average indegree at most $k$. It yields $4k+2$ vertices but is not maximum for $k\ge3$.

**Theorem 3 (no gaps).** Every integer $2k+3\le n\le M$ occurs.

**Proof.** Start with a cyclic regular seed on $s=2k+1$. Each seed vertex must be hit once. Partition the seed into two bins of sizes $k,k+1$ and use one vertex of $R$ per bin, beating its bin. Order $R$ transitively with the first bin first. Split bins into nonempty pieces in place, one split at a time, until all are singletons. The first vertex of $R$ beats at most $k$ seed vertices so has indegree at least $k+1$; later vertices beat at most $k+1$ and receive at least one earlier arc. The construction lemma gives all orders $2k+3$ through $4k+2=f(2k+1)$.

If $k\ge3$, for each $s=k+3,\ldots,2k$ choose a balanced strong seed of order $s$ (indegrees floor or ceiling of $(s-1)/2$). For odd $s$ use the cyclic tournament; for even $s$ delete a vertex of the cyclic tournament of order $s+1$. It still contains the directed cycle through the surviving vertices in cyclic order (one step skips the deleted vertex). Each seed vertex has positive fiber size since its indegree is at most $k$. First assign disjoint private fibers of sizes $k+1-d^-_A(v)$ to each $v\in S$ (giving $f(s)$ vertices in total). Next choose $m$ disjoint pairs of distinct seed owners and replace one private attacker from each of the two fibers by one joint attacker. This is possible for $0\le m\le s-k-2$, since $2(s-k-2)\le s$. Make the remaining $R$ transitive. An attacker receives at least $s-2\ge k+1$ seed arcs, while seed indegrees are unchanged. The resulting orders $f(s)-m$ cover the entire interval $[f(s+1),f(s)]$. These intervals join the first construction to $f(k+3)=M$. For $k=1,2$, the first construction already reaches $M$. $\square$

## 4. How many types are there?

Let $m=M-(k+3)$, $b=\lfloor m/2\rfloor$, and $L=\sum_{j=0}^k\binom Mj$. Explicit bounds are
$$\frac{\binom{m-b}{k}^{b}}{M!}\ \le\ |\mathcal F_k|\ \le\ M\,2^{M-1}L^{M-1}.$$
For the lower bound, fix one strong seed of size $k+3$ and its fibers. Order $R$ and direct every pair forward except as follows: for each of the first $b$ vertices choose exactly $k$ distinct in-neighbors among the last $m-b$ and reverse those arcs. The resulting $H$ has the displayed order as a $k$-peeling order. Independent choices produce distinct labeled tournaments, with at most $M!$ labelings of any type. For the upper bound distinguish one vertex of an obstruction; order its deletion by a peeling order. On fixed ordered positions the arcs at the distinguished vertex take at most $2^{M-1}$ choices, and each remaining vertex chooses at most $k$ incoming arcs from later positions, in at most $L$ ways. Every isomorphism type has such an encoding; sum over at most $M$ possible vertex counts. As $m=\Theta(k^2)$, $\binom{m-b}{k}\ge((m-b)/k)^k$ and $\log(M!)=O(k^2\log k)$, while $L\le(k+1)M^k$. Thus $\log|\mathcal F_k|=\Theta(k^3\log k)$.

## 5. The complete two-sided-by-reversal census at parameter two

“Strong” and “split” below describe the actual critical subtournament $T[S]$, not $T$ itself. Entries omitted are zero. The $k=1$ rows reproduce the known six-class classification of Evangelista, Fan, Vitorino and Xing ([1, §2]; [2, Appendix A, Figs. 22–23]); the $k=2$ rows give the new complete classification of $\mathcal F_2$ (**13,707** isomorphism classes).

| $k$ | $n$ | $s$ | Split | Strong | Total |
|---:|---:|---:|---:|---:|---:|
|1|5|5|0|1|1|
|1|6|3|0|2|2|
|1|6|4|1|2|3|
|2|7|7|0|3|3|
|2|8|4|8|40|48|
|2|8|5|7|113|120|
|2|8|6|0|30|30|
|2|9|3|0|224|224|
|2|9|4|322|1560|1882|
|2|9|5|94|924|1018|
|2|9|6|2|48|50|
|2|10|4|1494|6656|8150|
|2|10|5|262|1920|2182|

**Enumeration and certificate.** The accompanying stand-alone Python verifier implements the following finite enumeration, with an option to print one representative per isomorphism class. It does not need tournament catalogs or graph-isomorphism libraries.

1. Generate representatives of tournaments on at most six vertices by one-vertex extension with each possible neighborhood. Canonicalize by sorting vertices by indegree and minimizing the upper-triangular bit string over all permutations within equal-degree blocks. This key is complete: any isomorphism sends each block to the corresponding block, and identical relabeled triangles of bits define identical tournaments. The automorphisms are found by the same block permutations. At minimum order generate regular tournaments by deleting one vertex: the degrees of the rest must be $k$ or $k+1$, and they force every reinserted arc. Deduplicate by the same key. A regular tournament is strong, since a proper source component would have average indegree strictly less than the common degree.
2. For each feasible $s$ enumerate $A$. A sink in $A$ rules it out; thus $s\ge3$. Encode each nonempty attacker neighborhood by its incidence bitmask, and enumerate all sorted tuples of these masks with prescribed counts $k+1-d_A^-(v)$ in the coordinate positions. Each tuple represents all choices modulo permutation of the unnamed attackers. Keep the least sorted tuple in its orbit under $\operatorname{Aut}(A)$.
3. For one retained tuple, take the permutations of $R$ induced by all seed automorphisms preserving the mask multiset, together with **all** bijections of equal-mask fibers. More explicitly, for each seed automorphism $p$ use every permutation $q$ satisfying $p(B_r)=B_{q(r)}$. These $q$ form exactly the group on attacker labels preserving the partially specified tournament up to a compatible seed relabeling. Enumerate the upper-triangular incidence words of $H$, rejecting words already visited in an orbit. A representative is retained just when its critical-set degrees are exact and the kernel deletion peels.
4. Theorem 1 and the fact that an isomorphism preserves $S$ prove both completeness and absence of duplicates, including when a designated seed would otherwise grow by a vertex. At these parameters every possible $H$ in the enumeration has order at most $2k+2$, hence is automatically $k$-in-degenerate; this shortcut is used only for strong $A$. The verifier also tests all vertex deletions independently on every exact-degree, orbit-representative candidate. For example, to emit all ten-vertex representatives run `python3 -B -S verify_spirkl_2611_36340_k_indegenerate.py --list 2 10`. Each line is $s$, component type, then bits for $(0,1),(0,2),\ldots,(n-2,n-1)$ in row-major order, with 1 for a forward arc.

As a separate calculation, nauty 2.9.3's general-purpose `gentourng` was run without degree, connectedness, or obstruction pruning. For orders 5 through 10 it generated respectively 12, 56, 456, 6,880, 191,536 and 9,733,056 representatives. A separate integer implementation tested the minimum degree and ordinary peeling after every vertex deletion, then inspected every critical cut for strong connectivity. It reproduced every entry of the table. Neither enumeration is a formal proof-assistant certification.

Finally, reversal bijects $\mathcal F_k$ onto the obstructions to $k$-out-degeneracy. The table is a count for **each direction separately**, not a claim that their union has twice this size. The conjecture near the end of [1] concerns a *single ordered backedge graph* on at least three vertices and an infinite obstruction set across all vertex orderings. It has different quantifiers and is neither proved nor disproved here.

## References

1. M. Rundström, S. Spirkl, D. Vitorino and Y. Xing, [Excluded Subtournaments for Matching Tournaments](https://arxiv.org/abs/2611.36340v1), arXiv:2611.36340v1 (2026), §2 (Lemma 2.1 and question following the one-sided degeneracy corollary; citing earlier joint work of Evangelista, Fan, Vitorino and Xing for $k=1$).
2. Y. Xing, [Excluded Structures for Pinch-graphic Matroids and Tournaments](https://uwspace.uwaterloo.ca/items/e3985ad0-6817-449b-9116-b8c2d04a517b), Master's thesis, University of Waterloo (2026), §3.1 (Lemma 3.2, Theorem 3.3, Corollary 3.4) and Appendix A (pp. 53–54, Figs. 22–23).
3. B. D. McKay and A. Piperno, [nauty and Traces](https://users.cecs.anu.edu.au/~bdm/nauty/), version 2.9.3; the independent check uses the tournament generator.

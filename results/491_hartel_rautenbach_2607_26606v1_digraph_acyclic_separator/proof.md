# An arc bound for digraphs without acyclic separators

## Abstract

Every strongly connected digraph on at least three vertices in which no
acyclic vertex set separates two surviving vertices has at least three
times its order minus three arcs. This proves Conjecture 1 of Hartel and
Rautenbach. The bound is sharp at every order. The proof reduces a sparse
digraph by one vertex, either by identifying the ends of a single arc or
by shortcutting through a vertex. When neither reduction saves three
arcs, an excess-outdegree count pays for every vertex of indegree two.

## The statement

All digraphs are finite and loopless, with at most one arc in each
direction between a pair of distinct vertices. A digon is a pair of
opposite arcs. A vertex set is acyclic if it induces no directed cycle;
in particular, a digon is a cycle. A digraph is strong if all ordered
pairs of vertices are joined by directed paths. Call a digraph robust if
deleting any acyclic vertex set leaves a strong digraph whenever at least
two vertices remain. Taking the empty deletion shows that a robust
digraph of order at least two is strong. Thus robustness is precisely the
hypothesis of Conjecture 1 of Hartel and Rautenbach [1].

**Theorem.** A robust digraph of order $n\ge 3$ has at least $3n-3$ arcs.
For every such $n$ equality is attained.

The distinction between all acyclic separators and just acyclic
neighborhoods matters here. The proof will delete a whole independent
set together with one more vertex, not just a neighborhood.

In the symmetric case, acyclic sets are exactly independent sets of the
underlying graph. The theorem of Chen and Yu [2] on independent cuts
therefore gives the stronger bound $m\ge 4n-6$ in that case. For general
neighborhood-cyclic digraphs, Hartel and Rautenbach [1, Theorems 2 and 3]
prove $m\ge 7n/3$ under strong connectivity for $n\ge 5$, and $m\ge 8n/3$
under strong 2-connectivity for $n\ge 9$. Here we use the restriction on
all acyclic separators, not just on neighborhoods.

## Two reductions

For a single arc $u\to v$ (one whose reverse is absent), identify $u$
and $v$, discarding loops and coalescing parallel arcs. The number of
arcs lost is
$$
 1+|N^+(u)\cap N^+(v)|+|N^-(u)\cap N^-(v)|.
$$
Indeed, apart from the single internal arc, a duplication occurs
precisely at a common successor or a common predecessor, once for each
direction separately.

Alternatively, bypass a vertex $v$: delete it and insert each missing
nonloop arc $a\to b$ with $a\in N^-(v)$ and $b\in N^+(v)$. If $s$
such arcs are inserted, the loss is $d^-(v)+d^+(v)-s$.

**Lemma 1.** Both operations preserve robustness.

*Proof.* For identification, let $S$ be acyclic in the quotient and take
its full preimage $W$. If a cycle in $W$ visits two different fibers,
its projection, after removal of stationary steps, is a nonempty closed
directed walk in $S$, which contains a cycle. A cycle lying in one fiber
is impossible since every fiber is acyclic. Thus $W$ is acyclic. If
two or more vertices survive in the quotient, the strong digraph left
by deleting $W$ projects to a strong digraph spanning the survivors.

For bypassing, any acyclic set in the new digraph is also acyclic in
the old one: all old arcs induced on the set were retained. Between
two surviving vertices
of the new digraph take a simple path in the old digraph after deletion
of the set. If the path uses $v$, replace the two arcs through it by the
corresponding shortcut. This gives the desired reachability. $\square$

Call a digraph reduced if neither operation loses at least three arcs.
This definition is invariant under reversing all arcs.

## Counting the reduced case

If $D$ is robust and has order at least three, both neighborhoods of
every vertex $v$ contain cycles. If its out-neighborhood omits another
vertex besides $v$, deleting it prevents $v$ from reaching that other
vertex. If it contains all other vertices, it induces the strong
digraph $D-v$ on at least two vertices, and so contains a cycle.
The in-neighborhood assertion follows by reversal. In particular, all
in- and outdegrees are at least two.

**Lemma 2.** If $D$ is reduced and robust and has order at least four,
then
$$
 \sum_{u\in V(D)}\max\{d^+(u)-3,0\}
 \;\ge\; |\{v:d^-(v)=2\}|.
$$

*Proof.* The two predecessors of an indegree-two vertex form a digon.
If exactly one of them, say $a$, forms a digon with the vertex $v$, let
$b$ be the other. The single arc $b\to v$ has $a$ as both a common
predecessor and a common successor of its ends. Identifying its ends
loses at least three arcs, which is impossible. Consequently the
indegree-two vertices split into two sets: $X$, those incident with no
digon at all, and $T$, those forming a complete bidirected triangle
with their two predecessors.

The set $X$ has no internal arcs: every predecessor of a vertex of $X$
is incident with a digon, whereas no vertex of $X$ is. Moreover, if
$u\to z$ with $z\in X$, the other predecessor of $z$ is a common
predecessor of $u$ and $z$. The identification formula therefore gives
$$
 N^+(u)\cap N^+(z)=\varnothing.                         \tag{1}
$$
In particular, $z$ is a sink inside the out-neighborhood of $u$.
Writing $H=D-X$, we conclude that every vertex $u$ of $H$ has a cyclic
out-neighborhood in $H$: a cycle in its original out-neighborhood could
not have used any of the deleted sinks.

The digraph $H$ is strong and remains strong upon deletion of any one
vertex. Indeed $X$ is acyclic and so is $X\cup\{w\}$ for every
$w\notin X$: a cycle there would have to be a digon incident with $X$.
The order of $H$ is at least four. This is immediate for empty $X$;
otherwise each $z\in X$ has its two predecessors and at least two
successors in $H$, all successors different from the predecessors.

For each $z\in X$, at least one of its two predecessors has outdegree
at least three in $H$. Otherwise, if the predecessors are $a,b$, they
have outdegree two in $H$ since their out-neighborhoods there are cyclic.
Write $N_H^+(a)=\{b,c\}$. Cyclicity gives a digon $bc$; hence
$N_H^+(b)=\{a,c\}$. In $H-c$ the pair $a,b$ has no exit to the
nonempty remainder, contrary to strong connectivity. Assign $z$ to
one predecessor with $H$-outdegree at least three.

We need a further unit at each vertex $v\in T$. Write $a,b$ for its
predecessors and $P=N^+(v)\setminus\{a,b\}$. Bypassing $v$ removes
$4+|P|$ arcs. All possible new arcs go from $a$ or $b$ into $P$, since
the digon $ab$ already exists. For each $z\in P\cap X$, the second
predecessor of $z$ must form a digon with $v$, and hence must be $a$
or $b$ (the only predecessors of $v$). At least one proposed shortcut
into each such $z$ therefore already exists. At most $2|P|-|P\cap X|$
arcs are inserted. The loss is at least $4-|P\setminus X|$; as $D$
is reduced, this is at most two. Thus
$$
 d_H^+(v)=2+|P\setminus X|\ge 4.                         \tag{2}
$$

Let $c(u)$ be the number of vertices assigned to $u$. It is at most
the number of arcs from $u$ into $X$. If $c(u)>0$, then $d_H^+(u)\ge3$,
so the outdegree excess of $u$ above three pays for all $c(u)$ units.
If $u\in T$, (2) leaves a further unit even after all its arcs into $X$
are paid for. No other vertex owes anything. Summing gives the claimed
inequality, since the assigned units count $X$ once and the further
units count $T$ once. $\square$

**Corollary.** A reduced robust digraph on $n\ge4$ vertices has at least
$3n$ arcs.

*Proof.* Write $L^+,L^-$ for the numbers of vertices of outdegree and
indegree two, and $E^+,E^-$ for the sums of positive outdegree and
indegree excesses above three. The lemma and its reversal give
$E^+\ge L^-$ and $E^-\ge L^+$. No degree is smaller than two, so
$$
 2(m-3n)=E^+ + E^- - L^+ - L^-\ge0.\qquad\square
$$

## Proof of the theorem and sharpness

At order three the minimum semidegree condition forces all six arcs.
For $n\ge4$, the corollary disposes of a reduced digraph. Otherwise a
reduction leaves a robust digraph on $n-1$ vertices and loses at least
three arcs. Induction yields $m\ge 3(n-1)-3+3=3n-3$.

For sharpness take a directed cycle on $n-1$ vertices (a digon when
$n=3$) and add a vertex joined in both directions to every cycle vertex,
as in [1]. If this vertex survives a deletion, it connects all surviving
vertices in both directions. If it belongs to an acyclic deletion, no
cycle vertex can belong to that deletion, and the whole directed cycle
survives. The arc count is $(n-1)+2(n-1)$.

As a necessary structure statement, every equality example above order
three reduces to another equality example, with a loss of exactly three
arcs, and hence has a chain of such reductions to the bidirected
triangle. This does not assert that the displayed examples exhaust the
equality class.

## References

[1] T. Hartel and D. Rautenbach, "Cyclic Neighborhoods in Digraphs,"
arXiv:2607.26606v1 (2026), Conjecture 1 and Theorems 2-3.
https://arxiv.org/abs/2607.26606v1

[2] G. Chen and X. Yu, "A note on fragile graphs," Discrete Mathematics
249 (2002), 41-43. https://doi.org/10.1016/S0012-365X(01)00226-6

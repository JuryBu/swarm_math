# Frames for the penultimacy axiom

**Abstract.** We characterize the Kripke frames of Wołoszyn’s penultimacy axiom without assuming transitivity. The local test uses only arrows at distance at most three: freeze a successor star or select a two-edge walk, and test the resulting undirected signed graph for balance. On transitive frames the answer reduces to two independent requirements: the loop-deleted relation is conversely well-founded, and each successor set has at most one path component. In fact, via a purely syntactic Hilbert derivation over $\mathsf{K4}$, the transitive logic coincides with classical weak Grzegorczyk logic extended by Shehtman’s local connectedness axiom $G_1$: $\mathsf{K4}+\Phi = \mathsf{Go}+G_1$. The full frame class is not elementary, even relative to transitive orders of bounded strict height with optional loops. Its local satisfiability relation is noncompact, ruling out strong Kripke completeness and canonicity without refuting ordinary Kripke completeness or the finite model property.

## The problem

Write $S_x=R[x]$ for the direct successors of $x$ in a nonempty Kripke frame $(W,R)$. We work in ZFC with full powerset valuations; the specific choice steps used on infinite frames are marked explicitly where they occur below. Put
$$
P(p)=p\land\Diamond\neg p\land\Box(\neg p\to\Box\neg p),\qquad
C(p)=\Diamond p\land\Diamond\neg p,
$$
and write $\Phi$ for $C(p)\to\Diamond(P(p)\lor P(\neg p))$. The logic in Wołoszyn’s Open Question 5 [W] is $L=\mathsf K+\Phi$, not $\mathsf{K4}+\Phi$. Wołoszyn proved $L\subsetneq\mathsf{Grz}$ and $\mathsf{S4}+\Phi=\mathsf{Grz}$. We ask which *frames* validate $L$. It suffices to test the displayed one-variable axiom under all valuations: uniform substitution takes truth sets of formulas as new valuations, and the normal rules preserve frame validity. This observation does not identify the theorems of $L$ with every validity of its frames.

## A graph test with no valuations

Fix $x$. For each pair of distinct $a,b\in S_x$, start an undirected multigraph on $W$ with one edge $ab$ of weight $1$. At *every* $y\in S_x$, make one of two choices independently:

* **Star.** Insert an edge $yz$ of weight $0$ for every $z\in S_y$.
* **Walk.** Choose $yRzRt$ and insert $yz,zt$ of weight $1$. One may require $y\ne z\ne t$; the return $t=y$ is allowed.

Repeated edges keep their weights. Neither $z$ nor $t$ must be in $S_x$. The weight of a finite walk is the sum of its edge weights modulo two. A graph is balanced if every finite closed walk has weight zero.

**Theorem 1 (arbitrary frames).** The axiom is valid at $x$ under every valuation if and only if **every graph just constructed contains a finite closed walk of weight one**. Thus the frame validates $L$ if and only if the test holds at every vertex. Equivalently, contract the connected components of the zero-weight edges of each graph; every resulting multigraph, retaining the unit edges, must contain an odd cycle (a loop counts). An empty collection of choices of $a,b$ satisfies the test.

*Proof.* In a two-colouring call a vertex active if it has an edge to the other colour. For a vertex $y$ of either colour, one of $P(p),P(\neg p)$ holds precisely if $y$ is active and no two-edge walk beginning there changes colour twice. Indeed the boxed implication is tested at every opposite-coloured successor, whose successors must then all have that opposite colour. There is no transitive-closure step in this observation.

Failure at $x$ gives different colours on two successors. At an inactive successor freeze its whole star. At each active successor simultaneously select a twice-changing walk (using the Axiom of Choice when infinitely many active successors exist): otherwise that successor would witness the consequent. The colour differences on all selected edges equal their weights, so telescoping makes every finite closed walk even in weight.

Conversely, given a balanced choice graph, pick a base vertex in each connected component (a separate application of Choice on infinite graphs with infinitely many components) and assign each vertex the weight of a finite path from its base. Any two such paths give the same parity, by reversing one and concatenating. These colours realize every edge weight; in particular $a,b$ differ. Each star choice is inactive and each walk choice has a twice-changing walk. No successor witnesses the consequent. Isolated vertices are unrestricted. This is the usual signed-graph balance argument [H]. The contraction version follows by joining representatives inside each zero component by finite zero paths. This proves both directions, also for infinite graphs. ∎

Only choices of **arrows** occur in this test, not choices of a truth set. It can be implemented by merging equalities between two copies of each vertex: weight $d$ on $uv$ equates $(u,i)$ with $(v,i\mathbin{\oplus}d)$ for $i=0,1$. A branch is inconsistent exactly when the copies of one vertex merge. The test is not claimed to be a first-order formula, a finite obstruction basis, or an efficient decision procedure for arbitrary infinite input.

**A useful special case.** Form the undirected star graph $H_x$ on $S_x\cup\bigcup_{y\in S_x}S_y$, using all edges $yz$ with $y\in S_x$ and $yRz$. Necessarily all of $S_x$ lies in one component when it is nonempty: take all star choices. Suppose further that (i) $R$ with its loops deleted is conversely well-founded on $S_x$, and (ii) every $z\notin S_x$ reached from $S_x$ has no successor different from itself. Then this necessary condition is sufficient. Indeed if $S_x$ is mixed, a path in $H_x$ between its colours contains a changing edge sourced in $S_x$. Pick a maximal such active source $y$ (no outgoing proper edge to another active source in $S_x$). A twice-changing walk from $y$ would have active middle vertex $z\ne y$; (ii) places it in $S_x$, a contradiction. This includes nontransitive branching frames: the diamond $xRa,xRb,aRt,bRt$ with *no* edge $xRt$ validates $L$. The common terminal $t$ connects the two stars although $S_x$ itself is discrete. Deleting $bRt$ destroys validity.

## Transitive frames

Say a set is path-connected when any two of its elements are connected by a finite path, allowing either orientation of an arrow, within the set. The empty case is vacuous. Write $D=R\setminus\{(w,w):w\in W\}$.

**Theorem 2.** A transitive frame validates $L$ precisely if

1. $D$ is conversely well-founded: each nonempty subset has an element with no $D$-successor in that subset;
2. each $S_x$, with its induced arrows, is path-connected.

Condition 1 amounts in ZFC to the conjunction of no nontrivial cluster and no infinite strictly ascending chain of distinct points. It is not a ban on self-loops. Condition 2 is precisely the local one-connectedness frame condition of Shehtman’s axiom $G_1$ as formulated in Goldblatt–Hodkinson [GH, §12, equation (12.4); see also §13 and references to Shehtman and Lucero-Bryan there].

*Proof.* Under transitivity $S_x$ is successor-closed, so $H_x$ reduces to the undirected graph of $S_x$. This proves necessity of condition 2. Conditions 1 and 2 imply validity by the special case following Theorem 1; equivalently, take a maximal active vertex on the mixed cone.

For necessity of condition 1 first suppose distinct $u,v$ are mutually accessible. Both have loops by transitivity. Give $u$ colour one and every other point colour zero. At $x=u$ the cone is mixed. A zero vertex that sees $u$ has a twice-changing walk through $u$ to $v$; any other zero vertex is inactive. The vertex $u$ changes twice via $v,u$. Thus the axiom fails.

With mutual pairs excluded, $D$ is a strict partial order. If it is not conversely well-founded, Dependent Choice (a third, weaker choice principle, distinct from the simultaneous witness and component-base selections in Theorem 1) produces distinct $c_0Dc_1D\cdots$. Colour the odd $c_i$ one and all other vertices zero. At $x=c_0$ both colours occur. A zero vertex seeing an odd $c_i$ has the twice-changing walk to $c_i,c_{i+1}$. Each odd $c_i$ has its walk to $c_{i+1},c_{i+2}$. All other zero vertices are inactive. Extra vertices above or beside the chain cannot create a penultimate successor. ∎

On reflexive transitive frames every $S_x$ is connected through $x$. Hence this is exactly the classical class for $\mathsf{Grz}$, the Noetherian partial orders (with the strict part used for Noetherianity). The reflexive case is already a consequence of [W] and classical correspondence; the qualification about choice matters [J], where Jeřábek’s pure-ZF equivalence concerns classical $\mathsf{Grz}$ rather than the nontransitive logic $L$. On transitive irreflexive frames the answer is the $\mathsf{GL}$ frame condition *plus* successor-connectedness. A strict fork with two terminal leaves validates $\mathsf{GL}$ and the usual weak Grzegorczyk logic, but fails $\Phi$; making only the root reflexive repairs it. A reflexive singleton validates $\Phi$ but not the Löb axiom. Thus $L$ and $\mathsf{GL}$ are incomparable. A loop-free directed two-cycle validates $\Phi$ vacuously (outdegree one) and is not transitive. Its transitive closure is the full two-point cluster and fails $\Phi$. No bound on strict height by a single natural number is required. Over unaugmented $\mathsf K$ the two logics $L$ and classical weak Grzegorczyk logic are also incomparable: the latter includes transitivity and admits the strict fork.

## A syntactic decomposition of the transitive logic

Write $\Diamond^+ B = B \lor \Diamond B$, $\Box^+ B = B \land \Box B$, and $A(p)=(p\land\Diamond\neg p)\lor(\neg p\land\Diamond p)$. By direct propositional distribution (splitting on $p$ vs $\neg p$),
$$
\Diamond^+ p \land \Diamond^+ \neg p \;=\; (p \lor \Diamond p)\land(\neg p \lor \Diamond\neg p) \;\leftrightarrow\; (p \land \Diamond\neg p)\lor(\neg p \land \Diamond p) \;=\; A(p)
$$
already in classical propositional logic (hence in $\mathsf{K}$). Consequently, the formula $U := C(p) \to \Diamond A(p)$ is formula-for-formula equivalent in $\mathsf{K}$ to Shehtman’s connectedness axiom
$$
G_1 \;:\; (\Diamond p \land \Diamond \neg p) \to \Diamond(\Diamond^+ p \land \Diamond^+ \neg p)
$$
recorded in Goldblatt–Hodkinson [GH, §12, equation (12.4)]. We credit the $G_1$ component entirely to Shehtman and [GH]; our result is the exact normal-logic decomposition of $\mathsf{K4}+\Phi$ into classical $\mathsf{Go}$ and $G_1$.

**Theorem 3.** As normal modal logics,
$$
\mathsf{K4}+\Phi=\mathsf{Go}+G_1\ (=\mathsf{Go}+U),
$$
where $\mathsf{Go}$ is classical weak Grzegorczyk logic, not $L$.

*Proof.* We give a purely syntactic Hilbert derivation over $\mathsf{K4}$ (using only propositional calculus, $\mathsf{K}$-distribution, necessitation of theorems, duality, and axiom $\mathsf{4}$), avoiding any appeal to Kripke completeness of the base logic. Let $B^+$ denote the reflexivization translation ($\Box B$ translates to $B^+\land\Box B^+$, $\Diamond B$ to $B^+\lor\Diamond B^+$). Write $Q = P(p)\lor P(\neg p)$ and $C^+ = \Diamond^+ p \land \Diamond^+ \neg p$.

First, for either literal $l\in\{p,\neg p\}$, $P(l)^+\leftrightarrow P(l)$ is a theorem of $\mathsf{K}$: in propositional logic $l\land(l\lor\Diamond\neg l)$ reduces to $l$, while $l\land(\neg l\lor\Diamond\neg l)\leftrightarrow l\land\Diamond\neg l$, $\neg l\to(\neg l\land\Box\neg l)\leftrightarrow(\neg l\to\Box\neg l)$, and the outer conjunct $(\neg l\to\Box^+\neg l)$ of $\Box^+(\neg l\to\Box^+\neg l)$ is tautologically implied by $l$. Hence $Q^+\leftrightarrow Q$ in $\mathsf{K}$.

Second, we derive the three $\mathsf{K4}$-theorems
$$
\Phi\to U,\qquad \Phi\to\Phi^+,\qquad (U\land\Box\Phi^+)\to\Phi.
$$
Since $Q\to A(p)$ is a tautology, $\mathsf{K}$-monotonicity gives $\Phi\to U$. For $\Phi\to\Phi^+$, note $\Phi^+ \leftrightarrow (C^+\to\Diamond^+ Q)$ by $Q^+\leftrightarrow Q$. Under $C$, $\Phi$ yields $\Diamond Q$ and hence $\Diamond^+ Q$. Under $C^+\land\neg C$, propositional decomposition gives a literal $l\in\{p,\neg p\}$ satisfying $l\land\neg\Diamond l\land\Diamond\neg l$, i.e. $l\land\Box\neg l\land\Diamond\neg l$; by axiom $\mathsf{4}$, $\Box\neg l\to\Box\Box\neg l$, hence $\Box(\neg l\to\Box\neg l)$, giving $P(l)$ and therefore $Q$ and $\Diamond^+ Q$. Combining both cases proves $\Phi\to\Phi^+$ in $\mathsf{K4}$. For the third formula, assume $U\land\Box\Phi^+\land C$: from $U$ and $C$ we get $\Diamond A(p)$, i.e. $\Diamond C^+$ by the $\mathsf{K}$-equivalence $A(p)\leftrightarrow C^+$. From $\Box\Phi^+\land\Diamond C^+$ and the $\mathsf{K}$-theorem $\Box B\land\Diamond D\to\Diamond(B\land D)$, we obtain $\Diamond(\Phi^+\land C^+)$ and thus $\Diamond(Q\lor\Diamond Q)$, which reduces to $\Diamond Q$ by the dual of axiom $\mathsf{4}$. Whenever $\Phi^+$ is a theorem of a normal extension, necessitation supplies $\Box\Phi^+$, so $\mathsf{K4}+\Phi = \mathsf{K4}+U+\Phi^+$.

Third, the Hilbert equivalence $\mathsf{S4}+\Phi = \mathsf{S4}+G$ of [W], where $G=\Box(\Box(p\to\Box p)\to p)\to p$, translates syntactically to $\mathsf{K4}+\Phi^+ = \mathsf{K4}+G^+$: indeed, the translation of $\mathsf{T}$ ($\Box^+ B\to B$) is a propositional projection, the translation of $\mathsf{4}$ follows from $\Box B\to\Box\Box B$ and conjunction distribution, the translation of $\mathsf{K}$ holds in $\mathsf{K}$, translation commutes with uniform substitution and preserves modus ponens, and if $B^+$ is a theorem then necessitation and conjunction derive $\Box^+ B^+$. Thus $\Phi^+$ and $G^+$ are interderivable axioms over $\mathsf{K4}$.

Finally, set $H=\neg p\land\Box(p\to\Box p)$. Then $G^+$ simplifies propositionally to $g := p\lor H\lor\Diamond H$, while the standard $\mathsf{Go}$ axiom over $\mathsf{K4}$ [L, Lemma 2.1 and Theorem 2.2; GR] simplifies to $h := \Box p\lor\Diamond H$ (i.e. $\Box(\Box(p\to\Box p)\to p)\to\Box p$). Notice that we use $\Box g$ (obtained by necessitation when $g$ is a theorem) rather than bare $g$: from $\Box g\land\Diamond\neg p$ we get $\Diamond(g\land\neg p)$, hence $\Diamond(H\lor\Diamond H)$, and axiom $\mathsf{4}$ yields $\Diamond H$, proving $\Box g\to h$ in $\mathsf{K4}$. Conversely, if $\neg p\land\Box p$ then axiom $\mathsf{4}$ gives $\Box\Box p$, hence $\Box(p\to\Box p)$ and $H$; if $\neg\Box p$, then $h$ yields $\Diamond H$. Thus $h\to g$ in $\mathsf{K4}$. Necessitating theorems completes the mutual Hilbert inclusion $\mathsf{K4}+G^+ = \mathsf{Go}$, and therefore $\mathsf{K4}+\Phi = \mathsf{Go}+G_1$. ∎

## Two obstructions to elementarity

**Corollary 4.** No first-order theory in the frame relation defines the class of $L$-frames, even relatively to transitive frames, or relatively to reflexive transitive frames.

*Proof.* Otherwise add to a purported theory the axioms of a reflexive linear order and constants $c_i$ with $c_iRc_{i+1}$ and $c_i\ne c_{i+1}$ for $i<\omega$. Any finite subset is realized in a sufficiently long finite reflexive chain, valid by Theorem 2. Compactness gives a reflexive linear order in the class with an infinite strictly increasing chain, contradicting Theorem 2. The same proof works with strict linear orders for the irreflexive transitive restriction. ∎

There is a second obstruction that does not rely on long ascending chains. For $m\ge1$ take an irreflexive root $r$ seeing all $v_0,\ldots,v_m$. Loop each $v_i$ and direct the edges of the path $v_0,\ldots,v_m$ from every even endpoint to its odd neighbour. There are no other arrows. The relation is transitive and antisymmetric, and any strict chain has at most two edges (three levels). Every successor cone is connected: at the root it is the path and at any other point it contains that point. Hence every such frame validates $L$.

**Corollary 5.** Even relative to transitive antisymmetric frames with no three consecutive proper edges, the $L$-frames are not elementary.

*Proof.* Name a root and two distinct successors, and for each $k$ forbid a path of length at most $k$ between the named successors inside the root's successor set, with either direction allowed at each edge. These are first-order sentences for each fixed $k$. With the elementary background conditions and any purported relative defining theory, each finite fragment is realized by a sufficiently long finite path frame as above, using its endpoints. The full theory yields a disconnected successor set by compactness, contrary to Theorem 2. ∎

## Strong completeness

**Theorem 6.** Local satisfiability over the class of all frames validating $\Phi$ is noncompact. In particular $\mathsf K+\Phi$ is not strongly complete for any sound class of ordinary Kripke frames. The same conclusion holds for $\mathsf{K4}+\Phi$; in the transitive case it also follows from Theorem 3 and Litak’s infinite-depth result [L, Theorem 2.9].

*Proof.* Use distinct variables $a,b,d_0,d_1,\ldots$. At one world require
$$
\Diamond a,\quad\Diamond b,\quad\Box(a\to d_0),
$$
and, for each $i\ge0$, require
$$
\Box(b\to\neg d_i),\qquad
\Box(d_i\to\Box d_{i+1}),\qquad
\Box(\Diamond d_i\to d_{i+1}).
$$
In any model of all these formulas choose an $a$-successor and a $b$-successor. Each step of an undirected path in $H_x$ propagates $d_i$ to $d_{i+1}$: in the forward direction use the second boxed clause at the source of the arrow, and in reverse use the third at the source. That source is a direct successor of $x$ by definition of $H_x$, even if the other endpoint is not. A path of length $k$ would force $d_k$ at the $b$-successor, which is impossible. The all-star necessity following Theorem 1 therefore rules out such a model on every $L$-frame.

For any finite subset, take the preceding finite path frame with its path longer than every index appearing. Mark the endpoints by $a,b$, respectively, and let $d_i$ hold at precisely the path vertices at distance at most $i$ from the first endpoint. All required propagation clauses hold, and the second endpoint is outside every forbidden ball. Consequently every finite subset is satisfiable even on a transitive $L$-frame. A finitary proof of a contradiction would use only such a subset, so the full theory is syntactically consistent in each of the two logics, yet unsatisfiable on any of their sound frames. ∎

In particular the ordinary canonical frame of either logic is not a validating frame: the Lindenbaum construction and truth lemma realize the consistent set just exhibited in the canonical model. Ordinary Kripke completeness and the finite model property for the unrestricted logic are not settled here. Neither is refuted by Theorem 6: the distinction is between a single formula and an infinite family of premises. The known finite model property of classical weak Grzegorczyk logic [L] cannot simply be passed to an extension by $G_1$.

## Finite checks

The proofs are independent of enumeration. As a check, the following counts allow loops and distinguish vertex labels. The last column counts frames satisfying both the transitivity condition and the axiom.

| Vertices | Relations | Valid | Transitive | Both |
|---:|---:|---:|---:|---:|
| 1 | 2 | 2 | 2 | 2 |
| 2 | 16 | 13 | 13 | 12 |
| 3 | 512 | 216 | 171 | 140 |
| 4 | 65,536 | 7,505 | 3,994 | 2,824 |
| 5 | 33,554,432 | 486,366 | 154,303 | 92,392 |

All valuations were evaluated in parallel as bits of a truth table. The signed test independently explored edge choices using parity-component mergers. At orders up to four each labelled relation was tested directly; at order five all 291,968 isomorphism classes were tested, weighting by the number of distinct labelled images under the full symmetric group. Pointed validity was compared at every vertex of each tested relation, not merely counted in aggregate.

## References

[W] W. A. Wołoszyn, *Grzegorczyk Logic Unlocked*, §2, Theorem 1, Observation 4 and Question 5, [arXiv:2505.09836v2](https://arxiv.org/html/2505.09836v2#S2).

[H] F. Harary, *On the notion of balance of a signed graph*, Michigan Mathematical Journal **2** (1953), 143–146. [DOI](https://doi.org/10.1307/mmj/1028989917).

[J] E. Jeřábek, *A note on Grzegorczyk’s logic*, Mathematical Logic Quarterly **50** (2004), 295–296. [Author’s text](https://users.math.cas.cz/~jerabek/papers/grz.pdf).

[L] T. Litak, *Acyclic modal logic: an exercise in irreflexivization*, §§1–2, especially Lemma 2.1 and Theorems 2.2, 2.3, 2.9. [Author’s text](https://www.jaist.ac.jp/jinzai/Paper18/mlg06_proceedings.pdf).

[GR] R. Goré and R. Ramanayake, *Cut-elimination for weak Grzegorczyk logic Go*, §1. [Author’s text](https://users.cecs.anu.edu.au/~rpg/Publications/Provability-Logics/cut-elimination-go.pdf).

[GH] R. Goldblatt and I. Hodkinson, *The finite model property for logics with the tangle modality*, Studia Logica **106** (2018), 131–166, especially §12 equation (12.4) and §13. [DOI](https://doi.org/10.1007/s11225-017-9732-1).

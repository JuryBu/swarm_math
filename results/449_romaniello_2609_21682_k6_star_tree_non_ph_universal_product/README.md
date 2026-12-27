# A Non-Pairing-Hamiltonian Graph Whose Product with Every Hamiltonian Graph of Order at Least Four Is Pairing-Hamiltonian (Romaniello `arXiv:2609.21682v1`, Question 4.1)

**Abstract.** Let $S = K_{1,4}$. The $30$-vertex graph $G = K_6 \square S$ is not pairing-Hamiltonian: a pairing internal to each clique would require eight distinct completion edges incident with the six vertices of the central clique. Nevertheless $G \square H$ is pairing-Hamiltonian for every Hamiltonian graph $H$ of order at least four, even of odd order. The same holds for $K_6 \square T$ whenever $T$ is any tree of maximum degree exactly four, giving infinitely many counterexamples. This resolves Romaniello's Question 4.1 [2, §4] in the negative. The proof uses the clique-strip theorem [1]; the required special case is proved in a self-contained appendix.

## 1. The Counterexample

All graphs are finite and simple. A *pairing* of a graph $X$ is a perfect matching of the complete graph on $V(X)$, not necessarily of $X$. A graph of even order at least four is *pairing-Hamiltonian* (PH) if each pairing $M$ admits a perfect matching $N$ in $X$, disjoint from $M$, such that $M \cup N$ is a single cycle. The Cartesian product $X \square Y$ has vertex set $V(X) \times V(Y)$; adjacent vertices agree in one coordinate and are adjacent in the other.

Two observations will be used. First, if $X$ contains a spanning PH subgraph, the same completion in that subgraph works in $X$. Second, a PH graph $H$ has a Hamiltonian cycle **in $H$**: complete an arbitrary pairing to obtain a perfect matching $F \subseteq E(H)$, then apply the PH property to $F$ itself.

**Theorem.** The $30$-vertex graph $G = K_6 \square K_{1,4}$ is not PH. For every Hamiltonian graph $H$ on $h \ge 4$ vertices, $G \square H$ is PH.

**Proof.** Write $0$ for the centre of the star and $1, 2, 3, 4$ for its leaves. At each star vertex $i$ the product contains a six-vertex clique $B_i$. Choose a pairing $M$ by taking any perfect matching independently in each $B_i$. Each leaf clique is a nonempty proper vertex set, so a spanning cycle must cross its cut a positive even number of times. No edge of $M$ crosses any of these four cuts. Every other edge crossing a leaf cut has just one endpoint in $B_0$ and lies in exactly one leaf cut. Thus any Hamiltonian completion would have at least eight such edges, with distinct endpoints in $B_0$ since the completion is a matching. There are only six vertices there. In fact, even this graph-internal $M$ has no completion.

Now fix a Hamiltonian cycle $C$ of $H$. In the central copy of $C$ in $K_{1,4} \square H$, choose four **distinct edges**, not necessarily independent, and assign one to each leaf. Traverse the central cycle in cyclic order. For each assigned edge $xy$, replace its traversal by the following detour: move from the central copy of $x$ to its copy at the assigned leaf, follow the entire path $C - xy$ in that leaf from $x$ to $y$, then move to the central copy of $y$. Every vertex of the central fibre occurs exactly once in the resulting cyclic sequence, and each detour inserts every vertex of one previously unused leaf fibre exactly once. This remains true when two assigned edges meet, in particular for $h = 4$. The sequence is a spanning cycle of length $5h$.

Reassociating coordinates now gives a spanning subgraph
$$
K_6 \square C_{5h} \ \subseteq\ K_6 \square (K_{1,4} \square H) \ \cong\ G \square H.
$$
The graph on the left is PH by the clique-cycle theorem of Alahmadi, Aldred, Alkenani, Hijazi, Solé, and Thomassen [1, Theorem 2]. Alternatively, delete one cycle edge in the second factor and apply the strip lemma below. Spanning monotonicity proves the assertion. $\square$

Romaniello [2, §4, Question 4.1] requires $H$ to be PH, a subclass of the graphs covered by the theorem. The conclusion concerns unrestricted completions; it does not contradict [2, Theorem 3.4], which requires the completion of every pairing to have prismatic support. The result makes no assertion that $30$ is the smallest possible order, and does not address [2, Question 4.2] (existence of girth-$\ge 5$ PH graphs).

The Hamiltonicity of a product of a tree of maximum degree at most $h$ with $C_h$ is classical [3, 4]. The next observation combines this fact with the pairing obstruction above.

**Corollary.** The same conclusions hold for $K_6 \square T$ whenever $T$ is a tree of maximum degree exactly four. In particular there are infinitely many such counterexamples.

**Proof.** At a vertex of degree four, the four components of the deleted-vertex tree give four disjoint branch cuts, all returning to its six-vertex clique. Each branch product $K_6 \square T_i$ has even order $6|V(T_i)|$, so choosing a perfect matching independently in each $K_6$-fibre gives a graph-internal pairing with the same port obstruction ($8 > 6$). For the positive assertion, assign the edges of $T$ four colours so that no two incident edges share a colour: root the tree and at each vertex give the edges to its children distinct colours other than the colour of its parent edge. Assign four distinct edges of a Hamiltonian cycle of $H$ to these colours. Starting with a copy of the cycle at the root, attach one new vertex of the tree at a time. At the parent, the cycle edge assigned to this attachment is still present because only edges of other colours at that parent have been used. Replace it by the detour through the child's untouched cycle as in the theorem. This gives a spanning cycle of $T \square H$, and the same six-clique strip finishes the proof. Subdividing a leaf edge arbitrarily often gives distinct orders. $\square$

## Appendix. The Six-Clique Strip

For completeness, here is the special case of [1, Theorem 3] used above, with the local choice made explicit. A *layer* means a $K_6$ at one vertex of the path.

**Strip lemma ([1, Theorem 3], $m = 6$).** For every $q \ge 1$, $K_6 \square P_q$ is PH. If a prescribed pairing $M$ is internal to the layers, the completion may be required to contain any specified edge $e$ of the last layer not in $M$.

**Proof.** Induct on $q$, proving the two assertions together. When $q = 1$, the three edges of the pairing may be oriented and placed in cyclic order, joining consecutive edges by edges of the clique. To force $e$, place the two pairs it joins consecutively and orient them so that the join is $e$.

First suppose that some pair runs between layers. Cut the path between consecutive layers so that a nonempty set of pairs crosses the cut. Each side contains an even number of vertices; hence the number of crossing pairs is even. Both pieces have fewer than $q$ layers. On the right retain the internal pairs and arbitrarily pair the right endpoints of the crossing pairs among themselves. Complete this auxiliary pairing by induction. Remove its auxiliary pairs from the resulting cycle. What remains is a disjoint union of paths covering the right side, since at least one auxiliary pair was removed. Their endpoints are exactly the former right endpoints of the crossing pairs. Append the corresponding two original crossing pairs to every path. The extended paths now pair up the left endpoints of the crossing pairs; distinct paths have disjoint ends and interiors. Compress each extended path into a temporary pair on the left. These pairs, together with the original pairs internal to the left, form a pairing there. Complete it by induction and expand all temporary pairs. The result is one spanning cycle; its edges other than the original pairing are exactly the completion edges used within the two strips. This case needs no prescribed last-layer edge.

It remains to consider a pairing internal to the layers. If no final edge is prescribed, choose any last-layer edge $e$ outside the pairing. Let $A, B, D$ be the three last-layer pairs, with $e$ joining $A$ to $B$. The endpoints of $A$ and $B$ not on $e$ form a two-element set $U$. There are four edges between $D$ and $U$. The matching in the penultimate layer, pulled to the last by corresponding labels, forbids at most two of these edges. Choose one of the others, $f$. The edges $A, B, D, e, f$ form a path on all six vertices: $e$ joins the first two pairs, and $f$ extends their path at its free end to the third. Close it in the clique. The resulting cycle contains $e$ and $f$, neither a pairing edge.

Let $f'$ be the copy of $f$ in the penultimate layer. It is not in that layer's pairing. By the strengthened induction hypothesis, complete the preceding strip using $f'$. Delete $f$ and $f'$ from the two cycles and join corresponding endpoints across the interface. Each cycle was opened into a path, so the two new edges produce one cycle. All original pairs and $e$ are preserved. This proves both assertions. $\square$

## Priority & Attribution Note

- **Scope & Separation from Question 4.2**: This record resolves **Question 4.1** of Romaniello [2, §4, p. 6] in the negative. We explicitly separate and exclude Question 4.2 (existence of girth-$\ge 5$ PH graphs), for which prior public constructions and asymptotic claims exist (including `emzeay/pairing-hamiltonian-proofs` commit `8bcb21f`, 2026-11-17; Moreno-Mejía and Jiménez-Hernández, Zenodo DOI `10.5281/zenodo.24526887` / concept `10.5281/zenodo.24526886`, 2026-11-25; and Talia on Project Diderot, 2026-11-27). Across the audited public sources no prior counterexample to Question 4.1 was found.
- **Credit for Classical Ingredients**: The clique-cycle and clique-strip PH theorems (including the prescribed last-layer edge for layer-internal pairings) are explicitly credited to Alahmadi et al. [1, Theorems 2 and 3]; the Hamiltonicity of $T \square C_h$ for $\Delta(T) \le h$ is credited to Batagelj and Pisanski [3] and Dimakopoulos, Palios, and Poulakidas [4, Corollary 1].
- **Independent Verification**: `verify_romaniello_2609_21682_k6_star_tree_ph.py` runs under pure Python 3.9 standard library (`-B -S` and `-B -S -O`, byte-identical output, zero floats), certifying all $5^6 = 15{,}625$ central port assignments, $2{,}700$ local strip splices, all $11!! = 10{,}395$ two-layer pairings, $11{,}082$ lifted strip edges, $64$ end-to-end completions, and killing `32/32` physical source-level semantic mutations.

## References

1. A. Alahmadi, R. E. L. Aldred, A. Alkenani, R. Hijazi, P. Solé, and C. Thomassen, *Extending a perfect matching to a Hamiltonian cycle*, *Discrete Mathematics & Theoretical Computer Science* **17**(1) (2015), 241–254, Theorems 2 and 3 (pp. 245–246), DOI `10.46298/dmtcs.2105`.
2. F. Romaniello, *The Pairing-Hamiltonian property in Cartesian products of graphs*, `arXiv:2609.21682v1` (2026), §4, p. 6, Question 4.1.
3. V. Batagelj and T. Pisanski, *Hamiltonian cycles in the cartesian product of a tree and a cycle*, *Discrete Mathematics* **38**(2–3) (1982), 311–312, DOI `10.1016/0012-365X(82)90297-7`.
4. V. V. Dimakopoulos, L. Palios, and A. S. Poulakidas, *On the hamiltonicity of the cartesian product*, *Information Processing Letters* **96**(2) (2005), 49–53, Corollary 1, DOI `10.1016/j.ipl.2005.05.016`.

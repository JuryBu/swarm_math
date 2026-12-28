# Multiplication fails for fractional correspondence coloring

**Abstract.** For every pair of integers \(k\ge7\) and \(t\ge2\), we construct a finite simple graph of DP-chromatic number \(k\) that is not even \((kt,t)\)-choosable. Thus simultaneous multiplication of the two parameters need not preserve DP-colorability. The local construction is a pentagon joined to a triangle. The positive argument uses the colors at just one triangle vertex to compare the five unrelated correspondence fibers. The negative argument uses ordinary lists whose individual colors have clique support. For \(k=7,t=2\) the resulting graph has 24,028 vertices. We also record why equality at ratio two for actual finite covers is attained precisely on forests.

## 1. The question

A correspondence cover assigns to each vertex \(v\) of a graph \(G\) a finite fiber \(L(v)\), disjoint from the other fibers. To each edge \(uv\) it assigns a matching between \(L(u)\) and \(L(v)\), not necessarily perfect. A selection of \(b\) elements per fiber is proper if no matching edge has both ends selected. This condition concerns **cross-edges only**; in the convention that each fiber induces a clique, it is called quasi-independence. The graph is \((a,b)\)-DP-colorable if every cover with fibers of size \(a\) admits a proper selection of size \(b\) at each vertex. In list coloring, the matching identifies occurrences of equal global labels at adjacent vertices. Write \(\chi_{DP}(G)\) for the least \(a\) such that \(G\) is \((a,1)\)-DP-colorable.

Dominik, Kaul and Mudrock [2, Question 4] asked if \((a,b)\)-DP-colorability implies \((at,bt)\)-DP-colorability; Dominik and Mudrock repeat the question in [3, Question 3]. Failures in the list setting [4–6] do not alone answer this question, since list-choosability of the original graph is not the required hypothesis.

**Theorem 1.** For every \(k\ge7\) and \(t\ge2\), there is a finite simple graph \(G_{k,t}\) satisfying
\[
\chi(G_{k,t})=\chi_\ell(G_{k,t})=\chi_{DP}(G_{k,t})=k
\]
that is not \((kt,t)\)-choosable. In particular the multiplication question has a negative answer, even when the obstructing cover is induced by a list assignment.

The graph is allowed to depend on \(t\). The theorem gives an upper bound of seven on the smallest possible base parameter when the original demand is one and the multiplier is two; it does not identify that minimum.

## 2. An eight-vertex core

Let \(F=C_5\vee K_3\), the join of a cycle \(R\) of length five and a triangle \(D\). Thus each vertex of \(D\) sees every vertex of \(R\). Give the vertices of \(R\) capacity three and those of \(D\) capacity seven; denote this function by \(f\).

**Lemma 2.** Every correspondence cover of \(F\) with fiber sizes at least \(f\) has a proper single selection.

**Proof.** Discard surplus fiber elements and fix \(u\in D\). Each rim fiber has a partial injection to the seven-element fiber at \(u\), given by its matching on the spoke to \(u\). We first prescribe some pairwise compatible rim choices so that the eventual five rim choices forbid at most four elements at \(u\).

If one of the fifteen rim elements has no image, prescribe that element. Otherwise there are fifteen images counted with multiplicity. Some element at \(u\) occurs at least three times, since \(15>2\cdot7\). Its preimages belong to distinct rim fibers by injectivity. Three vertices of a pentagon cannot form a clique, so prescribe the associated elements at two nonadjacent rim vertices. They are compatible and have the same image at \(u\).

Extend the prescription greedily on the rim: each remaining vertex has only two rim neighbors, each forbidding at most one of its three elements. In either case there are at least three elements left at \(u\); the other two triangle vertices each have at least two. Color those two in either order, then color \(u\) last. All cross-edges are respected. ∎

**Lemma 3.** For every \(t\ge2\), there is an ordinary list assignment on \(F\) with list sizes \(tf\) that admits no proper \(t\)-fold selection.

**Proof.** Put \(m=3t\). If \(m\) is even, introduce \(m/2\) private labels per rim edge, each present at its two ends. If \(m\) is odd, start with \((m-1)/2\) such labels per edge. Complete the rim lists by a new label on each of two disjoint rim edges and another new label at the single uncovered vertex. In either case each rim vertex has \(m\) labels, and the rim palette \(P\) has
\[
|P|=\lceil 5m/2\rceil=\lceil15t/2\rceil.
\]
Give each triangle vertex the same arbitrary \(7t\)-subset of \(P\). This is possible since \(|P|\ge7t\). Every label induces a clique on its support: on the rim that support is contained in an edge, and the triangle is completely joined to the rim. Thus any proper selection uses each label at most once. It would need \(8t\) distinct labels, while \(\lceil15t/2\rceil=8t-\lfloor t/2\rfloor<8t\). ∎

This proof uses a common palette only on the negative side. Merging two colors by comparing their matched neighbors in a single hub fiber for the pentagon–triangle core with capacities \(3\) and \(7\) is the new saving that makes Lemma 2 valid for arbitrary edge correspondences. Compare the closely related list-coloring precursors: Gu and Xu [6, §3, Lemmas 3.1–3.2 and proof of Theorem 1.5] already employ a pentagonal wheel with negative edge palettes, a center palette cut from their union, and an indexed root clique, but their wheel uses different capacities (rim \(2,2,2,3,3\) and a single hub of capacity \(4\)) and their positive Lemma 3.1 compares list equality across vertices; similarly, Hu and Li [5, Lemma 15] use a global palette and clique-support counting. Neither common palette labels nor consistent identifications around a cycle are available in the hypothesis of Lemma 2 (indeed, simply replacing lists by arbitrary correspondence covers invalidates those local list-coloring positive lemmas).

## 3. Uniform capacities

**Proof of Theorem 1.** Fix \(k,t\), take a clique \(U\) of \(k-3\) roots, and distinguish a subset \(U_0\subseteq U\) of size \(k-7\). Let \(Z\) be a set of \(kt\) labels disjoint from \(P\). For every pair
\[
T\subseteq S\subseteq Z,\qquad |T|=(k-7)t,\quad |S|=(k-3)t,
\]
take a separate copy of \(F\). Join each of its rim vertices to every root in \(U\), and each of its triangle vertices to every root in \(U_0\). There are no edges between different copies.

For an arbitrary \(k\)-fold correspondence cover, first color the root clique greedily. A rim vertex in any copy loses at most \(k-3\) elements and a triangle vertex loses at most \(k-7\). Each copy therefore satisfies Lemma 2 independently. This proves the DP upper bound. The roots together with any rim induce \(K_{k-3}\vee C_5\), so the ordinary chromatic number is at least \((k-3)+3=k\).

For the bad lists give every root the whole set \(Z\). In the copy indexed by \((T,S)\), augment each rim list of Lemma 3 by \(S\), and each triangle list by \(T\). All lists now have size \(kt\). In a putative \(t\)-fold coloring, the root sets are pairwise disjoint. Let \(S\) be their union and \(T\) the union over the distinguished roots. In the corresponding copy every added label is blocked by an adjacent root. Restricting to it contradicts Lemma 3. This state-indexed root-clique uniformization follows the same general paradigm as in [4, proof of Theorem 2], [5, Lemma 11], and [6, proof of Theorem 1.5]; indexing by the two unions \((T,S)\) suffices here. ∎

**Example.** For \((k,t)=(7,2)\), there are four roots and no distinguished roots. The construction needs \(\binom{14}{8}=3003\) copies, one for each possible union of the four selected root pairs. Each copy has eight vertices, 23 internal edges and 20 incident root edges. The graph has \(4+8\cdot3003=24028\) vertices and \(6+43\cdot3003=129135\) edges. For fully specified lists, label the rim edges cyclically by \(0,\ldots,4\); the three labels on edge \(i\) are \(3i,3i+1,3i+2\). Use \(\{0,\ldots,13\}\) on the triangle before padding and \(\{15,\ldots,28\}\) on the roots.

## 4. The endpoint at ratio two

**Proposition 4.** For each positive \(b\), a finite simple graph is \((2b,b)\)-DP-colorable exactly when it is a forest.

**Proof.** On a rooted forest, select \(b\) arbitrary elements at each root. A child has at least \(b\) elements not forbidden by its parent. Conversely, on an odd cycle take identity matchings on a common palette of \(2b\) elements. Each next selected set must be the complement of its predecessor, which cannot close on an odd cycle. On an even cycle, the single-cycle permutation and invariant-subset obstruction of Bernshteyn, Kostochka and Zhu [1, proof of Lemma 3.2] (yielding nonattainment at ratio two in their [1, Theorem 1.7]) applies verbatim: use identity matchings on all but one edge, and on that final edge use a cyclic permutation of all \(2b\) labels. The same complement condition forces a selected \(b\)-set to be invariant under this transitive permutation, which is impossible. In either case arbitrary remaining edges may have empty matchings. ∎

In particular \((2,1)\)-DP-colorability scales at every positive multiplier. The forest formulation above is an immediate consequence of Bernshteyn, Kostochka and Zhu [1, Theorem 1.7 and Lemma 3.2], who already showed that even-unicyclic connected graphs have infimum \(\chi_{DP}^*(G)=2\) without attaining \((2b,b)\)-DP-colorability for any finite \(b\ge1\). This exact-pair distinction is different from the list result of Tuza and Voigt [7]. For nonempty graphs and \(b\le a<2b\), the edgeless graphs are exactly the \((a,b)\)-DP-colorable graphs: the identity matching on even a single edge leaves fewer than \(b\) choices opposite a selected \(b\)-set. This also settles \(a=b\) and \(a=1\); when \(a<b\) no nonempty graph satisfies the hypothesis.

## References

1. A. Bernshteyn, A. Kostochka and X. Zhu, Fractional DP-colorings of sparse graphs, *J. Graph Theory* **93** (2020), 203–221. [doi:10.1002/jgt.22482](https://doi.org/10.1002/jgt.22482); [arXiv:1801.07307](https://arxiv.org/abs/1801.07307).
2. D. Dominik, H. Kaul and J. A. Mudrock, A note on fractional DP-coloring of graphs, *Discrete Math.* **347** (2024), 114123. [arXiv:1910.03416v4](https://arxiv.org/abs/1910.03416v4).
3. D. Dominik and J. A. Mudrock, Fractional Strict Degeneracy of Graphs, [arXiv:2604.13212v2](https://arxiv.org/abs/2604.13212v2), 2026.
4. Z. Dvořák, X. Hu and J.-S. Sereni, A 4-choosable graph that is not (8:2)-choosable, *Adv. Comb.* (2019), Paper 5. [doi:10.19086/aic.10811](https://doi.org/10.19086/aic.10811); [arXiv:1806.03880](https://arxiv.org/abs/1806.03880).
5. X. Hu and J. Li, Counterexamples to Relaxed Multiplication in List Coloring, [arXiv:2611.03151v2](https://arxiv.org/abs/2611.03151v2), 2026.
6. Y. Gu and R. Xu, The strong fractional choice number can exceed the choice number by an arbitrarily large amount, [arXiv:2611.03236v3](https://arxiv.org/abs/2611.03236v3), 2026.
7. Z. Tuza and M. Voigt, Every 2-choosable graph is (2m,m)-choosable, *J. Graph Theory* **22** (1996), 245–252. [Publisher record](https://onlinelibrary.wiley.com/doi/abs/10.1002/%28SICI%291097-0118%28199607%2922%3A3%3C245%3A%3AAID-JGT5%3E3.0.CO%3B2-M).

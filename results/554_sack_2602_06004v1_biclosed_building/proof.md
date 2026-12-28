# Biclosed graphical ornamentations are closed under joins

**Abstract.** For a finite undirected graph, the biclosed ornamentations form a lattice under inclusion. Their join is reachability in the union of their relations. Two facts account for the result: reachability preserves connected rows, and within a graph component every third vertex can split every nonzero type-A root. The same argument applies to pointed building sets whose attainable pairs form an equivalence relation. An example on a four-vertex path shows that, even for a tree, meets need not agree with those in the complete-graph lattice.

## Relations and roots

Let \(G=(V,E)\) be a finite undirected graph. A graphical ornamentation is a choice \(R(x)\subseteq V\) for each \(x\), such that \(x\in R(x)\), the induced graph on \(R(x)\) is connected, and \(y\in R(x)\) implies \(R(y)\subseteq R(x)\). We identify the choice with the reflexive transitive relation \(xRy\iff y\in R(x)\). The order is **inclusion**, not reverse inclusion.

In the formal root-vector terminology of Sack [1, Definitions 1.1, 1.3, 9.1, and 9.2; Example 3.2], the pointed sets are all \((C,x)\) with \(x\in C\) and \(G[C]\) connected, and the ambient roots are
\[
 \Phi_G=\{e_z-e_x:x\ne z,\ x,z\text{ in the same connected component}\}.
\]
Indeed, the vertex set of the component is itself an admissible ornament at every one of its vertices. The selected roots of \(R\) are those \(e_z-e_x\in\Phi_G\) for which \(xRz\) (with \(x\ne z\)). A root set is closed if the sum of two of its members belongs to it whenever the sum lies in \(\Phi_G\); it is biclosed if both it and its complement in \(\Phi_G\) are closed. A sum of two roots in \(\Phi_G\) can lie in \(\Phi_G\) only by cancellation of one positive and one negative coordinate with unequal surviving indices. Thus the additional coclosure condition on an ornamentation is precisely
\[
  xRz\ \Longrightarrow\ xRy\ \text{or}\ yRz
  \qquad(x,y,z\ \text{pairwise distinct in the same component}).                 \tag{1}
\]

**Remark on the formal definition.** We follow the formal root-vector definition in [1, Example 3.2 and Definitions 9.1–9.2], under which the zero vector is not a root and \(x\ne z\) is mandatory in (1). The informal reformulation immediately following [1, Definition 9.2] (at line 1382 of `Paper.tex` in `arXiv:2602.06004v1`) omits the inequality \(i\ne k\). Taken literally without \(i\ne k\), that reformulation fails already on the single-edge complete graph \(K_2\) on \(\{a,b\}\): the diagonal relation selects the empty root set (which is biclosed under Definitions 9.1–9.2), yet taking \(i=k=a\) and \(j=b\) would force \(aRb\) or \(bRa\), excluding the diagonal and leaving the two opposite total orders on \(\{a,b\}\) with no common lower bound, destroying the lattice property on \(K_2\). The formal root-vector definition agrees with the complete-graph quasitrivial-semigroup interpretation of [1, Remark 9.3], and it is under this formal definition that we resolve Conjecture 9.4 below.

## The join

**Theorem.** For every finite undirected \(G\), the inclusion poset of biclosed graphical ornamentations is a lattice. The join of any family is the reflexive transitive closure of the union of its relations.

**Proof.** Denote the family by \(\mathcal F\) and the proposed join by \(J\). Its row \(J(x)\) consists of all endpoints of finite walks from \(x\) along relations in \(\mathcal F\), including the walk of length zero. It is the least preorder containing every member; this alone is not sufficient, because connectedness and coclosure still have to be checked.

Take \(z\in J(x)\), and a witness \(v_0=x,\ldots,v_m=z\). For each nontrivial step choose \(R_t\in\mathcal F\) with \(v_{t+1}\in R_t(v_t)\). The entire connected set \(R_t(v_t)\) lies in \(J(x)\): one can first reach \(v_t\) and then take any step in that row. The row supplies an undirected path in \(J(x)\) from \(v_t\) to \(v_{t+1}\). Concatenating proves that \(G[J(x)]\) is connected. The zero-length case needs no row.

To check (1), fix distinct \(x,y,z\) in one component with \(xJz\). Discard loops from a witnessing walk, and let \(xRv\) be its first step. If \(v=y\), then \(xJy\). Otherwise \(x,v,y\) are distinct in the same component; consequently (1) for \(R\) says \(xRy\) or \(yRv\). The former gives \(xJy\). In the latter case prepend \(yRv\) to the remaining walk from \(v\) to \(z\), giving \(yJz\). This is exactly (1) for \(J\). Hence \(J\) is biclosed and is a least upper bound in the specified poset.

The empty family gives the diagonal, a bottom element. For \(R,S\), the join of all their common lower bounds is still contained in both, since both are transitive. It is therefore their greatest lower bound. This also handles isolated vertices and the empty graph. ∎

**Attribution and relation to prior work.** This proves Conjecture 9.4 of Sack [1, version 1] under the formal root-vector definition of Definitions 9.1–9.2. The reachability construction for joins in the *unrestricted* ornamentation lattice of any pointed building set is established in Sack [1, Theorem 4.8]. On the coclosure side, the splitting-along-a-chain mechanism has direct classical and recent precedents: Hetyei and Krattenthaler [2, Proposition 4.2] prove that bipartitional relations on \(X^2\) are closed under transitive closure of unions by splitting the terminal step of a witnessing chain, and Abram, Bastidas, Gélinas, Pilaud, and Sack [5, Proposition 4.17] use an analogous chain-edge coclosure argument for biclosed reorientations of directed trees. For complete graphs (full type-A root systems without graph-connectivity constraints), the lattice property is attributed to an unpublished manuscript of Dyer as cited in Wang–Wang [4, Remark 3.9] and Sack [1, Remark 9.3].

In fact, on each connected component \(C\), the coclosure half of the theorem also reduces directly to [2, Proposition 4.2]: using the ordered-block description below, lift any biclosed relation on \(C\) to a bipartitional relation on \(C^2\) by adding diagonal pairs on full blocks, omitting them on empty blocks, and choosing either convention on singletons; applying [2, Proposition 4.2] and projecting back to off-diagonal pairs (which does not change reachability between distinct endpoints) recovers coclosure of the reflexive transitive closure. Combined with [1, Theorem 4.8] for row admissibility, the theorem reflects that both constraints—graph-connected rows and root coclosure—are simultaneously preserved by the same reachability closure, so their intersection is closed under it. The contribution here is identifying and proving this simultaneous stability for all finite undirected graphs (including disconnected graphs) and symmetrically attainable pointed building sets, establishing the explicit meet discrepancy on \(P_4\), and giving the interval-counting recurrence below.

**Extension.** In a finite pointed building set \(\mathsf B\), declare \(xAy\) when some admissible row at \(x\) contains \(y\). The pointed-building axioms make \(A\) a preorder. If \(A\) is symmetric, biclosed ornamentations again form a lattice with the same joins.

**Proof.** The equivalence classes of \(A\) give exactly the full root systems used in (1). For the row part, start at \(\{x\}\), and whenever a reached vertex \(v\) has an input row, adjoin that entire row to the growing row at \(x\). Each step is allowed by the pointed union axiom: \((C,x),(T,v)\) with \(v\in C\) yield \((C\cup T,x)\). Finiteness ensures that this process terminates at exactly the reachability row. The first-step proof and the lower-bound argument now apply without change. ∎

## Ambient meets and components

On a connected graph, keeping the same rows embeds the poset as an induced join-subsemilattice of the complete-graph poset. On a disconnected graph the correct canonical ambient object is the **product** of the complete-graph posets on its components. Zero extension to one complete graph generally fails coclosure. If desired, order the components and add every cross-component arrow from a later to an earlier component. This gives an order embedding into the complete-graph poset preserving nonempty joins: walks cannot leave and return to a component, and each mixed triple satisfies (1) by the fixed component order.

The connected embedding need not preserve meets. Take edges \(01,03,12\), a path on \(\{0,1,2,3\}\). Compare the two arrays of rows
\[
 R=(0,01,012,013),\qquad S=(0,01,0123,03),
\]
where a string denotes the set of its digits. Both arrays have connected rows and obey (1): their ordered layers, from bottom to top, are respectively \(\{0\},\{1\},\{2,3\}\) (with the last block having no internal arrows) and \(\{0\},\{1,3\},\{2\}\) (again no internal arrows in the nonsingleton). In any common lower bound the arrow \(2\to1\) is impossible: splitting it at \(3\) would require \(2\to3\) or \(3\to1\), neither of which is common. After deleting it from the intersection one obtains \(T=(0,01,02,03)\), itself biclosed on the complete graph, hence the ambient meet. In the path graph the row \(02\) is disconnected. A graphical lower bound cannot retain \(2\to0\); splitting either \(1\to0\) or \(3\to0\) at \(2\) then eliminates that arrow as well. The graphical meet is the diagonal.

## A finite interval recurrence

Here is a way to test covers without listing a quadratic matrix of pairs. On a connected component, call two distinct vertices tied if the two arrows between them have the same status (both present or both absent). A tied pair has identical incidences with every third vertex: for a present pair use transitivity in both directions; for an absent pair use transitivity of the off-diagonal complement on distinct triples. In particular, if two ties share a vertex, all three pairs have the same status. Ties, together with equality, therefore form equivalence classes. Distinct classes are joined in one direction, uniformly, and their tournament is transitive. Thus an element is an ordered partition, with each nonsingleton block marked full or empty internally; the order is taken from the recipient to the source of arrows. Conversely any such array satisfies both triple conditions. This is also the familiar weak-order description for quasitrivial semigroups [3,4]. The graph condition is the additional requirement that each row is connected.

Fix lower and upper row masks \(L_i,H_i\). Process the ordered blocks of a component \(C\) in ascending order and let \(P\) be the union of previously processed blocks. For each nonempty \(D\subseteq C\setminus P\), the next rows, for \(i\in D\), are \(P\cup\{i\}\) in an empty block and \(P\cup D\) in a full block. Count a singleton only once. Keep the choice exactly when every new row is connected and lies between \(L_i,H_i\). Its contribution is the number of continuations at \(P\cup D\), with terminal value one at \(C\). Multiply over components, rejecting a lower bound that requires a cross-component arrow. Uniqueness of the ordered-block description proves that this recurrence counts precisely the admissible elements of the interval. For admissible \(L<H\), it is a Hasse edge exactly when the count is two. The unrestricted count, the interval test and the join proof are logically distinct.

## References

1. A. Sack, *Lattices from Pointed Building Sets: Generalized Ornamentation Lattices*, [arXiv:2602.06004v1](https://arxiv.org/html/2602.06004v1), 2026.
2. G. Hetyei and C. Krattenthaler, *The poset of bipartitions*, European Journal of Combinatorics **32** (2011), 1253–1281. [doi:10.1016/j.ejc.2011.03.019](https://doi.org/10.1016/j.ejc.2011.03.019).
3. M. Couceiro, J. Devillet and J.-L. Marichal, *Quasitrivial semigroups: characterizations and enumerations*, Semigroup Forum **98** (2019), 472–498. [arXiv:1709.09162](https://arxiv.org/abs/1709.09162).
4. W. Wang and R. Wang, *Biclosed sets, quasitrivial semigroups and oriented matroid*, Communications in Algebra **54** (2026). [doi:10.1080/00927872.2025.2600490](https://doi.org/10.1080/00927872.2025.2600490).
5. A. Abram, J. Bastidas, V. Gélinas, V. Pilaud, and A. Sack, *Biclosed reorientations of directed trees*, [arXiv:2508.01606v1](https://arxiv.org/abs/2508.01606v1); Mathematische Zeitschrift (2026), [doi:10.1007/s00209-026-04080-x](https://doi.org/10.1007/s00209-026-04080-x).

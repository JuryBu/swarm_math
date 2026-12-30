# A minimum height-one poset with a surjective essentially binary polymorphism and only trivial idempotent polymorphisms

**Abstract.** Removing a single comparison from the ordinal sum of two three-element antichains produces a height-one poset with only projections as idempotent polymorphisms, yet admitting a surjective polymorphism depending on both of its two arguments. This answers negatively a question of Kunos, Larose and Pazmiño Pullas. Six is the minimum number of elements, and there are exactly two examples at this size up to duality and isomorphism. The operation extends to every incomplete bipartite order with a universal vertex on each side; if its minimum degree is at least two, the resulting order is also idempotent trivial. No computational search is needed for the result.

## The missing comparison

Throughout, posets are finite and nonempty, powers carry the coordinatewise order, and height is measured in strict steps. For a finite nonempty poset \(P\), a polymorphism of positive arity \(k\) is an isotone map \(h:P^k\to P\); it is *idempotent* if \(h(x,\ldots,x)=x\) for all \(x\in P\). A poset is *idempotent trivial* if every idempotent polymorphism of positive arity is a projection. It is *Słupecki* if every surjective polymorphism of arity at least two factors through one coordinate. In that case the unary factor is an automorphism: a surjective map of a finite set is a permutation, and the inverse of a finite-order isotone permutation is a nonnegative power of it.

We use disjoint levels \(A,B\) and specify a poset by its strict comparisons \(E\subseteq A\times B\). The comparability graph \(G\) used below records only these strict pairs (omitting reflexive loops for graph-theoretic statements, while the underlying order remains reflexive).

**Theorem.** Suppose \(A,B\) have sizes at least two, \(s\in A,t\in B\) are incomparable, and \(u\in A,v\in B\) satisfy
\[
 u<b\quad(b\in B),\qquad a<v\quad(a\in A).
\]
Then the poset admits a surjective binary polymorphism depending on both arguments. If its comparability graph has minimum degree at least two, it is also idempotent trivial.

**Proof of the construction.** Use the following four rows to define \(f(x,y)\):

| first argument | \(y\in A\) | \(y\in B\) |
|---|---|---|
| \(x=s\) | \(y\) | \(v\) |
| \(x\in A\setminus\{s\}\) | \(u\) | \(u\) |
| \(x=t\) | \(u\) | \(y\) |
| \(x\in B\setminus\{t\}\) | \(v\) | \(v\) |

The two nonconstant rows are isotone since \(v\) is above all of \(A\) and \(u\) is below all of \(B\). For the first argument, a strict comparison either leaves \(s\) for an ordinary upper row, enters \(t\) from an ordinary lower row, or joins two ordinary rows. The first compares a value at most \(v\) with \(v\); the second compares \(u\) with a value at least \(u\); the third uses \(u<v\). The only pair not covered by these tests, \((s,t)\), is precisely the missing comparison. Separate isotonicity implies isotonicity on the product by changing one coordinate at a time. The \(s\)-row takes every lower value, and the \(t\)-row every upper value. Varying the second argument in the \(s\)-row changes the answer; at any fixed second argument the ordinary lower and upper rows give different answers. This proves the first assertion. The second follows from the section lemma below applied to the diagonal section of any idempotent operation. The universal vertices ensure connectivity. ∎

**Corollary.** For all \(m,n\ge3\), deleting one edge from the complete bipartite order with level sizes \(m,n\) gives an idempotent trivial poset of height one which is not even binary Słupecki.

Formally, an arity-two witness also gives a witness of every higher arity by ignoring the extra arguments. In the corollary this witness is not idempotent, since its diagonal image \(\{s,t,u,v\}\) has only four elements (by contrast, in the four-element theorem instance \(A=\{s,u\},B=\{t,v\}\) with only \(s<t\) missing, the diagonal fixes all four elements, while the order has leaves and is not idempotent trivial).

## A section lemma

For clarity we give a proof of the structural fact used above and of the positive case needed for sharpness. For height-one posets, the binary idempotent-triviality (projectivity) criterion is classical [1], and its general positive-arity form together with the split-surjection conclusion below are also special cases of the embedding and isolation criteria in [2] (journal version Lemma 3.1, Corollary 3.2, and Lemma 3.5; arXiv v1 Lemma 3.2 and Lemma 3.6). We make no claim to either criterion.

**Lemma.** Let \(P\) be a two-level order whose comparability graph \(G\) is connected and has minimum degree two or greater. If an isotone map \(h:P^k\to P\) admits an isotone section \(e:P\to P^k\) with \(he=1\), then \(h\) is an automorphism after a coordinate projection.

**Proof.** Regard \(G\) as a one-dimensional cell complex. The isotone map extends over the cubical product \(G^k\) as follows. Each cell is a product of edges and vertices. Its corners lie in a single order interval between its bottom and its top in \(P^k\); the images of these corners lie in an interval in \(P\), hence in a single edge or vertex. Interpolate the vertex images multilinearly in that interval (using coordinates zero and one on an edge). These maps agree on faces, so give a continuous extension \(H\). The coordinates of \(e\) extend linearly over each edge of \(G\), producing a continuous map into \(G^k\). For every edge the composite with \(H\) lies in that very edge and fixes its endpoints: the images of the endpoints under the section are comparable corners in the product of the coordinate edges, with the fixed coordinates viewed as vertices. Straight-line homotopy in the edge therefore makes the composite homotopic to the identity relative to vertices.

Base all groups at a vertex and its image under the section. Consequently \(H_*:\pi_1(G)^k\to\pi_1(G)\) is onto (basepoints in the factors need not coincide). The group on the right is free of positive rank: collapse a spanning tree and use one loop generator per remaining edge; a connected finite graph of minimum degree two has a cycle. The coordinate images commute pairwise. If the rank is one, at least one image is nontrivial, and \(G\) is a cycle since the sum of the degrees is twice the number of vertices. A coordinate slice with nonzero induced map then covers the cycle: deleting an edge leaves a tree.

If the rank exceeds one, at least one coordinate image is nonabelian, since otherwise their product would be abelian. Every other image centralizes that nonabelian subgroup, hence is trivial. Indeed a nonidentity element of a free group translates along a unique axis in its Cayley tree (conjugate a reduced word to a cyclically reduced word and repeat that word). A commuting element preserves the axis and its direction. Its action there is a translation, and its translation determines it since the action on vertices is free. The centralizer is therefore cyclic, and cannot contain a nonabelian subgroup. Thus one coordinate slice induces a surjection on the fundamental group.

In this second case the slice's image contains every edge on a simple cycle. Otherwise the signed edge-count of a missing oriented edge would vanish on all its image loops but not on a loop going once around that cycle, conjugated back to the basepoint; cancellation of backtracking preserves signed counts. It also contains every bridge: deleting a bridge leaves a cycle in each component. Indeed, a component which were a finite tree would have a leaf other than the incident bridge endpoint, or be a singleton, contradicting the minimum degree. The image is connected and meets both cycles. We have now shown in either rank that some coordinate slice is onto on vertices. Here the slices are graph maps induced by fixing the other arguments at vertices, so an edge cannot be traversed without the corresponding endpoints occurring as actual values.

This slice is an isotone automorphism \(g\) by finiteness. No different isotone self-map \(q\) can satisfy either \(g\le q\) everywhere or \(q\le g\) everywhere. For \(g=1\), a map \(q\ge 1\) fixes all maximals. Each minimal \(a\) has two distinct upper neighbors \(b_1,b_2\), and the only \(c\) with \(a\le c\le b_1\) and \(c\le b_2\) is \(a\); hence \(q(a)=a\). Use the dual argument for \(q\le 1\), and compose with \(g^{-1}\) for a general automorphism \(g\). Moving one fixed argument along one graph edge produces two slices \(g,q\) satisfying either \(g\le q\) everywhere or \(q\le g\) everywhere. Connectivity, applied in all fixed arguments, propagates \(g\) to every slice. This proves the lemma. ∎

In particular idempotence supplies the section \(x\mapsto(x,\ldots,x)\), and the diagonal identity makes the unary factor the identity. Also, every complete bipartite order with both levels of size at least two is Słupecki, as proved in [2, Theorem 5.1]. To see the section explicitly, for each lower element choose a preimage of it under a surjective polymorphism and move each coordinate down to a minimal element. Its value cannot change. Choose upper preimages dually. Every chosen pure lower tuple is below every chosen pure upper tuple, so the choices define an isotone section. Apply the lemma. For a crown (a two-level even cycle), any surjective polymorphism is essentially unary by [3, Theorem 3.3] or [2, Proposition 4.8].

## Sharpness and the six-element orders

In a connected height-one order there are no isolated vertices, and unique covers on either side are exactly degree-one vertices. Conversely, disconnected nontrivial height-one orders or orders with a degree-one vertex are not idempotent trivial (already failing binary projectivity as in [1], and hence idempotent triviality for general positive arity as in [2]). For completeness: in a disconnected poset let a binary operation select the first argument on pairs from the same component and the second otherwise. This is isotone and idempotent and, provided some component contains an edge, depends on both arguments. If a minimal element \(z\) has unique upper cover \(w\), replacing \(z\) by \(w\) and fixing all others defines an isotone map \(g\ge1\). Use \(g(x)\) when the second argument belongs to the principal upset of \(w\), and \(x\) otherwise. The two rows of unary maps are ordered, and the diagonal is fixed since \(z\) is outside that upset. Varying the second argument at \(x=z\) changes the answer, and outside the upset the map in the first argument is the identity. The dual construction handles a maximal leaf.

Thus a smaller counterexample would be connected with both levels of size at least two and minimum degree at least two. On at most five vertices one level has size two, forcing all edges, a case just excluded. On six vertices the level sizes are \(2,4\), \(3,3\), or their reverses. In the balanced case the missing edges form a matching since every degree is at least two. Zero missing edges gives a complete order; three give the six-crown. One or two leave universal vertices on both levels, hence give the two counterexamples. A missing comparison is essential in the row construction: adding it back requires, for instance, \(f(s,a)\le f(t,a)\), that is, \(a\le u\) for every minimal \(a\), which fails.

## References

1. E. Corominas, *Sur les ensembles ordonnés projectifs et la propriété du point fixe*, C. R. Acad. Sci. Paris Sér. I Math. **311**(4) (1990), 199–204.
2. Á. Kunos, B. Larose and D. E. Pazmiño Pullas, *Słupecki digraphs*, Algebra Universalis **86**(4) (2025), article 26. [doi:10.1007/s00012-025-00900-z](https://doi.org/10.1007/s00012-025-00900-z) (arXiv:2407.18167v1).
3. J. Demetrovics and L. Rónyai, *Algebraic properties of crowns and fences*, Order **6**(1) (1989), 91–99. [doi:10.1007/BF00341639](https://doi.org/10.1007/BF00341639).

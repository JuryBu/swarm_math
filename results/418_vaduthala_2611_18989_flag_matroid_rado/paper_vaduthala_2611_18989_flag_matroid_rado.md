# Positive reweighting of Rado presentations of flag matroid ranks

## Abstract

Let \(M_1,\ldots,M_k\) be a flag of matroids on a finite set. We prove that if one positive linear combination of their rank functions is a Rado valuation, then every positive linear combination is a Rado valuation. More precisely, in any presentation of the first combination, strict superlevel sets of the edge weights at the coefficient-tail prices induce the constituent matroids. For each bundle, an optimal independent matching simultaneously attains all of their ranks. This gives an explicit change of edge weights, with no change of the right matroid, and proves Conjecture 3.18 of Vaduthala. It also gives a finite, coefficient-free certificate of representability. The key step is a saturation lemma: a positive-edge independent matching cannot cover a set on which deleting any one item leaves the optimum unchanged.

## 1. Statement

Write \(r_N\) for the rank function of a matroid \(N\) and \(\operatorname{cl}_N S=\{e:r_N(S+e)=r_N(S)\}\). We use the identity-ground-set convention for a quotient: \(N\) is a quotient of \(M\) if \(\operatorname{cl}_M S\subseteq\operatorname{cl}_N S\) for all \(S\). This is the usual strong-map characterization of the deletion/contraction definition in [1, §1]. Equivalently every one-element rank increment for \(N\) is at most the corresponding increment for \(M\). In particular every \(N\)-independent set is \(M\)-independent: add its elements one at a time. Also, if \(B\subseteq S\) spans \(S\) in \(M\), it spans \(S\) in \(N\).

Let \(G=(E,V;D)\) be a finite bipartite graph and \(Q\) a matroid on \(V\). An *admissible matching* is a matching whose right endpoints are independent in \(Q\). Write \(\ell(J)\) for the left endpoints of \(J\). Given \(c:D\to\mathbb R\), set
\[
 v_c(S)=\max_{\ell(J)\subseteq S} c(J),\qquad
 c(J)=\sum_{d\in J}c(d),
\]
where the maximum is over admissible matchings, including the empty matching. In particular the matching is not required to cover \(S\). These are the Rado valuations of [1, Definition 3.16; 2]. Edges of nonpositive weight and edges incident to right loops may be discarded without changing the value function.

**Theorem 1 (positive reweighting).** Let \(M_i\) be a quotient of \(M_{i+1}\), for \(1\le i<k\), on a common finite set \(E\). Write \(r_i=r_{M_i}\). Suppose \(v_c=\sum_{i=1}^k a_i r_i\), with all \(a_i>0\). Put
\[
 t_j=\sum_{i=j+1}^{k} a_i,\qquad D_j=\{d\in D:c(d)>t_j\} \quad(1\le j\le k).
\]
Then the subsets matchable using \(D_j\) are exactly the independent sets of \(M_j\). For each \(S\subseteq E\), there is an admissible matching on \(S\) with
\[
 |J\cap D_j|=r_j(S)\qquad(1\le j\le k).
\]
In particular, for any \(b_1,\ldots,b_k>0\), assigning to each edge the weight
\[
 c_b(d)=\sum_{j=1}^k b_j\,\mathbf1_{\{c(d)>t_j\}}
 \tag{1}
\]
presents \(\sum_j b_j r_j\) on the same graph and right matroid.

Thus existence for some positive vector implies existence for all, and the reverse implication is immediate. Repeated constituents, rank-zero constituents and loops are allowed. The threshold is *strict*, including at \(t_k=0\).

## 2. The saturation lemma

We first record the matching-polytope integrality lemma used below; this integrality statement is due to Garg, Husić, and Végh [2, Theorem 2.6 and (6)] (written there with full right-vertex preimage constraints, which are equivalent by nonnegativity), and we include a self-contained tight-chain proof for completeness. On the edge set \(H\) available to a fixed bundle, replace each right vertex by parallel copies indexed by its incident edges. This gives an edge matroid \(R\): a set is independent precisely when its right endpoints are distinct and independent in \(Q\). Indeed heredity is immediate, and augmentation follows by augmenting the two right-endpoint sets and taking an edge with the added endpoint. Its rank on \(A\subseteq H\) is \(\rho(A)=r_Q(\operatorname{right}(A))\). Let \(L_e\) denote the edges of \(H\) out of left vertex \(e\). For \(x\in\mathbb R^H\), put \(x(A)=\sum_{d\in A}x_d\).

**Lemma 2 ([2, Theorem 2.6 and (6)]).** The polytope
\[
 x\ge0,\qquad x(L_e)\le1,\qquad x(A)\le\rho(A)\quad(A\subseteq H)
 \tag{2}
\]
is the convex hull of admissible matching indicators.

*Proof.* At a vertex \(x\), the tight rank sets are closed under intersection and union, by submodularity of \(\rho\), modularity of \(x(\cdot)\), and feasibility. Take a maximal chain of tight rank sets starting at the empty set and ending at their union. Each tight set \(T\) is a union of successive chain differences. Indeed for adjacent chain members \(A\subset B\), the tight set \(A\cup(B\cap T)\) is either \(A\) or \(B\); hence \(T\) contains all or none of \(B\setminus A\). Thus the tight rank equations are spanned by the chain equations. Subtract consecutive chain equations, obtaining equations on disjoint blocks with integral right sides.

Discard the coordinates fixed to zero. The block equations and the tight left equations have full column rank there, since all tight equations at a vertex have full rank. Sign the left rows negatively. Every column has at most one \(+1\) and at most one \(-1\). Any square subdeterminant is \(0,1\), or \(-1\): expand at a column with at most one nonzero entry, or, if none exists, the rows sum to zero. A nonsingular square subsystem therefore gives integer coordinates. Since every edge is in a left block, each coordinate is at most one. The indicator supports are independent in \(R\) and use each left vertex at most once. Conversely every such indicator is feasible. Boundedness completes the proof. \(\square\)

**Lemma 3 (slack on the left).** Consider a Rado presentation with positive edge weights, and a nonempty bundle \(C\). If \(v(C-e)=v(C)\) for every \(e\in C\), no admissible matching covers \(C\).

*Proof.* Restrict to \(C\). Set \(m=|C|\), \(W=v(C)\). Choose a matching \(J_e\) on \(C-e\) of weight \(W\). Their mean indicator \(x\) satisfies (2) and \(x(L_e)\le1-1/m\) for every \(e\in C\). Suppose a matching \(K\) covers \(C\). Fix \(e_0\). In the edge matroid \(R\), \(K\) has size \(m>|J_{e_0}|\). By augmentation there is \(d\in K\setminus J_{e_0}\) for which \(J_{e_0}+d\) is independent in \(R\). Its indicator \(z\) satisfies all the right rank constraints and has left loads at most two; it need not be a matching. Its weight is \(W+c(d)>W\).

For \(\epsilon=1/(m+1)\), the point \((1-\epsilon)x+\epsilon z\) satisfies every left constraint, since \((1-\epsilon)(1-1/m)+2\epsilon=1\). It also satisfies nonnegativity and all right constraints. Its weight is greater than \(W\), contradicting Lemma 2. This includes \(m=1\). \(\square\)

**Corollary 4 (recognizing the support).** Suppose \(v\) has a Rado presentation and \(N\) is a matroid on its item set. Assume:

1. for each nonempty independent \(I\) of \(N\) and each \(e\in I\), \(v(I)>v(I-e)\);
2. for each circuit \(C\) of \(N\) and each \(e\in C\), \(v(C)=v(C-e)\).

Then the positive-edge graph of the presentation matches exactly the independent sets of \(N\).

*Proof.* Discard nonpositive edges. On \(I\), every optimizer covers \(I\), since omitting \(e\) would give a value at most \(v(I-e)\). The empty set is matchable. Lemma 3 excludes each circuit; any matching covering a dependent set would restrict to one covering one of its circuits. \(\square\)

## 3. Recovering the layers

For a nonnegative uniform price \(t\), form the taxed presentation by replacing \(c\) by \(c-t\) and discarding weights at most zero. Its value is
\[
 v^{[t]}(S)=\max_{T\subseteq S}\big(v_c(T)-t|T|\big).
 \tag{3}
\]
Indeed, taking \(T=\ell(J)\) gives one bound on the taxed weight of every matching. Conversely an optimizer on \(T\) has size at most \(|T|\), so its taxed weight is at least \(v_c(T)-t|T|\). Deleting its nonpositive taxed edges cannot lower that value.

For \(t=t_j\), we claim
\[
 v^{[t_j]}(S)=\sum_{i\le j}a_i r_i(S). \tag{4}
\]
For \(T\subseteq S\), bound each \(r_i(T)\) for \(i>j\) by \(|T|\) and each other \(r_i(T)\) by \(r_i(S)\) in (3). Equality is attained by a basis \(B\) of \(M_j|S\): it is independent in each \(M_i\) for \(i>j\), and spans \(S\) in every \(M_i\) for \(i\le j\).

Apply Corollary 4 to (4), taking \(N=M_j\). Deleting an element from an \(M_j\)-independent set decreases the \(j\)-th term by \(a_j>0\) and cannot increase any other term. Deleting an element from an \(M_j\)-circuit preserves all the ranks \(r_i\) for \(i\le j\), since the remainder spans the circuit in \(M_j\) and hence in its quotients. Thus \(D_j\) matches precisely the independent sets of \(M_j\). In particular any admissible matching on \(S\) satisfies
\[
 |J\cap D_j|\le r_j(S)\qquad(1\le j\le k). \tag{5}
\]

Remove right-loop edges. For each remaining edge \(d\) out of \(e\), \(c(d)\le v_c(\{e\})\le\sum_i a_i\). Let \(\widehat c(d)=\sum_j a_j\mathbf1_{\{d\in D_j\}}\). This rounds a positive \(c(d)\) up to the smallest coefficient suffix sum at least \(c(d)\); a nonpositive value is sent to zero. Consequently \(c\le\widehat c\). For an optimal matching \(J\) on \(S\), (5) gives
\[
 \sum_j a_jr_j(S)=c(J)\le\widehat c(J)
 =\sum_j a_j|J\cap D_j|\le\sum_j a_jr_j(S).
\]
As every coefficient is positive, equality forces equality in every layer of (5). It also gives \(\widehat c(d)=c(d)\) on \(J\); in particular the positive weights used by an optimizer already belong to the suffix levels. For arbitrary \(b>0\), (5) bounds the weight in (1) of every matching by \(\sum_j b_jr_j(S)\), and that same \(J\) attains the bound. This proves Theorem 1. \(\square\)

## 4. A coefficient-free certificate

**Corollary 5.** A flag has a Rado presentation for a positive rank combination if and only if there are a graph, a right matroid and nested edge sets \(D_1\subseteq\cdots\subseteq D_k\) such that:

* for each \(j\), the subsets matchable in \(D_j\) are exactly the \(M_j\)-independent sets;
* for every \(S\) there is one admissible matching in \(D_k\) on \(S\) containing \(r_j(S)\) edges of \(D_j\) for every \(j\).

For \(n=|E|\ge1\), it suffices to allow \(n2^{n-1}\) edges, at most as many right vertices, and right rank at most \(n\).

*Proof.* Necessity is Theorem 1, choosing the optimizer with no zero edges. Sufficiency follows by assigning weight \(\sum_{j:d\in D_j}b_j\) to each edge: the first condition supplies an upper bound and the second attains it. For the size bound retain just one witnessing matching per bundle. Their union contains at most \(\sum_{S\subseteq E}|S|=n2^{n-1}\) edges. The layer upper bounds survive restriction. Its matching for each \(M_j\)-independent \(I\) still contains \(|I|\) edges in \(D_j\), hence covers \(I\) in that layer. Restrict the right matroid to the retained endpoints, then truncate its rank to \(n\) (keep precisely its independent sets of size at most \(n\)); augmentation still holds and no matching changes. When \(E\) is empty the graph can be empty. \(\square\)

This criterion has no unknown real parameters. A finite search can enumerate graphs, matroid bases, and edge levels up to the stated bound; no efficiency bound is intended. Under an interpretation allowing infinitely many right vertices but requiring the maxima in the definition to be attained, the union of one original optimizer per bundle already gives a finite presentation of the same valuation. Moreover any individual additional candidate matching can be included in such a finite restriction, so the layer upper bounds apply to the original presentation as well. A definition using unattained suprema is not needed here.

The simultaneous-attainment clause is substantive. On left items \(x,y\) and free right slots \(p,q\), let \(D_1=\{xp\}\) and \(D_2=\{xp,xq,yp\}\). The first support has just \(x\) as a nonloop; the second is free, and the two induced matroids form a flag. Yet the only matching covering both items is \(\{xq,yp\}\), which misses \(D_1\). This presentation does not certify the flag. Thus the proof does not infer representability from a common normal fan, nor from a flag relation between threshold supports alone.

## References

1. N. Vaduthala, *Rank Functions of Flag Matroids with Applications to Order-Neutral Submodular Valuations*, [arXiv:2611.18989v1](https://arxiv.org/abs/2611.18989v1), especially Definition 3.16, Proposition 3.17 and Conjecture 3.18.
2. J. Garg, E. Husić and L. A. Végh, *Approximating Nash Social Welfare under Rado Valuations*, [arXiv:2009.14793](https://arxiv.org/abs/2009.14793).

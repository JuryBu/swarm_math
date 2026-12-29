# Lifting graded dimension-group maps for higher-rank graph algebras

## Abstract

A pointed positive map of graded dimension groups need not lift to a unital graded ring map. We prove this over every field for the two-graph pair of Hazrat, Mukherjee, Pask and Sardar, Example 6.7. The obstruction is not the failure of sixteen bijections: passing to even blocks turns one target corner into a graph with a fold to a rank-one Leavitt algebra. In that algebra the degree-zero commutant of a homogeneous Leavitt family is finite dimensional. Conversely, a rank-three graded algebra isomorphism over the rationals induces a dimension-group map with **no** bridging matrix representative, even after arbitrary shifts. We also give a finite-stage matrix feasibility criterion for lifting and an ordinary global-dimension obstruction to Bergman realization for finite vertex sets.

## 1. Conventions and two distinct questions

Write \(A_\Lambda=KP_F(\Lambda)\), for a field \(F\). Unless otherwise stated our graphs have a nonempty finite vertex set and are row-finite without sources. Graph paths compose in category order. We write \(s_\lambda\) and \(s_{\lambda^*}\) for real and ghost paths. The ghost notation specifies generators and relations, not an involution that an algebra map is required to preserve. Degree always means the full multidegree unless we explicitly change grading.

By Hazrat–Mukherjee–Pask–Sardar [1, Theorem 5.1 and Lemma 5.3], one may compute \(K_0^{\mathrm{gr}}(A_\Lambda)\) by the direct limit of vertex **row** groups with transition \(x\mapsto xA_i\). The cone is the direct limit of the nonnegative rows; the unit is the all-ones row at zero. Translation shifts the stage. A nonnegative intertwiner \(A_iR=RB_i\) induces \([x,m]\mapsto[xR,m]\). A *bridge* additionally admits incidence-preserving bijections \(E_i^\Lambda R\longrightarrow R E_i^\Omega\) compatible around every two-colour square [1, Definition 6.5]. Unlike the rank-one setting [3], there are genuine square constraints. Theorem 6.12 of [1] gives sufficiency, allowing an overall shift. Its converse and the fullness question are logically different. Here are negative answers to both universal assertions.

## 2. A finite-depth obstruction

Let \(L_d=L_F(1,d)\) with real generators \(s_i\), ghosts \(t_i\), and \(t_i s_j=\delta_{ij}\), \(\sum_i s_it_i=1\). The usual grading has \(\deg s_i=1\). Write \(C_m\) for the span of \(s_\mu t_\nu\), with both word lengths \(m\) and with the ghosts of a word taken in reverse order. The matrix-unit relations give \(C_m\simeq M_{d^m}(F)\); the standard infinite-word representation, for instance, shows these matrix units are nonzero. The embedding \(C_m\subset C_{m+1}\) appends a common letter on the right and sums over it. The degree-zero core is \(\bigcup_m C_m\).

**Lemma 2.1.** Suppose \(x_i,y_i\in L_d\) are a unital Leavitt family of size \(d\), of degrees \(1,-1\), respectively. Its commutant in the core is contained in one finite matrix algebra \(C_{l-1}\).

*Proof.* Set \(U=\sum_i x_it_i,\ V=\sum_i s_i y_i\). The two frame identities give \(UV=VU=1\); \(x_i=Us_i,\ y_i=t_iV\). Choose \(l\ge1\) such that \(U,V\in C_l\). If \(z\in C_m\) commutes with the family and \(m\ge l\), then \(z=y_1zx_1=t_1(VzU)s_1\in C_{m-1}\). The last inclusion deletes the first letter from two equal-length words, giving zero for the wrong prefixes. Descend until \(m<l\). No positivity, adjoint, or assumption on the characteristic is used. \(\square\)

In particular, a second commuting homogeneous Leavitt family of size \(b\ge2\), of degrees \(e,-e\) in the ordinary integer grading, cannot exist. At length \(r\) its range idempotents commute with the first family, have degree zero, and are \(b^r\) nonzero pairwise orthogonal idempotents. Nonvanishing follows by sandwiching with the dual and real words. In \(M_{d^{l-1}}(F)\) the images of mutually orthogonal nonzero idempotents form a direct sum, so their number is at most \(d^{l-1}\). This is an algebraic finite-support argument. Finite-dimensional commutants for localized endomorphisms of Cuntz algebras have a substantial analytic literature; see [4]. Neither this lemma nor the result below settles the unrestricted ungraded tensor-embedding question for Leavitt algebras; compare [5,6].

## 3. Nonfullness already in the given two-graph example

**Theorem 3.1.** In [1, Example 6.7] there is no unital \(\mathbb Z^2\)-graded ring homomorphism \(A_\Lambda\to A_\Omega\), over any field. Consequently the pointed positive dimension-group homomorphism defined by \(R=(1,1)\) does not lift.

*Proof.* The source has two blue and two red loops at one vertex, each blue commuting with each red. In the target every edge switches the vertex \(v\) or \(w\). At \(v\) label the blue edges \(f_1,f_2\) and red edges \(e_3,e_4\) by bits in that order; at \(w\) use \(f_3,f_4\) and \(e_1,e_2\). If a blue-red pair has bits \((x,y)\), the red-blue pair with the same path has bits
\[
 \theta_v(x,y)=(y,x),\qquad \theta_w(x,y)=(1-x,1-y).
\]
These are precisely the eight printed relations, not an assumption identifying opposite edges. They define two-graphs: to reorder adjacent colours orient the blue-red squares towards red-blue. The inversion count decreases, distinct simultaneously applicable rewrites are disjoint, and each rewrite is a bijection preserving endpoints. Each specified colour order therefore encodes paths bijectively (sort it by any fixed adjacent swaps, then invert those swaps); this gives unique factorizations of arbitrary split degrees.

Now take **two-letter** monochromatic blocks; all such blocks are loops. Write \(B_P,R_P\) for blue and red blocks with bit pair \(P\). Moving two letters past two letters gives
\[
 B_P R_Q=R_{h_z(P)} B_{h_z(Q)},\qquad
 h_v(a,b)=(1-b,1-a),\quad h_w(a,b)=(1-a,1-b).              \tag{1}
\]
For clarity, for input \((a,b,c,d)\) at \(z\), compute \((r,s)=\theta_{\bar z}(b,c)\), \((m,n)=\theta_z(a,r)\), \((j,k)=\theta_z(s,d)\), \((l,i)=\theta_{\bar z}(n,j)\); the output is \((m,l,i,k)\). Substitution yields (1). Both \(h_z\) are involutions.

Let \(D=\bigoplus_{g\in 2\mathbb Z^2}(A_\Omega)_g\). This is exactly the algebra of the blocked graph, with degrees divided by two. Indeed the blocked paths satisfy the Kumjian–Pask relations in \(D\), and the resulting map from the blocked graph algebra is injective by graded uniqueness [2, Theorem 4.1], since each vertex remains nonzero. For surjectivity, span \(D\) by \(s_\mu s_{\nu^*}\) with degrees congruent modulo 2 coordinatewise. Use (KP4) at their common terminal vertex to append common suffixes of the unique degree in \(\{0,1\}^2\) making both degrees even. The resulting paths are products of blocks. Thus \(D=D_v\oplus D_w\), since all blocked paths are loops at their starting vertex.

There is a unital map \(D\to L_4\): project onto \(D_v\), send \(B_P\mapsto s_P,\ R_Q\mapsto s_{h_v(Q)}\), and the corresponding ghosts to the respective dual symbols. Equation (1) becomes equality of identical words; the dual square is its reverse and each colour gives a full Leavitt family. At fixed bidegree every path has a unique fixed-colour-order word; folding maps these words bijectively to ordinary words of the total block length. Thus all equal-degree orthogonality and vertex resolutions hold. This fold sends homogeneous block degree \((p,q)\) to ordinary degree \(p+q\).

If the alleged graded ring homomorphism existed, the blue two-letter words of the source and the red two-letter words would map into \(D\) and then into \(L_4\), giving two commuting unital homogeneous Leavitt families, both of size four and degrees \(1,-1\). For the mixed ghost commutations, for example, commuting a real red edge past the blue vertex resolution and using blue cancellation shows \(s_{\alpha_i^*}s_{\beta_j}=s_{\beta_j}s_{\alpha_i^*}\); the other orders follow by the same identities. Lemma 2.1 gives a contradiction. This argument never uses surjectivity of the proposed homomorphism or its linearity on scalars.

Finally both source adjacency matrices are \((2)\), and both target matrices are twice the transposition matrix. The row \(R=(1,1)\) intertwines, is positive, and sends the source unit to the target unit. The assertion on \(K_0^{\mathrm{gr}}\) follows. \(\square\)

The same obstruction gives nonfullness for each rank \(k>2\) by adding \(k-2\) independent commuting singleton loop directions to both graphs (categorical product with \(\mathbb N^{k-2}\)). The additional generators are central invertible Laurent variables, so the subalgebra of zero extra degree is the original algebra; a graded lift would restrict to a forbidden one.

## 4. An isomorphism unaccounted for by any shifted bridge

**Theorem 4.1.** Over \(\mathbb Q\) there exist two one-vertex three-graphs and a graded algebra isomorphism between their Kumjian–Pask algebras such that the induced pointed ordered dimension-group isomorphism admits no shifted bridging-matrix presentation.

*Proof.* Let \(G=\mathbb F_2^2\). Take the two seven-element \(G\)-sets
\[
 V=G\sqcup 3\{\ast\},\qquad
 W=\coprod_{0\ne c\in G} G/\ker(c\cdot -)\ \sqcup\{\ast\}.
\]
Here \(G\) acts on itself by translation. The fixed-point counts for every individual group element agree; the common fixed-point counts are three and one. The underlying permutation-character identity is the classical Klein-four Brauer relation with a trivial summand added on both sides; for background see [7].

For \(S=V,W\) use blue letters \(S\), one loop \(a\) of the second colour and one loop \(b\) of the third. They commute with each other, and \(a s=(a\cdot s)a,\ b s=(b\cdot s)b\), using the two standard generators of \(G\). Explicitly paths are triples \((w,u,v)\) with \(w\) a word on \(S\) and \(u,v\ge0\), with product
\[
 (w,u,v)(w',u',v')=(w\,[(u,v)\cdot w'],u+u',v+v').
\]
The action is through reduction modulo two, applied letterwise. Associativity follows from the group law. To split at a prescribed multidegree, split the word at the prescribed length and apply the inverse of the known prefix action to the suffix. Thus these are indeed source-free row-finite three-graphs.

Here is an explicit rational equivariant isomorphism \(C:\mathbb Q V\to\mathbb Q W\). In the regular orbit let \(r_c=\sum_{x\in G}(-1)^{c\cdot x}[x]\). Send the ordered four trivial vectors \(r_0\) and the three fixed letters in \(V\) to, respectively, the sums of the two letters in each of the three quotient orbits (in a fixed order) and the single fixed letter in \(W\). Send each nontrivial \(r_c\) to the difference of the two letters in the quotient for \(c\) (zero coset first). These are bases, by the four-character Hadamard matrix and three two-by-two sum/difference matrices. Equivalently \(C=B_W B_V^{-1}\) for these explicitly listed basis columns. Send each blue real edge \(s\) to \(\sum_t C_{ts}\,t\), each blue ghost to \(\sum_t(C^{-1})_{st}\,t^*\), and the two deterministic loop units and their inverses to their namesakes. The two inverse-matrix products give the two Leavitt frame identities. Equivariance gives the two real squares and their duals, while the deterministic loops commute. Iterating the same-colour identities in fixed colour order verifies (KP3) and (KP4) for paths. The inverse basis change is the inverse algebra map. This is a graded isomorphism fixing the unique vertex.

The dimension group is \(\mathbb Z[1/7]\) with unit 1 and the usual positive cone: the first transition is multiplication by 7; the other two are identity. The induced map is the identity, since it fixes the unit and commutes with shifts. In a presentation of this map by a nonnegative one-by-one matrix and a shift, the matrix entry must be \(7^j,\ j\ge0\): its product with an integral power of 7 is 1.

Suppose there is a coherent bridge on a state set \(X\) of that cardinality. The flips for \(a,b\) are permutations \(p,q\) of \(X\), and their square forces them to commute. After flipping the order of the output factors, the blue flip is a bijection \(f:V\times X\to W\times X\). Its squares with \(a,b\) give
\[
 f(a u,p x)=(a,p)f(u,x),\qquad f(bu,qx)=(b,q)f(u,x).
\]
Indeed move the deterministic colour past the input blue letter and state in the two orders defining a bridge. Choose an odd multiple \(m\) of the odd parts of both permutation orders. The commuting permutations \(p^m,q^m\) generate a finite 2-group on \(X\). Their common fixed-point count \(s\) is odd, since all nontrivial orbits have even size and \(|X|\) is odd. But the \(m\)th powers still act by \(a,b\) on the blue letters. Equivariance forces \(3s=s\) by counting simultaneous fixed points. This contradiction excludes **all** representatives, not merely the one-state representative. \(\square\)

This result does not claim that a two-graph lacks a bridge for every representative of some liftable map. Its force is the failure of necessity across higher ranks. Adding independent singleton directions preserves the no-bridge assertion by restriction and does not change the shift multipliers.

## 5. A finite-stage feasibility formulation

For finite vertex sets there is a general exact criterion if polynomial equations over \(F\), rather than just permutations, are allowed. It is an unbounded-depth criterion, not a graph-only classification or a decision algorithm.

Write \(P_{m,z}=\Omega^m z\). For a homogeneous degree \(g\) take rectangular arrays in
\[
 T(m,g)=\bigoplus_z \mathrm{Mat}_{P_{m+g,z}\times P_{m,z}}(F),\qquad m,m+g\ge0.
\]
The matrix unit with indices \(\alpha,\beta\) represents \(s_\alpha s_{\beta^*}\). These arrays inject into \(A_\Omega\): sandwich a putative zero combination by \(s_{\alpha^*},s_\beta\) to isolate each coefficient times its nonzero terminal vertex. Appending all common suffixes of degree \(d\) embeds \(T(m,g)\) in \(T(m+d,g)\). By (KP4) and the spanning monomials, every homogeneous element lies at a finite stage. To multiply arrays, expand until the column degree of the left factor equals the row degree of the right factor, then take usual matrix products. Sums and equalities at a common degree are tested by ordinary matrix operations after equalizing the stages.

**Proposition 5.1.** A given pointed positive module map \(h\) lifts to a unital graded \(F\)-algebra map if and only if, for some common denominator multidegree \(m\), there are arrays for each source vertex and for each real and ghost source edge in the corresponding degrees \(0,e_i,-e_i\), respectively, satisfying:

1. The vertex arrays are pairwise orthogonal idempotents summing to the identity; edge and ghost arrays have the prescribed vertex supports.
2. Every two-colour factorization square holds for edge products and for reversed ghost products. For each colour the ghost-real products are the Kronecker deltas times the terminal vertex arrays, and the sum of real-ghost products out of each vertex is that vertex array.
3. If \(r_v(z)\) is the ordinary matrix rank of the \(z\)-block of the vertex array for \(v\), then \([r_v,m]=h([\epsilon_v,0])\) in the target dimension group.

*Proof.* For necessity take the images under a lift and expand all finitely many arrays to a common denominator stage. A rank-one matrix unit at level \(m\) has the class of its terminal vertex at stage \(m\) (the homogeneous path implements precisely this shift), hence ranks give condition 3. Conversely, 2 makes a path or reversed ghost product independent of edge factorization: exchange adjacent colours until the colour order is fixed, using unique factorization to identify the resulting word. Equal-degree cancellation in that order gives (KP3); successive vertex resolutions give (KP4) by factorization. Conditions 1–2 therefore define the desired unital graded algebra map. Condition 3 gives agreement on vertices and hence all their shifts, which generate the dimension group. \(\square\)

The necessary direction also applies to unital graded ring homomorphisms not assumed to fix \(F\): only the finite images of edges, ghosts and vertices enter. The converse constructs a map fixing \(F\). Thus existence of a lift in either sense is equivalent here, although individual ring homomorphisms can differ on scalars.

## 6. A homological obstruction to Bergman realization

Here *Bergman algebra* means the unital algebra constructed from field-based Bergman presentations, as in Bergman [8, Theorem 6.2], or the graded realization of pointed monoids in Hazrat–Li–Preusser [9, Theorem 8.1]. A decisive property is **ordinary** heredity; graded heredity alone would not suffice. The ordinary terminology is also made explicit in Bilich–Hazrat–Nam [10, Theorem 2.2 and following definition]. The obstruction below addresses both Hazrat–Mukherjee–Pask–Sardar [1, Problem 7.3] and the Bergman-realization half of Bilich–Hazrat–Nam [10, Question 2.8, p. 6] (which separates Bergman realization from the distinct question of embedding into \(L_F(1,2)\); only the Bergman-realization question is resolved here).

**Proposition 6.1.** For a nonempty row-finite \(k\)-graph without sources and with finitely many vertices,
\[
  \mathrm{l.gl.dim}\, KP_F(\Lambda)\ \ge\ k .
\]

*Proof.* Write \({\bf1}=(1,\ldots,1)\). The finite graph of degree-\({\bf1}\) edges has an outgoing edge at each vertex and hence has a cycle \(\lambda\) of degree \(d=D{\bf1}\) for some \(D>0\). Infinite repetition of \(\lambda\) defines an infinite \(k\)-path \(x\): use its prefixes along a cofinal sequence and unique factorization. The set \(Y=\{y:\sigma^d y=y\}\) is nonempty and finite, since a member is determined by its single initial degree-\(d\) loop. Coordinate shifts restrict to commuting permutations of \(Y\): their positive powers multiply to the identity there (equivalently \(\sigma^{d-e_i}\) inverts \(\sigma^{e_i}\)). Some positive multiple of each coordinate direction thus fixes \(x\). The isotropy group \(H\) of \(x\) in the infinite-path groupoid is a subgroup of \(\mathbb Z^k\) containing these independent multiples; it is free abelian of rank \(k\).

We include the module argument to distinguish ordinary global dimension from groupoid homology with fixed coefficients. Let \(G\) be the Hausdorff ample path groupoid and \(A=F[G]\simeq KP_F(\Lambda)\) by the groupoid model [1, Section 2; 11]. For a left \(A\)-module \(N\) take its stalk \(N_x=\varinjlim_{x\in U}1_U N\), over shrinking compact open unit neighborhoods, with transition multiplication by the smaller idempotent. This is an exact functor to vector spaces, since each idempotent restriction is exact and filtered colimits of vector spaces are exact. The stalk carries an \(F[H]\)-action: an isotropy arrow acts on germs through the characteristic function of any compact open bisection containing it, whose germ is independent of that choice. This gives the usual exact stalk functor to \(F[H]\)-modules; Steinberg [12, Section 3, Theorem 3.4] treats unitary right modules, and the left-module formulation used here (with range fibres and left isotropy) follows immediately via the inversion anti-isomorphism \(a\mapsto[g\mapsto a(g^{-1})]\) on \(F[G]\).

The stalk of the left regular module \(A\) is \(F^{(r^{-1}(x))}\), the finitely supported functions on the range fibre. Restrict each function to that fibre. It has finite support there by compactness and the étale property, and each basis arrow is obtained from a compact open bisection. A compactly supported locally constant function vanishing on the fibre vanishes on some range neighborhood of \(x\), since the range of its compact nonzero support is compact and closed. This proves the identification. The left \(H\)-action on this fibre is free, by cancellation of arrows. Thus \(A_x\) is a free \(F[H]\)-module. The stalk preserves arbitrary direct sums and retracts, so sends projective \(A\)-modules to projective \(F[H]\)-modules.

Finally take the unit-space function module \(N=F_c(G^{(0)})\), with action
\((f\xi)(u)=\sum_{r(g)=u} f(g)\xi(s(g))\). Its stalk at \(x\) is the one-dimensional trivial \(F[H]\)-module by evaluation. Any projective resolution of \(N\) gives one of this trivial module. But \(F[H]\cong F[t_1^{\pm1},\ldots,t_k^{\pm1}]\), and the regular sequence \(t_1-1,\ldots,t_k-1\) gives a Koszul resolution; tensoring with \(F\) kills its differentials and gives \(\mathrm{Tor}_k(F,F)\cong F\). Hence \(\mathrm{pd}_A N\ge k\), as claimed. \(\square\)

For the tensor-product special case \(L_F(1,2)^{\otimes k}\), the lower bound \(\mathrm{l.gl.dim}\,L_F(1,2)^{\otimes k}\ge k\) already follows by iterating the Bell–Bergman / weak-global-dimension bound in Ara–Cortiñas [6, Example 5.2, pp. 7–8]; Proposition 6.1 extends the bound uniformly to all nonempty finite-vertex row-finite source-free \(k\)-graphs, including genuinely twisted higher-rank graphs.

**Corollary 6.2.** In the nonempty finite-vertex row-finite source-free class, the Bergman algebras in the sense just specified occur exactly in rank one (among positive ranks), resolving [1, Problem 7.3] and the Bergman-realization part of [10, Question 2.8] in this class. In rank one the Kumjian–Pask algebra is the ordinary Leavitt path algebra, with its usual Bergman realization [9,10]. In rank at least two Proposition 6.1 contradicts heredity.

With infinitely many vertices \(KP_F(\Lambda)\) has no global identity: every element is supported on finitely many range vertices on the left, while every vertex idempotent is nonzero. Thus it is not isomorphic as a ring to a unital Bergman algebra either. This last observation does not classify possible *nonunital*, directed-limit, or arbitrary-base variants of Bergman realization. Nor does the lower bound assert equality of global dimension.

## References

1. R. Hazrat, P. Mukherjee, D. Pask and S. K. Sardar, “Higher-rank graphs and the graded K-theory of Kumjian–Pask algebras,” *Annals of K-Theory* **11** (2026), 419–488, [DOI](https://doi.org/10.2140/akt.2026.11.419); numbering here follows [arXiv:2507.19879v3](https://arxiv.org/abs/2507.19879v3).
2. G. Aranda Pino, J. Clark, A. an Huef and I. Raeburn, “Kumjian–Pask algebras of higher-rank graphs,” *Trans. Amer. Math. Soc.* **365** (2013), 3613–3641, [preprint](https://arxiv.org/abs/1106.4361).
3. G. Arnone, “Lifting morphisms between graded Grothendieck groups of Leavitt path algebras,” *J. Algebra* **631** (2023), 804–829.
4. T. Hayashi, “On normalizers of C*-subalgebras in the Cuntz algebra O_n,” *J. Operator Theory* **69** (2013), 525–533, [article](https://jot.theta.ro/jot/archive/2013-069-002/2013-069-002-011.pdf).
5. N. Brownlowe and A. P. W. Sørensen, “\(L_{2,\mathbb Z}\otimes L_{2,\mathbb Z}\) does not embed in \(L_{2,\mathbb Z}\),” *J. Algebra* **456** (2016), 1–22, [preprint](https://arxiv.org/abs/1603.03618).
6. P. Ara and G. Cortiñas, “Tensor products of Leavitt path algebras,” [arXiv:1108.0352](https://arxiv.org/abs/1108.0352).
7. A. Bartel and T. Dokchitser, “Brauer relations in finite groups,” *J. Eur. Math. Soc.* **17** (2015), 2473–2512, [article](https://ems.press/journals/jems/articles/12387).
8. G. M. Bergman, “Coproducts and some universal ring constructions,” *Trans. Amer. Math. Soc.* **200** (1974), 33–88, [author's copy](https://math.berkeley.edu/~gbergman/papers/coproducts2.pdf).
9. R. Hazrat, H. Li and R. Preusser, “Bergman algebras: the graded universal algebra constructions,” [arXiv:2403.01703](https://arxiv.org/abs/2403.01703).
10. B. Bilich, R. Hazrat and T. G. Nam, “Embedding \(K\)-algebras into Leavitt algebra \(L_K(1,2)\),” [arXiv:2512.09241](https://arxiv.org/abs/2512.09241).
11. L. O. Clark and Y. E. P. Pangalela, “Kumjian–Pask algebras of finitely aligned higher-rank graphs,” *J. Algebra* **482** (2017), 364–397.
12. B. Steinberg, “Modules over étale groupoid algebras as sheaves,” *J. Aust. Math. Soc.* **97** (2014), 418–429, [preprint](https://arxiv.org/abs/1406.0088).

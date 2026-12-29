# Small separating sets for quiver semi-invariants: a connectivity distinction

**Abstract.** For a finite connected quiver over the complex numbers, finite or tame representation type is equivalent to the existence, in every dimension vector, of a separating set of size at most the dimension of the semi-invariant ring plus one. The forward implication is due to Skowroński and Weyman. For the converse, at four copies of a stable representation of negative Tits norm we restrict the separating equations to a Luna slice. The transverse representation contains a simultaneous-conjugation problem with at least two matrices, so Elmer's component bound applies. Without connectedness the stated equivalence is false: two disjoint inward four-stars are tame, but at the sum of their two null roots the exact minimum is twelve, against an allowed eleven.

## 1. The question

Write \(V_a=\bigoplus_{i\to j}\operatorname{Hom}(\mathbb C^{a_i},\mathbb C^{a_j})\), \(D_a=\prod_i GL_{a_i}\), and \(G_a=\prod_i SL_{a_i}\); a zero-dimensional factor is trivial. An arrow matrix changes by left multiplication at its head and inverse right multiplication at its tail. Write \(R_a=\mathbb C[V_a]^{G_a}\). A set in this ring is separating if equality on it is equivalent to equality on the whole ring, on every pair of complex points. Denote the least such cardinality by \(s(Q,a)\). There is no homogeneity requirement. Write \(P(Q)\) for the inequality \(s(Q,a)\le\dim R_a+1\) for every \(a\).

Elmer's Conjecture 1.8 [E] (updating the earlier Conjecture 4.2 of [E22], which literally wrote tame rather than finite or tame; both use the vertexwise special-linear action) asks whether \(P(Q)\) characterizes finite or tame representation type, and is our target. His definition takes finite quivers with no explicit connectedness or acyclicity condition, and [E, Proposition 1.6] similarly restates the Skowroński–Weyman ring theorem without its connectedness hypothesis. The acting group in this question is special linear **at every vertex**, not the full base-change group. The distinction is essential even on a tree.

**Theorem.** (a) For connected finite quivers, \(P(Q)\) holds exactly in finite or tame type. More precisely, every connected wild quiver has a positive integral vector \(d\) such that for every \(p\ge4\)
\[
 s(Q,pd)\ \ge\ \dim R_{pd}+p-1 .
\]
(b) Every wild, possibly disconnected quiver fails \(P\). But a disjoint union of \(k\) copies of the inward four-star has a vector \(a\) for which \(\dim R_a=5k\) and \(s(Q,a)=6k\). Thus two components disprove the equivalence for unrestricted finite quivers.

We first prove the counterexample independently of the wild assertion.

## 2. A tame example with exact minimum

Use the star on one central vertex and four leaves, with every arrow pointing to the center. Its underlying graph is affine \(D_4\), so it is tame. At dimension vector \((2;1,1,1,1)\), the action is that of \(SL_2\) on a \(2\times4\) matrix of columns. Write \(b_{ij}(A)=\det(A_i,A_j)\) for \(1\le i<j\le4\). The first and second fundamental theorems for \(SL_2\) give the six brackets with the single Plücker relation
\[
 b_{12}b_{34}-b_{13}b_{24}+b_{14}b_{23}=0.
\]
In particular the ring has dimension five. For a disjoint union, representation spaces and groups are products, and the invariant ring is the tensor product of the component rings (take invariants one group at a time). Thus its dimension is \(5k\), and the union of the brackets separates, giving the upper bound \(6k\). Indecomposables on a disjoint union live on one component, so this union remains tame.

For the lower bound, work on the **doubled** representation space, a product of \(k\) affine spaces of \(4\times4\) matrices. In one block stack the two matrices as \(Y=(A;B)\). Put \(J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\), \(\Omega=\operatorname{diag}(J,-J)\). The six upper entries of \(Y^t\Omega Y\) are exactly \(b_{ij}(A)-b_{ij}(B)\). Their common zero set in all blocks is the separating variety. The symplectic group of \(\Omega\) here is an *auxiliary* group on the doubled space, not a change to the quiver action.

For \(Sp_4\) on four columns the symplectic first fundamental theorem gives the six Gram entries as generators. They are algebraically independent: every alternating form on \(\mathbb C^4\) is congruent to a sum of zero, one or two symplectic planes and hence occurs as \(Y^t\Omega Y\). Thus for the product of these symplectic groups the invariant subring of the ambient polynomial ring \(T\) is a polynomial ring \(B=\mathbb C[z_1,\ldots,z_{6k}]\) in the Gram entries. This identifies the separating variety with the nullcone of this auxiliary action, including all singular and zero-rank strata.

Here is the lower-bound argument explicitly (the nullcone principle is [JPSW, Theorem 1.1]). Reynolds averaging splits \(B\hookrightarrow T\) as a map of \(B\)-modules. Localizing the splitting at products of the \(z_i\) gives a split injection of Čech complexes and on cohomology. For \(m=6k\), the top class \(1/(z_1\cdots z_m)\) in \(H^m_{(z)}(B)\) is nonzero: its Laurent monomial has a negative exponent in every variable, whereas a sum from the preceding localizations has no such monomial. Hence \(H^m_{(z)T}(T)\ne0\). Local cohomology depends only on the radical of its support ideal; an ideal generated up to radical by fewer than \(m\) elements has zero cohomology in degree \(m\), by its shorter Čech complex. If \(S\) separates, its differences on the two copies cut out precisely this support, by the Nullstellensatz. Therefore \(|S|\ge m\). For a single star (\(k=1\)), \(s=6\) already follows as a direct corollary of Dufresne–Kraft [DK, Remark 4.2 and Corollary 4.6] because a five-element separating set would force the singular Plücker cone to be isomorphic to affine five-space; however, that argument does not add across components (it gives only \(s>5k\)). The auxiliary \(Sp_4^k\) nullcone Čech bound establishes the sharp mixed-component minimum \(s=6k\), excluding even arbitrary nonhomogeneous, mixed-component choices of eleven functions for two stars, not just subsets of the displayed generators.

## 3. Stable representations in the wild case

Let \(Q\) be connected and wild, with \(r\) vertices. Set
\[
 \langle u,v\rangle=\sum_i u_iv_i-\sum_{i\to j}u_iv_j,\quad
 q(u)=\langle u,u\rangle,\quad (u,v)=\langle u,v\rangle+\langle v,u\rangle.
\]
Let \(A\) be the symmetric adjacency matrix, counting both ends of a loop at its vertex. By the Gabriel–Nazarova–Donovan–Freislich representation-type classification and Smith’s spectral classification of the finite/affine graphs, \(A\) has spectral radius greater than two: connected underlying graphs of spectral radius at most two are the finite and affine diagrams, including the single loop and the double edge in these conventions. In detail, a loop alone has radius two and any connected proper enlargement has larger radius by strict Perron monotonicity; the same holds for a double edge, and higher multiplicities have radius greater than two. The remaining case is the usual simple-graph classification. The quiver finite/tame classification is independent of orientation here. A positive Perron vector for \(A\) satisfies \((2I-A)d<0\) strictly coordinatewise. Its nearby positive rational vectors retain the inequalities; clear denominators. In fact it suffices below that \(c=(2I-A)d\le0\) is nonzero, with all \(d_i>0\).

For integral \(0\le b\le d\), not zero or \(d\), put \(x_i=b_i/d_i\), \(h=d-b\). Expansion gives
\[
 (b,h)=\sum_i d_i c_i x_i(1-x_i)
       -\sum_{i\to j}d_i d_j(x_i-x_j)^2<0.                 \tag{1}
\]
If the ratios are not constant, a non-loop edge has unequal endpoint ratios; if they are constant, the common value lies strictly between zero and one and some \(c_i<0\). Also \(2q(d)=d^tc<0\).

Take the integral weight \(\theta(b)=\langle d,b\rangle-\langle b,d\rangle\). The projective incidence over \(\prod_i\operatorname{Gr}(b_i,d_i)\) of representations preserving the chosen subspaces has dimension
\[
 \dim V_d+\sum_i b_i h_i-\sum_{i\to j}b_i h_j
     =\dim V_d+\langle b,h\rangle.
\]
Indeed the forbidden lower-left block on each arrow is independent of all other arrows. If \(\theta(b)\ge0\), then \(\langle b,h\rangle\le\langle h,b\rangle\), so (1) implies \(\langle b,h\rangle<0\). Avoid the finitely many proper closed incidence images for these \(b\). The resulting representation \(W\) has weight zero and all its nonzero proper subrepresentations have negative weight. It is therefore stable. Its endomorphisms are scalars: a nonzero noninvertible endomorphism would have nonzero proper kernel and image, both of negative weight, contradicting additivity. Applying this to an endomorphism minus an eigenvalue proves the claim. (For connected acyclic wild quivers, the Perron-cone choice and existence of a stable representation of negative Tits norm for this skew Euler weight already appear in Reineke [Re, §5, Lemma 5.1 and Theorem 5.2]; we retain the direct proof above because no acyclicity hypothesis is needed here, and [Re] does not address separating sets.)

## 4. The special-linear slice, and why its obstruction transfers

Put \(x=W^{\oplus p}\in V_{pd}\), \(D=D_{pd}\), \(G=G_{pd}\). Its \(G\)-orbit is closed. Here are details to address the distinction from closed **ordinary** quiver orbits. Weight-zero semistable representations (all subweights nonpositive) form an abelian category: for a map between such objects its image has weight at once nonnegative as quotient and nonpositive as subobject, so image and kernel have weight zero and are semistable, and so is the cokernel. A stable object is simple in this category. A subrepresentation of the direct sum \(x\) has nonpositive weight by intersecting successively with summands; a weight-zero subrepresentation is therefore a subobject of the semisimple object \(W^{\oplus p}\) in this category and splits.

For any one-parameter subgroup of \(G\) admitting a limit on \(x\), its descending weight filtration is by subrepresentations. If its integer weights lie in \([L,U]\), the sum of the dimensions at vertex \(i\) of the filtration steps from \(L+1\) to \(U\) equals the sum of weights there minus \(Lpd_i\). The former sum of weights is zero since the determinant is one. Thus the sum of the \(\theta\)-weights of these steps is zero, and each is nonpositive; every step splits as above. In a splitting of this filtration by subrepresentations, the associated graded is \(x\). More precisely the splitting gives at each vertex a filtered change of basis inducing the identity on every graded quotient, hence of determinant one, identifying \(x\) with the one-parameter limit. The affine Hilbert–Mumford closed-orbit criterion now gives closedness under \(G\).

The \(D\)-stabilizer is \(GL_p\), acting as \(1_{W_i}\otimes g\). The stabilizer \(H=G_x\) imposes \((\det g)^{d_i}=1\) at every vertex, so \(H/SL_p\simeq\mu_{\gcd_i d_i}\) is finite while \(GL_p/H\simeq\mathbb G_m\) via a power of the determinant; nevertheless \(H\), \(SL_p\), and \(GL_p\) have the exact same conjugation image \(PGL_p\) on \(\operatorname{End}(\mathbb C^p)\), hence identical invariants and separating varieties. The normal quotient to the \(D\)-orbit is
\[
 \operatorname{coker}\left(\bigoplus_i\operatorname{End}(W_i)
 \longrightarrow\bigoplus_{a:i\to j}\operatorname{Hom}(W_i,W_j)\right)
 \otimes\operatorname{End}(\mathbb C^p).
\]
The map sends \((u_i)\) to \((u_jW_a-W_a u_i)\); its kernel has dimension one. Hence the multiplicity of the matrix representation in this quotient is \(n=1-q(d)\ge2\). This is the familiar local-quiver formula (compare [Sh, §5, (9)]); the displayed differential proves it without an acyclicity hypothesis.

The extra part \(T_x(Dx)/T_x(Gx)\) is a *trivial* \(H\)-module of dimension \(r-1\): modulo the traceless Lie algebras the vertexwise trace map is onto \(\mathbb C^r\), and the Lie algebra of \(D_x\) contributes precisely the line spanned by \((d_i)_i\), since the vertex traces of \(1\otimes u\) are \(d_i\operatorname{tr}u\). All adjoint actions on the trace quotient are trivial. Reductivity of \(H\) splits the normal sequence. A normal complement \(N\) to the \(G\)-orbit thus has representation
\[
  N=\mathbb C^{r-1}_{\rm triv}\oplus\operatorname{Mat}_p^n.
\]

We spell out the local transfer; a representation embedding or a subvariety of the global separating variety of the right dimension would not suffice. By the linear form of Luna's étale slice theorem for a closed orbit in characteristic zero [Lu; Sh, §2], an invariant open neighborhood of zero in \(N\), translated by \(x\), induces an étale morphism \(U\to V_{pd}//G\) from a saturated quotient open neighborhood \(U\) of the origin of \(N//H\). Its diagonal is an open immersion into \(U\times_{V_{pd}//G}U\). Consequently, as reduced germs at the pair of origins (without claiming global injectivity on \(U\)), having equal images in the global quotient is the same closed relation as having equal images in the slice quotient. Indeed the complement of the diagonal is relatively closed in the fiber product and misses this pair; remove it in an ambient open neighborhood, then pull back to the slice squared. Therefore restrictions of the differences of **any global separating set** cut out the germ of the slice separating variety in \(N^2\). The dimension of the global quotient also equals that of the slice quotient, since the quotient morphism just described is étale and both quotients are irreducible.

For the loop action, [E, Theorems 1.13–1.14] gives an irreducible component of codimension \((n-1)p^2+p\) in the doubled matrix space for every \(p\ge4,n\ge2\). Every component passes through zero: connected scalar dilations preserve each of the finitely many components and contract to zero. In \(N^2\) the relation is the product of this loop relation with the diagonal on \(\mathbb C^{r-1}\), so that component has codimension \((n-1)p^2+p+r-1\) also at zero. Krull's height theorem in the local polynomial ring bounds this by the number of global differences. Meanwhile the slice quotient has dimension \((n-1)p^2+1+r-1\), by [E, Proposition 1.11]. Subtraction gives the asserted excess \(p-1\). In particular \(p=4\) suffices for every connected wild graph and every orientation.

## 5. Scope and antecedents

For connected finite or tame quivers, Skowroński–Weyman [SW, Theorem 1] already gives a polynomial or hypersurface *ring* for all dimension vectors, hence generators of the required size. Their theorem explicitly assumes connectedness; the Euclidean case includes oriented cycles (see also [DT, Introduction]). The single loop, even directly, has polynomial ring generated by the characteristic coefficients. Its one-dimensional modules already form an infinite family, so the unrestricted converse in [E, Proposition 1.7] for polynomial separating sets alone cannot be used. The finite-type polynomial assertion is already implicit in Sato–Kimura's open-orbit theorem. No purported converse from a non-hypersurface ring to a non-hypersurface separating set was used. Dufresne–Kraft's Corollary 4.6 about polynomial separating algebras does not supply such a converse for hypersurfaces. For a wild disconnected quiver there is a wild component, since indecomposables have connected support; take the wild witness there and dimension zero elsewhere.

Elmer proves the loop case in Theorem 1.15 and the parallel-arrow Kronecker case in Theorem 6.1, the latter using Domokos's restriction by an identity matrix. That construction is not itself a general wild-tree reduction. Here the stable point, not an arbitrarily chosen contracted tree, produces the loops; the distinction between the special-linear and general-linear orbit tangents accounts for the harmless but necessary \(r-1\) directions.

### References

- [E] J. Elmer, *The separating variety for matrix invariants*, [arXiv:2508.13865v1](https://arxiv.org/abs/2508.13865v1), §§1 and 6. [E22] J. Elmer, *The separating variety for matrix semi-invariants*, [arXiv:2211.17088v1](https://arxiv.org/abs/2211.17088v1) / [Linear Algebra Appl. 674 (2023), 466–492](https://doi.org/10.1016/j.laa.2023.06.012), and *The separating variety for 2 × 2 matrix invariants*, [Linear Multilinear Algebra 72 (2024), 389–411](https://doi.org/10.1080/03081087.2022.2158300).
- [SW] A. Skowroński and J. Weyman, [*The algebras of semi-invariants of quivers*](https://doi.org/10.1007/BF01234798), Transform. Groups 5 (2000), 361–402, Theorems 1 and 21. [DT] C. Di Trapano, [*The algebras of semi-invariants of Euclidean quivers*](https://arxiv.org/abs/1006.5813), Introduction; her alternative proof assumes no oriented cycles.
- [Lu] D. Luna, [*Slices étales*](https://www.numdam.org/item/MSMF_1973__33__81_0/), Mém. Soc. Math. France 33 (1973), 81–105. [Sh] D. A. Shmelkin, [*Locally semi-simple representations of quivers*](https://arxiv.org/abs/math/0502156), §§2,5,8. See also J. Adriaenssens and L. Le Bruyn, [*Local quivers and stable representations*](https://arxiv.org/abs/math/0010251), on the local-quiver model for semistable moduli.
- [JPSW] J. Jeffries, V. Pandey, A. K. Singh and U. Walther, [*The arithmetic rank of determinantal nullcones*](https://arxiv.org/abs/2509.20470v2), Theorems 1.1 and 3.1. The general nullcone rank principle is theirs; the separating-relation identification is the application here.
- H. Derksen and J. Weyman, *An Introduction to Quiver Representations*, AMS, 2017; H. Derksen and G. Kemper, *Computational Invariant Theory*, 2nd ed., in particular the bracket-ring presentation. E. Dufresne, *Separating invariants and finite reflection groups*, Adv. Math. 221 (2009), Theorem 2.1. [DK] E. Dufresne and H. Kraft, *Invariants and separating morphisms for algebraic group actions*, Math. Z. 280 (2015), Remark 4.2 and Corollary 4.6.
- [Re] M. Reineke, *Expander representations of quivers*, Forum Math. Sigma 14 (2026), e132, [doi:10.1017/fms.2026.10284](https://doi.org/10.1017/fms.2026.10284), §5, Lemma 5.1 and Theorem 5.2.

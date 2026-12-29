# Local unit-additivity is not inherited from the irreducible components

## Abstract

We answer Neil Epstein's question on irreducible components negatively. Over the algebraic closure of any finite field there is a connected **quasi-affine** counterexample with just two irreducible components. It is obtained by attaching an affine line at two points of a punctured product of determinantal cones. A second example works over every field. In contrast, the assertion holds in the affine case; over an algebraically closed field every reduced projective variety is locally unit-additive, even without a hypothesis on its components.

## 1. The question and two elementary tests

All varieties below are separated, reduced schemes of finite type over the stated field; reducible varieties are allowed. A ring is *unit-additive* if the sum of any two units is a unit or a nilpotent. A scheme is *locally unit-additive* if it admits **some** open affine cover by spectra of such rings [E, Definition 3.12]. The property is not preserved by passage to arbitrary open subsets: the affine line is such a chart, but its punctured line is not. Epstein's Question 2 asks whether local unit-additivity of every irreducible component suffices for a connected variety.

In a reduced ring a unit equal to 1 at a point but not identically 1 obstructs unit-additivity: its difference from 1 is neither invertible nor nilpotent. More generally, over an algebraically closed field a nonconstant unit on a nonempty reduced affine variety obstructs unit-additivity: subtract its nonzero value at a closed point. Conversely, if all units are scalars, the ring is unit-additive.

## 2. A quasi-affine counterexample with two components

**Theorem 1.** Let k be the algebraic closure of a finite field. There is a connected quasi-affine k-variety X, with irreducible components of dimensions six and one, both locally unit-additive, for which no affine open containing the generic point of the one-dimensional component is unit-additive.

Write C for the affine cone of two-by-two matrices of rank at most one, v for its zero matrix, and e for the matrix whose sole nonzero entry is a 1 in the upper left. Set

$$W=C\times C,\qquad Y=W\setminus\{(v,v)\},\qquad a=(v,e),\quad b=(e,v).$$

We first establish two facts about Y.

**Lemma 1.** Y is locally unit-additive over every algebraically closed field.

*Proof.* Write a rank-one matrix as the outer product of vectors s and z in affine two-space. On the nonzero cone the two vectors are nonzero and the factorizations form the orbits of
$$\lambda(s,z)=(\lambda s,\lambda^{-1} z).$$
The quotient onto the nonzero cone is a Zariski locally trivial multiplicative-group torsor: on a chart with a specified nonzero matrix entry one can normalize the corresponding coordinate of s to 1 and solve uniquely for the other coordinates.

Use the polynomial
$$F=s_0z_1^2-s_1z_0^2.$$
It is irreducible (primitive linear in the s variables, with relatively prime coefficients), vanishes whenever either vector is zero, and has weight −1 under the action. Thus the invariant open where F is nonzero descends to an open V of the nonzero cone. This V is affine: scaling by the unique scalar F gives a section identifying V with the closed affine hypersurface F=1. The local trivializations just described make that identification a morphism in both directions. Every unit of its coordinate ring pulls back to a unit of the polynomial ring localized at F. By unique factorization such a unit is a scalar times an integral power of F. Invariance forces the power to be zero. Changes of basis in the two vector spaces move these V's over the entire nonzero cone: the nonzero rank-one matrices form one orbit, and the translates cover closed points, hence all points.

If A is the domain of any of these affine charts, the coordinate ring of its product with C has nonnegative matrix-degree grading, degree zero part A, and is a domain (the cone is geometrically integral). Degrees of products add, so its units are exactly those of A. Such products in the two orders cover Y. ∎

**Lemma 2.** If V is an affine open of Y containing both a and b, then V admits a nonconstant regular unit.

*Proof.* W is normal: its coordinate ring is the invariant subring of the polynomial ring in two pairs of vector pairs under the two independent scaling tori. Indeed, an invariant monomial pairs the same number of s and z coordinates in each block, hence is a product of matrix entries. The only relation within a block is the determinant (equivalently, the rank-one parametrization is dominant on that irreducible hypersurface); the blocks use disjoint variables. Normality follows directly: an element of the fraction field of the invariant ring integral over it belongs to the polynomial ring by normality and remains invariant.

As an open subset of W, V is a strict open subset since it omits (v,v). Its complement contains a prime divisor Z: otherwise normality extends all regular functions from V to W across the codimension-at-least-two complement, and the inclusion of these two affines, inducing an isomorphism of coordinate rings, would be an isomorphism.

Consider the factorization morphism
$$\pi:\mathbb A^8\longrightarrow W.$$
Over the locus T on which both matrices are nonzero it is a Zariski locally trivial two-dimensional torus torsor. The missing loci have codimension three in W. Hence Z meets T, and the closure of the inverse image of Z∩T in affine eight-space is an irreducible hypersurface: locally over T it is the product of the divisor with a torus. Write its irreducible equation as G. Its image under π is contained in Z by continuity. Each torus translate of G differs by a scalar; equivalently it has a single integral weight in each block (the monomials in a semi-invariant polynomial have the same weight). If its first weight is nonzero, every monomial vanishes when all four coordinates of the first block vanish. Then the image of the hypersurface contains the whole first-vertex stratum {v}×C, including a, impossible. The second weight is zero by the same argument using b. Consequently G is invariant, say G=f∘π for a regular function f on W. The map π is surjective on closed points, even along the vertex strata. Thus V(f) is contained in Z; it contains the dense Z∩T and hence is exactly Z set-theoretically. Now f is nonconstant and invertible on V. ∎

*Proof of Theorem 1.* Attach L=Spec k[t] to W by identifying 0 with a and 1 with b, as **two reduced points**. Explicitly the resulting affine scheme has ring
$$ B=k[W]\times_{k\times k}k[t],$$
where the arrows evaluate at (a,b) and (0,1), respectively. They are surjective by the Chinese remainder theorem. Thus the branches embed as closed subschemes, cover Spec B, and have just the indicated reduced intersection. The ring is reduced as a subring of the product. It is of finite type: the product of the two coordinate rings is finite as a B-module (adjoin the two complementary idempotents; both projections are surjective), so Artin–Tate applies. Remove the single closed point (v,v) on the W branch to obtain X. This is explicitly quasi-affine and separated. Its two components are Y and L, connected through the attaching points and locally unit-additive by Lemma 1 and the polynomial-ring unit test. In particular no geometric existence theorem for a pinching is required for this example.

Let U be any affine open of X containing the generic point of L. Write J=U∩L, a nonempty open. If U misses either attaching point c on L, then t−c is a nonconstant unit on J. Multiply it by a scalar to give it value 1 at the other attaching point if that point is present. It therefore glues to 1 on U∩Y. This is a nonconstant unit on U.

If U contains both attaching points, V=U∩Y is affine because Y is closed in X. Take f from Lemma 2. The two nonzero values f(a),f(b) have finite multiplicative order in k. A common positive power of f is 1 at both points, but is still nonconstant: a nonconstant element of a function field over an algebraically closed field cannot have a constant positive power. Glue that power to 1 on J. In either case the section and its inverse both glue (the rings form a fibre product on the overlap), and the test of Section 1 rules out unit-additivity. ∎

## 3. A counterexample independent of the ground field

Here is a complementary construction that does not use torsion of multiplicative groups. Let Y₀ be the split smooth complete toric threefold of Oda's type [7–5]. For specificity, its rays are

$$e_1,e_2,e_3,(-1,-1,-1),(-1,-1,0),(0,-1,-1),(-1,0,-1),$$

in that order. Its ten maximal cones are
$$123,127,136,167,235,257,356,456,457,467.$$
The fan and its nonprojectivity are recorded explicitly in [FS, Example 4.1]. In particular the signed wall relations for walls 17, 25 and 36 are respectively
$$v_2+v_6-v_1-v_7=0,\quad v_3+v_7-v_2-v_5=0,\quad v_1+v_5-v_3-v_6=0.$$
Their coefficient vectors sum to zero, whereas a strictly convex support function would make all three corresponding inequalities strict in the same direction. This obstruction is independent of the field. Every maximal cone is a lattice basis, so the ten charts are affine three-spaces. Let S consist of their ten torus fixed points, which are rational even before extending scalars.

**Lemma 3.** No affine open of Y₀ contains S.

*Proof.* First extend to an algebraically closed field. If an affine open V contained S, its torus translates would cover Y₀: their union is invariant, and every nonempty invariant closed subset of a complete toric variety contains a fixed point (orbit closures contain the fixed points of maximal cones containing the orbit cone). For each closed point y the torus elements g with gy in V form a nonempty open of the torus. For every finite collection of points, these opens have nonempty intersection, so the collection lies in a single translate of V. Considering closed specializations gives the same statement for arbitrary finite subsets. By the Chevalley–Kleiman criterion for normal varieties [B, Corollary 2], Y₀ is quasi-projective. A proper quasi-projective variety is projective, a contradiction. An affine open over the original field containing S would remain such after base change. ∎

**Theorem 2.** Over every field there exists a separated connected reduced finite-type variety, all of whose components are locally unit-additive, that is not itself locally unit-additive.

*Proof.* Let T be the reduced union of ten coordinate axes in affine ten-space, with common origin o. Form the pushout of Y₀ and T along ten disjoint rational points by identifying the point of coordinate 1 on each axis with its assigned member of S. Both maps from the finite attaching scheme are closed immersions. In [St, Situation 37.67.1 (Tag 0ECI)], the affine-open existence hypothesis is required per fiber of $S \to T$, not simultaneously for all of $S$: here each nonempty fiber in $Y_0$ is a single rational fixed point $s_i$, which lies in its own affine 3-space torus chart. Thus the pushout exists as a scheme; both inclusions are closed immersions, their intersection is the stipulated reduced scheme, and the structure sheaf is the equalizer of restrictions [St, Tags 0B7M and 0E25]. The pushout is separated over the field and locally of finite type [St, Tags 0E26 and 0E27]. It is quasi-compact, being a union of two quasi-compact closed subschemes, hence finite type. The equalizer description shows it is reduced; its irreducible components are Y₀ and the ten axes, all locally unit-additive, and it is connected.

Any affine open U containing o meets Y₀ in a closed affine subscheme that is open in Y₀. By Lemma 3 it misses some marked point. On the corresponding axis take 1−t, where t is its affine parameter, and take the constant 1 everywhere else. These sections and their reciprocals glue: at the shared origin their values agree; the other end of the exceptional axis is absent. More precisely the axis ring of T embeds in the product of the axis rings with image the tuples having equal constant terms, and this equality of sheaves persists on restriction. The resulting unit minus 1 vanishes at o but restricts to the nonzero polynomial −t on a nonempty open of that axis. Hence it is neither a unit nor nilpotent. None of the affine neighborhoods of o qualifies. ∎

This second construction is not quasi-projective, since the closed subvariety Y₀ is proper and not projective. The first construction, by contrast, works inside an affine variety with just one point removed. No assertion about quasi-affine counterexamples over every characteristic-zero field is needed for either theorem.

## 4. Positive boundaries

**Affine varieties.** For affine X each irreducible component is connected and affine. Local unit-additivity therefore implies unit-additivity of its ring by [E, Corollary 3.9]. Applying [E, Proposition 6.1] gives the affirmative conclusion when X is connected. Neither algebraic closedness nor a special hypothesis on the characteristic is required.

**Projective varieties.** Over an algebraically closed field, every reduced projective variety X is locally unit-additive. We include the argument, since simply controlling global units on a proper variety would not suffice. Fix a closed point x and a projective embedding. For the components of dimension at least two choose a common general hyperplane H avoiding x and all intersection points involving a one-dimensional component and a different component (a finite set). On the *normalization* of each higher-dimensional component its inverse image has irreducible support: apply Bertini irreducibility for irreducible support in arbitrary characteristic to the basepoint-free pullback system, whose map has image of dimension at least two and is birational onto that image [St, Lemma 37.32.3 (Tag 0G4F) and Situation 33.47.2 (Tag 0G47)]. There are only finitely many such conditions. Its complement in each original component is affine. A unit there pulls back to a rational function on the normalization whose divisor is supported on this one prime. Either it or its inverse has no poles in codimension one, hence is regular on the whole proper normal variety, hence constant. Pullback is injective.

For each curve component omit instead just one smooth point distinct from x and all attaching points. Its complement is affine, since a positive-degree effective Cartier divisor on a projective integral curve is ample. A unit on it is constant by pulling back to the normalization, on which only the one point over the omitted smooth point is missing. Isolated zero-dimensional components cause no issue. Remove from $X$ the closed union $D = \bigcup_{\dim X_i \ge 2} (H \cap X_i) \cup \bigcup_{\dim C_j = 1} \{p_j\}$ (not $H \cap X$ indiscriminately). The resulting open $U = X \setminus D$ contains $x$ and has exactly the indicated traces on the components (since $H$ avoids all attaching points involving curve components). It is affine: the finite disjoint union of its closed affine components maps finitely and surjectively to it, and affineness descends under a finite surjection [St, Tag 01ZT]. (For classical background on units of affine opens via boundary divisors on normal varieties, see also [F, Lemmas 1.1–1.3].) On each connected component of U the units are scalars: the scalar values on meeting irreducible components agree and the scheme is reduced. These connected components are open affine unit-additive neighborhoods. Covering the closed points covers X, since X is of finite type over a field. This also answers the projective subquestion in Epstein's Question 1; it does not identify all nonprojective varieties with constant global units.

## References

[B] O. Benoist, “Quasi-projectivity of normal varieties,” *Int. Math. Res. Not.* 2013, no. 17, 3878–3885. [Preprint](https://arxiv.org/abs/1112.0975).

[E] N. Epstein, “Fundamental algebraic sets and locally unit-additive rings,” *J. Pure Appl. Algebra* 229 (2025), no. 11, 108112. [Version 2](https://arxiv.org/abs/2502.20544v2), [journal](https://doi.org/10.1016/j.jpaa.2025.108112).

[FS] O. Fujino and H. Sato, “On non-projective complete toric varieties,” Example 4.1, pp. 7–8, after T. Oda. [Authors' paper](https://www.math.kyoto-u.ac.jp/~fujino/toric-projectivity11.pdf).

[F] Timothy J. Ford, "The Group of Units on an Affine Variety," [arXiv:1303.5687](https://arxiv.org/abs/1303.5687), Lemmas 1.1–1.3.

[St] The Stacks Project: [pinching situation](https://stacks.math.columbia.edu/tag/0ECI), [closed pushouts](https://stacks.math.columbia.edu/tag/0B7M), [equalizer pushouts](https://stacks.math.columbia.edu/tag/0E25), [separatedness](https://stacks.math.columbia.edu/tag/0E26), [finite type](https://stacks.math.columbia.edu/tag/0E27), [Bertini irreducibility](https://stacks.math.columbia.edu/tag/0G4F) ([Section 37.32](https://stacks.math.columbia.edu/tag/0G4C), [Situation 33.47.2](https://stacks.math.columbia.edu/tag/0G47)), and [affineness under finite surjections](https://stacks.math.columbia.edu/tag/01ZT).

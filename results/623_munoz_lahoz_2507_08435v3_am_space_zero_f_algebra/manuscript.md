# When does an AM-space admit a nonzero multiplication?

**Abstract.** A real AM-space admits a nonzero \(f\)-algebra product if and only if it contains a nonzero norm-closed order ideal lattice isomorphic to a space of continuous functions vanishing at infinity. Equivalently, some nonzero closed ideal has its unit ball contained in one order interval of the ambient space. The interval need not have its endpoints in the ideal, and no projection-band or complementation assumption is required. This answers the last question of Muñoz-Lahoz. The proof localizes his representation of all multiplications and constructs a multiplication from two positive vectors.

## 1. Statement

All lattices and algebras are real. An AM-space is a Banach lattice satisfying
\[
 \|a\vee b\|=\max(\|a\|,\|b\|)\qquad(a,b\geq0).
\]
An \(f\)-algebra product is an associative bilinear multiplication taking positive pairs to positive elements and satisfying \(a\wedge b=0\Rightarrow(ca)\wedge b=(ac)\wedge b=0\) for \(c\geq0\). A unit or contractivity assumption is not part of the definition. Write \(I_u=\{x: |x|\leq t u\text{ for some }t\geq0\}\), for \(u\geq0\), and let \(B_J\) denote the closed unit ball of a subspace with its inherited norm.

**Theorem.** For an AM-space \(X\), the following are equivalent.

1. There is a nonzero \(f\)-algebra product on \(X\).
2. There are \(u,v\in X_+\), with \(v\neq0\), such that
   \[
      v\wedge(x-u)^+=0\qquad(x\in B_X,\ x\geq0).
      \tag{1}
   \]
3. There are a nonzero norm-closed order ideal \(J\) and \(u\in X_+\) such that \(B_J\subseteq[-u,u]\).
4. Some nonzero norm-closed order ideal of \(X\) is contained in a principal order ideal of \(X\).
5. Some nonzero norm-closed order ideal of \(X\) is Banach-lattice isomorphic to \(C_0(L)\) for a locally compact Hausdorff space \(L\).

The isomorphism in (5) need not be isometric. Thus the zero-product spaces are exactly those in which **no nonzero closed order ideal is contained in a principal order ideal**. In (3) and (4) the bound belongs to \(X\), not necessarily to \(J\). These tests ask about the given order and norm alone. They are invariant under an equivalent lattice renorming that preserves the AM property. For the zero space none of the five conditions holds.

## 2. Local order bounds on rays

Let \(K\) be the weak-star compact space of lattice homomorphisms \(p:X\to\mathbb R\) of norm at most one, \(K^*=K\setminus\{0\}\), and \(S=\{p\in K:\|p\|=1\}\). Identifying \(x\) with \(p\mapsto p(x)\) realizes \(X\) lattice isometrically and onto as the space of continuous, positively homogeneous real functions of degree one on \(K\) [1, Corollaire 1.31; 2, §2]. Degree refers to positive dilations remaining in the domain. Evaluation on the rays detects order.

We use the weight theorem [2, Theorem 2.4], following the published version of [2] (where the indicator factor is \(\chi_{K^*}\); arXiv version 3 contains a typographical misprint \(\chi_{\{0\}}\) in Lemma 2.3 and Theorem 2.4 that is inconsistent with the raywise proof there): the products correspond to continuous nonnegative degree-minus-one functions \(F\) on \(K^*\) with bounded restriction to \(S\). In these coordinates the product equals \(F(p)p(x)p(y)\) for \(p\ne0\) and is zero at the origin. There is no assertion that \(F\) is bounded on \(K^*\). Equivalently \(F(p)=w(p/\|p\|)/\|p\|\), with \(w\in(W_X)_+\).

**Lemma.** Given \(u,v\geq0\), equation (1) is equivalent to
\[
      p(u)\geq\|p\|\quad\text{whenever }p\in K^*,\ p(v)>0 .
      \tag{2}
\]
It is also equivalent to \(B_{\overline{I_v}}\subseteq[-u,u]\).

*Proof.* Apply a lattice homomorphism to (1). When \(p(v)>0\), the requirement is \(p(x)\leq p(u)\) for every positive unit-ball element. The supremum of these \(p(x)\) is \(\|p\|\) by positivity; attainment is unnecessary. Conversely (2) makes the evaluation of the meet zero at every ray. If (2) holds and \(z\in I_v\cap B_X\), then \(p(|z|)=0\) wherever \(p(v)=0\), and otherwise \(p(|z|)\leq\|p\|\leq p(u)\). Approximation, rescaling approximants to remain in the ball, gives the bound on \(\overline{I_v}\). For the reverse implication take \(x\in (B_X)_+\). For every positive integer \(n\), \(x\wedge n v\) belongs to \(I_v\cap B_X\). On a ray with \(p(v)>0\), its value eventually equals \(p(x)\). A bound \(u\) for these truncations therefore gives (2). \(\square\)

## 3. Proof of the theorem

**From a product to an interval.** Let \(F\) represent a nonzero product and put \(M=\sup_S F>0\). Choose \(p_0\in S\) with \(F(p_0)>0\) and \(a\in X_+\) with \(p_0(a)>0\). The function \(h(p)=F(p)p(a)\) on \(K^*\) is continuous, constant on rays, and bounded by \(M\|a\|\). Choose \(0<\delta<h(p_0)\) and set
\[
      v(p)=(h(p)-\delta)^+p(a)\quad(p\ne0),\qquad v(0)=0 .
\]
It is continuous even at zero, since the first factor is bounded and \(p(a)\to0\) there. It has degree one and hence belongs to \(X_+\); it is nonzero at \(p_0\). On \(p(v)>0\) we have \(\delta<F(p)p(a)\leq M p(a)/\|p\|\). Thus \(u=(M/\delta)a\) satisfies (2). This proves the first implication.

**From an interval to a product.** Suppose (2) holds with \(v\ne0\). The set
\[
       D=\{p\in K^*:p(u)\geq\|p\|\}
\]
is relatively closed because the norm is weak-star lower semicontinuous. It contains \(\{p:p(v)>0\}\). Define
\[
       F(p)=\begin{cases}
                p(v)/p(u)^2,&p(u)>0,\\
                0,&p(u)=0 .
             \end{cases}
\]
Where \(p(u)>0\), continuity is immediate. If \(p(u)=0\) and \(p\ne0\), then \(p\notin D\), so a whole relative neighborhood misses the cozero set of \(v\), and \(F\) vanishes there. On \(S\) we have \(0\leq F\leq\|v\|\), since a nonzero numerator forces \(p(u)\geq1\). The function is nonzero and has degree minus one. The weight theorem gives a nonzero product; in fact \(P(u,u)=v\).

**Closed ideals.** The lemma gives (2) of the theorem implies (3) with \(J=\overline{I_v}\); from (3) choose any nonzero \(v\in J_+\) and use \(\overline{I_v}\subseteq J\) to reverse the implication. Condition (3) implies (4) by scaling. Conversely suppose \(J\subseteq I_u\). The closed subsets \(J\cap[-nu,nu]\), \(n\geq1\), cover the Banach space \(J\). One contains a ball of positive radius by Baire's theorem. Taking differences gives a ball about zero contained in \([-2nu,2nu]\), and rescaling gives (3).

**Function-space ideals.** Equip \(I_u\), for \(u\ne0\), with the gauge \(\|z\|_u=\inf\{t:|z|\leq tu\}\). It is a unital AM-space for this norm. Indeed a gauge-Cauchy sequence is norm-Cauchy in \(X\); closedness of the order intervals gives membership of its limit in \(I_u\) and convergence in the gauge. The positive join rule follows from the definition. By Kakutani's representation theorem [3], \(I_u\) with this norm is \(C(H)\) for a compact Hausdorff \(H\). Under (3),
\[
        \|z\|_u\leq\|z\|_X\leq\|u\|_X\|z\|_u\quad(z\in J).
\]
Consequently \(J\) becomes a closed order ideal in \(C(H)\); it remains an order ideal since \(I_u\subseteq X\). Such an ideal consists of all functions vanishing on a closed set \(A\subseteq H\), and is isometric to \(C_0(H\setminus A)\) by restriction [2, §1, Preliminaries]. This gives (5). Conversely take an isomorphism \(T:J\to C_0(L)\) as in (5). Choose a nonzero \(b\in C_c(L)_+\) and \(d\in C_c(L)_+\) equal to one on its support. Put \(v=T^{-1}b\) and \(u=\|T\|T^{-1}d\). For \(z\in I_v\cap B_X\), ideality gives \(z\in J\), and \(Tz\) vanishes off \(\operatorname{supp} b\) and has norm at most \(\|T\|\). Thus \(|z|\leq u\), and the same holds on the closed-ideal unit ball by approximation. This completes the proof. \(\square\)

## 4. Tests and distinctions

**Classical spaces.** For nonempty compact \(H\), take \(J=C(H)\), \(u=1\). For nonempty locally compact Hausdorff \(L\), compactly supported bumps as above give (1) in \(C_0(L)\); ordinary multiplication is a nonzero product. In particular \(C[0,1]\) has no atoms and nevertheless has a product: a nonzero positive continuous function is positive on an interval and has two disjoint nonzero positive minorants there. For \(c_0\) take \(u=v=e_1\). The vector \((2^{-n})\) is a weak unit but there is no strong order unit: for any strictly positive \(u\in c_0\) the sequence \(\sqrt{u_n}\) is not dominated by a scalar multiple of \(u\). For uncountable \(I\), each vector of \(c_0(I)\) has countable support and misses a coordinate atom. Thus \(c_0(I)\) has no weak unit, is nonseparable, and still has ordinary multiplication. For nonzero \(L_\infty(\mu)\) the constant one bounds the whole unit ball and the product is ordinary multiplication of equivalence classes. Any nonzero AM-space with a strong order unit satisfies (4) with \(J=X\). Neither absence of a strong unit nor absence of a weak unit characterizes the zero-product class.

A nonzero *unital projection band* is not required (note that a closed order ideal without a band projection can still be complemented as a Banach subspace: for instance, the functions in \(C_0(\mathbb R)\) vanishing outside \((0,1)\) admit the bounded linear projection subtracting the affine interpolant on \([0,1]\), whereas in \(\ell^\infty=I_{\mathbf 1}\) the specific witness \(c_0\) is not even linearly complemented by Phillips's theorem). In \(C_0(\mathbb R)\) any band projection is multiplication by the indicator of a clopen set: its value at a point is a scalar multiplier because it and its complement lie between zero and the identity; on a neighborhood where a chosen bump equals one that scalar is continuous, and idempotence makes it zero or one. Connectedness leaves only the zero and identity projections. The whole space has no strong order unit (a candidate that vanishes somewhere cannot dominate there, and the square root of an everywhere positive candidate escapes every scalar bound at infinity).

**Function relations.** Positive proportional constraints \(f(s)=c f(t)\), \(c>0\), define closed sublattices in the sup norm. For \(f(0)=2 f(1)\) on \([0,1]\), the positive function \(u(t)=2-t\) dominates the unit ball. An explicit product is \(P(f,g)(t)=(1+t)f(t)g(t)\); the values of its coefficient at the endpoints have the *reverse* ratio. In fact \(f\mapsto f/u\) identifies this lattice, up to equivalent norm, with continuous functions on the circle obtained by gluing the endpoints. Central multipliers have equal values at the endpoints; product coefficients need not. Finite systems of positive proportional constraints on \([0,1]\) still allow a nonzero continuous bump supported in an interval avoiding the constraint points, with a larger bump equal to one on its support as ambient bound. Contradictory cycles can force evaluations to be zero but do not destroy such an interval.

The mixed condition \(2f(0)=f(1/2)+f(1)\) is different. Take the continuous piecewise linear \(f\) with values \(0,1,-1\) at these three points. Its pointwise modulus does not satisfy the relation. Nor does \(\{f,-f\}\) have a supremum *within* the subspace for the inherited order: any upper bound is at least \(|f|\) and has value at least one at zero. Adding to \(|f|\) a nonnegative bump of height one at zero supported in \([0,\epsilon)\), \(0<\epsilon<1/2\), gives an admissible upper bound. A least upper bound would equal \(|f|\) at each \(t>0\) and have value at least one at zero, violating continuity. This space with its indicated order is not an AM-space.

**An explicit zero-product family.** For an infinite set \(I\), let \(Q_I=[-1,1]^I\) in the product topology. Let \(E_I\subset C(Q_I)\) consist of the continuous positively homogeneous functions of degree one, with the sup norm. It is a closed sublattice. Evaluation \(\varepsilon_q\) is a lattice homomorphism of norm \(\|q\|_\infty\): homogeneity gives the upper bound by radial rescaling, and the coordinate functions give the reverse inequality even if no coordinate realizes the supremum. Suppose there were witnesses \(u,v\) to (2). Take \(q\) with \(v(q)>0\), then \(0<t<1\) with \(u(tq)<1\). The open set \(\{u<1,\ v>0\}\) contains a basic cylinder about \(tq\). Change an unrestricted coordinate of \(tq\) to one. At the resulting \(r\), \(v(r)>0,\ u(r)<1=\|\varepsilon_r\|\), contradicting (2). Thus \(E_I\) admits only zero multiplication.

For \(I=\mathbb N\), \(b(q)=\sum_{n\geq1}2^{-n}|q_n|\) is a quasi-interior point, hence a weak unit. Indeed \(b>0\) except at zero, and \(x\wedge n b\uparrow x\) pointwise for each \(x\in(E_I)_+\); convergence is uniform by Dini's theorem. The space is separable as a subspace of \(C(Q_{\mathbb N})\). Thus even a quasi-interior point does not force a product. The norm-one evaluation \(\varepsilon_{e_1}\) attains its norm on the first coordinate function; it induces a one-dimensional lattice quotient and has a weak-star neighborhood where evaluation of that coordinate function exceeds \(1/2\). None of these facts supplies (2) on the full set of rays on which some positive vector is nonzero.

**The centre and sums.** For uncountable \(I\), the centre of \(E_I\) is exactly the scalars. This centre phenomenon belongs to Wickstead's trivial-centre theory (see the use of his Theorem 3.1 in [4, proof of Theorem 8.4]); we give a direct argument for the sup-norm lattice here. Take a central operator \(T\). By [2, Proposition 2.2], its coefficient restricted to evaluations \(\varepsilon_q\) is a bounded continuous function \(h\) on \(Q_I\setminus\{0\}\), invariant under positive rescaling. Indeed \(q\mapsto\varepsilon_q\) is weak-star continuous and \(\varepsilon_q\ne0\) for \(q\ne0\). Fix any nonzero finitely supported \(p,r\). For each \(n\ge1\) take finite sets of coordinates determining cylinder neighborhoods about \(p/n\) and \(r/n\) in which \(h\) differs from \(h(p)\) and \(h(r)\), respectively, by less than \(1/n\). Enlarge these sets to include the supports of \(p,r\); choose \(j\) outside their countable union. Both \(p/n+e_j\) and \(r/n+e_j\) are in their respective neighborhoods and converge to the coordinate vector \(e_j\). Thus \(h(p)=h(e_j)=h(r)\). Finite-support points are dense, so \(h\) is constant. Evaluations separate functions and therefore \(T\) is scalar. The coordinate functions exhibit an uncountable norm-separated subset of \(E_I\).

For \(X=X_1\oplus_\infty X_2\), a nonzero lattice homomorphism vanishes on one summand: positives from distinct summands are disjoint and their images in \(\mathbb R_+\) cannot both be nonzero. The two kinds of rays are relatively open in \(K^*\) (use a nonzero evaluation from the appropriate summand). The weight description therefore splits componentwise. Equivalently, cross products vanish and either summand can carry a product on its own. In particular \(E_I\oplus_\infty E_I\) for uncountable \(I\) has only the zero product and has two independent central projections. Its centre is \(\mathbb R^2\): domination by a scalar times the identity preserves each summand. A trivial centre in dimension greater than one is sufficient [2, Proposition 4.1] but not necessary; in dimension one the centre is scalar and ordinary multiplication exists. This recovers [2, Example 4.2]. The relevant distinction is a local order bound, not the dimension of the centre.

## References

1. A. Goullet de Rugy, “La structure idéale des M-espaces,” *Journal de Mathématiques Pures et Appliquées* (9) **51** (1972), 331–373, Corollaire 1.31.
2. D. Muñoz-Lahoz, “\(f\)-algebra products on AL and AM-spaces,” *Mathematische Zeitschrift* **313** (2026), article 14. [Journal article](https://doi.org/10.1007/s00209-026-04042-3); [preprint, version 3](https://arxiv.org/abs/2507.08435v3). See especially Proposition 2.2, Theorems 2.4 and 3.7, Proposition 4.1, Example 4.2 and Question 4.7.
3. S. Kakutani, “Concrete representation of abstract (M)-spaces (a characterization of the space of continuous functions),” *Annals of Mathematics* (2) **42** (1941), 994–1024. [Article](https://doi.org/10.2307/1968778).
4. B. de Pagter and A. W. Wickstead, “Free and projective Banach lattices,” *Proceedings of the Royal Society of Edinburgh, Section A* **145** (2015), 105–143, especially §8. [Article](https://doi.org/10.1017/S0308210512001709).

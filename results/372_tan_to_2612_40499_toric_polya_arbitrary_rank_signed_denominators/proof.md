# Signed uniform denominators on sparse lattice configurations

## Abstract

We give a power-free test for a real Laurent polynomial on an arbitrary finite lattice configuration to have eventually strictly positive coefficients on the exact iterated sumsets. On every face one tests positivity and strict complex modulus separation in its own difference lattice. At every transverse atom of every proper face one tests strict positivity of the corresponding polynomial slice, retaining the torsion of the quotient group. There are no higher transverse tests. To prove sufficiency, we replace each decomposable transverse channel by an independent positive variable minus a word of atoms. An Euler recurrence absorbs the negative words coefficientwise in these auxiliary variables whenever the transverse height is a small fraction of the power. A tangential saddle estimate for a large face power perturbed by a sublinear number of factors then gives positivity of each summand separately. The result applies to signed denominators, without smoothness, normality or an ambient lattice filling assumption.

## 1. Statement

Let \(B\) be a nonempty finite subset of a lattice, \(Q=\operatorname{conv}B\), and \(r=\sum_{b\in B}c_b t^b\) real. Zero coefficients are permitted. Write \(mB\) for the exact \(m\)-fold sumset. For each nonempty face \(F\), including \(Q\), write \(B_F = B \cap F\) in the original coordinates and pick a base point \(b_0 \in B_F\). Define the translated configuration \(B' = B - b_0\) (with \(0 \in B'_F = B_F - b_0\)), which translates degree \(m\) by \(-m b_0\). All face definitions below are taken once in this translated chart (never translating twice):
\[
 L=\mathbb Z(B'-B')=\mathbb Z(B-B),\quad L_F=\mathbb Z(B'_F)=\mathbb Z(B_F-b_0),\quad
 G=L/L_F,\quad S=\mathbb N\{[b']:b'\in B'\}.
\]
Brackets denote classes in the actual quotient, not the quotient by a saturation. The face polynomial \(P=\sum_{b\in B_F}c_b t^{b-b_0}\) is in \(\mathbb R[L_F]\). At any occurring nonzero class \(\delta\) put \(q_\delta=\sum_{[b-b_0]=\delta} c_b t^{b-b_0}\). An atom is a nonzero element of \(S\) not expressible as a sum of two nonzero elements. An integral supporting form \(h\) exposing \(F\) descends to \(G\), vanishes on the face and takes strictly positive integer values on all nonzero generators. Thus every atom occurs among these generators, every nonzero element is a sum of atoms, and there are finitely many words to test up to any given height. The whole-polytope chart has no transverse classes.

**Theorem 1.** The following tests are necessary and sufficient for \([t^a]r^m>0\) for all \(a\in mB\) and all sufficiently large \(m\).

1. For every nonempty face, \(P(x)>0\) on the positive real torus of \(L_F\).
2. In the same torus coordinates, \(|P(xu)|<P(x)\) for every positive \(x\) and every nonidentity unitary character \(u\) of \(L_F\). The rank-zero test is vacuous.
3. For every proper face and every atom \(\alpha\) of \(S\), \(q_\alpha(x)>0\) on the positive real torus of \(L\).

By extracting any monomial of the correct class, a slice is a Laurent polynomial on \(L_F\) times a monomial. Every positive character of \(L_F\) extends to \(L\) (extend its logarithm linearly); the sign is independent of the extension. At a vertex the tests are just positivity at that vertex and at each translated atom. The checklist is finite and involves only input coefficients and real variables: in lattice coordinates clear monomial denominators, square the modulus inequality using test 1, and use real and imaginary parts subject to unit circle equations. Face enumeration, integer lattice operations and bounded-height word enumeration determine the indexing sets. We emphasize the distinction between *power-free* and *quantifier-free*: the three conditions of Theorem 1 are **power-free** (they eliminate the unbounded power quantifier \(m\) completely), while still quantifying over real torus coordinates \(x, u\). For any fixed configuration \(B\), clearing positive monomial denominators and writing unit-circle real/imaginary parts with \(\sum_j ((u_j-1)^2 + v_j^2) > 0\) expresses each condition as a first-order real semi-algebraic sentence in the coefficients, so real quantifier elimination effectively produces an equivalent quantifier-free formula in the coefficients (and a decision procedure for rational or real-algebraic input), without asserting an expanded CAD discriminant formula in general.

**Uniform denominators.** In the notation of Tan and To [1], take \(B=eA,\ e\ge1\). A uniform denominator means that for every \(d\ge0\) and every strictly \(A\)-copositive \(p\) of degree \(d\), all sufficiently large \(r^mp\) are strictly positive on \((me+d)A\). Taking \(p=1,d=0\) gives the necessity of eventual positivity on \(mB\). Conversely take any odd \(k\) for which \(r^k\) is full positive on \(kB\). If \(U=\sum_{a\in A}t^a\), coefficient comparison gives \(r^k\ge c U^{ek}\) on the positive torus for some \(c>0\), whence taking the monotone odd \(k\)-th root yields \(r \ge c^{1/k} U^e\) on the positive torus. The resulting threshold \(m_0(p, d)\) depends on the numerator \(p\) and degree \(d\), as required by [1, Remark 4.3]. Strict copositivity of \(p\) gives \(p\ge c' U^d\): subtract a small multiple of \(U^d\) at an interior point of the copositive cone. Conversely such a bound implies interiority by coefficient comparison. Therefore \(r^jp\) is strictly copositive for \(0\le j<k\); [1, Theorem 1.4] applied to each with denominator \(r^k\) covers all residues \(m\bmod k\). This reduction and the necessity below were already obtained in the preceding study [2]. The new claim is sufficiency of the three explicit tests in arbitrary rank.

**Necessity.** Restrict a full positive odd power to a face. It is full positive on \(mB_F\), so \(P>0\). Equality in its triangle inequality forces all monomials to have identical phases. Padding face exponents by \(m-1\) copies of \(b_0\) shows their differences generate \(L_F\), which proves test 2. The slice of class \(\alpha\) of the translated power at a transverse atom is exactly \(m P^{m-1}q_\alpha\). It is nonempty and full positive on its target; evaluation gives test 3. No decomposition into torsion-free normal heights was made.

## 2. A coefficientwise absorption lemma

Let \(S\) be a finitely generated submonoid of an abelian group, with positive integral height on its nonzero elements, and let \(J\) be a finite nonzero generating set. Let \(I\subseteq J\) be its atoms. For each \(\delta\in J\setminus I\), fix an ordered atom decomposition \(\delta=\alpha_1+\cdots+\alpha_l\), \(l=l_\delta\ge2\). Introduce algebraically independent indeterminates \(U_\alpha\) and \(D_\delta\), with respective weights \(\alpha,\delta\). Write \(M_\delta=\prod_i U_{\alpha_i}\). Fix arbitrary constants \(C_\delta\ge0\). With \(z^\gamma\) formal monoid symbols, form
\[
 K=1+\sum_{\alpha\in I}U_\alpha z^\alpha+
       \sum_{\delta\in J\setminus I}(D_\delta-C_\delta M_\delta)z^\delta ,
 \qquad T_\gamma=[z^\gamma]K^m.
\]
Order the real polynomial ring in the independent indeterminates by coefficientwise comparison, denoted \(\succeq\). Interpret \(T_\eta=0\) off \(S\).

**Lemma 2.** There is \(s_0\ge4\), depending only on the generators, the decompositions and the constants, such that if \(0<d=h(\gamma)\le m/s_0\), then
\[
 T_\gamma\succeq \frac{m}{4d}\sum_{\alpha\in I} U_\alpha T_{\gamma-\alpha}\succeq0 .
 \tag{1}
\]
Moreover \(T_0=1\), and \(T_\gamma\ne0\) for every such \(\gamma\in S\).

**Proof.** Let \(\mathcal E z^\eta=h(\eta)z^\eta\). Extract class \(\gamma\) in \(K\mathcal E(K^m)=m(\mathcal EK)K^m\). Writing \(W_\alpha=U_\alpha\), \(W_\delta=D_\delta-C_\delta M_\delta\) gives the exact identity
\[
 T_\gamma=\sum_{\beta\in J} a_\beta W_\beta T_{\gamma-\beta},
 \qquad a_\beta=\frac{(m+1)h(\beta)-d}{d}. \tag{2}
\]
Put \(s=m/d\), \(H=\max_{J}h\). For \(s\ge4\), every \(a_\beta\) lies between \(s/2\) and \(2Hs\). Induct on \(d\) at fixed \(m\). Keep the positive atom terms; the \(D_\delta\) terms are nonnegative by induction. To bound one subtraction, start at \(\gamma-\alpha_1\) and use (1) successively with \(\alpha_2,\ldots,\alpha_l\). Each intermediate positive height is below \(d\) and its factor \(m/(4h)\) is at least \(s/4\). If \(\gamma-\delta\notin S\) the subtraction vanishes outright; otherwise all intermediate classes belong to \(S\). Thus
\[
 M_\delta T_{\gamma-\delta}\preceq (4/s)^{l-1} U_{\alpha_1}T_{\gamma-\alpha_1}.
\]
Choose \(s_0\) so that \(2H\sum_\delta C_\delta(4/s_0)^{l_\delta-1}\le1/4\). All subtractions combined cost at most \((s/4)\sum_\alpha U_\alpha T_{\gamma-\alpha}\), including when several decompositions begin with the same atom. This leaves (1). Positive height gives \(T_0=1\); following an atom decomposition in (1) gives a nonzero coefficient. The argument uses the group only to add and compare exact classes. \(\square\)

## 3. The tangential coefficient estimate

We record the analytical details because a saddle estimate with all parameters restricted to the interior of the original polytope would not cover boundary transitions.

**Lemma 3 (face saddle; self-contained proof of De Angelis [7, Theorem 6.11] in intrinsic coordinates).** In intrinsic lattice coordinates \(L_F\simeq\mathbb Z^p\), let \(P\) satisfy tests 1 and 2, with test 1 also holding on every subface. For \(v\) in the relative interior of the translated face polytope, \(f(s)=\log P(e^s)\) has a unique point \(s_*\) with \(\nabla f(s_*)=v\), and its Hessian is positive definite.

**Proof.** For \(p>0\), along a nonzero real direction \(w\), locally choose the analytic logarithm \(g(z)=\log P(e^{s+zw})\) real on the real line. The complex modulus inequality gives \(\Re g(a+ib)\le g(a)\) locally. Expansion at \(b=0\) shows \(g''(a)\ge0\). In case \(g''(0)=0\), the first nonaffine term, if any, must be \(c z^{2j}\) with \(c>0,\ j\ge2\) by nonnegativity of the second derivative on both sides. Set \(z=\rho e^{i\pi/j}\); then \(\Re z^{2j}=\rho^{2j}>(\Re z)^{2j}\), contradicting the inequality for small \(\rho\). A locally affine \(g\) gives equality at small nontrivial phases, contradicting test 2. This proves definiteness everywhere.

Write \(B'\) for the translated face configuration and \(U_F=\sum_{b\in B'}t^b\). We claim \(P(e^s)/U_F(e^s)\) is bounded below by a positive constant. For any sequence of \(s\)'s pass to a subsequence on which all the normalized weights \(e^{b\cdot s}/U_F(e^s)\) converge. Let \(D\) be the nonempty set of indices with positive limits and \(b_*\in D\). The projection of \(s\) to \(\operatorname{span}(D-D)\) converges, since the log ratios to \(b_*\) converge for all \(b\in D\). Call the limit \(s'\). Subtracting the bounded projection leaves a vector constant as a functional on \(D\) and, along the sequence, strictly smaller on every other index, by the vanishing ratios there. A single sufficiently late vector exposes \(D\) as the full configuration on a face (possibly the whole face). On \(D\) the limiting weights are proportional to \(e^{b\cdot s'}\), so the limiting ratio is positive by test 1 on that face. Compactness proves the claim. For interior \(v\), the support function bound \(\max_b(b-v)\cdot s\ge c_v\|s\|\) follows from a ball around \(v\) in the polytope. Hence \(f(s)-v\cdot s\) is coercive. Its unique minimum supplies the saddle. The rank-zero case has no variables. \(\square\)

**Lemma 4 (sublinear products).** In the situation of Lemma 3, let \(\mathcal H\) be a fixed finite set of real Laurent polynomials on \(L_F\), each strictly positive at \(e^{s_*}\). Suppose \(N\to\infty,\ k=o(N)\), and \(\ell\in\mathbb Z^p\) with \(\ell/N\to v\). Uniformly over choices \(H_1,\ldots,H_k\in\mathcal H\), the coefficient
\[
 [t^\ell]P^N\prod_{i=1}^k H_i
\]
is strictly positive eventually. Uniformity here means for every such sequence, including choices of factors and target varying with \(N\).

**Proof.** On a fixed small closed ball about \(s_*\) all factors are positive, and logarithms of the factors and of \(P\) have bounded derivatives through order three on a smaller complex neighborhood. Minimize
\[
 f(s)+N^{-1}\sum_i\log H_i(e^s)-(\ell/N)\cdot s
\]
on the ball. The functions converge in \(C^2\) to \(f(s)-v\cdot s\); for large \(N\) the minimum is interior by the positive boundary gap and is unique by strict convexity. Its point \(s_N\) tends to \(s_*\). In the coefficient integral at radii \(e^{s_N}\), divide by the positive real integrand at zero. The normalized integrand near the zero phase has logarithm
\[
 -\tfrac12 N\theta^\top A_N\theta+O(N\|\theta\|^3),
 \qquad A_N\longrightarrow\nabla^2 f(s_*)>0.
\]
The linear term cancels at the actual mixed saddle, not at the unperturbed one. On a fixed sufficiently small phase ball this gives a Gaussian bound in modulus; after rescaling by \(\sqrt N\), dominated convergence gives a strictly positive limiting Gaussian integral when multiplied by \(N^{p/2}\). Away from the ball, compactness and test 2 give a ratio for \(P\) bounded by \(\rho<1\); each remaining normalized factor has modulus bounded by a common constant \(M\ge1\). Hence the absolute tail is \(O(\rho^N M^k)\), negligible. Reality of coefficients gives a positive real coefficient. In rank zero the expression itself is a product of positive numbers. \(\square\)

## 4. Proof of sufficiency

Suppose there is a sequence of bad coefficients, \(m\to\infty,\ a\in mB,\ [t^a]r^m\le0\). Pass to \(a/m\to v\in Q\). Choose the unique face \(F\) whose relative interior contains \(v\), and translate by \(b_0\) as before; \(a,v\) below denote the translated targets. For the whole face, Lemmas 3 and 4 with no extra factors contradict badness. Otherwise \(\gamma=[a]\in S\), \(d=h(\gamma)=o(m)\), since \(h(v)=0\). In particular we do not assume \(d\) is bounded or below a fixed sublinear power of \(m\).

Let \(J\) comprise all occurring nonzero configuration classes, even those with identically zero input polynomial. Use any atom decompositions as in Lemma 2. Localize \(\mathbb R[L]\) by \(P\); this preserves the \(G\)-grading because \(P\) has class zero. In this ring substitute
\[
 U_\alpha=q_\alpha/P,\qquad
 D_\delta=q_\delta/P+C_\delta\prod_i(q_{\alpha_i}/P). \tag{3}
\]
Extend the positive character \(e^{s_*}\) on \(L_F\) to \(L\). Every atom ratio is strictly positive there. For each \(\delta\) choose \(C_\delta\ge0\) finite and large enough to make \(D_\delta\) strictly positive there too. These constants are fixed for the subsequence, not retuned as \(d\) grows. Both terms in \(D_\delta\) have class \(\delta\), even in the presence of torsion. Under (3), \(W_\beta=q_\beta/P\); hence the exact class slice of \(r^m\) is \(P^m T_\gamma\) evaluated at (3). This follows by expanding in tagged classes before substitution; it needs no section of groups and no normal-coordinate Laurent factorization.

For any variable \(V_\beta\) (either \(U_\alpha\) or \(D_\delta\)), set
\[
 H_\beta=t^{-b_\beta} P^{h(\beta)}V_\beta\big|_{(3)}
\]
where \(b_\beta\in L\) is any fixed lift of \(\beta\). This is a Laurent polynomial on \(L_F\): in a product term the denominator exponent is at most the number of atoms in the chosen decomposition, at most \(h(\beta)\); all its exponents after translation belong to \(L_F\). It is positive at the intrinsic saddle, since the removed monomial has positive value at the extension. We thus have a fixed finite library \(\mathcal H\), not a family of growing-degree perturbations.

Every term of the formal \(T_\gamma\) has total class \(\gamma\), hence total height \(d\). By Lemma 2 it is, after collection, a nonzero polynomial with nonnegative coefficients for large \(m\) (also at \(d=0\)). For a monomial \(V_{\beta_1}\cdots V_{\beta_k}\) in it, \(k\le d\). Its contribution, apart from a positive scalar, to \([t^a]r^m\) is exactly
\[
 [t^{\,a-\sum_i b_{\beta_i}}]\,P^{m-d}\prod_{i=1}^k H_{\beta_i}. \tag{4}
\]
The exponent in (4) lies in the actual lattice \(L_F\); the shift is \(O(d)\) in norm since the lifts form a fixed finite list. With \(N=m-d\), its ratio to \(N\) tends to \(v\), uniformly over all these monomials, and \(k=o(N)\). Lemma 4 makes every contribution strictly positive. More explicitly, if there were infinitely many exceptions to simultaneous positivity in one row, selecting one offending monomial from each such row would contradict that lemma. Notice that the coefficientwise inequality \(\succeq\) of Lemma 2 takes place strictly in the formal polynomial ring in the independent indeterminates \(U_\alpha, D_\delta\); upon substituting (3) back into \(\mathbb{R}[L]_P\), individual local Laurent factors \(H_\beta\) may carry negative coefficients, and positivity of each summand is obtained only via the analytic Lemma 4 (not by order preservation under substitution). No bound on the number or sizes of formal coefficients is needed. The sum is nonempty by Lemma 2. This contradicts the bad sequence and proves the theorem. \(\square\)

## 5. A sign-changing transition on a nonnormal rectangle

Consider \(B=\{0,1,2\}\times\{0,1,2,3,5\}\) and
\[
 P=(1+x)^2,\quad G=1+y^2+y^3+y^5,\qquad
 r_\epsilon=PG+y((1-x)^2+\epsilon x).
\]
For every \(m\ge1\), \((0,5m-1)\) is an ambient lattice point of the dilated rectangle outside \(mB\): a deficit of one from the top cannot be obtained. For \(0<\epsilon<2\) the coefficient of \(xy\) is negative and the polynomial is not a product in the two separate variables. Nevertheless it is a uniform denominator. On the bottom the transverse atom is height one and its row is strictly positive for \(x>0\); at the top the atoms are deficits two and three, with rows \(P\). On both vertical edges the first column inward has value \(2G+(\epsilon-2)y>0\), since \(G>y\). Vertex atoms are the pure axis atoms of the two factor monoids and have positive coefficients. The proper faces have positive coefficients at every face index.

For completeness put \(a=2x(1-\cos\arg z)\), \(|z|=x,\ |w|=y\). We have \(|(1+z)^2|=P(x)-a\) and \(|(1-z)^2+\epsilon z|\le(1-x)^2+a+\epsilon x\). Thus \(|r_\epsilon(z,w)|\le r_\epsilon(x,y)-a(G(y)-y)\). When \(z=x\), the positive terms of heights zero, two and three force \(w=y\) for equality. The theorem applies. At \(\epsilon=0\) the atom row vanishes at one, and every power contains a negative coefficient: its first row \(mP^{m-1}(1-x)^2\) is nonzero with value zero at one. For \(\epsilon<0\) the same row has negative value there. The zero-parameter obstruction was already given in [2]; the open signed side illustrates the sufficient direction. For \(\epsilon=1\) the eventual threshold for positivity on the exact sumsets is three: the second power has a zero at \(x^2 y\), while finite exact convolution gives full positive rows at powers three through five. Adding three to a full positive power preserves full positivity. This threshold is for the powers, not for all possible numerators.

**Necessity of retaining quotient torsion (saturation counterexample).** To see why \(G = L / L_F\) cannot be replaced by the torsion-free saturation quotient, set \(X = x^2\), \(E = \{0,1,2,3,5\}\), \(T(y) = \sum_{j \in E} y^j\), and \(s_\eta = (1+X)^3 T(y) + x y^2 (1+X)^2 + x y ((1-X)^2 + \eta X)\) with configuration given by all displayed monomials. Along the bottom edge \(y=0\), the intrinsic difference lattice is \(L_F = 2\mathbb{Z} \times \{0\}\) inside \(L = \mathbb{Z}^2\), so \(G = L/L_F \cong (\mathbb{Z}/2\mathbb{Z}) \times \mathbb{Z}\) has genuine \(2\)-torsion. At height \(1\), the even and odd torsion atoms merge in the saturation quotient to \(8 + \eta > 0\) at \(x=1\), whereas the true odd torsion atom slice is \(x y ((1-X)^2 + \eta X)\), which vanishes at \(x=1\) when \(\eta = 0\) and forces negative reachable coefficients in every power \(s_0^m\) (while \(\eta = 1\) passes all three tests and is strictly positive on \(mB\) for all \(m \ge 2\)).

## 6. Relation to previous work and scope

The necessity, rank-one result, support reduction, and the zero-parameter obstruction are not claimed as new. The argument here is the joint use of formal atom-word absorption and a mixed tangential saddle; it is not an assertion that a fixed nonnegative multiplier clears the signs of a given numerator [3]. Strict convexity, positive definiteness of the logarithmic Hessian, and the Legendre diffeomorphism onto the relative interior of the Newton polytope are already established in De Angelis [7, Theorem 6.11]; Lemma 3 is included solely as a self-contained reformulation in intrinsic lattice coordinates and is not claimed as new. Likewise, the self-contained proof of Theorem 1 above does not depend on any lemma from the unpublished note [2]. The one-dimensional classification of eventual nonnegativity [4] allows eventual supports smaller than a prescribed sumset. Smooth Newton polytope criteria [5] use lattice-point targets rather than the exact sumsets here. Our local saddle argument is in the tradition of asymptotics for large powers [6]; the finite positive library and its sublinear length are essential near nonsmooth or nonnormal strata. The theorem gives neither a useful uniform exponent bound nor the optimal exponent for a varying numerator. The finite computations are checks of examples and algebraic identities, not proofs of the universal asymptotic assertion.

## References

1. C. Tan and W.-K. To, *Higher-degree uniform denominators for a toric extension of Pólya's Positivstellensatz*, [author preprint](https://arxiv.org/html/2612.40499v1), Theorem 1.4 and Remark 4.3.
2. *Sparse toric Pólya denominators: vertex semigroups, the rank-one case, and a transverse obstruction*, unpublished preliminary note (not relied upon by the self-contained proof of Theorem 1), Proposition 1, Theorem 4, Proposition 5 and Example 6.
3. D. Handelman, *Deciding eventual positivity of polynomials*, Ergodic Theory Dynam. Systems 6 (1986), 57–79, [publisher](https://doi.org/10.1017/S0143385700003291).
4. M. Michelen and J. Sahasrabudhe, *A characterization of polynomials whose high powers have non-negative coefficients*, Discrete Analysis (2020), [article](https://discreteanalysisjournal.com/article/18560-a-characterization-of-polynomials-whose-high-powers-have-non-negative-coefficients).
5. C. Tan and W.-K. To, *Characterization of polynomials whose large powers have fully positive coefficients*, [preprint](https://arxiv.org/abs/1902.03379).
6. V. De Angelis, *Asymptotic expansions and positivity of coefficients for large powers of analytic functions*, [author's paper](https://vdeangel.xula.edu/Publications/asy.pdf).
7. V. De Angelis, *Positivity conditions for polynomials*, Ergodic Theory Dynam. Systems 14 (1994), 23–51, [publisher](https://doi.org/10.1017/S0143385700007719).

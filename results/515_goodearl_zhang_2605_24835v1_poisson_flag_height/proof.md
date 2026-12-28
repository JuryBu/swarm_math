# Flag-height jumps and rigidity for rational Poisson surfaces

## Abstract

Over an algebraically closed field of characteristic zero, the flag height of a rational Poisson surface can increase strictly on passing to an index-two subfield. For every \(m\ge3\) and every square-free binary form \(B\) of degree \(2m\), we compute both heights in the index-two inclusion \(K_{1+B}^\sigma\subset K_{1+B}\): they are \(2m\) upstairs and \(3m-1\) downstairs. In particular, neither height heredity nor height coheredity holds in general, and the upward jump is unbounded already at extension degree two. In contrast, every full-dimensional rational Poisson subfield of the Weyl field is Poisson-isomorphic to the Weyl field, and every full-dimensional rational Poisson subfield of a nonzero log-torus field \(K_{qxy}\) is Poisson-isomorphic to \(K_{pxy}\) for some nonzero \(p\in\mathbb Zq\), extending earlier finite-group invariant results to arbitrary (possibly non-Galois) rational subfields. The key geometric ingredient is a non-group descent lemma for the existence of a zero-free smooth projective model along a generically finite map of rational surfaces. For Poisson self-embeddings, we establish a general intrinsic rigidity criterion in terms of marked divisorial valuations (both polar and zero) and their simple-pole residues, yielding rigid fields of infinite flag height as well as an algebraic recovery of smooth-cubic rigidity. Combining this with the low-height stratification already described in the literature gives the synthesis that, among fields of flag height at most three, the Dixmier property holds precisely at height three. We also record an exact degree-four proper Poisson self-embedding for all integer powers of a binary-variable flag via a Lattes base map and Cantat's constant-Jacobian lift. We do not classify arbitrary flags with the Dixmier property.

## 1. Conventions and divisorial formulas

Let \(k\) be algebraically closed of characteristic zero. Write \(K_f=k(x,y)\) with \(\{x,y\}=f\ne0\), and attach the rational two-form \(\omega_f=dx\wedge dy/f\). We use the order of the bracket in Goodearl and Zhang [1]. Reversing all brackets changes none of the conclusions. A \(k\)-embedding \(K_h\longrightarrow K_f\) is Poisson exactly when the pullback of \(\omega_h\) equals \(\omega_f\); equivalently \(h(u,v)=f(x,y)J(u,v)\) for the images \(u,v\) of the two target coordinates and \(J=u_xv_y-u_yv_x\). We speak of the containing field as upstairs and its subfield as downstairs. All subfields under discussion have transcendence degree two and are rational over \(k\), as in [1, Definition 0.6]. The extension is finite separable. The flag height \(\operatorname{fht}(K)\) is the minimum total degree among polynomial flags in all birational coordinate systems, or infinity when no polynomial flag exists.

A divisorial valuation below always has normalized value group \(\mathbb Z\). For a finite function-field extension, an extension \(w\) of \(v\) has ramification index \(e\), residue degree \(s\), and, for a nonzero rational two-form \(\eta\),
\[
  \operatorname{ord}_{w}(\eta_{\rm up})+1
      =e(\operatorname{ord}_{v}\eta+1).                         \tag{1}
\]
For a simple pole there is also
\[
  \operatorname{res}_{w}(\eta_{\rm up})
    = e\,\iota^*(\operatorname{res}_{v}\eta),                    \tag{2}
\]
where \(\iota\) is the map of smooth projective residue curves. Indeed, on models displaying the valuations, take a target uniformizer \(t\) with \(t=bz^e\) upstairs, \(b\) a unit. A separating residue parameter has nonzero differential after the residue extension. Expanding \(dt\), or \(dt/t=e\,dz/z+db/b\), proves both statements at the generic point. Normalizing a model at the target prime and using the rank of its finite integral closure over the DVR gives \(\sum_{w\mid v} e_ws_w=[K:L]\). Restrictions and extensions here are divisorial: both value-group index and residue extension are finite, and the residue field has transcendence degree one. Each such valuation can be displayed on a smooth projective surface by point blowups. At a point \(P\) on a smooth surface, the blowup exceptional divisor carries order \(1+\operatorname{mult}_P(\operatorname{div}\eta)\) (with signed multiplicities); in particular, at a point where the local divisor has normal-crossing parameters with the remaining factor a unit and local component orders \(a,b\) (an absent component having order zero), the exceptional order is \(a+b+1\). (By contrast, at a triple crossing such as \(dx\wedge dy/[xy(x-y)]\), \(\operatorname{mult}_P(\operatorname{div}\eta)=-3\) gives exceptional order \(-2\).) The order and simple-residue formulas in the setting of invariant meromorphic forms are already explicit in [2, Propositions 2.1 and 6.11]. These statements concern models or valuations, not a claim that an arbitrary rational map of planes is a finite morphism.

## 2. Exact index-two height jumps

**Theorem 1.** Let \(m\ge3\) and let \(B(X,Y)\) be any square-free binary form of degree \(2m\). For \(K=K_{1+B(x,y)}\), the simultaneous negation \(\sigma(x,y)=(-x,-y)\) preserves the bracket, and
\[
 [K:K^\sigma]=2,\qquad
 \operatorname{fht}(K)=2m,\qquad
 \operatorname{fht}(K^\sigma)=3m-1.                             \tag{3}
\]
Consequently \(K\) is not height hereditary and \(K^\sigma\) is not height cohereditary. The height gap is unbounded even at extension degree two.

*Proof.* The projective curve \(C:\ Z^{2m}+B(X,Y)=0\) is smooth: the \(Z\) derivative suffices on the finite chart and the roots at infinity are simple. It is irreducible by Bezout, and its genus is \((2m-1)(2m-2)/2\). On the original plane
\[
 \operatorname{div}(\omega)=(2m-3)L_\infty-C .
\]
The prime \(C\) cannot disappear under a change of smooth projective plane model: a divisorial valuation centered at a point on a smooth surface has rational residue curve, whereas \(C\) has positive genus. Nor can its image be the line at infinity. On a polynomial flag model of degree \(h\) its image must therefore be an affine factor of the flag of degree at most \(h\). The genus-degree bound for an irreducible plane curve gives \(h\ge2m\), with equality on the given plane.

Put \(U=x^2,\ V=xy,\ W=y^2\). The fixed field \(L\) is \(k(U,V)=k(x^2,y/x)\) and \(UW=V^2\); adjoining \(x\) recovers \(K\), and the nontrivial involution proves the degree assertion. Write \(\eta\) for the downstairs form. The key is that **in every polynomial flag coordinate system \(s,t\) of \(L\), \(U,V,W\) are polynomials in \(s,t\)**.

In fact \(\omega, U\omega,V\omega,W\omega\) are regular away from \(C\) on the original projective plane, since \(2m-3-2\ge0\). Each has at most a simple pole along the smooth \(C\), hence no other polar divisorial valuation on any point blowup (blowing up a smooth point of a lone simple pole does not create a pole; regular forms stay regular). By (1) the downstairs forms \(\eta,U\eta,V\eta,W\eta\) can have a pole only at the restriction \(v_C\). Each of \(U,V,W\) is a unit at \(v_C\), by inspection at the generic point of \(C\). At any other affine prime of a polynomial presentation, \(\eta=ds\wedge dt/G\) has no zero and here has no pole either. The other three forms are regular there. Thus \(U,V,W\) have no affine divisorial poles, which proves the assertion by factoriality.

Write \(V/U=q/p\) in lowest terms in \(k[s,t]\). The identity \(W=Uq^2/p^2\) implies \(p^2\mid U\). Consequently
\[
 U=ap^2,\quad V=apq,\quad W=aq^2,\qquad a,p,q\in k[s,t].
\]
The three polynomials generate \(L\) as a field. Constant invertible linear changes on \(x,y\) induce the same changes on the column \((p,q)\), replace \(B\) by another square-free binary form and rescale the original flag formula by a nonzero constant. Arrange \(n=\deg q\ge l=\deg p\) and, when \(n=l\), that the leading parts are not proportional: if they are, subtract a suitable scalar multiple to decrease one degree. Neither entry can vanish, as \(q/p\) is nonconstant. Put \(\delta=n-l\) and \(D=\deg a+2n\). We have \(D\ge3\). Indeed \(n\ge1\); if \(D\le2\), then \(n=1\) and \(a\) is constant. The affine linear \(p,q\) must be algebraically independent, or the cone coordinates have transcendence degree at most one. They would then be an affine coordinate system, in which simultaneous negation fixes the three cone coordinates but does not fix the whole field, a contradiction.

Each linear factor of \(B(p,q)\) has degree \(n\), except possibly one of degree \(l\) when \(l<n\). This uses square-freeness; the assertion for \(n=l\) uses independence of leading parts. Therefore
\[
 \deg(1+a^m B(p,q))\ge mD-\delta.
\]
The nonconstant product has positive degree, so the added constant is harmless. The bracket of \(U,V\) gives the polynomial identity
\[
    G\,J_{s,t}(U,V)=c\,U(1+a^m B(p,q)) \quad(c\in k^\times).
\]
Indeed in the original plane the Jacobian of \(x^2,xy\) is \(2x^2\), and a linear coordinate change only changes the nonzero constant. The Jacobian on the left is not zero. Since \(\deg V=D-\delta\), its degree is at most \(\deg U+D-\delta-2\). Subtracting gives
\[
   \deg G\ge (m-1)D+2\ge3m-1.                                   \tag{4}
\]

For the matching upper bound choose linear coordinates \(X,Y\) putting one root of the binary form at \(X=0\). Then \(B(1,T)\) has degree exactly \(2m-1\). In the fixed-field coordinates \(u=X^2,\ v=Y/X\), the upstairs Jacobian is a nonzero constant and the flag is \(c'(1+u^m B(1,v))\). Its total degree is exactly \(3m-1\). This proves (3). \(\square\)

**Concrete instance.** For \(f=1+x^6-y^6\), take \(X=x-y,\ Y=y\). In \(u=(x-y)^2,\ v=y/(x-y)\),
\[
   h=2\{1+u^3[(1+v)^6-v^6]\}.
\]
The heights are six and eight. The bracket can be checked without a birational test. The lower bound, in contrast, must quantify over every coordinate system; the degree of one displayed flag alone would not prove a jump.

## 3. Descent of zero-free models

A rational two-form is *zero-free on a model* if its divisor there is nonpositive. It need not be zero-free on all blowups.

**Lemma 2 (descent).** Suppose \(L\subset K\) is a finite extension of rational surface fields and the pullback of a nonzero form \(\eta\) has a zero-free smooth projective model \(S\). Then \(\eta\) has a zero-free smooth projective model.

*Proof.* Start with any smooth projective model \(Y\) of \(L\). As in the target-modification device of [2, Proposition 6.1], the rational map \(S\dashrightarrow Y\) contracts only finitely many prime curves: on a dense open it is quasi-finite, and the complement has finitely many curve components. Blow up \(Y\) to display, simultaneously, the restrictions of the valuations of those curves as prime divisors. On the resulting \(Y'\) **no prime curve of the original \(S\) is contracted**: a former noncontracted curve still dominates the strict transform of its image. Resolve the remaining base points with \(p:T\to S\), \(q:T\to Y'\).

Write \(\operatorname{div}(\eta)=Z-P\) on \(Y'\), effective parts with no common components. Every component of \(q^*Z\) is \(p\)-exceptional. Otherwise it comes from a curve of \(S\) which, by construction, must dominate a component of \(Z\), not a point. Formula (1) would give a positive order for the upstairs form there. The intersection form on the curves of \(Z\) is negative definite: all their total pullbacks are in the negative-definite exceptional span of \(p\), are independent as divisors by domination of generic primes and \(q_*q^*=[K:L]\), and their intersections are scaled by \([K:L]\) by the projection formula.

For completeness, the contraction argument is the one in Diller and Lin [2, proof of Corollary 4.4]. If \(Z\ne0\), then \(K_{Y'}\cdot Z=Z^2-P\cdot Z<0\). Some component \(A\) has \(K_{Y'}\cdot A<0\) and \(A^2<0\); adjunction forces \(A^2=K_{Y'}\cdot A=-1\) and \(p_a(A)=0\). Contract the smooth rational \((-1)\)-curve. The new zero divisor is the pushforward of the old one. Total pullbacks of its components lie in the old negative-definite span, so negative definiteness persists. Induction eliminates all zero components on a smooth model. \(\square\)

**Theorem 3.** Every full-dimensional rational Poisson subfield of \(K_1\) is Poisson-isomorphic to \(K_1\) (Weyl). Every full-dimensional rational Poisson subfield of \(K_{qxy}\), \(q\ne0\), is Poisson-isomorphic to \(K_{pxy}\) for some nonzero \(p\in\mathbb Zq\), and every such \(p=nq\) (\(n\in\mathbb Z\setminus\{0\}\)) is realized by the embedding \((x,y)\mapsto(x,y^n)\). In particular both types are height hereditary.

*Proof.* Both ambient fields have zero-free plane models. By Lemma 2 so does the subfield, allowing a change of smooth surface. The zero-free classification on rational surfaces [2, Proposition B] gives, up to birational coordinates and a nonzero scalar, the Euclidean form, the toric form, or a form with sole pole a smooth plane cubic. The scalar is retained in the toric case. Although [2] works over \(\mathbb C\), this classification transfers to every algebraically closed field of characteristic zero: descend a given smooth zero-free rational model, form and rational parametrization to a finitely generated subfield of \(k\), embedding that subfield into \(\mathbb C\) after passing to its algebraic closure. A witness to any of the three alternatives (rational inverse maps, identities of top forms, and in the cubic case nonvanishing discriminant) has finite degree and satisfies finitely many polynomial identities and nonvanishing conditions. Existence at those degrees over \(\mathbb C\) descends to the algebraic closure of the field of definition by the Nullstellensatz, hence to \(k\). Equivalently [2] reduces zero-free forms to anticanonical plane cubics by elementary transformations of rational ruled surfaces.

The smooth cubic alternative cannot occur below either ambient field. Extend its elliptic polar valuation upstairs. Its extension is polar by (1), and the residue curve dominates the elliptic curve, hence cannot be rational. In both ambient planes all polar curves are rational, and every prime exceptional on any sequence of point blowups is rational. This is a contradiction. The remaining cross-embeddings between the Euclidean and toric types are excluded by [1, Proposition 4.10(4),(6)]; the parameter restriction \(p\in\mathbb Zq\) is precisely part (2) of that proposition. Conversely, for any nonzero integer \(n\), the map \((x,y)\mapsto(x,y^n)\) has Jacobian \(ny^{n-1}\), giving \(\{x,y^n\}=nq\,xy^n\) and realizing \(K_{nqxy}\) inside \(K_{qxy}\). (Note that \(K_{pxy}\cong K_{-pxy}\) via swapping \(x,y\); Theorem 3 classifies the isomorphism type of the subfield and neither classifies embeddings up to conjugacy nor forces \(|p/q|\) to equal the extension degree.) The heights are respectively zero and two. \(\square\)

**Relation to finite-group invariant theorems.** Important finite-group cases of Theorem 3 are already established in the literature on the Poisson Noether problem. For finite linear subgroups of \(\mathrm{SL}_2(\mathbb C)\), Baudry [4] proved that the invariant subfield of the Weyl field is again Poisson-isomorphic to the Weyl field (see also the exposition attributed to her in Dumas [5, §3.2, p. 47]). In the log-torus setting, Dumas [5, pp. 55 and 57] treats the simultaneous inversion involution and finite groups stabilizing the coordinate pencil, while Fryer [6, Theorem 4.2.1 and Lemma 4.2.2] proves that the fixed field of any finite monomial subgroup of \(\mathrm{SL}_2(\mathbb Z)\) acting on the log-torus field retains the log-torus bracket (with her inversion generators already producing a proper self-embedding). For symplectic reflection groups in higher dimension, see also Schwarz [7]. Those results are constructive invariant-field theorems tied to a group action; Lemma 2 and Theorem 3 require no Galois or group-quotient hypothesis and apply to arbitrary full-dimensional rational Poisson subfields.

The same proof bounds the height of any subfield of a field represented by a cubic flag by three: a cubic flag already gives a zero-free plane model. In fact a smooth cubic can only cover the smooth-cubic type among the three. There is just one polar valuation upstairs, whereas a Weyl target has a pole of order three (impossible by (1)) and a toric target has several distinct polar valuations.

**A residue pitfall and a non-Galois control.** In the chart \(t=1/x,\ s=y/x\), the Weyl form is \(-t^{-3}dt\wedge ds\). At higher-order poles the simple-pole residue rule is not a statement that all residues vanish. In birational coordinates \(t=1/x,\ z=xy\), this same form is \(-dt/t\wedge dz\), with *nonzero exact* residue \(-dz\). The existence of a simple pole by itself does not obstruct a Weyl cover. The maps \((x,y)\mapsto(x^2,y/x)\) and \((x,y)\mapsto(x,y^2)\) illustrate a separate issue: the former has Jacobian \(2\) and gives a Weyl subfield; the latter has Jacobian \(2y\), outside \(k(x,y^2)\), and does not give a Poisson subfield for the Weyl bracket. A non-Galois control from the construction in [1, Examples 1.5(1)] is \(u=x^3+x,\ v=y/(3x^2+1)\): its Jacobian is one. The degree is three, and \(T^3+T-u\) has nonsquare discriminant \(-4-27u^2\) in \(k(u,v)\), so the cover is not Galois. Lemma 2 is independent of a group action.

## 4. Marked valuations and the Dixmier property

**Theorem 4.** For a rational Poisson field with associated form \(\eta\), each of the following conditions suffices for the Dixmier property.
1. Some divisorial valuation of nonzero order for \(\eta\) has residue curve of geometric genus at least two.
2. Some simple polar valuation has positive-genus residue curve, or its residue curve is rational and the divisor of the residual one-form has at least three distinct support points (zeros and poles together).

*Proof.* For (1) let \(S\) be all valuations described in (1). For (2) take all valuations described in (2). In each case \(S\) is a nonempty finite set intrinsic to the form. Positive-genus divisors already occur on any smooth proper model, since further exceptional curves are rational. For rational primes in (2), first take a smooth proper model with simple normal crossings for the entire support of \(\operatorname{div}(\eta)\), including zeros. At a subsequent blowup the local form is \(b x^i y^j dx\wedge dy\) for a unit \(b\), with zero exponents permitted. If the exceptional prime is simple polar, \(i+j=-2\) and its residual form in the chart \(y=xt\) is \(b(0)t^jdt\), whose divisor is supported at most at \(0,\infty\). Normal crossings persist. Thus no new exceptional marked prime is created.

Let \(\phi\) be a Poisson endomorphism, corresponding to a finite extension over its image. Every extension of a marked valuation is marked. For (1), use (1) and Riemann--Hurwitz. For (2) use (2), and note that every point above a zero or pole of a one-form on a residue curve is a zero or pole of its pullback: the order changes from \(a\) to \(e'(a+1)-1\). This also deals with rational residue curves; a cover of a positive-genus curve already has positive genus. Since every marked valuation has at least one extension, finiteness gives a permutation of \(S\), with a *unique* extension above every marked valuation. Pass to an iterate fixing the set pointwise. At a marked valuation the field degree \(N\) of the iterate is therefore \(es\), not merely bounded below by \(es\); \(s\) is the degree of a self-map \(h\) of the smooth projective residue curve.

For genus at least two, Riemann--Hurwitz forces \(s=1\), and the automorphism of the curve is of finite order. If the form order differs from \(-1\), (1) gives \(e=1\). At order \(-1\), (2) reads \(e h^*\rho=\rho\), and iteration of the finite-order automorphism gives \(e=1\).

On a rational marked residue curve, the self-map has the full inverse image of the support of \(\operatorname{div}\rho\) contained in that support, hence equal to it. For \(b\ge3\) points this accounts for \(b(s-1)\) ramification in Riemann--Hurwitz, which is impossible for \(s>1\). An automorphism permuting three or more marked points has finite order, so again \(e=1\).

Finally let the residue curve be elliptic. Its self-map is etale and is a translation followed by an isogeny. If \(\operatorname{div}\rho\ne0\), its finite nonempty support is fully invariant, and etaleness forces \(s=1\). An iterate fixes a support point, so the automorphism has finite order and \(e=1\). Otherwise \(\rho\) is a nowhere vanishing invariant differential. Removing the translation, the isogeny \(H\) satisfies \(H^*\rho=e^{-1}\rho\). The group endomorphism \([e]\circ H\) has differential the identity; subtracting the identity gives zero differential and hence the zero group endomorphism in characteristic zero. Thus \(e^2s=1\). In all cases \(N=1\), which also gives degree one for \(\phi\) itself. \(\square\)

**Consequences and low-height synthesis.** In the complex smooth-cubic case, Theorem 4 recovers the rigidity conclusion already direct from Diller and Lin [2, Proposition 6.17], where the topological degree is \(|\delta|^2/e\) if the form multiplier is \(\delta\); taking \(\delta=1\) forces degree one, so that standalone case is not new. The proof above gives an algebraic characteristic-zero argument simultaneously with all higher-genus, rational multi-support, and zero-divisor cases.

Combining this with the low-height stratification already recorded in the literature yields the following synthesis: among rational Poisson fields of flag height at most three, the Dixmier property holds **precisely at height three**. Specifically, as Goodearl and Zhang note immediately after [1, Definition 0.2], height one does not occur, the height-two quadratic classification is due to Dumas [5, §1.2.1, p. 12] (with a companion study *Poisson fields of two variables with small height* listed as in preparation in [1, ref. [6]], not consulted here), and every singular cubic polar divisor reduces to the Weyl or log-torus type, both of which admit proper endomorphisms by [1, Proposition 4.12]. The remaining zero-free type of height at most three is a smooth projective cubic, which has height three by genus and is Dixmier by Theorem 4 (or [2, Proposition 6.17]).

Beyond this low-height synthesis, Theorem 4 applies equally to nonpolynomial flags and to **zeros** of \(\eta\), not just poles. For example, if \(C(x,y)=1+x^d+y^d\) with \(d\ge4\), then \(K_{1/C}\) is Dixmier **and has infinite flag height**: its form \(C\,dx\wedge dy\) has a zero along the positive-genus curve \(C=0\), which cannot be exceptional on a smooth plane model or represented by the line at infinity, whereas no polynomial flag form has any affine zero. The existence of infinite-height fields, as distinct from this rigidity criterion, was already established in [1, §8]. Failure of the criterion is not a test for nonrigidity.

## 5. Explicit self-embeddings of a family with multiple factors

Let \(P(x)=x^3-x\). For every integer \(a\), the field with flag \(f_a=(z^2 P(x))^a\) admits a degree-four proper Poisson self-embedding. Indeed, put
\[
 R(x)=\frac{(x^2+1)^2}{4x(x^2-1)},\qquad
 \Phi(x,z)=\left(R(x),\frac{c z}{R'(x)}\right),\qquad c^{\,2a-1}=4^a.
\]
Here \(R\) is the classical degree-four Lattes map induced by multiplication by \(2\) on the elliptic curve \(y^2=x^3-x\) (see Milnor [8, §§1--2, 6]), and the triangular lift \((x,z)\mapsto(R,cz/R')\) is the constant-Jacobian construction attributed to Cantat in [2, §3.1.3]; the point here is choosing the exact multiplier \(c\) so that all integer powers \(f_a\) are strictly Poisson-invariant with multiplier \(1\). The numerator and denominator of \(R\) are coprime, so its degree is four. Direct differentiation gives \(4P(R)=P(x)R'(x)^2\) (the elliptic duplication identity). Therefore \(J_\Phi=c\) and \(f_a(\Phi)=(c^2/4)^a f_a=c f_a\). The second coordinate is linear in \(z\) over \(k(x)\), so the field degree is \(\deg R=4\). The constant \(c\in k^\times\) exists for every \(a\in\mathbb Z\), including zero and negative integers (note that the special endpoints \(a=0\) and \(a=1\) are Weyl fields: for \(a=1\), \((x,-1/(zP(x)))\) is a birational Darboux pair). This uses an exact multiplier of one on the associated two-form; preservation up to an arbitrary scalar is not the Poisson condition. No claim that all members are pairwise nonisomorphic is needed.

Together, Theorem 1 (exact index-two height jump \(2m\to 3m-1\) over all polynomial charts) and Lemma 2 / Theorem 3 (non-group descent of zero-free models and arbitrary-subfield heredity for Weyl and log-torus fields) settle Question 0.7 of [1] and its named low-height cases. For the Dixmier problem (Question 0.9 of [1]), Theorem 4 provides general intrinsic geometric criteria applicable to both poles and zeros, yields the low-height synthesis together with prior results, and Section 5 records an explicit degree-four proper self-embedding family, not an if-and-only-if classification for general \(f\).

## References

1. K. R. Goodearl and J. J. Zhang, *Poisson fields of two variables*, arXiv:2605.24835v1 (2026), especially Definitions 0.2 and 0.6, Questions 0.7 and 0.9, Propositions 4.10 and 4.12, and §8. https://arxiv.org/abs/2605.24835v1
2. J. Diller and J.-L. Lin, *Rational surface maps with invariant meromorphic two-forms*, Math. Ann. **364** (2016), 313--352, Propositions B, 2.1, 6.1, 6.11 and 6.17, §3.1, and Corollary 4.4. https://arxiv.org/abs/1308.2567
3. J. Blanc, *Symplectic birational transformations of the plane*, Osaka J. Math. **50** (2013), 573--590. https://arxiv.org/abs/1012.0706
4. J. Baudry, *Invariants des sous-groupes finis de \(\mathrm{SL}_2(\mathbb C)\) dans le corps de Weyl*, PhD thesis, Universite de Reims Champagne-Ardenne (2009). https://bu-documents.univ-reims.fr/theses/exl-doc/GED00001087.pdf
5. F. Dumas, *Rational equivalence for Poisson polynomial algebras*, Lecture notes (Montevideo), especially §1.2.1 (p. 12), §3.2 (p. 47), and pp. 55--57. https://lmbp.uca.fr/~fdumas/fichiers/montevideo.pdf
6. S. Fryer, *The q-division ring and its fixed rings*, J. Algebra **440** (2015), 255--283, Theorem 4.2.1 and Lemma 4.2.2. https://arxiv.org/abs/1503.03780
7. G. W. Schwarz, *The Poisson Noether problem for symplectic reflection groups*, J. Algebra **606** (2022), 558--564. https://doi.org/10.1016/j.jalgebra.2022.04.030
8. J. Milnor, *On Lattes maps*, in *Dynamics on the Riemann Sphere* (2006), §§1--2 and 6. https://arxiv.org/abs/math/0402147

# Quadratic Poisson brackets with fixed central rank and unbounded log-ozone order

## Abstract

For every field of characteristic \(p>0\) and every \(m\ge2\), we exhibit a standard graded polynomial Poisson algebra in \(m+1\) variables with log-ozone group of order \(p^m\) and rank \(p^2\) over its Poisson center. Thus four variables suffice to answer Question 0.3 of Chan, Gaddis, Won and Zhang in the negative in every positive characteristic.

## The example

Let \(k\) be a field of characteristic \(p>0\), and let \(P=k[t,x_1,\ldots,x_m]\), with every variable of degree one. Set
\[
 \{x_i,x_j\}=0,\qquad \{t,x_i\}=x_i^2.                         \tag{1}
\]
These rules extend uniquely by alternation and the derivation rule to an alternating biderivation. The Jacobiator is a triderivation, so it suffices to check triples of generators. For three \(x\)'s it vanishes; on \(t,x_i,x_j\) all terms vanish because the \(x\)'s Poisson commute; terms for a repeated generator cancel, including in characteristic two. Thus (1) is a Poisson bracket. It preserves the standard grading, in the sense that \(\{P_a,P_b\}\subseteq P_{a+b}\).

**Theorem.** For \(m\ge2\),
\[
 \operatorname{loz}(P)=
 \left\{\left(\sum_{i=1}^m a_i x_i\right)\partial_t:a_i\in\mathbb F_p\right\},
 \qquad \operatorname{rk}_{Z(P)}P=p^2.
\]

**Proof of the group formula.** Write \(D=\sum_i x_i^2\partial_{x_i}\). With the sign convention \(\delta_f=\{-,f\}/f\), one has \(\{t,f\}=Df\) and \(\{x_i,f\}=-x_i^2\partial_t f\). Each \(x_i\) is Poisson normal with \(\delta_{x_i}=x_i\partial_t\). The product rule \(\delta_{fg}=\delta_f+\delta_g\) realizes all \(\mathbb F_p\)-linear combinations using monomials. Distinct combinations act differently on \(t\).

For the reverse inclusion, let \(f\ne0\) be Poisson normal. Then \(f\mid x_i^2\partial_t f\) for every \(i\). Since \(m\ge2\) the greatest common divisor of the \(x_i^2\) is one, so unique factorization gives \(f\mid\partial_t f\). The latter polynomial, if nonzero, has smaller \(t\)-degree than \(f\); hence \(\partial_t f=0\). Thus \(\delta_f=h\partial_t\), where \(h=Df/f\in P\). If \(Df=0\) there is nothing to prove. Otherwise, \(D\) raises the total degree of each surviving monomial by one. Comparing the largest and smallest total degrees in \(Df=hf\) gives \(\deg h\le1\) and zero constant term. Also \(\deg_t(Df)\le\deg_t f\), so \(h=\sum_i c_i x_i\). Put \(d_i=\deg_{x_i} f\) and write the leading coefficient in \(x_i\) as \(b_i\ne0\). The coefficient of \(x_i^{d_i+1}\) in \(Df\) is \(d_i b_i\), since the other summands of \(D\) do not raise \(x_i\)-degree. On the right it is \(c_i b_i\). Consequently \(c_i=d_i\cdot1_k\in\mathbb F_p\), even when \(p\mid d_i\). This proves the first formula.

**Proof of the rank formula.** Let \(F=\operatorname{Frac}P\), with the extended bracket, and put \(u_i=x_i^{-1}\), \(u=u_1\), \(v_i=u_i-u\) for \(2\le i\le m\). Then \(\{t,u_i\}=-1\) for all \(i\). The \(v_i\) Poisson commute with all generators of \(F\). With \(L=k(v_2,\ldots,v_m)\) one has \(F=L(u,t)\), a rational function field in two algebraically independent variables over \(L\): inversion followed by the indicated invertible linear coordinate change is birational. In these coordinates the left-slot brackets are \(\{t,-\}=-\partial_u\) and \(\{u,-\}=\partial_t\). It follows that
\[
 Z(F)=L(u^p,t^p),\qquad [F:Z(F)]=p^2.
\]
Indeed the \(p^2\) monomials \(u^a t^b\), \(0\le a,b<p\), form a basis over \(L(u^p,t^p)\): residue classes of exponents prove independence after clearing denominators, and reducing exponents gives spanning (the span is a finite-dimensional domain over that field and hence a field). Applying both partial derivatives to this basis leaves only the constant basis vector in their common kernel. This argument needs no perfection assumption on \(k\) or \(L\).

Finally, \(Z(F)=\operatorname{Frac}Z(P)\). If \(a/b\in Z(F)\), with \(a,b\in P\) and \(b\ne0\), multiply it by the central element \(b^p\); the product \(ab^{p-1}\) is a central polynomial. The reverse inclusion is immediate. The same denominator identity shows that the localization of \(P\) at the nonzero central polynomials is all of \(F\). The field degree just computed is therefore precisely its module rank over \(Z(P)\). \(\square\)

For \(m=3\) the two orders are \(p^3\) and \(p^2\), respectively. The discrepancy increases without bound as \(m\) increases with \(p\) fixed. The group in question is additive and consists of derivations; it is not a group of field automorphisms. Indeed every field automorphism of \(F\) fixing \(Z(F)\) fixes \(a^p\) for each \(a\in F\), and hence fixes \(a\).

## Relation to the original question

The planar bracket in Example 2.14 of [1] is (1) with one \(x\), up to sign and interchange of variables. Here the same \(t\) serves all the \(x_i\); this is not a tensor product of planar examples. Their reciprocal coordinates move together, so the rational symplectic part has only two variables. On the polynomial side each additional normal coordinate contributes a different logarithmic derivation. Lemma 2.11(2) of [1] requires the sum \(A_{\operatorname{loz}}=\sum_{\delta\in\operatorname{loz}(A)} A_\delta\) of log-ozone weight spaces to be internal direct; it does not assert the proposed bound without that hypothesis. Indeed, even for \(m=2\) and every prime \(p\), the nonzero elements \(A=x_1^p x_2^{p-1}\), \(B=x_1^{p-1}x_2^p\), and \(C=A-B\in Z(P)\) satisfy \(C-A+B=0\) while carrying three distinct weights \(-x_2\partial_t\), \(-x_1\partial_t\), and \(0\). We also note that Examples 2.15 and 5.2 of [1] exhibit a three-variable antecedent for non-directness whose reduction modulo \(2\) coincides with the equality boundary case \(m=2,p=2\) of (1) (where \(|\operatorname{loz}|=\operatorname{rk}=4\)), whereas \(m\ge3\) produces strict inequality \(p^m>p^2\) in every prime characteristic. Example 5.5 of [1] violates a corresponding inequality with a nonquadratic bracket. In contrast, (1) is quadratic for every \(m\).

### Finiteness versus the rank bound

The weaker finiteness issue has a different answer. In fact, for any polynomial Poisson algebra \(A=k[z_1,\ldots,z_n]\) in finitely many variables in characteristic \(p>0\), even without grading, \(\operatorname{loz}(A)\) is finite. Over an algebraically closed field this is an application of Bonnet's finiteness theorem [2, Theorem 1.3]. Take his collection of derivations to be \(H_i=\{z_i,-\}\). His algebraic solutions are the nonzero rational \(f\) with \(H_i(f)/f\in A\) for every \(i\); the first integrals are precisely the nonzero elements of the rational Poisson center. The map \(f\mapsto \{-,f\}/f\) has these first integrals as kernel. Every class has a polynomial representative: if \(f=a/b\), replace \(f\) by \(b^p f=ab^{p-1}\). Such a representative is Poisson normal because divisibility can be tested on the generators. Thus Bonnet's finite group is isomorphic to \(\operatorname{loz}(A)\). For arbitrary \(k\), scalar extension to an algebraic closure embeds the log-ozone group in that of the resulting polynomial Poisson algebra: normal elements remain normal, and evaluating a derivation on the old generators distinguishes different elements. The counterexamples above refute the proposed *numerical bound*, not finiteness.

[1] K. Chan, J. Gaddis, R. Won and J. J. Zhang, *Log-ozone groups and centers of polynomial Poisson algebras*, [arXiv:2507.06940v1](https://arxiv.org/abs/2507.06940v1), Questions 0.3 and 5.6; *Journal of Algebra* **714** (2027), 620–653, [doi:10.1016/j.jalgebra.2026.10.022](https://doi.org/10.1016/j.jalgebra.2026.10.022).

[2] P. Bonnet, *Invariant hypersurfaces for derivations in positive characteristic*, [arXiv:math/0602338](https://arxiv.org/abs/math/0602338), Definition 1.2 and Theorem 1.3.

# A tensor-square obstruction to a quartic center in characteristic two

## Abstract

We exhibit a non-invariant element $X$ in $\mathfrak{gl}(2\mathbf1+4P)$ over any field $k$ of characteristic two such that every scalar-coefficient word expression of word length at most four in $\iota(X),\iota(X^{[2]}),\iota(X')$ whose value in the universal enveloping algebra $U(\mathfrak{gl}(2\mathbf1+4P))$ in $\mathrm{Ver}_4^+$ is central must evaluate to a scalar. Here $X^{[2]}$ denotes the matrix square in $\operatorname{End}_k(V)$, whereas the expression is evaluated in the ordinary universal enveloping algebra in $\mathrm{Ver}_4^+$. This gives a negative answer to the quartic-center conjecture of Hu under any reading that requires the evaluated central element to be non-scalar, to retain a nonzero fourth-degree principal symbol in the enveloping filtration, or to retain the prescribed $\iota(X)^4$ term. The obstruction is already visible on a single vector in the tensor square of the natural module against one invariant endomorphism. More generally, as $(V,X)$ varies across all finite-dimensional objects of $\mathrm{Ver}_4^+$, there is no uniform upper bound on the word length required for a scalar-coefficient polynomial in $\iota(X),\iota(X^{[2]}),\iota(X')$ to produce a non-scalar central value.

## 1. The question and the tensor-square action

Let $k$ be a field of characteristic two. Objects of $\mathrm{Ver}_4^+$ are vector spaces equipped with a square-zero operator $D$; the operator on a tensor product is $D\otimes 1 + 1\otimes D$. The symmetric braiding sends $v\otimes w$ to $w\otimes v + Dw\otimes Dv$. Write $\mathbf1$ for the one-dimensional trivial module and $P$ for the two-dimensional indecomposable.

Put $\mathfrak g=\mathfrak{gl}(V)=\operatorname{End}_k(V)$, with internal differential $a'=Da+aD$. Evaluation is ordinary composition in $\operatorname{End}_k(V)$; precomposing multiplication with the categorical braiding sends $a\otimes b$ to $ba+b'a'$. Hence the braided Lie bracket on $\mathfrak g$ is
\[
 \beta(a,b)=ab+ba+b'a'.
\]
(In [1, §7.1] the special-case display for $\mathfrak{gl}(P)$ writes the derivative product in the opposite order, which is immaterial there because $\operatorname{im}(\operatorname{ad} D)$ on $\mathfrak{gl}(P)$ is spanned by $I$ and $D$ and is commutative; for general $V$ the braiding fixes the order $b'a'$, as in [2, p. 70].) We distinguish the matrix square $a^{[2]}=aa$ from a product in $U(\mathfrak g)$, writing $\iota:\mathfrak g\to U(\mathfrak g)$ for the canonical map. The defining relations of $U(\mathfrak g)$ are
\[
 \iota(a)\iota(b)+\iota(b)\iota(a)+\iota(b')\iota(a')=\iota(\beta(a,b)).
\]
Hu asks whether every non-invariant $X\in\mathfrak{gl}(V)$ admits a degree-four central expression of the form $\iota(X)^4+\iota(X^{[2]})^2+F(\iota(X),\iota(X^{[2]}),\iota(X'))$, where $F$ is a noncommutative polynomial of degree at most four [1, Conjecture 5.4; 2, Conjecture 2.10.4]. We impose no universality on the scalar coefficients of $F$, allowing them to depend on $X$, and we analyze the conjecture under the requirement that the evaluated element in $U(\mathfrak g)$ be non-scalar (or retain a nonzero quartic symbol / the prescribed $\iota(X)^4$ term).

For any $a\in\mathfrak g$, its action on the tensor square $V\otimes V$ of the natural module is
\[
 T_a=a\otimes 1+1\otimes a+D\otimes a'.
 \tag{1}
\]
Indeed, the generator has primitive coproduct; in the second summand of its diagonal action, $a$ must braid past the first vector via $\tau(1+D\otimes D)$, yielding $a(v\otimes w)=av\otimes w+v\otimes aw+Dv\otimes a'w$. Direct expansion verifies $\{T_a,T_b\}+T_{b'}T_{a'}=T_{\beta(a,b)}$ for all $a,b\in\mathfrak g$, so (1) defines a representation of $U(\mathfrak g)$ without requiring PBW or faithfulness. If $e'=0$, then for any $z\in U(\mathfrak g)$, ordinary commutation with $\iota(e)$ is necessary for ordinary associative centrality, for braided centrality (since the braiding term involving $e'$ vanishes), and for belonging to the invariant center.

## 2. A family of obstructions

**Theorem.** For each integer $h\ge1$, there exist $V\simeq 2\mathbf1+hP$ and $X\in\mathfrak{gl}(V)$ with $X^{[2]}=0$ and $B=X'\ne0$ such that the values of the nonconstant commutative monomials
\[
 \iota(X)^i\iota(B)^j,\qquad 1\le i+j\le h,
\]
have linearly independent ordinary commutators with a single invariant element $e\in\mathfrak{gl}(V)$ ($e'=0$). In particular, for this $(V,X)$, every scalar-coefficient polynomial in $\iota(X),\iota(X^{[2]}),\iota(X')$ of word length at most $h$ whose value in $U(\mathfrak{gl}(V))$ is central (in the ordinary, braided, or invariant sense) must evaluate to a scalar.

**Proof.** Use the underlying vector space of the ordinary commutative algebra
\[
 V=k[t,u]/(t^2,u^{h+1}),
 \qquad D(t)=u,\quad D(u)=0.
\]
The indicated ordinary derivation is well-defined in characteristic two, squares to zero, and maps $tu^i$ to $u^{i+1}$ for $0\le i<h$. It has rank $h$; the two remaining trivial summands may be represented by $1$ and $tu^h$, so $V\simeq 2\mathbf1+hP$. The ordinary multiplication on this auxiliary algebra is only a device for describing linear maps; we do not assume it to be braided-commutative.

For left multiplication write $L_s$. Take $X=L_t$, so $B=X'=L_u\ne0$, $X^{[2]}=0$, $B'=0$, and $XB=BX$. The defining relations give $\beta(X,B)=0$ and $\iota(X)\iota(B)=\iota(B)\iota(X)$. Let $e$ project onto the line $k\cdot 1$ along all other monomials. Then $De=eD=0$, so $e'=0$. Write $u_1,u_2,t_1,t_2$ for the variables of the two factors of $V\otimes V$, and identify multiplication operators with their polynomials when unambiguous. Formula (1) gives
\[
 T_B=u_1+u_2,\qquad T_X^2=u_1u_2 .
 \tag{2}
\]
For the second identity, the two pure matrix squares vanish, the commutator of $X\otimes 1$ and $D\otimes B$ is $B\otimes B$, and all remaining cross terms vanish. On polynomials in $u_1,u_2$, $D$ annihilates the first factor, so $T_X$ acts as multiplication by $t_1+t_2$.

Set $w=1\otimes u=u_2$. Then $T_e w=w$. For $M=T_X^iT_B^j$ we have
\[
 [T_e,M]w=(1+T_e)Mw .
\]
Every term of $Mw$ has positive second-factor degree. Consequently $1+T_e$ deletes precisely the terms with constant first factor $1$ and fixes all other monomials. Terms of different total input degree $i+j$ cannot cancel: their output degrees are $1+i+j$ under $\deg t=\deg u=1$, and the projection preserves this grading.

Fix $\ell=i+j$, $1\le\ell\le h$. For $i=2r$, the output before projection is
\[
 (u_1u_2)^r(u_1+u_2)^{\ell-2r}u_2 .
\]
Its highest $u_1$-exponent is $\ell-r\ge 1$, attained with unit coefficient on $u_1^{\ell-r}u_2^{r+1}$. Both exponents lie in $[1,h]$, so this monomial survives truncation and projection. The leading $u_1$-exponents are distinct as $r$ varies, proving linear independence of the even columns over $k$.

For $i=2r+1$, project the remaining vector further onto monomials containing $t$ in the first factor and no $t$ in the second. This gives
\[
 t_1(u_1u_2)^r(u_1+u_2)^{\ell-1-2r}u_2 .
\]
Its leading term in $u_1$ is $t_1u_1^{\ell-1-r}u_2^{r+1}$, with unit coefficient and exponents satisfying $0\le\ell-1-r\le h$ and $1\le r+1\le h$. It survives projection even when $\ell-1-r=0$, since the first factor contains $t$. Again the leading exponents are distinct and neither factor is truncated. The even columns contain no $t$, so the even and odd blocks combine into a linearly independent family across all $1\le\ell\le h$. Any nontrivial scalar linear relation among the commutators in $U(\mathfrak g)$ would descend to the same linear relation on $w\in V\otimes V$, a contradiction. $\square$

**Corollary.** With $h=4$, in $\mathfrak{gl}(2\mathbf1+4P)$ over any field $k$ of characteristic two (including an algebraically closed one), there is no non-scalar central element obtainable as the value of a scalar-coefficient word expression of word length at most four in $\iota(X),\iota(X^{[2]}),\iota(X')$. In particular, no scalar-coefficient correction $F$ of word length at most four can yield a central value that retains the prescribed fourth power $\iota(X)^4$ or a nonzero fourth-degree enveloping-filtration symbol.

Indeed, every word containing $\iota(X^{[2]})$ vanishes on this witness, and all remaining words collect into commutative monomials in $\iota(X),\iota(B)$ of total degree at most four. The theorem forces all fourteen nonconstant coefficients to vanish. Because the triangular pivots are $1$ already over $\mathbb{F}_2$, the conclusion holds over every characteristic-two field extension, and is not merely failure of coefficients independent of $X$.

For the prescribed fourth power alone the obstruction is one coefficient long: the coefficient of $u^2\otimes u^3$ in $[T_e,T_X^4]w$ is $1$, whereas it is $0$ for every other collected monomial of total degree at most four (the other even quartic columns have exponents $(3,2),(1,4),(4,1)$, the odd columns contain $t$, and lower-degree monomials have total output degree $<5$). Thus no correction retaining the coefficient of $\iota(X)^4$ can be central.

## 3. Scope and interpretive boundary

Three distinct meanings of "degree four" should be separated when interpreting [1, Conjecture 5.4; 2, Conjecture 2.10.4]:

1. **Syntactic word length before cancellation**: allowing $F$ to cancel both prescribed terms outright (e.g., $F=S^4+Q^2$ in free letters $S,Q,R$ representing $\iota(X),\iota(X^{[2]}),\iota(X')$) yields the zero element, which is vacuously central for every $X$ and every algebra.
2. **Formal nonzero degree four before specialization**: taking a correction such as $F=S^4+Q^2+Q^4$ (or $S^4+Q^2+S^3R+RS^3$) leaves a formally nonzero degree-four polynomial in the free associative algebra on $\{S,Q,R\}$ that nevertheless specializes to $0\in U(\mathfrak g)$ on our witness (because $X^{[2]}=0$ and $\iota(X),\iota(B)$ commute). Such expressions do not provide positive solutions for arbitrary $X$, and our witness alone does not rule out formal nonzero polynomials that collapse to a scalar upon specialization.
3. **Non-scalar value, nonzero quartic filtration symbol, or surviving $\iota(X)^4$ after specialization**: the Corollary completely refutes this interpretation at $h=4$, and the Theorem rules out any uniform word-length bound across varying $(V,X)$ for producing a non-scalar central value in $\iota(X),\iota(X^{[2]}),\iota(X')$.

We make no claim of nonexistence at arbitrarily high degree for one fixed $(V,X)$, nor about central elements constructed using additional matrix generators of $U(\mathfrak g)$ or non-scalar coefficients in $U(\mathfrak g)$. We also note that word length need not coincide with enveloping-filtration degree: by the equal-pair relation for $(X,X)$, the matrix square $C=(X')^{[2]}$ satisfies $\iota(C)=\iota(X')^2$ in $U(\mathfrak g)$ itself, so adjoining $C$ as a length-one letter enlarges the word-length-four space without adding a new algebra generator (on the $h=4$ witness, the $34$ nonconstant triples $(i,j,k)$ with $1\le i+j+k\le 4$ collapse via $m=j+2k$ to $24$ pairs $(i,m)$, of which $(0,8)$ evaluates to $\iota(C)^4=\iota(L_{u^8})=0\in U(\mathfrak g)$ while the remaining $23$ pairs reach commutator rank $22$ on $1\otimes u\in V^{\otimes 2}$ and full rank $23$ on $1\otimes u\otimes u\in V^{\otimes 3}$, ruling out non-scalar central values even in that enlarged alphabet, though this lies outside Hu's three named arguments).

## References

1. S. Hu, *Lie algebras in $\mathrm{Ver}_4^+$*, *Journal of Algebra* **689** (2026), 112–158, [doi:10.1016/j.jalgebra.2025.09.038](https://doi.org/10.1016/j.jalgebra.2025.09.038) ([arXiv:2504.01146v1](https://arxiv.org/abs/2504.01146v1), Conjecture 5.4).
2. S. Hu, *The higher Verlinde category $\mathrm{Ver}_4^+$ and superLie theory in characteristic 2*, Ph.D. thesis, Massachusetts Institute of Technology, 2026, [§2.10.1](https://dspace.mit.edu/handle/1721.1/174601), Conjecture 2.10.4.

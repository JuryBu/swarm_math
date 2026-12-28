# Conic quasi relation algebras: endpoint rigidity and a countable split model

## Abstract

We answer the three order questions of Craig, Morton and Robinson (Problem 2.14 in the published *Order* article and its preprint `arXiv:2503.06657v2`) for distributive quasi relation algebras. Both the preprint and the published journal PDF retain an operand-order conflict in the definition of the dual product $+$ immediately following `(In)`: the first equation writes left negations in forward order whereas the second writes right negations in reverse order. Under the standard Galatos–Jipsen reverse-order dual product (also used explicitly in the authors' subsequent work), the three published answers are **No, Yes, Yes** (with the trivial one-element chain noted separately if $S_n$ is restricted to $n \ge 2$): there is a countably infinite width-two non-chain with totally irreducible identity, obtained by splitting the translations of the two-periodic pregroup on $\mathbb{Z}$ so as to remove all ways in which incomparable pairs or invertible elements produce the identity. By contrast, every finite conic odd involutive residuated lattice, without assumptions of distributivity, idempotence, or commutativity, is an odd Sugihara chain, proved by removing two absorbing endpoints at a time. Under the literal nonconic wording of the preprint's third question, the answer is No via the authors' own four-element example; under the nonstandard forward-order first equation together with `(Di)`, the infinite answer reverses to Yes.

## Conventions and results

Write \(e\) for the multiplicative identity, \(o\) for the distinguished constant, and juxtaposition for multiplication. A residuated lattice is a lattice and an ordered monoid connected by
\[
 xy\le z\quad\Longleftrightarrow\quad y\le x\backslash z
 \quad\Longleftrightarrow\quad x\le z/y.
\]
Set \(r(x)=x\backslash o,\ l(x)=o/x\). In an involutive FL-algebra these are mutually inverse order anti-isomorphisms. The algebra is odd if \(o=e\), and conic if every element is comparable with \(e\). A distributive quasi relation algebra (DqRA) has a distributive lattice reduct and an additional order-reversing involution \(d\) satisfying `(Dm)` \(d(a\vee b)=da\wedge db\), `(Di)` \(d(rx)=l(dx)\), and `(Dp)` \(d(xy)=dx+dy\), where the standard Galatos–Jipsen dual product [2] is
\[
 u+v=r\big(l(v)l(u)\big)=l\big(r(v)r(u)\big).
\]
No commutativity is included in the assumptions. Residuals can be recovered by
\[
 x\backslash z=r(l(z)x),\qquad z/y=l(yr(z)).
\]
By total irreducibility of \(e\) we mean that its complement in the carrier is closed under every basic operation of positive arity. This is stronger than lattice irreducibility. In particular \(l(o)=e\) forces \(o=e\) by unary irreducibility (equivalently use [1, Lemma 2.5]).

**Summary across textual conventions.** Both the preprint `arXiv:2503.06657v2` (lines 345–348) and the published *Order* PDF [1, §1, following `(In)`] display the forward-order first formula \(r(l(a)l(b))\) alongside the reverse-order second formula \(l(r(b)r(a))\), while the journal version restores the hypothesis "conic" in Question 3 of Problem 2.14. The table below states all answers explicitly:

| Question of Problem 2.14 | Standard Galatos–Jipsen reverse-order $+$ (matches [2] and [5]) | Nonstandard forward-order first line $+$ with `(Di)` |
| :--- | :--- | :--- |
| Q1: Must every conic DqRA with totally irreducible $e$ be a chain? | **No** (countable width-2 split model below) | **Yes** ($r=l$ forced; chain by pairing lemma) |
| Q2: Must every *finite* conic DqRA with totally irreducible $e$ be a chain? | **Yes** (holds for all finite conic odd InFL-algebras) | **Yes** |
| Q3 (published, with *conic*): Must it be an odd Sugihara chain $S_{2k+1}$? | **Yes** for nontrivial algebras (include trivial $S_1$ if $1$-element allowed) | **Yes** (same $S_1$ convention) |
| Q3 (preprint v2 literal, omitting *conic*): | **No** (already refuted by [1, Example 2.12], 4-element $K_2$) | **No** (same 4-element example) |

**Theorem.** For the standard Galatos–Jipsen signature and reverse-order dual product:

1. A conic distributive quasi relation algebra with totally irreducible identity need not be linearly ordered. A countable example has width exactly two.
2. Every finite conic odd involutive FL-algebra is an odd Sugihara chain in its involutive FL-reduct. Any quasi relation algebra expansion is the usual one.
3. Without conicity the finite classification is false: the four-element example already given by Craig, Morton and Robinson [1, Example 2.12] suffices.

Part 2 answers both finite questions of the published Problem 2.14 [1]. We include the one-element algebra as the trivial chain; if the notation \(S_n\) is reserved, as in [1], for \(n\ge2\), the isomorphism assertion is for nontrivial algebras.

## Endpoint rigidity

Let a nontrivial bounded conic odd involutive FL-algebra have bottom \(b\) and top \(t\). The order anti-isomorphisms interchange \(b,t\), and fix \(e\), so \(b<e<t\). Residuation makes \(b\) a two-sided zero: for example \(b\le x\backslash b\) gives \(xb\le b\). Also \(tt=t\).

**Endpoint lemma.** If \(z>b\), then \(tz=zt=t\). If \(x,y>b\), then \(xy>b\); and if \(x,y<t\), then \(xy<t\).

*Proof.* The equivalence \(tz\le e\iff z\le r(t)=b\) shows \(tz\not\le e\). Conicity gives \(tz>e\), so \(t(tz)\ge te=t\). But \(t(tz)=(tt)z=tz\). Right multiplication gives the symmetric conclusion using \(l(t)=b\). Now \(t(xy)=(tx)y=t\) for \(x,y>b\), whereas \(tb=b\). Finally if \(xy=t\) and \(y<t\), then \(r(y)>b\), whence \(t=t r(y)=xy r(y)\le x\), since \(y r(y)\le e\). Thus \(x=t\). ∎

The interior \(B=\{x:b<x<t\}\) is a subalgebra. The endpoint lemma handles multiplication; the linear negations and any order-reversing involution interchange the endpoints, and the residual formulas therefore handle both divisions. To see meet closure, take \(x,y\in B\). If both are \(\le e\), then \(b<xy\le x\wedge y\); if both are \(\ge e\), use \(b<e\); in the mixed case use comparability. Join closure follows by a linear negation. In particular, the assertion that the interior has extrema at the next *finite* induction step is a consequence of lattice closure, not a premature assumption about unique covers.

If the algebra is finite, repeat in \(B\). The last interior is \(\{e\}\). Number the successively *restored* endpoints \(-1,1;\ldots;-k,k\) and give \(e\) the index zero. Each adjoining places its pair below and above everything constructed so far. The lower endpoint absorbs every argument, the upper endpoint absorbs all but the lower one. Consequently the product selects the index of larger absolute value, or the smaller index at equal absolute values. Meets and joins are minimum and maximum, and every order-reversing bijection of this finite chain is index negation. The two residuals are uniquely determined by the product; writing \(i\to j\) for \(i\backslash j\), one obtains \(\max(-i,j)\) for \(i\le j\), and \(\min(-i,j)\) otherwise. This is precisely \(S_{2k+1}\). Conversely these chains have totally irreducible identity: products of two nonzero indices remain nonzero, and the same follows for divisions by the residual formulas. Finite conic odd algebras of even cardinality do not occur. Note that neither commutativity, idempotence, distributivity, nor a third negation is assumed in this finite classification.

## An obstruction to incomparability

There is a useful reason to look for a two-periodic example. In any conic odd involutive FL-algebra put \(\delta=r^2\), an order automorphism. If \(x\not\le y\), then \(xr(y)>e\) and \(l(y)x>e\), by residuation and conicity. Hence
\[
 \delta y\ \le\ xr(y)\delta y\ \le\ x,\qquad
 \delta^{-1}y\ \le\ \delta^{-1}y\,l(y)x\ \le\ x.
\]
Here \(r(y)r^2(y)\le e\), and \(l^2(y)l(y)\le e\). For an incomparable pair, apply these bounds in both directions to get \(x=\delta y\) and \(y=\delta x\). Every element has at most one incomparable partner, so the underlying poset has width at most two. In particular, the cyclic case \(r=l\) is always a chain (generalizing the commutative conic odd/even involutive FL-algebra chain property already established in Jenei [4, Remark 8.4]). These statements do not use distributivity or a third negation.

## Splitting the periodic maps

Consider all isotone \(f:\mathbb Z\to\mathbb Z\) with \(f(i+2)=f(i)+2\), ordered pointwise and composed from right to left. This two-periodic ordered transformation monoid and its order structure are classical precursors from Galatos and Jipsen [3, Figure 1], and the reflection-and-adjoint involutive model is studied in Galatos and Jipsen [2, Example 12]. A map is determined by \((f(0),f(1))\). The possibilities, without repetition, are
\[
 T_n=(n,n+1),\qquad P_m=(m,m),\qquad Q_m=(m-1,m+1).
\]
The \(T_n\) are translations. Each other map has image a single parity class and induces a constant map modulo two. It follows that the nontranslations form a two-sided ideal and that a product is a translation precisely when both factors are. The pointwise order has the successive levels
\[
 T_{m-1}<\{P_m,Q_m\}<T_m<\{P_{m+1},Q_{m+1}\},
\]
with the two members of each brace incomparable.

For a base map define
\[
 Rf(j)=\max\{i:f(i)\le j\},\quad
 Lf(j)=\min\{i:j\le f(i)\},\quad Df(j)=-f(-j).
\]
All three are isotone maps of period two in the same translated sense. The extrema exist because \(f(i)-i\) is bounded. Adjointness gives \(RL=LR=\mathrm{id}\) on the set of maps and \(R(fg)=Rg\,Rf,\ L(fg)=Lg\,Lf\). Reflection \(D\) reverses pointwise order, preserves composition, squares to the identity and satisfies \(DR=LD\). Each of these operations takes a translation \(T_n\) to \(T_{-n}\) and nontranslations to nontranslations.

The unsplit base [2, Example 12; 3, Figure 1] is not itself a counterexample to Question 1: translations have inverses \(T_n T_{-n} = T_0\), and the positive pair \(P_1,Q_1\) has meet \(T_0\), violating both multiplicative and lattice irreducibility of the identity. Our tagged splitting modifies the translation skeleton as follows. At each \(T_n\) put a two-element chain \(T_n^-<T_n^+\), except that at \(n=0\) insert one extra point \(e=T_0^0\) between the two. Keep the \(P_m,Q_m\) as single points. Let \(\pi\) forget the tags and order all distinct fibers as in the base. This is a distributive lattice: each incomparable pair has meet \(T_{m-1}^+\) and join \(T_m^-\); the lattice is made of four-element Boolean diamonds and intervening chain segments, glued endpoint to endpoint. More explicitly every finite collection is contained in a finite ordinal gluing of such distributive lattices, and a gluing at a shared top and bottom preserves both distributive laws. The lattice is conic at \(e\), and \(P_1,Q_1\) remain incomparable.

Define a monoid on the three signs \(-,0,+\) by making \(0\) neutral and taking the minimum on the other two signs in their displayed order. Denote it by \(\star\); it is the product of \(S_3\), and its involution is sign reversal. For two lifted translations put
\[
 T_n^s T_m^u=T_{n+m}^{s\star u}.
\]
All other pairs multiply to the unique point over \(\pi(x)\pi(y)\). The tag zero can be produced only by two zero tags, so the formula never calls for a missing point. Associativity follows separately for all-translation triples (integer addition and \(\star\)) and any triple containing a nontranslation (unique output over an associative base product). The identity is \(e\). Multiplication is isotone: multiplication by a lifted translation preserves strict comparisons of distinct projections and is isotone on each split fiber; multiplying by a nontranslation always lands in singleton fibers, where base monotonicity suffices.

Lift \(R,L,D\) to \(r,l,d\) using the unique lift on nontranslations and putting
\[
 r(T_n^s)=l(T_n^s)=d(T_n^s)=T_{-n}^{-s}.
\]
They are order anti-isomorphisms; \(rl=lr=d^2=\mathrm{id}\) and \(dr=ld\). We verify the decisive cut relation directly:
\[
 xy\le e \quad\Longleftrightarrow\quad y\le r(x)
 \quad\Longleftrightarrow\quad x\le l(y).
\]
On projections this is exactly \(fg\le\mathrm{id}\iff g\le Rf\iff f\le Lg\). When one projection is a nontranslation, the product cannot project to the identity; equality in one of the other comparisons is either impossible or occurs in a singleton fiber. For two translations the only undecided case is \(n+m=0\), where the assertion reads \(s\star u\le0\iff u\le -s\iff s\le -u\). This holds by the three-sign table. The cut relation and associativity give the full adjunction: \(xy\le z\iff (xy)r(z)\le e\iff x\le l(yr(z))\), and likewise \(xy\le z\iff l(z)(xy)\le e\iff y\le r(l(z)x)\). This proves residual existence as well as odd involutivity.

For the standard dual product, \(d(xy)=r(l(dy)l(dx))\). If one input projects to a nontranslation, both sides project to the same map, since \(D(fg)=Df\,Dg\) and \(R,L\) reverse compositions and are inverse. Both sides lie in singleton fibers. For two lifted translations the coordinates on both sides are \(-(n+m)\) and \(-(s\star u)\). This proves the De Morgan product law; the lattice De Morgan law and the compatibility \(dr=ld\) were already verified.

Finally \(T_0^-\) is the greatest strict negative, and \(T_0^+\) the least strict positive. Thus a meet or join of elements different from \(e\) cannot produce \(e\) (also use conicity for mixed signs). Neither can a product: a nontranslation input gives a nontranslation output, and signs of nonidentity lifted translations are nonzero. All three bijections fix \(e\), so they preserve its complement. Both divisions do so by their term definitions. This proves total irreducibility in the full signature and completes the countable counterexample. The new ingredients beyond the cited precursors [2, Example 12; 3, Figure 1; 4, Theorem 6.3 and Remark 8.4] are the noncommutative finite classification without idempotence or distributivity, the width-two pairing obstruction for noncyclic odd conic algebras, and the three-tag splitting of the noncommutative translation skeleton that isolates $e$ as totally irreducible.

## Two textual distinctions

First, the third question in the TeX source of the second arXiv version [1] says only that the algebra is finite, whereas the published Problem 2.14 asks for finite **and conic** algebras. For the literal nonconic version, [1, Fig. 1 and Example 2.12] already gives the answer. On the four-point Boolean lattice with incomparable atoms \(e,a\), take \(b,t\) as its bottom and top. The identity is \(e=o\); \(b\) absorbs, \(a^2=b,\ at=ta=a,\ t^2=t\). Each negation exchanges \(b,t\) and fixes both atoms. The displayed tables or the cited example give a distributive quasi relation algebra. The three nonidentity points form a chain closed under product and all negations and hence under the divisions. This is the authors' example, not a new finite counterexample.

Second, both the arXiv v2 preprint (lines 345–348) and the published *Order* PDF [1, §1, following `(In)`] display the first definition line for \(+\) with the two **left** negations in forward order \(r(l(a)l(b))\) and the immediately following line with the two **right** negations in reverse order \(l(r(b)r(a))\). The latter matches the foundational Galatos–Jipsen convention [2], and the same three authors subsequently write `(Dp)` explicitly in reversed operand order \(d(ab)=r(l(db)l(da))\) in [5]. The two lines need not agree in noncommutative algebras (for instance, in the split model above at \(x=T_1^+, y=P_1\), \(d(xy)=Q_{-1}\) whereas the forward-order right-hand side gives \(P_{-1}\)). If one adopts the forward-order first line as the definition while retaining `(Di)` and `(Dp)`, the *infinite answer becomes affirmative*. Indeed put \(F=l\circ d\). From `(Dp)` with that definition one gets \(F(xy)=F(x)F(y)\). It is an order automorphism, hence a monoid automorphism fixing \(e\); in an odd algebra it fixes \(o=e\) and consequently commutes with \(r\), since a residual to \(e\) is uniquely determined by the order and product. As \(d=rF\), it follows that \(d\) commutes with \(r\). Now \(dr=ld\) gives \(r=l\), and the incomparability obstruction above gives a chain. The countable counterexample belongs to the standard Galatos–Jipsen variety, not the forward-order misprint. The finite theorem is insensitive to this distinction.

## References

1. A. Craig, W. Morton and C. Robinson, *Representability for distributive quasi relation algebras via nested sums*, Order **43**, article 19 (2026), [journal](https://doi.org/10.1007/s11083-026-09732-5), [versioned preprint](https://arxiv.org/abs/2503.06657v2).
2. N. Galatos and P. Jipsen, *Relation algebras as expanded FL-algebras*, Algebra Universalis **69** (2013), [DOI](https://doi.org/10.1007/s00012-012-0215-y), [author manuscript](https://math.chapman.edu/~jipsen/preprints/GalatosJipsenquasiRA20120221.pdf); especially §2 (dual product) and Example 12 (reflection and adjoint model).
3. N. Galatos and P. Jipsen, *Periodic lattice-ordered pregroups are distributive*, Algebra Universalis **68** (2012), [author manuscript](https://cs.du.edu/~ngalatos/research/l-pregp.pdf); especially Figure 1.
4. S. Jenei, *Group representation for even and odd involutive commutative residuated chains*, Studia Logica **110** (2022), [DOI](https://doi.org/10.1007/s11225-021-09981-y), especially Theorem 6.3 and Remark 8.4; see also the [refined representation](https://arxiv.org/abs/2312.05845).
5. A. Craig, W. Morton and C. Robinson, *Wreath products of distributive quasi relation algebra frames and their application to representability*, [arXiv:2610.38984](https://arxiv.org/abs/2610.38984), preliminary definition of the De Morgan product.

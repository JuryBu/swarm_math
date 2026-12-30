# A faithful free-group shift with vanishing random return probabilities

**Abstract.** For the simple random walk on the free group on two generators, we construct a faithful action on a compact metrizable space which is topologically transitive in every finite Cartesian power. Nevertheless, the probability of returning a fixed clopen set to itself tends to zero. This gives an affirmative answer to Question 3.10 of Hull, Minasyan and Osin. The set of return elements is the inverse image of a thick, sparse subset of the integers (adapting the known one-dimensional zero-density thick spacing construction to free-group coordinates). The space is not pulled back from an integer action: its configurations distinguish group elements even at equal height.

## The construction

For an action on a space \(X\), put \(N(U,V)=\{g:gU\cap V\ne\varnothing\}\). High topological transitivity means that every finite intersection of such transporters, for nonempty open pairs, is nonempty. Topological \(\mu\)-mixing means that \(\mu^{*n}(N(U,V))\to1\) for every such pair [1].

**Theorem.** Let \(G=F(a,b)\) and let \(\mu\) be uniform on \(a,a^{-1},b,b^{-1}\). There is a faithful highly topologically transitive subshift \(X\subseteq\{0,1\}^G\) and a nonempty clopen \(U\subset X\) with
\[
  \mu^{*n}(N(U,U))=O\big((1+\log n)^2/\sqrt n\big).
\]

Let \(h:G\to\mathbb Z\) be the homomorphism given by \(h(a)=1\), \(h(b)=0\). Adapting the zero-density thick spacing set \(\bigcup_{n\ge 1}[2^n,2^n+n]\) of Banks, Nguyen, Oprocha, Stanley and Trotta [3] (author manuscript, Example 3.20; see also Remark 2.1(7) and Theorem 2.2(2) for the one-cylinder return identity and thickness criterion), define
\[
 P=\bigcup_{j\ge1}\{4^j,4^j+1,\ldots,4^j+j\},\qquad D=\{0\}\cup P\cup(-P).
\]
Identify a binary configuration with its support. Let \(X\) consist of those \(A\subseteq G\) for which \(h(s)-h(t)\in D\) whenever \(s,t\in A\). A violation is witnessed at two coordinates, so \(X\) is closed in a countable product of compact metrizable spaces. It is compact Polish. Left translations preserve height differences and give homeomorphisms. Since every singleton belongs to \(X\), the stabilizer of the configuration \(\{1_G\}\) is trivial, proving faithfulness. In particular, permitting height difference zero does not identify coordinates within a height level.

**Simultaneous gluing.** Take any finite family of pairs of nonempty relatively open subsets. Shrink them to cylinders, prescribing finite windows \(E_i,F_i\subset G\) with respective sets of ones \(A_i\subseteq E_i\), \(B_i\subseteq F_i\). Each of \(A_i,B_i\) alone is a legal support: removing ones cannot create a forbidden pair. Choose an integer \(R\ge0\) bounding the absolute heights in all windows. Choose \(j\ge\max(1,4R)\), set \(m=4^j+2R\), and take \(g=a^m\). The windows \(gE_i\) and \(F_i\) are disjoint by height. For \(s\in A_i\), \(t\in B_i\),
\[
 h(gs)-h(t)=m+h(s)-h(t)\in[4^j,4^j+4R]\cap\mathbb Z\subset P.
\]
It follows that \(C_i=gA_i\cup B_i\) is a legal configuration. Its restrictions to the two windows give exactly the prescribed zeros as well as ones. Thus \(g^{-1}C_i\) belongs to the first cylinder and \(C_i\) to the second. The same \(g\) works for every pair, without any disjointness hypothesis on the original open sets.

**Return probability.** Put \(U=\{A\in X:1_G\in A\}\). We have exactly
\[
 N(U,U)=h^{-1}(D):
\]
a point of \(gU\cap U\) must contain both \(g\) and \(1_G\), and the two-point support (a singleton if \(g=1_G\)) is a witness whenever \(h(g)\in D\). For an \(n\)-step walk \(W_n\), the projected step has probabilities \((1,2,1)/4\) on \((-1,0,1)\). Its generating function gives
\[
 \Pr[h(W_n)=t]=4^{-n}\binom{2n}{n+t},\qquad |t|\le n.
\]
The largest atom occurs at zero. It is at most \((n+1)^{-1/2}\), since
\[
 4^{-n}\binom{2n}{n}=\prod_{r=1}^n(1-1/(2r))
 \le \exp\left(-\tfrac12\sum_{r=1}^n r^{-1}\right)\le(n+1)^{-1/2}.
\]
With \(L=\lfloor\log_4 n\rfloor\), at most the first \(L\) positive intervals contribute, hence \(|D\cap[-n,n]|\le1+L(L+3)\). Summing the atom bound proves the theorem. The support of \(\mu\) generates \(G\) as a semigroup and is symmetric even in its weights. Finally, the left action of \(G\) on its Cayley tree is non-elementary (the axes of \(a,b\) have disjoint endpoint pairs) and acylindrical: at any vertex the number of elements moving it by at most a fixed radius is bounded by the size of that radius ball. For arbitrary points one can enlarge the radius by two and use a neighboring vertex. Thus \(G\) is finitely generated and acylindrically hyperbolic, as required. ∎

## Relation to earlier constructions

Spacing restrictions originate in the work of Lau and Zame [2]. In one-dimensional symbolic dynamics, Banks, Nguyen, Oprocha, Stanley and Trotta [3] explicitly construct thick spacing sets of natural density zero of the same exponential-start, linear-window form \(\bigcup_n [2^n,2^n+n]\) (author manuscript, Example 3.20), together with the one-cylinder return identity and thickness criterion for weak mixing (Remark 2.1(7) and Theorem 2.2(2)); Kwietniak and Oprocha [4, §4] also record the one-cylinder return set identification. Switching the base from \(2\) to \(4\) introduces no new spacing mechanism. Our contribution is the faithful realization on free-group coordinates (distinguishing points within each height level rather than pulling back a \(\mathbb Z\)-action with kernel \(\ker h\)), simultaneous finite-power gluing, and the full-sequence vanishing convolution bound for the symmetric simple random walk. Note that ordinary failure of topological mixing does not suffice here: a sparse set of *missed* times may have asymptotically zero walk probability.

There is also a short route to the bare existence assertion using [1, Proposition 3.4]. We record it to separate the role of faithfulness from the quantitative estimate above. For any infinite countable group \(H\) and any nonempty highly topologically transitive \(H\)-space \(Y\), the diagonal action on \(Y\times\{0,1\}^H\) remains highly topologically transitive and is faithful. Indeed, for finitely many open pairs of the \(Y\)-factor let \(T\) be the intersection of their transporters. For each finite \(K\subset H\) apply simultaneous transitivity to all pairs \((kU_i,V_i)\), \(k\in K\), to obtain \(sK\subset T\). Consequently \(T\) is infinite. For full-shift cylinder pairs all but finitely many \(h\) work by separation of their finite windows. This proves the product assertion; faithfulness follows from the singleton configuration (using nonemptiness of \(Y\)). Any failure of topological \(\mu\)-mixing passes from \(Y\) to the product by taking full fibers. In [1, Proposition 3.4] the group before taking the action kernel is \(F_2*S_{18}\), a non-elementary virtually free group. Indeed it is the fundamental group of a graph of groups with one vertex group \(S_{18}\) and two loop edges of trivial edge group. Its action on the resulting locally finite Bass–Serre tree is proper and cocompact, so vertex displacement sets are uniformly finite at each radius, and it contains independent translations given by the two free generators. Thus it is acylindrically hyperbolic. The product thus repairs the original nonfaithfulness without passing to the non-acylindrically-hyperbolic image of [1, Proposition 3.9]. The explicit two-generator example above additionally gives convergence to zero along the full sequence of times, not merely a uniform upper bound strictly less than one.

## References

1. M. Hull, A. Minasyan and D. Osin, *Subgroup mixing and random walks in groups acting on hyperbolic spaces*, Ergodic Theory Dynam. Systems **46**(10) (2026), 2505–2541. [DOI](https://doi.org/10.1017/etds.2026.10310) (arXiv:2407.16069v3).
2. K. Lau and A. Zame, *On weak mixing of cascades*, Math. Systems Theory **6** (1972/73), 307–311. [DOI](https://doi.org/10.1007/BF01740722).
3. J. Banks, T. T. D. Nguyen, P. Oprocha, B. Stanley and B. Trotta, *Dynamics of spacing shifts*, Discrete Contin. Dyn. Syst. **33**(9) (2013), 4207–4232. [DOI](https://doi.org/10.3934/dcds.2013.33.4207).
4. D. Kwietniak and P. Oprocha, *On weak mixing, minimality and weak disjointness of all iterates*, Ergodic Theory Dynam. Systems **32**(5) (2012), 1661–1672. [DOI](https://doi.org/10.1017/S0143385711000599) (arXiv:1009.2277).

# Two countable barycentre operations with the same finite convex combinations

**Abstract.** On the cone of bounded nonnegative sequences with a single extra point, one may totalize either bounded pointwise summation or uniform summation, using the extra point for failure. Both give superconvex structures satisfying the full unit-vector projection axiom and the stochastic-matrix associativity law. They agree on every finite-support real convex combination but disagree on a geometric combination of spikes. This answers the existence question following Proposition 4.21 of Escardó and Simpson.

## 1. The statement

Write a probability vector on an arbitrary index set \(I\) as \((a_i)_{i\in I}\), with nonnegative real entries and sum one, where a sum of nonnegative reals over an arbitrary set is the supremum of its finite subsums. For every \(n\ge 1\) the set \(\{i\in I:a_i\ge 1/n\}\) is finite, so the positive support \(\{i\in I:a_i>0\}\) is at most countable (and nonempty). A **superconvex structure** on a set \(X\) assigns to every index set \(I\), every probability vector \(a\) on \(I\), and every family \(x=(x_i)_{i\in I}\) in \(X\) a value \(B_I(a,x)\in X\) satisfying:

1. **Unit-vector projection:** for every \(I\), every \(j\in I\), and every family \(x=(x_i)_{i\in I}\),
   \[
    B_I(\delta_j,x)=x_j,
   \tag{1}
   \]
   where \(\delta_j\) has entry \(1\) at \(j\) and \(0\) elsewhere.
2. **Barycentric associativity:** for every stochastic matrix \((b_{ij})_{i\in I,j\in J}\) (each row \(b_i\) a probability vector on \(J\)), every probability vector \(a\) on \(I\), and every family \(x=(x_j)_{j\in J}\),
   \[
    B_I\big(a,(B_J(b_i,x))_i\big)=B_J\big((\textstyle\sum_i a_i b_{ij})_{j\in J},x\big).
   \tag{2}
   \]

These are the standard set-theoretic axioms for countably supported distribution algebras [5, Example 5; compare 4, §5] and coincide with the law-invariant superconvex theory of [1, §4.1, Lemma 4.1]; no measurability, continuity, or a priori topology on \(X\) is assumed. (Remark: in [1, §4.1], displayed axiom (27) is printed only for a singleton index set, \(B_{\mathbf 1}(1,x)=x\). On raw families \((I,a,x)\), the singleton axiom together with (2) does not by itself imply (1): on the two-element join-semilattice \(\{0<1\}\), both \(S(a,x)=\sup_{a_i>0}x_i\) and \(W(a,x)=\sup_{i\in I}x_i\) satisfy the singleton axiom and (2) and induce the same midpoint join, yet differ at \(a=(1,0)\), \(x=(0,1)\). Conversely, on raw families, law invariance together with the singleton identity \(B_{\mathbf 1}(1,x)=x\) implies the full projection law (1), by comparing a Dirac combination \(B_I(\delta_j,x)\) with the singleton combination at its selected value \(x_j\). Requiring (1) rules out zero-weight leakage; our main constructions below satisfy (1) directly.)

The midpoint is the binary operation with weights \((1/2,1/2)\). A midpoint algebra is idempotent, commutative, and medial:
\[
 m(m(w,x),m(y,z))=m(m(w,y),m(x,z)).
\]
It is cancellative if \(m(x,z)=m(y,z)\) implies \(x=y\) for all triples. The cancellative case admits at most one superconvex extension [1, Proposition 4.21]; for a prescribed finite convex structure, uniqueness under cancellation is König [2, Theorem 3.1], and for representable convex subsets of vector spaces it goes back to Rodé [6] (see König and Wittstock [7, p. 344 and Remark 4.6] for the historical credit and cancellation/embedding criterion).

**Theorem.** There is a noncancellative midpoint algebra with two distinct superconvex extensions satisfying both (1) and (2), even with identical convex combinations for *all real probability vectors of finite positive support*. The geometric weights \(2^{-n}\), \(n\ge1\), already distinguish them.

## 2. Two notions of summability

Put \(C=\ell^\infty(\mathbb N)_+\), the nonnegative bounded real sequences. For an at most countable family \((v_i)\) in \(C\), put \(s(k)=\sum_i v_i(k)\) in the extended half-line \([0,\infty]\). Define two partial sums, each returning \(s\) when defined:

* **P:** \(s\) is bounded (in particular, finite at every coordinate).
* **U:** \(s\) is bounded and, for every \(\varepsilon>0\), there is a finite \(F\) with \(\sup_k\sum_{i\notin F}v_i(k)<\varepsilon\).

Thus U means uniform convergence of the net of finite subsums, not absolute summability of their supremum norms (for instance, \(e_n/n\) passes U while \(\sum\|e_n/n\|_\infty=\infty\)). Each test is invariant under bijective reindexing, holds for every finite family, ignores zero terms, and commutes with scaling by a strictly positive finite scalar (including equivalence of definedness). The empty sum is zero.

**Grouping lemma.** For either test, partition the indices into at most countably many blocks. The original family is summable if and only if every block is summable and the family of block sums is summable. In that case the sums are equal.

*Proof.* For nonnegative real scalars the supremum of finite subsums equals the sum of the corresponding block suprema: one inequality follows by subdividing any finite set, the other by approximating finitely many block sums by finite subsums, or by arbitrarily large finite lower bounds if some block sum is infinite. Apply this coordinatewise. For P, boundedness of the total implies boundedness of each block by domination, and conversely the bounded outer sum is the total.

Suppose U holds. A finite set \(F\) witnessing its tail bound also controls the tail in every block after intersection with that block, and all blocks disjoint from \(F\) together contribute at most the same tail coordinatewise. This proves both requirements. Conversely, fix \(\varepsilon>0\) and choose finitely many blocks (say \(h\ge 0\) blocks) outside of which the supremum norm of the summed outer tail is less than \(\varepsilon/2\). In each of these \(h\) blocks choose a finite set leaving tail norm less than \(\varepsilon/(2(h+1))\). The union of these \(h\) finite sets is finite (empty if \(h=0\)); its complement contributes less than \(\varepsilon/2+h\cdot\varepsilon/(2(h+1))<\varepsilon\), by nonnegativity and the triangle inequality. Boundedness is inherited from the outer sum, and the total equals the outer sum. This proves the lemma in both directions. \(\square\)

## 3. Totalization and associativity

Adjoin one new point \(\dagger\) to \(C\). For either test \(T\in\{P,U\}\), given \((I,a,x)\), disregard all indices with \(a_i=0\). If any remaining index has \(x_i=\dagger\), put \(B_T(a,x)=\dagger\). Otherwise, apply test \(T\) to the at most countable family \((a_i x_i)_{a_i>0}\); put \(B_T(a,x)=s\) on success and \(\dagger\) on failure. This is defined for every index set \(I\), every probability vector \(a\), and every family \(x\).

Unit-vector projection (1) holds directly: for \(a=\delta_j\), the only index with positive weight is \(j\), yielding \(1\cdot x_j=x_j\) if \(x_j\in C\) and \(\dagger\) if \(x_j=\dagger\), regardless of any zero-weight entries.

To prove (2), first discard all rows with \(a_i=0\) and all cells \((i,j)\) with \(a_i b_{ij}=0\). Because \(\{i:a_i>0\}\) is at most countable and each active row has at most countable positive support \(\{j:b_{ij}>0\}\), the set of active cells \(\{(i,j):a_i b_{ij}>0\}\) is at most countable. By nonnegative scalar grouping, the column totals \(c_j=\sum_i a_i b_{ij}\) satisfy \(\sum_j c_j=\sum_i a_i(\sum_j b_{ij})=1\), and \(c_j>0\) if and only if column \(j\) contains at least one active cell.

A remaining active cell has \(x_j=\dagger\) if and only if some column \(j\) with \(c_j>0\) carries \(x_j=\dagger\). In that case both sides of (2) equal \(\dagger\). Otherwise all active cells carry ordinary elements of \(C\). Consider the at most countable cell family \((a_i b_{ij} x_j)_{a_i b_{ij}>0}\). Grouping by active rows, the Grouping lemma and positive scalar multiplication (\(a_i>0\)) show that this cell family passes test \(T\) if and only if every active row passes and the outer weighted family of row sums passes—that is, if and only if the left-hand side of (2) is ordinary.

Grouping instead by active columns, fix any active column \(j\) (so \(0<c_j\le 1\)) and put \(M_j=\|x_j\|_\infty<\infty\). Since the nonnegative scalar series \(\sum_i a_i b_{ij}\) converges to \(c_j\), for every \(\varepsilon>0\) a finite set of rows leaves scalar tail less than \(\varepsilon/(M_j+1)\); multiplying by the single fixed bounded vector \(x_j\) gives uniform tail norm less than \(\varepsilon\) (also when \(M_j=0\)), and total column norm at most \(c_j M_j\). Hence every active column is summable under **both** tests P and U, with sum \(c_j x_j\). By the Grouping lemma applied to the column partition, the cell family passes test \(T\) if and only if the family \((c_j x_j)_{c_j>0}\) passes test \(T\)—that is, if and only if the right-hand side of (2) is ordinary. When ordinary, both sides equal the coordinate sum of the cell family; when not, both equal \(\dagger\). This proves (2), including repeated column values, arbitrary zero-weight padding, and inner row failures.

On any probability vector with finite positive support (even on an infinite index set padded by zeros), both \(B_P\) and \(B_U\) return \(\dagger\) if an active argument is \(\dagger\), and otherwise return the finite arithmetic barycentre in \(C\). In particular they agree on all finite-support real probability vectors and induce the same midpoint operation: the arithmetic mean on \(C\) with \(\dagger\) absorbing. This midpoint is commutative, idempotent, and medial, while cancellation fails because \(m(\mathbf 0,\dagger)=\dagger=m(\mathbf 1,\dagger)\).

For \(n=1,2,\ldots\), take the coordinate unit sequence \(e_n\in C\), \(a_n=2^{-n}\), and \(x_n=2^n e_n\). Each input \(x_n\) is bounded (\(\|x_n\|_\infty=2^n\)). The weighted terms are \(a_n x_n=e_n\); their coordinate sum is the constant sequence \(\mathbf 1\), whereas the complement of every finite subset \(F\subset\mathbb N\) still has tail supremum norm \(1\). Hence \(B_P(a,x)=\mathbf 1\ne\dagger=B_U(a,x)\). No rearrangement, signed-series convention, or fixed-point choice is involved. \(\square\)

A related construction of Börger and Kemper [3, p. 336] takes a power of the extended nonnegative half-line and identifies all vectors having an infinite coordinate; it also employs disjoint growing spikes. Their quotient still distinguishes all finite-valued vectors, even unbounded ones. For a countably infinite coordinate set, the operation \(B_P\) above arises by further identifying the unbounded vectors with the absorbing point (since a positive multiple of a nonnegative unbounded vector remains unbounded). On the resulting bounded remainder the same finite operations also admit \(B_U\), which additionally tests uniform tails. It is the coexistence of \(B_P\) and \(B_U\), rather than the absorbing-point device or the spikes individually, that establishes the theorem.

The carrier \(C\cup\{\dagger\}\) has cardinality continuum. We do not assert cardinal-minimality or that a finite or countable carrier suffices. Neither structure is claimed to be iterative: for the constant zero input sequence, the midpoint recursion \(y_i=m(\mathbf 0,y_{i+1})\) admits both \(y_i=\mathbf 0\) and \(y_i=\dagger\) as solutions.

## 4. Why joins do not give this ambiguity under the full axioms

The countable meet on a countably complete meet-semilattice, ignoring zero coefficients, is a classical example of a positively superconvex operation [4, Definition 5.1 and p. 123]. Existence of an operation does not by itself produce nonuniqueness. Indeed, under the full axioms (1) and (2), any superconvex extension of a join-semilattice midpoint \(m(x,y)=x\vee y\) is uniquely forced to take the least upper bound of its active arguments—without assuming any topology or a priori countable completeness.

First, for any map \(f:I\to J\) and family \(y=(y_j)_{j\in J}\), applying (2) to the deterministic stochastic matrix \(b_{ij}=\delta_{f(i),j}\) and using (1) on each row gives the pushforward law
\[
 B_I(a,y\circ f)=B_J(f_*a,y),\qquad (f_*a)_j=\sum_{i\in f^{-1}(j)}a_i.
\]
Taking \(f=x:I\to X\) and \(y=\mathrm{id}_X\) shows that \(B_I(a,x)\) depends only on the induced probability law \(x_*a\) on \(X\) (in particular, zero-weight entries have no effect); taking a singleton target \(J=\mathbf 1\) shows that constant families return their common value.

Now fix \((I,a,x)\) and write \(z=B_I(a,x)\). For any fixed \(u\in X\), consider the two-stage choice that independently flips a fair coin and draws \(i\in I\) with weight \(a_i\), returning \(x_i\) on heads and \(u\) on tails. Evaluating the two stages in the two orders via (2) and law invariance yields
\[
 B_I\big(a,(x_i\vee u)_i\big)=z\vee u.
\]
If \(x_i\le u\) for every active index \(i\) (with \(a_i>0\)), then the pushforward law of \((x_i\vee u)_i\) under \(a\) is the point mass \(\delta_u\), so \(z\vee u=u\) and hence \(z\le u\).

Conversely, fix an active index \(j\in I\) with weight \(p=a_j>0\) and put \(u=x_j\). Choose \(h\ge 1\) with \(N=2^h\) satisfying \(1/N\le p\) (if \(p=1\), \(N=2\) works). Define a probability vector \(q\) on \(I\) by \(q=(a-N^{-1}\delta_j)/(1-N^{-1})\); its entries are nonnegative and sum to \(1\). Form an \(N\)-row stochastic matrix with first row \(\delta_j\) and remaining \(N-1\) rows all equal to \(q\), combined with uniform outer weight \(1/N\) on each row. The column-average law is \(a\). By a balanced binary tree, (1) and (2) identify the uniform \(2^h\)-combination with the \(h\)-fold iterated midpoint, which here is the finite join of the row values. Since the first row evaluates by (1) to \(x_j=u\), we obtain \(u\le z\). Together with the upper-bound property, \(z\) is the least upper bound of \(\{x_i:a_i>0\}\), proving uniqueness. This argument relies on \(m\) being a semilattice join (associative and idempotent); the arithmetic midpoint with an absorbing point in Section 3 is not associative even on ordinary inputs, and therefore escapes this rigidity.

## Priority scope note

Public bibliographic and open-problem registry checks conducted on 2026-12-29 UTC (arXiv, OpenAlex, Crossref, DataCite, zbMATH Open, Zenodo, theses.fr, MathDB, World Research State, Palomar, HexagonMath, clopen.solutions, Left to Solve, and GitHub issue records) did not locate a prior construction furnishing two distinct law-invariant superconvex extensions of the same noncancellative midpoint (or finite real convex) structure. Older restricted-access full texts (such as Rodé's 1980 paper and the complete chapter [2]) could not be inspected line-by-line, so no claim of absolute priority against inaccessible texts is made.

## References

1. M. H. Escardó and A. Simpson, *Euclidean interval objects in categories with finite products*, [arXiv:2504.21551v3](https://arxiv.org/abs/2504.21551v3); *Mathematical Structures in Computer Science* 36 (2026), e38, [doi:10.1017/S0960129526100760](https://doi.org/10.1017/S0960129526100760).
2. H. König, *Theory and Applications of Superconvex Spaces*, North-Holland Mathematics Studies 122 (1986), 79–118, [doi:10.1016/S0304-0208(08)71950-9](https://doi.org/10.1016/S0304-0208(08)71950-9).
3. R. Börger and R. Kemper, *There is no cogenerator for totally convex spaces*, Cahiers de topologie et géométrie différentielle catégoriques 35 (1994), 335–338, [original article](https://www.numdam.org/item/CTGDC_1994__35_4_335_0/).
4. D. Pumplün, *Positively Convex Modules and Ordered Normed Linear Spaces*, Journal of Convex Analysis 10 (2003), 109–127, [original article](https://journalofconvexanalysis.com/articles/jca1005/jca1005.pdf).
5. M. Hyland, G. Plotkin, and J. Power, *Combining effects: Sum and tensor*, Theoretical Computer Science 357 (2006), 70–99, [doi:10.1016/j.tcs.2006.03.013](https://doi.org/10.1016/j.tcs.2006.03.013).
6. G. Rodé, *Superkonvexität und schwache Kompaktheit*, Archiv der Mathematik 36 (1981), 62–72, [doi:10.1007/BF01223670](https://doi.org/10.1007/BF01223670).
7. H. König and G. Wittstock, *On the superconvexity of convex sets*, Note di Matematica X suppl. 2 (1990), 343–362, [doi:10.1285/i15900932v10supn2p343](https://doi.org/10.1285/i15900932v10supn2p343).

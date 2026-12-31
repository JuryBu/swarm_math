# The largest binary matrix spaces with split characteristic polynomials

## Abstract

An affine space of \(n\)-by-\(n\) matrices over the two-element field, all of whose characteristic polynomials split, has dimension at most \(n(n+1)/2\). The full upper triangular algebra attains the bound. This proves the binary dimension conjecture of de Seguins Pazzis for every \(n\ge 1\). The essential binary observation is that the trace of the cube agrees with the trace on every split matrix. Its third additive difference converts this pointwise cubic trace condition into a multilinear identity \(\Omega(S,S,S)=0\) on the direction space without field extension. Over any field of arbitrary characteristic, formal weight degeneration to matrix units reduces the nullspace dimension bound to pairing the classical directed-triangle-free arc bound of Brown--Harary / Häggkvist--Thomassen (as reproved in Kühn--Osthus--Townsend--Zhao) with a new diagonal-freedom penalty on double-arc connected components. In the equality case the graded limit has an explicit block description; this does not classify the undeformed optimal spaces for \(n\ge 4\).

## 1. The problem

Write \(M_n(K)\) for square matrices over a field and \(T_n(K)\) for the upper triangular subalgebra. A family is **weakly triangularizable** if each member, individually, is similar over \(K\) to an upper triangular matrix. Equivalently, each characteristic polynomial splits in \(K[X]\). A simultaneously triangularizable family admits one common change of basis; the two conditions differ even at order two.

Let \(t_n(K)\) denote the greatest dimension of a weakly triangularizable linear subspace. Always \(t_n(K)\geq \binom{n+1}{2}\). The 2025 preprint of [2] (`arXiv:2509.03716`, lines 185--196) already conjectured extending to arbitrary fields \(K\) the equivalence between \(t_n(K)=\binom{n+1}{2}\) and \(K\) being **non-quadratically closed** (hence covering \(\mathbb F_2\), while excluding quadratically or algebraically closed fields, where already \(t_2(K)=4>3\)). Under the perfect, non-quadratically closed, characteristic-two hypotheses, [3] proves equality away from \(K=\mathbb F_2\) and asks (`triangularizable3arxiv.tex`, lines 277--284) whether its dimension theorem still holds for \(\mathbb F_2\). The earlier \(|K|\geq n-1\) dimension bound recalled in [3] already covers binary orders two and three, and the \(|K|\geq n\) classification threshold in [3] (lines 217--224; see also the order-two treatment in [1]) already covers binary order two. Classification of optimal spaces, discussed separately in [1--3], is not part of the stated binary dimension conjecture in [3]. The same binary dimension question was posed explicitly as Conjecture 1.1 of [4, §1.3] (lines 406--426): over \(\mathbb F_2\), having at most one nonzero eigenvalue in \(\overline{\mathbb F}_2\) is equivalent to splitting, since a nonzero singleton of Galois-conjugate roots must be fixed by Frobenius and hence equal \(1\). The classification remark accompanying Conjecture 1.1 in [4, §1.3, p. 8] separately conjectures a classification of optimal linear spaces by ordered block joins; that classification is not asserted here for the undeformed spaces in arbitrary order.

**Theorem 1.** Let \(L=P+S\) be an affine subspace of \(M_n(\mathbb F_2)\), \(n\geq1\). Suppose each \(A\in L\) satisfies
\[
                  \operatorname{tr}(A^3)=\operatorname{tr}(A).
\]
Then \(\dim S\leq\binom{n+1}{2}\). In particular, the largest possible dimension of an affine or linear weakly triangularizable binary matrix space is exactly \(\binom{n+1}{2}\).

For \(n\in\{1,2,3\}\), the pointwise condition \(\operatorname{tr}(A^3)=\operatorname{tr}(A)\) is in fact equivalent to splitting of the characteristic polynomial of \(A\in M_n(\mathbb F_2)\). For every \(n\ge 4\), however, the trace condition is strictly weaker than spectral splitting: take two identical \(2\times 2\) diagonal blocks with characteristic polynomial \(X^2+X+1\) (padded by zero blocks for \(n>4\)). The two block traces cancel over \(\mathbb F_2\), both before and after cubing, although the characteristic polynomial \((X^2+X+1)^2 X^{n-4}\) does not split. At \(n=4\), exhaustive verification shows exactly \(4{,}480\) non-split matrices in \(M_4(\mathbb F_2)\) satisfy \(\operatorname{tr}(A^3)=\operatorname{tr}(A)\). Our dimension proof never invokes the converse at any order.

## 2. Extracting the three-form

For matrices over any field let
\[
       \Omega(U,V,W)=\operatorname{tr}(U[V,W]),\qquad [V,W]=VW-WV .
\]
It is alternating, trilinear and invariant under simultaneous conjugation, by cyclic invariance of trace. On \(\mathbb F_2\) put \(f(A)=\operatorname{tr}(A^3)+\operatorname{tr}(A)\).

**Lemma 2.** If \(f\) vanishes on \(P+S\), then \(\Omega(S,S,S)=0\).

*Proof.* For \(U,V,W\in S\), sum \(f(P+\epsilon_1 U+\epsilon_2 V+\epsilon_3 W)\) over all eight binary choices \((\epsilon_1,\epsilon_2,\epsilon_3)\in\{0,1\}^3\), retaining multiplicities if the directions are linearly dependent. Every noncommutative word missing at least one direction cancels in pairs over \(\mathbb F_2\), and all linear terms cancel. The surviving degree-three words are the six permutations of \(U,V,W\). Under the trace these form two cyclic orbits of size three (as formally labelled words). Their sum is \(3\operatorname{tr}(UVW)+3\operatorname{tr}(UWV)=\operatorname{tr}(UVW)+\operatorname{tr}(UWV)=\Omega(U,V,W)\), since \(3=1\) and \(-1=1\) in \(\mathbb F_2\). All eight values of \(f\) vanish, as required. \(\square\)

For a split binary matrix, the diagonal entries in an individual triangularization lie in \(\{0,1\}\). Cubing fixes each of them, hence \(f=0\). Neither a converse (which fails for \(n\ge 4\)) nor polynomial interpolation over \(\mathbb F_2\) is required.

## 3. A trace-form extremal lemma

**Theorem 3.** For every field \(K\) of arbitrary characteristic, a linear subspace \(S\subset M_n(K)\) on which \(\Omega\) vanishes identically has dimension at most \(\binom{n+1}{2}\). This is sharp.

In characteristic zero, Theorem 3 already follows from Hivert [5, Proposition 2.1 and Corollary 2.3(c)] (Proposition 2 and Corollary 4(c) in preprint `arXiv:1003.1704`): on \(\mathfrak{sl}_n(\mathbb C)\), the Killing form is \(2n\) times the trace pairing and the scalar center lies in the radical of \(\Omega\), so projecting \(S\) to \(\mathfrak{sl}_n(\mathbb C)\) loses at most one dimension and Hivert's Borel-dimension bound yields \(\dim S\le 1 + \big(\binom{n+1}{2}-1\big)=\binom{n+1}{2}\); for an arbitrary field \(K\) of characteristic zero, the finite set of matrix entries of a basis of \(S\) generates a finitely generated subfield of \(K\) over \(\mathbb Q\), which embeds into \(\mathbb C\) while preserving linear independence and the trilinear identity \(\Omega=0\). Moreover, Hivert [5, Proposition 2, case (ii)] already employs both a one-parameter limit degeneration and the root-kernel restriction forcing diagonal entries to agree across opposite roots (for type \(A\), \(d_i=d_j\) across opposite matrix units). Thus the genuinely new content of Theorem 3 is the **characteristic-free** matrix proof—working directly in positive characteristic and especially characteristic two without regular semisimple elements or Killing non-degeneracy—together with charging all opposite-root diagonal equalities simultaneously via double-arc connected components against the triangle-free arc estimate.

**Step 1: take initial components.** Give \(E_{ij}\) integer weight \(2^i-2^j\), indexing vertices from \(0\) to \(n-1\). All off-diagonal weights are nonzero and distinct: for a positive difference \(2^i-2^j\) (\(i>j\)), its 2-adic valuation is \(j\), and its magnitude then uniquely determines \(i\); negative weights follow by reversing the pair. Weight zero is the entire diagonal subspace.

For each occurring weight \(h\), filter \(S\) by \(S_{\ge h}\), its intersection with the span of the ambient weight spaces of weight at least \(h\). Project \(S_{\ge h}\) to its weight-\(h\) component and call the image \(S_h^0\). Its dimension equals the corresponding filtration jump. Thus \(S^0=\bigoplus_h S_h^0\) has dimension \(\dim S\).

To see that \(S^0\) remains null, pick homogeneous initial components of weights \(a,b,c\) and lifts \(U,V,W\) in their filtration pieces. In \(K(t)\), conjugate by \(Q(t)=\operatorname{diag}(t^{2^i})\) and multiply the three conjugates by \(t^{-a},t^{-b},t^{-c}\), respectively. The resulting matrices lie in \(M_n(K[t])\) with the three initial components as their constant terms. Their three-form in \(K(t)\) is identically zero, by conjugation invariance, multilinearity and \(\Omega(U,V,W)=0\); since it belongs to \(K[t]\), taking the constant coefficient and then using trilinearity proves \(\Omega(S^0,S^0,S^0)=0\). Here \(t\) is a formal indeterminate; we have not extended the original spectral or pointwise cubic hypothesis to a larger field.

**Step 2: a directed graph with a diagonal penalty.** Write \(S^0=D\oplus\langle E_{ij}:i\to j\rangle\), with \(D\) diagonal and with no loops in the directed graph \(G\). Two opposite arcs are allowed. A directed triangle on distinct vertices cannot occur, since \(\Omega(E_{ij},E_{jk},E_{ki})=1\). If both \(i\to j\) and \(j\to i\) occur, then for every \(d\in D\)
\[
                0=\Omega(d,E_{ij},E_{ji})=d_i-d_j.
\]
Make an undirected graph of the pairs carrying both arcs and let \(C_1,\ldots,C_c\) be its connected components, including isolated vertices. Diagonals in \(D\) are constant on each component; consequently \(\dim D\leq c\). Across distinct components there is at most one arc per pair.

**Step 3: pair the classical triangle-free arc bound with the diagonal penalty.** We reprove here, in the exact form needed for our problem, the classical extremal arc bound for directed-triangle-free digraphs allowing opposite pairs of arcs—originally proved for \(k=3\) by Brown and Harary [8] and extended by Häggkvist and Thomassen [6], presented with this same double-pair deletion induction in Kühn, Osthus, Townsend, and Zhao [7, Proposition 6.1(i), Lemma 6.2, and eq. (6.1) for \(k=2, a=2\)]: a loopless digraph on \(s\) vertices with no directed 3-cycle has at most
\[
                      \binom{s}{2}+\lfloor s/2\rfloor
\]
arcs. Indeed, if it has no double pair, this is immediate. Otherwise delete the two endpoints \(u,v\) of a double pair. From any third vertex \(x\) to \(\{u,v\}\) there are at most two incident arcs altogether: any three of the four possible arcs include either \(u\to x\to v\) or \(v\to x\to u\), closing a directed triangle with the double pair. The deletion loses at most \(2+2(s-2)=2s-2\) arcs, which equals the jump from \(s-2\) to \(s\) in \(\binom{s}{2}+\lfloor s/2\rfloor\); induction from \(s=0,1\) yields the bound.

Our key step is pairing this classical arc count within each double-arc component \(C_i\) (\(s_i=|C_i|\)) with the diagonal freedom bound \(\dim D\le c\) from Step 2 (counting cross-component arcs singly, at most \(\sum_{i<j} s_i s_j\)). Adding all pieces gives the stronger estimate
\[
 \dim S=\dim S^0
 \leq c+\binom n2+\sum_i\lfloor s_i/2\rfloor
 =\binom{n+1}{2}-\sum_i\big(s_i-1-\lfloor s_i/2\rfloor\big).
\]
Each subtracted defect \(\delta(s_i)=s_i-1-\lfloor s_i/2\rfloor=\lfloor(s_i-1)/2\rfloor\) is nonnegative (note that for pure arc counts alone, e.g. bidirectional \(K_{2,2}\) on \(s=4\) vertices attains the arc bound \(8\) with only \(c=1\) component, scoring \(8+1=9<10\); the diagonal penalty is essential to separate genuine maximizers). Finally \(\Omega\) vanishes on \(T_n(K)\), since commutators of upper triangular matrices are strictly upper triangular. This proves Theorem 3. Lemma 2 and the triangular lower bound now prove Theorem 1. \(\square\)

## 4. What equality implies, and what it does not

If equality holds in Theorem 3, the displayed defect forces every \(s_i\) to be \(1\) or \(2\), \(D\) to be the full space of block-constant diagonals, and every cross-component pair to carry exactly one arc. A vertex outside a double pair must see both its ends in the same direction, or there is a directed triangle; applying this uniformity to each endpoint of a second double pair (and then to the first double pair) shows that all four cross-arcs between any two size-2 components also point in the same direction, making the orientation between any two components uniform. Contracting the components yields a triangle-free tournament, hence a total order. After reordering, the graded limit \(S^0\) is block upper triangular with unconstrained upper off-block rectangles and diagonal blocks
\[
   K\quad\text{or}\quad
   \left\{\begin{pmatrix}a&b\\c&a\end{pmatrix}:a,b,c\in K\right\}.
\]
In characteristic two the second block is \(\mathfrak{sl}_2(K)\). Over \(\mathbb F_2\) its characteristic polynomial is \(X^2+a^2+bc=(X+a+bc)^2\). These ordered block joins are actual binary linear optimizers, not just candidates. The two off-diagonal matrix units in the two-dimensional block have different unique invariant lines, so that block is not simultaneously triangularizable. An arbitrary initial-form limit need not be similar to the original space; our argument does not transfer this graded list backwards into a classification of undeformed optimal linear or affine spaces.

The exact values \(t_2(\mathbb F_2),\ldots,t_6(\mathbb F_2)\) are \(3,6,10,15,21\), respectively. While \(t_2,t_3\) were already covered by [3], the conclusions for \(n\ge 4\) are direct instances of the all-\(n\) proof in Theorem 1.

## 5. Finite cross-checks

Two independent tests for splitting over \(\mathbb F_2\) are (i) computing the characteristic polynomial via sums of principal minors and comparing with \(X^k(X+1)^{n-k}\); and (ii) checking nilpotence of \(A(A+I)\) by raising it to a power of two at least \(n\). They agree on every matrix through order four, giving \(2,14,352,32{,}512\) split matrices at orders \(1,\ldots,4\) (and confirming \(0,0,0,4{,}480\) non-split matrices satisfying \(\operatorname{tr}(A^3)=\operatorname{tr}(A)\)). Exhausting every labelled loopless digraph through five vertices, the counts avoiding a directed triangle are \(1,4,49,1{,}699,156{,}532\); the largest values of \(|E(G)|+c(G)\) are \(1,3,6,10,15\) with multiplicities \(1,3,12,66,450\).

For an additional finite check on **linear** optimal spaces at orders two and three, every optimal linear space contains \(I\) (adjoining \(I\) preserves splitting). The subspace of matrices with bottom-right entry zero is a linear section of \(M_n(\mathbb F_2)/\langle I\rangle\). Enumerating row-reduced bases of every \((\binom{n+1}{2}-1)\)-plane in this quotient and testing its entire span gives: for \(n=2\) (corroborating the already-known classification in [1,3]), \(7\) candidates and \(4\) survivors (the three flag stabilizers and \(\mathfrak{sl}_2(\mathbb F_2)\)); for \(n=3\) (an **independent computational reproduction** of the prior public order-three classification already recorded on 4 October 2026 in SCOPE2026 [9], not a new second theorem), \(97{,}155\) candidates and \(35\) survivors—the \(21\) complete binary flags plus \(7\) spaces with a unique invariant line and \(7\) with a unique invariant plane corresponding to the two ordered joins of a \(1\times 1\) block and \(\mathfrak{sl}_2(\mathbb F_2)\). This finite linear list does **not** extend to affine optimizers even at \(n=2\) (for example, the 3-dimensional affine plane \(a_{12}+a_{21}=1\) in \(M_2(\mathbb F_2)\) avoids zero and has \(a_{12}a_{21}=0\) everywhere, so every member splits), nor does it claim classification for \(n\ge 4\). These computations corroborate, but are not used in, the dimension proof.

## References

1. C. de Seguins Pazzis, *Spaces of triangularizable matrices*, Acta Sci. Math. (Szeged) **91** (2025), no. 3--4, 369--399, [doi:10.1007/s44146-025-00190-w](https://doi.org/10.1007/s44146-025-00190-w).
2. C. de Seguins Pazzis, *Spaces of triangularizable matrices (II): Finite fields with odd characteristic*, Linear Algebra Appl. **736** (2026), 266--283, [doi:10.1016/j.laa.2026.02.001](https://doi.org/10.1016/j.laa.2026.02.001) (preprint [arXiv:2509.03716](https://arxiv.org/abs/2509.03716)).
3. C. de Seguins Pazzis, *Spaces of triangularizable matrices (III): Perfect non-quadratically closed fields with characteristic 2*, 2026, [arXiv:2608.28863v2](https://arxiv.org/abs/2608.28863v2) (work DOI [10.48550/arXiv.2608.28863](https://doi.org/10.48550/arXiv.2608.28863)).
4. C. de Seguins Pazzis, *Spaces of matrices with few eigenvalues (II)*, 2026, [arXiv:2605.05849v1](https://arxiv.org/abs/2605.05849) (work DOI [10.48550/arXiv.2605.05849](https://doi.org/10.48550/arXiv.2605.05849)).
5. P. Hivert, *Equations of some wonderful compactifications*, Ann. Inst. Fourier (Grenoble) **61** (2011), no. 5, 2121--2138, [doi:10.5802/aif.2668](https://doi.org/10.5802/aif.2668) (preprint [arXiv:1003.1704](https://arxiv.org/abs/1003.1704)).
6. R. Häggkvist and C. Thomassen, *On pancyclic digraphs*, J. Combin. Theory Ser. B **20** (1976), no. 1, 20--40, [doi:10.1016/0095-8956(76)90063-0](https://doi.org/10.1016/0095-8956(76)90063-0).
7. D. Kühn, D. Osthus, T. Townsend and Y. Zhao, *On the structure of oriented graphs and digraphs with forbidden tournaments or cycles*, J. Combin. Theory Ser. B **124** (2017), 88--127, [doi:10.1016/j.jctb.2016.12.008](https://doi.org/10.1016/j.jctb.2016.12.008) (preprint [arXiv:1404.6178](https://arxiv.org/abs/1404.6178)).
8. W. G. Brown and F. Harary, *Extremal digraphs*, in Combinatorial Theory and Its Applications I, Colloq. Math. Soc. János Bolyai **4** (1970), 135--198.
9. SCOPE-Science, *Optimal weakly triangularizable subspaces of \(M_3(\mathbb F_2)\)*, public repository record (4 October 2026), `SCOPE-Science/SCOPE2026`, commit `cd766f21beffe5dd9260950b36b21bf5b0b4ce38` (35 six-dimensional spaces in orbits of sizes \(21, 7, 7\) among \(352\) split matrices).

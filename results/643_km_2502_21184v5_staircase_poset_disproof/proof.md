# Non-shellable staircase composition posets and unbounded Möbius numbers

**Abstract.** Khoroshkin and Makedonskyi conjectured that staircase-dominant composition posets of repeated content are shellable and have three-valued Möbius functions. A five-column staircase gives a punctured product of chains whose proper part is not shellable, even in the nonpure sense. A nine-column staircase has an interval of Möbius number \(-2\). We compute this number by two contracting idempotent projections and three prefix comparisons. By concatenation, the interval Möbius numbers are unbounded in both directions. In both examples the corner forest is a disjoint union of chains of size at most two. We also prove that every interval Möbius number lies in \(\{-1,0,1\}\) whenever the multiplicity stabilizer rank is at most two, showing that the rank-three threshold is sharp.

## 1. Conventions and statement

Let \(h_1\le\cdots\le h_m\) be the column heights of a staircase shape [KM, §4.1, Notation 4.2]. Its cells are \((r,j)\) with \(1\le r\le h_j\). To obtain the staircase corners, take an outer corner and delete its row and column, iterating until the shape is empty [KM, Definition 4.5]. Equivalently, visit the columns from left to right and in each use the largest still unused row not exceeding its height, if one exists: the leftmost remaining nonempty column ends at an outer corner. The corner order is
\[
 (r,i)\succeq (s,j) \quad\Longleftrightarrow\quad i\le j,\ \ r\ge s .
\]
In the vertical embedding [KM, Definitions 2.1 and 2.3], a word \(d\) is dominant if it is zero in the columns without a corner and \(d_i\ge d_j\) for corners ordered as above. For a partition \(\lambda\), \(D(\lambda)\) is the set of such words with positive content \(\lambda\), ordered by the induced strong parabolic Bruhat order [KM, §1.2, Fact 1.16, Notation 2.7, Definition 2.13, and Theorem 2.18]. Write \(\sigma_p(d)\) for the entries in the first \(p\) positions sorted increasingly. In the weight convention of [KM], the type-\(A\) strong parabolic Bruhat comparison (matching the minimal-disorder Hasse covers of [KM, Theorem 2.18] edge for edge) is
\[
 d\le d' \quad\Longleftrightarrow\quad
 \sigma_p(d)\ge_{\rm cw}\sigma_p(d')\quad(1\le p\le m),
\]
where the inequalities on sorted lists are componentwise. When we replace the alphabet by its reverse, the equivalent criterion on the new words has \(\le_{\rm cw}\) instead. Our positions and permutation ranks are one-based.

*Convention note.* One displayed formula in the source ([KM, Definition 1.15]) states the ambient relation via inclusion of inversion sets, which defines a weak order rather than the strong Bruhat order used in [KM, Fact 1.16, §1.2, and Theorem 2.18]. Taken literally, that weak-order display makes our nine-column endpoints \(A\) and \(B\) of Section 3 incomparable because positions \((4,6)\) form an inversion in \(A\) (\(6>4\)) that is absent in \(B\) (\(4<6\)). Throughout this paper we work with the strong parabolic Bruhat order matching [KM, Fact 1.16, Notation 2.7, Definition 2.13, and Theorem 2.18]; no parallel weak-order disproof is asserted.

**Theorem.** (i) For \(h=(2,2,3,5,5)\) and \(\lambda=(3,2,2,2,1)\), the poset \(D(\lambda)\) is not shellable.  
(ii) For \(h=(1,3,3,4,6,6,8,8,9)\) and \(\lambda=(6,5,5,4,4,3,2,2,1)\), there is an interval with Möbius number \(-2\).  
(iii) For every \(k\ge 1\), an interval of a staircase-dominant composition poset has Möbius number \((-2)^k\).

These statements answer Conjectures 2.41 and 2.42 of [KM, v5] in the negative under the strong parabolic Bruhat order of [KM, Theorem 2.18]. They do not concern the regular-weight theorem of that paper.

## 2. A punctured grid

For the first shape the corner rows, in column order, are \(2,1,3,5,4\). The only nontrivial dominance requirements are \(d_1\ge d_2\) and \(d_4\ge d_5\). The largest entry, 3, must occupy the first position of one of the blocks of lengths \(2,1,2\); the smallest entry, 1, must occupy the last position of one of the same blocks. Every pair is possible except putting both in the singleton block. The two nonconstant prefix-count conditions record exactly the position of 3 and the opposite position of 1. Thus the poset is a product of two three-element chains with its central point removed.

For clarity, its four maximal chains, with their common bottom \(32221\) and top \(21232\) omitted, are
\[
\begin{array}{lll}
32122 &31222 &21322,\\
32122 &22132,&\\
22321 &22231 &22132,\\
22321 &21322.&
\end{array}
\]
The two triangles of the proper order complex are disjoint. Neither of the two remaining facets, both edges, contains two vertices of either triangle. In any ordering of the facets, the later triangle therefore shares no edge with earlier facets. A nonpure shelling requires its intersection with the earlier complex to be pure of codimension one [BW96]; even this necessary condition fails. If the endpoints are retained, every facet acquires the same two vertices and the same codimension-one obstruction persists. This proves (i). In particular it is not merely a failure of gradedness (already noted in [KM, Example 2.40]). The Möbius number of this punctured grid from bottom to top is \(-1\), so a different obstruction is needed for (ii).

## 3. Two contracting idempotents

We recall the Möbius inversion formula for an order-preserving retraction (contracting idempotent) [S, Corollary 3.6]. Suppose \(F:P\to P\) is an order-preserving idempotent on a finite poset with \(F(p)\le p\) for all \(p\in P\), and \(Q=F(P)\) has its induced order. For \(x,y\in Q\) with \(x\le y\),
\[
 \mu_Q(x,y)=\sum_{\substack{F(z)=x\\z\le y}}\mu_P(z,y). \tag{1}
\]
Indeed, summing the right side with \(x\) replaced by \(t\) over \(x\le t\le y\) leaves the sum over \(x\le z\le y\): for a fixed point \(x=F(x)\), \(x\le F(z)\) is equivalent to \(x\le z\). This sum is the Kronecker delta, which characterizes the inverse zeta function. We call such maps contracting idempotents rather than special projections, to distinguish them from the stronger technical condition in [S, Definition 3.7]; accordingly, [S, Proposition 4.20] (which yields \(\{-1,0,1\}\)-valued Möbius numbers under that extra special-projection hypothesis) neither supplies nor contradicts the two-sided quotient example below.

For the nine-column shape the corner rows are \(1,3,2,4,6,5,8,7,9\). The nontrivial comparisons are the adjacent pairs with starting indices
\[
 I=\{2,5,7\}.
\]
In the paper's weight convention take
\[
 x=(5,6,2,3,5,4,4,1,2),\qquad y=(2,5,1,4,6,3,5,2,4).
\]
Replace each letter \(v\) by \(7-v\), henceforth using the usual increasing-alphabet Bruhat criterion. The two words become
\[
 a=(2,1,5,4,2,3,3,6,5),\qquad b=(5,2,6,3,1,4,2,5,3).
\]
Both are weakly increasing at the three specified pairs. The repeated letters in this alphabet are \(2,3,5\), each twice.

Let \(W=\mathfrak S_9\), and let \(P\) consist of the permutations increasing at the pairs in \(I\). Sorting each of those disjoint position pairs gives a contracting idempotent \(W\to P\). To see monotonicity directly, write \(N_p(t)\) for the number of entries at most \(t\) in the first \(p\) positions. Sorting a pair starting at \(p\) changes only this prefix row, whose new value is \(\min(N_{p-1}(t)+1,N_{p+1}(t))\). Bruhat comparison is comparison of these counts in reverse order.

Refine \(a,b\) by giving the occurrences of each letter their consecutive ranks from left to right. Their refinements are
\[
 A=(2,1,7,6,3,4,5,9,8),\qquad B=(7,2,9,4,1,6,3,8,5).
\]
Forgetting ranks within tied letter classes and refining again is a second contracting idempotent, now on \(P\). Indeed, in a fixed prefix let \(L,T\) be the counts strictly below, and at or below, a given letter class. At the cutoff after its first \(r\) ranks, the canonical refinement has count \(\min(L+r,T)\), the largest possible count. This also proves monotonicity and that the fixed-point order is precisely the original word order. Canonical refinement preserves the required position inequalities, including equality before refinement. In the fiber over \(A\) the rank pairs \((2,3),(4,5),(7,8)\) may be flipped independently; all eight permutations still belong to \(P\), since \(a\) has distinct letters across each pair in \(I\). Denote the flips by \(u,v,w\), and the resulting permutations by \(A_J\) for \(J\subseteq\{u,v,w\}\).

For a given \(A_J\), its fiber under the first contracting idempotent consists of independently interchanging the position pairs starting in \(I\). Denote the elementary position interchange by \(s_i\). Bruhat intervals of the symmetric group have Möbius number \((-1)^{\ell(B)-\ell(C)}\) at \(C\le B\), where \(\ell\) counts inversions [BW82]. Provided \(A_J\le B\), the position interchanges that keep the result below \(B\) are precisely the subsets of
\[
 E_J=\{i\in I:A_Js_i\le B\}.
\]
Each interchange affects just its own prefix row, and the positions are disjoint. Thus (1), applied to the first contracting idempotent, gives the contribution \(0\) when \(E_J\ne\varnothing\) and \((-1)^{\ell(B)-\ell(A_J)}\) otherwise.

## 4. Three prefix tests

The permutation with all three rank flips has increasingly sorted prefixes
\[
 3,\ 13,\ 138,\ 1368,\ 12368,\ 123568,\ 1234568,\ 12345689,\ 123456789 .
\]
Those of \(B\) are
\[
 7,\ 27,\ 279,\ 2479,\ 12479,\ 124679,\ 1234679,\ 12346789,\ 123456789 .
\]
Hence even this largest fiber element is below \(B\). Each individual rank flip from its canonical order moves the larger of consecutive ranks earlier, so all \(A_J\le B\).

The following table lists the sorted prefix of length \(i\) after the position swap \(s_i\). No other prefix needs testing. Digits in a cell are successive entries, not an integer to be compared numerically.

| \(i\) | prefix of \(B\) | \(\varnothing\) | \(u\) | \(v\) | \(uv\) | \(w\) | \(uw\) | \(vw\) | \(uvw\) |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 27 | 27 | 37 | 27 | 37 | 28 | 38 | 28 | 38 |
| 5 | 12479 | 12467 | 13467 | 12567 | 13567 | 12468 | 13468 | 12568 | 13568 |
| 7 | 1234679 | 1234679 | 1234679 | 1235679 | 1235679 | 1234689 | 1234689 | 1235689 | 1235689 |

It follows that \(E_\varnothing=I\), \(E_u=\{7\}\), \(E_v=\{2\}\), \(E_w=\{5\}\), and \(E_J=\varnothing\) for \(|J|\ge 2\). Since \(\ell(A)=9\), \(\ell(B)=18\), and \(\ell(A_J)=9+|J|\), formula (1) for the second contracting idempotent gives
\[
 \mu_{D(\lambda)}(x,y)
 =\sum_{|J|\ge 2}(-1)^{9-|J|}
 =-3+1=-2 .
\]
This proves (ii).

## 5. Amplification

Take \(k\) consecutive copies of the nine-position forest, with no comparison across copies. A realizing staircase is obtained by concatenating the height vectors \(h,h+9,\ldots,h+9(k-1)\), where the addition is entrywise. The corner rows in each block are its original rows plus the corresponding offset. Translate the weight alphabet in block \(j\) by \(6(j-1)\), so the blocks have disjoint positive alphabets, and concatenate the translated lower and upper words.

At a block boundary the two endpoints have identical prefix multisets. In any word between them every prefix threshold count at that boundary is squeezed to the same value. Consequently each block has its prescribed multiset. Within a block the contributions of preceding blocks cancel from every intermediate prefix comparison, and dominance is blockwise. Conversely any tuple from the \(k\) original intervals gives a word between the concatenated endpoints. The resulting interval is their direct product. Its zeta matrix is the tensor product of the individual zeta matrices, and the same is true of their inverses. Its Möbius number is therefore \((-2)^k\), proving (iii).

## 6. A sharp threshold in stabilizer rank

The numerical failure begins at the third independent simple generator in the stabilizer of the ordered content. More precisely, delete the columns that are forced to carry zero (columns without a corner), as those fixed zeros contribute identically to every prefix threshold count and do not move; if any remaining zeros genuinely move among the occupied corner sites, count their multiplicity as an ordinary letter class. Write \(m_j\) for the letter multiplicities on the occupied positions.

**Proposition.** For every consistently ordered corner forest (in either the vertical or the horizontal embedding), if \(\sum_j(m_j-1)\le 2\), then every interval Möbius number of its dominant-word poset belongs to \(\{-1,0,1\}\). The bound on stabilizer rank is sharp.

**Proof.** In the horizontal embedding, reversing positions exchanges the two embeddings and dualizes the induced strong Bruhat order on fixed content via complementary prefixes [KM, Remark 2.4]; poset duality preserves the set of interval Möbius numbers, so it suffices to treat the vertical embedding. Use the increasing-alphabet convention of Section 3. Let \(P\) be the forest-dominant permutations on the occupied positions. Recoding distinct ranks by a strictly decreasing positive regular partition, [KM, Corollary 2.34] states that for \(z,B\in P\) with \(z\le B\), the coefficient \(\mu_P(z,B)\) equals \((-1)^{\ell(B)-\ell(z)}\) if the entire ambient Bruhat interval \([z,B]\) lies in \(P\), and \(0\) otherwise. The minimal refinement \(A\) of a word is forest-dominant: across two tied comparable sites the earlier position receives the smaller rank. The same count \(\min(L+r,T)\) from Section 3 shows that collapse followed by minimal refinement is a contracting idempotent on \(P\).

For fixed minimal refinements \(A\le B\), the possible ambient refinements of the lower word form the right coset \(W_J A\) obtained by multiplying \(A\) on the left by the parabolic stabilizer \(W_J=\prod_j\mathfrak S_{m_j}\), which permutes ranks inside each equal-value class. Both \(A^{-1}\) and \(B^{-1}\) are minimal-length representatives of their left cosets in \(W/W_J\) (equivalently, minimal in the one-sided right-quotient ordering). By the one-sided parabolic lifting theorem [S, Proposition 4.18, applied to \(A^{-1}\le B^{-1}\) and transported by inversion], the truncation \((W_J A)\cap[A,B]\) has a greatest element. The map \(v\mapsto vA\) identifies \(W_J\) with the Bruhat poset of \(W_J A\) and adds \(\ell(A)\) to length because \(A\) is the minimal representative. Thus \((W_J A)\cap[A,B]\) corresponds to a principal interval \([e,t]\) in \(W_J\). The subset of refinements \(z\in(W_J A)\cap[A,B]\) for which the entire ambient interval \([z,B]\) lies in \(P\) is an upper set of this interval: increasing \(z\) only shrinks \([z,B]\), and \([z,B]\subseteq P\) automatically enforces \(z\in P\). By (1) and [KM, Corollary 2.34], apart from one overall sign the desired coefficient \(\mu_{D(\lambda)}(x,y)\) is the alternating rank sum of this upper set.

For stabilizer rank at most two the only groups to consider are the trivial group, \(\mathfrak S_2\), \(\mathfrak S_2\times\mathfrak S_2\), and \(\mathfrak S_3\). Their principal Bruhat intervals are points, two-element chains, diamonds, or the full \(\mathfrak S_3\) interval with level sizes \(1,2,2,1\). In the latter, every member of level one is below both members of level two. Consequently, if an upper set starts at level one with \(a=1\) or \(2\) elements, its alternating sum is \(1-a\); if it starts at level two with \(b=1\) or \(2\) elements, it is \(b-1\). The other levels, the empty upper set, and the smaller interval types give absolute value at most one directly. The nine-letter example has three doubled classes, hence stabilizer rank exactly three. \(\square\)

## References

[BW82] A. Björner and M. Wachs, *Bruhat order of Coxeter groups and shellability*, Advances in Mathematics **43** (1982), 87–100. [DOI](https://doi.org/10.1016/0001-8708(82)90029-9).

[BW96] A. Björner and M. L. Wachs, *Shellable nonpure complexes and posets. I*, Transactions of the American Mathematical Society **348** (1996), 1299–1327. [DOI](https://doi.org/10.1090/S0002-9947-96-01534-6).

[KM] A. Khoroshkin and I. Makedonskyi, *Bubble sort and Howe duality for staircase matrices*, [arXiv:2502.21184v5](https://arxiv.org/abs/2502.21184v5).

[S] P. Sentinelli, *Special idempotents and projections*, [arXiv:2008.03065](https://arxiv.org/abs/2008.03065).

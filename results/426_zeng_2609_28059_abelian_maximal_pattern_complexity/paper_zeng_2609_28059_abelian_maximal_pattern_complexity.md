# Alphabet seeds and phase separation in Abelian maximal pattern complexity

## Abstract

For a non-eventually-periodic word with exactly \(\ell\) letters, all occurring infinitely often, we prove the proposed bound \(p^{*\mathrm{ab}}(k)\ge m\) when \(m(m-1)/2\le(\ell-1)k\) for every alphabet size from three through twenty-five. For arbitrary alphabets we prove the bound in several infinite regimes, including when there is no nontrivial eventually periodic alphabet quotient. We determine the unrestricted minima at pattern sizes two and three, and at size four on three letters. We give two exact finite maximization formulas, one for every infinitely colored forest support and one for the cyclic interleaving of a sparse binary word with distinct constant letters. Neither formula is asserted to give the unrestricted minimum at every size.

## 1. Notation and earlier bounds

The positions of an infinite word \(x\) are the nonnegative integers. For any finite nonempty set of positions \(S\), let \(P_x(S)\) be the set of letter-count vectors of the words read on \(n+S\), over all \(n\ge0\). Write \(p_x(k)=p_x^{*\mathrm{ab}}(k)=\max_{|S|=k}|P_x(S)|\) (using \(p_x(k)\) throughout as local shorthand for the Abelian maximal pattern complexity \(p_x^{*\mathrm{ab}}(k)\) of [1], not the ordinary contiguous factor complexity). The maximum exists because its values are bounded integers. We write \(L_\ell(k)\) for the infimum of these maxima over the words in the abstract. A tail can only decrease pattern complexity. Write \(g=\ell-1\), \(C(m)=m(m-1)/2\), and \(f(k)=\min\{t\in\mathbb{Z}_{>0}:C(t)\ge k\}\) (minimum over positive integers). All lower bounds below concern *exactly* \(k\) coordinates; none requires monotonicity in \(k\).

We use two preprint inputs of Zeng, Xue and Zeng [1], stated here to specify precisely the dependencies. First, a recurrent aperiodic word on \(a\) letters has \(p^{*\mathrm{ab}}(k)\ge k+a-1\) ([1, Theorem A]). Second, in the periodic-limit case described below with \(c\ge2\), their grouped bound and balanced-cost lemma ([1, Lemma 7.14 and the proof of Theorem E in §§7.1–7.2]) imply:
* for \(c\le m\le2g\), \(k\ge m-1\) suffices;
* for \(m\ge2g\), \(k\ge C(m)/g\) suffices.

Their Theorem E, for all words in the abstract, uses \(k\ge C(m)/g+g-1\). The binary minimum is already \(f(k)\) ([1, §5, Lemma 5.6, Proposition 5.7 and Corollary 5.8]). The arguments below sharpen finite ranges via prescribed-letter row seeding and majority phase separation, not the previously established leading asymptotic constant.

## 2. Alphabet extension and residue alphabets

A word in the orbit closure of \(x\) has every finite prefix occurring as a factor of \(x\). If this closure has no periodic point, it contains a minimal subsystem; the orbit of any point of that subsystem is recurrent and aperiodic (compare [1, Lemmas 2.3–2.4]). For clarity, a minimal subsystem exists by compactness and the descending-chain argument for closed invariant sets. Finitely many inverse images of any nonempty relatively open set cover it, giving bounded return gaps; a point with eventually periodic tail would instead yield a periodic point. Choose a point \(y\) in the subsystem, with alphabet \(B\) of size \(a\). For every \(S\), \(P_y(S)\subset P_x(S)\), by matching a sufficiently long finite factor.

There are arbitrarily long blocks on \(B\) arbitrarily far right. If \(B\) omits a letter, follow such blocks to the first letter outside \(B\); some fixed letter \(b\) thus occurs with arbitrarily long preceding \(B\)-blocks. For every fixed \(S\), align its largest offset with such an occurrence; the resulting vector has one \(b\) and otherwise uses only \(B\). Adjoin \(b\) to \(B\) and repeat. Each new vector is different from all previous vectors by its newest letter. We have shown
\[
                 p_x(k)\ge k+\ell-1
                 \qquad\text{if the orbit closure contains no periodic point}.       \tag{1}
\]
Since \(C(m)-g(m-g)=C(m-g)+C(g)\ge0\) (the polynomial \(C\) is nonnegative at all integers), this implies the proposed bound in this case.

Suppose now that there is a periodic point (following the periodic-limit reduction framework of [1, Lemmas 7.4–7.5]). A partition of the alphabet is called periodic here if the word of its block labels is eventually periodic. The common refinement of two such partitions is again periodic (use a common multiple of periods). Thus there is a finest one, with \(c\) blocks. One has \(1\le c\le g\), since the discrete partition would make the original word eventually periodic. Let \(r=\ell-c\). Choose a common multiple \(T\) of the period of a periodic point and an eventual period of the block word. Some fixed phase of the periodic point, denoted \(\gamma\), agrees with \(x\) on arbitrarily long intervals arbitrarily far right: take occurrences of increasing prefixes and pass to a fixed starting residue modulo \(T\). Bounded starts of arbitrarily long matches would imply an eventually periodic tail. Discard a finite prefix of length divisible by \(T\) so the block word is periodic and every residue \(s\) uses only letters of its infinite-occurrence alphabet \(A_s\). Each \(A_s\) lies in one block and contains \(\gamma_s\). Join two letters if they belong to one \(A_s\). The component partition is periodic (each residue uses just one component) and refines the finest partition; hence it equals that partition. In particular \(r\) is the sum of the component sizes minus one for each component.

## 3. Separating selected rows

Here a row with index \(z\) is evaluated on pattern columns \(p\) by the letter \(x_{z+p}\). We give details of the selection argument because the ability to prescribe the *first letter of every row* will matter.

Within a fixed residue, start a list at \(\gamma_s\). As in the first-exit argument, find a new letter preceded in this residue by arbitrarily long runs on the previous letters, and continue to exhaust \(A_s\). Along a subsequence of the actual occurrences of each new letter \(a_e\), the entire finite-alphabet left context converges coordinatewise to a left-infinite word \(v_e\). Thus \(v_e(0)=a_e\), and at strictly negative multiples of \(T\) it uses only earlier letters in this list. Every prescribed finite suffix of this context occurs arbitrarily far right, ending at the same residue, denoted \(s(e)\).

Take finitely many row types \(h\), each specifying a residue \(s_h\) and, if desired, one infinitely occurring letter there. Construct successive finite blocks of indices, each containing one row \(z_{i,h}\) of every type with its prescribed letter. Make the indices in block \(i+1\) larger than every index in block \(i\). Color pairs of blocks \(i<j\) by the finite tuple
\[
          \big(v_e(z_{i,h}-z_{j,l})\big)_{e,h,l}.
\]
The infinite Ramsey theorem gives infinitely many blocks on which the tuple is constant, with entries \(b_e(h,l)\). Use at most one row from each selected block. To change the current row \(z_{j,l}\), align it by a new column with a sufficiently far occurrence of the chosen suffix of \(v_e\). At the current row this gives \(a_e\); at each earlier row of type \(h\) it gives \(b_e(h,l)\). Such fresh columns exist arbitrarily far right, in residue \(s(e)-s_l\). Thus previously separated rows of the same type receive the same increment. For the current type write \(u_{e,l}={\bf e}_{a_e}-{\bf e}_{b_e(l,l)}\), where \({\bf e}_a\) is a coordinate unit vector. For every residue the directed edges giving these differences join each successive letter to an earlier one; they form a tree on \(A_{s(e)}\). Within one residue all its edge vectors are independent; across residues we can select \(r\) independent vectors, by taking a spanning tree in each component. Independence of forest edge vectors follows by removing leaves. The choices can depend on the current type.

If \(d\) independent permitted directions are available and there are \(t\) previously processed rows of this type, using at most
\[
 \rho_d(t)=\min\{L\ge0:\binom{L+d}{d}>t\}
\]
columns separates the current row from all of them. Indeed the nonnegative multiplicity vectors of norm at most \(L\) give \(\binom{L+d}{d}\) translated differences. Equality with any one previous row excludes at most one choice by independence. Distinct fresh physical coordinates realize any chosen multiplicities. Write \(W_d(q)=\sum_{t=1}^{q-1}\rho_d(t)\). Useful special cases are \(W_1(q)=C(q)\) and \(\rho_d(t)\le\lceil t/d\rceil\), the latter since the zero vector and the first \(L\) positive multiples of each unit vector already give \(1+dL\) choices. This proof extends the column method of [1, Lemma 7.8 and Theorem 7.9] by preserving prescribed initial letters at offset zero.

## 4. A lower bound with one seed coordinate

**Theorem 1.** In the periodic-limit case, put \(u=\max(0,m-\ell)\). Then
\[
       k\ge 1+\sum_{j=1}^{u}\left\lceil j/r\right\rceil
              \quad\Longrightarrow\quad p_x(k)\ge m.                       \tag{2}
\]

**Proof.** In each component choose one root letter \(\gamma_s\) from a residue there. Their pure vectors \(k{\bf e}_{\gamma_s}\) are available for every pattern of multiples of \(T\), using the matching intervals. Mark these \(c\) letters as known. Repeatedly select a residue meeting the known letters and adding \(d_i\ge1\) unknown ones, then mark its whole alphabet. Connectivity gives this ordering up to exhaustion and \(\sum_i d_i=r\). Such a residue has \( |A_s|-1\ge d_i\).

Order its new letters as follows. If \(\gamma_s\) is new, put it first; its pure vector is available. Starting from the old letters together with \(\gamma_s\), adjoin new letters by first exits along this residue. Each noninitial new letter has, on every pattern of multiples of \(T\), a vector containing it and otherwise using only preceding letters. Reserve the final new letter \(b_i\) of each residue. We have obtained \(d_i-1\) additional vectors there that do not use \(b_i\).

Choose \(q_i=1+t_i\) rows of that type, all with letter \(b_i\) at column zero. Start the pattern with \(\{0\}\). Apply §3 within each type using only directions from its own residue, so every added column is a multiple of \(T\); same-type separations survive later stages even at other types. The cost is at most \(1+\sum_i W_{d_i}(1+t_i)\). Enlarge to exactly \(k\) using arbitrary fresh multiples of \(T\) on which all selected rows simultaneously match \(\gamma\): take a match interval longer than their span plus \(T\). These padding columns give the same letter within each type. The \(q_i\) different vectors at this type all contain \(b_i\) by the seed and use only letters marked by this stage. They do not coincide with any earlier-stage vector or with the \(d_i-1\) vectors reserved at this stage. Counting the roots gives \(c+\sum_i(d_i-1+q_i)=\ell+\sum_i t_i\).

To allocate \(u\) increments, use rounds of \(r\) slots, including \(d_i\) slots of each type. Stop after the first \(u\) slots. At round \(a\) any increment costs at most \(a\), by the axis bound of §3. This proves (2). ∎

In particular \(p_x(k)\ge\ell-2+f(k)\): take the weaker rank-one cost \(1+C(m-\ell+1)\) for \(m\ge\ell\); the threshold for \(f(k)\ge t\) is \(k\ge1+C(t-1)\). Equation (1) also implies this statement. If \(c=1\), then \(r=g\). For \(m=g+1+u\), the right side of (2) is at most \(1+u+C(u)/g\), since \(\lceil j/g\rceil\le1+(j-1)/g\). This is at most \(C(m)/g\), with difference \((g-1)/2+u/g\). Smaller \(m\) are immediate. This proves the proposed bound for all \(m,k\) when \(c=1\).

## 5. A majority of columns in one residue

**Theorem 2.** Let \(c\ge2\), \(v=m-c\). Take an integer \(1\le j\le v\) with \(t=v-j\le(c-1)r\). Then
\[
                    k\ge\max\{C(j+1)+t,\ 2t+1\}
                    \quad\Longrightarrow\quad p_x(k)\ge m.                \tag{3}
\]

**Proof.** Pick one representative residue of each component, choosing a residue with at least two letters for one active component. Assign \(j+1\) rows to this representative, and assign one row plus at most \(r\) extra rows to each other representative, totaling \(t\) extra rows outside the active component. Apply §3 without prescribed letters or an initial column. For the active group use one local direction, spending at most \(C(j+1)\) columns, all multiples of \(T\). For each other group use the global \(r\) independent directions: each added row has at most \(r\) predecessors in its group and costs at most one column. Thus at most \(t\) columns need be nonmultiples of \(T\). Pad as in Theorem 1 with matching multiples of \(T\). Same-type separations persist. Every row has strictly more than half its entries in its own component, since its sample at every multiple of \(T\) lies there. Distinct components cannot have the same count vector. There are \(c+j+t=m\) vectors. ∎

For \(r=1\) we have \(c=g\). For \(c<m\le2g\), take \(j=1,t=m-g-1\). The cost in (3) is \(2(m-g)-1\), at most \(C(m)/g\) because the difference is \((2g-m)(2g-m+1)/(2g)\). The cases \(m\le c\) follow from (2), and \(m\ge2g\) from [1, Lemma 7.14 and the proof of Theorem E]. Hence the proposed implication also holds for this opposite extreme of the partition.

**Corollary.** The proposed implication holds for \(3\le\ell\le25\), for all \(k,m\). In every alphabet it holds if \(m\ge2g\) (combining (1) and the \(c=1\) case of Theorem 1 with the \(c\ge2\) periodic branch already proved in [1, Lemma 7.14 and the proof of Theorem E]).

**Proof.** By (1), (2), and the grouped bound of [1, Lemma 7.14], only \(2\le c\le g\), \(g+2\le m<2g\) require checking. Set \(K=\lceil C(m)/g\rceil\). If either (2) or \(m-1\le K\) applies, discard the pair. For the remaining pairs use
\[
 j=\max\{1,v-\lfloor(K-1)/2\rfloor,v-(c-1)r\},\qquad D=K-C(j+1)-v+j.
\]
Here \(1\le j\le v\), and (3) applies if \(D\ge0\). For transparency, the following small integer table records the number left before (3) and their minimum \(D\). Each entry follows by looping \(m=g+2,\ldots,2g-1\) and \(c=2,\ldots,g\) in these displayed expressions; for \(u=ar+b, 0\le b<r\), the sum in (2) is \(rC(a+1)+(a+1)b\).
 
| \(g\) | 2–6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| pairs |0|1|2|2|4|6|8|10|13|16|
| minimum |–|5|5|6|6|6|6|6|6|6|

| \(g\) |16|17|18|19|20|21|22|23|24|25|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| pairs |20|23|26|31|34|39|45|51|55|62|
| minimum |5|5|5|3|3|3|0|0|0|−4|

There is no negative value through \(g=24\). At \(g=25\) the only negative is at \(c=19,m=48,K=46\) (there \(r=j=7,t=22\)). This last computation marks a limitation of the test, not a word violating the bound. ∎

## 6. Small pattern sizes

For every \(\ell\ge3\), \(L_\ell(1)=\ell\), \(L_\ell(2)=\ell+1\), and \(L_\ell(3)=\ell+2\). The upper bounds follow from the explicit forest word in §7, or from the separated sparse construction of [1, Proposition 7.16]. For the lower bounds (1) suffices in its case; (2) proves the two-coordinate bound for every \(r\), and the three-coordinate bound if \(r\ge2\).

For \(r=1\), the only nonsingleton component is a pair, say \(a,b\). Choose a residue \(s\) using both letters, with periodic background \(a\). Relabel if necessary. There is a positive difference \(d\) of two \(b\)-positions in the residue word (in units of \(T\)). On the pair of offsets \(0,Td\) at phase \(s\), zero, one and two occurrences of \(b\) are possible: use a long \(a\)-block, a first exit from such a block, and the chosen pair. Choose \(0<h<T\) with phase \(s+h\) in a singleton component, so the additional offset \(h\) contributes a fixed singleton letter. These give three vectors with exactly one singleton entry counted with multiplicity. Each of the \(\ell-2\) singleton letters yields another vector with at least two copies of that letter, by taking the initial phase there. These vectors are distinct. Consider the phase \(s-h\) modulo \(T\). If it belongs to the binary component, all three samples lie in that component, giving one further vector. If it is a singleton phase, select it as the representative for that singleton above; its sample at offset \(h\) visits phase \(s\) (while the samples at offsets \(0\) and \(Td\) remain in phase \(s-h\)) and can be either \(a\) or \(b\), giving two distinct vectors for that singleton. In either case there are at least \(\ell+2\). Finally \(L_3(4)=5\): (2) with rank one suffices, and the cyclic two-interleaving in §8 has maximum five (the possible profiles, up to rotation, are \((0,4),(1,3),(2,2)\), with counts \(5,5,3\), respectively).

## 7. Exact complexity of an infinitely colored forest

Let \(D\subset\mathbb N_0\) have acyclic bipartite incidence graph, with edge \(ns\) precisely when \(n+s\in D\). Color its elements with colors \(1,\ldots,g\), each used infinitely often; elsewhere put zero. Let \(\mathcal V_g=\{v\in\mathbb N_0^g:|v|_1\ge2\}\). Then its exact complexity is
\[
  1+g+\max\{|F|:F\subset\mathcal V_g,\quad
                       \sum_{v\in F}(|v|_1-1)\le k-1\}.                   \tag{4}
\]
Equivalently take the cheapest vectors first: at cost \(t-1\) there are \(\binom{t+g-1}{g-1}\) vectors.

For the upper bound choose one shift for each distinct heavy vector on a given \(S\). The finite induced graph on these shifts and the \(k\) offsets has at most the sum of the part sizes minus one edges; its shift degrees are the weights (generalizing the uncolored binary forest edge budget of [1, Lemma 5.6 and Proposition 5.7] to arbitrary colorings). For the lower bound (our multicolor co-attainment construction) acyclicity excludes repeated positive differences in \(D\) (a repeated difference gives a rectangle). Hence the gaps in \(D\) tend to infinity. For a prescribed finite feasible \(F\), start at offset zero and choose one distinct anchor \(n_v\in D\) per vector, colored as any one required letter. For every remaining required letter of \(v\), take a fresh offset \(p=d-n_v\ge0\) with \(d\in D\) of that color and \(n_w+p\notin D\) for all other anchors. For each \(w\ne v\) at most one \(d\) is forbidden, by uniqueness of the fixed nonzero difference \(n_w-n_v\). Finite exclusions cannot exhaust an infinite color. Pad unused offsets where all anchors are zero, using long gaps. The prescribed heavy vectors are attained. Every fixed finite pattern also sees zero by a long gap, and each singleton by aligning any chosen offset to an arbitrarily isolated occurrence of that color. Thus (4) holds without any progression restriction. The same construction allows all anchors to be arbitrarily far right.

One explicit support is \(D=\{3^j:j\ge0\}\), colored by \(1+(j\bmod g)\); the acyclicity of \(\{3^j:j\ge0\}\) via the largest-sum edge argument is recalled from [1, Corollary 5.8]: on a hypothetical cycle, take an edge of largest sum \(M\); each adjacent edge has smaller sum at most \(M/3\), so each endpoint is at most \(M/3\), impossible. This word is aperiodic because the gaps tend to infinity despite infinitely many nonzeros. For \(g>1\) no such colored forest realizes the unrestricted minimum at all sizes. Indeed take in (4) all vectors with weights from two through \(n\); their number grows as a positive constant times \(n^g\), and their budget is \(O(n^{g+1})\) by summing the displayed binomial counts. At those sizes complexity divided by \(\sqrt k\) is unbounded. By contrast [1, Proposition 7.16] gives a single word with complexity at most \(\sqrt{2gk}+2g\). This excludes a class of candidates, not the existence of every possible minimizer.

## 8. Exact complexity of a separated sparse interleaving

Consider the separated sparse interleaving construction of [1, Proposition 7.16]: at positions \(gn\) put the indicator of \(\{3^j:j\ge0\}\) at index \(n\), and at each remaining residue put its own constant letter. While [1, Proposition 7.16] derives an asymptotic upper estimate, we determine its exact Abelian maximal pattern complexity for every \(g\) and \(k\) via equal-rotation packing. For a pattern of size \(k\) let \(a_i\) count its offsets in residue \(i\). For every weak composition \(a\) of \(k\) of length \(g\), group the \(g\) rotations of \(a\), retaining multiplicities, by equality. For each class of multiplicity \(d\) with first entry \(t\), give it score one if \(t=0\); otherwise give it score
\[
 2+\max\{j:\{1,\ldots,j\}\text{ fits into }d\text{ bins of capacity }t-1\}.    \tag{5}
\]
The maximum, over compositions, of the sum of class scores is the exact complexity of this word.

Indeed in each starting phase the rotated profile is recovered from the Parikh vector: the binary letters supply the total in the first component and the other letters are unique to their residues. Distinct profiles therefore give disjoint sets. Within one profile with \(t>0\) all phases have binary counts zero and one. For each other count \(b\ge2\) in their union choose a phase realizing it. Formula (4)'s edge bound (from [1, Proposition 5.7]) gives a capacity \(t-1\) for the assigned costs \(b-1\) in that phase. Sorting distinct positive costs increasingly and replacing them by \(1,2,\ldots\) cannot hurt feasibility. Conversely assign the costs of an optimal packing to the phases. Each phase samples the active binary residue through a *different* residue slice of the offset pattern. Construct that slice using the anchor proof of (4) with the prescribed counts and exactly \(t\) offsets; take their union after multiplying by \(g\) and adding their residues. Each slice's possible carry shifts its binary starting row by zero or one, which loses no witness when the anchors and singleton witnesses are chosen far right. This proves (5). In particular adding the individual binary maxima without checking equal rotations can overestimate the answer.

## Scope and limitations

The finite test (2)–(3) and the grouped bound apply to every alphabet, but do not prove the proposed implication in the entire intermediate region for arbitrarily large alphabets. The unrestricted values outside the specified small sizes, and the existence of a single unrestricted extremal word for every size, are not determined here. Exact formulas for individual words are upper bounds for the minimum, not classifications of all minimizers.

**Reference.** [1] Q. Zeng, Y. Xue and C. Zeng, *Abelian maximal pattern complexity and extremal words*, preprint, [arXiv:2609.28059v5](https://arxiv.org/abs/2609.28059v5), 6 November 2026.

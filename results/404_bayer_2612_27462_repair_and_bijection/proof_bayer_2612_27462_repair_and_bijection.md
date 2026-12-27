# A source-set toggle for the two-row-and-leg Schur coefficients of claw-free graphs

## Abstract

The fixed-point formula of Bayer, Castellano and Celano, arXiv:2612.27462v1, depends on a numerical labeling in a way that the Schur coefficient cannot. On two disjoint three-vertex paths it gives 26 instead of 25. We identify the lost comparison in their third cancellation and repair it without changing either of the first two cancellations or the priority rule. The eligible vertices are the sources of the oriented graph left after the first block is removed. Extracted vertices are inserted into the entire increasing tail. A fixed orientation now supplies both the invariant candidate set and the invariant sorting keys. This yields a positive formula for every claw-free graph with arbitrary labels and, on incomparability graphs, a reversible path algorithm from poset tableaux. There is also a complementary result: for a naturally labeled poset the original, unmodified rule works. The literal unrestricted bijection asked for in Problem 7.1 cannot exist; our bijection answers its corrected version for all labels and its original version for natural labels.

## 1. The signed set and the obstruction

Write \(\lambda=(a,b,1^k)\), \(a\ge b\ge1\), \(\ell=k+2\), \(n=a+b+k\). All graphs are finite and simple; the labels are distinct and totally ordered. The orientation used here sends an edge **from the earlier to the later vertex** of a word. It is the reverse of the convention in BCC, Definition 3.3; the integer rank itself is unchanged. For a vertex \(v\) in a word let \(r(v)\) be the greatest number of vertices on a directed path ending there, and set \(K(v)=(r(v),v)\), lexicographically. CG-descents are adjacent decreases of \(K\).

A state is a tuple \(U=(U_1,\ldots,U_\ell)\) of disjoint independent sets covering the vertex set, for which
\[
                 \sigma_i=i-\lambda_i+|U_i| \quad(1\le i\le\ell)
\]
is a permutation. Its sign is \(\operatorname{sgn}\sigma\). Read the blocks in order, reading each block by decreasing \(K\). This definition is not circular: an independent block has no internal edge, so all its ranks are determined by earlier blocks. We use \(X=U_1,Y=U_2,q=\sigma_2\). BCC, Corollary 4.5 and Theorem 4.6 (source lines 830–833 and 840–843), identify the signed sum over these states with \([s_\lambda]X_G\). For clarity, here is the geometry behind the state description.

**Diagonal construction.** Index the cell in row \(i\), column \(c\), by diagonal \(d=i-c+1\). Put \(h_i=i-\lambda_i+1\). The hook of index \(i\) occupies diagonals \(h_i,\ldots,\sigma_i\), possibly an empty interval. For each \(d\), place its active intervals in increasing index order down diagonal \(d\). Indeed \(h_i\) strictly increases and \(\sigma_i\ge h_i-1\). The active count equals \(\#\{i:h_i\le d\}-\#\{i:\sigma_i<d\}\): each removed index has already started, even for an empty interval. On a nonempty diagonal the second term is \(\max(0,d-1)\); the rows with a cell there are exactly the initial segment \(h_i\le d\) after deleting those first \(\max(0,d-1)\) rows. A nonempty new interval starts at the bottom, in its own row. From \(d\) to \(d+1\) at most one interval is lost. For \(d<1\) none is lost and the top row stays put. For \(d\ge1\) the top row increases by one, and at most one earlier interval disappears. Thus each surviving interval stays in the same row or goes down one row, a left or down step respectively. Conversely disjoint such paths cannot reverse order between diagonals, so this construction is forced. Allen–Mason's permutation sign identity (BCC Proposition 2.5, lines 265–266) gives the asserted sign. A descending key run contains no edge between any two of its vertices, since rank strictly rises along every edge in word order. Hence the independent-block and labeled-hook descriptions are inverse.

Recall the first two cancellations. In the bipartite graph on \(X\cup Y\), every component is a path or even cycle: bipartiteness and claw-freeness bound degree by two. For each odd-order path, including an isolated vertex, record its smaller endpoint. List the marks by increasing numerical label, recording color 1 for \(X\), 2 for \(Y\). The ballot test fails exactly when some prefix has excess \(\#2-\#1=\sigma_2-\sigma_1\). (This form also covers a negative threshold.) The first such prefix specifies BCC's map \(\alpha\): swap the two colors of all its components and refill the blocks canonically. The sign update is
\[
                  \sigma'=\sigma\circ(1\ 2).
\]
The signed excess of the swapped prefix is reversed, its marked components are unchanged and the same stopping time reverses the map. On the complement \(\sigma_1=1\) by BCC Lemma 6.8. If the key word has a descent starting strictly after \(X,Y\), use the first one. If its first letter starts a long leg hook in slot \(i\), split off this letter into slot \(i\), putting the rest into the empty slot \(i+1\). Otherwise merge the singleton in slot \(i\) with the next hook into slot \(i\), vacating \(i+1\). In both directions
\[
                  \sigma'=\sigma\circ(i\ \ i+1).
\]
This is \(\beta\), preserves the word, and leaves that first descent in place. These are BCC's Lemmas 6.7 and 6.11; we do not modify or claim them. In the residual set \(\mathcal R\), BCC Lemma 6.12 leaves the following precise form:
\[
       |X|=a,\quad |Y|=b+q-2,\quad
       U_3=\cdots=U_q=\varnothing,\quad
       U_{q+1},\ldots,U_\ell\text{ are singletons in increasing }K.
\]
Here \(q\ge2\), and \(\sigma=(1,q,2,3,\ldots,q-1,q+1,\ldots,\ell)\), with the identity understood when \(q=2\).

For any independent \(D\supset Y\) disjoint from \(X\), put \(H_v=G[X\cup Y\cup\{v\}]\) for \(v\in D\). Assign priority 0 if \(v\) is the smaller endpoint of its odd-order path in \(H_v\); priority 1 if it is an endpoint of an even-order path there; and priority 2 otherwise. A singleton is its own smaller endpoint. Write \(s_D(Y)\) for the minimizer of (priority, numerical label). In v1, \(D\) is \(Y\) together with the longest initial segment of the singleton tail whose union with \(Y\) is independent. At \(q=2\) and \(s_D(Y)\in Y\) the point is fixed. Otherwise toggle this vertex in \(Y\) and sort the portion of the tail in \(D\), leaving the outside tail unchanged.

**Proposition 1 (local obstruction).** The v1 toggle does not preserve its domain, even on incomparability graphs with five vertices.

*Proof.* Use the poset with covers \(2<5,\ 5<1,\ 5<3,\ 4<1,\ 4<3\); its incomparability edges are \(13,24,45\). For \(\lambda=(1^5)\) start at \(U=(4,25,-,3,1)\), where concatenated digits denote a block, not a prescribed order. Its permutation is \(13245\), word \(45231\), positional ranks \(1,2,2,1,2\). The single odd-path letter is 2, with threshold 2, so the state is ballot; the singleton tail is increasing. The contiguous pool is \(\{2,5,3\}\). Vertex 2 is the smaller endpoint of \(2-4-5\); vertex 3 in its test graph is isolated. Both have priority 0 and 2 wins. Removing it produces \((4,5,3,2,1)\), with ranks \(1,2,1,2,2\), and creates a tie-rank descent \(2,1\). The next step merges those two vertices: the full piecewise map does not square to the identity. In the proof at \(\texttt{THCandCG.tex}:2120\text{–}2121\), unchanged individual ranks are used to conclude absence of descents. The pair meeting at the end of the sorted segment has changed. This contradicts Theorem 6.18 (lines 2099–2104), rather than just its proposed proof. \(\square\)

**Proposition 2 (counting obstruction).** For \(\lambda=(2,2,1,1)\) the right side of Theorems 1.1 and 6.19 can exceed the Schur coefficient; relabeling the same poset can remove the excess.

*Proof.* Take covers \(1<4,\ 4<3,\ 4<5,\ 2<3,\ 2<5,\ 3<6\). The incomparability graph is the disjoint union of \(1-2-4\) and \(3-5-6\). In particular it has neither a claw nor an induced four-cycle, so the poset has neither \(3+1\) nor \(2+2\). By edge inclusion-exclusion \(X_{P_3}=p_1^3-2p_1p_2+p_3=e_1e_2+3e_3\). The vertical-strip path counts to \(2211\) for the products with factor sizes \(1122,123,33\) are \(4,2,1\), so the required coefficient in the square is \(4+6\cdot2+9=25\).

Here is a reproducible finite sum on the other side. Run through the 720 words. For word \(w\), compute \(r_i=1+\max(\{r_j:j<i,\ w_jw_i\in E\}\cup\{0\})\). Require decreases at both internal positions 1 and 3 (allowing additional descents elsewhere). Color the first and second pairs 1 and 2, respectively, and apply the ballot test above with threshold 1. Require the last two keys to increase. Form \(D\) with the contiguous test above and retain the word if the priority winner is in the second pair. The successive totals are 100, 64, 36, **26**. For an auditable breakdown, these last counts by the first unordered pair are:
\[
\begin{array}{c|rrrrrrrrrrr}
 X&13&23&14&34&15&25&45&16&26&36&46\\\hline
 \text{printed targets}&4&2&5&2&5&2&1&2&1&1&1\\
 \text{source targets below}&4&2&5&2&4&2&1&2&1&1&1
\end{array}
\]
No other pair is independent. At $X=\{1,5\}$, the unique printed target absent from the source-set count is $(15,46,2,3)$: the contiguous scan stops at the blocking vertex $2$ (adjacent to $4$), leaving $4$ as the priority-0 winner, whereas deleting $X=\{1,5\}$ leaves $3$ with no remaining predecessor so $3$ enters the residual source set and outranks $4$ as the smaller endpoint of the component $3\text{--}5\text{--}6$. After exchanging numerical labels 1 and 3 the first three totals are unchanged and the last is 25. These five- and six-vertex witnesses are minimal by order for the respective failures: exhaustive tests in Section 6 include every labeled claw-free graph through order five (no earlier square failure; no earlier count failure).

One can see the obstruction to a literal bijection without trusting any purported bijection. A printed target \((15,36,4,2)\) has the following tentative inverse path using the tableau move of Section 5 and the printed hook moves:
\[
 (15,36,4,2)\xrightarrow{A}(15,346,-,2)
 \xrightarrow{\gamma}(15,46,3,2)\xrightarrow{A}(15,46,23,-)
 \xrightarrow{\beta}(15,46,3,2).
\]
The last state repeats with the same next color. \(\square\)

The labeling hypotheses here matter. BCC, line 334, permits vertices from the positive integers; the CG specialization at lines 395–401 uses \([n]\). Neither Theorem 1.1 (lines 204–211) nor its restatement (2236–2245) fixes any poset or requires a linear extension as vertex order. The PDF agrees (pp. 2, 5–7, 25, 28–29). The counterexample disproves the printed **enumeration**, not positivity of the coefficient, the general signed expansion, or Gasharov's interpretation.

## 2. A pivot lemma independent of the ordering of the tail

The following purely bipartite fact isolates what is valid about the priority rule. It applies to either eligible set used in this paper.

**Lemma 3 (fixed-pool pivot).** Let \(X,E\) be disjoint independent sets in a claw-free graph, \(E\ne\varnothing\), and let \(Y\subseteq E\). With \(s=s_E(Y)\) and \(Z=Y\mathbin{\triangle}\{s\}\), one has \(s_E(Z)=s\), with unchanged priority.

*Proof.* A vertex \(v\in E\) has the same degree in every test graph containing it: its neighbors are exactly its neighbors in \(X\). This degree is 0, 1 or 2. A degree-zero vertex always has priority 0 and a degree-two vertex always has priority 2. A degree-one vertex is a terminal of a path component of the **fixed graph** \(G[X\cup E]\). In its test graph it has priority 1 unless the other terminal \(t\) of that fixed path belongs to \(E\), all intervening \(E\)-vertices are in \(Y\), and \(t\in Y\). In that last case it has priority 0 if \(v<t\), and 2 if \(v>t\). This follows by traversing the path from \(v\): a missing \(E\)-vertex leaves an \(X\)-terminal at the first break. A terminal in \(X\) also gives an even-order path.

If \(s\) has degree zero, no other priority changes. If it has degree one, only the opposite terminal \(t\in E\) could change priority, and only if all the intervening \(E\)-vertices are present. In that situation \(t<s\) is impossible for a selected \(s\): if \(t\) is present, \(s\) has priority 2 while \(t\) has priority 0 or 1; if \(t\) is absent, \(s\) has priority 1 and the smaller \(t\) has priority 0 or 1. For \(s<t\), \(t\) has priority 1 or 2 on both sides, while \(s\) has priority 0 or 1 on both sides. Thus \(t\) never outranks \(s\). Finally, if any \(E\)-vertex has degree zero or one, there is a candidate of priority at most 1: a smaller terminal of an \(E\)-to-\(E\) path, a lone \(E\)-terminal, or an isolated vertex suffices. Thus a degree-two winner implies that all candidates have degree two; their priorities are constant. Note that Lemma 3 preserves the **selected vertex $s$ and its priority**, not the priority of every non-winning candidate or the full two-sided ballot encoding: for example, on the path $1\text{--}2\text{--}3$ with $\lambda=(1,1,1)$, $X=\{2\}$, $Y=\{3\}$, tail $1$, and $E=\{1,3\}$, the winner $s=1$ keeps priority 0 while $3$ changes from priority 1 (endpoint of an even path) before toggling $1$ into $Y$ to priority 2 (larger endpoint of the odd path $1\text{--}2\text{--}3$) afterward; the proof permits this change. This proves the claim. \(\square\)

**Lemma 4 (ballot preservation).** In the residual convention \(\sigma_1=1\), toggling that pivot into \(Y\) with \(q'=q+1\), or out of \(Y\) with \(q'=q-1\ge2\), preserves the ballot test.

*Proof.* The allowed excess \(\#2-\#1\) is \(q-2\). In priority 0 the graph with \(s\) present has an odd path whose smaller terminal is \(s\); deletion leaves an even path or the empty component. The extra letter in the larger state's encoding is a 2, with mark \(s\). On insertion the bound increases by one. On deletion this is the **first** 2: every mark giving a 2 in the graph with \(s\) present is itself an eligible priority-zero vertex in \(Y\), and \(s\) wins there by Lemma 3. Before this mark the excess is nonpositive, admissible since \(q'\ge2\); after deletion the old excess and its bound both decrease by one. For priorities 1 and 2 there are no 2 marks on either side: such a mark would be an eligible priority-zero vertex, contradicting Lemma 3. Thus both encodings satisfy the required bound. \(\square\)


## 3. The repaired cancellation on arbitrary claw-free graphs

For \(U\in\mathcal R\) orient \(G\) in the forward word direction and denote this orientation by \(O\). Delete \(X\) and let
\[
                  E=E(O,X)=\{v\notin X:\deg^-_{O[V\setminus X]}(v)=0\}.
\]
In the BCC orientation these would be *sinks*. All elements of \(Y\) belong to \(E\); two sources cannot be adjacent. Equivalently, scan \(Y\) and then the singleton tail: a vertex of the tail is eligible precisely when it has no neighbor anywhere earlier in this **residual** scan. Failure at one vertex does not stop the scan.

**Definition 5 (source toggle).** Choose \(s=s_E(Y)\). Fix \(U\) if \(q=2\) and \(s\in Y\). In all other cases put \(Y'=Y\triangle\{s\}\), \(q'=2+|Y'|-b\). Keep \(X\), fill \(Y'\) in decreasing key order, leave slots \(3,\ldots,q'\) empty, and put **all** vertices outside \(X\cup Y'\) in increasing key order into the remaining singleton slots. Use the keys of the input.

**Theorem 6 (replacement for 6.18).** The source toggle is an involution of \(\mathcal R\), sign-reversing on nonfixed points. Its fixed points have identity permutation and \(s_E(Y)\in Y\).

*Proof.* Inserting \(s\) from the tail is possible only when the tail is nonempty; then \(q<\ell\). Removing \(s\) from \(Y\) is permitted only when \(q>2\); then \(Y'\) has at least \(b\) vertices. Thus \(2\le q'\le\ell\), and the indicated lengths and permutation are admissible. Independence follows from \(Y'\subseteq E\). Each edge of \(O\) remains forward: \(X\) is still first; in the residual graph a vertex of \(Y'\) has no predecessor; and an edge entirely in the remaining tail strictly increases rank and hence key. Consequently the output induces exactly \(O\). Both \(r\) and \(E\) are therefore unchanged. The new tail is increasing at *every* position, not just within a chosen interval. Lemma 4 gives ballot preservation, and Lemma 3 gives the same selected vertex. An outward move ends with \(s\notin Y'\); an inward move has \(q'=q+1>2\). Thus the inverse move is never suppressed by the floor at \(q=2\). After two moves one has the old \(X,Y,q,O\), and the prescribed orders recover the identical state.

The permutation updates, expressed as swaps of **positions** of \(\sigma\), are
\[
 \sigma'=\begin{cases}
   \sigma\circ(2\ \ q+1),&s\notin Y,\\
   \sigma\circ(2\ \ q),&s\in Y,\quad q>2 .
 \end{cases}
\]
Indeed an inward move exchanges end values \(q,q+1\) previously in positions \(2,q+1\); an outward move exchanges \(q,q-1\) in positions \(2,q\). Neither is a cyclic permutation of all shifted singleton contents. Each sign flips. The remaining condition \(q=2\) is precisely \(\sigma=\mathrm{id}\) on \(\mathcal R\). \(\square\)

**Corollary 7 (replacement for 1.1 and 6.19).** For every numerically labeled claw-free graph,
\[
 [s_{(a,b,1^k)}]X_G=\#\{U:\sigma=\mathrm{id},\
   U\text{ is ballot},\ \text{the singletons below }Y\text{ have increasing keys},\
   s_{E(O,X)}(Y)\in Y\}.
\]
Here ballot means that the ordered odd-component marks of \(G[X\cup Y]\) have nonnegative \(\#1-\#2\) in every prefix. Indeed use \(\alpha\) on ballot failures, \(\beta\) on the remaining tail-descent states, and Theorem 6 otherwise. The first two domains are invariant by the cited BCC lemmas, and the third is invariant by Theorem 6. Call this piecewise matching \(B^\star\). BCC's signed expansion now has only positive fixed terms. Positivity is restored for the **same graph and shape range**; only the fixed-point definition changes.

The ordering used for the ballot test and the numerical priority tie-breaks are not replaced by a labeling chosen to make the graph convenient. The repair concerns just the candidate pool and the extent of sorting. In the five-vertex example the new move lands at \((4,5,3,1,2)\), and goes straight back. In the six-vertex example it removes exactly one printed target, namely \((15,46,2,3)\); it is not a matter of discarding the starting point of the failed inverse walk. We do not claim uniqueness of this repair under an unspecified notion of minimality. Merely changing moving edges while retaining the printed fixed points is impossible by Proposition 2.

## 4. Why the printed rule works for natural labels

**Theorem 8.** Suppose \(P\) is \((3+1)\)-free, \(G=\operatorname{inc}(P)\), and \(u<_P v\) implies \(\operatorname{label}(u)<\operatorname{label}(v)\). The original v1 toggle with its original contiguous pool \(D\) is an involution on its intended domain; the original fixed-point formula holds.

*Proof.* Original toggles merely permute vertices of the contiguous independent interval \(D\). This preserves every edge direction and rank, and, provided the state remains in the residual domain, the pool is identical: its union is unchanged and the first excluded singleton, if any, still has a neighbor in that union. Lemmas 3–4 therefore apply to \(D\). Only the order of the singleton tail needs checking. Inward moves delete one singleton and introduce no inversion in the resulting subsequence. For an outward move, within \(D\) the singleton part is sorted. If there is no following vertex there is nothing to prove. Otherwise let \(z\) be the first excluded vertex. All old singleton keys in \(D\) were less than \(K(z)\). Hence a newly created descent at the boundary would require \(K(s)>K(z)\).

Take a neighbor \(t\in D\) of \(z\), which exists by maximality of \(D\). Each vertex in \(D\) has rank 1 or 2, since the only possible earlier neighbors lie in the independent set \(X\). Now \(r(z)>r(t)\ge1\). Hence \(K(s)>K(z)\) forces \(r(s)=r(z)=2,\ r(t)=1\), with numerical label \(z<s\). In particular \(s,z\) cannot be adjacent (an edge in word order would strictly raise rank), so \(z<_P s\) by naturality. The vertices \(s,t\) are distinct and comparable because they belong to \(D\). The relation \(s<_P t\) would imply \(z<_P t\), contradicting their edge. Thus \(t<_P s\) and its numerical label is smaller. Finally, rank 1 means \(t\) has no neighbor in \(X\), and independence of \(D\) makes \(t\) isolated in \(H_t\). It has priority 0, with a smaller label than \(s\). This contradicts the pivot choice. There is no new boundary descent. Invariance, reversibility and the floor/sign conditions now follow as in Theorem 6, using the contiguous sorted fragment in place of the full tail. \(\square\)

This result is a restriction of hypotheses, not a reading of those hypotheses into the printed theorem. It requires a poset; the source repair, by contrast, is intrinsic to *any labeled claw-free graph*.

## 5. The tableau bijection

Let \(P\) be \((3+1)\)-free, with no compatibility assumed between its order and the numerical labels, and let \(G=\operatorname{inc}(P)\). This graph is claw-free: the leaves of an induced claw would be pairwise comparable, and the center would be incomparable with all three. A \(P\)-tableau has all vertices once, strictly increasing rows in \(P\), and no entry strictly below its immediately upper neighbor **in the order \(P\)** (thus for geometrically lower \(y\) and upper \(x\) one forbids \(y<_P x\)).

In the signed set of Section 1, write \(\pi=\sigma^{-1}\). Array row \(j\) is the \(P\)-increasing ordering of \(U_{\pi(j)}\), of length \(\lambda_{\pi(j)}-\pi(j)+j\). This is well-defined since independent sets of \(G\) are chains of \(P\). Conversely the row and \(\pi\) recover each block and \(\sigma\); no CG convention is used to order a tableau row. Use the following version of **Gasharov's tail exchange** \(A\) on the arrays. For a row pair \(j,j+1\), column \(c\) is bad if the lower entry exists and either the upper entry is missing or the lower entry is strictly smaller in \(P\). Choose the least bad column \(c\), and there the greatest such \(j\). If none exists, fix the state. Write the selected rows as \(L,M\). The new upper and lower rows are respectively
\[
   L_{<c}\,M_{>c}, \qquad M_{\le c}\,L_{\ge c}.
\]
Exchange \(\pi(j),\pi(j+1)\), i.e. \(\pi'=\pi\circ(j\ \ j+1)\), or \(\sigma'=(j\ \ j+1)\circ\sigma\). Return rows to the blocks given by \(\pi'\), not the old \(\pi\).

For completeness, \(c\le |L|+1\) by minimality of \(c\). The new lengths are \(|M|-1,|L|+1\), as required. At a lower join, \(M_c<_P L_c\) whenever \(L_c\) exists. At an upper join with both pieces nonempty, \(L_{c-1}<_P M_{c+1}\): otherwise it must be incomparable with all of the chain \(M_{c-1},M_c,M_{c+1}\), since a comparison in the opposite direction would make \(c-1\) bad and a comparison in the forward direction would imply \(L_{c-1}<_P M_{c+1}\). This contradicts \((3+1)\)-freeness. Empty joins impose nothing. Earlier columns have unchanged entries; the new lower entry at \(c\) is still \(M_c\), and the new upper entry is \(M_{c+1}\) or absent. Thus \(c,j\) are selected again, including when there is another bad pair in this column above \(j\). The two cuts reverse. Every nontrivial move flips sign. At a fixed point the array lengths decrease weakly downwards, so the list \(\lambda_{\pi(j)}-\pi(j)\) decreases strictly; since these numbers are strictly decreasing in their original order, \(\pi=\mathrm{id}\). The other conditions are precisely those of a \(P\)-tableau.

**Theorem 9 (corrected Problem 7.1).** The following algorithm is a bijection from \(P\)-tableaux of shape \(\lambda\) to the coverings of Corollary 7, for every numerical labeling. Put each tableau row set into its corresponding block. Try \(B^\star\) first; if it fixes the current point, output the canonical hook filling. Otherwise follow that edge, then an \(A\)-edge, then a \(B^\star\)-edge, and so on until reaching a \(B^\star\)-fixed point. Invert by starting with the blocks of the hook, following \(A\) first and reading the final \(A\)-fixed point by its \(P\)-ordered rows. For natural labels one may instead use the original \(B\) throughout and obtains a bijection to the literal v1 targets.

*Proof.* This is the Garsia–Milne involution principle on a single signed carrier. Retain parallel edges if the two colors pair the same points. Each vertex has at most one edge of each color. A starting vertex fixed by both colors is isolated and maps to itself. Otherwise it has degree one, hence its finite connected component is a path, not a cycle (a two-edge parallel cycle has no endpoint). Its two ends must have missing edges of opposite colors: ends with the same missing color would be connected by an odd number of sign reversals, impossible for positive fixed points. The traversed edges are identical in reverse order. This proves termination, the endpoint rule and both inverse identities without relying on a computer enumeration. The last assertion uses Theorem 8. \(\square\)

For example the corrected inverse from the six-vertex target \((15,36,4,2)\) first takes \(A\) to \((15,346,-,2)\), then takes the source toggle to \((15,46,2,3)\), which is \(A\)-fixed. This explains simultaneously where the old loop is broken and why a point no longer counted as a target can still occur in the correspondence. No statement here solves an impossible bijection between the unchanged 25 and 26 objects.

## 6. Finite checks and their limits

The companion Python program is independent of the downloaded source and needs no external packages. For each order \(n\le6\), it generates every naturally labeled poset by adjoining a maximum-label element above an order ideal and removing induced \(3+1\)'s. Every finite poset has a linear extension; distinct directed relations obtained by permuting an isomorphism representative are deduplicated as actual labeled relations. A bit represents **one specific label assignment modulo poset automorphisms**, not an orbit multiplicity. Comparisons split these bits, so the same unlabeled state can travel along different edges for different labels. There is a separate mask for naturally labeled instances. All shapes in the theorem are included (orders zero and one have none).

| \(n\) | labeled posets | natural | old square failures, all / natural | tableaux / printed targets, all | tableaux / printed targets, natural |
|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 2 | 0 / 0 | 4 / 4 | 3 / 3 |
| 3 | 19 | 7 | 0 / 0 | 78 / 78 | 32 / 32 |
| 4 | 195 | 36 | 0 / 0 | 2,472 / 2,472 | 537 / 537 |
| 5 | 2,791 | 247 | 80 / 0 | 118,320 / 118,320 | 14,283 / 14,283 |
| 6 | 51,423 | 2,166 | 13,992 / 0 | 8,465,760 / 8,466,600 | 602,389 / 602,389 |
| 7 (sample) | 880 | 104 | 1,286 / 0 | 1,603,310 / 1,603,552 | 305,404 / 305,404 |

Square failures count labeled **states**, not distinct bad graphs or posets. The six-element run covers 173 isomorphism classes, 12,720 labeled orders containing \(2+2\), and 163,425,600 labeled states. The seven-element run uses 18 distinct poset isomorphism types (880 labelings, 104 natural, 596 containing \(2+2\)); it is a deterministic reproducible sample, not a census. Specifically, `verify_bayer_2612_27462_repair_and_bijection.py` starts from the transitive closures of four explicit 0-indexed cover lists—`[(1,4),(2,6),(3,0),(3,1),(5,3),(6,3)]`, `[(0,2),(1,3),(0,4),(1,4),(2,4),(3,4),(4,5),(4,6)]`, `[(0,2),(1,3),(0,4),(1,4),(0,5),(1,5),(0,6),(1,6)]`, and `[(0,2),(1,3),(4,5),(4,6)]`—and appends the first 14 naturally generated $(3+1)$-free posets at generator indices `j % 41 == 0` having pairwise distinct sorted incomparability-graph degree sequences; within each isomorphism orbit list `labs`, it deterministically selects `labs[:1] + labs[::max(1, len(labs) // stride)]` (deduplicated in order, with `stride = 128` for the first 4 classes and `24` for the remaining 14). The corrected matching has zero square failures, zero forward or inverse endpoint cycles, and zero inverse discrepancies. The forward and reverse traversals explicitly track visited state, next color, and label masks. Cycle components not incident to endpoints are permitted by the involution principle.

An oracle starting with literal permutations, not the signed carrier, calculates tableau and both target counts by position tests. A second calculation partitions vertices into independent color classes, accounts for factorial multiplicities of equal color-class sizes, and solves the unitriangular monomial-to-Schur system by horizontal-strip Kostka recursion. These tests compare individual shapes and labelings rather than totals. The six-vertex coefficient also has the independent vertical Pieri calculation in Proposition 2. To check the minimality statements without assuming all small claw-free graphs are incomparability graphs, all labeled claw-free graphs of orders 2, 3, 4, 5 are separately tested (respectively 2, 8, 60, 769 graphs). There are no preceding failures of the stated types. Additional graph-only checks use the five- and seven-cycles and the triangular net, without using a tableau oracle for them. The finite calculations are falsification tests, not the proof of Theorems 6, 8 or 9.

## References and attribution

- M. Bayer, B. A. Castellano and K. Celano, [*Some positive Schur coefficients of claw-free graphs*](https://arxiv.org/abs/2612.27462v1), v1, submitted 16 December 2026. [Source archive](https://arxiv.org/src/2612.27462v1), [PDF](https://arxiv.org/pdf/2612.27462v1). Source line references above are to \(\texttt{THCandCG.tex}\), SHA-256 \(\texttt{c5bfa847b9f42aa0cae12be71ffeb20c37d512516844860dd739acbdc9ae4dc9}\). Their signed model, ballot cancellation, descent cancellation and three-level pivot are retained. Their original contiguous domain and sorting rule are at lines 1693–1704 and 1729–1748. Problem 7.1 is at 2297–2299.
- V. Gasharov, [*Incomparability graphs of (3+1)-free posets are s-positive*](https://doi.org/10.1016/S0012-365X(96)83014-7), Discrete Math. **157** (1996), 193–197; [conference version](https://fpsac-archive.github.io/FPSAC94/ARTICLES/24Gasharov.pdf). The tableau interpretation and the array involution are his.
- T. Y. Chow, [*Descents, quasi-symmetric functions, Robinson–Schensted for posets, and the chromatic symmetric function*](https://timothychow.net/descents.pdf), J. Algebraic Combin. **10** (1999), 227–240. Grouping words by their acyclic orientation and using a rank refinement has prior precedent; no novelty is claimed for the existence of these fibers.
- R. Kaliszewski, [*Hook coefficients of chromatic functions*](https://arxiv.org/abs/1404.7531v4), preprint 2014, J. Comb. **6** (2015), 327–337. The ordinary-hook positivity problem and orientation interpretation precede the two-row-and-leg question; see also BCC Section 5 and Proposition 5.5.
- E. E. Allen, K. Celano and S. K. Mason, [*A new proof of an Eğecioğlu–Remmel inverse Kostka matrix problem via a Garsia–Milne involution involving Sym and NSym*](https://arxiv.org/abs/2511.18156), 2025. This is a prior tunnel-hook use of the involution principle; the underlying tunnel-hook model is due to Allen and Mason.
- A. M. Garsia and S. C. Milne, [*Method for constructing bijections for classical partition identities*](https://doi.org/10.1073/pnas.78.4.2026), Proc. Natl. Acad. Sci. USA **78** (1981), 2026–2028. The alternating-path principle, unlike the source-pool repair needed to apply it here, is classical.
- **Post-publication priority attribution (added 2026-12-27):** An independent GitHub repository [`Combin-Kai/clawfree-problem-71`](https://github.com/Combin-Kai/clawfree-problem-71) (committed 2026-12-25, ~48 hours prior to our commit) independently identified the $n=6$, $\lambda=(2,2,1,1)$ counterexamples ($K_1\sqcup P_2\sqcup P_3$ and $2P_3$), natural-labeling validity, a full-sink repair for arbitrary claw-free graphs via a two-step Jacobi–Trudi involution $J_L$, and a bijection routed through an auxiliary linear extension; an earlier unmerged open issue [`the-omega-institute/trureturing#46254`](https://github.com/the-omega-institute/trureturing/issues/46254) (2026-12-21) also recorded a single $n=6$ count mismatch ($20\ne 21$). The distinct contributions of the present manuscript are: (i) the minimal-order $n=5$, $\lambda=(1^5)$ local failure of Theorem 6.18 (Proposition 1); (ii) the in-place source-set repair $B^\star$ directly on BCC's original tunnel-hook carrier $\mathcal R$ preserving $\alpha,\beta$ and the three-level priority rule untouched (Theorem 6); and (iii) the single-carrier Garsia–Milne bijection working directly under arbitrary fixed labelings without rerouting through an auxiliary linear extension (Theorem 9).

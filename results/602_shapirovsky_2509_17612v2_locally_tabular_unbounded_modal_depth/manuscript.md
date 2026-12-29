# A locally tabular modal logic of infinite modal depth

**Abstract.** The ordinary unimodal logic of the finite cocktail-party graphs is locally tabular but admits no uniform bound on modal depth. For a valuation with at most \(q\) propositional colours, depth refinement within any one model stabilizes by round \(q-1\), and this is sharp. Across the entire class the exact least bound for \(k\ge1\) letters is \(2^k+1\). The defining frames have diameter two and consist of a single cluster. This gives negative answers to the modal-depth branch of Shehtman's 2016 question (whose superintuitionistic implication-depth branch was independently settled by Almeida [2]) and to Problems 2 and 3 of Shapirovsky [3].

## The frame class

For \(n\ge2\), partition \(2n\) points into \(n\) pairs, and put \(xRy\) exactly when \(x,y\) belong to different pairs. Write \(F_n\) for this frame and \(L\) for the formulas valid on every \(F_n\), under arbitrary valuations. Thus \(L\) is a normal unimodal logic; substitution is sound because the truth sets of substituted formulas are themselves an admissible valuation. Each \(F_n\) is symmetric, irreflexive and of diameter two. Its reflexive transitive closure is universal, so its skeleton has height one. Its pretransitivity index is two, not one: two distinct mates are reachable in two steps but not in at most one (in contrast to the \(1\)-transitive case, where every locally tabular unimodal logic has finite modal depth; see Shapirovsky [3, Example 6.24]).

A colour is a full truth assignment to the propositional letters under consideration. With \(k\) letters there are \(q=2^k\) possible colours. The palette of a pair is the set of colours it realizes, ignoring multiplicities.

**Proposition.** Every partition of \(F_n\) into \(q\) colours has a tuned refinement with at most \(q^2\) cells. In particular, \(L\) is locally tabular.

*Proof.* Classify a point by its colour and the palette of its pair. For a given colour \(a\), the palette is either \(\{a\}\) or \(\{a,b\}\) for one of the other colours. This gives the bound. From a point of palette \(S\), a nonempty cell \((b,T)\) is accessible if \(T\ne S\); when \(T=S\), it is accessible precisely if at least two different pairs have that palette. Accessibility to each cell is thus constant on each source cell, which is the tuning condition.

The projection to the cells, with an edge wherever an edge occurs between cells, preserves all formulas by induction. For fixed \(k\) there are only finitely many isomorphism types of pointed, coloured quotient models of size at most \(q^2\). A formula is determined modulo \(L\) by the subset of these realized types on which it holds. This proves finiteness of the free algebra at each finite rank. ∎

The local-tabularity conclusion is also consistent with uniform tunability of frame classes (Shapirovsky [3, Corollary 4.10]) and the preservation theorem for lexicographic sums ([3, Theorem 5.9]): our frames blow up the points of a difference frame into two-element fibres. The quantitative refinement bound above is useful because a finite quotient for each fixed alphabet does not supply a depth bound independent of that alphabet.

## Depth refinement as elimination of private colours

In a finite coloured model, let \(P_0\) be the colour partition, and obtain \(P_{t+1}\) by splitting each cell of \(P_t\) according to the set of \(P_t\)-cells reached in one step. The cells of \(P_t\) are exactly the equivalence classes for formulas of depth at most \(t\): a characteristic formula at the next round conjoins the present type with positive or negative diamonds of the characteristic formulas of the current cells. Conversely, Boolean operations and one application of diamond detect nothing else.

The following description works even when the parts of a complete multipartite frame have arbitrary nonzero sizes. Begin with all parts unresolved. At each round resolve, simultaneously, every remaining part containing a colour found in just that one remaining part. After \(t\) rounds, \(P_t\) has one cell per nonempty colour in each resolved part separately, and one cell for each colour across all unresolved parts together.

Indeed, the description holds initially. A cell supported in a single part is invisible precisely from that part; a cell represented in two or more parts is visible everywhere. Cells inside already resolved parts cannot split an unresolved cell. Among unresolved colour cells, precisely the private ones mark their own parts by the failure of a diamond. Each newly marked part is distinguished from every other part, while every still unmarked part sees the same set of old cells. No two points of the same colour in one part can ever split. This proves the description inductively, including rounds in which formal resolution of a part happens not to split any cell.

Consequently there are at most \(q-1\) strict refinements. Each strict round uses a private residual colour which then disappears from the set of unresolved parts. At the start of the last strict round at least two residual colours are needed: a private colour, and a different colour that occurs in more than one residual part and is about to split. In any round where no cell splits, no newly marked part contains a colour shared with another unresolved part (otherwise that colour would split in that round), so removing the newly marked parts leaves the support counts of all remaining colours unchanged and the partition operator reaches a fixed point, never splitting again. This is a statement about one model, not an identification of its depth with that of a whole logic.

## Witnesses attaining the bound

Fix \(m\ge1\) and \(m+1\) different colours \(c_0,\ldots,c_m\). Give \(F_{m+1}\) pairs \(A_0,\ldots,A_m\). For \(0\le i<m\), colour the two points of \(A_i\) by \(c_i,c_{i+1}\); colour both points of \(A_m\) by \(c_m\). Initially only \(c_0\) is private. After resolving \(A_0,\ldots,A_{t-1}\), and for \(t<m\), exactly \(c_t\) is private in the residual parts, and its unique part is \(A_t\). Thus at round \(t+1\) the colour \(c_{t+1}\) splits between \(A_t\) and \(A_{t+1}\), and no other cell splits. In particular there are exactly \(m+1+t\) cells at depth \(0\le t\le m\), and a \(c_m\)-point of \(A_{m-1}\) and one of \(A_m\) are still equivalent at depth \(m-1\).

For an explicit separator let \(C_i\) be the propositional minterm for \(c_i\) and set
\[
D_0=C_0,\qquad D_i=C_i\wedge\Diamond D_{i-1}\quad(1\le i\le m).
\]
Inductively \(D_i\) holds precisely at the \(c_i\)-points in \(A_i\): of the two parts containing \(c_i\), only \(A_i\) sees the preceding witness in \(A_{i-1}\). Thus \(D_m\) separates the indicated points at depth \(m\), but no shallower formula does. Even a putative equivalent using additional letters can be specialized by substituting falsity for all the extra letters, without increasing its depth.

## The exact depth across models

To compare points across different models over the same fixed finite signature of \(k\) letters, we use global depth-\(t\) types defined recursively by the propositional colour at depth \(0\) and by the pair consisting of a point's depth-\(t\) type together with the set of depth-\(t\) types of its one-step successors at depth \(t+1\) (equivalently, taking depth refinement in the semantic disjoint union of the models being compared). Each global depth-\(t\) type has a canonical characteristic formula of modal depth at most \(t\).

**Theorem.** The logic \(L\) is locally tabular and has infinite modal depth. Writing \(d_L(k)\) for the maximum of the least equivalent depths of \(k\)-formulas, one has
\[
               d_L(0)=0,\qquad d_L(k)=2^k+1\quad(k\ge1).
\]

*Lower bound.* Let \(q=2^k\), \(m=q-1\), and let \(M\) be the chain-coloured model just constructed. Form \(N\) by adding a second copy of the last monochromatic pair as a *different* part, adjacent to the first copy. Call the points in the last part or its copy terminal. Up to depth \(m\) corresponding points have identical global depth-\(m\) types in the two models. To verify this in the disjoint union of \(M\) and \(N\), label the cells after \(t\) rounds by the colour, with the index of its part appended for colours \(c_i\) with \(1\le i\le t\); both terminal copies take the same index \(m\). At \(t=0\) this is the common colouring. For \(t<m\) any cell confined to an old resolved part, as well as the still-private residual \(c_t\)-cell, has the same unique supporting part in each model. Every other nonempty cell occurs in at least two parts in each model. Consequently every corresponding point sees exactly the same cell labels in both models and the next round splits just \(c_{t+1}\), as before. For \(t>0\) the phrase “residual \(c_t\)-cell” designates its occurrence specifically in \(A_t\), not its already separated occurrence in \(A_{t-1}\).

At depth \(m\) the terminal cell is private in \(M\) and occurs in two parts in \(N\). For a nonterminal root, however, *all* depth-\(m\) labels are accessible in the same cases in the two models: in particular the terminal cell is visible in both. Corresponding nonterminal roots thus still agree through depth \(m+1\). In \(M\), no \(D_m\)-point sees another \(D_m\)-point; in \(N\), each terminal point sees one in the other terminal part. Hence
\[
                  \Diamond(D_m\wedge\Diamond D_m)
\]
distinguishes those roots, giving the lower bound \(m+2\).

*Upper bound.* Write \(s=q-1\). By the single-model elimination argument, inside each individual model \(M\) every realized global depth-\(s\) type \(u\) has a unique continuation \(e_M(u)\) to a global depth-\((s+1)\) type; a priori, \(e_M(u)\) is a model-internal function depending on \(M\). Consider roots in two models \(M,N\) with the same global depth-\((s+2)\) type. They realize the same set of global depth-\(s\) types: for any depth-\(s\) characteristic formula \(\chi\), the roots agree on \(\chi\vee\Diamond\chi\vee\Diamond^2\chi\), which has depth at most \(s+2\), and every world in either model lies within distance two of the root.

We claim that the two model-internal continuation functions \(e_M\) and \(e_N\) agree on this common domain of realized depth-\(s\) types. First, if \(u\) is directly accessible from the root in \(M\), pick a visible successor realizing \(e_M(u)\) and let \(\psi\) be the characteristic formula of \(e_M(u)\) (of depth at most \(s+1\)); then \(\Diamond\psi\) has depth at most \(s+2\) and holds at the root of \(M\), hence also at the root of \(N\), so \(N\) realizes \(e_M(u)\) as a continuation of \(u\), whence model-internal uniqueness in \(N\) forces \(e_N(u)=e_M(u)\). Second, if \(u\) is not directly accessible from the root in \(M\), then (by agreement of depth-\((s+1)\) types at the roots) \(u\) is not directly accessible from the root in \(N\) either, so every point of type \(u\) lies in the root's own part in both models. Such a point has the exact same set of one-step successors (all points outside the root's part) as its root; therefore its depth-\((s+1)\) continuation is determined by \(u\) together with the set of depth-\(s\) types directly visible from the root, which again agrees between \(M\) and \(N\). This proves \(e_M=e_N\) on the common domain. Matching points of equal global depth-\(s\) type across \(M\) and \(N\) is now a bisimulation: equality of \(e_M\) and \(e_N\) ensures that matched points have identical sets of depth-\(s\) successor types, yielding both forth and back conditions, and the relation contains the two roots.

For the fixed finite signature there are only finitely many global depth-\((s+2)\) types, each with a characteristic formula of depth at most \(s+2\). A disjunction of the characteristic formulas of those realized types satisfying a given \(k\)-formula represents it throughout the class. This gives \(d_L(k)\le s+2\). Finally, with no letters all points in all frames are bisimilar, since the frames are serial. ∎

This negatively resolves the modal-depth branch of Shehtman's 2016 question [1] (while the superintuitionistic implication-depth branch was resolved negatively by Almeida [2]) and answers Problems 2 and 3 of Shapirovsky [3] negatively already on finite single-cluster frames (where [3, Corollary 6.19] relates logic-wide and frame-class depth). It does not decide Problem 1 of [3], which asks whether finiteness at some fixed rank forces local tabularity for all extensions of a specified base logic: the logic constructed here is finite at *every* finite rank.

## References

1. V. B. Shehtman, “Bisimulation games and locally tabular logics,” *Russian Mathematical Surveys* 71 (2016), 979–981. [Article](https://www.mathnet.ru/eng/rm9731).
2. M. Almeida, “Local tabularity without bounded implication depth in superintuitionistic logics,” *Advances in Modal Logic (AiML 2026)*, EPTCS 447 (2026), 35–54, [arXiv:2601.11208](https://arxiv.org/abs/2601.11208).
3. I. B. Shapirovsky, “Generalizations of The Finite Height Criterion for Local Tabularity,” [arXiv:2509.17612v2](https://arxiv.org/abs/2509.17612v2), §§3.4, 4.2 (Corollary 4.10), 5 (Theorem 5.9), and 6 (Problems 2–3, Theorem 6.18, Corollary 6.19, Example 6.24).

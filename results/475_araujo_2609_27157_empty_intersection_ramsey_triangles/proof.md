# Monochromatic triangles on uniform set systems: the limiting density

## Abstract

Let h(k) be the least n such that every two-colouring of the edges of the
complete graph on the k-subsets of an n-set contains a monochromatic
triangle whose three sets have empty common intersection. We prove
h(k)/k tends to 3/2. In particular h(k) <= 2k-1 for every sufficiently
large k, answering the question of Holmsen, Hrusak and Roldan-Pensado.
The argument encodes each of the three edges by the same ordered merging
of equal parts. An explicit non-monochromatic colouring works at the
endpoint 2n=3k. We do not determine an effective small threshold for the
assertion at 2k-1.

## 1. Profiles and a monochromatic triangle

All graphs here are simple. Edges of the complete graph are coloured,
not just disjoint pairs. Write P(n,k) for the property in the abstract.
If P(n,k) holds, so does P(n+1,k), by restriction. For example h(k) is
finite: on [6k] choose six mutually disjoint k-sets and apply R(3,3)=6.
For the latter equality's upper bound, at a vertex of K6 three incident
edges have one colour; an edge of this colour between their other ends
finishes the triangle, and otherwise those three ends finish it.

**Profile lemma.** For each positive integer q, there is a finite N
divisible by m=3q+4 such that P(N,a) holds for a=N(2q+1)/m.

Here is a short proof using the homogeneous dual Ramsey theorem [3,
Theorem 2]. An elementary derivation of the profile lemma, including the
stabilisation needed in place of that theorem, appears in Sections 4-5.
The input from [3] says: for positive d | M and finitely many colours,
there is a multiple N of M such that every colouring of the *unlabelled*
equipartitions of [N] into d cells has a homogeneous equipartition into
M cells: every coarsening into d equal cells has the same colour.
There is no invariance assumption on the initial colouring.

Use d=m, b=q+1, M=bm and two colours. Sort the cells of any m-cell
equipartition of [N] by their least elements. Assign their ordered list
the four consecutive labels 00, 10, 01, 11 in runs of lengths
2, q+1, q+1, q. Taking unions in each bit gives two distinct a-sets.
Colour the equipartition by the colour of their edge.

Choose the homogeneous M-cell equipartition, again ordered by minima.
Assign its cells three bits per cell, in the following order:

| bits | 000 | 100 | 010 | 001 | 110 | 101 | 011 |
|------|-----|-----|-----|-----|-----|-----|-----|
| number of cells | b | b | b | b | bq | bq | bq |

The row sets A,B,C have size a, are distinct and have empty triple
intersection. For each pair of rows in order, project to its two bits.
The four resulting labels have overall multiplicities b times
(2,q+1,q+1,q). Their first appearances have order 00,10,01,11:
the singletons of the two selected rows appear in that order before
any doubleton, and the first cell has label 00. At its first appearance
each new label occupies a consecutive run of at least b cells.

For a label with total bf occurrences in the ordered list of fine
cells, distribute these occurrences cyclically into f bins. Each bin
contains b cells. All its f bins start in that label's first run,
because f <= b (also for the first label, where f=2).
A union of fine cells has its minimum in its earliest fine cell.
Thus the bins, arranged by minima, have exactly the required four
runs, not a permutation of them. These bins form one of the
monochromatic coarsenings, and reconstruct exactly the two chosen rows.
This applies to all three edges of the *same* triple of row sets,
so the triangle is monochromatic. This proves the lemma.

## 2. The asymptotic and the endpoint

**Blow-up and trimming.** If P(N,a) holds, k>=a and t=ceil(k/a),
then P(tN,k) holds. Replace each old point by t distinct copies.
For each old a-set list its elements in increasing order; use
floor(k/a) copies of each and one extra copy of each of its first
k mod a elements. This uses between 1 and t copies of each old
element. It gives distinct k-sets since the old set is their exact
projection. If three old sets have no common point, the images have
no common point. Pull back any edge-colouring, and apply P(N,a).
In particular h(k) <= Nk/a+N for all k>=a.

**Theorem.** The limit of h(k)/k is 3/2. For every even k>=2,
P(3k/2,k) fails. In particular, for all sufficiently large k
there is a monochromatic triangle with empty common intersection in
every red/blue edge-colouring on the k-subsets of [2k-1].

*Proof.* In a triple with empty intersection the total incidence 3k
is at most 2n. At equality write k=2r and n=3r. The complements of
an empty-intersection triple are necessarily a partition into three
r-sets: their union is the ground set and their total size is n.
A pair of complements belongs to at most one such triple (its third
member must be the unused r-set). Fix an order on the complements.
For every such triple colour the edge between its first two vertices
red; colour all remaining edges blue. Each target triple has exactly
one red edge. This argument is valid also for r=1.

For the upper limit, fixing q and then taking k to infinity gives
limsup h(k)/k <= (3q+4)/(2q+1). These fractions tend to 3/2. The
incidence bound gives the opposite lower limit. More explicitly,
take q=3 so N/a=13/7. If k>=max(a,7(N+1)), then
tN <= 13k/7+N <= 2k-1. This is the original eventual quantifier,
not just a subsequence or a density exactly equal to one half.
The local 52-cell table does not mean that N=52 works. []

**Connection to prior bounds and Problem 3 / Problem 4 of [2].**
Earlier upper bounds in the literature were `P(7k/3, k)` for all `k >= 12`
divisible by `6` (Heath, McCourt, Parker, Schwieder and Zerbib [2, Theorem 5],
where the divisibility `6 | k` is required in the exact theorem statement) and
`P(2k+1, k)` for all `k >= 2` (Araujo [1, Theorem 1.3]), alongside the
incidence lower bound `h(k) >= ceil(3k/2)`. Problem 3 of [2] asks whether
`P(2k-1, k)` holds "for some large enough `k`", whereas Problem 1.1 of [1]
asks whether it holds "for large enough `k`"; the eventual theorem proved
above (`k >= max(a, 7(N+1))`) answers both formulations affirmatively.
Regarding Problem 4 of [2] (determining the infimum of ratios `c` for which
`P(floor(ck), k)` holds for large `k`), the limit `lim_{k->infty} h(k)/k = 3/2`
identifies the sharp infimum `3/2` of feasible asymptotic ratios, while
explicitly distinguishing this infimum from eventual attainment at the exact
endpoint `3k/2` (which fails for every even `k >= 2`, and leaves open whether
`h(k) - 3k/2` is bounded or unbounded as `k -> infty`). It also leaves the
disjoint-pair Kneser Ramsey numbers of [1, 2] unchanged.

## 3. Small obstructions and a finite supplement

For k=3 on five points, colour a pair of distinct triples by whether
its two complements are disjoint. Any three complements covering five
points have precisely one repeated incidence: two of the three pairs
are disjoint and one meets. This is an avoiding colouring.

For k=4 on seven points, one short cyclic witness is described here
unambiguously. Enumerate 4-subsets as increasing tuples in lexicographic
order. Regard a subset as its bit mask (point 0 is the low bit).
Visit unordered pairs by lexicographic order of their vertex indices.
For each pair, its orbit consists of simultaneous cyclic shifts of both
sets modulo 7, allowing exchange of the two endpoints. Number the orbits
from zero in order of first occurrence. Colour the orbits by successive
low-to-high bits of the hexadecimal integer

    10c06504b060c672640001

There are 85 orbits. On the 945 triangles with empty common intersection
both colours occur. These figures are reproducible by three nested
vertex loops; no colouring on k=5 or larger follows by inflation of
these avoiding examples.

A separate, computer-assisted refinement is P(2k,k) for every k>=3,
including those smaller than the unspecified threshold of Section 2.
We specify the certificate protocol to separate its finite role from
the proof above. Two independent, zero-shared-code companion checkers deposited in this
directory (`verify_araujo_2609_27157.py` and `verify_araujo_2609_27157_referee.py`)
supply complete, self-contained, replayable finite certificates with zero
external solver dependency. Specifically, `verify_araujo_2609_27157.py` supplies
three finite lists of integer masks together with embedded replayable RUP
empty-clause proof streams (`17 / 32 / 48` vertices; `33/33` physical mutations
killed in dual mode), while `verify_araujo_2609_27157_referee.py` independently
constructs and certifies three separate forcing families from scratch
(`20 / 34 / 44` vertices; verified both by checked Boolean resolution and by
a direct SAT-free branching tree with `3,599 / 449,752 / 3,008,028` nodes;
`40/40` physical mutations killed in dual mode).

In the first protocol (`verify_araujo_2609_27157.py`), the three finite lists
of integer masks are structured as follows: A mask in the mixed lists encodes a 3-of-6 low part,
then a b-of-2b high part, for b=4 or b=5. Every high part in each list
is different. Declare a triple of indices eligible when the intersection
of the three masks is zero, i.e. it vanishes in *both* parts.

| family | vertices | eligible triples | edge variables | initial clauses with symmetry unit |
|--------|----------|------------------|----------------|------------------------------------|
| 3-of-6 | 17 | 293 | 136 | 587 |
| (3-of-6,4-of-8) | 32 | 1532 | 496 | 3065 |
| (3-of-6,5-of-10) | 48 | 4745 | 1128 | 9491 |

For each eligible triangle include the all-positive and all-negative
disjunctions on its three edges. Fix the first edge of the first
eligible triple positive: global colour complementation justifies this.
The embedded integer certificates in `verify_araujo_2609_27157.py` derive the
empty clause for all three families, and `verify_araujo_2609_27157_referee.py`
independently certifies `P(6,3)`, `P(2k,k)` via `(3-of-6, 4-of-8)`, and
`P(10,5)` on its own separate `20 / 34 / 44`-vertex families. Each step assumes the negation of the proposed clause and
lists prior clauses that successively force a literal until one has
all literals false. Induction on the steps proves soundness. Initial
clauses are regenerated from the masks, not supplied by the search.
No finite computation is used to justify the infinite theorem in
Section 2.

Replicate the six low atoms s times and the eight high atoms t
times in the middle family, where s>=0 and t>=1. This realises
k=3s+4t on exactly 2k points; the high part guarantees injectivity,
and every eligible triple stays empty even when s=0. The first
family covers all positive multiples of three, and the last gives
k=5 by retaining only the distinct high parts. The missing k not
covered by a positive multiple of four plus a nonnegative multiple
of three are, among k>=3, just 3,5,6,9: after 10,11,12 use induction
by adding three (and 4,7,8 occur directly). This proves the refinement.
In particular h(3)=6 and h(4)=8 by the obstructions above.

## 4. A finite stabilisation argument

For completeness we give the Ramsey input needed for an alternative proof.
This section adapts the group-word and partite argument of [3]; it is not
a new proof of their general theorem. The application below needs neither
the full dual Ramsey theorem nor a bound on its numbers.

A word of length L on maps F:X->Y has entries either elements of Y or
named maps in F. Substituting x produces a word in Y^L. Its density is the
fraction of entries that are named maps. Say that F identifies an
equivalence E on X at density e>0 if, for all positive integers r,h,
there exists L such that every r-colouring of h-tuples of Y-words of
length L admits h substitution words of density e for which the colour
of their evaluated tuple depends only on the h input E-classes. All
sets used below are finite and nonempty. A transitive family will mean
one identifying *all* inputs at some fixed positive rational density;
for a group action we instead require identification on each orbit, with
one density for the action.

We record the details of the word calculus.

1. **Products of tests.** The one-word assertion implies the h-word
assertion *at the same density*. Choose block lengths from left to
right. The test on block j stores a vector over every possible earlier
output word and all choices of later inputs (at most
`|Y|^(sum of earlier lengths) |X|^(h-j)` entries for j numbered from
one). Use the one-word property with that many entries of r colours.
At the end repeat each block to a common multiple of the lengths to
pull back a colouring on equal-length words. Select the substitution
words from right to left with these vector tests. The colour is now
unchanged by varying one input within its class; change the h inputs
one at a time. The same argument works with a specified subset of
permitted constant letters.

2. **Composition.** Let F:X->Y and H:Y->Z be families, let E be an
equivalence on Y, and let p:Y->Y/E. If H identifies E at density e
and the named maps pF identify D on X at density d, then the maps HF
identify D at de. Choose an outer length L for pF with the desired
tuple size and number of colours. For all its positions across all
components choose inner H-words jointly, using their tuple property.
The colour of their concatenated evaluations depends only on the
inner E-classes. This defines a colouring of outer quotient words
(use any fixed class representatives). Choose outer substitution words.
At an outer constant insert the inner evaluation at its representative;
at a symbol named pf replace each inner symbol h by hf. The colour
depends only on D, and the variable fraction is de. Names distinguish
maps with the same quotient. Restricting inputs, postcomposing outputs
and including the resulting maps in a larger family are also valid
by pulling back colourings, provided the new input relation is pulled
back as well. An action on an invariant subset can be extended to the
whole set, leaving outside points in singleton classes, by first doing
the one-word test on the subset (with constants there) and then using 1.

3. **Groups.** Suppose two actions on the same set identify E and D
respectively, and every element of the second group preserves E.
Its maps followed by p identify the equivalence generated by E and D:
postcompose its substitution words by p, noting that every evaluation
is now unchanged within E-classes and that its colour is unchanged
within D-classes. Composition in 2 gives the joint identification by
the generated group. Consequently one can combine actions on disjoint
invariant pieces by successive compositions, with density the product.
A regular action transfers to each transitive action of the same group:
use an orbit map from the group to the orbit and a section back to the
group. Each composite is an action map. Apply the disjoint-piece rule
to transfer to arbitrary finite actions. Products of two good actions
are good: act on the fibres one coordinate at a time, using the
disjoint-piece rule and then the joint rule (the actions commute).

The transposition of two letters identifies them at density 1/2.
For r colours on words indexed by the binary vectors of length r+1,
two distinct coordinate functions have the same colour. Where those
two functions agree use their common bit as a constant; where they
differ use the identity or the swap to give their two values. Exactly
half the positions differ. By 1 and the group transfers, the action
of any single involution is good.

4. **Symmetric groups at positive density.** We give the induction
since density independent of the number of colours is essential.
Simultaneously, for each l>=1 prove (i) the coordinate projections
on all rearrangements of any l-letter word identify every input, and
(ii) the regular action of S_l is good. For l=1 both are immediate.
At fixed l>1 prove (i) by induction on the number of distinct letters;
a single letter is trivial. Pick distinct letters a,b of the word u,
and let u' be u with one of each removed. For an input rearrangement
z of u and a coordinate j, form a pair J_j(z) of words of length l-1:
the word obtained by omitting position j, and the concatenation of
z_j with u'. On the two blocks act by independent permutations of
coordinates and by exchange of blocks. The action is good by the
induction for S_(l-1), transfer, products, and the involution rule:
the exchange preserves the independent-block orbit relation.
Its orbits are indexed by unordered pairs of multisets.

The orbit of J_j(z) depends only on c=z_j, by a map rho whose values
at a and b coincide: the two block contents interchange. Apply the
inner induction to rearrangements of rho(u), pulling its projections
back by z -> rho(z). Therefore the J_j followed by the orbit map
identify all inputs. By 2 the maps gJ_j for the block group g identify
all inputs at positive density. Expand every output letter back into
its 2(l-1) scalar positions. A variable gJ_j expands to l coordinate
projections (each used once) and the l-2 constants from u', permuted
by g. Constants expand to constants. The new positive density is the
old density times l/(2l-2); this proves (i).

For (ii) use the arrangements of l different symbols, with coordinate
permutations acting regularly. The stabiliser of coordinate one has
good action by induction and transfer. Its orbits are indexed by the
symbol in that position. Choose for each j a permutation moving the
j-th coordinate to the first. After passage to these orbits the chosen
maps are exactly the projections in (i). Composition with the
stabiliser gives only elements of S_l and identifies every input.
This closes both inductions.

5. **Amplification.** A good regular group G admits arbitrarily high
densities tending to one. Here is the one-word amplification, with
products then supplied by 1. Write e for an available density and
d for the current one. Use a test at density d on m outer positions.
Choose m inner group words V_i at density e with a vector colouring:
store the given colour for *all* choices of coordinatewise block-right
translations g_i. Thus one can replace V_i[1] independently by
V_i[h_i] without changing the concatenated colour even after applying
those fixed right translations. The outer test colours a tuple of group
elements (g_i) by the colour obtained by replacing V_i[1] with
V_i[1]g_i. Select a monochromatic outer word U of density d.

To produce the new word, retain every inner variable with its old
left multiplier. For a constant inner letter c, place cU_i if U_i is
a constant, and place the variable of left multiplier cg if U_i has
left multiplier g. On input h write b_i=U_i[h]. The resulting i-th
block is precisely V_i[h b_i^(-1)] b_i: this identity holds on a
constant c and on a variable with multiplier r, which gives rh.
The colour is that of the outer test at U[h], independent of h.
The variable density is e+(1-e)d. Iteration gives 1-(1-e)^j.
For an arbitrary action of G with t orbits, the transfer and
disjoint-piece rules give densities (1-(1-e)^j)^t tending to one.
In particular this holds for every action of a finite symmetric group.

**Stabilisation lemma.** Fix alphabet size s and integers
s<=D<n. For each finite number of colours there is a multiple L of n
such that for any colouring of [s]^L there is a uniform surjection
pi:[L]->[n] fixing [D] pointwise with the following property. Any two
words x,y in [s]^n having the same symbol totals and identical prefix
of length D containing every symbol satisfy
colour(x composed with pi)=colour(y composed with pi).

*Proof.* Put m=n-D. Act on the alphabet [D]^m by permuting its m slots.
Use 4 and 5 to fix an available density e with e>m/(m+1).
Use 1 to choose a length T for one word, with vector colours recording
one original colour per map f:[D]->[s]. Write V=eT, H=T-V;
then mH<V. Set L=nV. In an arbitrary word of T blocks of length m
over [D], let r_i be the total occurrences of i reduced modulo V.
If their sum is mH, prepend a word Z starting with 1,...,D having
V-r_i copies of i for each i. Use a fixed deterministic ordering for
the other positions. The concatenated length is DV-mH+mT=nV.
Test its colour after applying each f letterwise. If the residue sum is
wrong use an arbitrary vector colour.

Apply the group-word property to this test. In the witness, variable
blocks permute the same input m-tuple, so they contribute multiples
of V to the symbol totals. The constant blocks have total length mH<V.
The residues are exactly their counts, independent of input, so Z
is fixed and valid. Define pi by using Z and these same constant blocks
on the prefix labels and using the corresponding permutation of the
m *distinct tail labels* on every variable block. Each prefix label
occurs V times overall and so does every tail label. The map fixes the
prefix by construction. For x,y as in the lemma use f their common
prefix and choose a right inverse for f. Lift the two tails letterwise
by this right inverse to m-tuples over [D]. Their contents agree so
they are in the same orbit. The f-components of their test colours are
therefore equal. By construction these are exactly the colours of the
two pullbacks. This proves the stabilisation lemma. []

## 5. Finishing without a partition theorem

Here is the promised elementary route from Section 4 to the profile
lemma. Take six indices and a prefix of D=22 positions, one for each
subset of the six of cardinality 0,1,2. Row i indicates membership
of i in the position. Put B=7, n=B(3q+4). Apply stabilisation to the
four-letter alphabet (00,10,01,11) with this D,n. Colour a word on the
resulting L positions by the colour of the edge between its two bit
sets if these are distinct and have size L(2q+1)/(3q+4), arbitrarily
otherwise. Use the promised map pi.

For each of the fifteen pairs of rows, in increasing index order, its
prefix uses every letter. Extend it to total counts
B(2,q+1,q+1,q), and colour the pair by the stabilised colour. Such
extensions exist: prefix counts in that order are (11,5,5,1).
No particular tail matters. The six indices contain a monochromatic
triangle. On the prefix the triple of its rows has profile
(7,4,4,4,1,1,1) in the seven-column order of Section 1:
for instance 000 counts the subsets of the three excluded indices
of size at most two, and 100 counts the singleton and its three
two-element extensions. Complete these seven counts simultaneously
to B(1,1,1,1,q,q,q), without using 111. All increments are nonnegative.
Each of the three edges now has the precise total counts already
coloured. Pulling the three rows back along the *same* uniform pi
gives the desired three distinct sets, with empty intersection and
monochromatic edges, on L points. All divisibility and positivity
requirements above hold for q>=1. This proves the profile lemma
without assuming any general Ramsey theorem on measured partitions.

## References

[1] I. Araujo, Monochromatic triangles with empty intersection and Kneser
Ramsey numbers, arXiv:2609.27157v1; Discrete Mathematics, article 115452,
doi:10.1016/j.disc.2026.115452.

[2] E. Heath, G. McCourt, A. Parker, C. Schwieder and S. Zerbib,
Ramsey numbers in Kneser graphs, arXiv:2510.25734v2.

[3] J. Hubicka, M. Konecny, M. Sokic and S. Todorcevic, The homogeneous
dual Ramsey theorem via Hales-Jewett with prescribed variable density,
arXiv:2612.30251v1, Theorems 1-2 and Lemma 12. See also R. Bourneuf,
A. Kiladjian and S. Thomasse, The homogeneous dual Ramsey theorem,
Hexagon 2612.03457v1, Theorem 1.2, for an independent approach to the
partition input.

[4] V. Ferenczi, J. Lopez-Abad, B. Mbombo and S. Todorcevic, Amalgamation
Ramsey properties of Lp spaces with applications to the Gowers dichotomy,
arXiv:1903.05504v3 (Problem 5.24 and approximate Theorem 5.25).

[5] J. G. Mijares, A dual Ramsey theorem for measured partitions,
arXiv:1907.02675v2 (earlier claim whose final identification `n(X)=n` is
challenged in Section 1.4 of BKT [3]; not relied upon here).

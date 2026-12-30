# Nonunimodal rational Betti numbers of a real chordal nestohedral manifold

**Abstract.** We give a connected chordal building set on thirteen elements (corresponding to a 12-dimensional real toric manifold) for which the rational Betti numbers in degrees four, five and six are 444, 433 and 488. This disproves Conjecture 7.6 (§7.2) of Choi and Yoon (`arXiv:2407.11313v2`) for venustus building sets, already in the chordal subclass. The example inflates an element of a Boolean building set by a seven-element building set. A decomposition of its even-component poset reduces the calculation to nine small Möbius values and binomial coefficients. A one-element extension then gives chordal counterexamples in every larger ground-set size. The examples are not graphical, and we make no claim of minimality.

## Statement and notation

A building set on a finite set contains every singleton, consists of nonempty sets, and contains the union of every two intersecting members. Its components are its maximal members. A building set is connected if it contains its ground set. It is chordal in a given linear ordering if every nonempty terminal segment of each member is a member. For a connected building set $D$, let $K_D$ be the simplicial complex of nested collections of proper members. In a nested collection each pair is disjoint or comparable by inclusion, and no two or more pairwise disjoint members have union in $D$. The real locus of the toric manifold for the normal fan of the Minkowski sum of the coordinate simplices indexed by $D$ is denoted by $X_D$.

For any subset $M$ of the ground set, write $K_D(M)$ for the full subcomplex of $K_D$ on those proper members meeting $M$ in an odd number of elements. By [1, Eq. (2.2)], the rational Betti number $\beta_k(X_D)$ in degree $k \ge 0$ is the sum over all even subsets $I$ of the ground set of the reduced rational Betti number $\dim_{\mathbb{Q}} \widetilde{H}_{k-1}(K_D(I); \mathbb{Q})$, with the empty simplex contributing $1$ in reduced degree $-1$ (so $I = \varnothing$ contributes $1$ to $\beta_0$). A connected building set $D$ is *venustus* [1, Definition 7.1] when $\widetilde{H}_r(K_D(I); \mathbb{Q}) = 0$ for all $r \ne |I|/2 - 1$ and every even subset $I$. Choi and Yoon proved that chordal building sets are venustus and conjectured unimodality of the rational Betti numbers for all venustus building sets [1, `arXiv:2407.11313v2`, Conjecture 7.6 (§7.2)].

**Theorem.** There exists a connected chordal building set on thirteen elements with rational Poincaré polynomial
$$
1+18t+123t^2+333t^3+444t^4+433t^5+488t^6.
$$
For each ground-set size greater than thirteen there exists a connected chordal building set whose polynomial equals this polynomial plus $272t^7$.

## A signed form of the chordal formula

For $W$ a subset of the ground set let $D|W$ be the members contained in $W$. Call $W$ admissible if every component of $D|W$ is even, including the empty set by convention. Give the admissible subsets the inclusion order. Define $s_D(W)=0$ off that poset, $s_D(\varnothing)=1$, and at every nonempty admissible $W$ put
$$
s_D(W)=-\sum_{Y\subsetneq W}s_D(Y).
$$
Thus the nonzero candidates are the values of the Möbius function from the bottom. For a connected chordal building set $D$, the contribution of an even subset $W$ to the rational Poincaré polynomial of $X_D$ is $|s_D(W)|t^{|W|/2}$, with $s_D(W)$ having sign $(-1)^{|W|/2}$ whenever it is nonzero.

To verify this signed formulation without applying sphere duality to a disconnected building set, combine [1, Eq. (2.2), Theorem 3.5, Proposition 4.2, Theorem 4.4, Lemmas 5.1–5.3, and Theorem 5.4] componentwise. For any nonempty even $W$, restricting $D$ to $W$ produces the same lower interval of admissible subsets inside $W$. By [1, Lemmas 5.2–5.3], if $D|W$ has an odd component then $K_D(W)$ is acyclic and contributes $0$. When $W$ is admissible, write $W = W_1 \sqcup \dots \sqcup W_m$ for the even components of $D|W$, with $|W_r| = 2h_r$. For each connected chordal component $D_r = D|W_r$:
* the open proper-part interval of the admissible poset below $W_r$ has the homotopy type of a bouquet of $(h_r - 2)$-spheres [1, Theorem 3.5], whose sphere count equals the alternating-permutation number $a(D_r)$ [1, Theorem 4.4] and whose reduced Euler characteristic is the Möbius value $\mu_{D_r}(\varnothing, W_r) = (-1)^{h_r - 2} a(D_r) = (-1)^{h_r} a(D_r)$ (with $\mu = -1$ for $h_r = 1$, where the open interval is empty);
* by [1, Lemma 5.1], the complementary odd-block subcomplex of $D_r$ has reduced rational homology concentrated in degree $h_r - 1$ of rank $a(D_r) = |s_{D_r}(W_r)|$.

Across distinct even components $W_1, \dots, W_m$, proper blocks from different components are disjoint and no union crossing between components lies in $D|W$, while the even top blocks $W_r$ themselves are not selected by odd parity. Hence the odd-block complex of $D|W$ is the simplicial join of those of $D_1, \dots, D_m$, and the admissible poset below $W$ is the direct product of those of $D_1, \dots, D_m$. Both the shifted rational homology ranks (by the Künneth formula for joins) and the Möbius values multiply across components, giving concentration in reduced degree $\sum h_r - 1 = |W|/2 - 1$ with multiplicity $\prod_r a(D_r) = |s_D(W)|$ and sign $(-1)^{|W|/2}$.

On a complete building set (all nonempty subsets), denote the signed value for a set of size $d$ by $c_d$. It vanishes for odd $d$, and for positive even $d$ satisfies
$$c_d=-\sum_{j<d}\binom{d}{j}c_j.$$
Hence $c_0=1,c_2=-1,c_4=5,c_6=-61$.

## The inner building set

Use an ordered set $V$ of size seven. Encode a subset by the integer whose bit $i-1$ records whether it contains the $i$th element. Let $D$ consist of the seven singletons and the following ten additional masks:
$$
12,13,48,96,112,120,124,125,126,127.
$$
Equivalently take the closure of the singletons and $13,48,127$ under intersecting unions and terminal segments. For an explicit check, the chain of suffixes of $127$ gives $126,124,120,112,96,64$ and the suffix of $13$ gives $12$. For the rows in the displayed order, the sets of unions with later *intersecting incomparable* members are respectively
$$
\{124\},\quad\{125,127\},\quad\{112\},\quad
\varnothing,\quad\varnothing,\quad\varnothing,\quad\varnothing,\quad
\{127\},\quad\varnothing,\quad\varnothing .
$$
Every member's suffixes occur in the list or are singletons. The top is present, so $D$ is connected and chordal.

The admissible subsets and their signed values are
|size|masks|signed values|
|---:|---|---|
|0|0|1|
|2|12, 48, 96|$-1,-1,-1$|
|4|60, 108, 120|$1,1,1$|
|6|125, 126|$-1,-1$|

For completeness, an admissible nonempty subset is a union of disjoint even members, with all maximal members of the restriction still even. The even members are $12,48,96,120,125,126$. Disjoint pairs of two-element members add just $60,108$. No other unions from this list are new admissible sets: $120$ meets all three pairs; any six-element member leaves only one point outside. Each four-element mask in the table contains precisely two admissible pairs; each six-element mask contains all three pairs and all three four-element masks. The Möbius recurrence gives the entries shown. Thus
$$A(t)=1+3t+3t^2+2t^3,\qquad b=\sum_{J\subseteq V}s_D(J)=-1.$$

## Boolean inflation

Let $U$ be a set of six new elements. Take the building set $L$ on $V\sqcup U$ consisting of:
* all members of $D$;
* all nonempty subsets of $U$;
* $V\cup S$ for every nonempty $S\subseteq U$.

It has $17+63+63=143$ members. Two intersecting sets within one part have their union in the list; a member containing $V$ absorbs any inner member, and adjoining outer elements just enlarges its subset of $U$. The top is in $L$. Order $U$ before $V$, keeping the order on $V$. Deleting initial elements from a mixed block first leaves other mixed blocks or $V$, and then suffixes of $V$. This verifies chordality, hence the venustus condition in every degree. There is no edge (two-element member) between $U$ and $V$, although their union is a member. Thus $L$ cannot be the connected-subset building set of a graph.

Write a character subset as $J\cup S$ with $J\subseteq V$, $S\subseteq U$. If $J\ne V$, the restriction is disjoint across the two parts. Its signed value is $s_D(J)c_{|S|}$. Since $s_D(V)=0$, these terms, after absolute values, total
$$A(t)(1+15t+75t^2+61t^3) = 1 + 18t + 123t^2 + 333t^3 + 438t^4 + 333t^5 + 122t^6.$$

It remains to calculate the exceptional terms $V\cup S$. Only odd $j=|S|$ can contribute. For such $j$, write $d_j=s_L(V\cup S)$, independent of the choice of $S$. The set is itself an even member and so is admissible. In its proper-lower-set sum, those subsets missing some of $V$ contribute
$b\sum_i\binom ji c_i$; the others contribute $\sum_{i<j,\ i\ {\rm odd}}\binom ji d_i$. Therefore $d_j=b c_{j+1}$. To see this by induction, apply the complete-set recurrence to $j+1$ points and split the proper subsets according to whether they contain a distinguished point. The lower subsets avoiding it give the first sum, and those containing it involve precisely the previous $c_{i+1}$ for odd $i<j$. Thus $d_1=1,d_3=-5,d_5=61$. Their total after taking absolute values is
$$6t^4+100t^5+366t^6.$$
Adding to the product proves the stated polynomial. The adjacent differences $433-444=-11$ and $488-433=55$ exclude unimodality. This is not a general failure of unimodality for graphical building sets: that separate question remains untouched.

## Stabilization

Given any connected chordal building set $H$ on $W$, add a new first element $x$, retaining all previous members and adding only $\{x\}$ and $W\cup\{x\}$. This is again connected and chordal. All previous subsets retain their values. A proper subset containing $x$ has the odd component $\{x\}$ and value zero. When the enlarged ground set is even, its signed value is the negative of the sum of all the old values; when odd, it contributes nothing. For the first extension of $L$ the old signed sum is $1-18+123-333+444-433+488=272$. The only new contribution is $272t^7$, after which the sum of the signed values is zero. The same argument now shows that no further extension changes the polynomial (note that at size $16$ and all larger even sizes, the full ground set is admissible yet has Möbius value $0$). This proves the infinite-family assertion.

## Independent chain check

Here is an alternative way to verify the finite example directly from [1, Eq. (2.2)] without assuming the chordal concentration theorem in order to infer ranks. Define the **shifted degree** of a simplex face of cardinality $k$ (equivalently, of reduced homology $\widetilde{H}_{k-1}$) to be $k = (k-1) + 1$, so the empty face sits in shifted degree $0$ and contributes $1$ to $\widetilde{H}_{-1}$.

Inflate the marked point of the complete building set on $T = U\cup\{*\}$ into $V$. Then $K_L$ is the simplicial join of $K_D$ with the complex $\Delta_T$ of strict inclusion chains of nonempty proper subsets of $T$. Indeed a lifted outer member contains all of $V$ or misses $V$. In a nested inner collection no disjoint subcollection of its proper blocks covers $V$ (their union would be the forbidden top member $V$). Thus partial inner blocks cannot create a new forbidden union across the two factors. If a union with outer blocks avoids the marked point, it is entirely outer or cannot contain all of $V$; if it already contains the marked point, no inner block is disjoint from that member. This proves both directions of the join assertion, also accounting for the inner top $V$ as the lifted outer singleton $\{*\}$.

For any subset $J\cup S$ ($J\subseteq V$, $S\subseteq U$), parity selection intersects the join in the join of the two full subcomplexes $K_D(J)$ and $\Delta_T(S_{\mathrm{out}})$, where $S_{\mathrm{out}} = S$ if $|J|$ is even and $S_{\mathrm{out}} = S \cup \{*\}$ if $|J|$ is odd. Note that odd inner masks $J$ are used here solely as auxiliary subcomplexes in the join formula, not as toric characters of the 7-element system $D$. Over $\mathbb{Q}$, the shifted reduced homology of a join is the tensor product of the shifted reduced homologies of its factors.

Using augmented simplicial chains indexed by face cardinality $k$ (so $C[0] = 1$, $R[k] = \operatorname{rank}(\partial_k : C[k] \to C[k-1])$ with $R[0] = 0$, and $H[k] = C[k] - R[k] - R[k+1] = \dim_{\mathbb{Q}} \widetilde{H}_{k-1}$):
* The full inner complex $K_D$ has face counts $C = (1, 16, 100, 313, 519, 435, 145)$ in shifted degrees $0$ through $6$. Direct exact boundary elimination over $\mathbb{Q}$ on all $128$ inner subcomplexes $K_D(J)$ shows that exactly ten masks have nonzero shifted homology: the nine even masks in the table above (each of rank $1$ in shifted degree $|J|/2$) and the full odd mask $J = V$ (mask $127$), which has chain counts $C = (1, 10, 37, 63, 51, 20, 3)$, boundary ranks $R = (0, 1, 9, 28, 34, 17, 3)$, and unique nonzero homology $H[3] = 1$. The remaining $118$ inner masks are acyclic.
* By $S_7$-symmetry of $T$, the outer complexes $\Delta_T(S_{\mathrm{out}})$ depend only on $|S_{\mathrm{out}}|$. For even sizes (all cases appearing when $|J| + |S|$ is even), exact rational boundary elimination yields:

| $|S_{\mathrm{out}}|$ | Chain counts $C$ (shifted degrees $0, 1, \dots$) | Boundary ranks $R$ | Unique nonzero homology |
|---:|---|---|---|
| $0$ | $1$ | $0$ | $H[0] = 1$ |
| $2$ | $1, 64, 422, 1140, 1500, 960, 240$ | $0, 1, 62, 360, 780, 720, 240$ | $H[1] = 1$ |
| $4$ | $1, 64, 476, 1032, 912, 288$ | $0, 1, 63, 408, 624, 288$ | $H[2] = 5$ |
| $6$ | $1, 64, 482, 1020, 540$ | $0, 1, 63, 419, 540$ | $H[3] = 61$ |

Combining all $4{,}096$ even joint masks $J \cup S$ confirms directly that every mask has shifted homology concentrated in degree $(|J|+|S|)/2$ (establishing the venustus property independently), with $(1, 18, 63, 93, 84, 53, 8)$ nonzero characters in shifted degrees $0$ through $6$ summing to exact rational Betti numbers $(1, 18, 123, 333, 444, 433, 488)$. The accompanying offline verification scripts reproduce both the Möbius and direct rational chain calculations.

## References

[1] S. Choi and Y. Yoon, *Real toric manifolds associated with chordal nestohedra*, Journal of Combinatorial Theory, Series A **217** (2026), 106102. [DOI](https://doi.org/10.1016/j.jcta.2025.106102); [author manuscript](https://arxiv.org/abs/2407.11313v2). All theorem, lemma, equation, and conjecture numbers cited in this note refer to `arXiv:2407.11313v2`.

[2] S. Choi and Y. Yoon, *A decomposition of graph a-numbers*, [arXiv:2508.06855v2](https://arxiv.org/abs/2508.06855v2). Their Corollaries 6.2 and 6.6 (graphs with a Hamiltonian circuit or a universal vertex) concern the graphical subclass.

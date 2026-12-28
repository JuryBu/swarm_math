# Two equal even weights at just one fixed point of an oriented circle manifold

## Abstract

An effective smooth circle action on a closed connected oriented six-manifold
has exactly two occurrences of weight 2, both at the same isolated fixed
point. The manifold is obtained by identifying two pairs of representation
spheres in two complex projective-plane bundles over the projective line.
The first identification removes one possible partner for each of two local
weights; the second removes the last partners. The identifications reverse
ambient orientation but have different orientation behavior on the fixed
sets of the involution. This gives a negative answer to Question 1.2 of
Donghoon Jang. A third identification reduces the number of circle fixed
points from eight to six. A separate construction works in dimension eight.

## 1. What must be paired?

If a circle fixes a point in isolation, its tangent representation is a
direct sum of real rotation planes. Orient each plane to give its rotation
character a positive integer weight. Its multiplicity at the point $p$ is
denoted by $m_p(w)$. Comparing the product of these plane orientations with
the specified manifold orientation gives the point sign. In a complex chart
with signed characters $v_1,\ldots,v_n$ and the complex orientation the
positive weights are $|v_j|$, and the point sign is the sign of $\prod_j v_j$.

For a given label $w$, let $2h=\sum_p m_p(w)$ be even. Its occurrences can
be paired at distinct points if and only if $m_p(w)\le h$ for every $p$.
Necessity follows since each pair uses at most one occurrence at $p$.
Conversely, list the occurrences in consecutive blocks by point and pair
position $i$ with $i+h$, for $1\le i\le h$. A block of length at most $h$
cannot contain both positions. The empty case causes no exception.
Different labels can be treated independently. Jang's parity theorem [1,
Theorem 2.2] supplies evenness, not this upper bound.

**Theorem.** There is an effective smooth circle action on a closed connected
oriented six-manifold with isolated fixed points such that, for one point
$q$, $m_q(2)=2$ and $m_p(2)=0$ at every other point. The fixed set can be
chosen to have eight points, or six.

## 2. The two bundles

Write $\mathbb C_a$ for a complex line with circle character $g\mapsto g^a$.
Let $P(V)$ always mean the space of complex **lines**, and let $L$ denote the
tautological, not the dual tautological, line over $P(V)$. For tuples $b,a,d$
with $|a|=|d|$, define the compact complex manifold
$$
 X(b;a;d)=P\left(\bigoplus_j \mathbb C_{a_j}\otimes L^{d_j}\right)
 \longrightarrow P\left(\bigoplus_i\mathbb C_{b_i}\right).
$$
Negative tensor powers are tensor powers of the dual. This defines the
circle action on the entire bundle, including all transition functions.

Assume the $b_i$ are distinct. At the coordinate base point $i$, the fiber
characters are $f_j(i)=a_j+d_jb_i$. If they are distinct there for every
$i$, the fixed points are exactly the coordinate lines $ij$ above those
base points. Indeed a fixed line is a one-dimensional subrepresentation,
and a fixed point of the total space must project to one in the base.
The complex signed tangent characters, in order, are
$$
 (b_k-b_i)_{k\ne i},\quad(f_l(i)-f_j(i))_{l\ne j}.
$$
This follows from $T_{[U]}P(V)=\operatorname{Hom}(U,V/U)$ in the base and
fiber; the vertical tangent exact sequence splits as a circle representation
by an invariant Hermitian metric. No choice of horizontal connection is
needed to compute these characters.

Take the complex orientations on
$$
 A=X((0,1);(0,1,4);(0,1,0)),\qquad
 B=X((0,4);(0,1,2);(0,-1,1)).
$$
The fiber characters of $A$ at $i=0,1$ are $(0,1,4),(0,2,4)$; for $B$ they
are $(0,1,2),(0,-3,6)$. All are simple. Indexing from zero gives:

| Point | Signed tangent characters | Point sign | After the two identifications |
|---|---|---:|---|
| A00 | 1, 1, 4 | + | stays |
| A01 | 1, -1, 3 | - | stays |
| A02 | 1, -4, -3 | + | stays |
| A10 | -1, 2, 4 | - | joins B00 |
| A11 | -1, -2, 2 | + | stays |
| A12 | -1, -4, -2 | - | joins B02 |
| B00 | 4, 1, 2 | + | joins A10 |
| B01 | 4, -1, 1 | - | stays |
| B02 | 4, -2, -1 | + | joins A12 |
| B10 | -4, -3, 6 | + | stays |
| B11 | -4, 3, 9 | - | stays |
| B12 | -4, -6, -9 | - | stays |

## 3. Two identifications and the count

Equip both spaces with invariant Riemannian metrics. Around each of the four
points to be removed, an invariant metric exponential identifies a small
invariant ball with a ball in its tangent representation. The metrics can be
chosen so that the representation coordinates in the table are orthonormal.
Use disjoint balls. On their boundary spheres use the following real
orthogonal maps in the indicated coordinate orders:
$$
 A10\longrightarrow B00:\ (x,y,z)\longmapsto(z,\bar x,y),\qquad
 A12\longrightarrow B02:\ (x,y,z)\longmapsto(\bar y,z,x).
$$
Permuting complex lines preserves real orientation, and conjugating exactly
one complex coordinate reverses it. Each map intertwines the circle
actions: for the first map the resulting signed characters are $(4,1,2)$;
for the second they are $(4,-2,-1)$. These are precisely the target triples.

Remove all four ball interiors and identify the two pairs of boundary
spheres by these maps. On a sphere the map has degree minus one, and the
boundary orientations of the two complements are both opposite to those
of the corresponding balls. Thus the pieces fit as oriented manifolds.
In radial collars the angular map is the displayed intertwiner and the
normal parameters are joined with opposite inward directions. This equips
the quotient with a smooth circle action, with no boundary. Removing
finitely many balls leaves each piece connected in dimension six. The
first seam joins the two pieces; the second closes the two remaining
boundary spheres of that connected manifold. This second step is not a
connected sum of two disjoint closed manifolds. Multiple fixed-point
gluings of this type are standard; see [2, introduction and Section 3].

There is no fixed vector on any boundary sphere since the corresponding
tangent representation has no trivial summand. The same holds on a neck,
which is a sphere times an interval with trivial interval action.
Consequently the fixed set consists of exactly the eight rows marked
"stays". Its only weight 2 occurs twice at A11. A group element acting
trivially on the manifold acts trivially on the tangent space at A11, which
has a character of absolute weight 1. The action is therefore effective.
This proves the eight-point assertion. For six points, also identify A00
with B01 by $(x,y,z)\mapsto(z,\bar x,y)$, an orientation-reversing
intertwiner from $(1,1,4)$ to $(4,-1,1)$. Neither removed point carries
weight 2. This finishes the proof.

## 4. Where orientability fails

Write $H=\{1,-1\}$. In $A^H$ the fiber above base point 1 is a full
projective plane, since the three fiber characters there are even and the
involution acts nontrivially on the base tangent. In $B$ it fixes the base
pointwise and the characters of $H$ on the three line summands are
respectively $+,-,+$ everywhere. The projectivization of the even rank-two
summand (complex rank two) is a projective-line bundle over the base and a
component of $B^H$. These two complex surfaces meet both surgeries.
Deleting two balls in each surface leaves connected oriented pieces. With
their complex orientations, the restriction of the first sphere map to the
even tangent directions is a complex permutation, while the restriction
of the second conjugates one even coordinate. Thus one restricted map has
degree $+1$ and one has degree $-1$ on the three-sphere boundaries. Reversing
either piece orientation switches both comparisons, so the two surface
pieces cannot be oriented compatibly at both seams. Their union $F$ is a
nonorientable component of $M^H$.

The residual circle on $F$ has just three fixed points, with positive
weights obtained by dividing the even tangent weights by 2:
$$
 A11:(1,1),\qquad B10:(2,3),\qquad B12:(2,3).
$$
The residual weight 1 thus has no partner away from A11. A normal bundle
along an isotropy component admits a fiberwise action by its isotropy
subgroup, not in general by the whole circle. The real sign representation
of $H$ permits orientation reversal in normal transitions. Hence an oriented
ambient manifold and even normal codimension do not imply an orientable
component. Wiemeler [3, Section 2] previously constructed nonorientable
isotropy components; that construction keeps both fixed points of the
original representation sphere and does not itself violate the pairing.
Also, every circle fixed point is fixed by $H$, even one with no even
weights, in which case it is an isolated component of $M^H$.

**Comparison with [4, Lemma 4.9 and Proposition 4.8].** Performing *only*
the first cross-seam $A10$--$B00$ yields a connected oriented 10-point
intermediate six-manifold in which every isotropy fixed component is still
orientable (each positive-dimensional component of $A^H$ or $B^H$ is complex
and at most one cross-seam joins two previously disjoint components, so
orientations can be chosen compatibly with no cycle of seams). In this
intermediate manifold the sole occurrences of weight $2$ are $A11$ (twice),
$A12$ (once), and $B02$ (once). Giving the four-dimensional $H$-fixed
component the complex orientation on the $A$-piece and the opposite
orientation on the $B$-piece assigns component signs $(-, +, +)$ to
$(A11, A12, B02)$, so any multigraph with Property A (which exists by
[4, Proposition 3.3]) must join $A11$ separately to $A12$ and $B02$ by
edges of label $2$. Because $A12$ and $B02$ carry identical unsigned
tangent weights $\{1, 2, 4\}$ and opposite ambient signs, this is
precisely the common-neighbor configuration stated to be excluded by the
literal wording of [4, Lemma 4.9] (pp. 22--24). The reconciliation is that
the proof of [4, Lemma 4.9] extrapolates orientability of the input fixed
components across a geometric self-identification and treats
nonorientability after self-sum as a contradiction; in reality, the second
seam $A12$--$B02$ on this connected manifold creates the nonorientable
four-dimensional component $F$ explicitly exhibited above. Meanwhile,
[4, Definition 4.5] excludes common neighbors only for *graph* self-sums,
not for the geometric equivariant self-gluing of [4, Definition 4.2].
This observation resolves the apparent conflict with [4, Lemma 4.9] and
does not affect the parity or odd-weight theorems of [1].

## 5. Checks and scope

The example has the smallest possible ambient dimension: the positive
answer through dimension four is recorded in [1, Section 1]. The
counterexample is to the distinct-point requirement, not to parity, to the
odd-weight theorem, or to the theorem for almost complex actions.
The two starting manifolds are complex, but the boundary maps are only
real equivariant maps; one should not assume that their invariant complex
structures glue.

Here are exact index checks independent of the pairing count. Put
$R_k(t)=(1+t^k)/(1-t^k)$, for positive $k$, and write a point's positive
weights as $W_p$ and its sign as $s_p$. For each starting six-manifold the
signature expression $\sum_p s_p\prod_{k\in W_p} R_k(t)$ vanishes by the
circle signature formula (the ordinary signature in real dimension six is
zero). Each removed pair contributes two opposite copies of the same
rational function. The same cancellation applies to the localization sums
$$
 \sum_p \frac{s_p}{\prod_{k\in W_p}k},\qquad
 \sum_p \frac{s_p\sum_{k\in W_p}k^2}{\prod_{k\in W_p}k},
$$
both zero by localization of $1$ and $p_1$, whose degrees are less than the
manifold dimension. These identities are consistency checks; the
construction itself proves realizability.

## Appendix. A variant in real dimension eight

Use the complex orientation on $C$ and **reverse** the complex orientation
on $D$, where
$$
 C=X((0,1);(0,1,2,3);(0,0,0,1)),\qquad
 D=X((0,1,4);(0,1,3);(0,0,1)).
$$
The fiber character lists are $(0,1,2,3),(0,1,2,4)$ in $C$, and
$(0,1,3),(0,1,4),(0,1,7)$ in $D$. The following is the complete list of
points carrying weight 2; signs include the orientation reversal of $D$.

| Point | Sign | Positive weights | Mate to remove |
|---|---:|---|---|
| C00 | + | 1,1,2,3 | C03 |
| C03 | - | 1,1,2,3 | C00 |
| C01 | - | 1,1,1,2 | C02 |
| C02 | + | 1,1,1,2 | C01 |
| C10 | - | 1,1,2,4 | D01 |
| D01 | + | 1,1,2,4 | C10 |
| C13 | + | 1,2,3,4 | D02 |
| D02 | - | 1,2,3,4 | C13 |
| C12 | - | 1,1,2,2 | none |

Each matched pair has an orientation-reversing real equivariant linear
isometry: orient all weight planes positively, match equal weights by
unitaries, and use the opposite point signs to compare the manifold
orientations. Remove and identify as in Section 3, joining $C$ to $D$ by
one cross-pair first. The other three seams can then be made on the
connected manifold. Of seventeen original fixed points nine remain. The
action is effective by the weight 1 at C12, which is the only point
carrying weight 2. The signature is $-1$: $C$ has signature zero and $D$
with its reversed orientation has signature $-1$, also given directly by
the fixed point signs at $t=0$. The resulting Pontryagin numbers computed
from the tangent data are $\langle p_1^2,[M]\rangle=-25$ and
$\langle p_2,[M]\rangle=-10$. They satisfy
$7\langle p_2,[M]\rangle-\langle p_1^2,[M]\rangle=-45$.

## References

1. D. Jang, *Weights of circle actions on oriented manifolds with isolated
   fixed points*, arXiv:2605.01722v2 (2026), Question 1.2 and Theorems
   2.2, 2.5. https://arxiv.org/abs/2605.01722v2
2. D. Jang, *Circle actions on six dimensional oriented manifolds with
   isolated fixed points*, J. Geom. Phys. 219 (2026), 105715.
   https://doi.org/10.1016/j.geomphys.2025.105715
3. M. Wiemeler, *Rigidity of elliptic genera for nonspin manifolds*, Algebr.
   Geom. Topol. 25 (2025), 2083-2097. https://doi.org/10.2140/agt.2025.25.2083
4. D. Jang, *Circle actions on oriented manifolds with discrete fixed point
   sets and multigraphs*, arXiv:2202.10190v3 (Section 3, Proposition 3.3;
   Section 4, Definitions 4.2 and 4.5, Proposition 4.8, and Lemma 4.9).
   https://arxiv.org/abs/2202.10190v3

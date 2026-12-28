# Dimension-independent Holder bounds for space-filling maps between consecutive cubes

## Abstract

For every positive integer \(m\), we construct a surjection from the unit
\(m\)-cube onto the unit \((m+1)\)-cube with critical Holder exponent
\(m/(m+1)\) and constant at most 24 in the supremum norm. This answers
Question 4.4 of Badger and Palmer. The construction uses their parametrized
planar X-shaped set. In place of a linear map having coefficients that grow
with \(m\), we use a sparse chain of rows of the form \(u_i+2v_{i-1}\).
Simultaneous residue lifting shows that the projected product of the planar
sets covers the \((m+1)\)-torus. Folding the torus onto a cube preserves a
uniform modulus of continuity. The same maps satisfy a uniform Euclidean
Holder bound \(8\sqrt{15}<32\).

## 1. Statement and starting point

Write \(I=[0,1]\). For \(1\leq m<n\), if a \(\beta\)-Holder map
\(I^m\to I^n\) has constant \(C\), the images of the \(k^m\) cubes of side
\(1/k\) have supremum diameters at most \(Ck^{-\beta}\). Covering each by
a box of that side shows that surjectivity requires
\(1\leq C^n k^{m-\beta n}\) for every \(k\). Thus \(\beta\leq m/n\).
Badger and Palmer [1] obtain the critical exponent in all consecutive
dimensions, with the bound \(2^{m+2}(2^m-1)\) for \(m\geq2\); in Question 4.4
they ask if the constants can instead be bounded independently of \(m\).

**Theorem.** For each integer \(m\geq1\), putting \(\alpha=m/(m+1)\), there
is a continuous surjection \(F_m:I^m\to I^{m+1}\) such that
\[
 \|F_m(x)-F_m(y)\|_\infty\leq24\|x-y\|_\infty^\alpha .
\]
The same maps satisfy
\[
 \|F_m(x)-F_m(y)\|_2\leq8\sqrt{15}\|x-y\|_2^\alpha .
\]

We first assume \(m\geq2\). Put \(M=2^m\). In the square \(I^2\) let
\[
 D=\{(a,b): a,b\in\{0,\ldots,M-1\},\quad b=a\text{ or }b=M-1-a\}
\]
and define the compact set
\[
 E=\left\{\sum_{r=1}^{\infty} M^{-r}d_r:\ d_r\in D\right\}.
\]
This is the unique attractor of the similarities \(x\mapsto(x+d)/M\),
\(d\in D\). It is the translate of the centered X-set of [1, Section 2].
Their Proposition 2.1 on parametrizing the X-set gives a surjection
\(g:I\to E\) with
\[
 \|g(s)-g(t)\|_\infty\leq4|s-t|^\alpha .
\]
We use this quantitative result rather than a mere existence theorem for
parametrizations of connected attractors. The scale identity is
\((2M)^\alpha=M\). In their construction four rotated triangle paths are
run on successive quarters of the interval. The one-triangle estimate is
\(4^{1/(m+1)}\); the endpoint estimate at adjacent quarters gives the
same bound after rescaling by \(4^\alpha\). Nonadjacent quarters have
separation at least \(1/4\). Thus the bound 4 applies to the entire
curve and to every \(m\) under consideration. Its sharp possible exponent
as a surjection onto this set is indeed \(\alpha\): the open set condition
gives \(\dim_H E=\log(2M)/\log M=1/\alpha\).

Taking \(m\) copies gives a continuous surjection \(G:I^m\to E^m\),
\(G(x)=(g(x_1),\ldots,g(x_m))\), with the same supremum bound 4.
Independent choices here are choices of the parameters of entire planar
curves. No coordinatewise choice of the two coordinates *within* a
planar curve is asserted.

## 2. A sparse complete-residue projection

For a real vector written in pairs
\(w=((u_1,v_1),\ldots,(u_m,v_m))\), set
\[
 A w=(u_1,\ u_2+2v_1,\ u_3+2v_2,\ \ldots,\ u_m+2v_{m-1},\ v_m).
\]
It has integer coefficients. Its maximum absolute row sum is 3, and the
rows have disjoint supports. The largest Euclidean row length is
\(\sqrt5\). In particular neither operator norm grows with dimension.

**Lemma 1 (simultaneous digit lifting).** Reduction of \(A\) modulo \(M\)
is a bijection from \(D^m\) to \((\mathbb Z/M\mathbb Z)^{m+1}\).

*Proof.* Prescribe the first \(m\) residues \(y_1,\ldots,y_m\), and let
\([h]_M\) denote the representative in \(\{0,\ldots,M-1\}\). Given bits
\(s_1,\ldots,s_m\), put \(b_0=0\) and successively choose
\[
 a_i=[y_i-2b_{i-1}]_M,\qquad
 b_i=\begin{cases}a_i,&s_i=0,\\M-1-a_i,&s_i=1.\end{cases}
\]
All the first \(m\) congruences hold. Every compatible digit vector is
obtained this way. The two choices at each step are distinct: \(M-1\)
is odd. It remains to show that the final coordinate \(b_m\) ranges
over every residue, for these *fixed* \(y_1,\ldots,y_m\).

Compare two different bit strings and let \(j\) be their largest differing
index. Both \(a_j\)'s have parity \(y_j\bmod 2\), regardless of any
earlier differences. The reflection changes this parity on precisely one
side, so \(b_j-b'_j\) is odd. At every subsequent index both choices of
reflection agree. Consequently
\[
 b_i-b'_i\equiv \pm 2(b_{i-1}-b'_{i-1})\pmod{2^m}
 \qquad (i>j).
\]
It follows that \(b_m-b'_m\) is congruent modulo \(2^m\) to
\(2^{m-j}\) times an odd integer. Since \(m-j<m\), it is nonzero modulo
\(M\). The \(2^m=M\) final residues are therefore distinct, hence all
residues. This proves the full bijection. \(\square\)

There is also a direct inverse. Starting with the last residue \(b_m\)
known modulo \(2^m\), suppose \(b_i\) is known modulo \(2^i\).
Comparing its parity with that of \(y_i\) recovers \(s_i\), and then
\(a_i\) modulo \(2^i\) is respectively \(b_i\) or \(-1-b_i\). The
even residue \(y_i-a_i\bmod 2^i\) divided by two gives \(b_{i-1}\bmod
2^{i-1}\); ambiguity by \(2^i\) before division has no effect after
reduction. Descending recovers the bits, and the forward recursion
recovers the full digits. This does not discard carries between vector
coordinates.

## 3. Coverage at every scale

Let \(d=m+1\), and write \(q:\mathbb R^d\to\mathbb R^d/\mathbb Z^d\)
for the quotient. In the terminology of integral self-affine sets [5], Lemma 1 gives
standard digits for dilation by \(M\) in the projected space. We give the
short elementary covering argument; exact tiling multiplicities are unnecessary.
The torus, not an inscribed Euclidean box of a
self-affine image, is the useful intermediate target.

*Relation to prior constructions.* Shchepin [2, Theorem 6] already takes a
quotient modulo \(\mathbb Z\) on the one-dimensional sum output of Stong's
projection [3], yielding a cylinder covering of \(I^m\times(\mathbb R/\mathbb Z)\)
with a dimension-dependent bound carrying the factor \(2^m-1\). In dimension
\(m=2\), our matrix \(A\) agrees with Stong's three-dimensional matrix after
swapping the two input pairs, exchanging the two coordinates in one planar
factor, and permuting the output rows; moreover, the public interactive page
[6] already applies a period-2 triangle wave to fold back the summed coordinate
of that \(m=2\) projection. Neither periodic folding alone, nor the product of
planar X-curves [1], nor integral digit tilings [5] is claimed as new here.
The new ingredients are the sparse chain of \((1,2)\)-rows valid across all
dimensions \(m\geq2\), its complete residue bijection onto
\((\mathbb Z/2^m\mathbb Z)^{m+1}\) (Lemma 1), full-torus coordinate folding,
and the resulting dimension-independent supremum and Euclidean Holder bounds.

**Lemma 2.** \(q(A(E^m))=\mathbb R^d/\mathbb Z^d\).

*Proof.* Fix \(z\in\mathbb Z^d\) and \(k\geq1\). Starting at \(z_0=z\),
use Lemma 1 to choose \(D_i\in D^m\) with \(A D_i\equiv z_i\pmod M\),
and put \(z_{i+1}=(z_i-A D_i)/M\), for \(0\leq i<k\).
These are integral vectors; their entries are allowed to be negative.
Iterating the equality, not just the congruence, gives
\[
 z=\sum_{i=0}^{k-1}M^i A D_i+M^k z_k .
\]
The vector \(p=M^{-k}\sum_{i=0}^{k-1} M^i D_i\) belongs to \(E^m\):
its digits from most to least significant are \(D_{k-1},\ldots,D_0\),
followed by zero pairs, which belong to \(D\). Hence
\(q(Ap)=q(z/M^k)\). In particular every grid point of denominator
\(M^k\) on the torus is in the image. The union of these grids is dense.
The continuous image \(q(A(E^m))\) is compact in the Hausdorff torus,
and so is closed. The asserted equality follows. \(\square\)

The sign of the carries matters. For example, when \(m=2\), \(M=4\)
and \(z_0=(1,0,0)\), one may take \(D_0=((1,2),(0,0))\);
\(AD_0=(1,4,0)\) and \(z_1=(0,-1,0)\).
No coordinatewise choice of a fractional expansion, continuous selection
of a lift on the torus, or compatibility of witnesses for distinct
values of \(k\) is required in Lemma 2.

## 4. Folding, continuity, and the constants

The real function \(t\mapsto h(t)=2\,\mathrm{dist}(t,\mathbb Z)\)
is periodic of period one, takes \(I/2=[0,1/2]\) onto \(I\),
and is globally 2-Lipschitz. Apply it independently in each of \(d\)
coordinates to get \(H\). It descends to a continuous surjection from
the torus onto \(I^d\): for \(y\in I^d\) one preimage is the class
of \(y/2\). Define
\[
 F_m(x)=H(A G(x)).
\]
Lemma 2 and the surjectivity of \(G\) show that this is onto. All three
factors are globally continuous on their domains; the fold is continuous
also at integer and half-integer hyperplanes. In the supremum norm the
constants of the two Lipschitz factors are at most 2 and 3, respectively.
Thus \([F_m]_\alpha\leq2\cdot3\cdot4=24\).

For the Euclidean assertion, a single planar copy of \(g\) has bound
\(4\sqrt2\), by the comparison of norms in dimension two only. For
\(\delta_i=|x_i-y_i|\), concavity of \(t^\alpha\) gives
\[
 \sum_i \delta_i^{2\alpha}
 \leq m^{1-\alpha}\left(\sum_i \delta_i^2\right)^\alpha .
\]
Orthogonality of the rows of \(A\) gives \(\|A\|_{2\to2}=\sqrt5\),
and the coordinate fold is 2-Lipschitz also in the Euclidean norm.
The resulting bound is
\[
 8\sqrt{10}\,m^{1/(2(m+1))}\leq8\sqrt{15}<32 .
\]
Here \(m\leq(3/2)^{m+1}\) for all positive integers: check \(m=1,2\)
and use \((m+1)/m\leq3/2\) for \(m\geq2\). A direct comparison of the
supremum and Euclidean norms in the full target dimension would instead
lose an unwanted factor.

For completeness, if \(m=1\) use the square-filling Hilbert curve.
One precise convention uses four consecutive quarter intervals and
similarities
\[
 (u,v)\longmapsto
 (v/2,u/2),\quad
 (u/2,v/2+1/2),\quad
 (u/2+1/2,v/2+1/2),\quad
 (1-v/2,1/2-u/2).
\]
These give a contraction with factor \(1/2\) on the complete space of
continuous square-valued paths from \((0,0)\) to \((1,0)\) in uniform
distance: the consecutive endpoint images agree. Its fixed path fills
the square, since its compact image is the attractor of the four
quadrant similarities. A level-\(k\) parameter interval of length
\(4^{-k}\) maps into its square of side \(2^{-k}\); consecutive
squares meet at a path endpoint. For distinct times \(s,t\in I\) separated by
\(4^{-(k+1)}<\delta=|s-t|\leq4^{-k}\), assign each \(u\in I\) to cell
\(\min(4^k-1,\lfloor 4^k u\rfloor)\); since \(|s-t|\leq4^{-k}\), the two
cell indices differ by at most one. The image points therefore lie in the
same or adjacent level-\(k\) squares and are at supremum distance at most
\(2\cdot 2^{-k}\leq4\sqrt\delta\) (trivially also for \(\delta=0\)).
The Euclidean bound is \(4\sqrt2\), within the claimed bounds.
This completes the theorem.

Finally the optimum is not determined here. As [1, Section 4.2]
observes, preimages of the \(2^{m+1}\) cube vertices occupy just
\(2^m\) input half-cubes; assigning boundary points to either containing
cube gives two in one. Thus the optimal supremum constant is at least
\(2^{m/(m+1)}\). This lower bound survives the construction, but no
unbounded lower bound is possible.

## References

[1] M. Badger and K. Palmer, *Space-filling surfaces: sharp Holder
continuous parameterizations from squares to cubes*, arXiv:2608.21246v2,
especially Sections 2 and 4.2. https://arxiv.org/abs/2608.21246v2

[2] E. V. Shchepin, *On space-filling surfaces*, arXiv:2610.36766 (Theorem 6).
A related cylinder covering uses powers of two in one output coordinate.
https://arxiv.org/abs/2610.36766

[3] R. Stong, *Mapping Z^r into Z^s with maximal contraction*,
Discrete Comput. Geom. 20 (1998), 131-138.

[4] D. Hilbert, *Ueber die stetige Abbildung einer Linie auf ein
Flaechenstueck*, Math. Ann. 38 (1891), 459-460.

[5] J. C. Lagarias and Y. Wang, *Integral self-affine tiles in R^n I:
standard and nonstandard digit sets*, J. London Math. Soc. (2) 54 (1996),
161-179. https://doi.org/10.1112/jlms/54.1.161

[6] Interactive 2D-to-3D projection and triangle-wave folding demonstration,
https://mino.mobi/arnold/ (accessed 2026-12-28; special case \(m=2\) only).

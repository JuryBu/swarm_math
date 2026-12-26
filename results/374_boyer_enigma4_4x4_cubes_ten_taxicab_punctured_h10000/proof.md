# Ten taxicab identities for order-four magic squares: punctures, local points, and a bounded search for cubes

## Abstract

Writing the entries of a square as values rather than roots, we replace the ten equal line sums by ten four-entry identities of the form \(v_i+v_j=v_k+v_l\). These span exactly the eight-dimensional equation space. After deleting any cell, the surviving identities characterize the projection of the magic space exactly; the deleted value has a unique integral completion. This gives an exhaustive collision-join algorithm which does not assume a product formula, a symmetry or an elliptic-curve generator. We find no positive, pairwise-distinct integer magic square with **at least fifteen entries in \(\{1^3,\ldots,10000^3\}\)**. The sixteenth entry is not bounded or required to be a cube. We also give smooth distinct local solutions at every place, determine the dimension and singular locus dimension of the projective root variety, and show that every admissible fixed-two-row fiber requiring respectively seven or eight more cubes has geometric genus 3646 or 13123. Neither a new fifteen-cube example nor an unbounded nonexistence result follows.

## 1. The linear space and a signed presentation

Index cells \(0,\ldots,15\) in row-major order, rows and columns \(0,\ldots,3\). The rows of a value matrix are \(A,B,C,D\). A magic matrix has four row sums, four column sums and the two principal diagonal sums all equal to \(S\). Pairwise distinct always refers to all sixteen values, including a possible noncube.

**Lemma 1 (integral chart in characteristic zero).** Choose \(A_0,\ldots,A_3,B_0,B_1,B_2,u\) freely; put \(S=\sum A_j,\ B_3=S-B_0-B_1-B_2,\ M_j=S-A_j-B_j\). Define
\[
 e=A_0+B_0-A_3-B_2,\quad f=A_3+B_3-A_0-B_1,\quad T=B_1+B_2 .
\]
Then
\[
 C=(u,\ u+e,\ T-u+f,\ T-u),\qquad D_j=M_j-C_j .
\]
These are exactly the magic matrices, without denominators, over \(\mathbb Z\) or any field of characteristic zero.

*Proof.* The columns force \(D\). The secondary and main diagonal equations are \(C_1-C_0=e,\ C_2-C_3=f\), respectively. The remaining row equation gives \(2(C_0+C_3)=S-e-f=2T\). Conversely substitution checks every line, including the last row. In characteristic two one must not cancel the 2 in the necessity argument. In particular there are **eight**, not seven, independent scalar equations in the sixteen values. ∎

**Theorem 2 (signed presentation and one-hole completion).** In the following table each entry in the left pair plus its partner sums to the sum of the right pair. These ten identities are equivalent to magic over the rationals and integers. Their displayed supports are *all* minimal dependent coordinate sets of size at most four.

| ID | Left pair | Right pair | ID | Left pair | Right pair |
|---:|:---|:---|---:|:---|:---|
|0|0,3|13,14|5|2,14|5,9|
|1|0,12|7,11|6|3,12|5,10|
|2|0,15|6,9|7|3,15|4,8|
|3|1,2|12,15|8|4,7|9,10|
|4|1,13|6,10|9|5,6|8,11|

Upon omitting coordinate \(h\), retain *every* identity not containing \(h\): seven identities if \(h\) is on a principal diagonal, eight otherwise. In either case their rank is seven and they involve all fifteen surviving coordinates. If fifteen values satisfy these identities, filling \(h\) from **any one** of the omitted identities produces their unique magic completion, with no divisions.

*Proof and exact finite certificates.* Substitute Lemma 1 to see inclusion. For the ten-by-sixteen signed matrix (+1 on the left, −1 on the right), rows \(0,1,2,3,4,5,7,8\) on columns \(0,1,2,3,4,5,6,8\) have determinant −1. Hence the two eight-dimensional kernels agree. For \(h=0\), rows \(3,4,5,6,7,8,9\) on columns \(1,2,3,4,5,6,8\) give −1; for \(h=1\), rows \(0,1,2,5,6,7,8\) on columns \(0,2,3,4,5,6,8\) give +1. The projection is injective since the other three intact rows and the incomplete row determine the missing value. Its dimension is eight, so rank seven on fifteen coordinates suffices. Integer lifting follows from the coefficient \(\pm1\). Both hole types exhaust all cases: simultaneously permuting rows and columns by a permutation commuting with \(i\mapsto3-i\) preserves both diagonals and can swap the two reversal-pairs or swap within either; reversing columns additionally interchanges the diagonals. This action is transitive on the eight diagonal cells and on their eight-cell complement.

For reproducibility of the support classification, take the columns of the \(8\times16\) integer matrix obtained by putting each consecutive unit vector into the eight parameters of Lemma 1. For \(k=1,2,3,4\), enumerate the \(\binom{16}{k}\) column sets; count rank \(<k\) by integer cross-multiplication at nonzero pivots. The counts are \(0,0,0,10\). All ten displayed supports have rank three. This finite proof is implemented independently of the stored supports in the rank enumeration in the accompanying verifier (the result is then compared with the table). ∎

There is a genuine characteristic-two subtlety. For line order (four rows, four columns, main diagonal, secondary diagonal), subtract line zero from lines 1 through 9 to form nine rows, indexed \(0,\ldots,8\). Their submatrix on the same eight row/column indices as the full signed minor above has determinant \(+2\). The left null vectors mod 2, encoded as masks with the low bit for row zero, are exactly \(0,127,436,459\) (check all 512 masks). Thus the rank mod 2 is seven and the integer nonzero Smith factors of the raw line matrix are \(1,1,1,1,1,1,1,2\): its top determinantal divisor divides 2 and is even. The signed presentation saturates this lattice. Do not infer a 2-adic obstruction, or an extra characteristic-zero degree of freedom, from the raw mod-2 system.

## 2. Geometry and local solutions

Let \(L\simeq\mathbb P^7\) be the projective space of magic *values* over \(\mathbb Q\). The variety \(X\) of *roots* is the pullback of \(L\) under the homogeneous coordinatewise cube map \(\mathbb P^{15}\to\mathbb P^{15}\). It is not the intersection of sixteen ordinary cubics inside \(\mathbb P^7\).

**Proposition 3.** In characteristic zero, \(X\) is a geometrically integral normal complete intersection of eight cubics, of dimension seven, degree \(3^8\), dualizing sheaf \(\mathcal O_X(8)\). Its singular locus has dimension exactly four. The all-nonzero locus is smooth.

*Proof.* Work over an algebraic closure. The cube map is finite flat (in an affine coordinate chart use monomials with each exponent 0, 1 or 2 as a free basis). Let \(\ell_0,\ldots,\ell_{15}\) be the restricted coordinates on \(L\). By Theorem 2 no two are proportional or zero. The fifteen classes \(\ell_i/\ell_{15}\), \(i<15\), are independent modulo cubes in the rational function field of \(L\): take valuations along their distinct numerator hyperplanes. Adjoining their cube roots thus has degree \(3^{15}\), the entire generic degree. Flatness embeds the affine chart algebras in the generic algebra, so there are no extra vertical or nonreduced components. The eight pullback equations form a regular sequence by flat base change. Degree and dualizing sheaf follow from the complete-intersection formulas \(3^8\) and \(3\cdot8-16=8\).

For a zero set \(Z\) of coordinates at a point, the Jacobian is the signed equation matrix with columns multiplied by \(3x_j^2\). Its rank drops precisely when there is an equation supported inside \(Z\), or equivalently when \(\{\ell_j:j\in Z\}\) is dependent. The corresponding linear flat in \(L\) has codimension the rank of those forms; its preimage has the same dimension by finiteness and surjectivity. The minimum rank of a dependent set is three, attained by each displayed four-circuit; all preimages of such a flat are singular, even if additional coordinates vanish. This gives dimension \(7-3=4\). A complete intersection is Cohen–Macaulay, and regularity in codimension one gives normality by Serre's criterion. Adjunction here is a statement about the given singular model, not a computation of the Kodaira dimension of a resolution. ∎

**Proposition 4 (all places).** For every prime \(p\) there are primitive, pairwise-distinct, nonzero \(p\)-adic integral roots giving a smooth point of \(X_{\mathbb Q_p}\). Positive distinct real roots exist.

*Proof.* Let \(D\) be Dürer's usual value square, in this orientation:
\[
 (16,3,2,13;\ 5,10,11,8;\ 9,6,7,12;\ 4,15,14,1).
\]
The magic values \(1+p^3D_j\) are distinct units. For each value apply Hensel to \(g(z)=z^3-(1+p^3D_j)\) at 1: \(v_p(g(1))\ge3>2v_p(3)\), including \(p=3\). Choose the root in the Hensel neighborhood of 1. Different values imply different roots and the Jacobian has full rank over \(\mathbb Q_p\). Positive real cube roots of the sixteen \(D_j\) suffice at infinity. Replacing \(p^3\) by a sufficiently high power makes the point as close as desired to the all-ones point. This asserts characteristic-zero smoothness, not full Jacobian rank in the special fiber at 3. ∎

At \(p=2,3,5,7,13,19\) the verifier extracts distinct roots modulo \(p^9\); it tests in addition \(8,16,9,27,81,63\). For the latter list one can take \(w_j=s_j+m^3D_j\), where \(s_j=+1\) on odd Dürer entries and −1 on even ones. Each line contains two of each sign. The two distinct cube classes \(\pm1\) are enough modulo each listed modulus; **sixteen different residues modulo 8 or 9 are not required**. A modulus such as 63 is not a local field. These are congruence witnesses, not integer cube lifts.

One Brauer–Manin limitation can also be stated precisely. Let \(U\) be the smooth open where coordinates are nonzero with distinct cubes. A finite set of Brauer classes defined on \(U\) which all extend to a common open neighborhood \(W\) of the all-ones rational point in the smooth locus (and agree on the overlap) cannot alone obstruct \(U\), even if positivity is required at infinity. Indeed, spread \(W\), \(U\cap W\) and these finitely many classes to smooth models away from a finite set of primes, shrinking the base as needed. At all sufficiently large primes the geometrically integral nonempty \(U\cap W\) has a point over the residue field by Lang–Weil; lift it smoothly. At these integral points every extended class has invariant zero (the Brauer group of \(\mathbb Z_p\) is zero). The all-ones point is integral there as well. At the finitely many exceptional places use local constancy of each evaluation at the all-ones point and the nearby perturbations of Proposition 4; at infinity take \(1+\epsilon D_j\), \(\epsilon>0\) small. The resulting \(U\)-adele has the same invariant sums as the rational point, hence zero by reciprocity. This argument does **not** compute \(\mathrm{Br}(U)\), settle ramified classes, or rule out a global obstruction.

## 3. Structured subfamilies

Here rank means rank of the matrix of **values** \(v_{ij}=a_{ij}^3\), not of the entrywise cube roots. Write \(J=\mathbf1\mathbf1^t,\ \mu=S/4,\ H=V-\mu J\). In the decomposition \(\langle\mathbf1\rangle\oplus W,\ W=\mathbf1^\perp\), \(V\) acts by \(S\) and by \(H|_W\), respectively. For positive values, \(\operatorname{rank}V=1+\operatorname{rank}H\). Rank one is constant.

* Associative means that central reflections have sum \(2\mu=S/2\). Choose the top two rows of deviations (eight coordinates) and the mean; the bottom is forced by antisymmetry. The two top row sums must vanish; for the columns impose the two independent zero sums for columns zero and one (the other two follow by sign). Equivalently, these two difference conditions involve the sums of paired-column differences in the first two deviation rows. They are independent of one another and of the two row sums. Both diagonals then cancel automatically. This five-parameter value space requires eight disjoint positive pairs of cubes of a common sum and four linear balancing conditions; counting representations is necessary, not sufficient.
* Pandiagonal means both directions of wrapped diagonals are also magic. On \((\mathbb Z/4)^2\), the only possible nonconstant Fourier frequencies \((k,l)\) have \(k,l,k+l,k-l\ne0\bmod4\). The four possibilities are \((1,2),(3,2),(2,1),(2,3)\). Thus \(v_{ij}=\mu+(-1)^j U_i+(-1)^i V_j\) with \(U_{i+2}=-U_i,\ V_{j+2}=-V_j\). Every wrapped \(2\times2\) sums to \(4\mu\), and half-period diagonal translates sum to \(2\mu\). These include the usual order-four most-perfect conditions. An associative and pandiagonal square **cannot** have distinct values: the central reflection and the \((2,2)\) translate give the same complement in different cells.
* Every positive distinct associative square has **rank exactly three**; the same holds for a pandiagonal square. For the former let \(R\) reverse four coordinates; for the latter let \(R\) shift them by two. In either case \(RHR=-H\). The \(+1,-1\) eigenspaces of \(R\) in \(W\) have dimensions 1 and 2. The restriction of \(H\) is off-diagonal in this decomposition and has rank at most two. If it has rank one, write \(H=uv^t\). One of \(u,v\) must be even under \(R\); that vector then has repeated entries, giving repeated rows or columns of \(V\). Rank zero is constant.
* More generally any positive distinct **rank-two** magic square of cubes would already yield eight disjoint representations of **one** number as a sum of two cubes, even without association. For \(H=uv^t,\ u,v\in W\) and reversal \(R\), the two diagonal equations say \(u^tv=u^tRv=0\). Consequently \(u_+^tv_+=0\); the even space in \(W\) is one-dimensional, so one even part vanishes. The corresponding odd vector pairs entire opposite rows or columns to \(2\mu\). In particular \(S\) must be even for positive integer cube values. This is not a global exclusion of rank two.
* The rank requirements alone have no local force: the rank-two distinct magic values \(1000+u_i v_j\), \(u=(1,2,-2,-1),v=(12,-11,-9,8)\), and the rank-three values \(100000+1000u_i v_j+u'_iv'_j\), \(u'=(1,3,-3,-1),v'=(19,-17,-15,13)\), give examples. Replacing a value matrix \(Y\) by \(J+p^3Y\) preserves the stated rank here and gives \(p\)-adic cubes by the previous proof. Likewise Dürer's associative example and the pandiagonal square \((1,15,4,14;12,6,9,7;13,3,16,2;8,10,5,11)\) give local cubes within their own families. Symmetric matrices repeat transposed off-diagonal entries; skew symmetry (or skew symmetry after subtracting a constant) forces equal diagonals. A rank-one *root* matrix also has rank-one value matrix. No exclusion of general root-rank two or three is claimed.

## 4. Fibers above two complete rows

**Theorem 5 (uniform high-genus wall).** Fix two top rows of rational values with the same sum. Suppose some real completion has all sixteen values positive and distinct. Prescribe any \(m\) of the eight lower cells to be cubes, \(1\le m\le8\). With the top rows held fixed, the normalization of the resulting one-parameter cube-root cover is geometrically connected and has genus \(1+3^{m-1}(m-2)\).

*Proof.* By Lemma 1 the eight lower values are affine functions of \(u\) with slopes \(+1\) or −1. Two functions with the same zero are identical or negatives. The former prevents distinctness everywhere, the latter prevents simultaneous positivity everywhere. Thus all eight finite zeros are distinct for every admissible top pair, not merely on a generic parameter set. Adjoin cube roots of the prescribed functions to \(\overline{\mathbb Q}(u)\). Valuations at their separate zeros prove independence, so the cover of \(\mathbb P^1\) has degree \(3^m\). Each of the \(m\) finite zeros and infinity has ramification index exactly 3. Locally at infinity every function has a simple pole; ratios are units with cube roots over the algebraically closed residue field, so the single inertia group has order 3, not \(3^m\). There are no other branch points. Riemann–Hurwitz gives \(2g-2=3^m[-2+(m+1)2/3]\). ∎

In particular the seven- and eight-cell covers have genera 3646 and 13123. Faltings' theorem implies only finitely many rational completions over each such *fixed* pair of rational rows for \(m\ge3\). It gives neither an effective height bound nor global finiteness as rows vary. The argument concerns these specific fibers, not all possible fibrations of \(X\).

## 5. Two exact algorithms and an exclusion certificate

Put \(P_H=\{i^3:1\le i\le H\}\). Generate each unordered pair of different values from \(P_H\), group by its sum, and pair all representations within each bucket. Two different pairs of the same sum cannot share a value. Each unordered collision gives eight ordered \((a,b,c,d)\) with \(a+b=c+d\).

**Punctured join.** Run once for each hole representative 0 and 1. Drop incident identities. Select an outstanding edge with the largest number of already bound positions (table order breaks ties). Index the oriented collisions by their values at these positions. For each matching record assign its fresh values, rejecting reuse of a value elsewhere. Once all edges have been met, all fifteen cells have been assigned. Reconstruct the hole by Theorem 2; test positivity, distinctness and the ten line sums independently. Record both cases, the hole in \(P_H\) and outside \(P_H\). Every admissible bounded board maps to a hole representative, and follows a unique embedding there for its given labelling; conversely every accepted assignment is a board. Do not add the two counts to infer unlabelled counts.

The supply table can be built by merging \(H-1\) sorted streams \(i^3+j^3\) with \(i\) fixed and \(i<j\le H\); discard singleton buckets. Time for building is \(O(H^2\log H+R)\), where \(R\) counts oriented collisions, and storage for the heap and emitted records is \(O(H+R)\). Indexing the fixed number of joins costs \(O(R)\) space and expected time; join runtime is data-dependent and counts actual intermediate matches, not a universal constant or an assumed independent-residue probability.

**Independent central-row engine.** For a designated last-row puncture, the middle two clean rows satisfy \(B_1+B_2=C_0+C_3,\ B_0+B_3=C_1+C_2\). Join two disjoint oriented records. The diagonal then gives \(A_0-A_3=B_3+C_3-B_1-C_2\). Enumerate all ordered pairs with this gap and all ordered pairs \(A_1+A_2=S-A_0-A_3\); form \(D_j=S-A_j-B_j-C_j\) and test directly. Both diagonal equations hold because of the two middle identities. A symmetry may move any designated hole to the last row. This different engine uses quadratic pair storage, with a typically much larger product of collision sets. Its tiny-alphabet dense controls enumerate all 7040 labelled normal order-four magic squares (alphabet \(1,\ldots,16\), sum 34); deleting symbol 16 gives 1760 completions with the defect in the last row. Equal row counts here follow from transitivity on rows, not uniformity on all cells. As an independent normal-square control, the punctured join found 416 and 464 completions for fixed holes 0 and 1, respectively, when the alphabet was \(1,\ldots,15\) and sum 34; \(8(416+464)=7040\).

**Finite result.** For \(H=10000\) the 49,995,000 unordered pairs yielded 334,480 oriented collisions. Here are all accepted injective prefix counts (in order), followed by completed positive boards with an out-of-alphabet and in-alphabet hole:

|hole|prefix counts|out, in|
|---|---|---|
|0|334480, 17690496, 414540, 25076, 328, 0, 0|0, 0|
|1|334480, 17690496, 224496, 7348, 0, 0, 0, 0|0, 0|

Hence any positive distinct integer magic square with at least fifteen cube values has **fewer than fifteen** cube values with positive roots at most 10000. In particular a sixteen-cube solution would have at least **two** roots exceeding 10000. No bound was imposed on the missing entry. The computation is not a priority claim for a height record. At \(H=400\) the independent central-row engine gave counts \(3160,9406336,222464,1376,0,0\) (records, disjoint oriented pairs, viable outer-end pairs, clean top rows, fifteen, sixteen).

## 6. Historical control and limits

The supplied account of Morgenstern's two-stage construction starts with \(9^3+15^3=2^3+16^3\) and \(99^3+276^3=35^3+280^3\); after rescaling there is a rational sum-of-two-cubes point \(P=13152/31,Q=13192/31\) with \(P^3+Q^3=528^3+184^3=153427456\). The lower-stage residuals become
\[
 r=(495^3+828^3)31^3-13152^3,\quad s=(297^3+1380^3)31^3-13192^3.
\]
The resulting **known** value square, with cubic bases printed where appropriate, is
\[
\begin{pmatrix}
2046^3&26040^3&43400^3&5704^3\\
13152^3&42780^3&9207^3&18249568498449\\
13192^3&15345^3&25668^3&76777570970855\\
45632^3&3255^3&5425^3&16368^3
\end{pmatrix}.
\]
The ten sums are \(99597896811000\); precisely the two displayed residuals are noncubes. Replacing the first residual by \(18249569498449\) breaks the row and column. No independence of elliptic-curve generators is needed or inferred from different denominators. The supplied background reports that the \(4G_1\) positive-arc denominator is \(3078258703606067687871661297\) and that Yee's \(S_3<10^{21}\) exclusion is for the 2006 product method only. Neither statement is used to prove our finite exclusion. The primary pages could not be independently retrieved in this run; prize and record status are not re-certified. Source pointers: [Boyer's prize list](https://www.multimagie.com/English/Enigmas.htm), [squares of cubes](https://www.multimagie.com/English/SquaresOfCubes.htm), [Morgenstern's two-stage construction](https://www.multimagie.com/English/Morgenstern23.htm).

Our algorithm varies the additive collision hypergraph without multiplying seed tuples or following high multiples on one elliptic curve. It settles a finite alphabet and produces a reusable test, not a prize claim. No absolute height bound, full Brauer-group computation, global proof or fifteen-/sixteen-cube example is known from this work.

### Reproduction and classical references

Run the companion file with Python 3 in isolated-standard-library modes, for example:

```sh
python3 -B -S verify_boyer4_4x4_cubes_h10000.py --join 10000
python3 -B -S -O verify_boyer4_4x4_cubes_h10000.py --join 10000
python3 -B -S verify_boyer4_4x4_cubes_h10000.py --mutate
```

Add `--emit` to the join to print any completed boards, or `--time` for nondeterministic stage timings. The standard regression suite is intentionally separate from the large bounded search.

The finiteness input in Section 4 is G. Faltings, “Endlichkeitssätze für abelsche Varietäten über Zahlkörpern,” *Inventiones Mathematicae* **73** (1983), 349–366. The point-count input in Section 2 is S. Lang and A. Weil, “Number of points of varieties in finite fields,” *American Journal of Mathematics* **76** (1954), 819–827. Neither reference gives an effective height bound for the bounded-search certificate here.

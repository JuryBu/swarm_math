# Ordinary resurgence from flags of matroid flats

## Abstract

For the cover ideal of the bases of a finite matroid, the ordinary resurgence
is the larger of two explicit finite maxima. The first uses a fractional
cocircuit packing on each complement of a flat. The second uses bounded
integer packings along flags of these complements; its bounds come from
denominators of optimal fractional packings, not from an unknown first
failure of containment. The second maximum is necessary: for the Fano
matroid the values of asymptotic and ordinary resurgence are 12/7 and 9/5.
We also give a version of the formula involving only ranks and bounded
integer maxima.

## 1. Which ideal?

Let M have finite ground set E of size n and positive rank c, with rank
function r. In a polynomial ring over any field put

    J = intersection over bases B of (x_e : e in B).

This is the monomial ideal in Hu's Question 1.1, Definition 2.4
(arXiv:2511.12806v3, printed numbering). It is the Stanley-Reisner ideal
of the dual matroid. A set hits every basis precisely when its complement
has rank less than c. Thus the minimal generators of J are indexed by
cocircuits, the complements of hyperplanes. The bases index the primes,
not the generators. This distinction matters even when J is equigenerated.

Write 1_S for an indicator vector and a(S) for the sum over S of the
coordinates of a. Put

    k(S) = c - r(E - S).
    A = {E - F : F is a proper flat}.
    H = {S in A : k(S) = 1}.

For a nonnegative integral vector a put N(a) equal to the maximum number
of cocircuits (with repetitions) whose indicators sum coordinatewise to
at most a. For rational capacities a let P(a) have the same definition
with nonnegative rational multiplicities. In particular, for S in A define

    p(S) = P(1_S)
         = max {sum z_H : z_H >= 0, H contained in S,
                           sum over H containing e of z_H <= 1 (e in S)}.

Here and below H in a sum ranges over cocircuits. All programs are finite,
and the displayed maximum is positive: a proper flat is inside a hyperplane.
Choose any optimal fractional packing on S (for instance, an optimal vertex
of the packing polytope) and let d(S) be a positive integer clearing all of
its coordinates (not merely the denominator of the optimal value). Then

    N(d(S) 1_S) = d(S) p(S).                                      (1)

The inequality from above is LP relaxation; from below use the scaled
optimal solution. The formula below works for *any* such choice of period,
without requiring uniqueness of the optimal packing.

## 2. Finite formula

Take all strict chains G in A. Independently choose integers
0 <= u_S < d(S) on each chain and write b = sum u_S 1_S.
The empty chain contributes zero to the second maximum. Then

    L = max over S in A of k(S)/p(S);
    R = max over (G,u) of (sum u_S k(S))/(1 + N(b));
    asymptotic resurgence(J) = L;
    ordinary resurgence(J)   = max(L,R).                          (2)

In particular the upper bound is sharp even when its value is approached
only as a limit. A value strictly greater than L is attained by an explicitly
bounded monomial. Chains have at most c members. No iteration to unproved
stabilization or positive-gap decision procedure is involved.

**Rank-only finite expression.** If choosing optimal vertices is inconvenient,
let D = lcm(1,2,...,n!). One may replace every d(S) by D and every p(S)
by N(D 1_S)/D. Indeed a basic unit-capacity solution is given by a minor
of the cocircuit incidence matrix augmented by identity columns. Every
nonzero determinant has absolute value at most n! by the permutation
expansion. Thus D clears a basic solution on every S. In all appearances
in (2), including the computation of p, the following finite operation
suffices:

    N(a) = max {sum z_H : z_H in {0,...,max_e a_e},
                         sum_{H containing e} z_H <= a_e for every e}.

The inputs here have max coordinate at most max(D,c(D-1)); flats,
cocircuits and k are obtained from r alone. Thus (2) is a finite
rank-function formula, not the defining supremum over two unbounded powers.
The determinant bound is for definiteness, not practical efficiency.

**Proof.** Since base primes are incomparable monomial primes, the symbolic
order of x^a is sigma(a) = min_B a(B); its ordinary order is N(a), by
divisibility by a product of generators. A monomial witnesses a failure at
(s,r') precisely when sigma(a) >= s and N(a) < r'. Hence the exact
resurgence is the supremum of sigma(a)/(N(a)+1). This observation alone
does not bound the capacities.

Decompose a by its positive levels: a = sum t_S 1_S on a strict chain
of superlevel sets S, with positive integral gaps t_S. The minimum-weight
basis attains all minima on that chain at once. Indeed the complements
are nested, and a basis of each complement can be extended to a basis
of the next, then to E. For such a basis B we have
|B intersect S| = c-r(E-S). Hence

    sigma(a) = sum t_S k(S).                                      (3)

This works also for real nonnegative weights. Replace each S by
S' = E - cl(E-S). Then S' is contained in S, has the same k, and the
result is still a chain allowing repetitions. Drop empty terms, merging
repeated sets by adding their gaps. The resulting a' <= a has the same
symbolic order by (3); its ordinary order cannot increase. It therefore
suffices to consider chains in A, including in the asymptotic upper bound.

For the finite reduction, divide each t_S by its own period:
t_S = q_S d(S) + u_S, 0 <= u_S < d(S). Equation (3) is exactly additive
between the periods and the residue. On the other hand, concatenating
packings, without assuming their uniqueness or optimality after
concatenation, gives

    1+N(a) >= 1+N(b) + sum q_S d(S) p(S).

The ratio is bounded above by the largest of the residual ratio and the
individual slopes k(S)/p(S): this is the weighted-average inequality with
positive denominators. Conversely every positive residual ratio is a
witness with r'=1+N(b). Along the vectors j d(S) 1_S the packing number
is exactly j d(S)p(S), by the scaled LP and its upper bound. The corresponding
witness ratios tend to k(S)/p(S). These observations prove the ordinary
identity, including the possibility that no finite ratio attains the maximum.

For the standard all-large-dilates definition of asymptotic resurgence,
sigma(a) <= L P(a) by (3), compression and superadditivity of P.
Rounding every multiplicity of an optimal fractional solution down gives
N(a) >= P(a)-|H|, uniformly in the integral capacity vector. If s/r' > L,
all vectors with sigma(a) >= st therefore have N(a) >= r't for every
sufficiently large t. If s/r' < k(S)/p(S), use the integral vector
ceil(st/k(S)) 1_S. It has symbolic order at least st and fractional
packing number strictly less than r't for all sufficiently large t.
Taking suprema proves the asymptotic identity. This proof does not assume
in advance that asymptotic and ordinary resurgence agree.

**Waldschmidt constant.** The same chain identity yields

    alpha-hat(J) = min_{S in A} |S|/k(S).                         (4)

Indeed every vector of symbolic order at least m has total degree at least
m times the displayed minimum (compression only reduces degree).
Multiples of a minimizing indicator, rounding up if necessary, give the
reverse limiting inequality. Equivalently this is the unit-cost covering
LP on base primes; its dual is fractional base packing with unit capacities,
the fractional matroid base-packing strength. It is not the fractional
*cocircuit* packing that enters (2). Formula (4) is the generalized-weight
formula of DiPasquale, Fouli, Kumar and Tohaneanu, Theorem 3.4, written
with the duality convention for J. It is not a novelty claim.

For illustration, for a single coloop plus U(2,3) the ideal is a triangle
edge ideal plus one variable. Its alpha and alpha-hat both equal one
(the variable alone works). But the triangle support gives slope 4/3.
Thus even the asymptotic answer need not be alpha/alpha-hat. In contrast
the uniform case U(c,n) has the familiar value c(n-c+1)/n for both
resurgences. Its generators are all (n-c+1)-sets, a special case where
matroid base-ideal normality does apply.

## 3. A strict gap on seven points

Let M be the Fano matroid, using labels 1,...,7 for nonzero binary triples.
The seven lines have bitwise sum zero. Number the seven generators by
the lines *omitted* from them, in this order:

    167, 257, 347, 356, 246, 145, 123.

These are generators of degree four, not the degree-three line ideal.
Every nonempty coflat is the complement of a line, a point, or the empty
flat. For a line complement k=p=d=1. For a point complement k=2,
p=3/2, d=2: there are three supported cocircuits, each of size four,
and each of the six points occurs twice; using 1/2 on each matches the
total-capacity upper bound, and the 3x3 column Gram matrix is 2I+2J
(nonsingular), so all six point constraints are tight and this optimum is
in fact a vertex. On E, k=3, p=7/4, d=4: using 1/4 on each of the seven
cocircuits matches the total-capacity bound, and the 7x7 column Gram matrix
is 2I+2J (nonsingular), so this optimum is likewise a vertex. Thus L=12/7,
recovering the asymptotic Fano entry already tabulated in DiPasquale, Fouli
and Kumar (arXiv:2607.20892v2, Table 4, row 14; see also Remark 8.6, which
already observes that strict inequality between ordinary and asymptotic
resurgence can occur for matroid Stanley-Reisner ideals, and note that row
13's 9/5 refers to the distinct non-Fano facet ideal rather than the
present degree-four Fano cocircuit ideal).

By transitivity on points, only b=t 1_E + u 1_(E-{1}) is needed in the
residue calculation, 0 <= t <= 3, 0 <= u <= 1. The last column lists
feasible multisets of generator numbers. Lower bounds on N suffice for
the upper bound in (2).

    t u   sigma   certified packing size   packing
    0 0     0               0              -
    0 1     2               1              1
    1 0     3               1              1
    1 1     5               3              1,6,7
    2 0     6               3              1,2,3
    2 1     8               4              1,1,2,3
    3 0     9               4              1,1,2,3
    3 1    11               6              1,1,2,3,6,7

The listed ratios are all at most 9/5. For t=3,u=0 a fifth generator
cannot fit. With five omitted lines counted with multiplicity, every
point must lie on at least two of them. Their fifteen point-incidences
then give multiplicities two everywhere except at one point of
multiplicity three. On a line avoiding that point the sum of these
multiplicities is six. Yet the sum on any line is five plus twice the
number of occurrences of that line, since any two different lines meet
once. This parity contradiction proves N=4. Therefore

    rho(J)=9/5 > 12/7=asymptotic rho(J).

Here x^(3 1_E) also belongs to the integral closure of J^5: its seventh
power is divisible by the product using five copies of each of the seven
generators (exponent 20 <= 21 in each coordinate). This is an actual
hole in the ordinary power, not a failure of precision in a linear program.

## 4. Direct sums and boundary cases

A direct sum of matroids corresponds to a sum of the ideals in disjoint
variables: cocircuits live in individual summands. Both sigma and N add
across summands, whereas the failure denominator contains only *one*
extra unit. For k disjoint copies of U(2,3) one obtains

    rho = max(4/3, 2k/(k+1)),     asymptotic rho = 4/3.

Here is a direct derivation. On one triangle sort the capacities x<=y<=z.
The symbolic order is s=x+y, and the ordinary order is
v=min(x+y,floor((x+y+z)/2)). For the latter identity, when z>=x+y
pair every smaller stub with a largest-class stub. Otherwise discard
one largest stub if necessary to make the total even; no class then
exceeds half the total. Place each class contiguously on an even cycle of
stubs and pair antipodes. No pair is from the same class. At fixed v the
largest s is floor(2(2v+1)/3): if v=s the bound holds, and otherwise
x+y+z<=2v+1, giving the bound by summing the two smallest capacities.
Distributing 2v+1 units as evenly as possible attains it, also for v=0.
Writing v=3q+i gives 4q plus 0,2,3 for i=0,1,2. In the ratio for k
blocks the q-terms have slope 4/3. In the residues, passing from i=0
to 1 contributes 2 at cost 1, and passing from 1 to 2 contributes 1
at cost 1. Thus the residual maximum relevant above 1 comes from setting
all i=1, giving 2k/(k+1) (for k=1 the second increment cannot improve
that value either). The period slope is approached in one block; the
residual witness is all ones. Fractional packings and symbolic orders add,
so the asymptotic slope is the maximum individual slope. This example is consistent with both the odd-cycle packing formulas of
Jayanthan, Kumar and Mukundan (arXiv:2106.15261, Theorem 5.9 and Remark
5.10) and the uniform-block construction of Kien, Nguyen and Thuan
(arXiv:2210.15606, Theorem 1.4, Corollary 3.2, and the proof of Theorem
3.3), whose three disjoint complete uniform blocks are themselves
base-cover matroid ideals with unbounded ordinary-minus-asymptotic gaps
(already giving 3/2 vs. 4/3 at block parameter 2). Accordingly, strict
separation rho(J) > asymptotic rho(J) in the class of matroidal ideals is
not claimed as new; the new results here are the general finite
rank-function formula (2) and the exact ordinary value 9/5 for the
degree-four Fano cocircuit ideal.

Loops of M are in no base or cocircuit and may be removed. Coloops require
no exception: their singleton sets are cocircuits. In a free positive-rank
matroid the ideal is the prime of all active variables and both resurgences
are one. In rank one the ideal is principal, the product of the nonloop
variables; both resurgences are again one. With only loops (including the
empty ground set) the unique base is empty, giving the zero ideal. Every
positive symbolic and ordinary power is zero, so the defining set of
failures is empty. This is not a positive-rank numerical value; a convention
sup(empty)=0 in the nonnegative ordered set assigns zero. No assertion of
equality of numerical invariants after nonmonomial specialization is needed.

## References and relation to earlier results

* H. Hu, Resurgence number of matroidal configuration,
  arXiv:2511.12806v3, Question 1.1, Definition 2.4, Theorems 3.7 and 3.9.
* P. Mantero and V. Nguyen, The structure of symbolic powers of matroids,
  arXiv:2406.13759. The nested supports of symbolic generators are related
  to (3); their existence does not round a fractional ordinary packing.
* C. Bocci et al., The Waldschmidt constant for squarefree monomial ideals,
  J. Algebraic Combin. 44 (2016), 875-904, Theorems 3.2 and 4.6.
* M. DiPasquale, L. Fouli, A. Kumar and S. Tohaneanu, Generalized Hamming
  weights and symbolic powers of Stanley-Reisner ideals of matroids,
  arXiv:2406.13658, Theorem 3.4.
* M. DiPasquale, C. A. Francisco, J. Mermin and J. Schweig, Asymptotic
  resurgence via integral closures, Trans. Amer. Math. Soc. 372 (2019),
  6655-6676. Example 3.1 uses the Fano *line* ideal; Theorem 4.10
  concerns asymptotic resurgence, not arbitrary ordinary powers.
* M. DiPasquale and B. Drabkin, On resurgence via asymptotic resurgence,
  J. Algebra 587 (2021), Proposition 2.2 and Theorem 3.7. The former
  bounds a finite search given a witness above the asymptotic value.
  The periods in (2) do not require such a witness.
* M. DiPasquale, L. Fouli and A. Kumar, Asymptotic resurgence of facet and
  Stanley-Reisner ideals of matroids, arXiv:2607.20892v2, Theorems 2.5
  (crediting Villarreal, Theorem 3.7) and 3.9, Proposition 2.6, Table 4
  (row 14 for the Fano asymptotic value 12/7; row 13 is the non-Fano facet
  ideal), and Remark 8.6. Alexander duality and contraction formulas already
  compute the asymptotic invariant; they do not compute the ordinary value
  9/5 or the bounded ordinary flag-residue formula (2). Indeed for S=E-F the
  cocircuits contained in S are those of M/F; the packing dual gives p(S) as
  the Waldschmidt constant of the facet ideal of M/F, whose prime supports
  are those cocircuits, so L matches their contraction formula.
* A. V. Jayanthan, A. Kumar and V. Mukundan, On the resurgence and
  asymptotic resurgence of homogeneous ideals, arXiv:2106.15261,
  Theorem 5.9 and Remark 5.10.
* T. T. Kien, H. D. Nguyen and Q. H. Thuan, Resurgence and asymptotic
  resurgence of edge ideals of hypergraphs (and uniform block matroid
  ideals), arXiv:2210.15606, Theorem 1.4, Corollary 3.2, and proof of
  Theorem 3.3.

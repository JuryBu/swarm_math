# Local deformations of the left FK3 braid operator

## Result

Let K = Q(t), and let R be the left operator on the tensor square of the
twelve-dimensional Fomin-Kirillov algebra in Garoufalidis and Li, *The FK3
knot polynomial*, arXiv:2609.01506v1, equation (18). We use the ordinary
constant braid equation ABA = BAB, with A = R tensor I, B = I tensor R.
The answer depends on what is being identified.

**Theorem.** Modulo simultaneous one-site changes of basis, overall scalar,
and change of the existing parameter t, the tangent space has dimension
four. It is the direct sum of a line in degree zero and three lines in degree
two. A formal transverse equation, before dividing by the residual
stabilizer, is

    K[[u,x,y,z]] / (ux,uy,uz).

Thus a class (u,x,y,z) integrates if and only if either u = 0 or
(x,y,z) = 0. Both branches have explicit algebraic representatives below.
The grading-preserving problem has just the first branch. This is not a
statement of rigidity, a count of four new knot variables, or a coarse
moduli quotient by all automorphisms. In fact ordinary enhanced braid
traces do not distinguish either family from the original.

**Conventions.** Equivalence here means multiplication by a unit and
conjugation by g tensor g, using the *same* g at both sites (as in
Eisermann's simultaneous one-site equivalence and infinitesimal Yang-Baxter
deformation theory, arXiv:math/0409202, Definition 6), together with
substitution t -> t+O(s) permitted on a formal arc. Unlike standard
Yang-Baxter cohomology without those two extra quotients, our four-dimensional
quotient explicitly mods out both overall scalar rescaling and reparametrization
in t. Arbitrary conjugation on each tensor power (tensor-power / t-equivalence
in the sense of Andruskiewitsch-Grana, arXiv:math/0202084, Definition 5.10) is
a strictly weaker test for distinguishing operators. The operator-specific new
claims below are the exact rank proof, the three independent positive
directions with their quartic integral family, and the exact transverse
obstruction ideal, not the general use of linearization or the distinction
between local and tensor-power conjugacy. We study the
generic fiber, not the singular specializations t^12=1, not a deformation
of Nichols algebras, and not a spectral/difference-parameter Yang-Baxter
equation. Invertibility is open. The v1 question explicitly proposes
arbitrary first-order matrices over Q(t); its further motivation of a
different knot polynomial is a separate issue. The word "rigid" in the
construction refers to duality of a braiding, not to isolatedness.

## Building the base matrix

Use the ordered words

    w = (1,a,b,c,ab,ba,ac,bc,abc,aba,bac,abac)

and d_i = length(w_i). Impose aa=bb=cc=0, ca=-ab-bc, cb=-ba-ac, bab=aba.
The last rule follows by expanding caa. Degree-lex order with c>b>a
makes the substitutions terminating; the unreduced words form precisely
the displayed list. For an independent finite check of linear independence,
use the reduced multiplication table on these twelve formal symbols:
it is associative (check triples), has the five quadratic relations, and
each displayed word applied to its unit gives its own basis vector.
This gives the reverse bound on dimension.

The group degrees of a,b,c are (12),(13),(23). Denote by T_i the action
of the degree of w_i: for each letter in w_i, acting from right to left,
fix that letter and interchange the other two in the word acted on, with
factor (-1) for each letter acted on. Thus tau(i,j)=T_i(j) tensor i.
Extend the primitive coproduct multiplicatively using braided tensor
multiplication, and compute S by the usual reduced coproduct recursion.
Write phi(i)=t^d_i i. With m the product, equation (18) is the following
unambiguous recipe (extend linearly and reduce after each product):

    Delta^2(i) = sum A tensor B tensor C;
    R(i tensor j) = sum A T_B(S phi(C)) T_B(phi(j)) tensor B.

This is the left representation operator, not a universal element of a
Drinfeld double and not the nine-by-nine generator braiding. Its entries
here actually lie in Z[t], of degree at most four. Its determinant is
t^288. With condensed columns ordered lexicographically, the construction
has 477 nonzero matrix entries. It corrects two repeated labels in the
printed appendix (read the first of the two labels (3,5) as (3,4), and the
early (3,8) as (3,7)); in the column (3,4) the term multiplying t^2 is
b_(5,3), not b_(5,4). These corrections restore the grading. The
coefficient of t^2 on b_(11,0) in R(b_(11,0)) is 4, so the prose bound
of 3 on coefficients is not literal. The polynomial identity test below
checks the operator from the formula, not an assumption that the typeset
table is already exact.

## The two families

Let D_w act by w^d on degree d, and P denote the ordinary ungraded flip.
The first family is

    S(w) = (I tensor D_w) R (I tensor D_w)^(-1),     w=1+u.

On n sites this conjugates *every* braid generator by
I tensor D_w tensor ... tensor D_w^(n-1); the common powers at adjacent
sites cancel because R preserves total degree. This proves the full braid
identity, and also explains why this example is not a new braid
representation up to arbitrary representation isomorphism.
Its tangent Z is [I tensor d,R]. A linear functional testing the narrower
gauge is the derivative of tr(P S(w)): at w=1 it is 24(1-t^4).
Indeed the summand for column ij is (d_i-d_j) R_(ji,ij). Common changes of
basis preserve this trace. Ordinary spectra are fixed by S(w); over the
formal neighborhood the distinct base eigenvalues 1 and -t force the
scalar and substitution to be unchanged (1 and -t are simple as distinct
roots, not of multiplicity one). Equivalently the finite tangent-rank
test below treats both nuisance directions without choosing eigenvalues.

For the other family write

    F(t,x,y,z) = R(t) + C(t,x,y,z).

The coefficient table at the end is part of the formula for C. It defines
an integer polynomial family, degree at most four both in t and in the
combined new variables. Each term of parameter degree k increases total
word length by 2k. In particular C is strictly triangular in the total
grading, so the full characteristic polynomial is unchanged, not merely
its value to first order. Three independent first derivatives X,Y,Z' at
the origin are detected on the vacuum column: the coefficients of
a tensor a, b tensor b, c tensor c on input 1 tensor 1 are respectively
(1+t)x,(1+t)y,(1+t)z to first order. None of these three coefficients is
produced by a gauge commutator. In fact the only relevant one-site gauge
entries from 1 take values in degree two, of nonidentity group degree.
Neither these entries nor their R-images can have identity total group
degree; a tensor of a letter with itself does. Scalar change,
reparametrization and the staggered tangent give zero on these coordinates.
This proves nontriviality for every nonzero positive tangent without
assuming that spectral invariants detect extension data.

Here are relatively small integer tests of the nonlinear identities.
Order tensor basis states lexicographically. On a triple, multiply the
sparse column expansions in the orders 010 and 101, where 0 acts on the
first pair. For any fixed input and output, the threefold product has
t-degree at most 12 and parameter degree k given by half the total-degree
shift, at most 6. Set x=1 (homogenization recovers it), t=B, y=B^13,
z=B^91 with B=2^23. The exponents of t,y,z have disjoint mixed-radix
slots. The largest column sum of absolute coefficients of F is 127.
Thus every coefficient of the discrepancy has absolute value at most
2*127^3 < B. Evaluation at this one integer tuple is injective for
testing zero on this bounded set: look at the lowest nonzero digit modulo
B. All 1728 discrepancy columns are zero. This proves the polynomial
identity, including the base equation, not just a numerical instance.

## Tangents: upper and lower bounds which meet

Use additive tangent M; multiplying instead by an unknown on the right
of invertible R is an isomorphic parametrization. Linearize the triple
products by inserting M in each of the three positions on each side.
Columns of the resulting Jacobian use the number

    j = 144 (12 i + h) + 12 a + b

for the variable on input ih, output ab. A row is indexed by an ordered
input/output pair of triples, encoded 1728 I+O, where a triple itself has
base-12 encoding. All 20736 columns are retained. The result by weight is:

    degree | columns | nullity | gauge | scalar/parameter | new
      -8        1          0       0          0              0
      -7       12          0       0          0              0
      -6       70          0       0          0              0
      -5      264          0       0          0              0
      -4      721          1       1          0              0
      -3     1512          6       6          0              0
      -2     2518         17      17          0              0
      -1     3396         30      30          0              0
       0     3748         37      34          2              1
       1     3396         30      30          0              0
       2     2518         20      17          0              3
       3     1512          6       6          0              0
       4      721          1       1          0              0
       5      264          0       0          0              0
       6       70          0       0          0              0
       7       12          0       0          0              0
       8        1          0       0          0              0

Here are reproducible arithmetic specifications of the finite rank
certificate; no search for a generic point or a random projection is
needed. Evaluate at t=2 in F_101. For each braid word 010 or 101 and
each slot, propagate the input through the prefix with R and the output
backwards through the suffix with the transpose. Pair the resulting
states whose spectator indices agree. Their signed coefficient product
goes in the column corresponding to the two active pairs. Sum all six
contributions. Filter rows by their number of nonzero coefficients
modulo 101, in bins (0,1],(1,2],(2,3],(3,4],(4,6],(6,9],(9,16].
Within a bin take increasing 1728 I+O. Reduce each row by previously
normalized rows, always using its least indexed nonzero column. Retain
it exactly when a new pivot is found. The cumulative pivot counts are

    9347, 14437, 17798, 19249, 20311, 20555, 20588.

The retained rows and their leading columns give a 20588-square minor,
nonzero modulo 101 (and identically modulo 103). No separate external
pivot-row file is required: the deterministic row-filter and elimination
rule above defines and reproduces all seven cumulative rank counts
independently, and both standalone Python checkers verify the 20588-square
minor directly. Reordering
the minor columns in pivot-discovery order gives the usual product of
nonzero pivot factors, up to sign (or use elimination directly).
Consequently the nullity is at most 148 over Q(t).

For the opposite bound take the 144 columns
[A tensor I+I tensor A,R] for elementary one-site A. Their rank at the
same specialization is 142: reduce the columns by the same first-pivot
rule. Identity and degree lie in the kernel, so this is also their
generic rank. Append R, dR/dt, the staggered derivative, and the three
positive derivatives in that order. The successive ranks are
143,144,145,146,147,148. These are all actual tangents over Q(t) by the
two family identities. This reverse inequality is essential: a modular
kernel need not lift in general. The block counts follow by tracking
weight during elimination. Thus the displayed commutators, the two
nuisance vectors, and the four indicated derivatives span the *entire*
kernel; the four displayed classes give its quotient basis.

## The mixed obstruction and the formal scheme

Write E(T)=T12 T23 T12 - T23 T12 T23. For input 000 consider the three
output rows (0,1,1),(0,2,2),(0,3,3). In the same finite-field
specialization each of the three rows of DE_R is identically zero
(before elimination). In these rows the mixed term of E(R+sZ+hX_l) at
bidegree (1,1) is 6 delta_(il) modulo 101, using the above positive
normalization, not 1/(1+t) times it. This is obtained by placing Z,X_l,R
in the six possible orders in each product. It is also a short check on
the vacuum: the nonzero positive term has coefficient 1+t and both the
original and staggered maps preserve total length. In particular the
three by three obstruction matrix is invertible. Adding arbitrary
second-order corrections cannot cancel it. For the generic-fiber version
one must take account of elimination, as follows.

Choose 142 one-site gauge parameters selected from the above rank test,
a scalar and a t-parameter, and the four branch coordinates. Choose the
20588 pivot-column coordinate vectors as complementary directions N.
These choices split the ambient formal affine space: compose the common
change of basis near I and scalar near 1 with

    S(t+h,1+u) + F(t+h,x,y,z) - R(t+h) + N.

Its differential is an isomorphism by the two rank bounds and the
nonzero minor. Apply the formal inverse function theorem; one can
equivalently solve coefficient by coefficient. Impose the selected minor
rows of E first, uniquely solving for N in the other coordinates. Along
either u=0 or x=y=z=0 the solution N is identically zero, because the
two displayed families are genuine solutions even in the presence of
gauge, scalar and t parameters. Thus every remaining equation lies in

    (u) intersect (x,y,z) = u(x,y,z).

Write the three vacuum equations after elimination as u times a
three-by-three matrix of power series times (x,y,z)^T. Its constant
determinant is nonzero over K: in fact, over Z[t] (not merely modulo 101),
all three vacuum rows of DE_R vanish identically across all 20736 columns
and the raw mixed quadratic 3x3 matrix equals 2(1+t)I (proved by exact
interpolation across 13 integer values of t, giving 6I at t=2), while the
selected pivot matrix stays invertible at t=2 modulo 101 and modulo 103.
Thus correction through N contributes zero to the mixed coefficient and
the 3x3 power-series matrix is invertible in the complete local ring.
These three equations generate the whole displayed ideal (ux,uy,uz); no
higher hidden obstruction remains. This proves the claimed transverse
normal form with 144 additional smooth directions. Note that the dichotomy
'u=0 or (x,y,z)=0' applies to formal arcs over a domain K[[s]], not to
points over a nonreduced test algebra such as K[eps]/(eps^2) where
u=x=eps, y=z=0 solves (ux,uy,uz)=0. The residual stabilizer is not free;
no assertion that this slice parametrizes distinct coarse isomorphism
classes point by point is needed.

## Symmetries and knot-theoretic scope

Both branches preserve total S3 group degree. The first also preserves
integer degree and commutes with simultaneous S3. In the positive branch
not every tangent is S3 invariant: on the vacuum S3 permutes the three
diagonal-letter coordinates. Its invariant line is x=y=z; the displayed
family on this diagonal is equivariant (check the two letter
transpositions; the sign on homogeneous words cancels for even shifts).
Equivariance on tangents commutes with taking the quotient, by averaging
gauge representatives in characteristic zero. Thus S3-equivariance alone
leaves the staggered class and the diagonal positive class; requiring
integer degree as well leaves only the former. The two cannot be mixed
in an unobstructed tangent. No grading restriction was used to discard
columns in the full-space rank bound.

There is a common explicit enhancement, rather than just invertible braid
operators. Put mu(w_i)=(-1)^d_i w_i. For both families T, mu tensor mu
commutes with T and

    Tr_2(T (I tensor mu)) = I,
    Tr_2(T^(-1) (I tensor mu)) = t^(-4) I.

In the convention with constants alpha beta and beta/alpha these permit
alpha=t^2, beta=t^(-2). For S this follows by partial trace cyclicity
from the base case. For F set

    f(s)=(s-1)(s+t)(s+t^3)(s-t^4)(s^2-t^2 s+t^4).

A finite identity is f(F)=0. Since f(0)=t^12, the polynomial
-(f(s)-f(0))/s divided by t^12 gives F^(-1) at s=F. The column identity
and both traces can be checked as above with B=2^55, t=B, x=1, y=B^37,
z=B^185. Degree in t is <=36, degree in either y or z <=4 (a pair has
maximal total length eight). Taking the partial trace does not change
the determining degree shift. An absolute coefficient-sum bound is
12*3*130^6 for the partial traces and smaller for the untraced
annihilator, by the column-sum bound and convolution. This fits in the
chosen base even for signed differences. Consequently these are exact
identities. All exhibited tangent classes that integrate admit enhanced
representatives. We are not classifying independent changes of a freely
varying enhancement on a fixed matrix.

Finally the staggered family conjugates the n-site representation by an
operator commuting with mu on each site. The positive family and its
inverse are filtered operators with original diagonal blocks. Products
retain those blocks. Hence for both families every ordinary trace of a
braid weighted by mu^tensor n is unchanged. In particular the finite
rank calculation alone cannot establish a stronger knot invariant.
These statements about the ordinary trace are not an identification of
that trace with the authors' reduced long-knot construction. No new
reduced FK3 polynomial is claimed.

**Source.** S. Garoufalidis and S. Y. Li, *The FK3 knot polynomial*,
arXiv:2609.01506v1, Sections 2, 4.1, 5.1 and Appendix A,
https://arxiv.org/abs/2609.01506v1 . For the general construction:
S. Garoufalidis and R. Kashaev, *Multivariable knot polynomials from
braided Hopf algebras with automorphisms*, Publ. RIMS 62 (2026), 75-114,
Theorems 3.5-3.6. For prior deformation frameworks and related algebra deformations, see
M. Eisermann, Yang-Baxter deformations of quandles and racks,
arXiv:math/0409202 (Definition 6); N. Andruskiewitsch and M. Grana,
From racks to pointed Hopf algebras, arXiv:math/0202084 (Definition 5.10);
I. Heckenberger and L. Vendramin, PBW deformations of a Fomin-Kirillov
algebra and other examples, arXiv:1703.10632, Algebr. Represent. Theory 22
(2019), 1513-1532; and E. Meir, Geometric perspective on Nichols algebras,
Math. Z. 295 (2020), 699-739, doi:10.1007/s00209-019-02326-5. Our
terminology concerns homogeneous one-site gauge modulo scale and t-shift,
not arbitrary tensor-category twisting or filtered PBW algebra deformation.

## Coefficient table of the positive family

A row begins with the decimal coordinate j=144(12i+h)+12a+b defined
above. Following the colon, each group is e/n, where e is the four-digit
string kabc and n its signed integer coefficient: add n*t^k*x^a*y^b*z^c
to that entry of R. Missing entries, including missing monomials in
listed entries, have coefficient zero in C. This is a formula with
ordinary integer coefficients; it requires no interpolation or choice
of nullspace basis.

    13: 0100/1 1100/1
    26: 0010/1 1010/1
    32: 0011/-1 0101/1 1011/-1 1101/1
    39: 0001/1 1001/1
    45: 0011/1 0110/-1 1011/1 1110/-1
    53: 0011/-1 0110/1 1011/-2 1110/1 2011/-1
    54: 0101/-1 1011/-1 1101/-1 1110/1 2011/-1 2110/1
    64: 0011/-1 0110/1 1011/-1 1101/-1 1110/1 2101/-1
    67: 0011/-1 1011/-2 1110/1 2011/-1 2110/1
    76: 0101/-1 1101/-1
    79: 0101/-1 1101/-1 1110/1 2110/1
    89: 0011/-1 1011/-2 1101/1 2011/-1 2101/1
    90: 0101/-1 1011/-1 1110/1 2011/-1 2101/1 2110/1
    98: 0110/-1 1101/1 2101/1 3110/-1
    104: 0111/1 1111/1 1210/-1 2111/1 2210/-1 3111/1
    111: 0101/1 1110/-1 2110/-1 3101/1
    117: 0111/1 1111/1 1201/-1 2111/1 2201/-1 3111/1
    121: 0011/1 0101/-1 0110/-1 1011/1 2011/1 3011/1 3101/-1 3110/-1
    130: 0111/1 1012/1 1021/1 1102/-1 1120/-1 2012/1 2021/1 2102/-1 2120/-1 3111/1
    132: 1011/1 1101/-2 1110/-2 2011/1 2101/-1 2110/-1 3011/1 4011/1 4101/-1 4110/-1
    143: 0211/-1 1112/-1 1121/-1 1202/1 1211/-1 1220/1 2112/-2 2121/-2 2202/2 2220/2 3112/-1 3121/-1 3202/1 3211/-1 3220/1 4211/-1
    207: 1001/1 2001/1
    213: 1011/1 1110/-1 2011/1 2110/-1
    219: 1001/1 2001/1
    225: 1011/1 1110/-1 2011/1 2110/-1
    230: 1010/-1 2010/-1
    236: 1011/1 1101/-1 2011/1 2101/-1
    245: 1011/-1 1110/1 2011/-2 2110/1 3011/-1
    246: 1101/-1 2011/-1 2101/-1 2110/1 3011/-1 3110/1
    256: 1011/-1 1101/1 1110/1 2011/-1 2110/1 3101/-1
    259: 1011/-1 1101/1 2011/-2 2101/1 3011/-1
    277: 1011/1 1101/-1 1110/-1 2011/1 3011/1 4011/1 4101/-1 4110/-1
    286: 1111/1 2012/1 2021/1 2102/-1 2120/-1 3012/1 3021/1 3102/-1 3120/-1 4111/1
    339: 1001/1 2001/1
    345: 1011/1 1110/-1 2011/1 2110/-1
    361: 1100/-1 2100/-1
    375: 1001/1 2001/1
    381: 1011/1 1110/-1 2011/1 2110/-1
    401: 1110/1 2101/-1 2110/1 3101/-1
    402: 2101/-1 3101/-1
    412: 1011/-1 1110/1 2011/-1 2101/-1 2110/1 3101/-1
    415: 1011/-1 2011/-2 2110/1 3011/-1 3110/1
    422: 1110/-1 2101/1 3101/1 4110/-1
    428: 1111/1 2111/1 2210/-1 3111/1 3210/-1 4111/1
    481: 1100/-1 2100/-1
    494: 1010/-1 2010/-1
    500: 1011/1 1101/-1 2011/1 2101/-1
    532: 1101/1 2101/1
    535: 1101/1 2101/1 2110/-1 3110/-1
    557: 1011/1 2011/2 2101/-1 3011/1 3101/-1
    558: 1101/1 2011/1 2110/-1 3011/1 3101/-1 3110/-1
    567: 1101/-1 2110/1 3110/1 4101/-1
    573: 1111/-1 2111/-1 2201/1 3111/-1 3201/1 4111/-1
    675: 2001/1 3001/1
    681: 2011/1 2110/-1 3011/1 3110/-1
    698: 2010/-1 3010/-1
    704: 2011/1 2101/-1 3011/1 3101/-1
    712: 2011/-1 2101/1 2110/1 3011/-1 3110/1 4101/-1
    715: 2011/-1 2101/1 3011/-2 3101/1 4011/-1
    817: 2100/-1 3100/-1
    843: 2001/1 3001/1
    849: 2011/1 2110/-1 3011/1 3110/-1
    857: 2110/1 3101/-1 3110/1 4101/-1
    858: 3101/-1 4101/-1
    974: 2010/-1 3010/-1
    980: 2011/1 2101/-1 3011/1 3101/-1
    987: 2001/-1 3001/-1
    993: 2011/-1 2110/1 3011/-1 3110/1
    1001: 2011/1 2110/-1 3011/2 3110/-1 4011/1
    1002: 2101/1 3011/1 3101/1 3110/-1 4011/1 4110/-1
    1107: 2001/-1 3001/-1
    1113: 2011/-1 2110/1 3011/-1 3110/1
    1117: 2100/-1 3100/-1
    1144: 2011/1 2110/-1 3011/1 3101/1 3110/-1 4101/1
    1147: 2011/1 3011/2 3110/-1 4011/1 4110/-1
    1286: 3010/-1 4010/-1
    1292: 3011/1 3101/-1 4011/1 4101/-1
    1431: 3001/1 4001/1
    1437: 3011/1 3110/-1 4011/1 4110/-1
    1573: 3100/-1 4100/-1
    1757: 0010/1 1001/-1
    1758: 1001/-1
    1768: 0001/-1
    1771: 0001/-1 1010/1
    1778: 1001/1 1010/1 2010/-1
    1784: 0101/1 1110/-1 2011/1
    1791: 0001/1 1001/-1 1010/-1
    1797: 0011/1 1101/-1 2110/1
    1803: 0001/1 2001/-1
    1809: 0011/1 0110/-1 2011/-1 2110/1
    1814: 0010/-1 1001/1 1010/1
    1820: 0011/1 1110/-1 2101/1
    1829: 0011/-1 1011/-1 1101/1 2011/1 2110/-1 3011/1
    1830: 0101/-1 1011/-1 1101/1 1110/1 2101/1 3011/1 3110/-1
    1840: 0011/-1 0110/1 1101/-1 2011/1 2101/-1 2110/-1 3101/1
    1843: 0011/-1 1011/-1 1110/1 2011/1 2101/-1 3011/1
    1848: 1001/-1 1010/-1 2001/1 2010/1
    1859: 0111/-1 1012/-1 1021/-1 1102/1 1120/1 2012/-1 2021/-1 2102/1 2120/1 3111/-1
    1861: 0011/1 0101/-1 0110/-1 1011/1 2011/1 2101/-1 2110/-1 3011/1 3101/-2 3110/-2
    1870: 0111/1 1012/1 1021/1 1102/-1 1111/-1 1120/-1 3012/-1 3021/-1 3102/1 3111/1 3120/1 4111/-1
    1936: 1001/1
    1939: 1001/1 2010/-1
    1948: 1001/1
    1951: 1001/1 2010/-1
    1961: 1010/1 2001/-1
    1962: 2001/-1
    1970: 2001/-1 2010/-1 3010/1
    1976: 1101/-1 2110/1 3011/-1
    1983: 2001/1 2010/1 3001/-1
    1989: 1110/-1 2101/1 3011/-1
    2004: 2001/1 2010/1 3001/-1 3010/-1
    2015: 1111/1 2012/1 2021/1 2102/-1 2120/-1 3012/1 3021/1 3102/-1 3120/-1 4111/1
    2081: 1010/1 2001/-1
    2082: 2001/-1
    2115: 1001/1 3001/-1
    2121: 1011/1 1110/-1 3011/-1 3110/1
    2138: 1010/-1 2001/1 2010/1
    2144: 1011/1 2110/-1 3101/1
    2152: 1011/-1 1110/1 2101/-1 3011/1 3101/-1 3110/-1 4101/1
    2155: 1011/-1 2011/-1 2110/1 3011/1 3101/-1 4011/1
    2212: 1001/1
    2215: 1001/1 2010/-1
    2248: 1001/1
    2251: 1001/1 2010/-1
    2270: 1010/-1 3010/1
    2276: 1011/1 1101/-1 3011/-1 3101/1
    2283: 1001/-1 2001/1 2010/1
    2289: 1011/-1 2101/1 3110/-1
    2297: 1011/1 2011/1 2101/-1 3011/-1 3110/1 4011/-1
    2298: 1101/1 2011/1 2101/-1 2110/-1 3101/-1 4011/-1 4110/1
    2417: 2010/-1 3001/1
    2418: 3001/1
    2428: 2001/1
    2431: 2001/1 3010/-1
    2438: 3001/-1 3010/-1 4010/1
    2444: 2101/-1 3110/1 4011/-1
    2573: 2010/1 3001/-1
    2574: 3001/-1
    2583: 2001/1 4001/-1
    2589: 2011/1 2110/-1 4011/-1 4110/1
    2692: 2001/-1
    2695: 2001/-1 3010/1
    2717: 2010/-1 3001/1
    2718: 3001/1
    2727: 3001/-1 3010/-1 4001/1
    2733: 2110/1 3101/-1 4011/1
    2849: 2010/1 3001/-1
    2850: 3001/-1
    2870: 2010/-1 3001/1 3010/1
    2876: 2011/1 3110/-1 4101/1
    3016: 3001/-1
    3019: 3001/-1 4010/1
    3161: 3010/-1 4001/1
    3162: 4001/1
    3472: 0100/1 1001/-1
    3475: 1001/-1
    3491: 0011/1 0101/-1 1011/1 1101/-1
    3497: 0001/-1
    3498: 0001/-1 1100/1
    3507: 0001/1 1001/-1 1100/-1
    3513: 0101/1 1011/-1 2110/1
    3517: 1001/1 1100/1 2100/-1
    3526: 0011/1 1110/-1 2101/1
    3529: 0100/-1 1001/1 1100/1
    3538: 0101/1 1110/-1 2011/1
    3543: 0001/1 2001/-1
    3549: 0101/1 0110/-1 2101/-1 2110/1
    3552: 1001/-1 1100/-1 2001/1 2100/1
    3563: 0111/-1 1111/-1 1210/1 2111/-1 2210/1 3111/-1
    3569: 0101/-1 0110/1 1011/-1 2011/-1 2101/1 2110/-1 3011/1
    3570: 0101/-1 1101/-1 1110/1 2011/-1 2101/1 3101/1
    3580: 0101/-1 1011/1 1101/-1 2101/1 2110/-1 3101/1
    3583: 0011/-1 1011/1 1101/-1 1110/1 2011/1 3101/1 3110/-1
    3590: 0110/-1 1011/2 1101/-1 2011/1 2101/-1 2110/-1 3101/-1 3110/-2 4011/1 4101/-1
    3596: 0111/1 1012/-1 1102/1 1111/-1 1201/1 1210/-1 3012/1 3102/-1 3111/1 3201/-1 3210/1 4111/-1
    3652: 1100/1 2001/-1
    3655: 2001/-1
    3671: 1011/1 1101/-1 2011/1 2101/-1
    3697: 1100/-1 2001/1 2100/1
    3706: 1101/1 2110/-1 3011/1
    3723: 1001/1 3001/-1
    3729: 1101/1 1110/-1 3101/-1 3110/1
    3737: 1101/-1 1110/1 2011/-1 3011/-1 3101/1 3110/-1 4011/1
    3738: 1101/-1 2101/-1 2110/1 3011/-1 3101/1 4101/1
    3797: 1001/1
    3798: 1001/1 2100/-1
    3820: 1100/1 2001/-1
    3823: 2001/-1
    3833: 1001/1
    3834: 1001/1 2100/-1
    3855: 2001/1 2100/1 3001/-1
    3861: 1110/-1 2011/1 3101/-1
    3865: 2001/-1 2100/-1 3100/1
    3874: 1011/-1 2110/1 3101/-1
    3876: 2001/1 2100/1 3001/-1 3100/-1
    3887: 1111/1 2111/1 2210/-1 3111/1 3210/-1 4111/1
    3953: 1001/1
    3954: 1001/1 2100/-1
    3965: 1001/1
    3966: 1001/1 2100/-1
    3983: 1011/1 1101/-1 2011/1 2101/-1
    3987: 1001/-1 2001/1 2100/1
    3993: 1101/-1 2011/1 3110/-1
    3997: 1100/-1 3100/1
    4006: 1011/-1 1101/1 3011/1 3101/-1
    4024: 1101/1 2011/-1 2101/1 3101/-1 3110/1 4101/-1
    4027: 1011/1 2011/-1 2101/1 2110/-1 3011/-1 4101/-1 4110/1
    4132: 2100/1 3001/-1
    4135: 3001/-1
    4151: 2011/1 2101/-1 3011/1 3101/-1
    4167: 2001/1 4001/-1
    4173: 2101/1 2110/-1 4101/-1 4110/1
    4277: 2001/1
    4278: 2001/1 3100/-1
    4288: 2100/-1 3001/1
    4291: 3001/1
    4309: 3001/-1 3100/-1 4100/1
    4318: 2011/-1 3110/1 4101/-1
    4432: 2100/1 3001/-1
    4435: 3001/-1
    4451: 2011/1 2101/-1 3011/1 3101/-1
    4453: 2100/-1 3001/1 3100/1
    4462: 2101/1 3110/-1 4011/1
    4564: 2100/-1 3001/1
    4567: 3001/1
    4589: 2001/-1
    4590: 2001/-1 3100/1
    4599: 3001/-1 3100/-1 4001/1
    4605: 2110/1 3011/-1 4101/1
    4751: 3011/1 3101/-1 4011/1 4101/-1
    4888: 3100/-1 4001/1
    4891: 4001/1
    5033: 3001/-1
    5034: 3001/-1 4100/1
    5201: 1010/1
    5202: 0100/1
    5212: 1100/1
    5215: 0010/1
    5231: 0011/1 0110/-1 1011/1 1110/-1
    5233: 0100/-1 2100/1
    5242: 0011/-1 0110/1 2011/1 2110/-1
    5246: 0010/-1 2010/1
    5252: 0101/-1 0110/1 2101/1 2110/-1
    5258: 1010/-1 1100/-1 2010/1
    5264: 0101/-1 1011/1 2110/-1
    5269: 1010/-1 1100/-1 2100/1
    5278: 0011/-1 1101/1 2110/-1
    5284: 0101/1 1011/-1 1101/-1 1110/1 2101/-1 3011/1 3110/-1
    5287: 0101/1 0110/-1 1011/-1 2011/-1 2101/-1 2110/1 3011/1
    5292: 1010/1 1100/1 2010/-1 2100/-1
    5303: 0111/1 1111/1 1201/-1 2111/1 2201/-1 3111/1
    5309: 0011/1 1011/-1 1101/-1 1110/1 2011/-1 3101/1 3110/-1
    5310: 0011/1 0110/-1 1101/-1 2011/-1 2101/-1 2110/1 3101/1
    5319: 0101/-1 1011/2 1110/-1 2011/1 2101/-1 2110/-1 3101/-2 3110/-1 4011/1 4110/-1
    5325: 0111/-1 1021/1 1111/1 1120/-1 1201/1 1210/-1 3021/-1 3111/-1 3120/1 3201/-1 3210/1 4111/1
    5387: 1011/-1 1110/1 2011/-1 2110/1
    5405: 2010/1
    5406: 1100/1
    5423: 1011/-1 1110/1 2011/-1 2110/1
    5437: 1100/1 2010/-1 2100/-1
    5446: 1110/-1 2101/1 3011/-1
    5450: 1010/1 3010/-1
    5456: 1101/1 1110/-1 3101/-1 3110/1
    5464: 1101/-1 2011/1 2101/1 2110/-1 3101/1 4011/-1 4110/1
    5467: 1101/-1 1110/1 2011/1 3011/1 3101/1 3110/-1 4011/-1
    5543: 1011/-1 1110/1 2011/-1 2110/1
    5555: 1011/-1 1110/1 2011/-1 2110/1
    5560: 2100/1
    5563: 1010/1
    5569: 1100/1 3100/-1
    5578: 1011/1 1110/-1 3011/-1 3110/1
    5582: 1010/1 2010/-1 2100/-1
    5588: 1110/-1 2011/1 3101/-1
    5609: 1011/-1 2011/1 2101/1 2110/-1 3011/1 4101/-1 4110/1
    5610: 1011/-1 1110/1 2101/1 3011/1 3101/1 3110/-1 4101/-1
    5669: 2010/1
    5670: 1100/1
    5680: 2100/1
    5683: 1010/1
    5714: 2010/-1 2100/-1 3010/1
    5720: 1101/-1 2011/1 3110/-1
    5737: 2010/-1 2100/-1 3100/1
    5746: 1011/-1 2101/1 3110/-1
    5748: 2010/1 2100/1 3010/-1 3100/-1
    5759: 1111/1 2111/1 2201/-1 3111/1 3201/-1 4111/1
    5861: 3010/-1
    5862: 2100/-1
    5891: 2011/1 2110/-1 3011/1 3110/-1
    5893: 2100/-1 3010/1 3100/1
    5902: 2110/1 3101/-1 4011/1
    6011: 2011/1 2110/-1 3011/1 3110/-1
    6028: 3100/-1
    6031: 2010/-1
    6038: 2010/-1 3010/1 3100/1
    6044: 2110/1 3011/-1 4101/1
    6155: 2011/-1 2110/1 3011/-1 3110/1
    6161: 3010/-1
    6162: 2100/-1
    6182: 2010/1 4010/-1
    6188: 2101/1 2110/-1 4101/-1 4110/1
    6304: 3100/-1
    6307: 2010/-1
    6323: 2011/-1 2110/1 3011/-1 3110/1
    6325: 2100/1 4100/-1
    6334: 2011/1 2110/-1 4011/-1 4110/1
    6473: 4010/1
    6474: 3100/1
    6623: 3011/-1 3110/1 4011/-1 4110/1
    6760: 4100/1
    6763: 3010/1
    6932: 1001/1
    6945: 0010/1
    6958: 0001/1 1010/-1
    6971: 0101/-1 1101/-1 1110/1 2110/1
    6977: 0001/-1 0010/1 2001/1 2010/-1
    6978: 0001/-1 1001/-1 1010/1 2001/1
    6989: 0001/-1 2001/1
    6990: 0001/-1 1001/-1 1100/1 2001/1
    7007: 0011/-1 1011/-2 1110/1 2011/-1 2110/1
    7011: 0001/1 2001/-1 3001/1
    7017: 0101/1 0110/-1 1011/-1 2011/-1 2101/-1 2110/1 3011/1
    7021: 1100/1 2100/-1
    7030: 0011/1 1011/1 1110/-1 2011/-1 2101/1 3011/-1
    7034: 0010/-1 1010/1 3010/-1
    7040: 0011/1 1011/-1 1101/1 1110/-1 2011/-1 3101/-1 3110/1
    7048: 0101/-1 1011/2 1101/-2 1110/-1 2011/2 2110/-2 3110/-1 4101/-1
    7051: 0011/-1 1101/-1 1110/1 2011/2 3101/1 3110/-1 4011/-1
    7114: 1001/1 2010/-1
    7136: 2001/-1
    7150: 1001/1 2010/-1
    7175: 1011/1 1101/-1 2011/2 2101/-1 3011/1
    7181: 1001/-1 1010/1 3001/1 3010/-1
    7182: 1001/-1 2001/-1 2010/1 3001/1
    7191: 1001/1 3001/-1 4001/1
    7197: 1101/1 1110/-1 2011/-1 3011/-1 3101/-1 3110/1 4011/1
    7256: 2001/-1
    7269: 1010/-1
    7301: 1001/1 3001/-1
    7302: 1001/1 2001/1 2100/-1 3001/-1
    7331: 1011/1 2011/2 2110/-1 3011/1 3110/-1
    7333: 2100/-1 3100/1
    7342: 1011/-1 2011/-1 2110/1 3011/1 3101/-1 4011/1
    7414: 1001/1 2010/-1
    7426: 1001/1 2010/-1
    7437: 1010/-1
    7451: 1101/-1 2101/-1 2110/1 3110/1
    7457: 1010/1 3010/-1
    7458: 2010/1 2100/-1
    7478: 1010/-1 2010/1 4010/-1
    7484: 1011/1 2011/-1 2101/1 2110/-1 3011/-1 4101/-1 4110/1
    7594: 2001/-1 3010/1
    7604: 3001/-1
    7625: 2001/1 2010/-1 4001/-1 4010/1
    7626: 2001/1 3001/1 3010/-1 4001/-1
    7736: 3001/1
    7749: 2010/1
    7775: 2011/-1 3011/-2 3110/1 4011/-1 4110/1
    7880: 3001/-1
    7906: 2001/1 3010/-1
    7919: 2011/1 2101/-1 3011/2 3101/-1 4011/1
    8036: 3001/1
    8049: 2010/1
    8057: 2001/-1 4001/1
    8058: 2001/-1 3001/-1 3100/1 4001/1
    8206: 3001/-1 4010/1
    8348: 4001/1
    8493: 3010/-1
    8661: 0100/1
    8674: 1001/1
    8684: 0001/1 1100/-1
    8692: 0001/-1 0100/1 2001/1 2100/-1
    8695: 0001/-1 1001/-1 1100/1 2001/1
    8711: 0101/-1 1011/-1 1110/1 2011/-1 2101/1 2110/1
    8723: 0101/-1 1011/-1 1101/-1 1110/1 2011/-1 2110/1
    8728: 0001/-1 2001/1
    8731: 0001/-1 1001/-1 1010/1 2001/1
    8737: 0100/-1 1100/1 3100/-1
    8746: 0101/1 1011/1 1101/-1 1110/-1 2101/-1 3011/-1 3110/1
    8750: 1010/1 2010/-1
    8756: 0101/1 1101/1 1110/-1 2011/1 2101/-1 3101/-1
    8763: 0001/1 2001/-1 3001/1
    8769: 0011/1 0110/-1 1101/-1 2011/-1 2101/-1 2110/1 3101/1
    8777: 0101/-1 1110/-1 2011/2 2110/-2 3011/2 3101/-2 3110/-1 4101/-1
    8778: 0101/-1 1011/-1 1110/1 2101/2 3011/1 3110/-1 4101/-1
    8841: 1100/-1
    8854: 2001/-1
    8891: 1101/1 2011/1 2101/1 2110/-1 3011/1 3110/-1
    8908: 1001/1 3001/-1
    8911: 1001/1 2001/1 2010/-1 3001/-1
    8918: 2010/-1 3010/1
    8924: 1101/-1 2101/-1 2110/1 3011/-1 3101/1 4101/1
    8996: 1001/1 2100/-1
    9008: 1001/1 2100/-1
    9022: 2001/-1
    9028: 1001/-1 1100/1 3001/1 3100/-1
    9031: 1001/-1 2001/-1 2100/1 3001/1
    9047: 2101/1 3101/1
    9063: 1001/1 3001/-1 4001/1
    9069: 1011/1 1110/-1 2101/-1 3011/-1 3101/-1 3110/1 4101/1
    9128: 1001/1 2100/-1
    9153: 1100/-1
    9164: 1001/1 2100/-1
    9184: 1100/1 3100/-1
    9187: 2010/-1 2100/1
    9203: 1101/-1 2011/-1 2110/1 3011/-1 3101/1 3110/1
    9205: 1100/-1 2100/1 4100/-1
    9214: 1101/1 2011/1 2101/-1 2110/-1 3101/-1 4011/-1 4110/1
    9333: 2100/1
    9346: 3001/1
    9359: 2101/-1 3011/-1 3101/-1 3110/1 4011/-1 4110/1
    9478: 3001/-1
    9488: 2001/-1 3100/1
    9496: 2001/1 2100/-1 4001/-1 4100/1
    9499: 2001/1 3001/1 3100/-1 4001/-1
    9609: 2100/1
    9622: 3001/1
    9640: 2001/-1 4001/1
    9643: 2001/-1 3001/-1 3010/1 4001/1
    9752: 2001/1 3100/-1
    9778: 3001/-1
    9791: 3101/1 4101/1
    9933: 3100/-1
    10078: 4001/1
    10220: 3001/-1 4100/1
    10389: 1010/-1
    10402: 0010/1 1001/-1
    10412: 0001/-1
    10420: 0001/1 1001/-1 1100/1 2001/-1
    10423: 0001/1 2001/-1
    10439: 0011/1 1011/2 1101/-1 2011/1 2101/-1
    10451: 0011/1 0110/-1 1011/2 1110/-1 2011/1
    10456: 0001/1 1001/-1 1010/1 2001/-1
    10459: 0001/1 0010/-1 2001/-1 2010/1
    10465: 1100/-1 2100/1
    10474: 0011/-1 1011/-1 1101/1 2011/1 2110/-1 3011/1
    10478: 0010/-1 2010/1 3010/-1
    10484: 0101/-1 0110/1 1011/-1 2011/-1 2101/1 2110/-1 3011/1
    10491: 0001/-1 1001/1 3001/-1
    10497: 0011/-1 1011/1 1101/1 1110/-1 2011/1 3101/-1 3110/1
    10505: 0011/1 1101/-1 1110/1 2011/-2 3101/1 3110/-1 4011/1
    10506: 0011/1 0110/-1 1011/2 1101/-2 1110/-1 2101/-2 3110/-1 4011/1 4110/-1
    10569: 2010/1
    10582: 1010/-1 2001/1
    10619: 1011/-1 1110/1 2011/-2 2110/1 3011/-1
    10636: 1001/-1 2001/1 2010/-1 3001/1
    10639: 1001/-1 1010/1 3001/1 3010/-1
    10646: 1010/1 3010/-1 4010/1
    10652: 1101/1 1110/-1 2011/1 3011/1 3101/-1 3110/1 4011/-1
    10724: 1001/-1
    10736: 1001/-1
    10750: 1010/-1 2001/1
    10756: 1001/1 2001/-1 2100/1 3001/-1
    10759: 1001/1 3001/-1
    10775: 1110/1 2101/-1 2110/1 3101/-1
    10791: 1001/-1 2001/1 4001/-1
    10797: 1011/-1 2011/1 2101/1 2110/-1 3011/1 4101/-1 4110/1
    10856: 1001/-1
    10881: 2010/1
    10892: 1001/-1
    10912: 2010/-1 2100/1
    10915: 1010/1 3010/-1
    10931: 1011/1 2011/2 2101/-1 3011/1 3101/-1
    10933: 2100/-1 3100/1
    10942: 1011/-1 2011/-1 2101/1 3011/1 3110/-1 4011/1
    11061: 3010/-1
    11074: 2010/1 3001/-1
    11087: 2011/1 2110/-1 3011/2 3110/-1 4011/1
    11206: 2010/-1 3001/1
    11216: 2001/1
    11224: 2001/-1 3001/1 3100/-1 4001/1
    11227: 2001/-1 4001/1
    11337: 3010/-1
    11350: 2010/1 3001/-1
    11368: 2001/1 3001/-1 3010/1 4001/-1
    11371: 2001/1 2010/-1 4001/-1 4010/1
    11480: 2001/-1
    11506: 2010/-1 3001/1
    11519: 2110/1 3101/-1 3110/1 4101/-1
    11661: 4010/1
    11806: 3010/1 4001/-1
    11948: 3001/1
    12116: 0100/1 1001/-1
    12129: 1100/-1
    12142: 0001/-1
    12155: 0101/1 1101/1
    12161: 0001/1 1001/-1 1010/1 2001/-1
    12162: 0001/1 2001/-1
    12173: 0001/1 1001/-1 1100/1 2001/-1
    12174: 0001/1 0100/-1 2001/-1 2100/1
    12191: 0011/1 0110/-1 1011/1 1101/1 1110/-1 2101/1
    12195: 0001/-1 1001/1 3001/-1
    12201: 0101/-1 1011/1 1101/1 1110/-1 2101/1 3011/-1 3110/1
    12205: 0100/-1 2100/1 3100/-1
    12214: 0011/-1 0110/1 1101/-1 2011/1 2101/-1 2110/-1 3101/1
    12218: 1010/-1 2010/1
    12224: 0101/-1 1011/1 1101/-1 2101/1 2110/-1 3101/1
    12232: 0101/1 1011/-1 1110/1 2101/-2 3011/1 3110/-1 4101/1
    12235: 0011/1 0110/-1 1110/-1 2101/-2 3011/2 3101/-2 3110/-1 4011/1 4110/-1
    12298: 1001/-1
    12320: 1100/-1 2001/1
    12334: 1001/-1
    12359: 1011/-1 1101/1 1110/1 2011/-1 2110/1 3101/-1
    12365: 1001/1 2001/-1 2010/1 3001/-1
    12366: 1001/1 3001/-1
    12375: 1001/-1 2001/1 4001/-1
    12381: 1101/-1 2011/1 2101/1 2110/-1 3101/1 4011/-1 4110/1
    12440: 1100/-1 2001/1
    12453: 2100/1
    12485: 1001/-1 2001/1 2100/-1 3001/1
    12486: 1001/-1 1100/1 3001/1 3100/-1
    12515: 1011/-1 1110/1 2011/-1 2101/-1 2110/1 3101/-1
    12517: 1100/1 3100/-1 4100/1
    12526: 1011/1 1110/-1 2101/1 3011/-1 3101/1 3110/1 4101/-1
    12598: 1001/-1
    12610: 1001/-1
    12621: 2100/1
    12635: 1101/1 2101/1
    12641: 2010/1 2100/-1
    12642: 1100/1 3100/-1
    12662: 2010/-1 3010/1
    12668: 1101/-1 2011/1 2101/-1 3101/1 3110/-1 4101/1
    12778: 2001/1
    12788: 2100/-1 3001/1
    12809: 2001/-1 3001/1 3010/-1 4001/1
    12810: 2001/-1 4001/1
    12920: 2100/1 3001/-1
    12933: 3100/-1
    12959: 2011/1 2110/-1 3011/1 3101/1 3110/-1 4101/1
    13064: 2100/-1 3001/1
    13090: 2001/-1
    13103: 2011/-1 2101/1 2110/1 3011/-1 3110/1 4101/-1
    13220: 2100/1 3001/-1
    13233: 3100/-1
    13241: 2001/1 3001/-1 3100/1 4001/-1
    13242: 2001/1 2100/-1 4001/-1 4100/1
    13390: 3001/1
    13532: 3100/1 4001/-1
    13677: 4100/1
    13859: 0010/1 1010/1
    13881: 1010/-1 1100/-1 2010/1
    13894: 0010/1 1001/-1 1010/-1
    13906: 1001/-1 1010/-1 2010/1
    13917: 0010/-1 2010/1
    13931: 0110/-1 1101/1 2101/1 3110/-1
    13937: 0010/1 2010/-1 3010/1
    13938: 1010/1 2010/-1
    13948: 1010/1 2010/-1
    13951: 0010/-1 1010/1 3010/-1
    13958: 0010/-1 1010/1 3010/-1 4010/1
    13964: 0011/1 0101/-1 1101/-1 1110/-2 2011/1 2101/-1 2110/-1 3011/2 3101/-1 4110/-1
    14039: 1010/1 2010/1
    14074: 2001/-1 2010/-1 3010/1
    14097: 1010/-1 3010/1
    14105: 1010/1 3010/-1 4010/1
    14106: 2010/1 3010/-1
    14229: 1010/-1 2010/1 2100/1
    14242: 1010/-1 2001/1 2010/1
    14255: 1110/1 2101/-1 3101/-1 4110/1
    14351: 1010/1 2010/1
    14361: 2010/1 2100/1 3010/-1
    14374: 1010/-1 3010/1
    14392: 2010/-1 3010/1
    14395: 1010/1 2010/-1 4010/1
    14519: 2010/1 3010/1
    14541: 2010/-1 4010/1
    14686: 2010/-1 3001/1 3010/1
    14819: 2010/1 3010/1
    14830: 3001/-1 3010/-1 4010/1
    14973: 2010/1 3010/-1 3100/-1
    15119: 3010/1 4010/1
    15599: 0001/-1 1001/-1
    15610: 0001/1 2001/-1
    15620: 0001/1 2001/-1
    15632: 0001/1 1001/-1 1100/-1
    15646: 0001/1 1001/-1 1010/-1
    15652: 0001/-1 1001/1 3001/-1
    15655: 0001/-1 2001/1 3001/-1
    15671: 0101/-1 1110/1 2110/1 3101/-1
    15677: 0001/-1 1001/1 3001/-1
    15678: 0001/-1 2001/1 3001/-1
    15687: 0001/1 1001/-1 3001/1 4001/-1
    15693: 0011/1 0110/-1 1101/-2 1110/-1 2011/1 2101/-1 2110/-1 3011/2 3110/-1 4101/-1
    15755: 1001/1 2001/1
    15791: 1001/1 2001/1
    15814: 2001/-1 2010/-1 3001/1
    15824: 1001/-1 3001/1
    15832: 1001/1 2001/-1 4001/1
    15835: 1001/1 3001/-1 4001/1
    15911: 1001/1 2001/1
    15923: 1001/1 2001/1
    15946: 1001/-1 3001/1
    15956: 2001/-1 2100/-1 3001/1
    15977: 1001/1 2001/-1 4001/1
    15978: 1001/1 3001/-1 4001/1
    16088: 1001/1 2001/-1 2100/-1
    16114: 1001/1 2001/-1 2010/-1
    16127: 1101/-1 2110/1 3110/1 4101/-1
    16259: 2001/-1 3001/-1
    16270: 3001/1 3010/1 4001/-1
    16379: 2001/-1 3001/-1
    16412: 3001/1 3100/1 4001/-1
    16523: 2001/1 3001/1
    16556: 2001/-1 4001/1
    16691: 2001/1 3001/1
    16702: 2001/-1 4001/1
    16991: 3001/1 4001/1
    17303: 0100/1 1100/1
    17336: 0100/1 1001/-1 1100/-1
    17349: 1010/-1 1100/-1 2100/1
    17361: 0100/-1 2100/1
    17372: 1001/-1 1100/-1 2100/1
    17381: 1100/1 2100/-1
    17382: 0100/-1 1100/1 3100/-1
    17392: 0100/1 2100/-1 3100/1
    17395: 1100/1 2100/-1
    17411: 0011/1 0101/-1 0110/-1 1011/1 2011/1 3011/1 3101/-1 3110/-1
    17413: 0100/-1 1100/1 3100/-1 4100/1
    17422: 1011/1 1101/-2 1110/-2 2011/1 2101/-1 2110/-1 3011/1 4011/1 4101/-1 4110/-1
    17528: 1100/-1 2001/1 2100/1
    17541: 1100/-1 2010/1 2100/1
    17567: 1011/-1 1101/1 1110/1 2011/-1 3011/-1 4011/-1 4101/1 4110/1
    17627: 1100/1 2100/1
    17673: 1100/-1 3100/1
    17696: 2001/-1 2100/-1 3100/1
    17704: 1100/1 3100/-1 4100/1
    17707: 2100/1 3100/-1
    17795: 1100/1 2100/1
    17828: 1100/-1 3100/1
    17841: 2010/1 2100/1 3100/-1
    17849: 2100/-1 3100/1
    17850: 1100/1 2100/-1 4100/1
    17996: 2100/-1 3001/1 3100/1
    18119: 2100/1 3100/1
    18141: 2100/-1 4100/1
    18285: 2100/1 3010/-1 3100/-1
    18395: 2100/1 3100/1
    18428: 3001/-1 3100/-1 4100/1
    18863: 3100/1 4100/1
    19112: 1001/-1 1100/-1 2001/1 2100/1
    19125: 1010/-1 1100/-1 2010/1 2100/1
    19138: 1001/-1 1010/-1 2001/1 2010/1
    19151: 0011/1 0101/-1 0110/-1 1011/1 2011/1 2101/-1 2110/-1 3011/1 3101/-2 3110/-2
    19294: 2001/-1 2010/-1 3001/1 3010/1
    19436: 2001/-1 2100/-1 3001/1 3100/1
    19581: 2010/1 2100/1 3010/-1 3100/-1

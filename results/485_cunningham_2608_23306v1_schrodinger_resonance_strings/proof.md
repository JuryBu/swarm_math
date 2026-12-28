# A sharp count of logarithmic resonance slopes on a line

## Statement and Prior Context

Let there be N+1 ordered singular sites x_0 < ... < x_N, with N >= 1.
We prove the sharp upper bound N on the number of distinct positive
logarithmic decay rates conjectured in Section 1.2 of Cunningham [1]
within both of the following stated classes, removing the face
nondegeneracy condition (Assumption 1) of Brady [2] from the delta
upper bound and sharpening Cunningham's general jump-potential bound
N(N+1)/2 ([1, Theorem 1.8, Section 3.3]) to N. An explicit
quadratic-weight family realizes the exact count N in both settings for
every N >= 1.

1. Semiclassical delta interactions of strengths C_j h^(1+b_j), with
   b_j > 0 and real C_j nonzero, at x_0 < ... < x_N. A rate t means
   -Im z / (h log(1/h)) tends to t as h tends to zero, in the usual
   nonzero-energy regime (in particular Re z in a compact subinterval
   of the positive axis). The upper bound also holds if |z| = h^o(1)
   and the rate has a finite positive limit.
2. The compactly supported one-dimensional potentials of Definition 1.5
   of Cunningham [1], where at each site x_j the lowest derivative
   order at which the two one-sided traces differ is nu_j in N_0 (in
   particular nu_j = 0 denotes a jump in the potential itself). Here
   the rate is the limit of -Im lambda / log Re lambda for high
   positive real frequency; in any finite logarithmic strip
   |Im lambda| = O(log |lambda|), Re lambda / |lambda| -> 1, so
   log Re lambda, log |lambda|, and log(1 + |lambda|) yield the exact
   same finite logarithmic rate. Equivalently, one counts the jump
   locations of the derivative of the one-dimensional logarithmic
   indicator of det S_V(-lambda) defined in [1, (1.2)] and analyzed in
   [1, Theorems 1.6 and 1.7].

Prior results and exact scope. For the semiclassical delta model,
Datchev, Marzuola, and Wunsch [3, Theorem 7] proved a nongeneric bound
of 2^N - 1 (written 2^(M-1) - 1 for M = N + 1 sites). Under Assumption
1 (excluding three collinear data points on a finite lower face of the
Newton polygon), Brady [2, Theorems 1, 2, 4, Corollary 3, and Example
2] already established the sharp upper bound N and its attainment for
every N >= 1, and explicitly anticipated a nongeneric extension without
proof in the remark following Proposition 6.1/Theorem 2 and in Example
8. For compactly supported derivative-jump potentials, Cunningham [1,
Theorem 1.8 and Section 3.3] reduced the count to a finite envelope
problem, proved the general bound N(N+1)/2, verified optimality through
N <= 6 in Section 1.2, and conjectured the sharp bound N without
further parameter restrictions in both settings.

We count distinct limiting rates, not multiplicities or parallel
families sharing the same rate. The delta assertion concerns the
logarithmic scale specified above, not an all-energy classification of
resonances or a nongeneric two-term asymptotic formula on arbitrary
degenerate faces. No generic position of site spacings or weights is
imposed. The potential class in the second statement is exactly that of
[1, Definition 1.5]; in particular its definition includes a
nonvanishing condition on sums of coincident chord amplitudes. Our
finite-envelope counting argument does not invoke this condition once
the ungrouped scattering expansion [1, (3.7)] is available.

## A chord lemma

Give each site a cost b_j > 0. For t > 0 let

    G(t) = max(0, max_{i<j} [2t(x_j - x_i) - b_i - b_j]).

Define U(t) = max_j (2t x_j - b_j) and D(t) = max_i (-2t x_i - b_i).
Then G = max(0, U + D): terms with i >= j are strictly negative. Both
endpoint maxima are maxima of finitely many affine lines of distinct
slopes. Off their finitely many tie points each has a unique maximizer,
denoted respectively j and i. As t increases, j never decreases and i
never increases: compare either pair of maximizing inequalities at two
parameters and add them. On a positive linearity interval the maximal
chord is consequently unique at every interior parameter outside the
finite tie set. In particular two chords with identical length and cost
cannot both represent an exposed vertex, because each would have to
maximize both endpoint expressions separately throughout the interval.

The initial piece is zero and the final piece is the chord (0, N). A
positive piece starts with j - i >= 1. On passing from one positive
piece to a different one, j - i increases strictly. Thus there are at
most N positive pieces, or equivalently at most N positive corners
including departure from zero. This counts jumps even if several
endpoints switch together. Two collinear terms tied only at a corner
need not be separated or assigned different slopes.

## Delta interactions

Away from the sites write u = A exp(izx/h) + B exp(-izx/h). Continuity
and the derivative jump u'(x_j+) - u'(x_j-) = C_j h^(b_j - 1) u(x_j)
(from -h^2 u'' + C_j h^(1+b_j) delta_{x_j} u - z^2 u = 0) give, in the
(A, B) basis, the left-to-right transfer matrix

    [ 1 + a_j                 a_j exp(-2iz x_j/h) ]
    [ -a_j exp(2iz x_j/h)     1 - a_j             ],
    a_j = C_j h^(b_j) / (2iz).

The outgoing condition is equivalent to the lower right entry of the
ordered product being zero: begin on the far left with (0, 1) and
require the last B to vanish. For an individual term of this product
let S consist of the elementary open intervals on which the A-state is
followed. The state is B at both exterior ends. Write S as the union
of r runs with successive site endpoints i_1 < j_1 < ... < i_r < j_r.
The r = 0 term is allowed. Its exact coefficient is (-1)^r times the
product of a_k over the 2r switches times the product of the
appropriate 1 + a_k or 1 - a_k over all nonswitches. The exponential is
exp(iz L(S)/h) with

    L(S) = 2 sum_p (x_{j_p} - x_{i_p}),    B(S) = sum_p (b_{i_p} + b_{j_p}).

At t_h = -Im z / (h log(1/h)) the modulus is h^(B(S) - t_h L(S) + o(1))
for |z| = h^o(1), uniformly over the finite set of paths. The leading
switch product is nonzero; diagonal corrections are 1 + o(1). If r >= 2,
filling all interior gaps strictly increases L and strictly decreases
B. Thus the spanning chord strictly beats this path for every t > 0;
compare the reduction to single intervals in Brady [2, Section 5]. The
maximum including the empty path is exactly G. In particular two
individually profitable disjoint excursions do not beat their spanning
excursion.

For completeness there is also a lattice explanation of uniqueness
(an instance of Topkis monotonicity for parametrized submodular
minimization). On subsets take F_t = tL - B; L is strictly increasing
and modular, while B is a positive weighted cut with exterior bits
zero. Submodularity of B follows edgewise from the two-bit cut
inequality (only oppositely directed disagreement gives strict
inequality), so F_t is supermodular. For optimal A at s and B' at
t > s, the competing choices A intersect B' at s and A union B' at t
improve the sum by at least (t - s) L(A minus B'). Optimality forces
A subset B'. In particular two different configurations cannot
represent the same exposed vertex on an open interval: applying the
inclusion in both orders of two interior parameters forces equality.

At any t not a corner, an exposed point therefore has a unique
maximizing path. More explicitly, any affine competitor tied at a
single interior point of an affine piece must agree throughout the
piece, since its difference is affine and cannot cross the maximum.
This rules out a hidden tie even at the previously excluded endpoint
tie parameters. There is a strict gap to all other paths. Along any
sequence t_h tending to that t the gap persists, so after division by
the winning term the product entry tends to 1, not 0. This proves the
upper bound without assuming Brady's Assumption 1 (that the face
polynomial at a corner has only two terms or simple zeros). The
argument in fact allows nonzero complex constants in this algebraic
model.

## Potentials with derivative jumps

In [1, Definition 1.5] the potential has convex support hull [x_0, x_N],
finite lowest mismatching one-sided derivative orders nu_j in N_0 at
the sites x_j, and on each closed piece regularity at least
C^(1 + max(nu_{j-1}, nu_j)). For this setting use the ungrouped
scattering determinant expansion of det S_V(-lambda) in [1, (3.7)],
not the delta transfer matrix. Its constant term is 1 + O(1/|lambda|).
Its remaining finite terms have nonzero individual leading factors
proportional to products of the endpoint jumps, phase
exp(2i lambda (x_j - x_i)), and order lambda^(-4 - nu_i - nu_j) times a
factor 1 + o(1). Only the magnitude order matters here. With
b_i = 2 + nu_i, along a logarithmic ray Im lambda = -t log |lambda|
their growth powers are precisely the chord scores in the lemma.

At every noncorner t > 0 the unique maximal term strictly dominates all
others, so the one-dimensional logarithmic limsup indicator of
det S_V(-lambda) defined in [1, (1.2)] exists as a limit and equals
G(t). At the isolated corners, equality of the limsup indicator with
G(t) follows by continuity of the indicator on t > 0, which itself
follows from its convexity ([1, Lemma 2.1]), without asserting
pointwise convergence along a corner ray. Interior face terms with
coincident length and cost may combine or cancel; an exposed vertex
cannot cancel. Theorems 1.6 and 1.7 of [1] translate this calculation
into the asserted count of at most N distinct positive limiting rates,
with positive density (G'(t+) - G'(t-))/(2 pi) at every corner. One can
alternatively use uniqueness in a neighborhood to exclude all zeros
with a limiting noncorner rate. No all-purpose transfer-product
expansion for arbitrary bounded potentials has been assumed.

## Sharpness for each N

Take x_j = j and b_j = 2 + 6j^2 for 0 <= j <= N. For t > 0 the left
endpoint maximum D(t) is uniquely attained at i = 0. The right endpoint
lines with slopes 2j and intercepts -2 - 6j^2 replace one another in
index order, since the successive intersection abscissae are 3(2j - 1),
strictly increasing. G leaves zero at t = 5 on chord (0, 1), strictly
before the second transition at t = 9 when N >= 2. Thereafter every
transition from j - 1 to j, for 2 <= j <= N, remains visible. Thus the
N positive corners are

    5, 9, 15, ..., 3(2N - 1),

with only the initial corner 5 if N = 1. At each corner exactly two
paths are tied in the delta model: at t = 5 these are the empty path
and (0, 1); at t = 3(2j - 1) (2 <= j <= N) they are the consecutive
initial chords (0, j - 1) and (0, j). All other chords and all multirun
paths have a strict positive gap.

For the derivative-jump model prescribe nu_j = 6j^2. Choose disjoint
small neighborhoods of the integer sites, and in each multiply a
one-sided power of order nu_j by a smooth cutoff equal to one near j.
Use the right-hand power (x - j)_+^(nu_j) at j < N (a step function for
nu_0 = 0) and the left-hand power (N - x)_+^(nu_N) at j = N. The
resulting piecewise smooth potential has precisely the prescribed
lowest mismatching derivative orders nu_j and compact convex support
hull [0, N]. If full interval support is desired, add a positive smooth
bump supported in [0, N] and positive throughout (0, N), using positive
one-sided powers. For two pairs of equal length d > 0, the quantity
i^2 + (i + d)^2 is strictly increasing in i >= 0; thus the coincident
length-and-order condition of [1, Definition 1.5(iii)] holds vacuously.
Positive density 2/(2 pi) = 1/pi at each of the N corners follows from
[1, Theorem 1.6].

For the delta model take C_j = 1 (compare Brady [2, Example 2] for
attainment in the generic setting). Here is a direct self-contained
existence proof, to distinguish sharpness of the bound on actual zeros
from sharpness of a polygon corner count. Fix E > 0. At a given corner
let the two tied paths have lengths L_a < L_b and leading prefactors
d_a(z) h^(B_a) and d_b(z) h^(B_b), with holomorphic nonzero d_a, d_b
near E. Put Delta = L_b - L_a, so B_b - B_a = t Delta. The two-term
frozen equation is

    exp(i Delta z / h) = -(d_a(E) / d_b(E)) h^(-t Delta).

It has solutions z_h with Re z_h = E + O(h) (choosing the nearest
integer phase) and Im z_h = -t h log(1/h) + O(h). In a fixed disk
|w| <= r < 2 pi / Delta centered at zero, set z = z_h + h w. Divide the
full transfer product entry by d_a(E) h^(B_a) exp(i L_a z / h). It
tends uniformly on that disk to 1 - exp(i Delta w): both leading
coefficients vary by o(1), every nonswitch factor tends to one, and the
finitely many remaining paths lose a fixed positive power of h at this
corner. The limit has one simple zero in the disk and none on its
boundary. Rouche's theorem now gives a resonance there for all
sufficiently small h. The construction is uniform for E in any compact
subinterval of (0, infinity) by the same positive exponent gaps and
coefficient bounds. Thus every displayed rate is realized in this
example. This proof of sharpness does not assert simple zeros for
arbitrary degenerate face data.

## References

[1] T. Cunningham, Distribution of zeros of holomorphic functions and
resonances in logarithmic regions for Schroedinger operators on
Euclidean space, arXiv:2608.23306v1 (2026).

[2] E. J. Brady, Explicit semiclassical resonances from many delta
functions, arXiv:2309.09951v2, Mathematical Research Letters 32 (2025),
DOI 10.4310/MRL.251210013027. See Assumption 1, Theorems 1, 2, 4,
Corollary 3, Examples 2 and 8, and Sections 5-7.

[3] K. Datchev, J. L. Marzuola, and J. Wunsch, Newton polygons and
resonances of multiple delta-potentials, arXiv:2208.07901v2,
Transactions of the American Mathematical Society 377 (2024),
2009-2025, DOI 10.1090/tran/9056.

# When an integer matrix transports a Fourier spectrum

## Abstract

The proposed test that a matrix preserve one punctured line modulo a prime fails
in both directions for anisotropic diagonal dilations. For the three-digit planar
simplex, one unimodular shear satisfying the test makes the Fourier zero set
and its inverse shear image disjoint (so no nonzero orthogonal difference
survives for any spectrum, refuting sufficiency under both existential and
fixed-pair readings while leaving the measure's Fourier transform unchanged);
a different unimodular shear failing the test transports an explicit complete
basis to a complete basis (providing one witnessing pair and thereby refuting
necessity for both existential and universal fixed-pair statements, without
claiming preservation of a predesignated canonical spectrum). The constructions work at every odd prime. We give a
closed criterion for a class of shears, separate the two quantifiers on the
spectrum even for scalar dilations, and give an unrestricted, infinitary
replacement using finite boxes, divisibility and finite cylinder traces. The
last criterion does not require a candidate spectrum as input in the
existential case; it is not a finite decision procedure.

## 1. Setup and the two questions

Let p be an odd prime, D a subset of Z^n of cardinality p containing 0,
Q=diag(q_1,...,q_n), q_i=p*l_i, with nonzero integers l_i. Let
M(x)=p^(-1) sum_{d in D} exp(-2*pi*i*d.x). Suppose its zeros are exactly

    Z(M) = (1/p) (A + p Z^n),    A = {j a mod p : 1 <= j < p},

where every coordinate of a is nonzero modulo p. Either signed or ordinary
integer representatives can be used for the residues. The measure mu is the
law of X=sum_{r>=1} Q^(-r) d_r for independent uniform D-valued digits. It is
the unique invariant probability for the equally weighted contractions
x -> Q^(-1)(x+d). Write e_t(x)=exp(2*pi*i*t.x); the opposite sign is
equivalent by complex conjugation. A spectrum is a set indexing an
orthonormal basis of such functions. For R in M_n(Z), distinguish:

* A fixed spectrum L: is RL also a spectrum?
* Existence: is there at least one spectrum L for which RL is a spectrum?

Translation of L and of RL is harmless. No invertibility of R is assumed;
RL is a set, not a multiset. Chen and Ai [1, Section 1.2] call these first
and second type, respectively. Their Conjecture 4.11 names a spectral pair
but does not bind L or specify a canonical choice. Its immediate predecessor
and the stated aim address existence. We discuss both meanings. The conjecture
itself does not impose positivity of the l_i, or |prod l_i|>1.

The Fourier zero set of mu is the disjoint union of layers

    Z = union_{m>=1} Z_m,        Z_m = (Q^m/p)(A + p Z^n).               (1)

Indeed the Fourier transform is the product of M(Q^(-m)x); the deviations
from 1 are absolutely summable for each x, so the product vanishes exactly
when a factor does. All coordinates of all zeros are nonzero integers. For
x in Z_m the valuation at p of x_i is m*v_p(q_i)-1. Thus one coordinate
determines the only possible m; p Q^(-m)x must then be integral with residue
in A. This is a finite exact test, including for negative q_i. Two distinct
frequencies are orthogonal exactly when their difference belongs to Z.

## 2. Finite packets, completion, and joint extension

We record the analytic facts needed below, including completeness, since a
maximal orthogonal family need not be a basis. Work temporarily on the product
probability space of digit strings. V_m denotes the p^m-dimensional space of
functions of the first m digits; their union is dense. Write X_m for the sum
of those m digit contributions. Call F a level-m packet if it has p^m members
and each nonzero difference is in one of Z_1,...,Z_m. The characters of X_m
at F are a basis on the p^m equiprobable words: their inner products factor
as the first m mask factors. Given f in V_m and t in F, the absolute value of
its inner product with e_t(X) is |mu_hat(Q^(-m)t)| times that with e_t(X_m).

**Packet lemma.** Suppose nested finite packets F_m are given for an unbounded
sequence of depths, with a uniform strictly positive lower bound on
|mu_hat(Q^(-m)t)| for t in F_m. Their union is a spectrum, even on the full
product space via X. Indeed the union is orthonormal. For any cylinder
function choose a packet of depth at least its depth. Finite Parseval gives
a lower bound c^2 times the squared norm for the squared coefficients in
this packet. By density and Bessel the same lower bound holds for all
functions. The orthogonal complement is zero.

In particular there is always an integer spectrum containing zero. Take
F_m=sum_{j=0}^{m-1} Q^j (Q/p) S, where S consists of the p coordinatewise
centered representatives of j a modulo p (including 0), with coordinates
between -(p-1)/2 and (p-1)/2. The first differing digit produces a difference
in its own layer; contributions of higher digits disappear in its residue.
The scaled packets Q^(-m) F_m lie in [-1/2,1/2]^n, a compact set disjoint
from Z. This proves the assertion and also shows that pullback by X identifies
L^2(mu) with the full product L^2 space: its closed range contains a basis.

**Finite extension lemma.** Every finite orthogonal set F of integer
frequencies containing 0 is contained in an integer spectrum containing 0.
Choose N at least every layer index of differences in F, with N>=1. Complete
F to a level-N packet P as follows. The residue classes of F modulo Q Z^n lie
in a translate of (Q/p)({0} union A) modulo Q Z^n, by (1); deeper differences
vanish there. Supply a representative to every missing class. In each occupied
class subtract one representative and divide by Q. Remaining differences that
were of level t>=2 are now of level t-1. Recurse on the classes for N levels;
empty branches may be filled starting with zero, and the representatives of
the original frequencies are retained at the leaves. Distinct points of F
do not occupy the same final residue class. This gives exactly p^N leaves
and the claimed packet. Let G be any normalized integer spectrum from the
preceding paragraph. Then P+Q^N G is a spectrum containing F. Indeed under
the decomposition into N digits and an independent tail, each coset at s in P
is the product of the first-factor vector e_s(X_N) with a tail basis
{e_(Q^(-N)s+g)(X_tail): g in G}; Q^N g pairs integrally with X_N. The
first-factor vectors form a basis. The argument also shows any spectrum must
use every first-level class relative to one of its members: if a class is
missing, a nonzero first-digit Fourier vector for that class tensored with 1
is orthogonal to the family. For this conclusion every normalized member has
residue among the indicated classes by (1).

**Two-sided extension lemma.** If U in GL_n(Z) maps Z onto Z, it is a second
type eigenmatrix. Start with {0}. Extend the current finite orthogonal set to
a spectrum by the preceding lemma and retain a finite enlargement approximating
a prescribed finite list of unit vectors in squared projection norm to within
epsilon of 1. The image enlargement stays orthogonal. On alternate stages
perform the same operation on the image side and pull back using U^(-1),
which also preserves orthogonality. Increase the test lists through a dense
sequence of unit vectors, and let epsilon tend to zero on each side. Both
unions are orthonormal and have dense closed span. This lemma gives existence,
not preservation of every spectrum.

## 3. An exact planar digit family and opposite shear examples

For p=2h+1 let

    D_p = {(j,0): 0<=j<=h} union {(j,1): 0<=j<h},    a=(1,h+1).

This satisfies the full real-torus mask hypothesis, not merely its restriction
to the p-torsion grid. Put P(t)=1+...+t^h and H(t)=1+...+t^(h-1). On |t|=1,
counting coefficient differences gives

    |P(t)|^2-|H(t)|^2 = sum_{k=-h}^h t^k = t^(-h) Phi_p(t).

A zero of P(t)+s H(t) with |s|=1 therefore needs a primitive p-th root t.
At such a t, H(t) is nonzero and P(t)+t^(h+1) H(t)=0. Thus s=t^(h+1)
is necessary and sufficient. For p=3 this gives exactly the requested
triangle with a=(1,2).

Let U_c(x,y)=(x,y+c x). Write d=q_1/q_2 and let c be an integer. For a
difference in Z_m write p Q^(-m)(x,y)=(u,v); u and v are p-units and their
residues lie on the specified line. The unchanged first coordinate forces
the output to be in the very same layer or none. Its normalized pair is

    (u, v+c d^m u).                                                    (2)

The first entry fixes the residue multiplier. Consequently the exact
edge-preservation condition is c d^m u in p Z; no inference of commutation or
integrality of the entire conjugated matrix is warranted.

**Failure of sufficiency.** Let Q=diag(2p,p^2) and c=p. The conjectured
congruence holds with k=1. But c d^m u has valuation 1-m for every edge
at depth m, never at least 1. By (2), not a single edge survives! Every
spectrum has more than one point (indeed infinitely many), so the statement
fails for every fixed spectrum and even with the existential quantifier.
At p=3, the positive-digit canonical spectrum with representatives
S={(0,0),(1,2),(2,1)} contains 0 and (2,6). Its completeness follows from
the packet lemma: normalized first coordinates lie in [0,4/5], uniformly
away from nonzero integers, and the normalized second coordinates are bounded.
Here U_3(2,6)=(2,12); division by Q gives (1/3,4/3), and the first coordinate
excludes all higher layers. In this example Q^(-1) U_3 Q actually IS integral
(the lower-left entry is 2); it first ceases to be integral at depth 2. It
is the wrong residue, not nonintegrality, that kills the first layer.
For the alternative Q=diag(3,6), the positive-digit packet spectrum again
exists (use the second coordinate bound 4/5); (1,4) maps to (1,7), not
even with even second coordinate. This last fixed-spectrum example alone
does not exclude other spectra for that different dilation.

**Failure of necessity.** Take Q=diag(p^2,p), c=1, and the same D_p. Now
d=p, so c d^m u is in p Z at every depth, for c=1 and for c=-1. Thus U_1
is a bijection of Z onto Z. The two-sided extension lemma yields a spectrum
L for which U_1 L is a spectrum. Yet U_1 a=(1,h+2) is not a nonzero multiple
of a modulo p. A particular L exists, so necessity fails for both readings.

**Closed shear classification for prime-power dilations.** Let
Q=diag(p^s,p^t), s,t>=1, and D satisfy the hypotheses in two dimensions.
The identity always works. For c nonzero, U_c is of second type exactly when

    v_p(c) + m(s-t) >= 1 for every integer m>=1.                       (3)

Indeed at each level either every difference is preserved in both directions
or none is, by (2). In the former case at every level use two-sided extension.
If a level m is excluded, no common input spectrum exists: members of a
normalized spectrum in a fixed residue class modulo Q^(m-1) must split into
p children at depth m. To see this without any assumption on tree regularity,
the orthogonal projection of an infinite exponential e_t(X) onto V_m is a
scalar multiple (given by the tail Fourier factor) of the truncated character
e_t(X_m), which depends only on t modulo Q^m Z^2. Although this projection
need not equal the truncated character itself, its linear span is contained
in the span of those truncated characters. An orthogonal family occupies at
most p children at each node (subtract a representative and divide by the
common power of Q, as in finite extension). If a level never splits, at most
p^(m-1) residue classes modulo Q^m Z^2 occur, so the projections onto V_m
span a subspace of dimension at most p^(m-1) < p^m = dim V_m; hence a nonzero
cylinder vector is orthogonal to the whole family. This proves necessity. Thus s>t allows all c, s=t requires p|c,
and s<t allows only c=0. More generally (2) applies with arbitrary signed
q_i; if v_p(d)<0 every nonzero c loses an entire sufficiently deep level.
If d is integral and all v_p(c)+m v_p(d)>=1, both U_c and its inverse
preserve Z and existence follows. Denominators at other primes cannot be
discarded when d is not integral.

### The alternative dilation diag(3,6): fixed failure but existential success

In fact the lower shear for this alternative has a different existential
answer. With p=3 and the triangle, U_c is second type for Q=diag(3,6)
exactly when 3 divides c. For 3 not dividing c, (2) has p-adic valuation
zero in its added term; no edge survives. For 3 dividing c the denominator
2^m needs a different construction. We give it here.

Restrict to an auxiliary family of allowed differences of depth m:

    (x,y) = (6^m/3)(u,v),  (2^m u,v) mod 3 in A.                      (4)

These are in Z_m for the original Q. Both U_c and U_(-c) preserve (4):
they add c u to v. Relative to the scalar modulus 6^m, the m-th allowed
punctured line is now generated by (2^(-m)a_1,a_2) (in the residue field).
Given any finite set whose differences obey (4), and any sufficiently large
N, one can extend its residues to a packet of 3^N leaves modulo 6^N.
This is precisely the finite tree filling of Section 2: at level j use
the indicated j-th line to supply the missing children; there are three
allowed children modulo 6 after subtraction and division by 6^(j-1).
Changing a leaf representative by a vector in 6^N Z^2 does not alter
any of its differences through depth N. Keep the original finite set at
its own leaves.

We show that on all the new leaf representatives t, simultaneously,
|mu_hat(Q^(-N)t)| can be bounded below by a fixed constant independent of
N. Its normalized second coordinate can be centered in [-1/2,1/2].
The first can be written x_0+r with |x_0|<=1/2, where the integer r is
prescribed only modulo 2^N: a change by 6^N in the first coordinate of t
changes r by 2^N. Every residue modulo 2^N is a sum of at most two signed
powers of 3 with arbitrarily large and arbitrarily widely separated
exponents. Indeed the odd residues are all +/-3^h. For N>=3 this follows
from v_2(3^(2^k)-1)=k+2 for k>=1, by successive difference of squares,
and -1 is not a power of 3 modulo 8. The cases N=1,2 are immediate.
For an even residue use a power congruent to 1 and write the odd remainder
as a signed power. Exponents may be increased by periods without changing
these residues.

For each fixed compact set of xi, uniformly there,

    mu_hat(xi +/- 3^H e_1) -> mu_hat(xi) mu_hat(+/- e_1),   H -> infinity.

The first H digits contribute an integral phase to the shifted component.
Replace xi.X by xi.X_H with uniformly vanishing error, then factor the
expectation by independence of the remaining digits. The claim follows.
The infimum of |mu_hat| on the centered square is positive, as is
|mu_hat(e_1)| by (1). Use one such distant shift and then, if needed,
a second much more distant shift. Each exponent can be chosen after the
preceding one, subject to its residue condition. Thus a uniform lower bound
is, for instance, one quarter of the square's infimum times
|mu_hat(e_1)|^2. There are finitely many leaves and the choices are
independent. The old unmodified frequencies have Q^(-N)t close to zero by
taking N large, so satisfy the same bound.

Start with {0}; construct such an enlarged packet at an increasing depth.
On the next step apply the construction to its image under U_c and pull
the new packet back by U_(-c). Continue alternating. At every step the
auxiliary line rule (4) holds in both directions; both finite sets are
therefore full packets for Q at that depth. At odd depths of construction
the uniform Fourier bound holds on the source side, at even ones on the
image side. Apply the packet lemma separately to these two cofinal
subsequences. This proves the existential assertion, while the positive
canonical spectrum above still fails for c=3.

## 4. Scalar expansions and the difference between quantifiers

Let Q=B I, B=p q, q a nonzero integer. For a fixed or an existential pair,
the congruence Ra=k a modulo p with k nonzero is necessary. Normalize L at 0;
it lies in q Z^n. Completeness of RL needs a member R lambda with residue
q a modulo B. A deeper input has zero output residue; a first-layer input
has residue q j a with j nonzero. Cancelling q proves the assertion, also
for singular R. Conversely this congruence preserves all differences in
their original layers. Completeness still needs proof.

**Scalar existence theorem.** If |q|>1, that same congruence is sufficient
for existence, including singular R. Here is a one-dimensional construction
on the frequency side. Put b=a (as an integer representative) and let
w run through b,Rb. Both are nonzero, with residues on the punctured line.
For signs sigma_j and digits 0<=t_j<p take at depth m the packet of
frequencies

    w q sum_{j=0}^{m-1} B^j sigma_j t_j.

Its first differing digit proves the packet property. Normalized frequencies
are w times numbers with reversed expansions of the form
z=(1/p) sum_{j>=0} B^(-j) h_j, where h_j is a signed digit in [1-p,p-1].
Let K be this compact scalar set. There are only finitely many points z of K
for which wz belongs to Z for either w (nonzero w and discrete Z). The
expansion into signed digit VALUES is unique, since the maximum absolute
tail difference after a leading unit is (2p-2)/(|B|-1)<1. No bad z has a
finite expansion: if h_N is its last nonzero digit, reducing
p B^N w z modulo p gives w h_N nonzero on the right, but zero on the
left since wz is integral. For each of the finitely many bad z choose a
different position j with h_j nonzero. Prescribe the opposite sign in
that position in a finite template of length K_0 greater than all these
indices (take K_0=1 if there are none). Complete the free signs arbitrarily.
Use the reversed template periodically in the packets. At depths divisible
by K_0 the leading K_0 normalized digits obey the template. The allowed
compact set misses all bad points, hence both Fourier lower bounds are
uniformly positive. The packet lemma for both w proves the claim. This
gives a singular-safe proof of the integer conclusion of [1, Theorem 1.6]
and works for negative q too; it does not suppose that the congruence
forces R to be invertible.

**Fixed spectra are different even for q>1.** With p=3 and the triangle let
b=(1,-1). For any q>=1 the balanced line spectrum consists of the frequencies
b q sum B^j t_j with t_j in {-1,0,1} eventually zero. It is a spectrum by
the packet lemma (normalized multiples of b have absolute value <=1/2).
Let R=(B-1)I, which satisfies the congruence. The nonzero vector -q b is
missing and orthogonal to the entire image. Indeed, for T=sum B^j t_j,
the difference along b divided by q is 1+(B-1)T. If t_0=1, it is B times
the same expression with the remaining digits; otherwise it is a p-unit.
Eventually t_j=0, giving a nonzero difference in a layer. This identifies a
failure of completeness despite preserved orthogonality, not just a change in
density.

**Endpoint |q|=1.** Even the existential assertion can fail. Take the
preceding D, b, and B=3 or -3. The random variable b.X is uniform on
[-1/2,1/2]: its signed ternary digits are independent uniform on {-1,0,1},
and changing alternating signs leaves the law unchanged. Take the rank-one
matrix R=2 b (1,0), an outer product. Then Ra=2b=2a mod 3. Each normalized
image spectrum would lie in 2 Z b; the character e_b is orthogonal to all
of it by the uniform marginal. Thus none exists. The identity does work.
Singularity by itself is not an obstruction: the rank-one matrix b(1,0)
fixes the balanced line spectrum above pointwise. The zero matrix never
works since the product L^2 space is infinite-dimensional.

**Diagonal R.** The integer specialization of [1, Theorem 1.7] for
|prod l_i|>1 is: all diagonal entries must have one common nonzero residue
modulo p. Necessity in fact holds without the size hypothesis, by the
first-level argument since R commutes with Q. For sufficiency, let S be
the p coordinatewise representatives of the residue line in [0,p-1]^n.
Use packets with j-th frequency digit Q^j (Q/p) sigma_j s_j, s_j in S,
and their images. Normalize at depth m. The resulting tails lie in the
compact set of vectors z=(1/p) sum_{j>=0} Q^(-j) h_j, h_j in S union (-S),
before applying I or R. Both maps are invertible under the condition on
the diagonal. Thus there are finitely many bad vectors for their union.
Pick i with |q_i|>=2p. Uniqueness of the signed vector expansion follows
from scalar tail separation in coordinate i as above: the value of that
coordinate of a signed digit uniquely identifies the full digit since
a_i is a unit. No bad vector has a terminating expansion, by multiplying
by p Q^N and reducing modulo p, where the last nonzero digit remains
nonzero for either matrix. Choose a reversed periodic sign template that
excludes each bad expansion at a distinct nonzero position. The packet
lemma applied at period endpoints proves completeness on both sides. The
size hypothesis enters the uniqueness argument and cannot simply be
erased; nor does this prove sufficiency for arbitrary fixed spectra.

## 5. A general replacement: finite-box compatibility and cylinder mass

We now give a single necessary-and-sufficient test with no sign, rank, scalar
or diagonal restriction on R. It is a countable compactness criterion with
finite subproblems; it is not an entrywise congruence. The control of how
fast mass can escape the boxes is essential in the proof.

For a finite set H of integer frequencies define

    W_j(H) = sum_{x in H} |mu_hat(Q^(-j)x)|^2,   j=1,2,...

If H is orthogonal, W_j(H)<=p^j. Indeed the squared norm of the projection
of e_x(X) on V_j is precisely |mu_hat(Q^(-j)x)|^2, by independence of
the tail. Summing Bessel over any orthonormal basis of V_j proves the bound.
For countable orthogonal H, equality for every j is equivalent to completeness:
the trace deficit is the sum of squared distances of a basis of V_j from the
closed span of H. A zero deficit puts V_j in this span, and cylinders are
dense. This proves the fixed-spectrum criterion: normalize L, check (1) on
all nonidentical image pairs, and require W_j(RL)=p^j for every j, counting
each image only once. Finite subsets and the next paragraph suffice to express
these equalities through strict lower tests alone.

Here are explicitly algebraic lower tests. For a rational vector eta let

    P_N(eta)=prod_{r=1}^N M(Q^(-r)eta),
    E_N(eta)=8 n max_{d in D} ||d||_infty ||eta||_infty
                 * rho^(-N)/(rho-1),        rho=min_i |q_i|.

Then |mu_hat(eta)-P_N(eta)|<=E_N(eta), by the Lipschitz bound for each
factor, 2*pi<8, and telescoping. Since both moduli are at most one,
max(0, |P_N|^2-2E_N) is a lower bound for the squared Fourier modulus and
converges to it. Denote the resulting finite sum of lower bounds by W_{j,N}(H).
Each summand is an ordered real algebraic number: rational phases in a
finite product are roots of unity and the error bound is rational. Thus
comparisons here require no oracle for a Fourier transform.

Write C_b=Z^n intersect [-b,b]^n. The following criterion uses only Q,D,R
and integers, with a single sequence of envelope bounds. There exists a
common spectrum if and only if there is a nondecreasing sequence of positive
integers b_1,b_2,... such that, for every h, the following finite test succeeds:

1. In C_(b_h) choose a subset F containing zero. For distinct members of F
   require differences in (1); for distinct members of RF require the same.
2. For each i<=h set H=F intersect C_(b_i). For both J=H and J=RH and every
   j<=i, require W_{j,N}(J)>p^j-2^(-i) for some N<=b_i (N may depend on J,j).
   Compute the images after restricting the input, and discard duplicates.

For specified bounds this is a finite search over finite subsets, explicitly
bounded mask products, and divisibility tests. Equivalently one can construct
the countable tree of successful finite bound lists: prune nodes with no
surviving child repeatedly, intersect at limit ordinals, until stabilization.
The empty root survives exactly in the positive case, since a nonempty
leafless countable tree has a branch and no infinite branch can ever be
removed. Prefix closure follows by restricting the finite set in a successful
test. This version has no input spectrum or freely chosen control function;
no uniform finite pruning bound is claimed.

Proof of necessity. Normalize a witnessing L at zero; all its members then
belong to Z^n by (1). At stage i, the two exact trace identities provide a
finite subset of L attaining all the strict targets, for both sides (lift
each selected image to one preimage). Increase b_i to contain these points
and the finitely many truncation orders needed for the algebraic lower tests.
Extra points only increase a sum with fixed truncation order, since each
summand is nonnegative. For h use F=L intersect C_(b_h).

Proof of sufficiency. Fix a successful envelope. Take the tree of successful
subsets at successive depths, with restriction to the previous box as parent.
This tree is finitely branching, rooted by the empty history, and has nodes
at every depth. Inductively choose a child having descendants at arbitrarily
large depths. The nested union is orthogonal on both sides. For any j its
trace and the image trace are at least p^j-2^(-i) for every i>=j and at most
p^j by Bessel. Both are complete. This distinction between success at arbitrary
depth under one envelope and unrelated packets is what prevents a false
compactness argument.

The finite-box test covers, in particular, repeated or signed diagonal
entries, |prod l_i|=1, non-diagonal R, and images with coincident frequencies.
It is an exact infinite replacement, not a finite arithmetic classification
of general anisotropic matrices. The latter simplification is not supplied.

## References

[1] Jia-Long Chen and Wen-Hui Ai, Spectral structure and eigenmatrices of
self-affine measures with p-digits in R^n, arXiv:2609.07468v1 (2026).
Sections 1.2, 2, 4 and 5; Theorems 1.6 and 1.7; Conjecture 4.11.
https://arxiv.org/abs/2609.07468v1

[2] J.-C. Liu, M. Liu, M.-W. Tang and S. Wu, On spectral eigenmatrix problem
for the planar self-affine measures with three digits, Annals of Functional
Analysis 15 (2024), article 83. https://doi.org/10.1007/s43034-024-00386-1
This earlier paywalled work concerns the same planar three-digit simplex and
existential eigenmatrix conditions; its indexed abstract does not state
either shear example, and no assertion of historical priority for the p=3
planar examples is made here without full-text theorem comparison.

[3] J.-L. Chen and J.-C. Liu, The spectral eigenvalues of a class of
product-form self-similar spectral measures / planar full-grid eigenmatrices,
Bull. Malays. Math. Sci. Soc. 46 (2023), doi:10.1007/s40840-023-01559-2
(treats full interior q-grid mask zeros rather than a single punctured line).

[4] J.-L. Chen, M.-L. Chen and C.-X. Cao, Spectral eigenmatrix problem of
planar self-affine measures with p digits, Banach J. Math. Anal. 20 (2026),
doi:10.1007/s43037-026-00505-1 (studies real diagonal transforms on planar
diagonal expanding matrices with p-digit punctured-line masks, distinct from
the non-diagonal unimodular shear counterexamples here; see also Chen and
Cao, J. Geom. Anal. 35 (2025), doi:10.1007/s12220-025-02037-w for scalar
antecedents).

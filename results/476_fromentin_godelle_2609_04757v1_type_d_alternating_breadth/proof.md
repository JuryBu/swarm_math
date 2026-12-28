# Alternating breadth of the central powers in even type D

## Abstract

Let the two arms at the fork of an even-rank diagram of type D belong to
different members of a parabolic covering. One member is the full line
through its arm, and the other stops short of the end of the stem. We
determine the top alternating factor of the fundamental element and show
that the alternating breadth of its p-th power is 2+p(r-2). This proves
all three assertions in the conjecture at the end of Section 4.3 of
Fromentin and Godelle. The calculation uses signed sorting on simple
elements and a positive factor that transports the smaller fork submonoid;
powers are never multiplied in the Coxeter quotient in place of the monoid.

## 1. Statement and conventions

Write a for sigma_0, a' for sigma_(0'), and e_j for the adjacent swap in
positions j,j+1, 1 <= j < r. Here e_1=a and e_j=sigma_(j-1) for j>=2.
The fork arms a,a' commute, each meets e_2, and the stem is e_2,...,e_(r-1).
Use the positive Artin monoid M: non-neighbors commute and neighbors
satisfy sts=tst. Set k=i+2, 3 <= k <= r-1, and take the covering

    A = {a',e_2,...,e_(k-1)},     B = {e_1,...,e_(r-1)}.

In the notation of [FG], A=S_1 and B=S_2. An atom on the left of an element
is an atomic prefix and an atom on the right is an atomic suffix; L and R
denote their respective sets. The fundamental element D is the positive
lift of the longest element of the finite Coxeter group. D_J denotes the same
element in a standard parabolic subgroup on J; it is the least common
multiple of the atoms of J on either side. Right J-tail means the greatest
suffix in the positive parabolic monoid on J. Remove such tails
successively for A,B,A,B,..., stopping at the identity. For arbitrary
inputs, if the initial A-tail is trivial it is retained as an empty first
entry, and the identity is assigned its one-entry normal form of breadth 1
(rather than breadth 0). Written in reverse removal order, the tails form
the unique greedy alternating normal form. Its breadth is its number of
entries; its depth is the integer part of half its breadth. In the theorem
below the initial A-tail of D^p is always the nonidentity element F^p, and
every subsequent join counts blocks of the whole word rather than
standalone normal forms of residual identities. L_* means L of the
*last removed* nontrivial factor, not L of D itself.

**Theorem.** If r>=4 is even, then the last factor removed from D is a e_3
for k=3 and a for k>=4. For every positive integer p the breadth and depth
of D^p are, respectively,

    2+p(r-2),                    1+p(r/2-1).                     (1)

In particular, the automorphism Phi given by conjugation by D is the
identity. The elements of B outside A adjacent to A, namely B boxminus A,
are {a,e_k}. Thus L_* equals this pair exactly when i=1, and otherwise is
{a}. For every p,t>=1 the depth at pt minus one equals t times the depth at
p minus one. This last assertion is precisely Condition A at D^p. It does
not presume that the two-atom equality persists for i>=2.

## 2. Sorting and the stopping test

We recall the elementary finite-type Garside and Coxeter facts used below.
Represent a simple by its even signed window w=(w(1),...,w(r)), with
w(-j)=-w(j). The monoid lift of a reduced expression is independent of
the expression by the braid theorem. The simples are exactly the divisors
of D. Products of simples along a length-additive Coxeter product are their
simple lifts. The length of w is the number of pairs h<j with w(h)>w(j),
plus the number with -w(h)>w(j). Consequently e_j is a right descent if
w(j)>w(j+1); a' is one if w(1)+w(2)<0. Left descents are right descents of
the inverse. These are exactly the atomic suffixes and prefixes of the
simple lift. Right multiplication by a' sends the first pair (x,y) to
(-y,-x). The even-rank longest window is (-1,-2,...,-r). Conjugation by
its lift permutes the atoms as conjugation by the longest element does,
so D is central. These are properties of the classical, not the dual,
Garside structure.

Two operations on a simple give the *residual* after extracting a maximal
parabolic suffix:

    beta: sort the entire window increasingly;
    alpha: negate slot 1, sort slots 1 through k, negate slot 1 again.

Indeed, adjacent inversions in the indicated order are exactly available
parabolic descents. Swapping each removes one atom, and no parabolic atom
survives when sorted. By existence of the greatest tail, this suffices:
any previously stripped parabolic suffix divides that greatest tail, and
a strict extension would leave at least one more parabolic atomic suffix.
For the same reason one may make several extractions in a single active
parabolic before certifying that the entire block has ended.

We use a stopping test for arbitrary products. If x is positive and s is
simple with R(x) contained in L(s), the greatest simple suffix of xs is s.
Indeed this greatest suffix (the right gcd with D) is us, and u is a
suffix of x by cancellation. If u is nontrivial, a last atom of u belongs
to L(s) and cannot be prepended to s inside a simple. This contradiction
proves the test. In particular R(xs)=R(s). A string of simples with each
right descent set included in the next left descent set is right greedy,
by induction. When the rightmost simple is being stripped, we need this
test only at the declared stopping points: any suffix actually removed
from the rightmost factor is available even before that test.

For D itself, alpha changes the negative signs of labels 1,k to positive
and no others. After beta we have one increasing window. From an increasing
window with at least two negatives, alpha makes exactly the two largest
negative absolute labels positive: the first two slots are -u,-v with
u>v; after changing slot 1 and sorting, -v is first and becomes v.
Beta restores increasing order. Each odd operation is nontrivial and
each following even one is nontrivial (the displaced first positive must
move past a smaller entry; at the very last step use the windows below).
There are r/2 such pairs. The last two negative labels are {2,4} for k=3
and {2,3} for k>=4, after excluding the first pair {1,k}. Just before the
last beta the window is (2,1,4,3,5,...) or (2,1,3,4,...), respectively.
This also covers r=4. The top factor is therefore exactly as claimed.
For k=3, [FG, Proposition 4.6 and Corollary 4.7] now give (1): the
two-atom equality at exponent one and fixedness imply
br(D^p)-2=p(br(D)-2). We shall in fact prove (1) independently below for all
k>=3, without this equality. The small core D_3 here is the path A_3.

## 3. The separating factor and the first two blocks

Write n=r-k>0; the core is the standard D_k on slots 1,...,k. Let K be
its fundamental element and T the type A fundamental element acting by
reversal on slots k+1,...,r (T=1 if n=1). Put F=D_A. In the group of
fractions define

    H=D(KT)^(-1),        C=D(FT)^(-1),       Q=C H^(-1).

H and C are positive simples: KT and FT are parabolic longest elements,
each component commuting with T. In the core let theta interchange the
two fork arms and fix the stem; extend it to the full diagram. On windows
it is conjugation by a sign change in slot 1. Put delta=theta if k is odd
and delta=identity otherwise. Conjugation by K on the core is delta
(the longest element negates every slot except the first in odd rank).
Since D is central and T commutes with the core, H u=delta(u) H for
every core element u. In the group of fractions, cancel the two T factors
and use centrality of D to obtain

    Q=F^(-1) K = K delta(F)^(-1),        C=Q H.                  (2)

Thus Q is a positive simple in the core (a parabolic complement).
The order of F and K in this identity matters in odd rank.

Here are the windows (fixed trailing identity slots on core elements are
implicit). Write V=(-r,-(r-1),...,-(k+1)) and W=(k,-(k-1),...,-2,1).
Then C=(W,V); H=(epsilon,2,3,...,k,V), with epsilon=1 in even k and
epsilon=-1 in odd k. Q is W for even k, and (-k,-(k-1),...,-2,1) for
odd k. These formulas follow by composing the longest windows: F is the
reversal of the first k slots conjugated by the first sign change.
H is both left and right reduced with respect to the core (no descent
there). For any core simple z, H z is simple: every reduced word in the
core length-adds to the minimal representative H of its right coset.
This minimal-coset property applies to epsilon=-1 as well.

By [FG, Lemmas 3.11 and 3.13], the first A-tail of D^p is already known to
equal F^p, and the second block is known to be divisible on the right by a
factor (here T^p), though not yet the full sorted residual needed below.
For self-containment: D^p=(DF^(-1))^p F^p, and the simple DF^(-1) has right
and left descent sets S outside A (D is central and F an involution in the
quotient). Its powers are right greedy by the stopping test and have no
A-suffix. Since DF^(-1)=CT, with C commuting with T, the residual is
C^p T^p. The second block consumes T^p and then the full ordinary sorting
suffix of the last C. Its resulting window is

    w(X) = increasing signed window with negative absolute labels
           {k+1,...,r} union X, initially X={2,...,k-1}.

This is the full second block: R(C)=L(C)={a,e_k}, and both atoms are in
L(w(X)) since 1,k are positive and 2,k+1 negative. The residual after
the first two blocks is C^(p-1) w(X). Notice that products in this and
subsequent formulas are products of positive lifts; their factorization
is not asserted to be reduced as one Coxeter word.

## 4. Outer passes

Let f_0=a and f_1=a'. For odd k set C_b=theta^b(C), Q_b=theta^b(Q),
b=0,1. Then C_b=Q_b H since theta fixes H. Also H C_b=C_(1-b) H by
(2) and the transport relation on Q_b. Directly from the windows,

    R(C_b)=L(C_b)={f_b,e_k},       L(Q_b)={f_b}, R(Q_b)={f_(1-b)}.

For even k only b=0 occurs: C_0=C, Q_0=Q have the same displayed sets
for C_0 and L(Q_0)=R(Q_0)={a}, and H commutes with Q. At the beginning
of pass j, 1<=j<=p, the residual has form

    U C_b^v w(X),                     v=p-j.                      (4)

U is a (possibly empty) product of core Q factors with every neighboring
atomic boundary matching, and R(U) is contained in {f_b}. In even k,
b=0, X={2,...,k-1}, U=Q^(j-1). In odd k, set

    h = (j-1) modulo (k-2),   b = h modulo 2,    t=k-1-h.

For b=0 let X={2,...,t}; for b=1 let X={1,...,t}. Here t is even
and at least 2 in the former case, odd and at least 3 in the latter.
In either parity the prefix U C_b^v has right atoms among {f_b,e_k},
by the stopping test. Section 3 established (4) for pass one.

Start with alpha,beta in that order, always working on the last window.
Each pair flips to positive the two greatest remaining negative absolute
labels, then sorts all slots. Take n/2 pairs in even k and (n+1)/2 pairs
in odd k. In the former case only exterior labels are removed. In the
latter, the last pair consists of the single remaining exterior label
k+1 and the largest core negative t. Sorting the last pair ends with a
core simple z whose negative set is X (even case), or X minus {t} (odd
case), in increasing order. All exterior slots of z are fixed.

We check that these operations really are parabolic tails of (4), not
merely factors of its last simple. At every intermediate increasing
window the positive k and the still negative k+1 ensure e_k in L.
Likewise f_0 lies in L because 1 is positive and 2 negative; for b=1,
labels 1 and 2 are both negative, so f_1 lies in L. The same tests
hold immediately after each alpha as long as these signs persist. If
k+1 has just become positive in even k, it occupies slot 1 and k is
in a later slot. In odd k at the last alpha, k was in slot k+1 just
beforehand (one exterior negative, all k core labels next, with k last);
it is unchanged there, whereas k+1 moves into the first k slots.
Thus e_k remains a left descent. The sole exceptional fork sign test is
b=0,t=2 at this final alpha: label 2 has just moved into slot 1, while
1 is farther right, again giving f_0. The stopping test makes every
alpha and every beta prior to the final beta maximal. Each is nonempty:
before an alpha the first two entries are negative; after it the positive
first entry has either a negative following it or a smaller positive
following it (at the last odd boundary t is at least 2). More directly,
the last beta at the exterior boundary always has an e_k left divisor of
its preceding residual and must change it, since its sorted result fixes
the exterior, whereas k+1 was in the first k slots. **Final ordinary boundary rule.** Reaching the sorted core word z ends the
current ordinary block if and only if the *whole* residual has no further
B-suffix. In particular, when z=1 and a nontrivial prefix remains (as in
odd k with t=2), the same active ordinary block continues by consuming that
prefix rather than closing at z.

If v>0 in even k, write

    U C^v z = U Q C^(v-1) H z.

Sorting the simple H z restores w(X), with all exterior signs negative
and the core signs unchanged. The resulting state is (4) for j+1,
and its last simple has no B-suffix; the descent test from Section 3
therefore ends this same beta block.

If v>0 in odd k and t>2, transport gives instead

    U C_b^v z = U Q_b C_(1-b)^(v-1) H z.

Left multiplication by H changes the sign of core label 1 and appends
the negative exterior entries. Sorting H z gives precisely the window
w(X') for X'=(X minus {t}) symmetric-difference {1}. This is the next
interval, with b replaced by 1-b and t by t-1. The new U ends in a
Q_b with right atom f_(1-b). The two left descents of w(X') certify
maximality at this ordinary block boundary, just as at (4). In the
remaining case t=2, b=0, the core z is the identity. Sort the last C_0
of U C_0^v directly, with no new Q appended. This restores the initial
w({2,...,k-1}) and restarts the cycle with b=0. The previous U already
ended in f_0 if nonempty. This proves (4) throughout. It also covers
n=1: the only exterior label is paired with t and no preliminary pair
is needed. For k=3 we have t=2 in every pass, so every nonfinal
pass resets and the terminal core is the identity.

## 5. Exhaustion of the core

In pass p we have v=0. The last ordinary block has reached U z, with z
in increasing order. For nonidentity z the atom f_b still lies in L(z):
the sign tests on 1,2 hold as before. Thus z ends this ordinary block
by the stopping test. All the rest takes place inside the core: standard
parabolics are closed under factors, and the two active core sets are
the two full lines through the distinct fork atoms.

Here are the elementary core counts needed for concatenation. With no
exterior block, let Z be the increasing window with negatives {2,...,m},
m odd >=3. A signed sort followed by an ordinary sort flips the two
largest negative labels; at the last pair {-3,-2} the intermediate
window is a. Hence Z takes m-1 blocks, starting signed, ending ordinary,
with final factor a. If the negatives are {1,...,m}, m even >=2, the
same rule applies until {-2,-1}: its signed sort gives the identity.
This Z takes m-1 blocks, starting signed, ending signed. The last factor
is a' (the window just before it is (-2,-1,3,...)). These statements
include their endpoints directly, and all intermediate sorts are
nontrivial by the displayed last windows and the remaining negatives.

In even k, the terminal z has m=k-1 in the first case. Q first sorts
ordinarily to this z, so Q itself takes k-1 alternating blocks starting
and ending ordinary. (Since k is even, k-1 is odd.) Its top factor is a.
For odd k, Q_0 is itself the increasing window with negatives {2,...,k}
and therefore takes k-1 blocks, from signed to ordinary, ending in a.
Its diagram image Q_1 takes k-1 blocks from ordinary to signed, ending
in a'. Equivalently Q_b starts in the line of f_(1-b) and ends with the
single atom f_b.

**Top-Atom Preservation Lemma.** Let P be a right-greedy product of
preceding Q-factors, s a current rightmost simple, and f its eventual top
atom. At every block boundary strictly before f is consumed, f left-divides
the remaining nonempty prefix of s while R(P) is contained in {f}, so the
stopping test prevents P from altering any earlier boundary; once f is
consumed, the first tail of the rightmost Q in P merges into the same
active line, and the same test protects every subsequent boundary.

Iterating this lemma across all adjacent Q-interfaces proves that adjoining
each Q produces exactly one overlap per join, with no spurious empty block
and no second overlap (and when z=1 in the terminal odd-k t=2 case, the
already active ordinary block initiates the merge directly with the first
ordinary tail of U if U is nonempty). This argument uses only maximality of
the unique greedy tails, never any shortest-expression claim.

For even k, the k-2 blocks of z are thus followed (in removal order)
by a net k-2 blocks for each of the p-1 factors Q, a total p(k-2).
Together with the first two blocks and pn exterior blocks, this is (1).

For odd k, put h=(p-1) modulo (k-2), t=k-1-h. Of the first p-1 passes
exactly floor((p-1)/(k-2)) were resets, so U has

    q=p-1-floor((p-1)/(k-2))

alternating Q factors. If t>2, z has negative set {2,...,t-1} or
{1,...,t-1}, respectively, and hence t-2 blocks with top atom f_b.
The net count still to remove is q(k-2)+t-2. If t=2, z=1 and the same
formula holds: the active ordinary block can consume the first ordinary
tail of U (if present), and the q strings of length k-1 join with one
overlap at every remaining interface. Counting only blocks *after* the
already active one gives q(k-2); if q=0 there are none. Substitution
of h gives q(k-2)+t-2=p(k-3). The breadth is therefore

    2+p(n+1)+p(k-3) = 2+p(r-2).

It is even, giving the depth in (1) and the asserted identity for every
p,t, independently of the two-atom sufficient condition. This proves
the theorem.

## References

[FG] J. Fromentin and E. Godelle, Alternating decomposition of a product
in a spherical type Artin-Tits monoid, arXiv:2609.04757v1 (2026),
https://arxiv.org/pdf/2609.04757v1 . In particular see Sections 2--4.

[P] P. Dehornoy, Alternating normal forms for braids and locally Garside
monoids, Journal of Pure and Applied Algebra 212 (2008), 2413--2439,
https://arxiv.org/abs/math/0702592 .

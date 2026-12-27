# Rational rank and lines through minimal integral points of the order-five bimagic variety

## Abstract

Every nonconstant rational bimagic square of order five has centered rank three or four. In fact zero row and column sums, a common row and column square sum, and the same square sum on just one permutation transversal suffice to exclude ranks one and two. Reduction modulo two leaves a single type of exceptional low-rank support; reduction modulo eight eliminates it. The bound is attained by a nonassociative integer square with repeated entries. A second result describes the affine lines of bimagic squares through all 160 labeled centered integer squares of line square sum two. No such line gives more than five different entries, even over the reals. Through each of the 32 rank-three points these lines fill exactly one four-dimensional centered linear subspace. A separate finite certificate excludes 25 different integers in an interval of span 45. Neither the higher-rank existence problem for distinct integers nor its real rank-two analogue is settled here.

## 1. Definitions and scope

A *line* in a square is one of its five rows, five columns or two principal diagonals, unless an affine line of matrices is explicitly meant. The first and second moments of a line are the sum and the sum of the squares of its entries. In a bimagic square both moments are independent of the line. Adding a constant to every entry or multiplying by a nonzero scalar preserves this property. Write $J$ for the all-ones matrix. For a square $Y$ of first moment $s$, its *centered rank* is the rank of $X=Y-(s/5)J$, not necessarily the rank of $Y$. Associativity is the condition that diametrically opposite entries have a common sum; none of our theorems assumes it.

The distinct positive integer problem was posed as Main Enigma 2 [1]. A rational counterexample to nonexistence could be scaled and translated to a positive integral square. Previous obstructions on the associative slice or for equal singular values do not settle arbitrary rational rank two. Our results do not use an arithmetic classification of any previously studied curve, and they do not assume that a rational matrix has rational singular vectors. Absolute priority or the present administrative status of a prize is not part of these assertions.

## 2. A rank obstruction without singular vectors

**Theorem 1.** Let $X$ be a nonzero rational $5$ by $5$ matrix. Suppose its row and column sums vanish and its row and column square sums have a common value $R$. Suppose furthermore that for *one* permutation $\pi$ the sum $\sum_i X_{i,\pi(i)}^2$ equals $R$. Then $\operatorname{rank}X\ge3$. In this statement no first moment is required on that transversal.

**Proof.** Clear denominators and divide by the greatest common divisor of all entries. Use $X,R$ below for this primitive integral representative and its square sum. At least one entry is odd. Let $M$ be its binary matrix of odd entries. A zero first moment implies that each row and column has even weight. Squares are $0$ or $1$ modulo four, so each such weight is congruent to $R$ modulo four. In particular $R$ is even.

If $R\equiv2\pmod4$, every row and column has weight two. Regard $M$ as the biadjacency matrix of a simple bipartite graph. Every component is a cycle with at least two vertices on each side. The binary equation $Mv=0$ equates the two column coordinates incident to each row; consequently the coordinates are constant on each component and this is the entire right kernel. Five vertices on a side give at most two components. Thus the binary rank is either four (one cycle) or three (two cycles with two and three vertices on a side).

If $R\equiv0\pmod4$, the possible weights are zero and four. Counting all the ones by rows and by columns shows that the same number $h$ of rows and columns is nonempty, with $h=4$ or $5$. For $h=5$, $M=J-P$ for a permutation matrix $P$. Over the binary field its kernel consists precisely of the constant vectors: $Pv=Jv$ is a constant vector, and each constant vector works since the order is odd. Thus its rank is four.

It remains to exclude $h=4$. The ones form the full rectangle left after deleting one row $u$ and one column $v$. The transversal contains either three or four of its cells, according as it misses or contains $(u,v)$. Its weight must be zero modulo four, so it contains $(u,v)$. In row $u$ all entries are $2z_j$ with $\sum z_j=0$; their square sum is $4\sum z_j^2\equiv0\pmod8$. Hence $8\mid R$. Every row other than $u$ contains four odds, contributing four modulo eight. Its entry in column $v$ must therefore be $2$ modulo four. Column $v$ sums to zero, so its remaining entry $X_{uv}$ is zero modulo four. On the transversal there are four odds and the entry $X_{uv}$. Its square sum is four modulo eight, a contradiction.

In the surviving cases a binary nonsingular minor of size at least three is an odd, hence nonzero, integer minor. This proves the assertion. $\square$

**Corollary 2.** The only centered rational bimagic square of rank at most two is zero. The only uncentered rational bimagic squares of centered rank at most two are constant squares. Positive nonconstant rational examples have ordinary rank at least four: the constant line and its sum-zero complement give a direct sum, with eigenvalue $s$ on the former and the centered map on the latter. Centering already puts an upper bound of four on the centered rank.

For sharpness take the following centered integer example:
$$
 A=\begin{pmatrix}
 1&0&0&-1&0\\
 0&0&1&0&-1\\
 0&0&-1&0&1\\
 -1&1&0&0&0\\
 0&-1&0&1&0
 \end{pmatrix}.
$$
Each of the twelve lines has exactly one $+1$ and one $-1$. Its support has two cycle components, and $Av=0$ over the rationals equates the coordinates on each component. Its rank is three. It is not associative: the upper left and lower right entries do not sum to twice its center. Adding two gives positive entries but only three values. Rank four is also attained: $J-5P$ has rank four and moments $(0,20)$ on every line whenever $P$ meets each principal diagonal once. The support permutation $(0,2,4,1,3)$, in zero-based row order, is one example.

### Binary supports for the full problem

In a full primitive centered square, all twelve lines have the same odd count $k=2$ or $4$. Only the assertion about the diagonals for $k=4$ needs further proof. If a diagonal had weight zero, its five entries would be the five unique even entries of the rows. The square of each such even entry has the same residue $b=R-4$ modulo eight. The diagonal would have residue $5b=b$ modulo eight, since $b$ is zero or four. A row has residue $4+b$, which is impossible.

In the $2$-regular case it is helpful to distinguish three ranks side by side: for $C_4 \cup C_6$ ($600$ supports), the binary support rank is $3$, the $\mathbb{Q}$-rank of the $0/1$ support is $4$, and the $\mathbb{Q}$-rank of an alternating signed lift $P-Q$ is $3$; for $C_{10}$ ($1{,}440$ supports), these three ranks are $(4, 5, 4)$; for $J-P$ ($120$ supports), the binary and $0/1$ $\mathbb{Q}$-ranks are $(4, 5)$. Theorem 1 uses only the nonvanishing binary minor (never inferring a signed integer rank directly from a $0/1$ $\mathbb{Q}$-rank). Here is the complete list by type of *candidate* supports, counted with cell labels fixed. Different supports are not identified by symmetry.

| odd count per line | binary rank | number |
|---|---:|---:|
| two | three | 24 |
| two | four | 160 |
| four | four | 20 |

To reproduce the count take each ordered five-tuple of row masks of weight $k$ out of five, retain tuples with the same weight on each column and both diagonals, and count the dimension of their binary row span. There are $10^5$ tuples to inspect for $k=2$ and $5^5$ for $k=4$. The table gives necessary patterns rather than integral lifts. A rank-three rational square must have one of the first 24 masks; a mask of binary rank three does not imply that the rational rank is three.

## 3. Real pencils through the least nonzero integral shell

The least positive second moment possible for a centered integer square is two. Such squares are precisely $A=P-Q$, where $P,Q$ are disjoint permutation matrices and each meets each principal diagonal in exactly one cell. Indeed an integer line with first moment zero and second moment two is one $+1$, one $-1$, and three zeroes. The description is reversible. In the following, a *pencil through* $A$ is a family $A+tB$ bimagic for every real $t$. We can center $B$ without affecting its number of distinct labels on any one array.

**Theorem 3.** Every array in every such pencil has at most five distinct values. At each rank-three anchor $A$, the union of all these pencils with centered $B$ is precisely a single four-dimensional linear subspace. A cellwise assignment of five labels with sum zero to a fixed decomposition into five diagonal transversals parametrizes that subspace.

**Proof.** Compare coefficients in the moment polynomials in $t$. The direction $B$ is bimagic, and $\sum_{ij\in\ell}A_{ij}B_{ij}$ is independent of $\ell$; conversely these are sufficient. Write the common mixed moment as $d$. On every line the label of $B$ in its positive cell minus the label in its negative cell is $d$. On a connected component of the bipartite support this forces one constant positive-cell label $a$ and one constant negative-cell label $a-d$. To see the propagation, transfer equality from a positive edge to the negative edge at either vertex, then to the next positive edge.

A single cycle needs no more argument. In the two-cycle case each principal diagonal has its positive and negative edges in different components (finite verification below). Its mixed moment therefore makes the two positive labels equal across components as well. Thus all positive and all negative cells have respectively labels $a,b$ throughout the board.

On the complementary cells each row and column has a triple of labels with the same first and second moments $U,V$. Two such triples sharing one value $x$ have the same multiset: their other two entries have sum $U-x$ and product $((U-x)^2-(V-x^2))/2$. The complement is a simple three-regular bipartite graph on five vertices per side and is connected: every component would require at least three vertices per side. Adjacent row and column triples share a cell, so the triple is globally constant as an unordered multiset. This proves the five-value bound for $A+tB$: the two distinguished labels become $1+ta,-1+tb$, and the three remaining labels are multiplied by $t$.

Each diagonal has the same residual triple too. In fact all its labels belong to the same set of at most three residual values; cardinality, first and second moments determine the multiplicities on that set by a Vandermonde system, including the cases of one or two distinct values. If the three values are distinct, each is supported on a matching meeting both diagonals once. If exactly two are distinct, the singleton value is supported on such a matching. If all coincide no matching needs to be chosen.

It remains to check a small, explicit incidence statement. Let $L$ be the set of permutations meeting both diagonals once and disjoint from $P,Q$, and $T$ the set of unordered, pairwise disjoint triples in $L$. The following table comes from at most $\binom{20}{2}$ pairs. Counts are for unordered anchors before choosing their sign.

| rational rank of $P-Q$ | size of $L$ | size of $T$ | number of pairs |
|---:|---:|---:|---:|
| 3 | 3 | 1 | 16 |
| 4 | 3 | 1 | 32 |
| 4 | 4 | 1 | 16 |
| 4 | 6 | 2 | 8 |
| 4 | 1 | 0 | 8 |

For reproducibility, the exact enumeration is specified here in zero-based notation. Make the lexicographically ordered list of all permutations $p$ of $(0,1,2,3,4)$ with exactly one $p_i=i$ and exactly one $p_i=4-i$. For each $p<q$ in the list require $p_i\ne q_i$ for all $i$. Put $\sigma(i)=q^{-1}(p_i)$ and $C=\{i:\sigma^2(i)=i\}$. The rank is $5$ minus the number of cycles of $\sigma$, so the rank is three precisely when $C$ is nonempty. For either $f(i)=i$ or $f(i)=4-i$, let $u,v$ be the unique indices with $p_u=f(u),q_v=f(v)$. Exactly one of $u,v$ belongs to $C$ in all sixteen rank-three pairs. A short independent list for this last check is below, in the format $p,q:C$; a string denotes the permutation in row order.
~~~
02413 34201:12    03142 34201:24    03421 10243:23    04312 10243:24
10243 23104:02    10243 24130:02    10243 31420:23    10243 32014:12
10243 41302:24    10243 42031:12    12430 34201:12    13024 34201:23
20314 34201:02    21340 34201:02    34201 40132:24    34201 41023:23
~~~
Form $L$ by the same disjointness test and count triples with all three pairwise tests true. In rank three the three members of $L$ necessarily constitute the unique completion. We emphasize that unique Latin decomposition into five admissible matchings is asserted **only at the $32$ rank-three anchors** (at rank-four anchors, repeated residual directions need not refine into five admissible permutations, as $8+16=24$ single-matching directions do not extend to a full triple). Moreover, five distinct values is an upper bound (coincidences can yield fewer values), and affine lines through a rank-three anchor do not stay inside the rank-three locus (as shown by the rank-$4$ rational pencil below). Even when the residual values repeat at a rank-three anchor, the singleton matching, if needed, is one of these three. Every $B$ is therefore constant on each of the same five disjoint matchings. Conversely, any assignment of five labels on these matchings is bimagic and has constant mixed moment with $A$. The five indicator matrices are independent by disjoint support; centering imposes the single relation that the labels sum to zero. This proves the dimension and the equality of sets asserted. $\square$

For the displayed rank-three example this is an explicit rational construction as well: take the five zero-based support permutations $02413,34201,13024,21340,40132$ in that order, and assign arbitrary rational labels $a,b,c,d,-a-b-c-d$. For a concrete pencil take the direction labels $(-7,-3,1,4,5)$, with the anchor labels $(1,-1,0,0,0)$. Expansion of the upper left four-by-four determinant of $A+tB$ gives
$
t(20-120t+720t^2-1461t^3).
$
The cubic has no root modulo seven and its leading coefficient is a unit there, so it has no rational root (a rational root in lowest terms cannot have denominator divisible by seven). The rank is three at zero and four at every other rational parameter. At $t=1$, adding seven gives the five labels $1,3,8,11,12$, once each on every line, with moments $35,339$. This is a nonassociative positive integer example, not a distinct-entry square. The theorem rules out all straight lines through these base points, not nonlinear rational curves or deformations based at other points. A symmetric array cannot itself have 25 distinct entries, since transposed off-diagonal cells agree; breaking the symmetry is a different question.

## 4. A certified interval bound

**Theorem 4 (finite).** If $Y$ is an integral bimagic square with 25 distinct entries and $g$ is the gcd of all pairwise entry differences, then $\max Y-\min Y\ge46g$.

**Normalization.** Subtract the minimum and divide by $g$, then call the resulting integer array $Y$, with minimum zero, first moment $s$, and gcd of differences one. The integral centered matrix $5Y-sJ$ has entry gcd dividing five, since it divides all the differences $5(Y_{ij}-Y_{kl})$. Its primitive rescaling thus uses an odd divisor. The parity pattern of $Y$ is either the primitive centered odd pattern or its complement. In particular every row and column has the same odd count $k$ in $\{1,2,3,4\}$. The elementary parity bound alone gives span at least 28: there are at least fifteen integers of one parity. In the one-versus-four class the corresponding span bound is 38. We improve these by an exact, finite incidence test; no comparison with historical height records is intended.

**Certificate.** Let the universe be $\{0,\ldots,45\}$. Partition all its five-element subsets into buckets indexed by $(s,R,k)$: the sum, the sum of squares, and the odd count. Discard buckets with $5k$ greater than the available odds or $5(5-k)$ greater than the available evens. Also discard buckets of fewer than ten members, because five distinct row sets and five distinct column sets are necessary in an all-distinct board.

Take a bucket and one member $a$ containing zero as the designated row. For each $p\in a$ list all possible columns $c$ in the bucket with $a\cap c=\{p\}$. A *spine* is retained if all five lists are nonempty. Pick one set from each list with the five chosen sets pairwise disjoint. Call this a *fan*; its union $V$ has 25 symbols. Ordering the lists by increasing size merely speeds enumeration. With the first column fixed, its other four symbols index the remaining rows. A possible row $z$ must be disjoint from $a$, contained in $V$, belong to the same bucket, meet each column exactly once, and contain its assigned first-column symbol. Choose disjoint such rows for the first three symbols. Then the fourth row is forced: $V$ minus the designated row and those three rows. Test membership in the fourth candidate list. Every normalized board yields these sets; conversely a successful test yields a grid with the two row and column moments, although its diagonals have not yet been checked. It is therefore safe to discard the diagonal conditions at this final stage.

| retained designated rows | disjoint five-column fans | completed grids |
|---:|---:|---:|
| 27,815 | 28,244 | 0 |

These are algorithmic counts, not orbit counts. An independent standalone zero-float Python 3.9+ verifier (`verify_boyer2_rational_rank2_and_span46.py`, bundled alongside this manuscript, tested in both `-B -S` and `-B -S -O` modes with `18/18` physical source mutants killed) reproduces the entire finite enumeration over the exact universe $\{0,\ldots,45\}$ ($\binom{46}{5} = 1{,}370{,}754$ five-element subsets, $104{,}628$ parity-filtered nonempty buckets, $27{,}815$ retained designated rows, $28{,}244$ disjoint five-column fans, $0$ completed grids). A positive incidence-control catalog consisting of the ten rows and columns of a labeled $5$ by $5$ grid (testing the exact-cover incidence solver on a fixed known grid catalog rather than equal-moment bucketing) returns two rooted completions (the two choices of orientation at the distinguished zero), while deleting one column returns $0$. The same complete procedure with exact integer bit sets produces the table, proving the finite assertion. There is no extrapolation beyond the stated span. In the original units a positive example would therefore have maximum at least $1+46g$.

## 5. Consequences and limits

The rational rank-two route is closed, including unequal singular values and arbitrary rational row and column planes. Rank three is not empty; within it the signed shortest vectors lead only to five-label straight-line constructions. A distinct solution, if one exists, must use rational centered rank three or four, lie outside the lines studied above, and pass the normalized interval bound. No conclusion about real unequal-singular-value rank two, about all rational points of higher rank, or about global nonexistence follows from these arguments.

## Reference

[1] C. Boyer, *What are the smallest possible magic squares? Twelve enigmas for the 21st century* (`multimagie.com`, 6 April 2010, Main Enigma #2), [PDF](http://www.multimagie.com/English/MagicSquaresEnigmasE.pdf) and [Smallest bimagic square using distinct integers](http://www.multimagie.com/English/Smallestbi3_7.htm); see also *Win money with magic squares*, Plus Magazine, 4 May 2010, [article](https://plus.maths.org/content/win-money-magic-squares).

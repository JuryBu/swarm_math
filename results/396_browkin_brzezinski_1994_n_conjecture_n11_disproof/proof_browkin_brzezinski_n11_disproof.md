# An eleven-term counterexample to the Browkin–Brzeziński exponent

**Abstract.** We give an explicit sequence of primitive integral eleven-tuples, of unbounded height and with no vanishing proper subsum, for which the lower limit of the logarithmic height-to-radical quotient is at least 18. The exponent predicted by Browkin and Brzeziński is 17. The construction combines three power-sum identities on the four lines \(X,Y,X-Y,X+Y\). A harmonic change of variables gives a second specialization. Elementary 2-adic arguments prove nondegeneracy of both families at every power of two. Exact subsum certificates cover both families, and two small exponents furnish examples of quality greater than 17 and 18, respectively. We determine the scope of a two-slot uniqueness phenomenon and give an independent finite proof of the known sharp four-point five-term circuit degree bound in the harmonic case.

## 1. Statement

For nonzero integers \(a_1,\ldots,a_n\) of sum zero, write
\[
 H=\max_i|a_i|,\qquad R=\prod_{p\mid a_1\cdots a_n}p,\qquad Q=\log H/\log R.
\]
Call the tuple admissible if its collective gcd is one and none of its nonempty proper subcollections sums to zero. Pairwise coprimality is **not** required. In §2 of [Browkin–Brzeziński, *Math. Comp.* 62 (1994), 931–939](https://doi.org/10.1090/S0025-5718-1994-1218341-2), the proposed largest limit value for fixed \(n\) is \(2n-5\); their Theorem 1 supplies the lower bound. The corresponding proposed upper estimate is \(H\ll_{n,\epsilon} R^{2n-5+\epsilon}\) for every \(\epsilon>0\).

**Theorem 1.** For \(n=11\), the upper estimate fails for every \(0<\epsilon<1\); moreover, the set of qualities \(Q\) attained by admissible eleven-tuples either is unbounded or possesses an accumulation point (limit point in \(\mathbb R\)) at least \(18\). More precisely, either table below, evaluated at \((X,Y)=(2^k,1)\), gives an admissible tuple for every \(k\ge1\) after division by its collective gcd \(g_k\). In Family A, \(g_k=11\) if \(5\mid k\), and is 1 otherwise. In Family B, \(g_k=13\) if \(6\mid k\), and is 1 otherwise. In each family the normalized quality satisfies \(\liminf_{k\to\infty}Q\ge18\); in particular one may use \(k\equiv1\bmod 30\) without any division. The proof makes no use of an arithmetic \(abc\) theorem, probabilistic assumptions on radicals, or a priority claim.

## 2. Two tables and their derivation

A row \((w;a,b,c,d)\) denotes exactly \(w X^aY^b(X-Y)^c(X+Y)^d\). The signs are part of the coefficients.

| \(i\) | Family A: \(w\) | \((a,b,c,d)\) | Family B: \(w\) | \((a,b,c,d)\) |
|---:|---:|:---|---:|:---|
|1|13|(0,0,7,29)|11|(0,0,5,31)|
|2|−13|(0,0,29,7)|−11|(0,0,31,5)|
|3|720896|(5,31,0,0)|−2288|(2,2,9,23)|
|4|−720896|(31,5,0,0)|2288|(2,2,23,9)|
|5|9371648|(23,9,2,2)|−13631488|(29,7,0,0)|
|6|−9371648|(9,23,2,2)|13631488|(7,29,0,0)|
|7|−572|(1,1,17,17)|−572|(1,1,17,17)|
|8|−45760|(3,3,15,15)|1916928|(7,7,11,11)|
|9|−304128|(5,5,13,13)|311427072|(13,13,5,5)|
|10|−7667712|(11,11,7,7)|749731840|(15,15,3,3)|
|11|9371648|(17,17,1,1)|149946368|(17,17,1,1)|

In each column all exponent sums are 36 and the exponent vectors are distinct. Unique factorization into the four nonproportional linear forms proves distinctness even up to scalars. No term vanishes at \(X=2^k,Y=1\) for \(k\ge1\).

Put \(U=XY,\ V=X^2-Y^2,\ M=18\). For \(d=M-\alpha-\beta>0\) set
\(c_j(d)=\frac d{d-j}\binom{d-j}{j}\) for \(0\le j\le\lfloor d/2\rfloor\).
For \(p,q\) the sequence \(p^d+(-q)^d\) has initial terms \(2,p-q\) and recurrence with multipliers \(p-q,pq\). The recurrence (or induction on \(d\)) gives \(\sum_j c_j(d)(p-q)^{d-2j}(pq)^j\). Let \(T_1,T_2\) denote **left minus right** of the respective identities
\[
\begin{split}
U^\alpha V^\beta[(X+Y)^{2d}+(-1)^d(X-Y)^{2d}]
 &=\sum_j c_j(d)4^{d-2j} U^{\alpha+d-2j}V^{\beta+2j},\\
U^\alpha V^\beta[X^{2d}+(-1)^dY^{2d}]
 &=\sum_j c_j(d) U^{\alpha+2j} V^{M-\alpha-2j}.
\end{split}
\]
Indeed take \((p,q)=((X+Y)^2,(X-Y)^2)\) and \((X^2,Y^2)\), respectively (the same two square substitutions used in [Henriksson, 2026, §2](https://doi.org/10.5281/zenodo.25649772) for ten terms). With this convention A is the coefficient collection in
\[
13T_1(0,7)-11\,2^{16}T_2(5,0)+143\,2^{16}T_2(9,2),
\]
and B that in \(11T_1(0,5)-2288T_1(2,9)-13\,4^{10}T_2(7,0)\).
The three pairs of boundary monomials produce the first six entries up to ordering. Collecting the interior powers \(U^aV^{18-a}\) leaves \(a=1,3,5,11,17\) for A and \(a=1,7,13,15,17\) for B. In particular **both** sums are the zero polynomial, not just zero at the sample points. As a direct coefficient check, at \(Y=1\) the coefficient of \(t^\ell\) of a row is
\[
  w\sum_{i+j=\ell-a}(-1)^{c-i}\binom ci\binom dj,
\]
where binomials outside range are zero. Homogeneity makes these 37 coefficients a complete test in two variables.

The harmonic substitution \(\sigma(X,Y)=(X-Y,X+Y)\) sends a row to
\((w(-2)^c2^d;d,c,a,b)\). Applied to table A, the new rows, as a multiset, are exactly \(2^{16}\) times table B. This is the relevant element of the dihedral symmetry of the four projective points. It does not take the integer specialization \((2^k,1)\) to itself; hence the arithmetic checks for B are separate.

## 3. Primitivity, height and radical

Write \(t=2^k\). Row A3 has magnitude \(11\,2^{16}t^5\) and A1 is odd. Thus the **only** possible common prime is 11, with multiplicity at most one. It divides A1 precisely when \(t^2\equiv1\bmod 11\). If it does, every row is a multiple of 11: rows A3–A4 already are, and all others involve both \(t-1,t+1\). Similarly B6 has magnitude \(13\,2^{20}t^7\), B1 is odd, and the only possible common prime is 13, to exponent at most one. The same argument uses B5–B6 as pure-power rows. The orders of 2 modulo 11 and 13 are 10 and 12. For 11, \(2^5=-1\bmod 11\) and \(2^2\ne1\); for 13, \(2^6=-1\bmod 13\) and \(2^4\ne1\). This gives exactly the two gcd formulas. It also explains why checking only primes dividing \(t-1\) without checking the pure-power terms would be unnecessary and insufficient.

For each table the prime support of its coefficients is exactly \(\{2,3,5,11,13\}\). For clarity the absolute values of the distinct coefficients, in row order and without repetitions, factor as follows:
\[
\begin{array}{l|l}
 A&13,\quad 2^{16}11,\quad 2^{16}11\,13,\quad 2^2 11\,13,\quad
 2^6 5\,11\,13,\quad 2^{10}3^3 11,\quad 2^{16}3^2 13\\
 B&11,\quad 2^4 11\,13,\quad 2^{20}13,\quad 2^2 11\,13,\quad
 2^{14}3^2 13,\quad 2^{20}3^3 11,\quad 2^{20}5\,11\,13,\quad 2^{20}11\,13 .
\end{array}
\]
Thus the literal coefficient-support product (including 2) is **4290**, not 1430. For the raw tuple one has the exact formula
\[
R_{\rm raw}=\operatorname{rad}\bigl(4290(t^2-1)\bigr)
           =\operatorname{rad}\bigl(1430(t^2-1)\bigr)\mid1430(t^2-1),
\]
since \(3\mid4^k-1\), and both linear factors actually occur. Division by \(g_k\) cannot enlarge \(R\). In fact it does not change \(R\) here: when the exceptional prime divides \(t-1\) or \(t+1\), the positive powers in row 1 give it valuation greater than one before division.

Only rows 1 and 2 have \(b=0\) and hence nonzero \(t^{36}\)-coefficient. Thus \(H_{\rm raw}\sim c\,t^{36}\), with \(c=13,11\) respectively. More exactly, for either table the raw height equals row 1 for every \(k\ge2\): row 1 dominates row 2 since \(t+1>t-1\). For \(t\ge 2^{31}\) it is at least \(c\,t^{36}(1-36/t)\) by Bernoulli; every other row besides 2 has magnitude at most \(2^{30}t^{35}(1+1/t)^{36}\le 2^{31}t^{35}\), using \(\binom{36}{j}\le36^j\). This proves dominance there; \(2\le k\le30\) are exact integer comparisons in the finite certificate below. For \(k=1\) the respective maxima are \(|{\rm A4}|=1548112371908608\) and \(|{\rm B5}|=7318349394477056\). Normalized height equals the raw height divided by \(g_k\).

## 4. All proper subsums

Here is a non-computational proof for Family A, following the two-odd-term parity-and-complement valuation strategy used in [Henriksson, 2026, §2](https://doi.org/10.5281/zenodo.25649772) (the new arithmetic content here is the eleven-term three-copy cancellation together with the equal-order merging for Family B below). Its only odd terms are A1 and A2. The nine even terms have 2-adic orders, in increasing order,
\[
 k+2,\ 3k+6,\ 5k+10,\ 5k+16,\ 9k+16,\ 11k+16,\ 17k+16,\ 23k+16,\ 31k+16.
\]
The smallest order in any nonempty subcollection of these nine occurs once, so its sum is nonzero. One odd term gives an odd sum. If a proper zero subsum contained both odd terms, its nonempty complement would be a zero subsum consisting entirely of even terms. This proves admissibility in A for every \(k\ge1\) with the stipulated gcd normalization.

Family B also has a short proof. Only B1 and B2 are odd. Among the even terms B3 and B4 have the same order \(2k+4\); all other orders are
\[
 k+2,\ 7k+14,\ 7k+20,\ 13k+20,\ 15k+20,\ 17k+20,\ 29k+20.
\]
If exactly one of B3,B4 occurs its order is distinct from this list. If both occur, combine them: up to sign, their sum is \(2288t^2(t^2-1)^9((t+1)^{14}-(t-1)^{14})\). The last factor divided by \((t+1)^2-(t-1)^2=4t\) is a sum of seven odd terms, hence odd. The combined order is therefore \(3k+6\), also distinct from the displayed orders. Every nonempty even subcollection consequently has a unique lowest-order contribution after this optional grouping. The parity and complement argument for A now applies unchanged.

We give full finite certificates for **both** tables. Number subsets by the mask \(m=\sum_{i\in I}2^{i-1}\); proper nonempty masks are \(1,\ldots,2046\). Start with a list consisting of the zero coefficient vector of length 37. For each row \(v\) in order append the list of all old vectors plus \(v\), retaining the old list. Induction on the number of rows gives the vector \(P_m\) of the subset polynomial at index \(m\), without any test depending on a rounded value. Form the following maxima:
\[
 b(P)=1+\frac{\max_{j<e}|P_j|}{|P_e|},\qquad e=\max\{j:P_j\ne0\},
\]
with empty maximum zero. If a root has modulus \(r>1\), then \(|P_e|r^e\le\max_{j<e}|P_j|(r^e-1)/(r-1)\); thus no root can have modulus greater than \(b(P)\). The following are exact maxima of these **rational** bounds, not estimates of the largest actual root.

|Table|Zero proper vectors|Maximum \(b(P)\)|Number attaining it|Least mask attaining it|Leading coefficient; a maximal lower coefficient|
|:---|---:|---:|---:|---:|:---|
|A|0|42615237|64|321|\([t^{36}]=13,\ [t^{17}]=553998068\)|
|B|0|302950109|16|717|\([t^{36}]=11,\ [t^{17}]=3332451188\)|

For reproducibility, the complete finite computation, apart from the coefficient formula of §2 and ordinary exact fractions, is:

~~~text
S := [zero vector]; for each of the 11 rows v: S := S followed by [z+v : z in S]
check S[2047] = 0
for m = 1,...,2046:
    check S[m] != 0; update the exact maximum b and its attaining masks
for k = 1,...,30:
    A := [0]; for each row value v(2^k,1): A := A followed by [z+v : z in A]
    check A[2047] = 0; count zero entries at indices 1,...,2046
~~~

The count in the final line is zero for every \(k=1,\ldots,30\) in both tables (61,380 tests per table). Since the respective maxima are \(<2^{26}\) and \(<2^{29}\), this proves nonvanishing at **every** positive exponent. The valuation proofs make the main disproof independent of this finite enumeration. Multiplying all terms by the same nonzero rational does not affect any zero-subsum test.

## 5. The exponent and finite certificates

The primitive heights tend to infinity since \(g_k\le13\). Their radicals are \(>1\) and at most \(1430(2^{2k}-1)\). Consequently
\[
 \liminf_{k\to\infty}\frac{\log H}{\log R}
 \ \ge\ \lim_{k\to\infty}\frac{36k\log 2+O(1)}{2k\log2+\log1430}=18.
\]
In fact \(H/R^{17+\epsilon}\gg_\epsilon 2^{(2-2\epsilon)k}\to\infty\) for \(0<\epsilon<1\). To address Browkin and Brzeziński's literal formulation in terms of accumulation points of the **set** of distinct quality values (since infinitely many tuples do not by themselves preclude only finitely many distinct values of \(Q\)), restrict \(k>5\) to primes. For every prime \(k>5\) neither \(5\mid k\) nor \(6\mid k\), so both families are already primitive and share the exact same radical \(R_k=\operatorname{rad}(1430(4^k-1))\). For every prime \(p\mid 2^k-1\), the multiplicative order of \(2\) modulo \(p\) divides the prime \(k\) and is not \(1\), hence equals \(k\), forcing \(p\equiv 1\pmod k\) and in particular \(p\ge k+1\); thus \(R_k\to\infty\). Meanwhile, for \(k\ge 2\) the ratio of heights is
\[
 \frac{H_A(k)}{H_B(k)}=\frac{13}{11}\left(\frac{t-1}{t+1}\right)^2\longrightarrow\frac{13}{11}>1.
\]
Hence the quality difference \(Q_A(k)-Q_B(k)=\log(H_A(k)/H_B(k))/\log R_k\) is strictly positive for all sufficiently large primes \(k\) and tends to \(0\) as \(k\to\infty\). If the combined set of values \(\{Q_A(k),Q_B(k): k>5\text{ prime}\}\) were finite, a nonzero difference could not tend to zero; therefore infinitely many distinct quality values occur. Since both sequences have \(\liminf\ge 18\), either this set of qualities is unbounded (already refuting boundedness) or it is bounded and hence contains a convergent subsequence of pairwise distinct values whose limit is an accumulation point \(\ge 18\). This completes the proof of Theorem 1 without invoking any \(abc\) hypothesis. The argument gives a lower limit bound, not a matching upper estimate by the same reasoning. If one additionally invokes the three-term \(abc\) bound for \(1+(t^2-1)=t^2\) (as in [Henriksson, 2026, §5](https://doi.org/10.5281/zenodo.25649772)), then \(t^2\ll_\delta(2\operatorname{rad}(t^2-1))^{1+\delta}\) for every \(\delta>0\). Hence \(\log R/\log t\to2\) and \(Q\to18\); this separate implication is not needed for the disproof. The finite examples alone would not disprove a limsup conjecture.

For Family A the following two indices are on the primitive progression \(5\nmid k\). In both rows \(H=13(2^k-1)^7(2^k+1)^{29}\).

| \(k\) | \(2^{2k}-1\), complete factorization | \(R\) | \(e\) | bit lengths of \(H,R^e\) |
|---:|:---|---:|---:|:---|
|18|\(3^3\cdot5\cdot7\cdot13\cdot19\cdot37\cdot73\cdot109\)|167980943130|17|652, 634|
|54|\(3^4\cdot5\cdot7\cdot13\cdot19\cdot37\cdot73\cdot109\cdot87211\cdot246241\cdot262657\cdot279073\)|264422525203162518119608609358430|18|1948, 1939|

Every displayed prime is verified by trial division through its integer square root; multiplication recovers \(2^{2k}-1\). The prime support of \(R\) adds precisely 2 and 11 to the distinct primes in each row. The verifier also divides every term by the listed primes to exhaustion and checks that every prime occurs. The bit lengths certify \(H>R^e\) by pure integer comparison. The second example illustrates the saving from the fourth power of 3 in \(2^{108}-1\); it does not imply a limsup strictly larger than 18.

## 6. When the top two slots cancel

**Theorem 2 (restricted three-copy uniqueness).** In this section we let \(M\) vary (rather than fixing \(M=18\) as in §2). Consider the two copies \(T_2(\alpha,0)\) and \(T_2(\alpha+4,2)\), with respective internal degrees \(2s+7\) and \(2s+1\), \(s\ge1\). A single nonzero rational multiple cancels the two highest interior slots of the **second** copy (not the highest slots of the first copy as a whole) against the matching slots of the first if and only if \(s=3\); the required multiple, subtracted from the first copy, is 13. This assertion alone does **not** determine \(M\): it gives \(M=\alpha+13\). Suppose additionally that \(\alpha\) is odd and a scaled \(T_1(0,\beta)\) cancels the lower slots \(\alpha+2,\alpha+4\) while contributing to neither of those two upper slots of the second copy. In this pattern one necessarily has \(\alpha=5,\ M=18,\ \beta=7\), and the resulting relation has eleven terms.

*Proof.* The upper two indices in the second copy are \(s-1,s\), matching \(s+1,s+2\) in the first. By cancellation of factorials in the formula for \(c_j\), the necessary and sufficient ratio equality is
\[
 \frac{c_{s-1}(2s+1)}{c_s(2s+1)}=\frac{s(s+1)}6
 =\frac{(s+5)(s+2)}{20}=\frac{c_{s+1}(2s+7)}{c_{s+2}(2s+7)}.
\]
All denominators are positive. Equivalently \(10s(s+1)-3(s+5)(s+2)=(s-3)(7s+10)=0\). At \(s=3\) the upper pairs are \((14,7)\) and \((182,91)\). Subtracting 13 copies changes the lower pair in the first copy from \((13,65)\) to \((13,52)\).

Set \(a=\alpha+2\), \(d_1=M-\beta\); the first \(T_1\) lower-slot index is \(j=(d_1-a)/2\). The next slot must occur, so \(j\ge1\); since \(d_1\) has the same parity as \(a\), absence at the first upper slot \(a+6\) forces \(d_1\le a+4\), hence \(j=1\) or 2. Here absence really forces this inequality: the \(T_1(0,\beta)\) slots run without gaps of their parity from 0 or 1 to \(d_1\). Its ratio at \(a+2\) versus \(a\) is
\[
 16\,\frac{c_{j-1}(d_1)}{c_j(d_1)}
 =\frac{16j(a+j)}{(a+1)(a+2)}=4 .
\]
For \(j=1\) this yields \(a=2\), excluded by odd \(\alpha\). For \(j=2\) it yields \(a=7\). Thus \(d_1=11,\alpha=5,M=18,\beta=7\). The coefficients in §2 realize the cancellations: of nine interior odd slots four disappear, and there are six distinct boundary terms. This is uniqueness within the stated configuration, not among arbitrary three-copy or eleven-term identities. \(\square\)

## 7. The fixed four-point five-term bound

Use \(S_4=\{X,Y,X-Y,X+Y\}\). Let \(D_{\max}(5,S_4)\) be the greatest degree of five homogeneous \(S_4\)-monomials times nonzero rational scalars having zero sum, no vanishing proper subsum, and no common nonconstant polynomial factor. A *circuit* means that every proper subset is linearly independent over the constant field. This is stronger than minimality of the particular zero sum. The upper bound and its sharpness for circuits at four points of arbitrary cross-ratio were already obtained by [D. Goel, Theorem 5(1) and Appendix F](https://hexagonmath.org/pdf/2612.02917v1); there are two harmonic equality classes. The following independent fixed-cross-ratio proof does not claim that result as new.

**Theorem 3.** \(D_{\max}(5,S_4)=10\).

### 7.1. Reduction to two degrees and one strict point

We include the degree estimate to specify precisely which nondegeneracy is used. For a circuit the classical comparison is [W. D. Brownawell and D. W. Masser, *Vanishing sums in function fields*, Theorem A and Corollary I, Math. Proc. Cambridge Philos. Soc. 100 (1986), 427–434](https://doi.org/10.1017/S0305004100066184). Their circuit bound gives \(\binom42(|S|+2g-2)=12\). One should not simply quote that corollary under the weaker no-proper-subsum hypothesis. Here is a direct argument covering both.

Let \(f_i\) be the five scaled monomials as sections of \(\mathcal O(D)\) on the projective line. In the circuit case differentiate their relation to orders \(0,1,2,3\) in a local coordinate and a common local frame. Make these the four rows of a matrix with five columns. The columns sum to zero, so its signed maximal minors coincide, up to a common choice of signs. A minor is a Wronskian of four independent polynomials and is nonzero: by constant row or column reduction choose a basis of distinct polynomial degrees, whose leading determinant is a nonzero Vandermonde.

For completeness, the same matrix construction works with *blocks* if the five entries are not a circuit. Start with a minimal dependent set \(C_1\) of size \(m<5\), its relation having no zero coefficient on its support. As long as the union \(I\) previously covered is proper, choose a circuit meeting both \(I\) and its complement. Such a circuit exists: the space of all constant relations is spanned by circuit relations (eliminate one nonzero coefficient using a circuit inside the support and induct). Without a crossing circuit, restricting the given relation to \(I\) would therefore be a relation, contrary to the subsum hypothesis. Use one block of rows per chosen relation: orders \(0,\ldots,m-2\) for the first; \(0,\ldots,l-1\) for a later circuit introducing \(l\) new indices. The entries of a row are the corresponding weighted derivatives, zero off that circuit. There are four rows in all and their column sum is zero. Deleting any column in the first circuit makes a block lower triangular matrix. Each diagonal block is a nonzero Wronskian, since the columns selected there form a proper subset of their circuit. Thus the same nonzero-minor argument applies, now with at least two nonempty blocks.

Let \(W\) be the common minor and \(w\) the sum of all differentiation orders. Under change of frame and coordinate \(W\) defines a section of \(\mathcal O(4D)\otimes K^w\): within each block the chain and product rules give a triangular transformation, with the common frame multiplier in each row and the coordinate derivative raised to the order of that row. Hence its total zero multiplicity is \(4D-2w\). If \(e_1,\ldots,e_5\) are the orders of the five forms at one of the four points, omit a column of order zero (one exists by primitivity). The determinant expansion gives
\[
 \operatorname{ord} W\ \ge\ \sum_i e_i-w .
\]
Summing over the four points gives \(4D-2w\ge5D-4w\), or \(D\le2w\). For a circuit \(w=6\). In the noncircuit case \(w=\sum_j\binom{h_j}2\) where \(h_j\) are the positive block sizes of total four; hence \(w\le3\), giving \(D\le6\).

For a circuit the leading term at the lower bound \(\sum_i e_i-6\) is, up to nonzero scalars, the Vandermonde of the four non-omitted orders (falling factorials of orders \(0,1,2,3\)). Repeated orders make the local excess at least one, also when the stated lower bound is negative. The sum of the four excesses is \(\le12-D\); zeros elsewhere only decrease the budget. At any point at least two orders are zero because the five forms sum to zero and have no common factor. For \(D=11,12\) at least three points have excess zero. At any one of these the orders must therefore be \(0,0,a,b,c\) with \(0<a<b<c\). The projective symmetries \(X\leftrightarrow Y\), \(Y\mapsto-Y\) and \((X,Y)\mapsto(X-Y,X+Y)\) permute the four points transitively; move one such *strict* point to \(X=0\).

### 7.2. Exact finite exclusion

Write \(t=X/Y\). Normalize each column near zero to the form \(t^a(1-t)^u(1+t)^v\), with \(a+u+v\le D\); the omitted \(Y\)-exponent is \(D-a-u-v\). At a strict point the two unit columns \(x,y\) must cancel in constant order. Their difference \(F=x-y\) has order either one or two: the logarithm of their ratio has first two coefficients \(\Delta v-\Delta u\) and \(-(\Delta u+\Delta v)/2\). If both vanished the columns would be identical. The bound 2 is attained, for example by \(1-(1-t)(1+t)=t^2\).

Now the strict orders force the remaining coefficients *successively*. Enumerate each unordered pair \(x,y\) at order zero, and let \((a,h)\) be the degree and coefficient of the first nonzero term of \(F=x-y\). For each normalized column \(z\) of order \(a\) form \(G=F-hz\). If zero, discard. Find its initial pair \((b,j)\); for each \(w\) of order \(b\) form \(E=G-jw\). If the first four columns share a factor omit this branch: a fifth balancing \(E\) must share it too. If \(E\ne0\), determine its first pair \((c,q)\); accept exactly when \(c>b\) and \(E=q r\) for a column \(r\) of order \(c\), with trivial common factor across all five. This is exhaustive: with distinct increasing positive orders no later term can change the next initial coefficient. Conversely a hit is a relation, not a dependence inferred from numerical proximity.

| \(D\) | unit pairs (order 1 / order 2 of difference) | nonzero \(G\) | nonzero \(E\) after common-factor pruning | primitive hits |
|---:|---:|---:|---:|---:|
|10|2050 / 95|116770|707250|6|
|11|2878 / 125|196515|1183425|0|
|12|3934 / 161|317112|1884943|0|

The degree-ten row is a positive control at a fixed strict point under our ordered-elimination convention (where the count `6` is the number of labeled hits in this convention, rather than Goel's Table 2 count of 18 labeled solutions or the 2 projective equivalence classes). For exact fast arithmetic the implementation represents a polynomial by its value at \(B=2^{96}\). Each input has coefficient \(\ell^1\)-norm at most \(L=2^{12}\). The norms of \(F,G,E\) are at most \(2L,2L(1+L),2L(1+L)^2\); subtraction of \(qr\) raises the last bound at most by a factor \(1+L\). All are \(<B/2\). Thus signed base-\(B\) digits recover initial coefficients without carry ambiguity: if the first term is \(q t^c\), the integer has 2-adic valuation in \([96c,96c+95]\), and its centered residue after division by \(B^c\) is \(q\). Equality at \(B\) implies equality of these polynomials by successive reduction modulo \(B\). The search uses no modular primality assumptions or probabilistic rank tests.

For the lower bound put \(z=t^2\) in the first explicit degree-10 identity listed in [D. Goel, Appendix F.2](https://hexagonmath.org/pdf/2612.02917v1):
\[
 z^5-(z-1)^5-1-5z^2(z-1)^2-5z(z-1)=0 .
\]
Homogenizing to degree 10 gives primitive columns with this support. Their span has dimension four: \(1,z^5,z^2(z-1)^2,z(z-1)\) have distinct degrees \(0,5,4,2\) before the injective substitution. All five coefficients are nonzero, so this is a circuit. This proves the theorem. A degree ceiling does **not** furnish an upper bound for the arithmetic quality of all specializations: an upper bound on the radical goes in the opposite direction.

## 8. Literature and scope

* **Three and four terms.** The integer three-term prediction is \(abc\); the function-field results for three and four terms in the 1994 paper are different statements. The finite triple \(2+109\cdot3^{10}=23^5\) is credited there to E. Reyssat (Remark 2 and Table 1). [C. L. Stewart and R. Tijdeman (1986)](https://doi.org/10.1007/BF01294603) give upper and lower estimates for triples; [M. van Frankenhuysen (2000)](https://doi.org/10.1006/jnth.1999.2484) improves the infinite-sequence lower estimate. These are not asymptotic counterexamples at eleven terms. The December 2026 [formal verification report for classical \(abc\)](https://math.mit.edu/~drew/abc/) describes a kernel replay and distinguishes it from editorial review of mathematical statements. For four integers [S. Høystad, Palomar registered artifact, 16 December 2026](https://data.palomar-registry.org/entries/PALOMAR-2026-12-16-000029-v1.json), states an upper estimate of slope \(3+\eta\) with no exceptional locus and exact limsup 3; the endpoint ratio \(H/R^3\) is nevertheless unbounded. These results are not inputs to Theorem 1.
* **Which conjecture?** [R. Hölzl, S. Kleine and F. Stephan, *J. Aust. Math. Soc.* 119 (2025), 61–81](https://doi.org/10.1017/S1446788725000084), distinguish the original collective-gcd conjecture from strong variants with different coprimality or subsum conditions. Their strong-variant lower bounds do not refute the original prediction at these lengths. [A. Granville, arXiv:2611.39170](https://arxiv.org/abs/2611.39170), treats function-field valuations and transfers constructions to integer lower bounds; his [December many-term upper-bound manuscript](https://hexagonmath.org/2612.06917v1) uses a binomial exponent \(\binom{n-1}2\) with our \(n\) terms, not the generally smaller \(2n-5\).
* **Ten, twelve and larger lengths.** [A. Henriksson, *A ten-term counterexample to the Browkin–Brzeziński n-conjecture*, revised 26 December 2026](https://doi.org/10.5281/zenodo.25649772), Theorem 1, proves the ten-term lower bound 16 by a two-copy degree-32 identity; the accompanying Lean verification concerns that theorem. His Theorem 2 proves in the text the lower bound \(2n-4\) on an infinite Pell sequence \(n=10,266,8962,304370,\ldots\) of even lengths, not for every sufficiently large length. For twelve terms, [the Lean source submitted by avivorly](https://github.com/lefttosolve2/open-math-agents/blob/main/proofs/wp-n-conjecture.lean) instantiates the universal statement at 12 and \(\epsilon=1/2\): its degree-40 family has radical \(O(t^2)\). The [submission receipt](https://lefttosolve.com/r/94065) dates the proof file to 13 December; the [project page](https://lefttosolve.com/p/wp-n-conjecture) separately records acceptance and review status. These disproofs do not assert a disproof for all \(n\ge12\) or all \(n\ge13\); no such blanket assertion, nor an exhaustive list of open lengths, is needed here.
* **Four-point precedence.** Goel's Theorem 5(1), cited in §7, is a direct precedent for that geometric degree bound, not merely a heuristic or a local obstruction. His [companion paper on Berkovich trees](https://doi.org/10.5281/zenodo.25295355) excludes particular higher-mark extremal models; it does not disprove the integer five-term conjecture. The computations here neither settle the integer cases \(5\le n\le9\) nor classify all four-point identities in eleven terms. The eleven-term proof does not rely on the absence of earlier work.

**Reproduction.** The accompanying standard-library program *verify_browkin_brzezinski_n11_disproof.py* reproduces all tables of finite certificates. Run it with Python 3.9 or later; its optional \(\texttt{--mutate}\) run modifies physical copies of the source, testing each in fresh interpreters with and without optimization.

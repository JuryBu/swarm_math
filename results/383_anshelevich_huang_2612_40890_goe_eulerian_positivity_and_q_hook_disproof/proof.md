# The arithmetic of Gaussian orthogonal Eulerian numbers and of doubled-diagram hook quotients

## Abstract

The type-orthogonal Eulerian numbers of Anshelevich and Huang are defined by a change of polynomial basis. We prove that every entry is a positive integer. In fact the aggregate descent-class masses $b_{n,j}$ appearing in their rational branching recurrence are strictly positive integers as well (the natural unweighted combinatorial interpretation additionally requested in [AH, Open Problem 1] remains open). The proof uses two expansions of the same linear functional: one has no odd primes in its denominators, the other has no factor of two. For the proposed refinement by doubled Young diagrams the answer is opposite. For every prime $p\ge5$ and the two-row shape $\lambda=(p+1,(p+1)/2)$, we determine exactly which residues of the parameter give a simple pole at a primitive $p$th root of unity under the factorwise $q$-analogue prescription of [AH, Definition 21], and on those bad residues we compute the exact $p$-adic scalar valuation at $q=1$; whenever that scalar is nonintegral, no integer polynomial specializing to it can exist under *any* $q$-analogue recipe. The first failures at the two proposed specializations $k=n$ and $k=n+1$ occur in degrees nine and twelve respectively, leaving the rational identities of [AH, Corollary 3.1.3] intact while refuting the integrality conjectured immediately after them. These results separate the arithmetic of a descent class from that of its putative shape components.

## 1. The two questions

Throughout, empty products are one, and $n$ is a positive integer. Write
\[
 B_{n,s}(x)=\prod_{h=1}^{n-1-s}(x+2h)\prod_{\ell=1}^s(x-\ell)
 \qquad(0\le s<n).
\]
The coefficients $p_{n,s}$ are uniquely determined over $\mathbb Q$ by
\[
 x^{n-1}=\sum_{s=0}^{n-1}p_{n,s} B_{n,s}(x).                         \tag{1}
\]
Indeed evaluation at $1,\ldots,n$ gives a lower triangular system with nonzero diagonal. This is the identity-permutation specialization of [AH, Definition 18]: the reflection length is zero, a normalized character is one at the identity, and one substitutes $q=1/x$ and clears $x^{n-1}$. In the normalization of [AH, Definition 20], put
\[
 W_{n,j}=2^{n-1-j}(2n-1)!!,\qquad a_{n,j}=W_{n,j}p_{n,j},
 \qquad b_{n,j}=\frac{2(2n+1)}{2n+1-j}a_{n,j}.                       \tag{2}
\]
Set entries with indices outside a row to zero. At $x=2n$ one has
$B_{n,j}(2n)=2^{n-1-j}(2n-1)!/n!$, so (1) gives $\sum_j a_{n,j}=n^n$. This total does not of itself imply integrality term by term.

**Theorem 1.** For $n\ge1$ and $0\le j<n$, both $a_{n,j}$ and $b_{n,j}$ are strictly positive integers (with $a_{1,0}=1$ and $b_{1,0}=2$ at $n=1$). Moreover, for $n\ge2$,
\[
 a_{n,j}=(j+1)b_{n-1,j}+(n-j)b_{n-1,j-1}.                           \tag{3}
\]
In particular the two summands in this recurrence are integers separately.

For a partition $\lambda=(\lambda_1,\ldots,\lambda_d)$ of $n$, let $2\lambda$ denote row-wise doubling. Use zero-based coordinates $i,j$ for cells and set $c(i,j)=2j-i$. A hook consists of a cell, the cells strictly to its right in its row and those strictly below it in its column; $H(\mu)$ is the product of its hook lengths. For an integer $k\ge n$ set
\[
 D(\lambda,k)=\frac{n!\prod_{(i,j)\in\lambda}(2k+2j-i)}{H(2\lambda)}.
                                                                    \tag{4}
\]
The scalar numerator makes sense as a polynomial in $k$ even without this restriction. We use $k\ge n$ so that all factors are positive integers. For the natural $q$-quotient $D_q$, replace **each** positive integer factor $a$ of the displayed factorial, contents and hook product by $[a]_q=1+q+\cdots+q^{a-1}$ (before multiplying). For instance the coefficients, in order of ascending degree, for $\lambda=(2,1),k=3$ are $1,1,2,1,3,2,3,1,2,1,1$, as in [AH, Definition 21]. At $q=1$ this quotient is (4). These two levels of obstruction are logically distinct: a nonintegral scalar specialization $D(\lambda,k)\notin\mathbb Z$ rules out *every* integer polynomial specializing to it at $q=1$ regardless of $q$-analogue convention, whereas the cyclotomic exponent classification below applies specifically to the factorwise $q$-analogue recipe of [AH, Definition 21].

**Theorem 2.** Let $p\ge5$ be prime, $m=(p+1)/2$, $\lambda=(2m,m)$ and $n=3m$. Write $k=pL+r$, $0\le r<p$, $k\ge n$. The exponent of the cyclotomic polynomial $\Phi_p$ in $D_q(\lambda,k)$ is $-1$ if $m<r<p$, and zero otherwise. In the former case
\[
 v_p(D(\lambda,k))=-1+v_p(L+1).
\]
In particular $v_p(D(\lambda,n))=-1$ for every such $p$, and $v_p(D(\lambda,n+1))=-1$ for $p\ge7$. The associated $q$-quotients have simple poles at all primitive $p$th roots of unity. Thus both specializations in [AH, Open Problem 2] fail. The two identities of [AH, Corollary 3.1.3] are unaffected; what fails is the integrality conjectured immediately after them.

## 2. Two polynomial duals and a positive recurrence

For fixed $j$, write $c=n-j$, $h=n+c+1$, and
\[
 E(x)=\prod_{k=1}^c(x+2k)\prod_{\ell=1}^{j+1}(x-\ell).
\]
Given a polynomial $f$ of degree at most $n-1$, let $L_j(f)$ be $h$ times the sum of the coefficients of $(x-r)^{-1}$ in the partial fractions of $f/E$, over $r=1,\ldots,j+1$. These coefficients are just $f(r)/E'(r)$. Partial fractions over $\mathbb Q$ suffice: the coefficient of $1/x$ at infinity is zero since $f/E=O(x^{-2})$. Thus the positive-pole sum equals the negative of the negative-pole sum. On $B_{n,s}$ with $s>j$ all positive poles cancel; for $s<j$ all negative poles cancel. When $s=j$ one is left with $1/((x+2c)(x-j-1))$, whose positive coefficient is $1/h$. This proves the full biorthogonality $L_j(B_{n,s})=\delta_{js}$, including both endpoints.

Applying this calculation to (1), multiplying by $W=W_{n,j}$, and putting $a=r-1,\ b=j+1-r$ in the first sum gives
\[
\begin{split}
 a_{n,j}&=\sum_{r=1}^{j+1} U_r,\qquad
 U_r=\frac{(-1)^b r^{n-1}hW}{a!b!\prod_{k=1}^c(r+2k)},\\
 a_{n,j}&=\sum_{m=1}^c V_m,\qquad
 V_m=\frac{-(-2m)^{n-1}hW}
 {\prod_{1\le k\le c,\ k\ne m}(2k-2m)\prod_{\ell=1}^{j+1}(-2m-\ell)} .
                                                                    \tag{5}
\end{split}
\]
In particular the sign in the second identity is external to the residue.

For positivity, split $xB_{n-1,s}$ into two terms by writing
\[
 x=\frac{(s+1)(x+2(n-1-s))+2(n-1-s)(x-s-1)}{2n-1-s}
 \quad (0\le s\le n-2).
\]
The two products are multiples of $B_{n,s}$ and $B_{n,s+1}$ respectively. Uniqueness in (1) and the normalization (2) give (3) exactly, without assuming integrality; this is the rescaled form of the predecessor branching recurrence established in [AH, Proposition 3 and Corollary 3.1.1]. For $n=1$ the single entries are $a_{1,0}=1$ and $b_{1,0}=2$; for every valid $j$ in each subsequent row at least one valid parent occurs with positive multiplier. This proves strict positivity by induction. Equivalently, inserting $n$ into a permutation with $s$ descents gives $s+1$ slots preserving that count and $n-1-s$ slots increasing it. Weight each insertion by $2(2n-1)/(2n-1-s)$. Iteration recovers [AH, Proposition 9]. These are rational weights **per permutation**: the unweighted interpretation requested in [AH, Open Problem 1] does not follow from the recurrence.

## 3. Odd primes: a single missing carry

Fix an odd prime $p$. We prove $v_p(U_r)\ge0$ and the same assertion after replacing $h$ in $U_r$ by $2(2n+1)$. For $q=p^e$ put $H=(q-1)/2$ and use capitals for the residues of the corresponding lowercase variables in $[0,q-1]$ (in particular $N=n\bmod q$). Write $F_q(t)=\lfloor t/q\rfloor$, $I_q(t)=\lfloor2t/q\rfloor-2F_q(t)$; the latter is one if and only if the residue of $t$ exceeds $H$. For $n=d_1+d_2+d_3$, the integer $F_q(n)-\sum_iF_q(d_i)$ is nonnegative, and it vanishes precisely when the three residues add to $N$ without a wrap. By counting multiples of successive powers, $v_p(t!)=\sum_{e\ge1}F_{p^e}(t)$. In what follows factors such as $r^{n-1}$ that can only help are discarded when taking lower bounds.

**Even pole.** Write $r=2u$, so $a=2u-1$, $a+b+c=n$. Removing powers of two, the factorial portion of $W/(a!b!\prod(r+2k))$ is
\[
 \frac{(2n)!\,u!}{n!\,a!\,b!\,(u+c)!}.
\]
At level $q$ its valuation contribution is exactly
\[
 I_q(n)+\bigl(F_q(n)-F_q(a)-F_q(b)-F_q(c)\bigr)
       -\bigl(F_q(u+c)-F_q(u)-F_q(c)\bigr).                         \tag{6}
\]
Only the last parenthesis can cost one. A negative value forces all of $N\le H$, $A+B+C=N$, $U+C\ge q$, where $U=u\bmod q$. Then $U>0$. If $U\le H$, then $A=2U-1\ge U$ and $A+C\ge q$, impossible. If $U\ge H+1$, then $A=2U-1-q$ and $N\ge A+C\ge U-1\ge H$. Equality throughout forces $U=H+1,\ A=B=0,\ C=N=H$. Consequently $q\mid n+c+1$ and $q\mid 2n+1$.

**Odd pole.** Write $r=2v+1$ with $v\ge0$, set $w=v+c$. Now $n=v+b+w$. Removing only powers of two, the factorial portion equals
\[
 \frac{(2v+1)(2n)!\,w!}{n!\,b!\,(2w+1)!\,v!}.
\]
This follows by expressing $\prod_{k=1}^c(2v+1+2k)$ as the ratio of the two odd double factorials and cancelling $(2v)!$. Ignore the extra integer $2v+1$. The level-$q$ contribution of the remaining factorials equals
\[
 I_q(n)+\bigl(F_q(n)-F_q(v)-F_q(b)-F_q(w)\bigr)
       -\left\lfloor(2W'+1)/q\right\rfloor,\qquad W'=w\bmod q.    \tag{7}
\]
A negative value forces $N\le H$, $V+B+W'=N$ and $W'\ge H$, so $N=W'=H$, $V=B=0$, and $C=H$. Again $q\mid n+c+1$ and $q\mid 2n+1$.

Each negative contribution in (6) or (7) is exactly $-1$. The multiplier $h$ supplies one unit at **each** such level because $v_p(h)=\sum_{e\ge1}\mathbf1_{p^e\mid h}$. The alternative multiplier $2(2n+1)$ does likewise. This proves the assertions for every odd prime, not merely for a finite list. No interval was assumed nonempty beyond $c\ge1$, $0\le b$, $u\ge1$ or $v\ge0$; in particular $r=1,j+1$ are included.

## 4. The prime two

Write $s(t)$ for the binary digit sum, with $s(0)=0$. The absolute denominator of $V_m$ in its displayed, not necessarily reduced form is
\[
 2^{c-1}(m-1)!(c-m)!\,(2m+j+1)!/(2m)!.
\]
Since $v_2(t!)=\sum_{e\ge1}\lfloor t/2^e\rfloor=t-s(t)$ (sum by binary digits), its valuation is exactly
\[
 2n-j-1+s(m)-s(m-1)-s(c-m)-s(2m+j+1).                             \tag{8}
\]
Here $s(m)-s(m-1)\le1$ and $s(2m+j+1)\ge1$. The numerator with its multiplier temporarily omitted has valuation
$2n-2-j+(n-1)v_2(m)$, hence at least $2n-2-j$.
If $c>m$ or $s(2m+j+1)\ge2$, (8) is at most that lower bound. Otherwise $c=m$ and $2m+j+1=h$ is a power of two (its value is at least three, hence at least four). Formula (8) is still at most $2n-j-1$, and $v_2(h)\ge1$ repairs this possible one-unit loss. The alternative multiplier $2(2n+1)$ works unconditionally since it is even. This proof includes $m=1,c$, $j=0,n-1$, and $n=1$.

We have shown that the first sum in (5) has denominators powers of two and the second has odd denominators. A rational number having both properties is an integer, by uniqueness of its reduced denominator. Applying the same argument with $h$ replaced by $2(2n+1)$ proves integrality of $b_{n,j}$, and positivity was already proved. This completes Theorem 1.

## 5. A complete local obstruction in two rows

In Theorem 2 the doubled diagram is $(4m,2m)$. Its first row contributes the intervals of hook lengths $[2m+2,4m+1]$ and $[1,2m]$, and the second row contributes $[1,2m]$. Interval endpoints are included. Since $2m=p+1$, the first interval is $[p+3,2p+3]$: it contains exactly $2p$ among multiples of $p$, even for $p=5$. Each of the other intervals contains only $p$, and none of these three hooks is divisible by $p^2$. Thus the hook product has valuation three; the exponent of $\Phi_p$ in its $q$-version is also three.

For the numerator, $p\le n=3m<2p$, so $n!$ contributes one to each count. The first row supplies the even numbers $2(k+j)$, $0\le j\le p$. They hit a multiple of $p$ twice if $r=0$ and once otherwise. The second row supplies $2(k+j)-1$, $0\le j<m$. Divisibility by $p$ requires $j\equiv m-r\pmod p$ since $2m\equiv1$. There is one hit for $1\le r\le m$ and none otherwise. Every multiple contributes exactly one copy of $\Phi_p$ to its $q$-integer, irrespective of its scalar $p$-valuation: over characteristic zero $q^a-1$ is squarefree. Subtracting the three denominator hits proves the stated classification. On a bad residue the only first-row hit is $2(k+p-r)=2p(L+1)$. Taking ordinary valuations, including the factorial, proves the second assertion of Theorem 2.

Indeed $n=p+m+1$ lies in the bad range with $L=1$. For $p\ge7$ the same holds for $n+1=p+m+2$. The first-row hit is precisely $4p$, not a possible multiple of $p^2$. At $p=5$ and $k=n=9$ the hit is $20$; at $k=n+1=10$ the first row hits $20,30$, the second row misses, and the scalar valuation is zero, not minus one. No upper-bound argument comparing $5p+3$ to $p^2$ is needed. In particular the scalar statement is local at $p$; it makes no claim that the full reduced denominator has no **other** prime factor. For instance, for $p=19$ one has $n=30$ and $2\lambda=(40,20)$. The same hook intervals contain three multiples of $17$ ($34,17,17$). For either $k=30$ or $31$, $30!$ contributes one factor $17$, the first row hits $2\cdot34$, and the odd second row misses $68$, its only candidate. Thus $v_{17}=-1$ as well (yielding reduced denominator $323=17\cdot 19$ at both $k=30$ and $k=31$, with numerators $3252274208259602398709760$ and $7257900069279903658137600$), so the quotient need not belong to $p^{-1}\mathbb Z$. Conversely, whenever $L\equiv -1\pmod p$ in the bad residue range, $\Phi_p$ still appears with exponent $-1$ in $D_q(\lambda,k)$ even though $v_p(D(\lambda,k))\ge 0$, confirming that cyclotomic polynomiality and scalar $p$-integrality are genuinely distinct phenomena. A rational function can retain reciprocal symmetry without belonging to $\mathbb N[q]$; polynomiality is the part obstructed here.

For clarity, the refined coefficients that fail are specified without character notation. Let $C_\lambda(x)=\prod_{(i,j)\in\lambda}(x+2j-i)$. By (1)'s basis property define $\pi_j$ by
\[
 C_\lambda(x)/x=\sum_j\pi_j B_{n,j}(x),\qquad
 R_{\lambda,j}=2^{n-1-j}\frac{(2n)!}{H(2\lambda)}\pi_j .
\]
These are exactly the quantities conjectured integral after [AH, Corollary 3.1.3], by [AH, Definition 19] and the hook-length formula; the displayed product definition suffices here. Evaluation at $2n$ gives $\sum_j R_{\lambda,j}=D(\lambda,n)$. Hence every bad $k=n$ in Theorem 2 forces a failure in at least one refined entry. For an individual witness, take $(6,3)$: $R_{\lambda,2}=1476552/5$ and $R_{\lambda,3}=753984/5$. One can check them by substituting successively $x=1,2,3,4$ in the triangular system just displayed.

## 6. First exceptions and finite certificates

Here are all exceptions at each first failing degree. An entry is the **numerator** over the common denominator heading its column.
 
| $\lambda$ at $n=k=9$ | over 5 | $\lambda$ at $n=12,\ k=13$ | over 7 |
|:--|--:|:--|--:|
| $(6,3)$ | 2658936 | $(8,4)$ | 1660273200 |
| $(6,2,1)$ | 20093184 | $(8,3,1)$ | 27929088000 |
| $(5,4)$ | 2607579 | $(7,5)$ | 2299785840 |
| $(5,2,2)$ | 33860736 | $(7,3,2)$ | 170440433280 |
| $(4,4,1)$ | 18305056 | $(6,5,1)$ | 64173928320 |
| $(4,3,2)$ | 82884384 | $(6,4,2)$ | 357622200000 |

The accompanying standalone exact-arithmetic verifier `verify_goe_eulerian_2612_40890.py` executes every finite certificate below with pure integer and rational arithmetic (zero floating-point operations) and reproduces all displayed tables and witnesses. For reproducibility without external data, the certificate method—including how to certify an *absence* of failures rather than merely exhibiting examples—proceeds as follows. Starting with the empty prefix and remaining sum $n$, append each possible positive part at most the preceding part (initial cap $n$), never exceeding the remainder. Output the prefix at remainder zero. This lists each partition exactly once by induction on the remainder. For each output form multisets
\[
 S=[1,n]\uplus\{2k+2j-i:(i,j)\in\lambda\},\
 T=\{2\lambda_{i+1}-j+\#\{s>i:2\lambda_{s+1}>j\}:(i,j)\in2\lambda\},
\]
where row lengths are indexed from one but coordinates from zero. The scalar denominator is $\prod T/\gcd(\prod S,\prod T)$. The counts per degree are:

| $n$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| partitions | 1 | 2 | 3 | 5 | 7 | 11 | 15 | 22 | 30 | 42 | 56 | 77 |
| nonintegral at $k=n$ | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6 | 0 | 0 | 6 |
| nonintegral at $k=n+1$ | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6 |

For an alternative certificate of the two thresholds, neither rationals nor polynomial division are necessary for integrality. For each $d=2,\ldots,\max T$, tally
\[
 e_d=\#\{s\in S:d\mid s\}-\#\{t\in T:d\mid t\}.
\]
In these twelve degrees at either parameter every reduced denominator equal to $5$ or $7$ has only $e_5=-1$ or $e_7=-1$, respectively, among its negative tallies, and all other shapes have no negative tally. Nonnegative tallies imply polynomiality by the factorization of $q^a-1$, but not by themselves coefficient positivity. The latter can be checked independently as follows. Form $P=\prod_{s\in S}(1-q^s)$ by repeated subtraction of a shifted coefficient list. For each $t\in T$, use the recurrence $u_i=P_i+u_{i-t}$ with $u_i=0$ for negative subscripts to divide by $1-q^t$, stopping at $i=\deg P$, checking the final $t$ coefficients vanish before dropping them. The equality $|S|=|T|$ cancels all factors $1-q$ introduced in passing from $[a]_q$. In every pole-free case in the table the resulting coefficients are nonnegative and symmetric. Thus the thresholds also apply to the proposed nonnegative reciprocal polynomials in this range.

Finally, for $A_n(t)=\sum_j a_{n,j}t^j$ the exact finite root counts at $n=2,\ldots,14$ are $1,2,\ldots,13$ simple negative roots. A reproducible certificate uses (1) by triangular substitution, and the signed polynomial remainder sequence $A_n,A'_n,-\operatorname{rem}(A_n,A'_n),\ldots$, discarding only positive scalar contents. In the indicated range the last member is a nonzero constant, and the difference of sign variations at $-\infty$ and $0$ equals the degree. This observation establishes strict log-concavity in the tested rows (by Newton's inequalities), not a general real-rootedness or interlacing theorem. In terms of $B(t)=\sum_j b_{n-1,j}t^j$, (3) reads $A_n=(1+(n-1)t)B+t(1-t)B'$. The unequal coefficient multipliers taking $A_{n-1}$ to $B$ must not be suppressed in an induction. We do not know an all-degree real-root theorem or a natural unweighted model for the descent classes.

## Reference

[AH] Michael Anshelevich and Yi-Chieh Huang, *Gaussian Ensembles, Jack Extreme Characters, and Jack Positivity*, arXiv:2612.40890v1, §§3.1–3.3 and 7. [Version-specific article](https://arxiv.org/abs/2612.40890v1); [PDF](https://arxiv.org/pdf/2612.40890v1).

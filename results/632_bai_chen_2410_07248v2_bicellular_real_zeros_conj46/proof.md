# Zeros of transitive two-class cycle polynomials

**Abstract.** For a product of permutations with given cycle types, restricting to transitive pairs does not force all cycle-count zeros onto the imaginary axis (and true conditioning on transitivity merely rescales a nonzero polynomial by a positive scalar, leaving all zeros unchanged). Two counterexamples first occur on eighteen letters. A pairing on twenty-four darts yields infinitely many more by subdivision. These examples do not refute log-concavity. In the positive direction, one arbitrary hook class suffices for imaginary-rootedness, regardless of the other class.

### 1. The question

For partitions $a,b\vdash n$, fix $\gamma$ of type $a$. Write $C_b$ for the class of type $b$, $z_b=\prod_j j^{m_j}m_j!$, and $c$ for the number of cycles, including fixed points. Define
$$
 D_{a,b}=\sum_{\alpha\in C_b}x^{c(\alpha\gamma)},\qquad
 T_{a,b}=\sum_{\alpha\in C_b:\langle\alpha,\gamma\rangle\ {\rm transitive}}x^{c(\alpha\gamma)}.
$$
The polynomials in Bai and Chen [1, pp. 3–4, 16–17] are $P=D/|C_b|$ and $P^\bullet=T/|C_b|$, where $|C_b|=n!/z_b$. Thus one does **not** divide the second sum by its number of transitive terms: $P^\bullet(1)$ is the transitivity probability (generally less than $1$), while conditioning on transitivity would simply divide a nonzero $P^\bullet$ by the positive constant $P^\bullet(1)$ without altering any zero. Averaging over both classes shows the normalized polynomials symmetric in $a,b$. In their bicolored maps $a$ is the face type, $b$ the white vertex type, and the exponent counts black vertices; equivalently one can treat the two fixed types as vertex types and count faces. General $a$ need not be bicellular. Euler's formula makes the exponent $n+2-\ell(a)-\ell(b)-2g$. After a monomial factor the polynomial is in $y=x^2$ with positive leading and constant terms. Nonzero imaginary roots correspond to negative real roots in $y$. We treat empty connected classes separately, rather than using the zero polynomial as a counterexample.

**Theorem 1.** Conjecture 4.6 of [1] is false. Up to exchanging types the only failures on at most eighteen letters, among nonempty connected classes, are
$$
 ((9,9),(6,6,6)),\qquad ((6,6,6),(5,5,4,4)).
$$
Both satisfy the weaker Conjecture 4.7 on unimodality and log-concavity of the nonzero coefficients. In fact, no failure of the latter occurs through eighteen letters. We do not settle Conjecture 4.7 in general.

### 2. A finite disproof

Neither pair displayed has a nonzero proper weight simultaneously obtainable as a sum of parts on each side. Indeed the first side permits only 9 in the first example and 6 or 12 in the second; neither is available on the other side. A union of orbits is a union of cycles of each permutation, so **every** term is transitive. The following explicit arithmetic certificate for the first example does not depend on any connected-extraction procedure.

For a Young diagram $L$ put $H_L(x)=\prod_{(i,j)\in L}(x+j-i)$. The class formula is
$$
 D_{a,b}(x)=z_b^{-1}\sum_{L\vdash n}\chi^L(a)\chi^L(b)H_L(x).                 \tag{1}
$$
Indeed $x^{c(\pi)}=\sum_L s_L(1^x)\chi^L(\pi)$ at positive integral $x$ by Schur–Weyl duality. Class averaging multiplies $\chi^L(\gamma)$ by $\chi^L(b)/f^L$. The hook-content and hook-length formulas give $s_L(1^x)/f^L=H_L(x)/n!$; the polynomial identity follows.

For $(9^2),(6^3)$, $z_b=1296$. The complete list of nonzero weights $\chi^L(a)\chi^L(b)$ in (1) is as follows. For $L=(18-j,1^j)$, $j=0,\ldots,17$, the weights in successive blocks are
$$
 (+1)^{[6]},\quad (-2)^{[3]},\quad (+2)^{[3]},\quad (-1)^{[6]},
$$
where square brackets denote repetition. The other shapes are $(9,7,1^2),(8,6,2,1^2),(7,5,2^2,1^2)$, with weight $-6$, and their transposes with weight $6$. One may obtain this list by Murnaghan–Nakayama: represent $L$ by heights $L_i+r-i$ for $1\le i\le r=\ell(L)$, slide one bead down by the next specified cycle length to a vacant nonnegative position, and use sign $(-1)^{\#\text{beads crossed}}$; at the empty diagram the value is one. Multiplying the indicated linear factors gives $T=144xQ_1(x^2)$. For the second pair (1) gives $T=3240xQ_2(x^2)$. The coefficients in increasing degree are
$$
\begin{split}
Q_1 &: (3610454400,19185227248,10124616600,1327259241,57771725,936999,5775,12),\\
Q_2 &: (130015872,690582792,364558648,47760755,2074425,33125,175).
\end{split}
$$

Here is a reproducible Sturm certificate. Start with $Q,Q'$, repeatedly append the negative Euclidean remainder, dividing only by **positive** content to clear denominators and primitive-normalize. All chains below descend by one degree at each step and end in a nonzero constant. Listed in chain order are the signs at $0$ and of the leading coefficients:

| Polynomial | Signs at 0 | Leading signs | $V(-\infty), V(0)$ | negative roots / degree |
|---|---|---|---|---|
| $Q_1$ | ++++---- | ++++---- | 6, 1 | 5/7 |
| $Q_2$ | +++++-- | ++++--- | 5, 1 | 4/6 |
| $Q_3$ below | ++++-- | ++++-- | 4, 1 | 3/5 |

In each case two nonreal roots remain, since positive coefficients exclude nonnegative roots. This proves the disproof independently of any minimality calculation. The two-face example does not meet the hypothesis of [1, Thm. 4.4]: $b\ne a$ and $\min b=6\not>9$.

### 3. Minimal size and the connected restriction

Here are the finite calculation and its recurrence. In a fixed representative of $a$, distinguish its first cycle. Choose a proper subcollection $A$ of its actual cycles, containing that cycle. It is the component of that cycle exactly when the restrictions to $A$ are transitive and the complement supports arbitrary permutations. Sum over submultisets $B$ of the type $b$ whose parts have the same total size as $A$:
$$
 T_{a,b}=D_{a,b}-\sum_{A,B} T_{{\rm type}(A),B}D_{{\rm type}(A^c),b-B}.
$$
In this sum identical *cycles* of $a$ are distinguishable, identical *parts* of $b$ are not. This counts each disconnected term once; it is the pointed version of connected-component inversion. If $\ell(a)+\ell(b)>n+1$, the connected sum vanishes by Euler's formula. For each unordered type pair, multiply (1), apply the recurrence, strip the smallest occurring power of $x$, set $y=x^2$, and count real roots by the signed remainder rule above. For repeated factors one counts the distinct roots and compares with the square-free degree $\deg Q-\deg\gcd(Q,Q')$. For log-concavity test adjacent triples of the nonzero coefficients; for a positive sequence this implies unimodality. The enumeration uses all nonincreasing partitions, formed by choosing each next part from 1 through the smaller of the remaining sum and the preceding part.

| $n$ | unordered type pairs | zero sums | failures of 4.6 | failures of 4.7 |
|---|---:|---:|---:|---:|
| 1–6 | 1,3,6,15,28,66 | 0,1,2,5,9,19 | 0 | 0 |
| 7–12 | 120,253,465,903,1596,3003 | 33,62,105,184,301,503 | 0 | 0 |
| 13–17 | 5151,9180,15576,26796,44253 | 799,1282,1989,3092,4686 | 0 | 0 |
| 18 | 74305 | 7105 | 2 | 0 |

For comparison, $a=b=(3,3,2)$ in (1) yields Stanley's disconnected numerator $660x^2+424x^4+35x^6+x^8$ with denominator 1120. The connected numerator is instead $648x^2+360x^4$, with the **same** denominator. In particular the printed connected example in [1, p. 17] has an impossible term of degree six, since the maximal connected exponent here is four. The corrected example still has imaginary zeros and is not the counterexample.

### 4. An infinite family

**Theorem 2.** For every $k\ge0$, let $a=(13,11,2^k)$, $b=(2^{12+k})$, $n=24+2k$. Then, up to a positive factor, $P^\bullet=x^2Q_3(x^2)$, where
$$
 Q_3(y)=1479780+2565299y+873400y^2+92532y^3+3520y^4+44y^5 .
$$

*Proof.* Interpret the cycles of the fixed permutation as vertex rotations on distinct darts and the fixed-point-free involution as the edge pairing. Its product with the rotations has one cycle per face. Note that the entire base enumerator for two-cycle pairings $(13,11)$ is already a numerical specialization of Goulden and Slofstra [4, Theorem 1.2] summed over odd mixed-edge counts $s\in\{1,3,5,7,9,11\}$ (equivalently [4, Theorem 1.4] after ordering the two cycle lengths); our contribution here is identifying its nonreal zeros via the Sturm certificate below and propagating the counterexample to all $k\ge 0$ by labeled bivalent-chain subdivision. For completeness we also give the self-contained dart-surgery recurrence fixing the exact coefficients. At $k=0$ both vertices have odd degree, so some edge necessarily joins them. To calculate the face enumerator $W(d_1,\ldots,d_r)$ of all pairings with the given rotations, take $W(\varnothing)=1$ and replace each isolated vertex of degree zero by a factor $x$. At a particular vertex of positive degree $i$, pair a specified dart. If its partner belongs to another vertex of degree $j$, there are $j$ choices and contraction merges the vertices into degree $i+j-2$. If its partner is in the same cycle, removing the pair splits the vertex into two cycles of degrees $s,i-2-s$, one possibility for each $0\le s\le i-2$. In both surgeries the face walks simply skip the removed darts; an empty walk is counted by the isolated-vertex factor. Thus one sums these smaller $W$'s with the stated multiplicities, allowing disconnected objects throughout. The result for $(13,11)$, in face counts $2,4,6,8,10,12$, is
$$
(93319366140,161775450837,55079224200,5835345516,221981760,2774772).
$$
Their sum is $23!! = 316{,}234{,}143{,}225$. Dividing by $63063$ yields the listed $Q_3$.

With $k$ distinguishable bivalent vertices, suppress each maximal chain of them. A connected pairing cannot contain a separate bivalent cycle, so suppression gives exactly a base pairing. Orient each of its twelve edges by its two original dart labels, even for loops. Restoring the chains chooses a weak composition of $k$ into twelve lengths, orders the $k$ distinct vertices, and chooses which dart at each bivalent vertex comes first. This gives exactly $\binom{k+11}{11}k!2^k$ lifts of each base pairing. Subdivision does not change the face walks in number. Normalization changes only the scalar. The third Sturm row finishes the proof. $\square$

### 5. A positive family

**Theorem 3.** If either type is a hook $(d,1^{n-d})$, $1\le d\le n$, then the connected polynomial is zero or has only imaginary zeros. Consequently its nonzero coefficient sequence is log-concave and unimodal.

*Proof.* Fix the other type with actual cycles of lengths $m_1,\ldots,m_h$, and randomize the hook. Choose a uniform $d$-subset $S$, then a uniform long cycle on $S$, fixing the rest. For $d=1$ this gives the identity, as desired. Transitivity is equivalent to $S$ meeting every cycle. Deleting the letters outside $S$ in each such cycle does not alter the number of product cycles: each deleted letter is fixed by the hook and its deletion splices a step from a product cycle, never removing a whole one since each original cycle meets $S$. Equivalently the restriction by first return to $S$ is the product of the shortened cycles and the long cycle. Write $s_i=|S\cap{\rm cycle}_i|$. Their joint weight is $\prod_i\binom{m_i}{s_i}/\binom nd$; only $s_i>0$, $\sum s_i=d$ contribute. Thus the polynomial vanishes for $d<h$.

Let $E f(x)=f(x-1)$, $f_d(x)=\prod_{j=0}^{d-1}(x+j)$. By Stanley [2, Thm. 3.1] the average for the shortened type against the long cycle is $\prod_i(1-E^{s_i})f_d(x)/(d!(1-E))$, meaning the quotient of the symbol polynomials is taken before evaluating at $E$. By linearity the hook average is $G(E)f_d(x)/(\binom nd d!)$, where
$$
 (1-z)G(z)=[t^d]\prod_{i=1}^h ((1+t)^{m_i}-(1+zt)^{m_i})=:F(z).
$$
For $h\le d\le n$, $F$ has degree exactly $d$: all its leading contributions have the same sign $(-1)^h$ and all its constant contributions are positive. It satisfies $z^dF(1/z)=(-1)^hF(z)$ by expanding the subset sum.

For $|z|<1$ consider the reciprocal-variable polynomial
$$
 A(u)=\prod_i ((u+1)^{m_i}-(u+z)^{m_i}).
$$
It has degree $n-h$. Every root has the form $u=(1-z)/(\omega-1)-z$ for a nontrivial $m_i$-th root of unity $\omega$. All these points lie on the line ${\rm Re}((u+z)/(1-z))=-1/2$, whereas at zero ${\rm Re}(z/(1-z))>-1/2$. By the Gauss–Lucas theorem all nonconstant derivatives have zeros on the same line. Thus $[u^{n-d}]A(u)=F(z)\ne0$, including the case of the last, constant derivative. Reciprocity excludes exterior zeros. The degree-$(d-1)$ polynomial $G=F/(1-z)$ therefore has all its zeros on the unit circle. Stanley's vertical-line theorem [2, Thm. 3.2] now gives imaginary roots for $G(E)f_d(x)$. Finally apply Newton's inequalities to the parity-reduced polynomial. $\square$

This last argument uses the special coefficient extraction for a single long cycle and leaves; arbitrary mixtures of one-cycle distributions do not follow from an average of real-rooted polynomials.

**References.**
1. Z.-W. Bai and R. X. F. Chen, *Genus distribution polynomials for bicellular bicolored maps all with real zeros*, [arXiv:2410.07248v2](https://arxiv.org/abs/2410.07248v2), 2025.
2. R. P. Stanley, *Two enumerative results on cycles of permutations*, European J. Combin. **32** (2011), 937–943, [author's paper](https://math.mit.edu/~rstan/papers/cycles.pdf).
3. D. M. Jackson, *Counting cycles in permutations by group characters, with an application to a topological problem*, Trans. Amer. Math. Soc. **299** (1987), 785–801.
4. I. P. Goulden and W. Slofstra, *Annular embeddings of permutations for arbitrary genus*, J. Combin. Theory Ser. A **117** (2010), 272–288, [doi:10.1016/j.jcta.2009.11.009](https://doi.org/10.1016/j.jcta.2009.11.009), Theorems 1.2 and 1.4.

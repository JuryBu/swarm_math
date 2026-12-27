# Local Alexander differences at a six-sector Seifert circle

## Abstract

We study the difference of the absolute Alexander polynomials before and after interchanging two consecutive crossing packets on a separating Seifert circle. (For background on Fox's trapezoidal conjecture and recent stability bounds on Alexander polynomials, see [1, 4].) For the standard alternating three-braid diagram with six packets, all six differences are trapezoidal, for arbitrary packet sizes. We give a three-term positive formula in centered geometric progressions. For periodic three-braids of arbitrary packet length and arbitrary two multiplicities we obtain the same conclusion by a character recurrence. For a different class, two special alternating domains each of homology rank two and with distinct boundary terminals, we prove existence, not universality, by a six-choice determinant identity. In the ten-crossing obstruction one finds four good choices and two bad ones, counted as positions, not isotopy classes. All results hold for the specified standard alternating diagrams; no claim of minimal link complexity over all diagrams, nor any assertion for arbitrary nonperiodic long braids or two unrestricted domains, is made.

## 1. The diagram move and two determinant models

Use a variable $x=z^2$ and the centered convention for the polynomial $|\Delta|$: take absolute values coefficientwise, not pointwise on the circle. A trapezoid has positive symmetric coefficients, strictly increasing up to a possibly constant central interval. Its length below means its span in $x$, not the number of coefficient slots. Write
$$[r]=(z^r-z^{-r})/(z-z^{-1}),\quad u=[2],\quad [0]=0.$$
Signed integer indices are allowed in intermediate identities. Write $A$ for one positive first-generator crossing and $B$ for one negative second-generator crossing, also using these letters for transfer matrices below. A packet is a maximal constant run. On a circular word of $2\ell$ packets the move interchanges two consecutive whole packets, combining neighboring runs of the same letter. The diagrammatic length goes from $\ell$ to $\ell-1$. We prove polynomial statements about the specified diagrams. In the minimal-diagram formulation of [1, Lemma 3.9], the complexity of the link itself then strictly decreases. Diagrammatic decrease alone is not an identification of the minimum over all diagrams.

Here are the two models used in the proof. In the diagram of a closed alternating three-braid, smooth the crossings to obtain the three parallel circles. The middle circle separates the two twist domains. In each domain the regions encountered between successive crossings form a directed cycle: at a crossing only the preceding and the following region meet. Number these gaps forward cyclically, and choose the sign of each diagonal Seifert block to make its diagonal positive. In one domain the diagonal block is $I-S^{-1}$ and in the other $I-S$, with $(S)_{i,i+1}=1$ cyclically (a simultaneous reversal or mirror changes conventions). Trace the crossing word as a walk on the two gap cycles, advancing the first or second coordinate at the corresponding letter. At a $B$ step $v\to v'$ while the first coordinate is $e$, add $(v'-v)e^T$ to $X$; here terminals denote standard basis vectors. To see the rule, the two ends of this step give the incident pairs of regions on the separating circle with opposite signs in [1, §2.2]. Identical adjacent incidences cancel. Equivalently one can sum minus the analogous changes of $e$ at fixed $v$, by telescoping $ve^T$. The six-unit case is [1, Example 2.9] up to labeling, signs and choice of orientation.

Delete one root coordinate per cycle. If $V_1,V_2$ denote the resulting positive-sign diagonal blocks, put $P=zV_1+z^{-1}V_1^T$, $Q=zV_2+z^{-1}V_2^T$. With the same rows and columns deleted from the triangular Seifert matrix, [1, Proposition 2.12, Theorem 2.13 and Lemma 3.9(iii)] give
$$ |\Delta|=\det\begin{pmatrix}P&z^{-1}X^T\\-zX&Q\end{pmatrix}. \tag{1}$$
Indeed, taking the branch $t^{1/2}=iz$ at $t=-x$ transforms the Seifert form into $i(zM+z^{-1}M^T)$; removing the global phase and flipping the sign on the negative block rows yields off-diagonal blocks $+z^{-1}X^T$ and $-zX$, and the positive extremal coefficient fixes the remaining overall sign for the one-variable Alexander–Conway polynomial. The roots can be anywhere. Before the interface is inserted, the two reduced cycle blocks are tridiagonal. Their successive centered determinants obey $d_k=u d_{k-1}-d_{k-2}$, with $d_0=1,d_1=u$, hence $d_k=[k+1]$. The same block formula (1) applies to two special alternating domains with opposite diagonal signs, whether or not they are cycles. Section 4 retains the interface rather than dropping its nonprincipal minors.

For the three-braid calculation it is economical to evaluate the *same invariant* by reduced Burau matrices rather than diagonalize the dense interface after eliminating both paths. In the determinant-one normalization put
$$ A=z^{-1}\begin{pmatrix}x&1\\0&1\end{pmatrix},\qquad
 B=z^{-1}\begin{pmatrix}x&0\\x&1\end{pmatrix},\qquad K=AB-BA.$$
For a word with $P_0$ letters of the first color, $Q_0$ of the second and $N=P_0+Q_0$, the ordinary polynomial representative of $|\Delta|$ starting at degree zero is
$$
 \frac{\operatorname{tr} W_0-x^{P_0}-x^{Q_0}}{1-x+x^2},\qquad W_0=z^NW(A,B). \tag{2}
$$
Clearing one factor $x^{-1}$ per negative letter yields $W_0$ from the actual reduced Burau matrix $x^{-Q_0}W_0$ (determinant $x^{P_0-Q_0}$); multiplying the one-variable closed-braid determinant formula $(1-t)\det(I-\rho(\beta))/(1-t^3)$ at $t=-x$ by $-x^{Q_0}$ gives (2) directly (compare [2, §2] for the matrices, evaluated at $t=1$ as the one-variable, not multivariable, link invariant). For the one-variable link polynomial (including multi-component links) this determinant formula follows equally by deleting one row and column of $I-\rho_{\rm unred}$: the invariant line and covector pair to $1+t+t^2$, and the remaining determinant is $\det(I-\rho_{\rm red})$. The endpoint sign in (2) is fixed by its constant coefficient $1$ (both colors present), and alternating links have no coefficient sign changes after evaluation at $-x$. The span is $N-2$, also by [1, Theorem 2.20] since the connected surface has three discs and $N$ bands.

Let $D$ be the centered difference for the swap in $A^p B^q R$. Both colors have trace $u$ and determinant one. Direct multiplication gives $K^2=kI$ with $k=x+x^{-1}-1$, $\operatorname{tr}(KAB)=k$, and $KA=A^{-1}K,\ KB=B^{-1}K$. Thus from (2) and Cayley-Hamilton we obtain the exact identity
$$ D=[p][q]F(R),\qquad F(R)=\operatorname{tr}(KR)/k. \tag{3}$$
Indeed $(1-x+x^2)=xk$ and centering contributes $z^{-(N-2)}$; furthermore $A^p=[p]A-[p-1]I$, and likewise for $B$. Positions of either parity can be treated by rotating the packet list and exchanging the color names: all traces of words are invariant under simultaneously exchanging $A,B$, as $A+B-uI$ intertwines them and is invertible over the rational-function field (its square is a nonzero scalar). Formula (3) is an identity for every $\ell\ge1$, not a general positivity proof. However, for $\ell=1$ the adjacent swap is merely a cyclic rotation of the braid word, so the difference vanishes identically (no nonzero extremal coefficient). For every $\ell\ge2$, [2, Theorem 1] gives $\operatorname{tr}W_0\equiv 1+\ell x\pmod{x^2}$ while the post-swap word has packet length $\ell-1$; the two pure powers cancel in subtraction, so the first surviving coefficient is strictly $1$, symmetry gives the other endpoint, and the span is strictly $N-4$.

## 2. All multiplicities at length three

**Theorem 1.** In the standard diagram with cyclic word $A^pB^qA^aB^bA^cB^d$, the centered difference for the first swap equals
$$
 [p][q]\bigl([a][b+c+d]+[c][a+b][d-1]
               +[a-1][b-1][c][d]\bigr). \tag{4}
$$
Every adjacent swap gives a trapezoid of span $N-4$.

*Proof.* First $F(A^r B^s)=[r][s]$, since $\operatorname{tr}K=\operatorname{tr}(KA)=\operatorname{tr}(KB)=0$. Commute $B^b$ past $A^c$ inside $R$. Using $K A^a K=k A^{-a}$ gives
$$F(R)=[a+c][b+d]-[b][c]\operatorname{tr}(A^{-a}B^d).$$
The last trace is $z^{a-d}+z^{d-a}-[a][d]$ by the triangular matrices. Now
$$
\begin{aligned}
(z^{a-d}+z^{d-a})[b]&=[b+a-d]+[b+d-a],\\
[a+c][b+d]-[c][b+d-a]&=[a][b+c+d],\\
[a][b]&=[a+b-1]+[a-1][b-1],\\
[a+b-1][d]-[b+a-d]&=[a+b][d-1].
\end{aligned}
$$
These follow by substituting the geometric progression, proving (4).

For strictness, use the following interval criterion. Denote $E_j=[j+1]$ for $j\ge0$. A nonzero sum of $E_j$ with nonnegative integer multiplicities, all $j$ of the same parity, gives a trapezoid exactly when the occupied spins $j$ form a step-two interval. Indeed the multiplicity at $j$ is the drop of coefficients between $z^j$ and $z^{j+2}$. Also $E_rE_s=E_{r+s}+E_{r+s-2}+\cdots+E_{|r-s|}$ by multiplication. Tensoring an interval of spins by $E_s$ again gives an interval: the endpoints of the individual intervals move by at most two under an input step of two. Every nonzero individual product in (4) therefore has interval support. Setting $n=a+b+c+d$, their highest spins inside the parentheses are $n-2,n-4,n-6$, respectively. The first always exists. If the second vanishes while the third is nonzero, then $d=1$ and $a,b\ge2$; the first term $[a][b+c+1]=E_{a-1}E_{b+c}$ has spin interval $[|(a-1)-(b+c)|,\,n-2]$ whose lower endpoint satisfies $|(a-1)-(b+c)|\le (n-2)-2=n-4$ (since both $a-1\ge1$ and $b+c\ge2$), so the first term explicitly occupies the intermediate spin layer $n-4$. The union has no gap, and multiplication by $[p][q]$ preserves this. Its highest spin is $N-4$, equivalent to span $N-4$ in $x$. Rotation proves the statement at the other positions. ∎

## 3. A family with unbounded length

**Theorem 2.** For every $a,b\ge1$, $\ell\ge3$, all $2\ell$ swaps on $(A^aB^b)^\ell$ have trapezoidal differences of span $(a+b)\ell-4$. If $m=a+b$ and $C_0(v)=1$, $C_1(v)=v$, $C_{r+1}(v)=vC_r(v)-C_{r-1}(v)$, the difference is
$$ [a]^2[b]^2 C_{\ell-2}(V),\qquad V=[m+1]+[a-1][b-1]. \tag{5}$$

*Proof.* For $T=A^aB^b$, triangular multiplication gives $\operatorname{tr}T=z^m+z^{-m}+[a][b]=V$. Cayley-Hamilton and (3) yield (5). At swaps of opposite parity the same calculation interchanges $a,b$.

Here is a positivity argument for the subtractive recurrence; positivity of $V$ alone would not suffice. Write $U_n=C_n(V)$ in the $E_j$ basis. The highest constituent of $V$ is $E_m$, once. Its other constituents, if present, are an interval starting at the top spin $m-4$. Thus its support has gaps at most four, or at most two if $a=1$ or $b=1$. Define $S E_j=E_{j+m}$. Inductively $U_n$ is nonnegative and contains $S U_{n-1}$ coefficientwise. This holds for $n=1$. In $VU_n$, distinguish one top summand $E_{j+m}$ in $V E_j$ for every copy of $E_j$ in $U_n$. Separately, for every copy of $E_h$ in $U_{n-1}$ use its planted copy $E_{h+m}$ in $U_n$ to cancel the bottom constituent $E_h$ in $E_m E_{h+m}$. For each $E_h$ in $U_{n-1}$, its planted copy $E_{h+m}$ in $U_n$ produces the product $E_m E_{h+m}$ whose deleted bottom summand is $E_h$ and whose distinguished top summand is $E_{h+2m}$; because $h < h+2m$ (as $m=a+b\ge2$) and every distinguished top in $V U_n$ comes from a distinct copy of $E_j$ in $U_n$ shifted up by $+m$ (while we only delete the strictly lowest term of each distinct planted copy $E_{h+m}$), no deleted bottom summand can ever collide with a distinguished top summand. This implements the exact subtraction in $U_{n+1}$ and completes the induction.

Track the gaps as well. The residual contribution from one $E_j$ in $U_n$ retains top $j+m$. For $j\ge m$, every extra constituent from lower summands of $V$ lies in the main product interval $[j-m,j+m]$ (spins of fixed parity); only that interval's bottom can be removed. For $0<j<m$, there is no cancellation. Consecutive spins of $V$ differ by at most four, and tensoring them by $E_j$ gives joined intervals: their upper endpoints differ by at most four, and each positive input spin supplies at least the two highest output spins. A spin-zero input contributes a singleton, which joins the next interval if the next spin is two or four: for a gap of four, $|4-j|\le j+2$ when $j\ge1$. For $j=0$ the contribution is $V$ itself. Thus each contribution has gaps at most four (two for pure $V=E_m$). Their top endpoints, ordered by $j$, have at most the same gaps by induction. Their union consequently does too: a larger gap could neither be traversed by one contribution nor by their ordered tops. This starts at $U_0=1$.

If both $a,b\ge2$, $[a]^2[b]^2$ contains every even spin from zero to $2(a+b-2)\ge 4$. Multiplying a spin set with gaps at most four by this interval fills those gaps. Indeed the contribution of any $E_j$ is itself an interval, contains $j$, and contains $j+2$; thus consecutive old spins are joined. If one multiplicity is one, $U_n$ already has step-two interval support, and the product preserves it. Its highest spin is $2(m-2)+(\ell-2)m=m\ell-4$. The interval criterion completes the proof. ∎

For the weaving-link subfamily $W(3,\ell)$ ($a=b=1$, whose original Alexander polynomial was previously studied in the weaving-link literature, e.g. [1, Example 3.15] and references therein), [1, Example 3.15, continuation on p. 24] reports numerical checks up to $\ell=100$. Equation (5) is an all-length statement, including that subfamily. The known trapezoidality of the *original* Alexander polynomial for short three-braids does not by subtraction establish Theorem 1.

## 4. The six interfaces and an existence theorem

Label the successive intervals of a six-sector alternating circle so that $u_i$ is the first-domain terminal after the $i$th first-domain packet and $v_i$ the second-domain terminal after the $i$th second-domain packet. Indices are modulo three, terminal vectors are root-deleted, and $d u_i=u_i-u_{i-1}$ (similarly $d v_i$). The corner rule in (1) gives
$$X=\sum_i d v_i u_i^T.$$
It has rank at most two even when the domains have arbitrarily high rank. Define
$$ U_i=d u_i^T\operatorname{adj}(P)d u_i,\quad
 V_i'=d v_i^T\operatorname{adj}(Q)d v_i,\quad
 T=|\Delta|-\det P\det Q. $$
There is no positivity assumption on $T$.

**Proposition 3 (six-choice identity).** The six centered differences, counted by position, are
$$ D_{ij}=T-V_i'U_j,\qquad j=i\text{ or }i+1. \tag{6}$$
In particular their sum is $6T-\sum_i V_i'(U_i+U_{i+1})$, and replacing each term in (6) by its weighted multiple gives the corresponding weighted identity.

*Proof.* Swapping $A_k,B_k$ moves the $k$th $d v_k$ from $u_k$ to $u_{k-1}$. Two increments coalesce; since $\sum d v_i=0$, the residual interface is $-d v_{k+1} d u_{k-1}^T$. Swapping $B_k,A_{k+1}$ instead moves it to $u_{k+1}$, leaving $d v_{k-1}d u_{k-1}^T$. Thus precisely the stated pairs occur. For a rank-one coupling $vw^T$, the Schur complement in (1) gives $\det P\det Q + (w^T\operatorname{adj}(P)w)(v^T\operatorname{adj}(Q)v)$. This rational calculation is a polynomial identity after clearing denominators. Subtracting proves (6). In particular nonprincipal minors have not been assigned a sign individually. ∎

**Theorem 4.** Suppose each of the two connected special alternating domains has first homology of rank two, and each has three distinct terminals on the circle. At least one of its six swaps has a trapezoidal difference of span two. The domains need not be cycles.

*Proof.* Root each domain at terminal zero and order the other two basis vectors as $1,2$. The full interface in these coordinates is
$$ X=\begin{pmatrix}1&-1\\0&1\end{pmatrix}. $$
Let $S_1,K_1$ be the symmetric and skew parts of $\operatorname{adj}(V_1)$ and $S_2,K_2$ those of $\operatorname{adj}(V_2)$. In dimension two adjugation is linear and commutes with transpose. Thus $\operatorname{adj}(P)=uS_1+(z-z^{-1})K_1$ and likewise for $Q$. Set
$$ H=\operatorname{tr}(S_2 X S_1 X^T),\qquad J=\operatorname{tr}(K_2 X K_1 X^T). $$
The mixed symmetric-skew traces vanish. Expanding the two-by-two Schur complement gives
$$ T=\operatorname{tr}(\operatorname{adj}(Q)X\operatorname{adj}(P)X^T)+(\det X)^2
   =u^2(H+J)+1-4J. \tag{7}$$
In particular replacing *all* of the cross-minor information by diagonal products would lose the constant term at $u=0$.

Write $a,b,c$ for the three values $(d u_i)^T S_1 d u_i$ in cyclic order, and $d,e,f$ for the analogous second-domain values. Then $U_i/u$ is $a,b,c$ and $V_i'/u$ is $d,e,f$. The six products $k_s$ in (6) after removing $u^2$ are
$$ad,bd,be,ce,cf,af.$$
Each choice gives $D_s=u^2 E_s+1-4J$ where $E_s=H+J-k_s$. The coefficient triple is
$$ (E_s,\;2E_s+1-4J,\;E_s). \tag{8}$$
It is a trapezoid of span two if and only if $E_s>0$ and $E_s+1-4J\ge0$.

The difference $V_i-V_i^T$, up to sign, represents the intersection form of a connected orientable surface of homology rank two. Its sole upper-right entry is zero or $\pm1$: in a genus-zero surface the form is zero, and in genus one with one boundary component it is unimodular. It follows that $J=0$ if either form vanishes, and otherwise $J=\pm1/2$ since $\det X=1$. In the latter case both domain determinants at $z=i$ are $-1$. The value of (1) there is $2-4J$, by (7), whereas one-variable Alexander-Conway normalization gives absolute value zero or one at the corresponding original variable $1$. Hence $J=1/2$. Consequently an integer $E_s\ge1$ is enough in every case.

We give all details of the small remaining inequality. Before the root is removed, a special alternating domain gives a signed directed Laplacian [1, §2.2, Corollary 2.16]. Positive-sign normalization yields nonpositive off-diagonal entries and zero row and column sums. On three vertices write $g,h,i$ for the three symmetric edge conductances (the mean of the two directed multiplicities), indexed so that
$$ (a,b,c)=(h+i,i+g,g+h). $$
Indeed $d u_0=-e_2,d u_1=e_1,d u_2=e_2-e_1$ and the three quadratic forms of the symmetric adjugate are the three vertex degrees in a permuted order; this also proves the displayed conductance parametrization. With conductances $j,k,l$ on the other side write $(d,e,f)=(k+l,l+j,j+k)$. Direct substitution in $H$ yields
$$ H=gj+gl+hj+hk+ik+il. \tag{9}$$
For example the first symmetric adjugate is $\left(\begin{smallmatrix}b&(a+b-c)/2\\(a+b-c)/2&a\end{smallmatrix}\right)$, which verifies (9) without a graph convention. Balance of the directed counts implies that the oriented multiplicity imbalance is the same around the triangle. It is $0$ or $\pm1$ by the intersection-form calculation. Thus the conductances are nonnegative integers with at least two nonzero entries (connectedness), or are all positive half-integers congruent to $1/2$ modulo integers.

For completeness the following finite bilinear certificate supplies the inequality for all real scales in the relevant chambers. Scale both conductance triples by two. For triples $r,s$ let $B(r,s)$ be the six-vector with entries given by the right side of (9) minus the six $k_s$, evaluated at $r,s$ in place of the two conductance triples. Its entries are four times $H-k_s$ on the scaled data. Sort the three coordinates decreasingly on each side. If the ordering is $\pi$, the cone rays $R_1,R_2,R_3$ are the indicator vectors of its first $1,2,3$ positions. Thus any nonnegative ordered triple is a nonnegative combination of the three rays (successive differences give the coefficients). A baseline for doubled integer conductances is $2R_2$ when the last coordinate vanishes and $2R_3$ otherwise. For doubled half-integer conductances it is $R_3$. Subtracting this baseline stays in the same closed cone in each case.

Choose a position $s$ at which $B(R_i,R_j')_s\ge0$ for every ray pair. At such a position the value at any allowed pair is bounded below by the value at the two baselines, by bilinearity. The best such lower bound, minimized over the $6\cdot6$ order pairs, is as follows (row and column baseline order: $2R_2,2R_3,R_3$).
$$ \begin{pmatrix}4&8&4\\8&8&4\\4&4&2\end{pmatrix}. \tag{10}$$
The following exhaustive arithmetic pseudocode is also a reproducible proof of the nine small integers in (10); it involves no search over diagrams or crossing numbers.
```
for each ordered pair of permutations of (0,1,2):
    G,H = prefix-indicator ray lists for the two permutations
    I = {t in 0..5 : B(g,h)[t] >= 0 for every g in G, h in H}
    for r in (2*G[1],2*G[2],G[2]):      # zero-based list indices
        for s in (2*H[1],2*H[2],H[2]):
            record max(B(r,s)[t] for t in I) in its cell
take the minimum in each of the nine cells
```
Here $B$ is the explicit list from (9) and $(ad,bd,be,ce,cf,af)$ above. In particular every set $I$ is nonempty. If either side has integer conductances, (10) gives $H-k_s\ge1$ for some $s$, and $J=0$. Otherwise $H-k_s\ge1/2$ for some $s$ and $J=1/2$. In both cases (8) proves the theorem. In this rank the smallest product is simultaneously the best choice for both coefficient inequalities; an average alone does not ensure this in higher rank. ∎

### The ten-crossing example

In [1, Example 3.17 and Fig. 13, p. 24], the original authors already exhibit both a good swap and a bad swap ($10_{33}$) for the 10-crossing link $L10a140$, whose two special alternating domains are $5_2$ and its mirror. Write $y=u^2=x+2+x^{-1}$. The original absolute polynomial is $4y^2$ (span $4$). By Murasugi-sum additivity of spans and mirror symmetry of the two domains, each component Seifert surface has span $2$ and hence first homology rank $2$; moreover, the nonzero constant term $T(0)=-1$ below rules out a zero intersection form, forcing each rank-2 orientable surface with one boundary component to have genus $1$. Its extremal coefficient is two (the original extremal coefficient is four and the summands are mirrors). Its centered absolute polynomial is $2y-1$: the coefficient of $y$ is fixed by the endpoint and its value at $z=i$ is $-1$ by the intersection form. Consequently $T=4y-1$. The three terminals on both sides must be distinct, since a rank-at-most-one interface would give a correction divisible by $y$, contradicting $T(0)=-1$ as a polynomial in $y$.

Here the preceding calculation forces $J=1/2$ and $H=7/2$. More explicitly, the triangle is an oriented unit cycle plus integral bidirected edges. The rooted unit cycle has determinant one. Adding a bidirected edge adds a rank-one matrix and increases the determinant by the opposite degree, which is at least one and is one on the initial triangle. The final determinant two forces exactly one added edge. Thus on each side the degree triple is a permutation of $(1,2,2)$; one conductance is $3/2$ and the others $1/2$. In (9) the constant baseline contributes $3/2$, and either extra unit on its own adds one. Since $H=7/2$, the two extra coordinates form a missing product in (9). These three missing pairs correspond to the three absent choices $ae,bf,cd$ for the two exceptional degree-one coordinates. The six available products are therefore four twos and two fours. Formula (8) gives respectively $2y-1$ and $-1$. In particular the specified bad knot $10_{33}$ removes the full $4y$ contribution; no outer coefficient remains and the independent constant is negative. The example cannot disprove the existential conjecture.

## 5. Scope

For two domains of unspecified rank, (6) is exact. The six products are now polynomials, not six scalars times one common polynomial. In particular independent coordinate inequalities for the weighted sum do not logically select a single position satisfying all degree inequalities. Even strictness of an average is insufficient: the formal symmetric coefficient rows $(1,3,1,3,1)$ and $(2,1,6,1,2)$ violate different inequalities, but their sum $(3,4,7,4,3)$ increases strictly to the center. These rows illustrate a quantifier obstruction, not link polynomials. We have not found or ruled out a general six-failure diagram. The arbitrary-length identity (3) and exact endpoint do not establish interval support for arbitrary nonperiodic packets. In particular these results do not settle the general Fox or Hirasawa–Murasugi conjectures, nor the minimal-complexity assertion for all alternating diagrams.

## References

1. D. Cimasoni, L. Ferretti, M. Harper, B.-M. Kohli, G. Tahar, *On the Fox, Stoimenow and Hirasawa-Murasugi conjectures*, [arXiv:2612.39215v1](https://arxiv.org/html/2612.39215v1), 23 December 2026. In particular §§2.2–2.4, 3.2–3.3, Remark 4.1. Proposition 3.13 and (13) concern the at-most-two case.
2. H. R. Morton, *Alexander polynomials of closed 3-braids*, Math. Proc. Cambridge Philos. Soc. **96** (1984), 295–299, [DOI](https://doi.org/10.1017/S0305004100062186), [author manuscript, §2 and Theorem 1](https://livrepository.liverpool.ac.uk/3005304/1/Alexander3braids.pdf).
3. M. E. Alrefai, N. Chbili, *On Fox's trapezoidal conjecture for closed 3-braids*, Int. J. Math. **32** (2021), 2150002. See [authors' publication record](https://research.uaeu.ac.ae/en/publications/on-foxs-trapezoidal-conjecture-for-closed-3-braids/).
4. S. Azarpendar, A. Juhász, T. Kálmán, *On Fox's trapezoidal conjecture*, [arXiv:2406.08662](https://arxiv.org/abs/2406.08662).

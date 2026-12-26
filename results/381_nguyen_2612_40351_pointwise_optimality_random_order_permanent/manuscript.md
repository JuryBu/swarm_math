# Pointwise optimality of random-order permanent factors

## Abstract

Consider all symmetric functions on finite nonnegative rows that are invariant under zero padding and whose product bounds the permanent in every dimension. Interpreting Section 11, item 5 of Nguyen [1] pointwise, we determine exactly where the random-order entropy factor attains the pointwise infimum of this class: at uniform-on-support rows and at rows with at most two positive entries, and nowhere else. The proof exposes two rows late enough that their conditional matching odds, evaluated on the visible history without conditioning on a latent partner, belong to a finite separated set. A gap for matrices with a single row type then extends to arbitrary mixed matrices by expansion in the other rows and $k$-copy direct-sum padding. The comparison factor is allowed to be larger elsewhere; the impossibility of an everywhere-dominated improvement ($N \le R$) is a different question. We also establish subadditivity of $R$, certify an unconditional dimension-free neighborhood for the proposed Gamma-branch inequality at $m = 2/5$, and certify strict six-variable local maximality of the conjectured three-dimensional extremizer on a full-dimensional chart cube. Neither of the latter two results is a global solution.

## 1. Definitions and statement

Write \(\operatorname{per}A=\sum_{\sigma}\prod_i A_{i,\sigma(i)}\), the sum over bijections. On a probability simplex write \(H(p)=-\sum_j p_j\log p_j\), using natural logarithms and the continuous boundary convention. In a uniform random ordering of the support, let \(U_j\) be the suffix beginning with coordinate \(j\). For nonzero nonnegative \(a\), define
\[
 \Lambda(p)=\sum_{j:p_j>0}p_j\,\mathbb E\log[p(U_j)/p_j],
 \qquad L_a(p)=\Lambda(p)+\sum_{j:p_j>0}p_j\log a_j,\qquad
 R(a)=\exp\max_{p:\operatorname{supp}p\subseteq\operatorname{supp}a} L_a(p).
\]
Omitting zero coordinates leaves these quantities unchanged. Set \(R(0)=0\). Call a finite nonnegative-valued row factor \(N\) admissible if it is symmetric, zero-padding invariant, and \(\operatorname{per}A\le\prod_iN(a_i)\) for every nonnegative square matrix. Nguyen [1, Prop. 1.1] proves that \(R\) is admissible. His Section 11, item 5 asks whether \(R\) is minimal at individual vectors that are not uniform on their support. We interpret item 5 pointwise: fixing the test row \(a\) first, we ask whether \(R(a)=\inf_{N\text{ admissible}}N(a)\) over all admissible factors \(N\) (with no everywhere restriction \(N\le R\)).

**Theorem 1.** At each fixed nonzero \(a\),
\[
 R(a)=\inf_{N\ {\rm admissible}}N(a)
 \quad\Longleftrightarrow\quad
 a\text{ is uniform on its support or }|\operatorname{supp}a|\le2.
\]
For every other \(a\), fixing \(a\) first, there is a \(\delta_a>0\) such that an explicit admissible choice on the entire class of rows is
\[
 N_a(b)=
 \begin{cases}
 R(b)e^{-\delta_a},& b\text{ has the same positive entries as }ta
                         \text{ up to permutation, for some }t>0,\\
 \|b\|_1,&\text{otherwise}.
 \end{cases}                                                 \tag{1}
\]
In particular \(\delta_{(3,1,1)}=1/160000\) works. Neither continuity of \(N\) nor \(N\le R\) everywhere is imposed in the pointwise infimum, and the competing factor \(N_a\) depends on the fixed test row \(a\).

## 2. The optimizer separates two odds

Fix \(k=|\operatorname{supp}a|\). Use the positive coordinates only. For \(s=1,\ldots,k\) put \(c_s=(s-1)!(k-s)!/k!\). For \(S\ni j\), the probability that the intersection of the suffix with the support equals \(S\) is \(c_{|S|}\). Consequently
\[
 \Lambda(p)=H(p)+\sum_{\varnothing\ne S\subseteq[k]}c_{|S|}\,p(S)\log p(S).       \tag{2}
\]
This identity extends continuously to all faces. We use the curvature estimate of [1, Sec. 2.2], that \(\Lambda-H/2\) is concave. Here is a short check: on the tangent space \(\sum v_j=0\), the positive curvature term of (2) is \(\sum_S c_{|S|}v(S)^2/p(S)\). Use \(c_s=\int_0^1 t^{s-1}(1-t)^{k-s}dt\). For a Bernoulli-\(t\) subset \(S\), put \(w_i=v_i/p_i\). The difference between \(\sum_{i\in S}p_iw_i^2\) and \(v(S)^2/p(S)\) is the pair sum \(\sum_{i<j\in S}p_ip_j(w_i-w_j)^2\) divided by \(p(S)\), and is thus at least the undivided sum. Empty sums contribute zero. The full pair sum equals \(\sum_i v_i^2/p_i\), since \(\sum v_i=0\). Taking expectations gives \(\mathbb E[v(S)^2/p(S)]\le(t-t^2)\sum_i v_i^2/p_i\). Integrating with \(dt/t\) gives the stated curvature estimate, as in [1, Lemma 2.2].

The maximizer \(p^*\) is unique by strict concavity. It is interior: mixing a boundary point with a full-support point costs at most linearly in the concave part \(L_a-H/2\) (the chord bound), whereas gaining a missing coordinate raises \(H/2\) by a positive multiple of \(-t\log t\) plus \(O(t)\). The supporting inequality for \(L_a-H/2\) at \(p^*\) and stationarity of \(L_a\) now imply, for every \(p\),
\[
 \log R(a)-L_a(p)\ge\tfrac12 D(p\Vert p^*)\ge\tfrac14\|p-p^*\|_1^2.             \tag{3}
\]
For clarity the last inequality is the natural-log Pinsker inequality: coarsen to the positive and negative parts of \(p-p^*\) by log-sum; with reference binary mass \(v\), \(D(u\Vert v)\) has second derivative \(1/[u(1-u)]\ge4\), and vanishes with its first derivative at \(u=v\).

Suppose \(k\ge3\) and \(a\) is nonuniform. Among all ratios of coordinates greater than one let \(r>1\) be the smallest, realized by \(a_h/a_l\). Let \(z=p_h^*/p_l^*\). Differencing the two partial derivatives of (2) at the constrained optimum gives
\[
 \log r=\log z-\sum_{T\subseteq [k]\setminus\{h,l\}}
 c_{|T|+1}\log\frac{p_h^*+p^*(T)}{p_l^*+p^*(T)} .                            \tag{4}
\]
The coefficients sum to \(1/2\): with \(s=|T|+1\), each size contributes \((k-s)/[k(k-1)]\). If \(z\le1\), the right side of (4) is nonpositive. For \(z>1\) every logarithm in the sum is positive, at most \(\log z\), and strictly less for nonempty \(T\). Hence
\[
                         r<z<r^2.                                               \tag{5}
\]
In contrast, all finite positive two-row matching odds for the pair \(h,l\), with a second row of the same type, belong to \(\{r a_u/a_v\}_{u,v}\). None belongs to \((r,r^2)\), by the choice of \(r\).

## 3. A loss per row, independent of the number of rows

Let every row of an \(n\)-by-\(n\) matrix have the positive entries of \(a\), in any locations and order. Scaling rows is harmless. The zero-permanent case is immediate. Otherwise sample a matching \(\sigma\) with probability \(\prod_i A_{i,\sigma(i)}/\operatorname{per}A\), and independently order the rows uniformly. Let \(p_i\) be row \(i\)'s assignment marginal. Just before row \(i\), the history records the order and the assignments already revealed. Write \(P_i\) for the actual conditional distribution given this visible history, \(U_i\) for the unused columns in the support of row \(i\), and \(Q_i=p_i|_{U_i}/p_i(U_i)\). Only positive-probability histories matter. The entropy chain rule gives the exact identity
\[
 n\log R(a)-\log\operatorname{per}A
 =\sum_i \bigl[\log R(a)-L_{a_i}(p_i)+\mathbb E D(P_i\Vert Q_i)\bigr].           \tag{6}
\]
Indeed Gibbs weights give \(\log\operatorname{per}A=H(\sigma)+\sum_i p_i\cdot\log a_i\) on the support. Conditional cross-entropy against \(Q_i\), averaged over assignments and order, equals \(\Lambda(p_i)\): for fixed matching the occupied columns are revealed in uniform order. Subtract the average actual conditional entropy in the chain rule. Both losses on the right of (6) are nonnegative. (As a precursor to this entropy-deficit split, Nguyen [1, §8, (8.4)] decomposes an entropy deficit relative to \(2^{n/2}F(A)\), whereas (6) tracks the fixed-type deficit relative to \(R(a)^n\).)

At each row carry along the labels \(h,l\) from (4), and let \(S_*=p_h^*+p_l^*\), \(q_*=p_h^*/S_*\). Put \(b(x)=x/(1+x)\), and let \(d>0\) be the distance from \(q_*\) to the finite set
\[
          \{0,1\}\cup\{b(r a_u/a_v):u,v\in[k]\}.
\]
Positivity is (5). Choose \(\epsilon=\min(S_*/4,dS_*/8)\). If \(\|p_i-p^*\|_1>\epsilon\) in the local labels, (3) pays at least \(\epsilon^2/4\). Otherwise \(p_{ih}+p_{il}\ge S_*/2\), and its normalized high probability differs from \(q_*\) by at most \(\epsilon/(p_{ih}+p_{il})\le d/4\). Here and below the column names are row-specific.

**Two-row exposure.** In this second case consider any realization with \(\sigma(i)\in\{h,l\}\). Let \(i'\) be the owner of the other column in this realization. For each column of the union of these two row supports other than \(h,l\), require its actual owner to be revealed before \(i\), and require \(i'\) after \(i\). The \(t\) required earlier owners are distinct and disjoint from \(i,i'\); \(t\le 2k-2\). The independent order has probability \(t!/(t+2)!\ge1/[(2k)(2k-1)]\) of this event. No restriction is put on any other rows.

On the resulting visible history, row \(i\) is unassigned with available support \(U_i=\{h,l\}\), and there exists some unassigned row \(i'\ne i\) whose available support is contained in \(\{h,l\}\), so the *combined* remaining support of the two witnessing rows \(\{i,i'\}\) has size two and equals \(\{h,l\}\) (allowing \(i'\) to miss one of the two entries). This predicate is determined by the visible history alone. Every compatible completion therefore assigns these two columns to the pair \(\{i,i'\}\), even if other unassigned rows also have positive entries in \(\{h,l\}\). For each feasible orientation the sum over completions of the other rows is the same factor, the permanent of the common remaining submatrix. Thus \(P_i(h)\) is forced to zero or one, or has odds \(r A_{i'l}/A_{i'h}\). This argument uses **all** completions conditional on the displayed history, not a distribution additionally conditioned on the chosen matching or hidden owner. If a history has any witnessing \(i'\), its actual \(P_i(h)\) belongs to the separated set. Meanwhile \(Q_i(h)=p_{ih}/(p_{ih}+p_{il})\). By binary Pinsker the divergence on this history is at least \(2(d/2)^2\).

Counting these histories from below by the preceding matching/order construction and using \(\Pr(\sigma(i)\in\{h,l\})\ge S_*/2\), we conclude from (6) that
\[
 \operatorname{per}A\le (R(a)e^{-\delta_a})^n,\qquad
 \delta_a=\min\left\{\frac{\epsilon^2}{4},
        \frac{S_* d^2}{4(2k)(2k-1)}\right\}>0.                                 \tag{7}
\]

**An explicit constant.** For \(a=(3,1,1)\), symmetry gives \(p^*=(z,1,1)/(z+2)\). Equation (4) specializes to \(2z^4=3^6(z+1)\), with \(7<z<15/2\) by rational endpoint comparison and monotonicity of \(z^4/(z+1)\). In any realization, if \(\sigma(i)\) is a low column take the high/low pair formed by the high column and \(\sigma(i)\); if \(\sigma(i)\) is the high column, choose either low column. Because every such high/low pair has the same target odds, on any resulting successful visible history the relevant pair \(\{h,l\}\) is fixed directly by the observed two unused columns \(U_i\) of row \(i\) (no conditioning on the latent choice is needed). The conditional high probability lies in \((7/8,15/17)\) for the optimizer; actual possibilities are \(0,1/2,3/4,9/10,1\), at distance at least \(3/170\) from that interval. If \(\|p_i-p^*\|_1\le1/200\), the mass of each such pair exceeds \(8/9-1/200>4/5\), so the normalized error is at most \(1/160\). The probability difference exceeds \(1/100\). The matching always qualifies and the order probability is at least \(1/30\). The entropy loss is at least \(1/150000\) for these rows; (3) gives at least \(1/160000\) for the remaining rows. This proves the claimed explicit constant.

## 4. Arbitrary mixed rows and the equality cases

Let \(b\) be a fixed positive type of support size \(k\) for which the all-type bound (7) holds, and put \(c=R(b)e^{-\delta_b}\). It also holds for any square matrix \(D\) with \(m\ge1\) rows obtained by **deleting arbitrary entries** from placements of \(b\). Indeed form the direct sum of \(k\) copies of \(D\), of order \(km\ge k\). Restore each missing weight in an empty position of its row; there are enough columns (with \(s\) retained entries, each row has \(km-s\) empty slots, including empty slots inside its own block) and restoration need not preserve column degrees. The result has all rows of type \(b\) and dominates the direct sum entrywise. Thus \(\operatorname{per}(D)^k\le c^{km}\), even when \(m<k\). The empty permanent is one.

Now take an arbitrary mixed matrix and factor out scalings of all rows of the special type. Expand its permanent by the injective assignments of the nonspecial rows. Each corresponding minor contains only restricted special rows, so its permanent is at most \(c^m\) if \(m\) special rows remain. The sum of weights of the injections is at most the product of the nonspecial row sums (allow all assignments). This is precisely admissibility of (1), including zero rows. No bound on the degree, entries, or count of nonspecial rows was used.

For support size two, (2) gives \(\Lambda=H/2\) and \(R(x,y)=\sqrt{x^2+y^2}\). The \(2\times 2\) circulant matrix with rows \((x,y),(y,x)\) forces \(N(x,y)^2\ge x^2+y^2\). (This two-coordinate formula and circulant tightness witness are already explicit in Jung [2], with positive scaling extending the probability-row case to general nonnegative pairs.) For any uniform positive type with \(k\) entries equal to \(t\), symmetry and uniqueness give uniform \(p^*\), with \(\Lambda(p^*)=k^{-1}\log(k!)\) by the uniform suffix length. The constant \(k\)-by-\(k\) matrix forces \(N(a)\ge t(k!)^{1/k}=R(a)\). Together with (7) and the mixed-row argument this proves Theorem 1. It does not identify the value of the infimum off the equality set, or construct a single factor dominated by \(R\) everywhere and strictly smaller somewhere.

## 5. Two finite certificates for the remaining questions

Use \(f(x)=(1-x)\log(1-x)\), \(F(a)=\exp\sum_j f(a_j)\), \(F(A)=\prod_iF(a_i)\), with \(f(1)=0\). For probability rows let \(m=\max_j a_j\). The proposed continued branch is
\[
 g(m)=m\Gamma(1+1/m)^m(1-m)^{-(1-m)/m}.
\]
This is distinct from [1, (1.8)], where \(\rho(m)=g(m)\) for \(m\le1/3\) and \(\sqrt2\) otherwise.

**Proposition 2.** At \(m=2/5\), \(R(a)<g(m)F(a)\) whenever, after padding and permutation, \(\|a-(2/5,2/5,1/5)\|_1\le1/2000\), with no restriction on support size.

*Proof.* Write \(a_0=(2,2,1)/5\), \(p=(4313,4313,1374)/10000\). For three coordinates (2) reads \(\Lambda=2H/3+\sum_j(1-p_j)\log(1-p_j)/6\). At \(p\), a simplex gradient of \(L_{a_0}\), up to an additive constant, is
\[
 G_j=\log(a_0)_j-\tfrac23\log p_j+\tfrac16\sum_{t\ne j}\log(p_j+p_t).
\]
By the tangent inequality \(\log R(a_0)\le L_{a_0}(p)+\max_jG_j-p\cdot G\). With \(\Gamma(7/2)=15\sqrt\pi/8\), even the lower bound \(\pi>3\) gives
\[
 \log g(2/5)+\log F(a_0)-[L_{a_0}(p)+\max G-p\cdot G]>1/300.                 \tag{8}
\]
(Specifically, using the lower surrogate \(\pi>3\), the left-hand side of (8) lies in \((3940756,3940757)\times 10^{-9}\).) The accompanying rational certificate evaluates the two sides by the range-reduced log series described below.

For dimension-free propagation \(R\) is subadditive. To see this, write \(L=H-\Lambda=-\sum_S c_{|S|}p(S)\log p(S)\), concave and nonnegative. For any \(p\) on the support of \(u+v\), split its mass at \(j\) proportionally to \(u_j,v_j\); let the mixture weights be \(\lambda,1-\lambda\) and the component laws \(p',p''\). Expanding logs gives
\(H(p)+p\cdot\log(u+v)=H_2(\lambda)+\lambda[H(p')+p'\cdot\log u]+(1-\lambda)[H(p'')+p''\cdot\log v]\).
Subtract \(L(p)\ge\lambda L(p')+(1-\lambda)L(p'')\) and apply the two-point log-sum variational bound. This gives \(R(u+v)\le R(u)+R(v)\); vacuous components may be dropped. Monotonicity, \(R(b)\le\|b\|_1\) (since \(\Lambda\le H\)) and \(R(b)\ge\max b_j\) now give \(|\log R(a)-\log R(a_0)|\le(5/2)\|a-a_0\|_1\) on the stated level set. Also \(|f'|\le1\) on \([0,2/5]\). Thus the loss in (8) is at most \(7/4000<1/300\). This is an unconditional local neighborhood result on the level set \(m=2/5\), not a proof at every row of maximum \(2/5\) or throughout \([1/3,1/2]\).

For Open Problem 11.3 of [1], define the three-dimensional global extremum over all \(3\times 3\) row-stochastic matrices \(A\) by
\[
 C_3 := \sup_{A \in \mathcal{R}_3} \frac{\operatorname{per} A}{F(A)}.
\]
(Nguyen [1, §11(3)] proposed the symmetric family \(A(x)\) numerically, and Jung [2] already established the stronger global lower bound \(C_3 \ge 2.69577\); our distinct conclusion below is a full six-dimensional strict local maximality and uniqueness certificate on a chart cube.)

**Proposition 3.** On the six-dimensional \(3\times 3\) row-stochastic polytope \(\mathcal{R}_3\), \(A(x)=xI+(1-x)(J-I)/2\) is a strict local maximizer of \(\operatorname{per}A/F(A)\) at a unique \(x\) in \((66999/100000,67001/100000)\). It is the unique maximizer in the six-dimensional chart cube where each of the six off-diagonal entries differs from \(33/200\) by at most \(1/100000\). At \(x=67/100\), the objective value lies strictly in \((2.69577, 2.6958)\), consistent with the prior bound \(C_3 \ge 2.69577\) of [2].

*Proof.* On this slice \(P(x)=\operatorname{per} A(x)=(6x^3-3x^2+1)/4\), by the six permutations. The derivative of the log ratio is
\[
 \frac{18x^2-6x}{6x^3-3x^2+1}+3\log\frac{2(1-x)}{1+x}.
\]
It is strictly positive and negative respectively at the displayed endpoints (in \((51632,51633)\times 10^{-9}\) at \(66999/100000\) and \((-72659,-72658)\times 10^{-9}\) at \(67001/100000\)). At a root inside, simultaneous permutations of rows and columns act transitively on the off-diagonal coordinates and preserve the log ratio. All six coordinate derivatives there are equal, and their sum times \(-1/2\) is the slice derivative; hence all vanish.

Here are fully reproducible details of the curvature certificate, distinguishing six-dimensional local maximality from checking the one-dimensional slice alone. Order the six free off-diagonal coordinates in **row-major order**:
\[
 d \in \bigl((1,2),\,(1,3),\,(2,1),\,(2,3),\,(3,1),\,(3,2)\bigr),
\]
with \(x_d=A_{ij}\), and set each diagonal entry \(A_{ii}\) to one minus its two free row coordinates. Put \(T_{ijd}=\partial_d A_{ij}\in\{-1,0,1\}\). For the multiaffine permanent \(P\), compute \(P_d,P_{de}\) by replacing the indicated row factors in each permutation monomial by their \(T\)'s; the second derivative on one row is zero. The negative Hessian entries of \(\log(\operatorname{per} A/F(A))\) are
\[
 \sum_{ij} T_{ijd}T_{ije}/(1-A_{ij})+(P_d/P)(P_e/P)-P_{de}/P.
\]
Enclose each entry uniformly over the entire six-dimensional cube by outward rational interval operations, and apply **unpivoted** symmetric elimination (in the stated row-major order, with no pivoting), updating \(M_{ij}\gets M_{ij}-M_{ik}M_{kj}/M_{kk}\) on the trailing square. The six pivot lower bounds, multiplied by 1000 and rounded down, are `5089, 2111, 2874, 1596, 2052, 503`; all six are strictly positive, proving strict concavity throughout the convex cube. Finally, the value at \(67/100\) lies strictly between \(269577/100000\) and \(26958/10000\); this brackets the test value at \(x=67/100\), not the global maximum \(C_3\). No exclusion of distant asymmetric or boundary maxima is claimed.

All numerical enclosures above are reproducible directly from the text and are independently implemented in the companion standard-library Python script `verify_nguyen_2612_40351_pointwise_optimality.py` bundled in the same repository directory. It encloses rational operations outward on a \(2^{-60}\) dyadic lattice: to enclose \(\log x\), halve or double to \(y\in[1,2]\), set \(u=(y-1)/(y+1)\), sum \(2\sum_{j=0}^{24}u^{2j+1}/(2j+1)\), and add the one-sided remainder bound \(2u^{51}/[51(1-u^2)]\). The integral, group-symmetry, and entropy arguments in Theorem 1 do not depend on numerical optimization.

## Sources and scope

[1] The Nguyen, *Random-order entropy bounds for permanents and two conjectures of Gurvits and Samorodnitsky*, [arXiv:2612.40351v1](https://arxiv.org/html/2612.40351v1), §§1, 2, 8 (eq. (8.4)), 11.

[2] Henry Chan Jung, *Conditional scalar certification of the rho(m) row-factor bound up to m = 1/2 and failure of the Orlicz form near m = 1/2*, [author's edition record](https://www.transoperability.com/research/1314/), [version 1.0.4 DOI](https://doi.org/10.5281/zenodo.25644245), [version 1.0.5 DOI](https://doi.org/10.5281/zenodo.25661598). Jung establishes the two-coordinate identity and circulant sharpness witness, conditional scalar certificates for the \(\rho(m)\) branch, and the stronger global lower bound \(C_3 \ge 2.69577\), while leaving the general reductions and full-dimensional questions open. We do not rely on Jung's conditional certificates, and Theorem 1 makes no claim of chronological priority over [2].

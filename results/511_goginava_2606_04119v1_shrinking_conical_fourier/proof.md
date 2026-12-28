# Thin Sets of Rectangular Fourier Sums: Disjoint Arms and Thick Windows

**Abstract.** The width of a variable diagonal cone need not control convergence if it is concentrated on sparse rows. We give a bounded-overlap criterion for almost everywhere convergence for every square-integrable function, with no upper bound on the peak heights, supported by an explicit square-sum estimate for the arm errors. In the opposite direction, any set of indices containing arbitrarily large integer squares escaping along the diagonal admits a real continuous function with rectangular partial sums unbounded at every point. The proof produces bounded frequency blocks with logarithmic partial sums on a fixed rectangle of measure $1/32$. As a consequence, the answers to Questions 1 and 2 of Goginava are no and yes, respectively. Qualitatively, the lacunary special case of the first answer follows from Sjölin's restricted convergence theorem, and the entire bounded-overlap convergence conclusion also follows qualitatively from classical monotone-path convergence via greedy interval coloring.

## 1. Regions and results

Use normalized Lebesgue measure on $T=\mathbb R/\mathbb Z$, and write $e(t)=\exp(2\pi it)$. For the Fourier coefficients with the negative sign convention, put
\[
 S_{M,L}f(x,y)=\sum_{|a|\le M,\ |b|\le L}\widehat f(a,b)e(ax+by).
\]
If $\lambda_n>0$, its diagonal region consists of the positive indices satisfying $1/(1+\lambda_M)\le M/L\le 1+\lambda_L$. Set $w(n)=\lfloor n\lambda_n\rfloor$. With $n=\min(M,L)$ the condition is precisely $\max(M,L)-n\le w(n)$: when $M\le L$ only the lower ratio bound is restrictive, and the other case is its transpose. All limits below are as $n\to\infty$; the cutoffs may depend on the point.

**Theorem 1 (bounded overlap).** Let $I_n=(n,n+w(n)]\cap\mathbb Z$. If $D=\sup_{r\ge1}\#\{n:r\in I_n\}<\infty$, then the sums on the entire region tend to $f$ almost everywhere for every $f\in L^2(T^2)$.

**Theorem 2 (thick diagonal windows).** Suppose $E\subseteq\mathbb N^2$ contains $[h,h+W]^2\cap\mathbb Z^2$ with both $h$ and $W$ arbitrarily large simultaneously. There exists a real $f\in C(T^2)$ such that, at **every** point $z$,
\[
 \lim_{B\to\infty}\sup_{(M,L)\in E,\ \min(M,L)\ge B}|S_{M,L}f(z)|=\infty.
\]
The thresholds are pointwise, not a single sequence of cutoffs giving divergence to infinity at all points.

## 2. Proof on sparse arms

We use two classical inputs: square Fourier sums converge a.e. for $L^2(T^2)$ (Tevzadze, also Fefferman), and the symmetric one-variable Fourier maximal partial-sum operator is bounded on $L^2(T)$ (Carleson–Hunt). For $L\in[n,n+w(n)]$, $S_{n,L}f-S_{n,n}f$ is the $y$-partial sum of degree $L$ of the polynomial $g_n$ with coefficients those of $f$ restricted to $|a|\le n,\ |b|\in I_n$. Let $H_n$ be the maximum absolute value of these differences. Apply the one-variable inequality in $y$ at each $x$, integrate in $x$, and sum. Parseval and nonnegative summation give
\[
 \sum_n\|H_n\|_2^2\le C^2\sum_{a,b}|\widehat f(a,b)|^2
    \sum_n \mathbf{1}_{|a|\le n}\mathbf{1}_{|b|\in I_n}
 \le C^2D\|f\|_2^2 .
\]
The transposed maxima satisfy the same bound. Both sequences of maxima therefore tend to zero a.e., on the same full-measure set where the diagonal sums tend to $f$. This proves uniform tail convergence over the available arms, not just along one predetermined path.

Take $\lambda_{4^k}=1$ for $k\ge1$ and $\lambda_n=1/(2n)$ elsewhere. The index set consists of the diagonal, the arms $\{4^k\}\times(4^k,2\cdot4^k]$ of integer points, and their transposes. The $I_{4^k}$ are disjoint; hence Theorem 1 applies although $n\lambda_n$ is unbounded. Given *any* sequence of positive finite heights $b_k>0$ with no growth restriction, choose $n_1\ge 2$ and $n_{k+1}>\max(2n_k,n_k+\lfloor n_k b_k\rfloor)$, put $\lambda_{n_k}=b_k$, and keep the same off-peak values. Again $D\le1$. In particular the peaks themselves can grow arbitrarily fast. The original example also works with genuinely shrinking peak apertures $\lambda_{4^k}=2^{-k}$: their widths $2^k$ still tend to infinity.

**Classical qualitative shortcuts and scope of Theorem 1.** For Hadamard-lacunary anchors there is an immediate classical shortcut: the convergence theorem for one free and one lacunary cutoff permits even the entire unrestricted second index (Sjölin, Theorem 7.3; see Kojima, p. 164 and §2), so already at the fixed anchors $4^k$ the heights can be prescribed without restriction regardless of slab overlap, rendering the qualitative negative answer to Question 1 a direct corollary of Sjölin (1971). Moreover, the *qualitative* conclusion of Theorem 1 for arbitrary finite overlap $D<\infty$ (without lacunary anchors) also follows from classical monotone-path convergence (Tevzadze; Kojima, Theorem 1, p. 166 and historical 2D statement p. 164): processing the nonempty intervals $I_n=(n,n+w(n)]$ in increasing order of left endpoint $n+1$, at most $D-1$ earlier intervals remain active there, so the intervals admit a proper $D$-coloring; within each color class, ordering each vertical arm in increasing second coordinate and then moving to the next anchor gives a nondecreasing path in $\mathbb N^2$, decomposing the entire region into the diagonal plus at most $2D$ monotone paths. What the proof above contributes beyond these classical qualitative deductions is the direct quantitative square-sum control $\sum_n\|H_n\|_2^2\le C^2D\|f\|_2^2$ on the arm errors. Neither argument purports to characterize arbitrary oscillatory regions.

## 3. A bounded interpolant with large rectangular subblocks

We give the estimates to distinguish a uniform bound on a full polynomial from bounded $L^2$ norm or bounded values only at grid points. This is a Fefferman-type chirp construction combining Goginava's harmonic-sum calculation with a flat-top Fejér interpolation window. Closely related finite *uniform-in-space* blocks appear in Lewko (`Hexagon 2612.09972v1`, §2, Lemma 4 and (2.1)–(2.2), pp. 5–7), which already uses Fejér lattice interpolation of the two-variable chirp, finitely many translates, three modulations with phases $(1,1,i)$, reflected support boxes, even four-corner mixed differences, and separated-scale summation to obtain a bounded real polynomial block with large mixed differences at every point. The three-phase, four-corner, and telescoping mechanisms in Section 4 are materially the same; the flat-top kernel $V = 2K_Q - K_{Q/2}$ below fixes unit Fourier weights across the exact central half-band (avoiding inverse-taper weight decompositions) so that the active cutoffs fall inside an arbitrary prescribed escaping square in $E$.

For even $Q\ge 16$ let $K_q(t)=q^{-1}\bigl|\sum_{v=0}^{q-1}e(vt)\bigr|^2$ and $V=2K_Q-K_{Q/2}$. Its coefficients are $v_a=2(1-|a|/Q)_+-(1-2|a|/Q)_+$. In particular $v_a=1$ for $|a|\le Q/2$ and zero for $|a|\ge Q$. For $q\le Q$,
$Q^{-1}\sum_{r=0}^{Q-1} K_q(t-r/Q)=1$: the average retains only multiples of $Q$ and only the constant survives. By nonnegativity the corresponding average of $|V|$ is at most three. Define
\[
 P(x,y)=Q^{-2}\sum_{r,s=0}^{Q-1}e(rs/Q)V(x-r/Q)V(y-s/Q).
\]
It follows that $\|P\|_\infty\le 9$ everywhere on the torus. The finite character sum, evaluated in $r$ first, selects $s\equiv a\pmod Q$, whence
\[
 \widehat P(a,b)=Q^{-1}v_a v_b e(-ab/Q).
\]
The support lies in $[1-Q,Q-1]^2$. On the central half of the band there is no loss whatsoever from interpolation.

Put $U=[1/4,1/2]\times[1/8,1/4]$, $A=\lfloor Qy\rfloor$, $B=\lfloor Qx\rfloor$, $\beta=Qy-A$, $\alpha=Qx-B$. For $z=(x,y)\in U$, denote by $Z(z)$ the projection of $P$ onto $[0,A-1]\times[0,B-1]$, evaluated at $z$. All weights in this rectangle are one. Summing the geometric progression in $b$ and writing $a=A-r$ yields the exact expression
\[
 Z(z)=\frac{e(Qxy)}{Q}\sum_{r=1}^{A}
 \frac{e(-(r+\beta)x)-e(-\alpha(r+\beta)/Q)}
 {1-e((r+\beta)/Q)}.
\]
Indeed $y-a/Q=(r+\beta)/Q$, and multiplication by $e(B(y-a/Q))$ changes $e(ax)$ to $e(Qxy-\alpha(r+\beta)/Q)$. Here $0<(r+\beta)/Q\le y\le1/4$. On this interval the difference between $1/(1-e(t))$ and $i/(2\pi t)$ is uniformly bounded, by Taylor expansion at zero and compactness away from zero. Thus replacing the denominator reciprocal costs $O(A/Q)=O(1)$ in the normalized sum. Replacing $e(-\alpha(r+\beta)/Q)$ by one in the resulting harmonic sum also costs $O(A/Q)$, since $|1-e(u)|\le 2\pi|u|$. The sums of $e(-rx)$ over initial intervals are uniformly bounded on $1/4\le x\le1/2$; summation by parts against $1/(r+\beta)$ bounds their weighted sum absolutely by a constant. Finally $\sum_{r=1}^{A}(r+\beta)^{-1}=\log Q+O(1)$ uniformly since $Q/8-1\le A\le Q/4$. Consequently
\[
 Z(z)=e(Qxy)\left[-\frac{i}{2\pi}\log Q+O(1)\right],\qquad z\in U .
\]
In particular $|Z(z)|\ge (4\pi)^{-1}\log Q$ for all sufficiently large $Q$. This bound holds throughout a rectangle of measure $1/32$, independently of $Q$.

## 4. Moving the rectangle without losing its real part

For integers $a<b, c<d$, let $D_{a,b;c,d}=S_{b,d}-S_{a,d}-S_{b,c}+S_{a,c}$, the multiplier for $a<|m|\le b$, $c<|n|\le d$. Given $h\ge1$ and any translate $u\in T^2$, set $t=x+y$, $c_j=h+Q+3jQ$ for $0\le j\le2$, and $(\eta_0,\eta_1,\eta_2)=(1,1,i)$. The real polynomial
\[
 F(z)=\frac1{27}\Re\sum_{j=0}^2\eta_j e(c_jt)P(z-u)
\]
has norm at most one. Its three positive support squares and their reflected negatives are separated; in absolute coordinates all lie strictly between $h$ and $h+8Q$. For $z-u\in U$ use $A,B$ at $z-u$. Apply
\[
 D_j=D_{c_j-1,\ c_j+A-1;\ c_j-1,\ c_j+B-1}.
\]
Its four cutoffs are inside $[h,h+8Q]^2$. It kills the other two modulations; on the chosen positive block it selects precisely the rectangle defining $Z(z-u)$. Since the mask is invariant under simultaneous reflection, it commutes with taking real parts. Thus
\[
 D_jF(z)=\tfrac1{27}\Re\{\eta_j e(c_jt)Z(z-u)\}.
\]
For any argument of the nonzero complex number $e(c_0t)Z(z-u)$, the three arguments after multiplication differ successively by $\theta=2\pi(3Qt)$ and $\theta+\pi/2$. At least one of $|\sin\theta|,|\cos\theta|$ is at least $1/\sqrt2$. The inequality $|\sin(v-w)|\le |\cos v|+|\cos w|$ then shows that some real part has magnitude at least $|Z|/(2\sqrt2)$. It follows that on $u+U$
\[
 \max_j |D_jF|\ge c\log Q .
\]
This also implies a lower bound $c\log Q/4$ for the maximum of the symmetric sums on the window. As noted in Section 3, this four-corner mixed-difference, three-phase realification, and separated-scale telescoping architecture is materially shared with Lewko (`Hexagon 2612.09972v1`, §2, Lemma 4 and p. 7), where mixed differences likewise annihilate all full earlier blocks rather than merely their tails.

Choose even $Q_k$ with $2^{-k}\log Q_k\to\infty$. By hypothesis choose pairwise strictly ordered, disjoint intervals $[h_k,h_k+8Q_k]$ with the entire corresponding integer squares in $E$. The 32 translates of $U$ obtained by increments $i/4,j/8$, $0\le i<4$, $0\le j<8$, cover the torus. Cycle through them as $u_k$. Take the preceding polynomials $F_k$ with parameters $h_k,Q_k,u_k$ and let $f=\sum 2^{-k}F_k$. Uniform absolute convergence makes $f$ real and continuous. At any point $z$, infinitely many $k$ have $z\in u_k+U$. For each such $k$ the corresponding difference selects only $F_k$ (absolute frequency intervals are disjoint), and has magnitude at least $c2^{-k}\log Q_k$. At least one of its four defining sums of $f$ is at least one quarter as large. Their smaller index is at least $h_k\to\infty$. This proves Theorem 2, without a rate assumption linking the available base height to the width.

**A qualitative check from classical or finite uniform blocks.** The logarithmic flat-top estimate above is not needed if only existence is sought. Let $g$ be Fefferman's continuous function with unrestricted rectangular sums unbounded at every point. For a given $K>0$ the open sets $\{|S_{m,n}g|>2K\}$ cover the compact torus. Select finitely many cutoffs forming a subcover. Approximate $g$ uniformly by a trigonometric polynomial $p$ with $\|p\|_\infty\le \|g\|_\infty+1$ so closely that all those finitely many projections change by less than $K$ in uniform norm; each is convolution with a fixed integrable product kernel. (Equivalently, one may feed Lewko's finite uniform-in-space real polynomial from §2, Lemma 4 directly as $p$ here.) At each point at least one subrectangle of its signed spectrum then contributes more than $K$: specifically $[-m,m]\times[-n,n]$ with endpoints clamped to the degree of $p$. Choose $Q$ strictly greater than this degree. Move three copies of $p$ to the three centers above; to pick $[-a,a]\times[-b,b]$ at center $c_j$ use endpoints $c_j-a-1,c_j+a$ and $c_j-b-1,c_j+b$. All endpoints stay in the window, the negative copies reflect exactly, and the same elementary phase bound applies. Normalize by $3(\|g\|_\infty+1)$. This gives arbitrarily large differences on the *whole* torus with no control of their rate in $Q$. Taking $K$ successively larger than $2^{2k}$ and summing the separated polynomials with weights $2^{-k}$ proves the qualitative claim again. The argument is a localization of classical unrestricted divergence (or of Lewko's finite uniform block), not a new unrestricted divergence theorem.

## 5. Consequence for monotone apertures and comparison with prior literature

For any $W,H\ge1$, choose $n\ge2(H+W)$ with $n\lambda_n\ge 2W$; removing a finite prefix preserves unboundedness. For every $q\in[n-W,n]$, monotonicity gives $q\lambda_q\ge(n/2)\lambda_n\ge W$. Thus the entire integer square over $[n-W,n]$ is admissible. Theorem 2 applies. Conversely, if the widths are bounded by $D$, every integer belongs to at most $D$ intervals $I_n$; Theorem 1 gives universal a.e. convergence. In the monotone case this is a dichotomy even upon testing only real continuous functions. In the nonmonotone case bounded overlap and large squares are sufficient conditions in opposite directions, not an exhaustive classification.

**Comparison with earlier continuous-function divergence results.**
- *Bakhbukh and Nikishin (1973, §4, p. 1196)* constructed a continuous periodic function with modulus of continuity $O(1/\log(1/\delta))$ whose unrestricted rectangular partial sums diverge throughout an interior square of positive area; this provides a regularity-controlled antecedent, though neither on the whole torus nor along prescribed shrinking cones.
- *Bakhvalov (1997, pp. 1168–1169; 2002)* proved everywhere divergence of continuous functions (also with modulus-of-continuity bounds not claimed here) along *fixed* eccentricity cones: for each fixed ratio bound $\rho>1$ in 1997, and simultaneously for all fixed $\rho>1$ by a single function in 2002. Crucially, the quantifier over fixed $\rho>1$ does not place witnesses inside a shrinking region $\Omega_\lambda$ whose aspect ratio $1+\lambda_n\to 1$ moves with the index $n$.
- *Antonov (2014, p. 498)* established a genuine shrinking-cone continuous counterexample (almost everywhere divergence) under monotonicity and the growth condition $(\log\lambda_n)^2=o(\log n)$. That hypothesis excludes polynomial shrinking apertures such as $\lambda_n=n^{-1/2}$ (which still satisfy $n\lambda_n\to\infty$), and does not assert everywhere unboundedness. In the opposite direction, *Antonov (2017, Theorem 2)* gives a.e. convergence in the Orlicz class $L^{\Phi_2}$ when $\lambda_n=O(1/n)$ is nonincreasing (extended to nonmonotone $\lambda_n=O(1/n)$ by majorization in Goginava, Corollary 6.2). Theorem 2 closes the remaining gap for every monotone sequence with $\sup_n n\lambda_n=\infty$, yielding everywhere unboundedness in $C(T^2)$.

## References

- N. R. Tevzadze, *On the convergence of the double Fourier series of a square summable function*, Soobshch. Akad. Nauk Gruzin. SSR 58 (1970), 277–279.
- C. Fefferman, *On the divergence of multiple Fourier series*, Bull. Amer. Math. Soc. 77 (1971), 191–195, [DOI](https://doi.org/10.1090/S0002-9904-1971-12675-7); *On the convergence of multiple Fourier series*, ibid., 744–745, [DOI](https://doi.org/10.1090/S0002-9904-1971-12793-3).
- M. Bakhbukh and E. M. Nikishin, *Convergence of double Fourier series of continuous functions*, Siberian Math. J. 14 (1973), 832–839 (Russian original: Sibirsk. Mat. Zh. 14 (1973), 1189–1199, §4, p. 1196, [Math-Net.Ru](https://www.mathnet.ru/php/archive.phtml?wshow=paper&jrnid=smj&paperid=4409&option_lang=rus)).
- L. Carleson, *On convergence and growth of partial sums of Fourier series*, Acta Math. 116 (1966), 135–157; R. A. Hunt, *On the convergence of Fourier series*, Orthogonal Expansions and Their Continuous Analogues (1968), 235–255.
- P. Sjölin, *Convergence almost everywhere of certain singular integrals and multiple Fourier series*, Ark. Mat. 9 (1971), 65–90, Theorem 7.3, [DOI](https://doi.org/10.1007/BF02383638).
- M. Kojima, *On the almost everywhere convergence of rectangular partial sums of multiple Fourier series*, Sci. Rep. Kanazawa Univ. 22 (1977), 163–177, Theorem 1 and p. 164, [PDF](https://scirep.w3.kanazawa-u.ac.jp/articles/22-02-001.pdf).
- A. N. Bakhvalov, *Divergence everywhere of the Fourier series of continuous functions of several variables*, Sb. Math. 188 (1997), 1153–1170; *$\lambda$-divergence of the Fourier series of continuous functions of several variables*, Math. Notes 72 (2002), 454–465, [Math-Net.Ru](https://www.mathnet.ru/eng/mzm438).
- N. Yu. Antonov, *On divergence almost everywhere of Fourier series of continuous functions of two variables*, Izv. Saratov Univ. 14 (2014), 497–505, p. 498, [DOI](https://doi.org/10.18500/1816-9791-2014-14-4-497-505); *On $\Lambda$-convergence almost everywhere of multiple trigonometric Fourier series*, Ural Math. J. 3 (2017), 14–21, Theorem 2, [DOI](https://doi.org/10.15826/umj.2017.2.003).
- U. Goginava, *Almost everywhere divergence of double Fourier series along shrinking conical regions*, [arXiv:2606.04119v1](https://arxiv.org/abs/2606.04119v1), Proposition 2.1, Corollary 6.2, and Section 7 (Questions 1 and 2).
- M. Lewko, *On the growth of rectangular partial sums of multiple Fourier series*, [Hexagon 2612.09972v1](https://hexagonmath.org/2612.09972v1), §2, Lemma 4 and pp. 5–7. The Fejér lattice interpolation, three-phase realification, reflected boxes, and separated-scale mixed differences in that lemma are materially shared antecedents; neither its general maximal estimates nor its higher-dimensional arguments are needed here.

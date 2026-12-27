# The range of quadratic density response on an expanding circle

## Abstract

Prescribing the density jet is not the same as prescribing the perturbation jet. At a base map of class one degree higher than the allowed perturbations, the exact range depends on the covering degree: three or more sheets give the full product of the two natural integer spaces, whereas two sheets impose a pointwise differentiability test. The distinction comes from the forced zero of a section of the sign line. At the original, lower regularity of the map we give a finite-branch module description and a target-only hierarchy of finite real feasibility tests. Smooth targets alone do not cure a rough map: there are expanding maps for which not one nonzero smooth first response is attainable. The assertions concern real circle maps and jets of orders one and two, not arbitrary manifolds or arbitrary-order requests.

## 1. Setting and statement

Write $C^j=C^j(\mathbb R/\mathbb Z;\mathbb R)$ for classical integer differentiability; subscript $0$ denotes Lebesgue mean zero. Write $n$ for the differentiability allowed for velocities, not the order of a parameter derivative. An expanding $C^n$ endomorphism $f$ has $d=|\deg f|\ge2$ sheets. Use absolute Jacobians, including for reversing maps. Denote by $L$ its transfer operator, by $\rho>0$ its mass-one fixed density, and by $R=(I-L)^{-1}$ the inverse on the zero-mean space. The standard spectral gap on $C^j$, $0<j\le n-1$, and $\rho\in C^{n-1}$ are recalled in [1, §2.1]. If $f$ is smoother these bounds improve correspondingly. In particular $R$ preserves these spaces, not necessarily gaining any derivatives.

In [1] the general question is **Problem 2.3** and its sufficient theorem is **Theorem 2.5**. The circle specialization is **Problem 6.1**. Its map jet uses a $C^2$ curve in $\mathrm{EEnd}^5$, with $o(t^2)$ in $C^5$; the density remainder is in $C^1$. We write $(u,v)$ for the two map coefficients and $(h,k)$ for the two density coefficients: all are Taylor coefficients, so the second ones are half the second derivatives. For $n=5$, (6.4) of [1] is exactly the following pair (the derivation applies for $n\ge5$):
$$
(I-L)h=-A(u)',\qquad
(I-L)k=-A(v)'+\tfrac12 A(u^2)''-[L(hu)]',\qquad A(p)=L(\rho p).
\tag{1}
$$
Both target means must vanish. These equations are sufficient as well as necessary by [1, Theorem 2.1]: the mean-zero solution is unique and the polynomial map jet is realized by an actual curve, expansion being open. The linear operator statement below holds for integer $n\ge3$. At $n=3$ the first response formula also follows directly: on $C^1_0$ the inverses for nearby maps are uniformly bounded (uniform Lasota–Yorke estimate and spectral isolation; equivalently the usual uniform spectral gap for nearby $C^3$ expanding maps). Transfer is strongly continuous there by the inverse branches, so the inverse is strongly continuous by the resolvent identity. Apply it to $(L_t-L)\rho/t\to-A(u)'$ in $C^1$: differentiate the finitely many local inverse branches at a fixed $C^2$ density, or use $\partial_t L_t\rho=-[L_t(\rho\dot f_t)]'$ and continuity in $C^1$. This explains the $n=3$ endpoint independently of the strict parameter inequality in [1, Theorem 2.1] (compare also the forward linear-response framework of Baladi [5] for smoother or specialized velocity classes). For the uniform inverse bound one can argue by contradiction. A sequence of unit $C^1_0$ almost fixed vectors for maps tending to $f$ has a uniformly convergent subsequence. Its limit is a zero-mean continuous fixed vector, hence zero (divide by the positive fixed density and apply the maximum principle to the dense iterated preimages). Choose $N$ with $\sup_x\sum_{f^N y=x}|(f^N)'(y)|^{-2}<1/2$; this follows from expansion and $L^N 1\le\max\rho/\min\rho$. On nearby maps the same sum is below $3/4$, and differentiating their $N$-iterate transfer gives $\|(L_t^N z)'\|_\infty\le(3/4)\|z'\|_\infty+C_N\|z\|_\infty$. The almost fixed vectors are also almost fixed by the fixed power $N$, contradicting their unit norm.

**Theorem 1 (all bases, first order).** For every integer $n\ge3$ the range is a proper subset of $C^{n-2}_0$. The following are equivalent:
1. Every response to a $C^n$ velocity lies in $C^{n-1}$.
2. The range is exactly $C^{n-1}_0$.
3. The base map is $C^{n+1}$.

For each individual base the branch module in §2 gives the exact range, including all intermediate, map-dependent behavior. There are $C^n$ bases at which no nonzero smooth first target is in the range.

**Theorem 2 (smooth-weight threshold and covering degree).** Let $n\ge5$ and $f\in C^{n+1}$ be expanding; velocities are still only $C^n$. Necessarily $h\in C^{n-1}_0, k\in C^{n-2}_0$. For $d\ge3$ these conditions suffice. For $d=2$, take periodic primitives $W_1'= (L-I)h$ and $W_2'=(L-I)k$. For each $c\in\mathbb R$ set
$$
m=(W_1+c)/\rho,\qquad B_c=W_2-mh-\tfrac12\rho' m^2 .
\tag{2}
$$
The additional necessary and sufficient condition is that **for some $c$ and some circle point $x_0$, the continuous derivative $B_c^{(n-1)}$ has a finite ordinary two-sided derivative at $x_0$**. No differentiability on a neighborhood is required. The additive constant in $W_2$ is immaterial.

In particular, $f\in C^6$, $h,k\in C^4_0$ always suffice for the $C^5$ circle problem, including two sheets. None of these three integer exponents can be independently lowered as a universal guarantee: see §5. Original condition (6.1) of [1] assumes $C^7,C^5,C^4$. Its Proposition 6.2 supplies a family, not an unconditional characterization at $C^5$; its Remark 6.5 already records the full-velocity regularity proviso under the stronger data. Our claim about the exponents does not exclude finer noninteger spaces or exceptional rough maps and data.

## 2. A finite-branch description at the original regularity

On any small evenly covered arc let $y_i(x)$ be the branches, $a_i=(\rho/|f'|)\circ y_i>0$, $b_i=(h/|f'|)\circ y_i$. Then $\sum a_i=\rho$. Define $\mathcal I_f^n$ to be the functions locally in the module $\sum_i a_i C^n$. This is a test on known weights, not a demand that the primitive itself be $C^n$. Indeed $A(C^n)=\mathcal I_f^n$: pulling back a velocity gives the local coefficients; conversely glue local decompositions by a smooth partition of unity on the *target*, lifting each coefficient up its own sheet. This deals with monodromy without invoking global inverse branches.

The exact linear range is
$$
\{h\in C^{n-2}_0 : W_1+c\in\mathcal I_f^n\text{ for some real }c\}.
\tag{3}
$$
To see the regularity dichotomy, if $f\in C^{n+1}$ then the weights are $C^n$ and $A((p/\rho)\circ f)=p$ for every $p\in C^n$. Equation (1) and the spectral gap give exactly $C^{n-1}_0$. (In the orientation-preserving case this smooth-base first-order sufficiency already appears in Galatolo--Pollicott [2, Theorem 4.1] with $k=n+1$; our absolute-Jacobian proof covers reversing maps as well, while the converse $C^{n-1}$ range implication and the non-surjectivity onto $C^{n-2}_0$ are new.) Conversely if all $h$ are $C^{n-1}$, then $A(u)'$ is $C^{n-1}$ for every smooth $u$, since $L$ preserves $C^{n-1}$. Choose cutoffs $u$ equal to one on one sheet above a smaller arc and zero on all others. Thus each $a_i$ is $C^n$. Their sum makes $\rho$ of class $C^n$, so $|f'|=(\rho/(a_i\circ f))$ on that sheet is $C^n$: $f\in C^{n+1}$. Finally $u\mapsto -RA(u)'$ factors through the compact embedding $C^n\hookrightarrow C^{n-1}$ followed by a bounded map to $C^{n-2}_0$. A compact linear map cannot surject onto this infinite-dimensional Banach space by the open mapping theorem. This also rules out identifying the range with the entire rough endpoint.

For both orders at $n=5$ (or $n\ge5$), start with arbitrary normalized targets $h\in C^{n-2}_0,k\in C^{n-3}_0$. Decompose $W_1+c$ locally as above and glue to obtain $u$. Its second flux requirement is
$$
P_2=W_2+e+\tfrac12 A(u^2)'-L(hu)\in\mathcal I_f^n
\tag{4}
$$
for some $e\in\mathbb R$. Vary all first decompositions, not just one; picking the canonical mean lift may lose solutions. The full fiber over each $c,e,u$ is any lift of $P_2$ plus $K=\{p\in C^n:\sum a_i p(y_i)=0\}$. Likewise first lifts of the same primitive differ by $K$. These are iterated affine fibers; the whole set is generally not affine.

Here is an alternative parameterization involving **no preliminary choice of particular lift**. On each chart choose $d-1$ arbitrary $C^n$ coefficients $U_i$ and set $U_d=(W_1+c-\sum_{i<d}a_i U_i)/a_d$. Require $U_d\in C^n$ and match coefficients by branch permutation on overlaps. In (4) put $A(u^2)=\sum a_i U_i^2$, $L(hu)=\sum b_i U_i$. Repeat the elimination for $V_d=(P_2-\sum_{i<d}a_i V_i)/a_d$. Matching gives exactly all $(u,v)$, and every global solution restricts to these parameters. One may instead avoid unknown functions altogether:

**Theorem 3 (data-only tests for every base).** Fix a nested finite exhaustion of a countable dense subset of the target circle. At level $N$ include all inverse images of its first $N$ points. There must exist one bound $M<\infty$ and one nonnegative modulus $\omega(t)\to0$ (the same for every level), such that all the following finite real feasibility problems have solutions. Give each source sample $y$ two jet arrays $p_j(y),q_j(y)$, $0\le j\le n$, bounded by $M$. For each ordered pair of samples at signed local distance $t$, $0<|t|<1/4$, enforce for both arrays
$$
\left|p_j(y+t)-\sum_{l=0}^{n-j}p_{j+l}(y)t^l/l!\right|
\le\omega(|t|)|t|^{n-j}.
\tag{5}
$$
Give $c,e$ the same bound $M$. At every sampled target enforce
$$
\sum a_i p_0(y_i)=W_1+c,\qquad
\sum a_i q_0(y_i)=W_2+e+
\tfrac12\sum a_i' p_0(y_i)^2+
\sum a_i y_i' p_0(y_i)p_1(y_i)-\sum b_i p_0(y_i).
\tag{6}
$$
Coefficients, primitives and branch derivatives are known data. Each problem in the hierarchy involves only finitely many real variables and polynomial constraints of degree at most two. One can index the modulus by a nonincreasing null sequence on dyadic shells. There is no claim of a terminating decision algorithm, of uniform rates, or of rational coefficients for arbitrary inputs.

*Proof.* For true solutions (5) is Taylor's theorem and uniform continuity of the highest derivatives. Conversely take a diagonal convergent subsequence of bounded arrays and constants. Inequality (5) makes their limits uniformly continuous on the dense source samples, which are dense because a covering is open. Extend continuously, and extend (5) by limits (take a nondecreasing continuous majorant for the modulus). For $j<n$, dividing by $t$ shows the derivative of the $j$-th extension is the $(j+1)$-th. Thus the extensions are honest $C^n$ jets. Continuity gives (6) everywhere and hence (1). Keeping only the first equation yields an independent data-only test for (3). In particular feasibility with unbounded jet norms or without the common modulus does not prove solvability. ∎

## 3. Smooth weights: reduction to a real scalar equation

Assume $f\in C^{n+1}$. Then $a_i\in C^n$, $b_i\in C^{n-1}$ when $h\in C^{n-1}$, and $A$ maps onto $C^n$. Equation (1) and the spectral gap force the two regularities stated in Theorem 2. On a fiber write $u_i=m+s E_i$, with $\sum a_i E_i=0$, $\sum a_i E_i^2=1$. Such a direction suffices for a construction. For two sheets it describes every centered velocity. The second flux becomes
$$
B_c+ss'-b s,\qquad b=\sum b_i E_i .
\tag{7}
$$
Indeed $\sum a_i u_i^2=\rho m^2+s^2$ and $\sum b_i u_i=mLh+b s$; $(\rho m)'=(L-I)h$ gives (2). Equation (7) need only be $C^n$, since then its canonical lift divided by $\rho$ and composed with $f$ is an admissible $v$. All other lifts, and all choices of $u$, are covered in §2.

For $d\ge3$ a global nowhere-degenerate centered direction exists explicitly. On the domain start with $\cos(2\pi F(y)/d)$, where $F$ is any lift of $f$. In a fiber these are cosines at $d$ equally spaced angles; they cannot all be equal since a vertical line meets the unit circle in at most two points. Subtract their weighted mean, then normalize by the square root of their positive weighted sum of squares. This gives a $C^n$ periodic direction. Now $b$ is periodic. Choose a periodic positive $s$ so that (7) is smooth by the following elementary steering argument.

**Regular interval lemma.** On a compact interval, given $C^{n-1}$ coefficients $B,b$ and positive endpoint values for $s$, the equation $ss'=g-B+bs$ admits a positive $C^n$ solution for some smooth $g$. One can match prescribed positive local solution germs at both ends provided their $g$ is smooth. To prove this, use $q=s^2/2$ so $q'=g-B+b\sqrt{2q}$. Interpolate the desired positive germs by a positive $C^1$ reference $q_*$; its forcing $g_*$ is continuous and smooth near the ends. Approximate $g_*$ uniformly by smooth functions unchanged near the ends. For initial value $q_*(a)$ the solutions stay uniformly close to $q_*$ by Lipschitz dependence on a positive compact range. To hit $q_*(b)$ exactly, add a scalar multiple of a nonnegative nonzero smooth interior bump to $g$. The derivative of the endpoint with respect to this scalar is the integral of the bump times a strictly positive integrating factor, bounded below uniformly in a small neighborhood of the reference. The intermediate value theorem now gives exact matching. Uniqueness of the regular ODE gives matching germs; $C^n$ follows by the equation. For a circle cut at any point, first solve with $s=1$ *at* the cut and $g=0$ on its neighborhood, then connect the two resulting germs. This proves the assertion for $d\ge3$.

For two sheets choose on the lifted target line
$$
E_1=\sqrt{a_2/(a_1\rho)},\qquad E_2=-\sqrt{a_1/(a_2\rho)} .
$$
For both $d=+2$ and $d=-2$, lifting the branches continuously along $\mathbb R$ yields $y_1(x+1)\equiv y_2(x)$ and $y_2(x+1)\equiv y_1(x)\pmod 1$, so $a_1(x+1)=a_2(x)$ and $a_2(x+1)=a_1(x)$. Hence the signed frame satisfies $E_1(x+1) = -E_2(x)$ and $E_2(x+1) = -E_1(x)$ (not $E_1(x+1) = -E_1(x)$ without relabeling). After swapping sheet labels under $x\mapsto x+1$, the centered basis vector changes sign, so both $b(x)=\sum b_i(x)E_i(x)$ and the scalar coordinate $s(x)$ of any periodic velocity are genuinely antiperiodic: $b(x+1)=-b(x)$ and $s(x+1)=-s(x)$. Therefore $s$ must vanish somewhere. At such a point the $(n-1)$st derivative of $ss'$ is differentiable: its only term containing $s^{(n)}$ is $s s^{(n)}$, differentiable there since $s=0$. The same applies to $b s$ with $b\in C^{n-1}$. Thus (7) forces the condition of Theorem 2.

## 4. Passing through a zero on the two-sheet cover

Translate the point selected by (2) to $x=0$ and abbreviate $B=B_c$. Pick $K>0$ large enough that $\lambda=2-b(0)/K>0$. Take a smooth $g$ with $g(0)=B(0)$ and $g'(0)-B'(0)=K^2-Kb(0)$. Write $H=g-B$. The function $h_*=H/x$, continued at zero, belongs to $C^{n-1}$ near zero. Indeed for $j=n-1$ subtract the Taylor polynomial of $H$ of degree $j+1$ at zero, using the assumed derivative of $H^{(j)}$ there. The remainder and all its derivatives through order $j$ are $o(|x|^{j+1-l})$ at derivative order $l$, by repeated integration. Differentiating the quotient off zero shows that its derivatives extend continuously through order $j$, with the asserted values. This lemma does not require the next derivative elsewhere.

Seek $s=xU$. The equation becomes
$$
xU'=h_*/U+b-U=:\Phi(x,U),\quad U(0)=K,\quad \Phi_U(0,K)=-\lambda .
$$
For clarity, a local proof of the regular-singular existence assertion follows. Rescale $x=\delta z$, $|z|\le1$. In the Banach algebra $C^j[-1,1]$ put $U=K+w$. Write $N_\delta(w)=\Phi(\delta z,K+w)+\lambda w$. Its value at zero in this algebra tends to zero with $\delta$, and its Fréchet derivative at $w=0$ tends to zero in operator norm: $h_*(\delta z),b(\delta z)$ tend to their constant values in $C^j$, and inversion near the constant $K$ is smooth. Uniformly for small $\delta$, the derivative stays small on a sufficiently small ball, by the rational formula and Banach-algebra estimates. The bounded operator $T_\lambda p(z)=\int_0^1 t^{\lambda-1}p(tz)dt$ has norm at most $1/\lambda$ in the sum-of-suprema norm. Hence $w=T_\lambda N_\delta(w)$ has a unique small fixed point. At zero the scalar fixed point is zero. Differentiating the integral (or integrating $d[t^\lambda p(tz)]/dt$) gives the desired equation. Consequently $s'=h_*/U+b$ extends in $C^j$, so $s\in C^n$ with $s'(0)=K$. This produces a simple sign change with smooth $g$.

Extend this local germ with opposite sign to the translate near $1$; there the frame and $b$ also change sign. Between the two zeros the endpoint germs are positive. Connect them using the regular interval lemma. Antiperiodic extension produces a global velocity for which (7) is smooth. The free mean constant for the second flux can be taken zero. This proves sufficiency and finishes Theorem 2.

## 5. Endpoint examples

*Universal smooth-data rectangle.* For $h,k\in C^{n-1}_0$, $W_2\in C^n$. Choose $c$ so $m(x_0)=0$ at any chosen point. At that point the $(n-1)$st derivative of both $mh$ and $\rho'm^2$ is differentiable, by the product rule and the vanishing factor in the sole term containing a possibly nondifferentiable highest derivative. Theorem 2 applies.

*Why one extra derivative on the base cannot be discarded uniformly.* Let $T(x)=\sum_{j\ge0}2^{-j}\operatorname{dist}(2^jx,\mathbb Z)$ minus its mean. It is continuous and nowhere finitely differentiable: the slopes of chords over nested dyadic mesh intervals about a nondyadic point change by $+1$ or $-1$ at each refinement, since finer summands vanish at their endpoints. A finite derivative would force convergence. At a dyadic point one-sided nested right slopes eventually increase by one at each step. Let $J$ denote the zero-mean periodic primitive on mean-zero functions. Set $\rho=1+\epsilon J^{n-1}T$ with small nonzero $\epsilon$, $H' =\rho$, $H(0)=0$. The degree-one lift $H$ conjugates $f=H^{-1}\circ D_d\circ H$ to $D_d(x)=dx$. It is $C^n$ expanding since the derivative of its $j$th iterate has magnitude at least $d^j\min\rho/\max\rho$. Its invariant density is $\rho$, and all branch weights are exactly $\rho(x)/d$. Thus $\mathcal I_f^n=\rho C^n$. For nonzero smooth zero-mean $h$, $W_1\in C^n$ and $W_1$ is nonconstant, by the spectral gap. If $(W_1+c)/\rho$ were $C^n$, dividing on any open set where the numerator is nonzero would make $\rho$ locally $C^n$, impossible. This precludes every such $h$, even paired with $k=0$. In contrast $u=1$ gives forcing $-\rho'\notin C^{n-1}$ and an attainable first response outside $C^{n-1}$.

*Lowering the two target exponents.* For the doubling map, every $h$ has to be $C^{n-1}$: any $h\in C^{n-2}_0\setminus C^{n-1}$ is excluded already linearly. For $h=0$, (2) reduces modulo constants to $W_2$. Set $G=J^{n-2}T$, $k=R G$. Then $k\in C^{n-2}_0$ while $W_2^{(n-1)}=-T$ is nowhere differentiable, since $W_2'=-G$. No two-sheet perturbation realizes this pair. For $d\ge3$ even this choice of regularity is admitted.

*Why prescribing zero response is not prescribing zero velocity.* For doubling take $u(y)=\cos(2\pi y)[1+g(2y)]$, $v=0$. Choose $g$ a small periodic cutoff of $|x|^{n+1/2}$ near zero, so $g\in C^n\setminus C^{n+1}$ there. Then $Lu=0$ while $L(u^2)=\cos^2(\pi x)(1+g(x))^2$ fails to be $C^{n+1}$ near zero (take the positive smooth square root after division). Thus $k = \tfrac12 R\bigl[(L(u^2))''\bigr] \in C^{n-2}\setminus C^{n-1}$ (note that $(L(u^2))''$ has mean zero so $R$ acts after differentiating twice, not on $L(u^2)$). In particular some $C^3\setminus C^4$ second targets with zero first target are attainable at $n=5$. If one actually fixes $u=0$, the range for $k$ is just the linear range. A $C^2\setminus C^3$ second target is always impossible for a smooth base at $n=5$.

*Nonaffinity.* With doubling and zero targets, let $u=\cos(2\pi y)$ and $v=[(L(u^2))'/2]\circ f$. Both $(u,v)$ and $(-u,v)$ solve (1), while $(0,v)$ does not because $L(v)'$ is not identically zero. The solution set cannot be an affine subspace in general.

## Scope and references

The all-base feasibility hierarchy gives exact membership but no finite stopping bound; the simpler pointwise classification requires the smooth-weight threshold. Compactness and the rough conjugacy show why treating a single global smoothness exponent as an all-base image description would lose information. We make no priority assertion.

1. J. Chen, N. Zhang and Y. Zhang, [Explicit Response Formulae and Request Problem for Smooth Expanding Endomorphisms](https://arxiv.org/abs/2611.29878v1), especially §§2.1–2.3, 6.1–6.2, Remark 6.5.
2. S. Galatolo and M. Pollicott, [Controlling the statistical properties of expanding maps](https://arxiv.org/abs/1603.07762), *Nonlinearity* 30 (2017), especially Theorem 4.1 (smooth-base first-order sufficiency for $C^{n+1}$ expanding maps).
3. B. Kloeckner, [The linear request problem](https://arxiv.org/abs/1606.02428). Conjugacy and continuity-equation method.
4. S. Galatolo and J. Sedro, [Quadratic response of random and deterministic dynamical systems](https://arxiv.org/abs/1908.00025), *Chaos* 30 (2020), 023113. Forward response.
5. V. Baladi, *Linear response, or else*, Proceedings of the ICM 2014 (Seoul), Vol. III, 525--545. Forward linear-response survey.

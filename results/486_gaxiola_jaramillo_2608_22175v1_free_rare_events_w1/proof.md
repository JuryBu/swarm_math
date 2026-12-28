# The sharp intensity factor in free Poisson approximation

## Abstract

Let free projections have traces $p_i$, and put $l=\sum p_i>0$ and $S=\sum p_i^2$.
The one-dimensional Wasserstein distance of order one between the law of their sum and the
free Poisson law of intensity $l$ lies between absolute multiples of $S/\sqrt l$.
Hence there is no intensity-independent replacement of the exponent $3/2$ by $2$
in the law of rare events. At fixed intensity the quadratic rate holds even for unequal
traces and at the hard edge. For infinitesimal arrays at fixed intensity the leading
term is $4S/(3\pi\sqrt l)$. We also evaluate the one-trial distance exactly for all
$p \in [0, 1]$, including the endpoints $W(0)=0$ and $W(1)=3\sqrt3/(2\pi)$.
Integrating a Cauchy-transform interpolation once removes the apparent hard-edge singularity.

## 1. Statement and normalization

Write $B_p=(1-p)\delta_0+p\delta_1$, $0\le p\le1$, $\mu=\boxplus_iB_{p_i}$ and
$\nu=\Pi_l$. This free Poisson law has all free cumulants equal to $l$, atom $(1-l)_+$
at zero and density $\sqrt{4l-(x-1-l)^2}/(2\pi x)$ on $[1+l-2\sqrt l,1+l+2\sqrt l]$.
Write $W=\int|F_\mu-F_\nu|$, ordinary scalar $W_1$. This equals the infimum of
$\tau|A-B|$ over tracial self-adjoint couplings used in [1]. Indeed, for a polynomial
$f$ cyclicity gives $\partial_t\tau f(A+tH)=\tau(f'(A+tH)H)$. Approximate a smooth
real $f'$ uniformly on the relevant compact interval by polynomials and integrate the
approximants. Thus for smooth 1-Lipschitz $f$ the difference of traces is at most
$\tau|H|$. Mollification, scalar Kantorovich duality and the commuting quantile
coupling give equality. A transport coupling need not be free.

**Theorem.** Let $q=\sqrt l$ and $m=\max p_i$. For every finite array with $l>0$,
$$ S/(512q)\le W(\mu,\nu)\le30000 S/q. $$
At zero intensity the two laws coincide. The absolute constants are not asserted best.
Since $p_i\le l$, $S/q\le\sum p_i^{3/2}$. Thus $l^{-1/2}$ is the optimal order of
the quadratic intensity factor at both ends, even pointwise up to universal constants.
If along any sequence
$$ m(q^{-1}+q^{-2})\to0,\qquad (S/l)(1+q^{-1})^2\to0, $$
then $W=(4/(3\pi)+o(1))S/q$. In particular this holds at fixed positive intensity
when $m\to0$ since $S\le lm$.

## 2. One trial

For $p=0$ both laws are $\delta_0$, so $W(0)=0$. For $p=1$ the free Poisson law $\Pi_1$
has no zero atom and density $\sqrt{4x-x^2}/(2\pi x)$ on $[0,4]$; evaluating the integral
below directly at $A=2, B=2, T=2\pi/3$ (equivalently taking the limit $p\uparrow1$,
avoiding division by $1-p$) yields $W(1)=3\sqrt3/(2\pi)$.

For $0<p<1$ both laws have the same atom at zero. Quantile coupling sends each nonzero
sample of $\Pi_p$ to 1. Its nonzero submeasure has mass and first moment both $p$;
the cost equals twice its integral of $(x-1)_+$. Set $h=\sqrt p$, $A=1+p$, $B=2h$,
$T=\arccos(-h/2)$. Substitution $x=A+B\cos\theta$ gives
$$ W={4p\over\pi}\int_0^T\sin^2\theta\left(1-{1\over A+B\cos\theta}\right)d\theta. $$
In particular this is exactly $4p/\pi$ times
$$ (1/2-A/B^2)T-\sin(2T)/4+\sin T/B+
 {2(1-p)\over B^2}\arctan\left({1-h\over1+h}\tan(T/2)\right). $$
Indeed $(1-c^2)/(A+Bc)=-c/B+A/B^2-(A^2-B^2)/(B^2(A+Bc))$; apply
$A^2-B^2=(1-p)^2$ and tangent half-angle integration.

Let $U$ have density $2\sqrt{1-u^2}/\pi$ on $[-1,1]$. Then
$W/p^{3/2}=E[|h+2U|/(1+2hU+h^2)]$ and $2E|U|=8/(3\pi)$.
For $h\le1/4$ the integrands differ by at most
$(h+2(2h+h^2))/(1-h)^2\le10h$. The error in the leading term is thus at most
$10p^2$. No finite uniform constant works for any exponent above $3/2$.

## 3. Branch control and an integrated interpolation

Use $G(z)=\int(z-x)^{-1}d\mu(x)$, $\Im z>0$. Put $v=G/(1-G)$, $w(v)=v/(1+v)$ and
$C(y)=2/(1+\sqrt{1+4y})$, $C(0)=1$. Solving $G_{B_p}(z)=(z-1+p)/(z(z-1))$
for $z=1/w+R$ gives $wR^2+(1-w)R-p=0$. Additivity of the free $R$-transform
identifies the endpoints of the following interpolation:
$$ K_t(v)=1+l+1/v+lv+P_t(v),\quad
P_t(v)=(1+v)\sum_i p_i\{C(tp_i v(1+v))-1\},\quad 0\le t\le1. $$
Near $v=0$, the endpoints are precisely the reparametrized compositional inverses
$K_0=G_\nu^{\langle -1\rangle}\circ w$ and $K_1=G_\mu^{\langle -1\rangle}\circ w$
(with $w(v)=v/(1+v)$ as the Cauchy-transform variable, rather than $v$ itself).
Intermediate parameters need not be interpreted as laws.

On $|y|\le1/16$, $|C'|\le2$ by explicit differentiation and
$\Re\sqrt{1+4y}\ge\sqrt{3/4}$. Thus for $|v|\le r$ whenever $mr(1+r)\le1/16$,
$$ |P_t(v)|\le2S|v|(1+r)^2,\qquad |P'_t(v)|\le6S(1+r)^2. $$
Use the product rule and $r(1+r)+(1+r)(1+2r)\le3(1+r)^2$.

Call the case $r=2/q$, $mr(1+r)\le1/16$, $12S(1+r)^2\le l/2$ regular.
For any upper half-plane $z$ there is exactly one root $v_t(z)$ of $K_t(v)=z$
in the open lower half-disk of radius $r$, counted with multiplicity. Indeed
$v(K_t(v)-z)$ is analytic and equals 1 at zero. On the diameter there is no root
by reality. On the lower arc
$$ \Im K_t=(l-r^{-2})\Im v+\Im P_t<0, $$
since $|\Im P_t|\le\sup |P_t'|\,|\Im v|$ by conjugation and integration on a
vertical segment. For $t=0$ exactly one root is in this region (start at $z=iY$
for large $Y$ and continue in the upper half-plane). The argument principle gives
the claim by continuity in $t$. The root is simple, analytic in $z$, differentiable
in $t$, and avoids $-1$. The endpoint branches $w(v_0), w(v_1)$ agree with the
true Cauchy transforms $G_\nu, G_\mu$ by their germs at infinity and the identity
theorem.

Write $L_\sigma(z)=\int\log(z-x)d\sigma(x)$ with argument in $(0,\pi)$.
Implicit differentiation yields
$$ L_\mu-L_\nu=-\int_0^1 H_t(v_t(z))dt,\qquad
H_t(v)=\int_0^v\sum_i p_i^2u C'(tp_i u(1+u))du. \tag{1} $$
Indeed $H'_t=(\partial_t K_t)w'$ since $w'=(1+v)^{-2}$.
The $z$ derivative of the right side is $\int_0^1\partial_t[w(v_t)]dt$.
The constant of integration vanishes at infinity. Even though $w'$ has a pole,
$H'_t$ is regular at $-1$. Hence $|H_t|\le S|v_t|^2\le4S/l$. At continuity
points the imaginary part on the left tends to $-\pi(F_\mu-F_\nu)$.

This boundary difference vanishes for $|x-1-l|>5q$. Any nonreal limit of
$v_t(x+i\eta)$ solves $K_t(v)=x$ with $|v|\le r$ and
$|v|^{-2}\le l+\sup|P'_t|\le5l/4$ by imaginary parts. Thus
$|x-1-l|\le\sqrt{5l/4}+2q+q/2<5q$, a contradiction. Zero cannot be a
limit by the multiplied equation. Real limits give real $H_t$; compactness and
dominated convergence in (1) suffice. Integrating the CDF bound over a width
of $10q$ gives $W\le40S/(\pi q)$, including $l=1$.

If the case is not regular, either $m>q^2/(32(q+2))$ or $S>q^4/(24(q+2)^2)$.
Since $S\ge m^2$, either implies $S\ge\min(q^4,q^2)/9216$. On the other hand
$W\le2q$ by transporting both laws to their common mean using variances $l-S,l$,
and $W\le3\sum p_i^{3/2}\le3q^3$ by [1]. This proves the global upper bound.

## 4. A matching lower bound without regularity

Evaluate the logarithmic potentials at $z=1+l+i64q$ and set $s=1/(32q)$.
Since $m\le\min(1,l)$, $ms(1+s)\le33/1024$, and since $S\le\min(l,l^2)$,
$2S(1+s)^2\le3l$. Thus $|P_t(v)|\le3l|v|$ on the disk of radius $s$.
For $z=1+l+iY$, $Y\ge64q$, the multiplied equation reads
$$ 1-iYv+lv^2+vP_t(v)=0. $$
On the circle $|1-iYv|\ge1$ and the remainder is $\le1/256$. Rouche's theorem
gives one simple root, satisfying $|1-iYv_t|\le1/256$. The endpoint transforms
are physical by continuity from infinity along the ray; $v_t\ne-1$ by this last
bound. Differentiation on a neighborhood of the ray again gives (1).
At $Y=64q$ put $v_*=(i64q)^{-1}$; then $|v_t/v_*-1|\le1/256$.

The series $C(y)=\sum_{k\ge0}(-1)^k c_k y^k$ follows from $C=1-yC^2$,
with $c_k=\binom{2k}{k}/(k+1)$. For $k\ge1$, $c_k\le4^{k-1}$ by successive
ratios. Hence $|C'(y)+1|\le(1-4|y|)^{-2}-1<1/2$ for $|y|\le33/1024$.
It follows that $|H_t(v_t)+Sv_t^2/2|\le S|v_t|^2/4$. In particular,
$$ |\int H_t dt+S v_*^2/2|\le S|v_*|^2
 [(257/256)^2/4+((257/256)^2-1)/2]<3S|v_*|^2/10. $$
Finally $|L_\mu-L_\nu|\le W/Y$ by integrating any scalar coupling, since the
complex logarithm along the real line has derivative bounded by $1/Y$.
This even gives $W\ge S/(320q)$.

## 5. The coefficient and homogeneous comparisons

Under the two smallness conditions of the theorem the regular case applies eventually.
Put $z=1+l+qZ$, $V=qv$. Uniformly for $|V|\le2$ and $0\le t\le1$,
$P_t(V/q)/q=o(1)$ and $C'(tp_i v(1+v))=-1+o(1)$ uniformly in $i$. Hence
$H_t(v_t)=-(S/(2l))(V_t^2+o(1))$. For real $X$ with $|X|<2$, as the array
varies and $\Im Z\downarrow0$ with $\Re Z=X$, $V_t$ tends uniformly in $t$
to $(X-i\sqrt{4-X^2})/2$. Indeed every subsequential limit solves
$V^2-XV+1=0$ and has nonpositive imaginary part; only that root qualifies.
For $|X|>2$ both limiting roots are real. These claims follow from the multiplied
equation, including for varying $t$.

To pass cleanly to the boundary CDF differences $D_n(X)=(l_n/S_n)(F_{\mu_n}-F_{\nu_n})(1+l_n+q_n X)$
along a sequence of varying arrays, omit the countable union of scaled atom locations
of all $\mu_n,\nu_n$ together with $X=\pm2$; for each remaining $X$ choose
$\epsilon_n\downarrow0$ small enough (depending on $n$ and $X$) that the normalized
boundary discrepancy $|D_n(X) + (l_n/(\pi S_n))\Im(L_{\mu_n}-L_{\nu_n})(1+l_n+q_n(X+i\epsilon_n))|$
tends to zero. Applying the compactly supported uniform bound
$|D_n(X)|\le(4/\pi)\mathbf{1}_{[-5,5]}(X)$ (a.e.) directly on the true boundary
functions $D_n$, dominated convergence yields
$$ {qW\over S}\to{1\over2\pi}\int_{-2}^2
 |\Im[((X-i\sqrt{4-X^2})/2)^2]|\,dX={4\over3\pi}. $$
Here $X=2\cos\theta$ and the integral before division by $2\pi$ is
$2\int_0^\pi|\sin(2\theta)|\sin\theta\,d\theta=8/3$.

For $n\ge2$ equal traces $p=l/n$ in $(0,1)$ the known free binomial density (see [3, (9)-(10)])
on $[a,b]$ is
$$ {n\sqrt{(b-x)(x-a)}\over2\pi x(n-x)},\qquad
 a,b=1+(n-2)p\mp2\sqrt{(n-1)p(1-p)}, $$
with atoms $(1-l)_+$ at 0 and $(1-n(1-p))_+$ at $n$. To verify this self-containedly,
set $R=(z-1/w)/n$ in the Bernoulli quadratic; one obtains
$$ z(z-n)w^2+((n-2)z+n-n^2p)w-(n-1)=0. $$
Its discriminant is $n^2(z-a)(z-b)$; select $w\sim1/z$ with square root
asymptotic to $z$. Stieltjes inversion and the residues at $0,n$ give the formula,
with zero residue at threshold. Thus the common zero atom must not be counted as
transported mass, nor may the possible top atom be discarded. At fixed $l$ the
distance is asymptotic to $4l^{3/2}/(3\pi n)$ as $n\to\infty$, not of order $n^{-1/2}$.
This equivalent also holds for $n\to\infty$ with $l\to0$ or $l\to\infty$ provided
$l/n\to0$.

For fixed $n\ge2$ and $l\downarrow0$, condition each law on being nonzero, center
at 1 and scale by $q$. The binomial conditional density converges to the centered
semicircle of radius $2\sqrt{1-1/n}$; the Poisson one tends to the radius-2
semicircle. Indeed substitute $x=1+qu$ into $q/l$ times each density: the
intervals stay bounded and $x(n-x)$ stays bounded below. Dominated convergence
therefore gives convergence in $W_1$. Dilation gives the exact quantile coupling
of the limits. Consequently
$$ W/l^{3/2}\to {8\over3\pi}(1-\sqrt{1-1/n}). $$
This also matches the single-trial case via the degenerate semicircle.
For unequal traces at small intensity the theorem gives matching bounds for
every array, regardless of how many traces dominate. There is no universal
shape-independent leading constant: one trial and a diffuse array already give
different limits for $qW/S$.

There is also an exact high-intensity description without infinitesimal individual
traces. If $l\to\infty$ and $S/l\to b\in[0,1]$, center both laws at $l$ and
scale them by $q$. The Bernoulli sum converges in moments to the semicircle of
variance $1-b$ (a point at zero if $b=1$); the Poisson law converges to the
standard semicircle. Indeed for each fixed $k$ the Bernoulli cumulant of order $k$
is a polynomial in $p$ vanishing at zero, hence has absolute value at most $c_k p$
on $[0,1]$. After scaling, every cumulant of order $k\ge3$ is therefore
$O_k(l^{1-k/2})$, and the second cumulants are $1-S/l$ and 1. The noncrossing
moment formula and moment determinacy give convergence in law; the bounded second
moments give convergence in $W_1$. Thus
$$ W/q\to(8/(3\pi))(1-\sqrt{1-b}). $$
When $b=0$, the earlier first-order equivalent gives the finer nonzero scale
$S/q$. For equal parameters $S/l=p$, including $p$ not tending to zero.

## 6. A shape law for arbitrary small-intensity arrays

A description of the leading cost is possible even when individual probabilities
are not negligible relative to their sum. Let $l\downarrow0$ and order the
weights $a_{j,l}=p_j/l$ decreasingly, padding with zeros. Pass to a subsequence
on which $a_{j,l}\to a_j$ for each $j$. Write $d=1-\sum_j a_j\ge0$.
Define a law $\eta$ by its Cauchy transform $g$, specified near $Z=i\infty$ by
$$ Z=1/V+V\left[d+\sum_j a_j C(a_j V^2)\right],\qquad g(Z)=Z-1/V, \quad V\sim1/Z. $$
Then $W/l^{3/2}\to W_1(\eta,\mathrm{SC})$, where $\mathrm{SC}$ is the centered
semicircle of variance one. For finitely many large weights $a_j$ and dust $d$,
the auxiliary $V$-equation is the classical inverse Cauchy transform of the free
additive convolution of symmetric two-point laws $\frac12(\delta_{-\sqrt{a_j}}+\delta_{\sqrt{a_j}})$
with a semicircle of variance $d$ (which also arises in free-product Green functions
and free zonoid support curves, e.g. [5]); the new content here is its appearance
through the shifted transform $g(Z)=Z-1/V$ governing the conditioned nonzero
Bernoulli limit with diffuse dust $d$ and the resulting $W_1$ scaling limit.
This gives a shape-dependent coefficient, possibly zero when all the mass is
diffuse; in the fully diffuse case Section 5 gives the finer positive equivalent
on the scale $S/q$.

To prove the assertion, use the free additive atom formula [4] iteratively:
for $l<1$ the zero atom has mass $1-l$ (all summands are nonnegative).
Condition the nonzero part on being nonzero, then center at 1 and scale by $q$.
The resulting probability $\eta_l$ has mean zero and second moment $1-S/l^2$
by the first two cumulants. It is tight with uniformly integrable first moments.
Let $\eta$ be any weak subsequential limit, with transform $g$. Evaluate at
$z=1+l+qZ$ for $Z=iY$, $Y>64$ fixed. From the atom decomposition
$$ G_\mu(z)=(1-l)/z+q G_{\eta_l}(Z+q), $$
one obtains $qv\to V=1/(Z-g(Z))$. The denominator is nonzero by its imaginary
part. Section 4 identifies the physical inverse on this ray, and the unexpanded
equation at $t=1$ reads exactly
$$ Z+q=1/V_l+(q+V_l)\sum_j a_{j,l} C(a_{j,l}V_l(q+V_l)),\qquad V_l=qv. $$
Since $|V_l|\le1/32$, the nonlinear correction in the sum, after subtracting 1,
has a tail bounded by a constant times $\sum_{j>k}a_{j,l}^2\le1/(k+1)$.
This proves the stated equation with dust $d$. Its inverse near infinity is
unique: the analytic map $V\mapsto1/Z$ has derivative 1 at zero. The identity
theorem therefore determines $g$ and shows that the whole chosen subsequence
converges to that law. Weak convergence plus uniform integrability gives $W_1$
convergence. The analogous conditioned Poisson laws converge to $\mathrm{SC}$,
and the common zero atoms cancel exactly in the quantile cost. This proves
the assertion, with no assumption of equal parameters.

## References

[1] M. T. Gaxiola and A. Jaramillo, Non-commutative law of rare events,
arXiv:2608.22175v1 (2026), Theorem 3.1 and Remark 3.2 on free rare events.

[2] A. Nica and R. Speicher, Lectures on the Combinatorics of Free Probability,
Cambridge University Press, 2006 (free cumulants and the additive transform).

[3] W. Ejsmont, U. Franz and K. Szpojankowski, Convolution of free binomial
distributions, arXiv:1504.04736, equations (9)-(10) (free binomial and free
Poisson densities).

[4] S. Belinschi, The Lebesgue decomposition of the free additive convolution of
two probability distributions, arXiv:math/0603104, Theorem 4.1(1) (atom theorem
of Bercovici and Voiculescu).

[5] DataCite concept record 10.5281/zenodo.25029194 (2026-12-10), free-zonoid
spectral curve for free convolutions of symmetric two-point laws and semicircle
distributions (related auxiliary $V$-curve; distinct from the conditioned
Bernoulli transport limit $g=Z-1/V$).

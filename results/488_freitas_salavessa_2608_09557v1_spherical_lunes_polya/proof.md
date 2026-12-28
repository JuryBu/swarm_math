# The critical angle parameter for the Dirichlet Polya inequality on spherical lunes

**Abstract.** Let a dihedral lune in the unit sphere of dimension $n$ have angle
$\pi/p$, with integral $p\ge2$. We determine the limiting critical value
of $p/n$ for the Dirichlet Polya inequality at every order. It is
$0.124039982751141\ldots$, attained at a positive scaled offset
$0.0210010725183835\ldots$ from the first degree. Building on the residue-class
telescoping and convex-derivative midpoint comparison of Freitas and Salavessa,
we derive a closed-form uniform tail cutoff $T(n,p)=\max(1,\lceil n^2/[4(p-1)]\rceil)$
that reduces every $(n,p)$ to an explicit finite check without assuming
monotonicity in $p$ and controls the large-$n$ regime. We also give explicit
finite-dimensional bounds and identify the logarithmic displacement and the
constant before integer rounding for both the first-passing parameter $p_*(n)$
and the eventual-passing parameter $p^*(n)$.

## 1. Statements and normalization

Write $b(x)=\tfrac12\log(x(x+1))$ and, with $0\log0=0$, put
$$
 I(s)=\int_0^1\log(s+t)\,dt=(s+1)\log(s+1)-s\log s-1,
 \qquad
 g(s)=\sqrt{1/4+e^{2I(s)}}-1/2-s .
$$
Let $u$ be the unique global maximizer of $g$, and $c=g(u)$.
The Dirichlet Polya inequality means $\lambda_k\ge(n!p)^{2/n}k^{2/n}$ for all
$k\ge1$. Define $p_*(n)$ as the least integer $p\ge2$ for which this holds,
and let $p^*(n)$ denote the threshold of Freitas and Salavessa
[1, Definition 5.2], namely the least integer $p\ge2$ such that every integer
parameter $q\ge p$ satisfies the inequality (clearly $2\le p_*(n)\le p^*(n)$).
All logarithms are natural.

**Theorem 1.** For every $n\ge3$:
1. Every $2\le p\le cn-1$ fails. A violating degree is $K=p+\lceil nu\rceil$.
2. Every $p\ge cn+20\log(4n)+1$ passes at every degree $K\ge p$.

In particular, both $p_*(n)/n\to c$ and $p^*(n)/n\to c$, without assuming
pointwise equality $p_*(n)=p^*(n)$ in all dimensions. With strict endpoints,
$$
 0.124039982751141<c<0.124039982751142,\qquad
 0.0210010725183835<u<0.0210010725183836 .
$$
This implicit transcendental characterization makes no assertion about the
arithmetic nature of $c$.

**Theorem 2 (transition on the integer scale).** Set
$$
 L=\log(1+1/u),\quad A=\log c-\tfrac12\log(u(1+u))
               +\frac1{2(c+u+1)},\quad z_n=cn+\frac{\log n+A}{L}.
$$
For some absolute $M$ and all sufficiently large $n$, every integer
$p$ with $2\le p<z_n-M(\log n)^2/n$ fails and every integer
$p>z_n+M(\log n)^2/n$ passes. Consequently the same two-sided bracketing
holds simultaneously for both thresholds:
$$
 p_*(n)=\lceil z_n+O((\log n)^2/n)\rceil,
 \qquad
 p^*(n)=\lceil z_n+O((\log n)^2/n)\rceil,
$$
with no assertion that $p_*(n)=p^*(n)$ for every $n$ nor about which way to
round when $z_n$ is extremely close to an integer. In particular no bound
$p\ge cn+C$ with constant $C$ suffices for either $p_*(n)$ or $p^*(n)$.
The completely explicit bounds of Theorem 1 and the closed-form tail cutoff
below do not require $M$.

By Theorem E and the cumulative multiplicity formula of Freitas and Salavessa
[1, Lemma 4.3(1) and Lemma 5.1], the degree $K$ has eigenvalue $K(K+n-1)$, and
its greatest order is
$$
 N(K)=\sum_{j=1}^{\lfloor K/p\rfloor}
       \binom{K-jp+n-1}{n-1}.
$$
For completeness, summing each multiplicity summand
$\binom{J-jp+n-2}{n-2}$ over $jp\le J\le K$ gives this expression by
the hockey-stick identity. Thus all orders in a chain pass precisely when
$$
 W(K):=[K(K+n-1)]^{n/2} \ge n!pN(K).                     \tag{1}
$$
Define $N(K)=0$ for $0\le K<p$. The integer to test is equivalently
$W(K)^2-(n!pN(K))^2$.

## 2. A uniform cutoff at the Weyl end

**Lemma 3.** Set $T=T(n,p)=\max(1,\lceil n^2/[4(p-1)]\rceil)$. For any
$n\ge3$ and integer $p\ge2$, if (1) holds on the $p$ consecutive base degrees
$T\le K<T+p$, then (1) holds for all $K\ge T$. In particular, (1) holds for
all $K\ge p$ if and only if it holds for $p\le K<T+p$.

*Proof.* Write $h(t)=t(t+n-1)$, $d=n/2$. For $t>0$,
$$
 W'''(t)=d(d-1)h^{d-3}h'\bigl((d-2)(h')^2+6h\bigr).
$$
For $n\ge4$ this is nonnegative. For $n=3$ the last bracket is
$4h-2>0$ on $t\ge1$, since $(h')^2=4h+(n-1)^2$. Thus $W'$ is convex
on $[R,R+p]$ for $R\ge T$. The midpoint bound, then arithmetic-geometric
mean, gives
$$
 W(R+p)-W(R)\ge pW'(R+p/2)
 \ge np\,h(R+p/2)^{(n-1)/2}.
$$
The second inequality follows from $h'/2\ge\sqrt h$. Now
$$
 4[h(R+p/2)-(R+n/2)^2]
   =4(p-1)R+p(p+2n-2)-n^2\ge0.
$$
Since the mean of $R+1,\ldots,R+n-1$ is $R+n/2$, the increment of
$W$ is at least $np\prod_{i=1}^{n-1}(R+i)$, exactly the increment of
$n!pN$ from $R$ to $R+p$. Induction in each residue class modulo $p$ starting
from the $p$ base degrees $T\le K<T+p$ proves that (1) propagates to all
$K\ge T$; combining this with $p\le K<T$ (and the automatic zero-count cases
$0\le K<p$) yields the equivalence. $\square$

*Attribution and role.* Residue-class telescoping was established in
[1, Section 6], and the convex-derivative midpoint inequality appears in
[1, Appendix D, Lemma D.2] (applied there to a different comparison function);
moreover, for any fixed $(n,p)$ the residue-class polynomials with rational
coefficients are in principle decidable via real-root bounds. The new
ingredient in Lemma 3 is the directly evaluable closed-form uniform cutoff
$T(n,p)=\max(1,\lceil n^2/[4(p-1)]\rceil)$ requiring the increment inequality
only in the tail, which gives $T(n,p)\le 3n$ throughout the linear regime
$p/n\ge c$ and thus feeds directly into the large-$n$ asymptotics of
Theorems 1 and 2.

It follows from [1, Theorem D] that $p\ge n-1$ always passes. Consequently
Lemma 3 gives a direct finite evaluation for both $p_*(n)$ and $p^*(n)$
without assuming monotonicity between neighboring integer parameters: $p_*(n)$
is the least $p\in\{2,\ldots,n-1\}$ whose finite list $p\le K<T(n,p)+p$ has
no negative entry, while $p^*(n)$ is one plus the largest failing
$p\in\{2,\ldots,n-1\}$ (or $2$ if none fails).

## 3. The compact range and the first-order edge

Set $s=(K-p)/n$, $x=K/n$, and $S_n(s)=\sum_{i=1}^{n-1}\log(s+i/n)$.
After division by $n^n$, the first block on the right of (1) is
$p\exp S_n(s)$; the full right side lies between this and
$K\exp S_n(s)$, since the summands decrease. Monotone rectangle bounds give
$$
 nI(s)-\log(1+s) \le S_n(s)\le nI(s)+1+\log n .        \tag{2}
$$
For the left inequality use the right endpoints of all $n$ intervals and
subtract their last term. For the right inequality use the left endpoints
of the last $n-1$ intervals. The omitted integral on the first interval
is at least $\int_0^{1/n}\log t\,dt=(-1-\log n)/n$.

The normalized left side has logarithm
$$
 n b(x)+\tfrac n2\log(1-1/[n(x+1)]) \in [nb(x)-1,nb(x)] .
$$
Here $\log(1-y)\ge-y/(1-y)$ and $n\ge3$.
Thus for $p/n\to\gamma>0$, $s\to s_0<\infty$, the limit of $1/n$ times the
logarithm of the ratio of squared sides of (1) is
$2[b(\gamma+s_0)-I(s_0)]$, even for several blocks. It is nonnegative
for all finite $s_0$ exactly when $\gamma\ge\sup g$.
This compact-scale limit by itself says nothing uniform about the Weyl end.

*Proof of Theorem 1.* The existence, uniqueness, and bounds on $u,c$ are
shown in Section 4. Since $b(c+u)=I(u)$, take $K=p+\lceil nu\rceil$ for
$p\le cn-1$. Then $s\ge u$, $x\le c+u$, and $1+s<p$ because
$s\le u+1/n<1$. The lower bound in (2) gives
$p e^{S_n(s)}>e^{nI(s)}\ge e^{nI(u)}\ge W(K)/n^n$.
This permits additional blocks rather than ignoring them. At fixed
$0<\gamma<c$, one may take $p=\lfloor\gamma n\rfloor$ for
$n\ge\max(3,\lceil2/\gamma\rceil,\lceil1/(c-\gamma)\rceil)$.
To use the alternative witness $K=\lfloor(\gamma+u)n\rfloor$ exactly,
it suffices that $n\ge\max(100,2/\gamma,8/(c-\gamma))$: then
$|s-u|<1/n$, $I'(s)=\log(1+1/s)<5$ in this interval, and
$b'(x)\ge1/(1+c+u)>4/5$ for $x\le c+u$.
Thus $n[I(s)-b(x)]\ge(4/5)n(c-\gamma)-5>0$.

For sufficiency, [1, Theorem D] handles $p\ge n-1$. Otherwise suppose that
$p\ge cn+20\log(4n)+1$. Since $c>1/9$, Lemma 3 gives $T\le3n$;
only $K<T+p<4n$ remain. As $b(c+s)\ge I(s)$ and
$b'(t)\ge1/(t+1)\ge1/5$ up to $t=4$,
$$
 n[b(x)-I(s)]\ge (p-cn)/5\ge4\log(4n)>2+\log(4n^2).
$$
Equations (1) and (2) now give strict positivity in the compact range.
Lemma 3 propagates it at all higher degrees. For $\gamma>c$ fixed, a
convenient fully explicit threshold for $p\ge\lfloor\gamma n\rfloor$ is
$n\ge\max(3,\lceil[42/(\gamma-c)]^2\rceil)$: use
$\log(4n)\le2\sqrt n$ for $n\ge3$. $\square$

## 4. Certification of the one-dimensional maximizer

Let $Q=e^{2I(s)}, \ell=\log(1+1/s)$, and $V=1/4+Q$. Then
$$
 g'=Q\ell/\sqrt V-1,\qquad
 g''=(Q/\sqrt V)[(2-Q/V)\ell^2-1/(s(s+1))].
$$
Both $Q$ and $Q/\sqrt V$ increase; $\ell$ decreases. For
$0<s\le1/1000$, $Q\ge e^{-2}>1/8$, $\ell>6$, so $g'>0$.
For $s\ge3/5$, Jensen gives $e^I\le s+1/2$; consequently
$g(s)<1/[8(s+1/2)]<0.12$. Write $a=18/1000, b_0=24/1000$;
$2\ell(a)^2<1/[b_0(1+b_0)]$, so $g''<0$ throughout $[a,b_0]$.

For reproducibility the remaining scalar sign checks can be performed by
the following small rational certificate. On an interval $[i,j]$, define
$P(z,l)=z^2l^2-z-1/4$. For positive sign test $P(Q(i),\ell(j))>0$;
for negative sign test $P(Q(j),\ell(i))<0$. These implications use
monotonicity of $Q/\sqrt V$, not monotonicity of $P$ at arbitrary $z$.
Bisect at the midpoint until the given test succeeds. Starting with
$[1/1000,a]$ for positive sign and $[b_0,3/5]$ for negative sign,
respectively, the numbers of accepted leaves are 4 and 22. The same sign
tests at the two indicated rational endpoints of the enclosure for $u$
give opposite signs. The bounds on $c$ then follow by inserting the lower
and upper endpoints separately in $Q$, the square root, and the subtraction.
The certified value exceeds the Jensen bound, proving uniqueness globally.

Here are precise error conventions for independently repeating these signs.
Use interval endpoints on the mesh $10^{-35}$, rounding every arithmetic
operation outward. Reduce a logarithm by factors of two to $1\le t\le2$.
With $v=(t-1)/(t+1)$ sum $2\sum_{j=0}^{47}v^{2j+1}/(2j+1)$; its
remaining upper error is $2(9/8)v^{97}/97$. For $0\le y\le2$ sum
the exponential series through degree 36; the remaining upper error is
at most twice the first omitted term. Invert for negative arguments.
The square-root endpoints use integer square roots with outward rounding.
All displayed decimal endpoints denote exact rationals. These finite
checks concern only the univariate extremization, not the all-degree
inequality. Equivalently the contact point satisfies $b'(c+u)=I'(u)=L$
and $b(c+u)=I(u)$; the derivative equation alone does not locate the
global threshold.

## 5. Refinement at the contact point

Hereafter write $d=p-cn$. By Theorem 1 only $-1\le d\le
20\log(4n)+1$ can be ambiguous. In this strip $p/n\to c$, $T\le3n$
for all sufficiently large $n$. It suffices to test the compact range of
Lemma 3. Put $H(s)=b(c+s)-I(s)$. This is strictly positive away from
$u$ on $0\le s\le3$, in the sense of a positive minimum off any fixed
open neighborhood of $u$. By (2) all such degrees pass uniformly.
Moreover $H(u)=H'(u)=0$ and $H''(u)=-b'(c+u)g''(u)>0$, by twice
differentiating $b(s+g(s))=I(s)$. Thus in a sufficiently small fixed
closed interval around $u$, $H(s)\ge k(s-u)^2$ for some $k>0$.
Choose this interval inside $(0,c)$. There is exactly one block there
for large $n$.

Let $E=\log(n!pN(K)/W(K))$. The trapezoid rule, with bounded second
derivative of $\log(s+t)$ uniformly on this interval, gives
$S_n(s)=nI(s)-\tfrac12\log(s(s+1))+O(1/n)$. Expanding $b(c+s+d/n)$
and the finite-$n$ Weyl factor gives, uniformly there,
$$
 E=\log n+C(s)-d b'(c+s)-nH(s)+O((1+d^2)/n),
 \quad C(s)=\log c-\tfrac12\log(s(s+1))+1/[2(c+s+1)].
$$
The functions $C,b'$ are Lipschitz here. Completing the square in
$-nk(s-u)^2+O((1+|d|)|s-u|)$ bounds the maximum from above by
$\log n+A-dL+O((1+d^2)/n)$. For the reverse bound take $K=p+r$,
$r$ a nearest integer to $nu$: $H(r/n)=O(n^{-2})$ by the bounded
second derivative. This degree is included in the finite test since
$T/n\to1/(4c)>u$. Hence the maximum on the contact neighborhood equals
the stated expression. Outside the neighborhood all compact degrees pass;
beyond the cutoff, Lemma 3 transfers validity. Since $L>0$, the sign
criterion yields both the universal failure below $z_n-M(\log n)^2/n$ and
the universal passage above $z_n+M(\log n)^2/n$, proving Theorem 2 for both
$p_*(n)$ and $p^*(n)$ simultaneously. In particular it is the *last order in a
positive-offset degree chain*, not in general the first eigenvalue, that
determines the transition. At supercritical slope the limiting ratio on
finite scales has positive logarithmic margin, but its log rate tends to
zero at $s=\infty$; one should not assert a positive global rate gap.

## 6. Finite examples and scope

Exact evaluation of the finite test for $3\le n\le40$, $2\le p\le n-1$
gives, in successive dimension ranges $3\!:\!8,9\!:\!16,17\!:\!23,
24\!:\!31,32\!:\!39,40$, the values $p_*(n)=p^*(n)=2,3,4,5,6,7$, in agreement
with [1, Theorems 6.4--6.5 and Table 2] (which already tabulate dimensions
through $50$; equality on this finite table does not prove pointwise equality
$p_*(n)=p^*(n)$ for all $n$).

The low-degree failures at $(n,p)=(24,4)$ (at the second distinct eigenvalue,
degree $K=5$) and at $(n,p)=(32,5)$ (in three residue classes, degrees
$K=5,6,7$) were already identified in [1, Remark 5.1(1)]. Our exact check
refines the $(24,4)$ failure to the exact ordered indices $k=23,24$ inside
the degree-$5$ chain ($N(5)=24$, while $K=4$ passes): the label "second" in
[1] refers to the second *distinct eigenvalue*, not to ordered index $2$.
Moreover, for $(24,4)$ (where $T=48$) and $(32,5)$ (where $T=64$), all
failures occur strictly before $T$, and inequality (1) holds strictly on all
$p$ consecutive base degrees in $[T,T+p)$ ($48\le K\le51$ for $(24,4)$ and
$64\le K\le68$ for $(32,5)$); by Lemma 3 no higher degree $K\ge T$ can fail,
certifying that these are the *only* failing degrees for both pairs.

To illustrate the positive-offset drift at larger dimensions, the unique
maximizers of $N(K)^2/[K(K+n-1)]^n$ within the first block have offsets
$K-p=1,4,9,20$ for $(100,12),(250,31),(500,62),(1000,124)$; each is a strict
failure. These finite data illustrate Theorem 2 and do not establish the limit.

Only Dirichlet all-order validity for integral $p\ge2$ is asserted here.
The shifted multiplicities for Neumann chains in [1] do not turn (1) into
the required reversed inequality at the other end of the chain. No
conclusion for that problem or for arbitrary rational angles is needed.

**Reference.** [1] P. Freitas and I. Salavessa, *Spherical n-lunes:
billiards and eigenvalues*, arXiv:2608.09557v1 (2026), Theorems D and E,
Remark 1.3, Definition 5.2, Remark 5.1(1), Lemma 4.3(1), Lemma 5.1,
Sections 4--6, Theorems 6.4--6.5, Table 2, and Appendix D (Lemma D.2).
https://arxiv.org/abs/2608.09557v1

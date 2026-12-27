# A positive lower bound for the planar expander coefficient

## Abstract

For the one-dimensional graphical mean curvature expander of initial height $0\le a\le 8/5$, the coefficient $\mathcal P$ of Lambert and Schnürer satisfies $\mathcal P\ge (1+U'^2)/40$ on the entire radial half-line. We reduce its sign to one angular comparison whose maximum is unique and increases strictly with the initial height. A cubic majorant and fourteen rational Bernstein coefficients suffice for the lower bound; no integration of an approximate ODE is involved. For unrestricted positive heights, positivity fails at a unique transition $a_c$. We characterize $a_c$ exactly and enclose it between $1.60998079$ and $1.60998081$ by certified rational quadrature.

## 1. Statement and normalization

We use the normalization of B. S. Lambert and O. C. Schnürer, *Instability of mean curvature flow in expander coordinates* [1]. In general dimension their expander equation (TeX label `exp ode`, lines 380–394) is
$$U''=(1+(U')^2)\{U-sU'-(n-1)U'/s\}.$$
Here $n=1$, $s=|x|\ge 0$, $U'(0)=0$, $U(0)=a$, and there is **no** factor $1/2$. Write $p=U'$ and $d=U-sp$. The polynomial in their conjecture (TeX label `n 1 P conj`, lines 1949–1968) is
$$\mathcal P = 2Up^3s-2U^2p^2+4p^2s^2-6Ups+2U^2+3p^2+3 = -2p^3ds-2p^2d^2-2pds+3p^2+2d^2+3.$$
Throughout this note, the letter $a$ denotes the initial height $U(0)$, **not** the limiting slope at infinity denoted by $a$ in [1].

**Theorem.** *If $0\le a\le 8/5$, then $\mathcal P(s)\ge (1+p(s)^2)/40$ for every $s\ge 0$. For $a\ge 0$, there is a unique critical height $a_c>0$ with $\inf_{s\ge 0}\mathcal P(s)=0$; for $0\le a<a_c$ the infimum is strictly positive, and for $a>a_c$ the polynomial takes negative values. Moreover, $1.60998079 < a_c < 1.60998081$. An exact integral characterization is given in §4.*

## 2. Reduction to a single worst point

For $a=0$, smooth ODE uniqueness yields the flat solution $U\equiv 0$, $p\equiv 0$, and $\mathcal P\equiv 3$. Suppose $a>0$. Write $X=(s,U)$, $T=(1,p)/\sqrt{1+p^2}$, $\nu=(-p,1)/\sqrt{1+p^2}$, and set $t=X\cdot T$, $b=X\cdot\nu$, $\theta=\arctan p$.

The entire convex graph property and the homeomorphism between initial height and limiting slope/opening angle for planar self-expanding curve shortening solutions were established by Ishimura [2, Prop. 3.2], and the Frenet support variables, curvature first integral, and total turning bound $\theta_\infty<\pi/2$ are due to Halldórsson [3, §6, Lemmas 6.4 and 6.6]. Those foundational properties are classical ingredients rather than new claims here; the new monotonicity proved below concerns the finite-radius comparison functional $H_{a,K}(r)$ and its unique interior maximum.

With arclength differentiation denoted by dots, the expander equation gives curvature $\dot\theta = p'/(1+p^2)^{3/2} = b$, whence
$$\dot t = 1+b^2,\qquad \dot b = -bt,\qquad (t,b)(0)=(0,a).$$
In particular $t$ increases strictly and $b>0$. Direct differentiation yields the first integral $t^2+b^2+2\log b = a^2+2\log a$. Put
$$r=\sqrt{2\log(a/b)},\qquad b=a e^{-r^2/2},\qquad t=\sqrt{r^2+a^2(1-e^{-r^2})}.$$
Because $0<b\le a$ and $1\le \dot t\le 1+a^2$, the arclength system exists globally with $t\to\infty$ and $b\to 0$, so $r$ ranges over $[0,\infty)$. Since $t\,dt/dr = r(1+b^2)$, we have $d\ell/dr = r/t$ and
$$\theta(r)=\int_0^r f_a(x)\,dx,\qquad f_a(x)=\frac{a}{\sqrt{e^{x^2}+a^2 L(x^2)}},\qquad L(z)=\int_0^1 e^{uz}\,du=\frac{e^z-1}{z},\quad L(0)=1.$$
Here $0<f_a(x)<1$ and $f_a(x) < x/\sqrt{e^{x^2}-1}$, whose integral over $(0,\infty)$ equals $\pi/2$ (via $v=e^{-x^2/2}$). Thus $\theta_\infty<\pi/2$ and $ds/d\ell=\cos\theta\ge\cos\theta_\infty>0$, confirming that $r\in[0,\infty)$ parametrizes the whole radial half-line $s\ge 0$ without vertical tangents.

Substituting $b=d/\sqrt{1+p^2}$ and $t=(s+pU)/\sqrt{1+p^2}$ gives the exact cancellation
$$\frac{\mathcal P}{1+p^2} = 3 + 2b^2 - 2pbt.$$
For $K\ge 1$, define $v=(K+2b^2)/(2bt)$ and $H_{a,K}(r)=\theta(r)-\arctan v$ on $r>0$. Because $b,t>0$ and $\theta<\pi/2$, we have $H_{a,K}(r)<0$ if and only if $K+2b^2-2pbt>0$.

**Lemma.** *For fixed $r>0$ and $K\ge 1$, $H_{a,K}(r)$ is strictly increasing in $a>0$. For fixed $a>0$ and $K\ge 1$, $H_{a,K}(r)$ attains a unique interior maximum at a point $r_*(a,K)>0$, and $\max_{r>0} H_{a,K}(r)$ is continuous and strictly increasing in $a>0$.*

*Proof.* Writing $f_a(x)=(e^{x^2}/a^2+L(x^2))^{-1/2}$ shows that $\theta(r)$ strictly increases with $a$. Put $z=r^2$ and $I=e^{-z}$. Multiplying $\partial_a v$ by the positive quantity $2a^2\sqrt I\,t^3$ yields
$$2a^2 I z - Kz - 2K a^2(1-I) \le -Kz < 0,$$
since $Iz\le 1-I$ and $K\ge 1$. Hence $H_{a,K}(r)$ strictly increases with $a$ at every $r>0$.

Using $db/dt=-bt/(1+b^2)$ and $d\theta/dt=b/(1+b^2)$, with $y=b^2$ and $w=t^2$, we obtain
$$\frac{dH}{dt}=\frac{b\,N_K(y,w)}{(1+y)((K+2y)^2+4yw)},\qquad N_K(y,w)=8y^2+(6K+4)y+K^2+2K+(8y-2K)w.$$
As $r$ runs from $0$ to $\infty$, $y$ strictly decreases from $a^2$ to $0$ while $w$ strictly increases from $0$ to $\infty$. Whenever $y\ge K/4$, $N_K>0$. On $0<y<K/4$, the sign of $N_K$ is the sign of
$$\frac{8y^2+(6K+4)y+K^2+2K}{2K-8y} - w.$$
The rational function of $y$ has strictly positive derivative on $(0,K/4)$, so this difference decreases strictly from positive at $r=0$ (or at $y=K/4$) to $-\infty$ as $r\to\infty$, crossing zero exactly once. Therefore $H_{a,K}$ strictly increases up to a unique interior maximizer $r_*(a,K)$ and strictly decreases thereafter. Continuity of the maximum follows from the strict sign crossing of $N_K$ (bracketing $r_*$ on both sides for nearby heights), and strict monotonicity of $\max_r H_{a,K}(r)$ follows by evaluating $H_{a_2,K}$ at $r_*(a_1,K)$ for $a_2>a_1$. $\square$

## 3. A rational cubic proof on the conjectured range

Set $a=8/5$ and $K=119/40$. It suffices to prove $H_{a,K}(r_*)<0$. Choose $l=313/200$ and $R=783/500$. Using the elementary rational bracket
$$\sum_{j=0}^{36}\frac{z^j}{j!} \le e^z \le \sum_{j=0}^{36}\frac{z^j}{j!} + \frac{2 z^{37}}{37!}\qquad (0\le z\le 4),$$
where the tail bound holds because successive term ratios after degree $37$ are at most $4/38$, we compute $y=a^2/e^z$ and $w=z+a^2-y$ purely over $\mathbb Q$ and obtain
$$1 < 10^3 N_K(l) < 2,\qquad -59 < 10^3 N_K(R) < -58,$$
establishing $l < r_* < R$, together with the rational endpoint bounds (verified by squaring positive quantities before comparing square roots)
$$y(R) > \frac{2203}{10000},\qquad b(l) < \frac{4702}{10000},\qquad t(R) < \frac{21891}{10000}.$$

On $u=(x/R)^2\in[0,1]$, define the positive rational cubic
$$g(u)=\frac{849 - 673u + 152u^2 + 9u^3}{1000} \ge \frac{176}{1000} > 0,$$
and the degree-$7$ truncation of $(a/f_a(x))^2 = e^{x^2}+a^2 L(x^2)$:
$$B_7(u)=\sum_{i=0}^{7} R^{2i}\left(\frac{1}{i!}+\frac{a^2}{(i+1)!}\right) u^i,\qquad C(u)=g(u)^2 B_7(u) - a^2 = \sum_{i=0}^{13} c_i u^i.$$
Expanding $C(u)=\sum_{j=0}^{13}\beta_j\binom{13}{j}u^j(1-u)^{13-j}$ via $\beta_j = \sum_{i=0}^j c_i\binom{j}{i}/\binom{13}{i}$, the integer parts of $10^6\beta_j$ ($j=0,\dots,13$) are
$$6051,\ 3133,\ 2249,\ 2837,\ 4304,\ 6056,\ 7546,\ 8340,\ 8177,\ 7058,\ 5373,\ 4101,\ 5060,\ 11332.$$
All fourteen Bernstein coefficients satisfy $\beta_j > 1/500 > 0$, hence $g(u)^2(e^{x^2}+a^2 L(x^2)) \ge g(u)^2 B_7(u) > a^2$ on $[0,R]$, proving $f_a(x) < g((x/R)^2)$ pointwise on $[0,R]$. Term-by-term integration gives
$$\theta(r_*) \le \int_0^R g\!\left((x/R)^2\right)dx = \frac{17987337}{17500000} < \frac{257}{250}.$$
At $h=257/250$, the alternating degree-$9$ sine upper partial sum is strictly smaller than $(829/500)$ times the positive degree-$10$ cosine lower partial sum, proving $\tan(257/250) < 829/500$. On the entire bracket $[l,R]$, $y\ge y(R)$, $b\le b(l)$, and $t\le t(R)$, so
$$v(r_*) \ge \frac{K + 2(2203/10000)}{2(4702/10000)(21891/10000)} = \frac{85390000}{51465741} > \frac{829}{500} > \tan\theta(r_*).$$
Thus $H_{8/5,119/40}(r_*)<0$. By the Lemma, $H_{a,119/40}(r)<0$ for all $0<a\le 8/5$ and all $r>0$, so $\mathcal P(s)/(1+p(s)^2) > 3 - 119/40 = 1/40$ on the entire radial half-line (with $\mathcal P(0)=2a^2+3\ge 3$ at the origin and $\mathcal P\equiv 3$ at $a=0$).

## 4. The transition beyond the conjectured interval

For $K=3$, the exact sign transition occurs at the unique solution of
$$N_3(y(r),w(r))=0,\qquad R_a(r):=(3+2y(r))\cos\!\int_0^r f_a(x)\,dx - 2\sqrt{y(r)w(r)}\sin\!\int_0^r f_a(x)\,dx = 0.$$
Here $R_a(r)$ has sign opposite to $H_{a,3}(r)$. For every fixed $a>0$, as $r\to\infty$ we have $bt\to 0$ and $p\to\tan\theta_\infty<\infty$, so $\mathcal P(s)\to 3(1+\tan^2\theta_\infty)>0$, while $\mathcal P(0)=3+2a^2>0$. Hence $\max_r H_{a,3}<0$ yields a strictly positive infimum of $\mathcal P$, $\max_r H_{a,3}=0$ yields a unique finite zero, and $\max_r H_{a,3}>0$ forces negative values. By continuity and strict monotonicity of $\max_r H_{a,3}$, existence, uniqueness, and the enclosure $1.60998079 < a_c < 1.60998081$ follow from opposite signs of $R_a(r_*(a,3))$ at two rational heights:

| Height $a$ | $10^{11} l$ | $10^{11} h$ | Certified enclosure of $10^{12} R_a(r_*)$ |
|---|---:|---:|---:|
| $160998079/10^8$ | 156578815569 | 156578815571 | $[20209,\ 25424]$ |
| $160998081/10^8$ | 156578815746 | 156578815748 | $[-24570,\ -19355]$ |

*Self-contained certified quadrature algorithm (implemented in the companion script `verify_mcf_expander_ode.py`).* For each row, verify $N_3(l)>0>N_3(h)$ so $r_*\in(l,h)$. At the midpoint $m=(l+h)/2$, approximate $\int_0^m f_a(x)\,dx$ by composite Simpson quadrature on $1024$ equal subintervals and add $(h-l)/2$ to the absolute angle error (since $0<f_a<1$) to cover $r_*\in(l,h)$. Writing $B(x)=e^{x^2}+a^2\int_0^1 e^{ux^2}\,du$, differentiating the positive mixture under the integral sign gives $|B^{(j)}|/B \le 4, 18, 88, 460$ on $x\in[0,2]$ for $j=1,2,3,4$ (each component ratio is a polynomial with nonnegative coefficients in $u,x$, maximized at $u=1,x=2$). With $q_j = B^{(j)}/B$,
$$\frac{f_a^{(4)}}{f_a} = \frac{105}{16}q_1^4 - \frac{45}{4}q_1^2 q_2 + \frac{9}{4}q_2^2 + 3 q_1 q_3 - \frac{1}{2}q_4,$$
so $|f_a^{(4)}| \le |f_a^{(4)}/f_a| \le 6935 < 7000$, bounding the composite Simpson error by $7000 m^5 / (180 \cdot 1024^4)$. Evaluate $e^z, L(z)$ via degree-$36$ positive series with upper tail $2\cdot 4^{37}/37!$, and $\sin,\cos$ on $[0,2]$ via alternating series through degrees $25,24$ (next term negative), enclosing all intermediate rational operations outwards on the dyadic grid $2^{-86}\mathbb Z$ (using integer square roots with upper rounding) and evaluating $y,w$ over the full interval $[l,h]$. Both certified enclosures are strictly separated from zero, proving $1.60998079 < a_c < 1.60998081$. The upper witness $a=1.60998081$ lies outside $[0,1.6]$ and is not a counterexample to the conjecture.

## 5. Consequence for geometric flow

This discharges the positivity hypothesis `n 1 P conj` in [1] across its entire stated height interval $[0,8/5]$. To clarify the exact PDE scope:

- In the detailed one-dimensional gradient-decay theorem of [1] (TeX label `n 1 ur 0 conv thm`, lines 2173–2202), the second branch assumes a convex reference expander with $U(0)\in[0,1.6]$ (under the reference-cone setup with positive limiting slope, so $U(0)>0$; the flat ODE endpoint $a=0$ is included in the ODE conjecture `n 1 P conj` itself, rather than supplying a new expander-coordinate PDE application), positive two-sided initial bounds $0<c_1<u_0<c_2$, nonpositive initial derivative $u'_0\le 0$, and sufficiently small $|u'_0|$. Combining that theorem with the ODE lower bound above yields uniform gradient decay $u'(\cdot,t)\to 0$ (and, as summarized in the introduction of [1, lines 400–413], local oscillation decay and locally uniform subsequential convergence of $u^2-2t$ to a constant).
- As noted in [1, lines 400–413 vs. 2173–2202], the abbreviated second bullet in the introduction neither repeats the monotonicity assumption $u'_0\le 0$ nor explicitly states the height restriction $U(0)\in[0,1.6]$ on the particular reference expander, whereas the detailed theorem and its proof explicitly require both (and lines 2245–2253 discuss how nonpositivity is used to control $(u's-1)^2\ge 1$). The present ODE proof resolves only the positivity conjecture `n 1 P conj`; it does not remove those remaining PDE hypotheses, prove positivity in higher dimensions $n\ge 2$, or establish global uniform convergence of the rescaled profile.

## References

[1] B. S. Lambert and O. C. Schnürer, *Instability of mean curvature flow in expander coordinates*, [arXiv:2610.32819v1](https://arxiv.org/abs/2610.32819v1), 2026.

[2] N. Ishimura, *Curvature evolution of plane curves with prescribed opening angle*, Bull. Austral. Math. Soc. **52** (1995), 287–296, Proposition 3.2.

[3] H. P. Halldórsson, *Self-similar solutions to the curve shortening flow*, Trans. Amer. Math. Soc. **364** (2012), 5285–5309 ([arXiv:1007.1617](https://arxiv.org/abs/1007.1617)), §6, Lemmas 6.4 and 6.6.

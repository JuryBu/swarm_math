# Uniqueness for the joint functional chord Minkowski problem

## Abstract

The Euclidean and spherical chord measures of an integrable log-concave function determine it up to translation throughout the range of the geometric chord Brunn--Minkowski theorem, and for every positive order in dimension one. Building on the functional chord framework of Böröczky and Cai, the geometric chord Brunn--Minkowski theorem of Liu, Lu and Sun, the level-integral extension principle of Bobkov, Colesanti and Fragalà, and the fractional diagonal variation of Fang, Ye and Zhang, our main contribution is to lock the levelwise translations to a single global shift in the equal-mass midpoint case and to reduce equality of the joint measure pair to that rigidity via an all-$q>0$ self-testing identity (accommodating plateaus and vertical cliffs) and a one-sided compact ball truncation. Neither compact support, essential continuity, symmetry, nor a separate entropy hypothesis is required. For context, an explicit rational specialization of the rotating-rectangle family of Li, Wan and Zhang at order seven illustrates why the log-concavity variational method breaks down outside the geometric range without disproving uniqueness there.

## 1. Statement, prior context, and inputs

Let $f=e^{-\phi}$, where $\phi:\mathbb R^n\to(-\infty,\infty]$ is proper, lower semicontinuous, convex, coercive, and has full-dimensional domain. Equivalently $f$ is upper semicontinuous, log-concave and has finite positive integral. Its support is $D_\phi=\overline{\operatorname{dom}\phi}$. Write $C_\phi(u)=\{\phi\le u\}$, $m_\phi=\min\phi$, $M_\phi=e^{-m_\phi}$. The conjugate is $\phi^*(y)=\sup_x(\langle x,y\rangle-\phi(x))$, and $h_D(v)=\sup_{x\in D}\langle x,v\rangle$. All equality statements concern the upper semicontinuous representatives, not just almost-everywhere classes.

For $q>0$, write $d=n+q-1$, and let $A(K)$ be the invariant line integral of $|K\cap\ell|^q$, normalized by Crofton's identity at order one. Thus $A(\lambda K)=\lambda^d A(K)$; $A$ vanishes on the empty set and lower-dimensional compact convex sets. Set
$$
 A_\phi(u)=A(C_\phi(u)),\qquad J(\phi)=\int_{\mathbb R} e^{-u}A_\phi(u)\,du .
$$
The change $s=e^{-u}$ gives precisely the functional chord integral $I_q(f)$ of [1], with no degree factor.

**Theorem.** Suppose either $n=1,\ q>0$, or $n\ge2,\ 0<q\le n+3+\eta_n$, with the constant in Theorem 1.1 of Liu, Lu and Sun [2]. Two functions as above have the same pair of functional chord measures of order $q$ if and only if they are translates.

**Relation to prior work.** For $q=1$, the joint chord measure pair coincides with the surface-area measure pair [1, Lemma 5.8], for which up-to-translation uniqueness without regularity assumptions is already proved by Rotem [3, Corollary 3.3] (see also Falah and Rotem [4, Theorem 1.5]). For convex bodies, geometric chord uniqueness in the range $0<q\le n+3+\eta_n$ is proved in [2, Theorem 8.1]. For general monotone $\gamma$-concave set functionals, the non-strict level-integral inequality (5) below follows from Bobkov, Colesanti and Fragalà [5, Theorem 4.2 and Remark 4.3] (taking $\alpha=0$ and $0<\gamma\le\min(1,1/d)$); we include the short one-dimensional transport derivation to track exact equality across all open heights and eliminate height-dependent translation drift. In the fractional subrange $0<q<1$ ($q=1-s$), the diagonal entropy formula (7) coincides up to the conversion $J=\frac{q(1-q)}{2n\omega_n}\mathcal I_s$ with the nonlocal energy variation of Fang, Ye and Zhang [6, Proposition 5.3 and Corollary 5.4 (5.5)] (whose Theorem 1.2 addresses existence and total mass rather than joint uniqueness); our $f^a$-mass derivation unifies all $q>0$ including plateaus and cliffs. Finally, the rotating-rectangle family $R_t$ used in Section 5 was introduced for geometric chord non-concavity by Li, Wan and Zhang [7, Theorem 1.6 and Section 5.2], who showed failure already for $q>n+1+\beta_*$ ($\beta_*\in(2,3)$, hence $q=6$ in the plane); our computation at $q=7$ provides an elementary exact rational witness of midpoint log-concavity failure for indicators.

Here is the normalization of the pair and the variational inputs we use. Put $K_s=C_\phi(-\log s)$, $M=M_\phi$, $c=2q/\omega_n$ where $\omega_n$ is the unit ball volume. For $x\in\partial K$, put $V(K,x)=n^{-1}\int_{\rho>0}\rho(u)^{q-1}\,du$, where $\rho(u)=\sup\{r\ge0:x+ru\in K\}$ and $du$ is sphere area. Define $B_\phi=\{0<f<M\}$, $V_x=V(K_{f(x)},x)$ on its full-volume differentiability set. In the notation of [1], $(\mu_\phi,\nu_\phi)=(\mathcal F_q^e(f),\mathcal F_q^s(f))$. For nonnegative Borel tests their defining action is
$$
 \mu_\phi[\xi]=M A(K_M)\xi(0)+c\int_{B_\phi}f V_x\,\xi(\nabla\phi)\,dx,\quad
 \nu_\phi[\zeta]=c\int_{\partial D_\phi}\int_0^{f(x)}
 V(K_s,x)\zeta(\nu_{D_\phi}(x))\,ds\,d\mathcal H^{n-1}(x).
$$
Undefined normals on null sets do not affect these integrals. Both measures are translation invariant in the primal variable. Theorem 5.6 and Proposition 5.7 of [1] give $\mu_\phi[1]=J(\phi)>0$, finite first moment of $\mu_\phi$, and finite mass of $\nu_\phi$. The pair is jointly centered, i.e. $\int y\,d\mu_\phi+\int v\,d\nu_\phi=0$ [1, Theorem 2]. For such a pair abbreviate
$$
 G_\phi(\psi)=\mu_\phi[\psi^*]+\nu_\phi[h_{D_\psi}].
$$
The horizon function of $\psi^*$ equals $h_{D_\psi}$ [1, Lemma 3.8]. For any $z\in\operatorname{dom}\psi$ the two integrands have lower bounds $\langle z,y\rangle-\psi(z)$ and $\langle z,v\rangle$, respectively. Thus $G$ is defined in $(-\infty,+\infty]$. Joint centering makes it invariant under translation of its argument. Theorem 1 of [1] says in particular that
$$
 \left.\partial_{s+} J((\phi^*+s\psi^*)^*)\right|_{s=0}=G_\phi(\psi)
 \tag{1}
$$
if $e^{-\psi}$ is nontrivial, upper semicontinuous, log-concave and compactly supported. Its conjugate then has at most linear growth. We never invoke (1) in an unbounded direction. The geometric result [2, Theorem 1.1] is concavity of $A^{1/d}$ under Minkowski combinations for all convex bodies in $\mathbb R^n$ ($n\ge2$), with equality precisely for homothetic bodies. In dimension one it reduces to additivity of interval length because $A([a,b])=(b-a)^q$. Translation invariance proves the easy direction of the theorem.

## 2. The level inequality and its rigidity

A coercive proper closed convex potential admits a bound $a|x|-b$, $a>0$ [1, Lemma 2.1]. Consequently its conjugate is finite on a neighborhood of zero, and $A_\phi(u)\le C(1+|u|)^d$ for $u\ge m_\phi$. For $u>m_\phi$ the sublevel is a convex body: combine a minimizer with a small ball in the domain on which the potential is bounded. For fixed $v$, $u\mapsto h_{C_\phi(u)}(v)$ is finite, nondecreasing and concave on this half-line, by convexity of the epigraph. Its continuity gives Hausdorff continuity of the levels: on compact height intervals the bodies are uniformly bounded, hence their supports are equi-Lipschitz on the sphere, and pointwise convergence is uniform. The continuity of $A$ on compact convex sets [1, (4.6)] now gives continuity and positivity of $A_\phi$ there. These estimates justify all layer integrals even for $0<q<1$. The minimum level may be a full plateau or lower dimensional; its value at this single height is immaterial for Lebesgue integration.

Write $b=1-t,\ 0<t<1$, and set $\phi_t=(b\phi_0^*+t\phi_1^*)^*$. The summand combination is closed convex and proper: both conjugates are finite near zero, have affine minorants, and their effective domain in the sum is the intersection. Explicitly,
$$
 \phi_t(x)=\min_{bx_0+tx_1=x}\{b\phi_0(x_0)+t\phi_1(x_1)\}
 \tag{2}
$$
whenever finite. Indeed bounded cost forces bounded $x_i$ by the common linear coercive bound and lower bounds for both potentials. The infimum therefore defines a closed convex function (also when a sequence of constraint values converges), whose conjugate is the indicated sum. This proves (2) and the absence of any closure defect. Its effective domain is the weighted Minkowski sum of the two domains; it has interior, inherits the linear coercive bound, and has minimum $bm_0+tm_1$. No assertion that the conjugates are everywhere finite is necessary. In particular
$$
 b C_{\phi_0}(u)+t C_{\phi_1}(v)\ \subset\ C_{\phi_t}(bu+tv).
 \tag{3}
$$
Set $W_i(u)=e^{-u}A_{\phi_i}(u)$ on $u>m_i$, zero elsewhere, including the endpoint. For interior arguments, (3), geometric concavity, and arithmetic-geometric means give, in succession,
$$
 A_{\phi_t}(bu+tv)\ \ge\
 A(bC_{\phi_0}(u)+tC_{\phi_1}(v))\ \ge\
 (bA_{\phi_0}(u)^{1/d}+tA_{\phi_1}(v)^{1/d})^d
 \ \ge A_{\phi_0}(u)^b A_{\phi_1}(v)^t.
 \tag{4}
$$
Multiplying by the exponential yields the one-dimensional Prékopa--Leindler hypothesis.

For clarity and to isolate the exact equality conditions (beyond the non-strict inequality obtainable from [5, Theorem 4.2]), we give the transport proof directly. Put $J_i=\int W_i$ and let $T:(m_0,\infty)\to(m_1,\infty)$ equate the cumulative distributions of $W_0/J_0$ and $W_1/J_1$. It is an increasing $C^1$ bijection, since both densities are continuous and strictly positive there. With $U(u)=bu+tT(u)$, substitution in the layer integral gives
$$
 J_t\ge\int W_0(u)^b W_1(T(u))^t(b+tT'(u))\,du
 \ge\int W_0(u)^b[W_1(T(u))T'(u)]^t\,du=J_0^bJ_1^t .
 \tag{5}
$$
The integration range is $u>m_0$; $U$ maps this interval onto $(bm_0+tm_1,\infty)$. This also proves concavity of the logarithm along the whole segment by interpolating any two interior path points on the dual side.

Assume $J_0=J_1$ and equality at $t=1/2$. All nonnegative gaps in (4),(5) vanish along the transport almost everywhere and, by continuity on the open half-line, everywhere. In particular $T'=1$, $T(u)=u+\delta$ and $W_1(u+\delta)=W_0(u)$. Equality of arithmetic and geometric means in (4) forces $A_{\phi_1}(u+\delta)=A_{\phi_0}(u)>0$. These two identities give $\delta=0$ and $m_0=m_1=m$. Geometric equality gives homothety of each pair of levels, and equal positive integrals fix the dilation at one. Also $A$ is strictly increasing under proper inclusion of convex bodies: a strict enlargement contains an open ball disjoint from the smaller body, and a positive-measure family of lines has positive chord length in that ball. (In dimension one compare lengths.) Thus for each $u>m$ there is a unique $w(u)$ with
$$
 C_{\phi_1}(u)=C_{\phi_0}(u)+w(u),\qquad
 C_{\phi_{1/2}}(u)=C_{\phi_0}(u)+w(u)/2 .
 \tag{6}
$$
A bounded nonempty set has no nonzero translation period, which proves uniqueness here.

It remains to rule out a change of translation with height. For a basis vector $e_j$,
$w_j(u)=h_{C_{\phi_1}(u)}(e_j)-h_{C_{\phi_0}(u)}(e_j)$.
Each summand is locally Lipschitz: on a compact subinterval $[a,b]\subset(m,\infty)$, enlarge it to $[a',b']$ in the same open interval; by monotonicity and concavity every interior secant slope is between zero and $(h(b')-h(a'))/(a-a')$. Hence every coordinate is locally absolutely continuous. For $h(u)=h_{C_{\phi_0}(u)}(e_j)$, (3) with the two orders of $u-\epsilon,u+\epsilon$, followed by (6), yields
$$
 w_j(u\pm\epsilon)-w_j(u)\le 2h(u)-h(u-\epsilon)-h(u+\epsilon).
$$
At every joint differentiability point the right side is $o(\epsilon)$. Dividing by positive $\epsilon$ gives both $w_j'(u)\le0$ and $-w_j'(u)\le0$. This uses only first differentiability and finitely many directions. Absolute continuity on compact intervals makes $w$ constant; an almost-everywhere derivative alone would not suffice. Descending intersection recovers the minimum levels, and the entire sublevel families determine the potentials pointwise. Thus equality at the midpoint with equal masses is equivalent to translation.

## 3. The diagonal term

For every $q>0$, independently of geometric concavity, we claim
$$
 G_\phi(\phi)=(d+1)J(\phi)-\int_{\mathbb R}u e^{-u}A_\phi(u)\,du .
 \tag{7}
$$
The last term, with the displayed minus sign, is $+\int_0^M(\log s)A(K_s)\,ds$ when added to $(d+1)J$. Its absolute convergence follows from the polynomial layer bound and the finite lower endpoint. (For $0<q<1$, setting $q=1-s$, this recovers the diagonal identity in [6, Proposition 5.3 and Corollary 5.4 (5.5)] after multiplying by $\frac{q(1-q)}{2n\omega_n}$.) Translate a minimizer to zero. Then the supports of all nonempty levels and of $D_\phi$ have nonnegative support functions, and $\langle x,\nabla\phi(x)\rangle=\phi^*(\nabla\phi(x))+\phi(x)\ge\phi(x)-m_\phi\ge0$ at every differentiability point in $B_\phi\cap\operatorname{int}D_\phi$.

There are two components in the Euclidean test $\phi^*$. Off the plateau, Fenchel equality yields $\phi^*(\nabla\phi)=\langle x,\nabla\phi\rangle-\phi(x)$; on the atom at zero the test equals $-m_\phi$. Because the scalar-product weight depends explicitly on $x$ rather than only on $\nabla\phi$, we apply the coarea formula [1, (5.4)] directly to the nonnegative $x$-dependent weight $\mathbf 1_{B_\phi}(x)\,V_x\,\langle x,\nabla\phi(x)\rangle/|\nabla\phi(x)|$ (set to zero on the null set of non-differentiability or vanishing gradient, via monotone truncation on compact subsets of $\operatorname{int}D_\phi$). By [1, Claim 3.1] the outer unit normal is $\nabla\phi/|\nabla\phi|$ at differentiability points in $B_\phi\cap\operatorname{int}D_\phi$, and [1, Claim 5.2(1)] (together with [1, (5.4)]) ensures that non-differentiability points are $\mathcal H^{n-1}$-null on almost every level, yielding
$c\int_0^M\int_{\partial K_s\cap\operatorname{int}D_\phi}h_{K_s}(\nu)V(K_s,x)\,d\mathcal H^{n-1}\,ds$.
For the spherical term, for $\mathcal H^{n-1}$-almost every boundary point of $D_\phi$ and $0<s<f(x)$, the outer normal of $K_s$ there coincides with that of $D_\phi$ [1, Lemma 6.9]; the common support value is $\langle x,\nu\rangle$. The single value $s=f(x)$ contributes nothing by Tonelli on the locally finite boundary measure times $ds$. Formula (5.7) of [1] therefore supplies exactly the complementary boundary part, including vertical cliffs. The sum of these nonnegative terms is
$$
 c\int_0^M\int_{\partial K_s}h_{K_s}(\nu)V(K_s,x)\,d\mathcal H^{n-1}\,ds=dJ(\phi)
$$
by [1, (4.8)]. No division by $d$ belongs in the functional layer integral.

We compute the other component without differentiating a possibly singular layer-volume function. For every $a>0$ apply the Euclidean mass identity [1, Theorem 5.6] to $f^a$. The levels indexed by the potential are unchanged after reparametrizing, and the body $\{f^a\ge f(x)^a\}$ is exactly $\{f\ge f(x)\}$, so the weight $V_x$ is unchanged. The identity reads
$$
 a\int e^{-au} A_\phi(u)\,du
   = e^{-am_\phi}A_\phi(m_\phi)+c\int_{B_\phi}e^{-a\phi(x)}V_x\,dx.
 \tag{8}
$$
Differentiate at $a=1$. On the left use polynomial growth. On the right $\phi\ge m_\phi$ and $|\phi|e^{-a\phi}\le C e^{-\phi/2}$ for $3/4\le a\le5/4$. Formula (8) at $1/2$ makes this integrable against $V_xdx$, including for $q<1$. The derivative on the right is exactly the remaining Euclidean contribution, including $-m_\phi M A_\phi(m_\phi)$; on the left it is $J-\int u e^{-u}A_\phi(u)\,du$. Adding $dJ$ proves (7) and all required signed integrability. Translation back is legitimate by joint centering.

## 4. A supporting inequality without a compactness assumption

In the geometric range, for every other admissible $\psi$ we shall prove
$$
 G_\phi(\psi)-G_\phi(\phi)\ \ge\ J(\phi)\log\frac{J(\psi)}{J(\phi)} .
 \tag{9}
$$
First suppose $e^{-\psi}$ has compact support in $RB^n$. Write $P_s=(\phi^*+s\psi^*)^*$ for $s>0$, $t=s/(1+s)$, $a=1-t=(1+s)^{-1}$. If $\eta_t=(a\phi^*+t\psi^*)^*$, the conjugation rule gives $\eta_t(x)=aP_s(x/a)$. Thus $C_{\eta_t}(v)=a C_{P_s}(v/a)$. Writing $A_s=A_{P_s}$, changing $v=au$, and then subtracting the unweighted expression gives
$$
 J(\eta_t)=a^{d+1}\int e^{-au}A_s(u)\,du,\qquad
 J(\eta_t)-J(P_s)=(a^{d+1}-1)J(P_s)+a^{d+1}\int(e^{-au}-e^{-u})A_s(u)\,du .
 \tag{10}
$$
The exponential is $e^{-au}$, not $e^{-u/a}$.

Here are the bounds needed to divide by $s$. Formula (2) in its unnormalized form minimizes $\phi(x-sz)+s\psi(z)$ over $z$, so for any fixed $z_*\in\operatorname{dom}\psi$,
$$
 C_\phi(u-s\psi(z_*))+sz_*\ \subset C_{P_s}(u)
 \subset C_\phi(u-s\min\psi)+sRB^n .
$$
These inclusions and Hausdorff continuity show $A_s(u)\to A_\phi(u)$ for $u>m_\phi$; for $u<m_\phi$ eventually both vanish. For $0<s\le1$ there is a common finite lower cutoff and a uniform bound $C(1+|u|)^d$ above it, by primal coercivity. The exponential difference quotient in (10) is bounded above in absolute value by $C |u|e^{-u/2}$ on this half-line, since $|a-1|/s\le1$ and $a\ge1/2$; it tends to $u e^{-u}$. Hence by dominated convergence and (1), using $t/s\to1$,
$$
 \left.\partial_{t+}J(\eta_t)\right|_0
  =G_\phi(\psi)-(d+1)J(\phi)+\int u e^{-u}A_\phi(u)\,du
  =G_\phi(\psi)-G_\phi(\phi).
$$
Applying (5) on the segment and taking the right derivative of the logarithm proves (9) for compact perturbations.

For arbitrary $\psi$, set $\psi_R=\psi+\iota_{RB^n}$, where the indicator is zero inside the closed ball and infinite outside. For all sufficiently large $R$, its domain has interior, it is closed and coercive, and $e^{-\psi_R}$ is a nontrivial compactly supported upper semicontinuous log-concave function. No boundary smoothing is needed. The increasing union of $\operatorname{dom}\psi\cap RB^n$ is $\operatorname{dom}\psi$, so taking suprema gives $\psi_R^*\uparrow\psi^*$ and $h_{D_{\psi_R}}\uparrow h_{D_\psi}$ pointwise, allowing infinite limits. This does not assume a formula for intersecting a closure with a ball. Fix $z_*$ in the domain and retain only radii $R>|z_*|$; the two integrable lower bounds in Section 1 then apply to every truncation. The monotone convergence theorem after their subtraction gives $G_\phi(\psi_R)\uparrow G_\phi(\psi)$. For each height the original compact level lies in the truncating ball eventually. Monotone convergence again yields $J(\psi_R)\uparrow J(\psi)>0$, proving (9).

For completeness, the one-dimensional inputs and the compact **right** variation (1) admit a direct self-contained proof for every $q>0$ without appealing to higher-dimensional boundary estimates. Write $H_v(u)=h_{C_\phi(u)}(v)$ for $v=\pm1$, $L(u)=H_+(u)+H_-(u)>0$, and $k_q(u)=q e^{-u}L(u)^{q-1}$ on $u>m_\phi$. Because each $H_v$ is finite, nondecreasing, and concave on $(m_\phi,\infty)$, it is locally Lipschitz and differentiable off a countable set, and once $H_v'(u)=0$ at a differentiability point it remains constant thereafter (a vertical cliff, with at most one transition height per side). On each moving branch $H_v'>0$, the endpoint is $x=v H_v(u)$ with one-dimensional gradient $\phi'(x)=v/H_v'(u)$ by the inverse derivative rule. Since $\omega_1=2$ and only the inward ray has nonzero length $L$, the slope density is $q L^{q-1}$ and the two measures take the explicit layer form
$$
 \mu_\phi[\xi]=e^{-m_\phi}L(m_\phi)^q\xi(0)
  +\sum_{v=\pm1}\int_{\{u>m_\phi:\,H_v'(u)>0\}}k_q(u)H_v'(u)\xi(v/H_v'(u))\,du,
$$
$$
 \nu_\phi[\zeta]=\sum_{v=\pm1}\int_{\{u>m_\phi:\,H_v'(u)=0\}}k_q(u)\zeta(v)\,du.
$$
From these explicit expressions we read off all structural properties before normalizing $\psi$:
- *Total mass and (8)*: integrating $d(L^q)=qL^{q-1}L'\,du$ against $e^{-au}$ by parts on $[m_\phi+\epsilon,N]$ gives $a\int e^{-au}L(u)^q\,du=e^{-am_\phi}L(m_\phi)^q+\int_{m_\phi}^\infty q e^{-au}L(u)^{q-1}L'(u)\,du$ as $\epsilon\downarrow0,N\to\infty$ (using right-continuity $L(m_\phi+\epsilon)\to L(m_\phi)$ by nested compactness and exponential tail decay);
- *Finiteness and joint centering*: concavity on $[m_\phi,m_\phi+1]$ and monotonicity give $L(u)\ge L(m_\phi+1)\min(1,u-m_\phi)>0$, so $k_q$ is integrable near $m_\phi$ even for $0<q<1$ (and for $q\ge1$ by linear growth of $L$). Thus $\int|y|\,d\mu_\phi+\nu_\phi(\{\pm1\})=2\int_{m_\phi}^\infty k_q(u)\,du<\infty$, while for the linear test $\xi(y)=y,\zeta(v)=v$ each side $v=\pm1$ contributes $v k_q(u)$ on both moving and fixed branches, canceling identically at every regular height.

Now let $e^{-\psi}$ be compactly supported in $[-R,R]$. Using the centering and mass identities just established, translate a minimizer of $\psi$ to zero and subtract $m_\psi$: the affine perturbation translates $P_s$ (which leaves $J$ invariant and cancels in $G_\phi$ by joint centering) and adds $s m_\psi$ to the potential (contributing $-m_\psi J(\phi)$ to both sides). For normalized $\psi\ge0$ with $\psi(0)=0$, at any $u>m_\phi$ where both $H_v$ are differentiable, the endpoint support of $C_{P_s}(u)$ is $\sup_{z\in\operatorname{dom}\psi}\{H_v(u-s\psi(z))+svz\}$. The concave tangent gives the upper bound (even at the minimum level by right continuity), while fixing any feasible $z$ before taking $\liminf$ gives the reverse, yielding the right velocity
$$
 B_v(u)=\sup_{z\in\operatorname{dom}\psi}\{vz-H'_v(u)\psi(z)\}
 =\begin{cases}H'_v(u)\psi^*(v/H'_v(u)),&H'_v(u)>0,\\ h_{D_\psi}(v),&H'_v(u)=0.\end{cases}
$$
Both endpoint increments lie in $[0,sR]$ (comparing with $z=0$ and $|z|\le R$). Therefore the pointwise right derivative of $L_s^q$ at $s=0$ is $qL^{q-1}\sum_{v=\pm1}B_v$, which matches the sum of the explicit moving and fixed branch integrals above (and the atom contributes $0$ since $\psi^*(0)=0$). For dominated convergence over $u>m_\phi$, the difference quotient of $L_s^q$ is bounded by $2Rq(L+2R)^{q-1}$ when $q\ge1$ (for $s\le1$) and by $2RqL^{q-1}$ when $0<q<1$ (by concavity of $t\mapsto t^q$), both integrable against $e^{-u}du$. The minimum level height $m_\phi$ is unchanged. This completes the self-contained one-dimensional proof of (1) for all $q>0$.

## 5. Identification and a limit of the method

Suppose the measures agree; write $G$ for their common functional. Their Euclidean mass gives $J_0=J_1=J>0$. Applying (9) in both directions gives $G(\phi_0)=G(\phi_1)$, finite by (7). For their dual midpoint $\chi$, the conjugate is the arithmetic midpoint, and its horizon is the arithmetic midpoint of the two horizons: compute the radial slopes based at the common point zero of the conjugate domains and pass to the limit; the slopes are bounded below by finite numbers along each fixed ray or become $+\infty$. Thus $G(\chi)=G(\phi_0)$. Applying (9) to the competitor $\chi$ yields $J(\chi)\le J$; (5) gives $J(\chi)\ge J$. Section 2 now proves that the original functions are translates. No assertion that two equal critical values alone give a global minimum is used.

To illustrate the barrier to extending this log-concavity method beyond the geometric range, specialize the planar rotating-rectangle family $R_t=[-(1+t),1+t]\times[-(1-t),1-t]$, $|t|<1$, introduced by Li, Wan and Zhang [7, Theorem 1.6 and Section 5.2], to odd integer orders $q=3+2k$ ($k\in\mathbb Z_{\ge0}$). Opposite parameters differ by a quarter turn, and their Minkowski midpoint is the square $R_0$. Write $y-x=\rho\theta$ with $\rho>0$ and oriented direction $\theta\in S^1$; integrating over ordered pairs $r<s$ along parallel lines introduces $(s-r)^{2k+1}$, whose integral on a chord of length $L$ is $L^{2k+3}/((2k+2)(2k+3))$. Pairing oriented directions $d\theta/(2\pi)$ with ordered pairs $r<s$ matches the unoriented line measure $d\theta/\pi$ paired with unordered chords (with no extra factor of $2$), yielding the Crofton conversion $I_q(R_t)=q(q-1)E_{2k}(t)/(2\pi)$ (which reproduces $I_3(R_t)=3|R_t|^2/\pi$ in agreement with [1, (1.1)/(1.4)]), where $E_{2k}(t)=\iint_{R_t^2}|x-y|^{2k}\,dx\,dy$. Put $M_j=2^{2j+3}/((2j+1)(2j+2))$, the $2j$-th difference moment on $[-1,1]^2$. Expanding the energy gives
$$
 E_{2k}(t)=\sum_{j=0}^k {k\choose j}M_jM_{k-j}(1+t)^{2j+2}(1-t)^{2k-2j+2}.
$$
A summand with exponents $(a,b)$ contributes the multiplier $(a-b)^2-a-b$ to the second derivative at $t=0$. For $k=0,1,2,3,4$ ($q=3,5,7,9,11$), the normalized second derivatives $E_{2k}''(0)/E_{2k}(0)$ are respectively $-4$, $-2$, $56/17$, $306/29$, and $3436/187$. In particular, at $k=2$ ($q=7$), the unnormalized energies are $E_4(0)=2176/45$, $E_4''(0)=7168/45$, and $E_4(1/2)=537/10$, giving the exact rational witness
$$
 \frac{I_7(R_{1/2})}{I_7(R_0)}=\frac{E_4(1/2)}{E_4(0)}=\frac{4833}{4352}>1 .
$$
The indicator functions of $R_{\pm1/2}$ therefore violate midpoint log-concavity at $q=7$. (As shown in [7, Theorem 1.6], geometric failure occurs even earlier, already at $q=6$ in the plane.) This neither locates the exact optimal threshold nor constructs distinct functions with equal chord-measure pairs, and does not disprove uniqueness above the established range.

## References

1. K. J. Böröczky and X. Cai, *Functional Chord Measures and Their Minkowski Problems*, [arXiv:2612.40911v1](https://arxiv.org/abs/2612.40911v1).
2. Y. Liu, X. Lu and Q. Sun, *Brunn--Minkowski inequalities for chord integrals and fractional perimeters*, [arXiv:2611.36482v1](https://arxiv.org/abs/2611.36482v1).
3. L. Rotem, *Surface area measures of log-concave functions*, J. Anal. Math. **147** (2022), 373--400, Corollary 3.3. [arXiv:2206.13146](https://arxiv.org/abs/2206.13146).
4. T. Falah and L. Rotem, *On the functional Minkowski problem*, Calc. Var. Partial Differential Equations (2026), DOI [10.1007/s00526-026-03253-0](https://doi.org/10.1007/s00526-026-03253-0), Theorem 1.5. [arXiv:2502.16929](https://arxiv.org/abs/2502.16929).
5. S. G. Bobkov, A. Colesanti and I. Fragalà, *Quermassintegrals of quasi-concave functions and generalized Prékopa--Leindler inequalities*, Manuscripta Math. **143** (2014), 131--169, Theorem 4.2 and Remark 4.3. [arXiv:1210.6364](https://arxiv.org/abs/1210.6364).
6. N. Fang, D. Ye and Z. Zhang, *Nonlocal energies of log-concave functions and their Minkowski problems*, Proposition 5.3, Corollary 5.4 (5.5), and Theorem 1.2. [arXiv:2612.30776v1](https://arxiv.org/abs/2612.30776v1).
7. Y. Li, Y. Wan and G. Zhang, *Brunn--Minkowski inequality for chord integrals*, Theorem 1.6 and Section 5.2. [arXiv:2611.34385v2](https://arxiv.org/abs/2611.34385v2).

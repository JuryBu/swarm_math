# Translation rigidity and sharp first-moment stability for the functional chord Minkowski problem

## Abstract

The Euclidean and spherical chord measures determine a positive-integral log-concave density up to translation throughout the range of the geometric chord Brunn--Minkowski inequality with homothety rigidity. We prove an unrestricted diagonal entropy identity, a one-sided compact truncation bound and a rigidity lemma synchronizing translations of all open sublevels. We prove that the inverse map, normalized by its ordinary barycenter, is continuous from weak convergence on the compactified data hemisphere to convergence in density in the $L^1$ norm. Under separate narrow convergence of the two measures, uniform integrability of the Euclidean first moments is both sufficient and necessary. Uniform boundedness of these moments is insufficient, already for explicit one-dimensional data at order one. The conclusions require neither symmetry nor boundary regularity, bounded support, or strict log-concavity.

## 1. Statement, prior context, and inputs

Let $f=e^{-\phi}$, where $\phi:\mathbb R^n\to(-\infty,\infty]$ is proper, lower semicontinuous, convex, coercive, and has full-dimensional domain. Equivalently $f$ is upper semicontinuous, log-concave and has finite positive integral. Its support is $D_\phi=\overline{\operatorname{dom}\phi}$. Write $C_\phi(u)=\{\phi\le u\}$, $m_\phi=\min\phi$, $M_\phi=e^{-m_\phi}$. The conjugate is $\phi^*(y)=\sup_x(\langle x,y\rangle-\phi(x))$, and $h_D(v)=\sup_{x\in D}\langle x,v\rangle$. All equality statements concern the upper semicontinuous representatives, not just almost-everywhere classes.

For $q>0$, write $d=n+q-1$, and let $A(K)$ be the invariant line integral of $|K\cap\ell|^q$, normalized by Crofton's identity at order one. Thus $A(\lambda K)=\lambda^d A(K)$; $A$ vanishes on the empty set and lower-dimensional compact convex sets. Set
$$
 A_\phi(u)=A(C_\phi(u)),\qquad J(\phi)=\int_{\mathbb R} e^{-u}A_\phi(u)\,du .
$$
The change $s=e^{-u}$ gives precisely the functional chord integral $I_q(f)$ of [1], with no degree factor. Here $\mathrm{LC}$ is restricted to $0<\int f<\infty$; pointwise nonzero indicators of lower-dimensional sets have zero integral and are not admissible.

**Theorem 1 (identification).** Suppose either $n=1,\ q>0$, or $n\ge2,\ 0<q\le n+3+\eta_n$, with the constant in Theorem 1.1 of Liu, Lu and Sun [2]. Two functions as above have the same pair of functional chord measures of order $q$ if and only if $f_1(x)=f_0(x-x_0)$ for all $x$ for a unique $x_0\in\mathbb R^n$.

**Theorem 2 (diagonal variation).** In every dimension and for every $q>0$ the first moment of the Euclidean measure and the mass of the spherical measure are finite. The self-test is finite and equals the entropy expression (7). For all sufficiently large radii $R$ (specifically, whenever the open ball $RB^n$ meets the interior of $\operatorname{dom}\phi$), the tests of the closed-ball cutoffs $\phi_R = \phi + \iota_{RB^n}$ against the original pair are bounded above by this expression and increase to it as $R\to\infty$. A strict inequality at every finite radius would be false even for indicators of balls.

**Theorem 3 (inverse continuity).** Data consist of finite positive Borel measures $(\mu,\nu)$ on $\mathbb R^n$ and $S^{n-1}$ (positive here includes zero). The admissibility conditions are: (i) $\mu\ne0$; (ii) $\mu[|y|]<\infty$ and $\int y\,d\mu+\int v\,d\nu=0$; (iii) the two supports do not lie in one linear hyperplane. Existence is Theorem 2 of Károly J. Böröczky and Xiaxing Cai [1]. In the range of Theorem 1 the solution with ordinary spatial barycenter zero is unique. For admissible data, including an admissible limit, its inverse is continuous into $L^1$ for the compactified weak topology of Section 6. In particular suppose $\mu_j\Rightarrow\mu$ and $\nu_j\Rightarrow\nu$ separately (against all bounded continuous tests). Then the centered solutions converge to the centered solution of the limit **if and only if**
$$
\lim_{R\to\infty}\sup_j\int_{|y|>R}|y|\,d\mu_j(y)=0.
$$
There is no extra moment assumption on the compact sphere. No normalization by an arbitrarily selected point of a non-singleton maximum plateau is intended.

**Dependence on the order.** The geometric input is a theorem for arbitrary, not just centrally symmetric, convex bodies. The word “range” refers to a sufficient range, not an optimal endpoint. For $n\ge2$:
* $0<q<1$: the sharp, constant-one body inequality **and its equality case** are from Liu--Lu--Sun [2, Theorem 1.1, Sections 3 and 5]. A factor inequality or a simplex-only theorem does not suffice. The diagonal identity does not use this input.
* $q=1$: $A$ is volume. Classical Brunn--Minkowski and its homothety equality case suffice. Existence, uniqueness and cosmic continuity are also independently available in Falah--Rotem [4, Theorems 1.5, 1.9, 1.10]; this case requires neither of the recent geometric preprints.
* $1<q\le n+1$: use Li--Wan--Zhang [7, Theorem 1.1] or the independent energy argument of [2, Section 6, Theorem 6.1]. At $q=n+1$, $A$ is a positive constant times squared volume, so classical Brunn--Minkowski suffices for the body step.
* $n+1<q\le n+3+\eta_n$: [2, Theorem 1.1, Section 7] supplies the whole range for some $\eta_n>0$ depending only on dimension. [7, Theorem 1.1] separately supplies $(n+1,n+2]$ and $q=n+3$ in every dimension, and all $[1,5]$ in the plane. It does not by itself supply the extension past $n+3$.
* For $n=1$, interval length to the $q$th power supplies the body statement for **all** $q>0$, without $\eta_n$ or a higher-dimensional chord inequality. The interval variations used below are justified directly.

The higher-dimensional compact first variation and the existence theorem used here are stated in [1] for all positive orders. Thus the diagonal calculation and the compact-truncation upper bound are unconditional with respect to the body inequality; uniqueness and the inverse theorem use the cited proved body results, not an assumed functional inequality. References to preprints specify their versions and do not assert journal certification.

**Relation to prior work.** For $q=1$, the joint chord measure pair coincides with the surface-area measure pair [1, Lemma 5.8], for which up-to-translation uniqueness without regularity assumptions is already proved by Rotem [3, Corollary 3.3] (see also Falah and Rotem [4, Theorem 1.5]). At order $q=1$, the diagonal entropy identity (7) reduces via Fubini's theorem to $n\int f + \int f\log f$, recorded for all positive-integral log-concave densities in Falah and Rotem [4, Proposition 6.1] (crediting Colesanti and Fragalà, *Adv. Math.* 244 (2013), Proposition 3.11); likewise, Rotem [3, Theorem 1.5 and proof, pp. 9–10] identifies the two-measure test without compact support and uses restrictions to closed balls. Our Theorem 2 extends this diagonal identity and one-sided closed-ball cutoff monotonicity uniformly to all orders $q>0$. For convex bodies, geometric chord uniqueness in the range $0<q\le n+3+\eta_n$ is proved in [2, Theorem 8.1]. For general monotone $\gamma$-concave set functionals, the non-strict level-integral inequality (5) below follows from Bobkov, Colesanti and Fragalà [5, Theorem 4.2 and Remark 4.3] (taking $\alpha=0$ and $0<\gamma\le\min(1,1/d)$); we include the short one-dimensional transport derivation to track exact equality across all open heights and eliminate height-dependent translation drift. In the fractional subrange $0<q<1$ ($q=1-s$), the diagonal entropy formula (7) coincides up to the conversion $J=\frac{q(1-q)}{2n\omega_n}\mathcal I_s$ with the nonlocal energy variation of Fang, Ye and Zhang [6, Proposition 5.3 and Corollary 5.4 (5.5)] (whose Theorem 1.2 addresses existence and total mass rather than joint uniqueness); our $f^a$-mass derivation unifies all $q>0$ including plateaus and cliffs. Finally, the rotating-rectangle family $R_t$ used in Section 7 was introduced for geometric chord non-concavity by Li, Wan and Zhang [7, Theorem 1.6 and Section 5.2], who showed failure already for $q>n+1+\beta_*$ ($\beta_*\in(2,3)$, hence $q=6$ in the plane); our computation at $q=7$ provides an elementary exact rational witness of midpoint log-concavity failure for indicators.

Here is the normalization of the pair and the variational inputs we use. Put $K_s=C_\phi(-\log s)$, $M=M_\phi$, $c=2q/\omega_n$ where $\omega_n$ is the unit ball volume. For $x\in\partial K$, put $V(K,x)=n^{-1}\int_{\rho>0}\rho(u)^{q-1}\,du$, where $\rho(u)=\sup\{r\ge0:x+ru\in K\}$ and $du$ is sphere area. Define $B_\phi=\{0<f<M\}$, $V_x=V(K_{f(x)},x)$ on its full-volume differentiability set. In the notation of [1], $(\mu_\phi,\nu_\phi)=(\mathcal F_q^e(f),\mathcal F_q^s(f))$. For nonnegative Borel tests their defining action is
$$
 \mu_\phi[\xi]=M A(K_M)\xi(0)+c\int_{B_\phi}f V_x\,\xi(\nabla\phi)\,dx,\quad
 \nu_\phi[\zeta]=c\int_{\partial D_\phi}\int_0^{f(x)}
 V(K_s,x)\zeta(\nu_{D_\phi}(x))\,ds\,d\mathcal H^{n-1}(x).
$$
Undefined normals on null sets do not affect these integrals. Both measures are translation invariant in the primal variable. Theorem 5.6 and Proposition 5.7 of [1] give $\mu_\phi[1]=J(\phi)>0$, finite first moment of $\mu_\phi$, and finite mass of $\nu_\phi$. The pair is jointly centered, i.e. $\int y\,d\mu_\phi+\int v\,d\nu_\phi=0$ [1, Theorem 5.9]. For such a pair abbreviate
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

**Lemma (no sliding of translated levels).** The translations in (6) are independent of height. Indeed, For a basis vector $e_j$,
$w_j(u)=h_{C_{\phi_1}(u)}(e_j)-h_{C_{\phi_0}(u)}(e_j)$.
Each summand is locally Lipschitz: on a compact subinterval $[a,b]\subset(m,\infty)$, enlarge it to $[a',b']$ in the same open interval; by monotonicity and concavity every interior secant slope is between zero and $(h(b')-h(a'))/(a-a')$. Hence every coordinate is locally absolutely continuous. For $h(u)=h_{C_{\phi_0}(u)}(e_j)$, (3) with the two orders of $u-\epsilon,u+\epsilon$, followed by (6), yields
$$
 w_j(u\pm\epsilon)-w_j(u)\le 2h(u)-h(u-\epsilon)-h(u+\epsilon).
$$
At every joint differentiability point the right side is $o(\epsilon)$. Dividing by positive $\epsilon$ gives both $w_j'(u)\le0$ and $-w_j'(u)\le0$. This uses only first differentiability and finitely many directions. Absolute continuity on compact intervals makes $w$ constant; an almost-everywhere derivative alone would not suffice. Descending intersection recovers the minimum levels, and the entire sublevel families determine the potentials pointwise. Thus equality at the midpoint with equal masses is equivalent to translation.

Two interval examples illustrate why testing unequal heights matters. Write $C_0(u)=[-H(u),H(u)]$, $C_1(u)=C_0(u)+w(u)$ for $u\ge0$. If $H(u)=u$ and $w(u)=u/2$, the right support of the equal-height average at $u=1$ is $5/4$; heights $0,2$ already give $3/2$. For a locally smooth example take $H(u)=2u-u^2/4$ for $0\le u\le2$ and continue by its tangent thereafter. Put $w(u)=69u/200$. Both $H\pm w$ are nondecreasing concave and vanish at zero, giving nested convex epigraphs and coercive potentials. The right support at heights $1-\epsilon,1+\epsilon$ exceeds the equal-height value by $69\epsilon/400-\epsilon^2/4=59/4000$ at $\epsilon=1/10$. Congruent levels alone are therefore insufficient, even when their local motions are smooth.

## 3. The diagonal term

For clarity we supply the endpoint estimate behind first-moment finiteness. Put $q'=\min(1,q)$ and let $r(K)$ and $D(K)$ denote inradius and diameter. By the two coarea pieces in [1, (5.6)--(5.7)], the sum $\mu_\phi[|y|]+\nu_\phi[1]$ equals $c\int_0^M\int_{\partial K_s}V(K_s,x)\,d\mathcal H^{n-1}(x)\,ds$; the plateau atom has zero weight. Recenter each full-dimensional $K_s$ at an inball center **in the geometric identity only**. Its support is then at least $r(K_s)$, so [1, (4.8)] bounds the inner integral times $c$ by $d A(K_s)/r(K_s)$. The thin-body bound [1, Theorem 4.4] is $A(K)\le C D(K)^{d-q'}r(K)^{q'}$. Indeed an enclosing slab has width at most $2nr(K)$ by John's ellipsoid (use its shortest axis). For $q\ge1$ bound the chord power by $D^{q-1}$ times the chord length and bound volume by slab width times the maximal projected area. For $0<q<1$ in dimension at least two, in direction $v$ bound the length by the slab width divided by $|v\cdot e|$, $e$ its normal, and bound projection area by $C D^{n-1}$; $|v\cdot e|^{-q}$ is sphere-integrable. In dimension one use length $2r=D$. At height $m_\phi+t$, convex interpolation of a minimizer with an inball of $C_\phi(m_\phi+1)$ gives $r\ge c_1\min(t,1)$, while $D\le C_1(1+t)$. Since $d-q'\ge0$ and $q'-1\le0$, the result is dominated in the height integral by $C e^{-t}(1+t)^{d-q'}\min(t,1)^{q'-1}$, integrable at both ends for every $q>0$. This bound does not assume a nondegenerate peak.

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

In particular let $E_q(\phi)=\partial_s J(((1+s)\phi^*)^*)|_{s=0}$. The exact change of height gives $J(((1+s)\phi^*)^*)=(1+s)^{d+1}\int e^{-(1+s)u}A_\phi(u)\,du$. Differentiation under the integral reproduces (7). More directly, $\phi_R=\phi+\iota_{RB^n}\ge\phi$ gives $J((\phi^*+s\phi_R^*)^*)\le J(((1+s)\phi^*)^*)$ for $s>0$, with common value at zero. Taking only right derivatives gives $G_\phi(\phi_R)\le E_q(\phi)$ for every sufficiently large radius, for **every** $q>0$ (the derivation of this particular comparison does not use (5)). This is a genuine one-sided bound, not numerical strict inequality: equality is automatic when the ball contains the support. By the following monotone-limit argument and (7), the upper bound is attained in the limit.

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

Now let $e^{-\psi}$ be compactly supported in $[-R,R]$. Using the centering and mass identities just established, translate a minimizer of $\psi$ to zero and subtract $m_\psi$: the affine perturbation translates $P_s$ (which leaves $J$ invariant and cancels in $G_\phi$ by joint centering) and adds $s m_\psi$ to the potential (contributing $-m_\psi J(\phi)$ to both sides). For normalized $\psi\ge0$ with $\psi(0)=0$, at any $u>m_\phi$ where both $H_v$ are differentiable, the endpoint support of $C_{P_s}(u)$ is $\sup_{z\in\operatorname{dom}\psi,\ u-s\psi(z)\ge m_\phi}\{H_v(u-s\psi(z))+svz\}$. The concave tangent gives the upper bound (even at the minimum level by right continuity), while fixing any feasible $z$ before taking $\liminf$ gives the reverse, yielding the right velocity
$$
 B_v(u)=\sup_{z\in\operatorname{dom}\psi}\{vz-H'_v(u)\psi(z)\}
 =\begin{cases}H'_v(u)\psi^*(v/H'_v(u)),&H'_v(u)>0,\\ h_{D_\psi}(v),&H'_v(u)=0.\end{cases}
$$
Both endpoint increments lie in $[0,sR]$ (comparing with $z=0$ and $|z|\le R$). Therefore the pointwise right derivative of $L_s^q$ at $s=0$ is $qL^{q-1}\sum_{v=\pm1}B_v$, which matches the sum of the explicit moving and fixed branch integrals above (and the atom contributes $0$ since $\psi^*(0)=0$). For dominated convergence over $u>m_\phi$, the difference quotient of $L_s^q$ is bounded by $2Rq(L+2R)^{q-1}$ when $q\ge1$ (for $s\le1$) and by $2RqL^{q-1}$ when $0<q<1$ (by concavity of $t\mapsto t^q$), both integrable against $e^{-u}du$. The minimum level height $m_\phi$ is unchanged. This completes the self-contained one-dimensional proof of (1) for all $q>0$.

Here are details concerning signed perturbations on the line, so that existence and the necessity of the moment condition need no higher-dimensional regularity theorem in that case. Keep the normalization $\psi\ge0=\psi(0)$. If $r>0$, then
$$
 (\phi^*-r\psi^*)^*(x)=\sup_{z\in\operatorname{dom}\psi}\{\phi(x+rz)-r\psi(z)\}.
$$
This is just interchanging two suprema. The sublevel is the intersection of the intervals $C_\phi(u+r\psi(z))-rz$. At each fixed $u>m_\phi$ these intervals have nonempty common interior for small $r$ since they contain the erosion of $C_\phi(u)$ by $rRB$. Their endpoint support in direction $v$ is the infimum of $H_v(u+r\psi(z))-rvz$. Its loss divided by $r$ tends to the same $B_v(u)$ as above. For the lower bound fix $z$ and take the derivative. For the upper bound choose approximate maximizers for the loss quotient (error $o(1)$). If $H_v'(u)=0$ the support is constant on $[u,\infty)$ and the assertion is immediate. If $H_v'(u)>0$, unbounded costs $\psi(z_r)$ on a subsequence are impossible: for any fixed $C>0$ with $\psi(z_r)\ge C$ the height-increment quotient is at least $(H_v(u+r C)-H_v(u))/r\to C H_v'(u)$, while $|z_r|\le R$ and the choice $z=0$ gives zero loss. For bounded costs pass to a converging subsequence of the $z_r$ and of their costs; lower semicontinuity of $\psi$ gives the required upper bound by $B_v$. For all $r$ the level width is between $(L-2rR)_+$ and $L$ (zero for an empty intersection). If $0<q<1$ its power loss divided by $r$ is at most $2R L^{q-1}$, by $(1-a)^q\ge1-a$ on $[0,1]$; if $q\ge1$ use $2Rq L^{q-1}$. Both bounds are integrable as above, and levels below $m_\phi$ stay empty since $z=0$ is a constraint. This proves the two-sided formula on the line, including when the peak of an erosion moves down.


## 5. Identification

Suppose the measures agree; write $G$ for their common functional. Their Euclidean mass gives $J_0=J_1=J>0$. Applying (9) in both directions gives $G(\phi_0)=G(\phi_1)$, finite by (7). For their dual midpoint $\chi$, the conjugate is the arithmetic midpoint, and its horizon is the arithmetic midpoint of the two horizons: compute the radial slopes based at the common point zero of the conjugate domains and pass to the limit; the slopes are bounded below by finite numbers along each fixed ray or become $+\infty$. Thus $G(\chi)=G(\phi_0)$. Applying (9) to the competitor $\chi$ yields $J(\chi)\le J$; (5) gives $J(\chi)\ge J$. Section 2 now proves that the original functions are translates. No assertion that two equal critical values alone give a global minimum is used.

## 6. Stability with varying data

**Compactifying the data.** Put $H=\{(z,s):|z|^2+s^2=1,\ s\ge0\}$. On $H$ form the finite measure $\lambda$ by pushing $\sqrt{1+|y|^2}\,d\mu(y)$ through $y\mapsto(y,1)/\sqrt{1+|y|^2}$ and adding $\nu$ on the equator. We use the word *cosmic* for ordinary weak convergence of these lifted measures, as in Falah--Rotem [4, Definitions 1.7--1.8 and Proposition 4.3], with the sign of the last coordinate reversed. Define
$$
 S_\psi(z,s)=\sup_{x\in\operatorname{dom}\psi}\{z\cdot x-s\psi(x)\},\quad
 b=\int s\,d\lambda=\mu[1],\quad G_\lambda(\psi)=\int S_\psi\,d\lambda .
$$
At $s=0$ this uses only the domain, never the expression $0\cdot\infty$. For $s>0$, $S_\psi=s\psi^*(z/s)$. Thus $G_\lambda$ is precisely the joint test used above. Centering says $\int z\,d\lambda=0$. If $\psi$ has bounded domain, $S_\psi$ is continuous on $H$: away from the equator use the finite Lipschitz conjugate; approaching the equator the upper bound $h_{D_\psi}(z)-s\min\psi$ is continuous, while evaluation at each fixed $x$ gives the matching lower bound. For arbitrary domains the displayed supremum still gives lower semicontinuity.

**Variational characterization.** For $b>0$ set
$$
 \mathcal L_\lambda(\psi)=G_\lambda(\psi)-b\log J(\psi).
 \tag{11}
$$
A spatial translation, or adding a constant to the potential, leaves (11) unchanged: the latter adds $-b$ times that constant to both $G$ and $b\log J$. By (9) every solution minimizes (11). Conversely, for admissible data take an existing solution $\phi$ by [1, Theorem 2]. If $p$ is any minimizer, add a constant so that $J(p)=J(\phi)=b$. Their finite values of $G$ agree. The dual midpoint has the arithmetic mean of those $G$ values (Section 5); minimality in (11) bounds its $J$ above by $b$. By (5) the bound is attained; (6) and no sliding identify $p$ with $\phi$ up to translation. Restoring the additive constant is necessary: (11) alone does not fix the density amplitude.

**Uniform estimates.** Assume now $\lambda_j\Rightarrow\lambda$ on $H$ with all data admissible. The masses $b_j=\int s\,d\lambda_j$ converge to $b>0$. Put
$$
 c_j=\min_{|e|=1}\int(e\cdot z)_+\,d\lambda_j.
$$
The integrals converge uniformly in $e$ by bounded total masses, the common Lipschitz estimate and finite nets of the sphere. Their limiting minimum is positive: a zero would force $e\cdot z\le0$ almost everywhere, hence $e\cdot z=0$ by centering, contradicting (iii). Thus $c_j\ge c>0$ for all sufficiently large $j$ (at order $q=1$, the analogous uniform directional bound for cosmic data is established in Falah and Rotem [4, Lemma 6.3], noting that by joint centering twice the positive-part directional integral equals the absolute directional integral).

Translate a minimizer of each solution potential to zero and subtract its minimum to obtain $p_j(0)=\min p_j=0$. Let $R_j=\max\{|x|:p_j(x)\le1\}>0$. For a point $x=R_j e$ attaining it, evaluation at both $x$ and zero gives $S_{p_j}\ge (R_j e\cdot z-s)_+\ge R_j(e\cdot z)_+-s$. In particular $G_j(p_j)\ge c R_j-b_j$ and $G_j(p_j)\ge0$. By convexity $C_{p_j}(u)\subset \max(1,u)R_j B$ for $u\ge0$. Therefore
$$
 J(p_j)\le C_{n,q} R_j^d,\qquad
 cR_j-b_j-b_j\log(C_{n,q}R_j^d)\le\mathcal L_j(p_j)
 \le\mathcal L_j(\iota_B).
$$
The rightmost values converge, by continuity of $S_{\iota_B}$. Since $b_j$ are bounded above and bounded away from zero, $R_j$ are uniformly bounded above, say by $R$. Moreover $-b_j\log J(p_j)\le\mathcal L_j(p_j)$ implies $J(p_j)$ is bounded away from zero. Together these bounds give both a uniform upper bound for $J(p_j)$ and $p_j(x)\ge |x|/R-1$. Constants in a fixed-data existence proof alone would not establish this estimate for changing data.

**Compactness and the limit inequality.** From any subsequence extract an epi-convergent further subsequence $p_j\to p$. For detail, distance functions to the epigraphs are equi-Lipschitz and bounded on compact sets since $(0,0)$ belongs to every epigraph. A locally uniform subsequential limit is the distance to a nonempty closed set: nearest points for a fixed argument stay in a bounded ball, so both the outer limit and recovery properties follow. That set is convex, stable under addition of $(0,t)$ for $t\ge0$, contains $(0,0)$, and inherits both lower bounds $0$ and $|x|/R-1$. Thus it is the epigraph of a proper closed coercive $p$, with minimum zero. At each $u>0$ outer limits of $C_{p_j}(u)$ belong to $C_p(u)$. Every strict sublevel point can be recovered within that level, and any point of $C_p(u)$ is approached by strict sublevel points by interpolation with the origin. Uniform boundedness then gives Hausdorff convergence at each such $u$, even if the limiting sublevel is thin. Continuity of $A$ on compact convex sets and domination by $C e^{-u}\max(1,u)^d$ give $J(p_j)\to J(p)>0$. Some open level of $p$ therefore has positive chord integral, hence interior; $p$ really has full-dimensional domain.

For the varying integrals, $S_{p_j}\ge0$. For $(z_j,s_j)\to(z,s)$, take a recovery sequence $x_j\to x$, $p_j(x_j)\to p(x)$ at each finite point of $p$. Testing this sequence in the supremum gives $\liminf_j S_{p_j}(z_j,s_j)\ge S_p(z,s)$, including on the equator. Consequently $G_\lambda(p)\le\liminf_j G_{\lambda_j}(p_j)$. Here is one justification of this moving-test form of Portmanteau: approximate the nonnegative lower semicontinuous $S_p$ from below by bounded continuous functions increasing to it (truncated infimal distance regularizations on compact $H$). For each such $h$ and each $\epsilon>0$, compactness and the sequential inequality force $S_{p_j}\ge h-\epsilon$ everywhere for all large $j$. Integrate, then let $\epsilon\downarrow0$ and take the supremum.

For each admissible competitor $v$ of bounded domain, continuity of $S_v$ gives $\mathcal L_{\lambda_j}(v)\to\mathcal L_\lambda(v)$. Therefore, by minimality of $p_j$ and the preceding liminf inequality,
$$
 \mathcal L_\lambda(p)\le\liminf_j\mathcal L_{\lambda_j}(p_j)
 \le\limsup_j\mathcal L_{\lambda_j}(p_j)\le\mathcal L_\lambda(v).
$$
The cutoffs $v_R$ of Section 4 furnish the inequality for every admissible $v$, including competitors with infinite test cost. Thus $p$ is a minimizer. A sequence of arbitrary changing-data critical points was not assumed a priori to have a solution as its limit.

**Return to ordinary densities.** In the coordinates with peak location zero, the true density is $g_j=b_j e^{-p_j}/J(p_j)$ since its chord mass is $b_j$; the corresponding limit is $g=b e^{-p}/J(p)$. The Hausdorff convergence of every positive-height sublevel gives convergence of their indicators off the boundaries of the limiting convex bodies, which have Lebesgue measure zero. For fixed $u>0$ these bodies have interior: interpolate any interior ball in a finite level toward zero. Integrating symmetric differences with weight $e^{-u}$ and using the common polynomial level bound gives $e^{-p_j}\to e^{-p}$ in $L^1$ by the layer-cake formula. The same argument works with weight $|x|$ since on the relevant sets $|x|\le R\max(1,u)$. Hence $g_j\to g$ in $L^1$, and the ordinary barycenters $a_j=\int x g_j/\int g_j$ tend to $a=\int x g/\int g$. Translation continuity in $L^1$ gives $g_j(\cdot+a_j)\to g(\cdot+a)$ in $L^1$. By the variational characterization the right side is the unique centered solution of the limiting data. Every subsequence has a further subsequence with that same limit, which proves convergence of the entire centered sequence.

For completeness on the line, existence also follows by minimizing (11) at fixed data. For any minimizing sequence normalize $p(0)=\min p=0$ and use the same coercivity estimate (with a fixed additive error in the comparator). The lower bound $cR-b-b\log(CR^q)$ is bounded below, so the infimum is finite. The just-proved compactness and lower semicontinuity produce a minimizer, which is scaled to $J=b$. To see it is a solution without first assuming existence, write $\theta_t=(p^*+t\psi^*)^*$ for a compact perturbation. For small signed $t$ these potentials are admissible (the interval comparison in Section 4 preserves some interval of positive length, and supplies a common coercive lower bound). Biconjugation gives $\theta_t^*\le p^*+t\psi^*$; dividing by ray length also gives the corresponding upper bound for the recession tests since $\psi^*$ is finite Lipschitz and has recession $h_{D_\psi}$. Hence
$$
 \mathcal L_\lambda(p)\le\mathcal L_\lambda(\theta_t)
 \le G_\lambda(p)+t G_\lambda(\psi)-b\log J(\theta_t).
$$
The differentiable majorant touches at $0$. The signed interval variation just proved gives $G_\lambda(\psi)=G_p(\psi)$ for every compact perturbation. Differences of their conjugates include every smooth compactly supported test $\eta$ with zero difference of recession functions: take $U=A\sqrt{1+y^2}$ and $U+\eta$, with $A$ large enough for both to be convex; both are Lipschitz, with conjugates of bounded domain containing an interval. Thus the Euclidean measures agree. Testing interval support functions (including intervals with endpoints $0,1$ or $-1,0$) gives equality at the two sphere atoms. This proves sufficiency on the line for all $q>0$. Necessity there follows also from the explicit measures: their combined absolute slope mass $2\int k_q>0$ excludes joint support at the origin.

**The sharp extra condition under separate weak limits.** Under separate narrow convergence, cosmic convergence is equivalent to convergence of the single number $\int |y|\,d\mu_j$ to $\int |y|\,d\mu$. In one direction test the continuous function $|z|$ on $H$ and subtract the converging spherical masses. In the other direction, truncate continuous tests of at most linear growth outside a ball, using uniform integrability of $|y|$. For finite measures with narrow convergence and finite first moments, moment convergence is equivalent to the stated tail condition: test $|y|\wedge R$ and use $|y|\mathbf1_{|y|>2R}\le2(|y|-R)_+$; finitely many initial indices have vanishing tails individually. This proves sufficiency. We next show necessity for convergence **of the solutions themselves**, not only for this particular proof technique.

We give the compactness detail needed in this direction. If positive-integral upper semicontinuous log-concave densities $g_j$ tend in $L^1$ to such a $g$, the associated potentials epi-converge and eventually satisfy a common positive-slope lower cone $a|x|-b_0$ (first established along a further almost-everywhere convergent subsequence, which already suffices by the subsequence criterion; moreover, the eventual whole-sequence cone follows immediately by contradiction, since otherwise indices $j_k \to \infty$ violating $|x|/k - k$ would admit no further subsequence with a common positive-slope lower cone). Explicitly, starting from an arbitrary subsequence, pass to almost-everywhere convergence. Choose $n+1$ affinely independent good points inside a ball where $g$ is bounded below, obtaining a fixed simplex containing a ball $D$ with $g_j\ge c_0>0$ throughout. The midpoints of $D$ with a maximizer give a set of fixed positive volume on which $g_j\ge(c_0\max g_j)^{1/2}$; the bounded integrals therefore bound the maxima. At height $c_0/2$, the convex hull of $D$ with any superlevel point has volume growing at least linearly with its distance from the center of $D$ (take as base a perpendicular central disk of $D$). The bounded integrals bound those distances. Along rays from the center of $D$, convexity of $-\log g_j$ beyond a radius enclosing this superlevel gives the lower cone, with slope at least $\log(2)$ divided by that radius. The distance-function compactness argument applies with a common epigraph point above $D$. The resulting epi-limit has interior and attains its finite minimum; at every height strictly above the minimum its sublevels converge in Hausdorff distance, by the outer bound, recovery and interpolation with a minimizer; below the minimum they are eventually empty by the cone bound. Layer-cake convergence therefore identifies the limit with $g$ almost everywhere. Two such closed full-dimensional potentials agreeing almost everywhere agree in the interiors and are the lower semicontinuous closures of their restrictions there (use segments to an interior point), so the representative is uniquely determined. These subsequential statements suffice below.

For the ball perturbation let $J_j(t)=J((\phi_j^*+t|\cdot|)^*)$, $\phi_j=-\log g_j$, and define $J(t)$ for $g$ likewise. For all sufficiently small $|t|$ the logarithms are finite: some common level contains a ball of radius larger than $|t|$. Their logarithms are concave in $t$ on that interval, **also for negative $t$**. Indeed the biconjugate at an endpoint is at most $\phi_j^*+t|\cdot|$; its convex combination with the corresponding other endpoint is at most the affine interpolation of these upper bounds. Conjugation reverses that order, and (5) gives the assertion. For fixed $t>0$ the sublevels are the outer parallels $K+tB$ of the original levels; for $t<0$ they are the erosions $K\ominus |t|B=\{x:x+|t|B\subset K\}$ by the supremum formula of Section 4 for the ball (valid in all dimensions). Empty sets remain empty. For every original height other than the limit minimum, the chord integrals of these perturbed levels converge. For outer parallels this follows by continuity. For erosions of convergent convex bodies, uniform convergence of supports gives the outer inclusion in the limit. If the limiting erosion has interior, any of its interior points satisfies all support constraints with uniform positive slack and hence eventually belongs to every eroded body. This yields Hausdorff convergence. If the limiting erosion is empty or thin, compactness and the outer inclusion show that any nonempty subsequential limit is thin, hence its chord integral is zero. The original lower cone plus a fixed-radius expansion gives an integrable polynomial-times-exponential level majorant. Thus $J_j(t)\to J(t)$, also at zero.

By [1, Theorem 1] (or the signed interval formula) the derivative of $\log J_j(t)$ at zero equals $(\mu_j[|y|]+\nu_j[1])/J_j(0)$, and analogously for $g$. Trap this derivative between the right and left secant slopes on $[-t,t]$, first pass $j\to\infty$ and then $t\downarrow0$. Differentiability of the limit at zero proves convergence of the combined absolute first moment and spherical mass. Applied to convergence to the solution of the prescribed separate limits, subtraction of $\nu_j[1]\to\nu[1]$ proves the necessity of the tail condition. This argument does not claim that the two components are separately forward-continuous without that separate-limit hypothesis.

**An admissible counterexample to mere moment boundedness.** In dimension one at $q=1$ let $a=\log 2$, and let $\phi_j(x)=|x|$ on $[-a,a]$ and $a+j(|x|-a)$ outside, $j\ge2$. Its boundary measure is zero. Each sign of the slope $1$ carries mass $1/2$ and each sign of the slope $j$ mass $1/(2j)$. The Euclidean measures converge narrowly to $(\delta_{-1}+\delta_1)/2$; all pairs and the limiting pair are centered and spanning, with nonzero Euclidean mass. Their absolute first moments are $2$, not the limit's $1$. The unique centered solution of the separate limit is $h(x)=e^{-|x|}/2$, while the actual $L^1$ limit is $k(x)=e^{-|x|}\mathbf1_{[-a,a]}$ (with $\|g_j - k\|_1 = 1/j$); these two limit densities differ in $L^1$ norm by $\|k - h\|_1 = 1$, so $\|g_j - h\|_1 \to 1$ as $j\to\infty$ (for finite $j$, e.g., at $j=2$ the distance is $3/4$, not identically $1$). Compare Falah and Rotem [4, Exercise 1.6 and Theorems 1.9–1.10], where the steep-slope-to-boundary mechanism already appears and the two order-one continuity theorems yield the $q=1$ equivalence after elementary moment normalization; in [4, Exercise 1.6] the separate limit pair $(2\delta_0, 0)$ fails spanning and is inadmissible, whereas every approximating pair and the separate limit here remain fully admissible. The disappearing Euclidean tail has nonzero first moment and accounts for the two cliffs in the actual limit. Thus even a uniform bound and convergence of the vector first moments do not repair narrow convergence.


## 7. Two boundaries of the method

To illustrate the barrier to extending this log-concavity method beyond the geometric range, specialize the planar rotating-rectangle family $R_t=[-(1+t),1+t]\times[-(1-t),1-t]$, $|t|<1$, introduced by Li, Wan and Zhang [7, Theorem 1.6 and Section 5.2], to odd integer orders $q=3+2k$ ($k\in\mathbb Z_{\ge0}$). Opposite parameters differ by a quarter turn, and their Minkowski midpoint is the square $R_0$. Write $y-x=\rho\theta$ with $\rho>0$ and oriented direction $\theta\in S^1$; integrating over ordered pairs $r<s$ along parallel lines introduces $(s-r)^{2k+1}$, whose integral on a chord of length $L$ is $L^{2k+3}/((2k+2)(2k+3))$. Pairing oriented directions $d\theta/(2\pi)$ with ordered pairs $r<s$ matches the unoriented line measure $d\theta/\pi$ paired with unordered chords (with no extra factor of $2$), yielding the Crofton conversion $I_q(R_t)=q(q-1)E_{2k}(t)/(2\pi)$ (which reproduces $I_3(R_t)=3|R_t|^2/\pi$ in agreement with [1, (1.1)/(1.4)]), where $E_{2k}(t)=\iint_{R_t^2}|x-y|^{2k}\,dx\,dy$. Put $M_j=2^{2j+3}/((2j+1)(2j+2))$, the $2j$-th difference moment on $[-1,1]^2$. Expanding the energy gives
$$
 E_{2k}(t)=\sum_{j=0}^k {k\choose j}M_jM_{k-j}(1+t)^{2j+2}(1-t)^{2k-2j+2}.
$$
A summand with exponents $(a,b)$ contributes the multiplier $(a-b)^2-a-b$ to the second derivative at $t=0$. For $k=0,1,2,3,4$ ($q=3,5,7,9,11$), the normalized second derivatives $E_{2k}''(0)/E_{2k}(0)$ are respectively $-4$, $-2$, $56/17$, $306/29$, and $3436/187$. In particular, at $k=2$ ($q=7$), the unnormalized energies are $E_4(0)=2176/45$, $E_4''(0)=7168/45$, and $E_4(1/2)=537/10$, giving the exact rational witness
$$
 \frac{I_7(R_{1/2})}{I_7(R_0)}=\frac{E_4(1/2)}{E_4(0)}=\frac{4833}{4352}>1 .
$$
The indicator functions of $R_{\pm1/2}$ therefore violate midpoint log-concavity at $q=7$. (As shown in [7, Theorem 1.6], geometric failure occurs even earlier, already at $q=6$ in the plane.) This neither locates the exact optimal threshold nor constructs distinct functions with equal chord-measure pairs, and does not disprove uniqueness above the established range.

A different obstruction concerns **levelwise** Firey addition, not every construction called functional $L_p$ addition. Take $f_0(x)=\exp(-|x|/7)$ and $f_1=\mathbf1_{[-7,7]}$. At depth $u\ge0$ their radii are $7u$ and $7$. With $p=2$ and weights $24/49,25/49$, the output radius is $H(u)=\sqrt{24u^2+25}$. Thus $H(0),H(1),H(2)=5,7,11$: the required inequality $2H(1)\ge H(0)+H(2)$ reads $14\ge16$. The output cannot be log-concave. More generally the positive-weight $p$-norm of $(a u,b)$ is strictly convex for $u>0$, $p>1$, $a,b>0$. This example is not a nonuniqueness theorem for another definition of the $L_p$ problem, nor a universal counterexample for all $p<1$.


## References

1. Károly J. Böröczky and Xiaxing Cai, *Functional Chord Measures and Their Minkowski Problems*, [arXiv:2612.40911v1](https://arxiv.org/abs/2612.40911v1).
2. Yude Liu, Xinbao Lu and Qiang Sun, *Brunn--Minkowski inequalities for chord integrals and fractional perimeters*, [arXiv:2611.36482v1](https://arxiv.org/abs/2611.36482v1).
3. L. Rotem, *The anisotropic total variation and surface area measures*, Corollary 3.3. [arXiv:2206.13146](https://arxiv.org/abs/2206.13146).
4. T. Falah and L. Rotem, *On the functional Minkowski problem*, Calc. Var. Partial Differential Equations **65** (2026), DOI [10.1007/s00526-026-03253-0](https://doi.org/10.1007/s00526-026-03253-0), Theorem 1.5. [arXiv:2502.16929](https://arxiv.org/abs/2502.16929).
5. S. G. Bobkov, A. Colesanti and I. Fragalà, *Quermassintegrals of quasi-concave functions and generalized Prékopa--Leindler inequalities*, Manuscripta Math. **143** (2014), 131--169, Theorem 4.2 and Remark 4.3. [arXiv:1210.6364](https://arxiv.org/abs/1210.6364).
6. N. Fang, D. Ye and Z. Zhang, *The first variation of the nonlocal energy of log-concave functions and its Minkowski problem*, Proposition 5.3, Corollary 5.4 (5.5), and Theorem 1.2. [arXiv:2612.30776v1](https://arxiv.org/abs/2612.30776v1).
7. Haizhong Li, Yao Wan and Yijia Zhang, *Brunn--Minkowski inequalities for chord integrals*, Theorem 1.6 and Section 5.2. [arXiv:2611.34385v2](https://arxiv.org/abs/2611.34385v2).

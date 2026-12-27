# The sharp local exactness factor for a variational-inequality gap penalty

**Abstract.** For a strongly monotone Lipschitz variational inequality on a bounded polyhedron, suppose that the Auslender gap dominates distance to the solution with constant $\eta$. We prove that the sharp uniform factor for local exact penalization is $L/\nu$, without symmetry of the Jacobian. The global error bound imposes two restrictions at the solution: its exposed face contains a relative ball of radius $\eta/L$, and the root operator controls displacements normal to that face. These restrictions rule out the worst configurations of the linearized Newton-step estimate. A three-dimensional family with a nonsymmetric Jacobian everywhere has infeasible strict local minimizers at parameters arbitrarily close to the threshold from below.

## 1. Statement

Let $X$ be nonempty, compact and convex, and $Y$ a nonempty bounded polyhedron, both in finite-dimensional Euclidean spaces. Let $f:X\times Y\to\mathbb R$ and $F:X\times Y\to\mathbb R^m$ extend to continuously differentiable functions on an open neighborhood. Uniformly in $x$, suppose $F(x,\cdot)$ is $\nu$-strongly monotone and $L$-Lipschitz on $Y$, where $0<\nu\le L$. The unique solution $s(x)$ satisfies $\langle F(x,s(x)),z-s(x)\rangle\ge0$ for every $z\in Y$. Write
$$
 G(x,y)=\max_{z\in Y}\langle F(x,y),y-z\rangle,\qquad
 \beta=\max_{X\times Y}\|\nabla_y f\|,\qquad \kappa=L/\nu.
$$
Assume that for **every** $(x,y)\in X\times Y$,
$$G(x,y)\ge\eta\|y-s(x)\|,\qquad \eta>0.\tag{1}$$
There is no assumption that $\eta$ is the best error-bound constant.

For fixed $\kappa\ge 1$, define $C_*(\kappa)$ as the infimum of all constants $C\ge 0$ such that for every problem instance in the above class with $L/\nu=\kappa$ and every $\mu>0$ satisfying $\mu\eta\ge C\beta$, the local minimizers and global minimizers of $f+\mu G$ on $X\times Y$ coincide with those of $f$ on the graph of $s$.

**Theorem.** For every $\kappa\ge 1$ and every $\mu>0$ with $\mu\eta\ge\kappa\beta$, the minimization of $f+\mu G$ on $X\times Y$ and the minimization of $f$ on the graph of $s$ have exactly the same local minimizers, and exactly the same global minimizers (so the endpoint itself is sufficient). Conversely, for every $\kappa\ge 1$ and every $0\le c<\kappa$, there exists a problem instance in this class with best constants of ratio exactly $\kappa$ and some $\mu>c\beta/\eta$ for which $f+\mu G$ admits an infeasible strict local minimizer; moreover, for every $\kappa>1$ the operator can be chosen with an everywhere nonsymmetric Jacobian. In particular, $C_*(\kappa)=\kappa$ for all $\kappa\ge 1$.

This is the gap $G$, not its square root. The question is posed in E. M. Kalmoun, [arXiv:2612.32369v2](https://arxiv.org/abs/2612.32369v2), at the end of Section 5 (Section 4 contains the sufficiency theorem). In the [typeset PDF](https://arxiv.org/pdf/2612.32369v2) these are Theorem 8 and Example 10; the stable source labels are respectively `thm:repair` and `ex:three`. The author proves sufficiency of $\kappa+\sqrt{\kappa^2-1}$ in general and of $\kappa$ for symmetric Jacobians, and sharpness in the latter class. The new issue is the general **upper** bound without Jacobian symmetry; a symmetric example already supplies the numerical lower bound. For classical background on the primal gap function and exact penalization of variational-inequality-constrained programs, see A. Auslender (*Optimisation: méthodes numériques*, Masson, 1976), P. Marcotte and J.-P. Dussault (*Oper. Res. Lett.* **6** (1987); *SIAM J. Control Optim.* **27** (1989), 1269–1272), P. Marcotte and D. L. Zhu (*Math. Program.* **73** (1996), 275–289), J. J. Ye, D. L. Zhu, and Q. J. Zhu (*SIAM J. Optim.* **7** (1997), 481–507), Z.-Q. Luo, J.-S. Pang, D. Ralph, and S.-Q. Wu (*Math. Program.* **75** (1996), 19–76), S. Scholtes and M. Stöhr (*SIAM J. Control Optim.* **37** (1999), 617–652), and M. V. Dolgopolik (arXiv:1802.00404). In particular, preserving graph-local minimizers under $\mu\ge\beta/\eta$ is already proved in Kalmoun Theorem 8(a), and ruling out spurious infeasible local minimizers via a uniform descent slope is standard; furthermore, the qualitative nondegeneracy assertion $0\in\operatorname{relint} T$ in Lemma 1 below follows from M. C. Ferris and J.-S. Pang (*SIAM J. Control Optim.* **34** (1996), 244–263, Prop. 1(iv) and Thm. 1(a)$\Leftrightarrow$(c)) applied to the root linearization $H(y)=p+M_0y$. What is new here are the two explicit quantitative margins in Lemma 1 ($B_D(0,\eta/L)\subset T$ and $\langle p,z\rangle\ge\eta\|z_N\|$), the active-face VI identity in Lemma 2 yielding the strict uniform slope $-G'(y;d)/\|d\|>\eta/\kappa$ for general nonsymmetric operators, and the sharp $\kappa\ge 1$ matching constructions.

## 2. Geometry forced by the error bound

Fix $x$. Translate $s(x)$ to zero and identify the affine hull of the translated $Y$ with a Euclidean vector space $V$. Project the operator values and derivatives onto $V$; this preserves gaps and all scalar products under consideration, and preserves the stated inequalities with the same $\nu,L$. Suppress $x$ and write $p=P_V F(0)$ and $M_y=P_V D_y F(x,y)|_V$. Projecting onto $V$ preserves the stated moduli $\nu,L$ as valid constants (though the best Lipschitz constant after projection may be smaller). On $V$,
$$\langle M_y d,d\rangle\ge\nu\|d\|^2,\qquad\|M_y d\|\le L\|d\|.\tag{2}$$
This follows by differentiation in the relative interior and continuity at its boundary. For a closed nonempty convex set $K$, a Lipschitz strongly monotone operator $H$ has a unique VI solution on $K$: the projection map $v\mapsto P_K(v-\tau H(v))$ is a contraction for $0<\tau<2\nu/L^2$ and its fixed points are just the VI solutions. We will also use this argument on faces and on a possibly unbounded closed cone.

Let $A(y)=\operatorname{argmin}_{z\in Y}\langle F(y),z\rangle$. As $G$ is a maximum over finitely many vertex functions, its one-sided derivative in every feasible direction is
$$G'(y;d)=\langle F(y),d\rangle+
\max_{z\in A(y)}\langle M_y d,y-z\rangle.\tag{3}$$
Indeed, vertices with positive slack at $y$ cannot win sufficiently close to $y$, and taking the derivative of the maximum of the tied functions gives their maximum derivative. Set $T=A(0)$, $D=\operatorname{span}T$, $N=D^\perp$ in $V$, and use subscripts $D,N$ for orthogonal components. The original VI implies $0\in T$ and $p\perp D$.

**Lemma 1 (relative ball and normal margin).**
$$
 0\in\operatorname{relint}T,\qquad
 B_D(0,\eta/L)\subset T,\qquad
 \langle p,z\rangle\ge\eta\|z_N\|\quad(z\in Y).
 \tag{4}
$$

*Proof.* (The qualitative nondegeneracy $0\in\operatorname{relint} T$ also follows by linearizing $F$ at $0$ to $H(y)=p+M_0y$ and applying Ferris–Pang [1996, Prop. 1(iv), Thm. 1]; we include a self-contained cone-VI proof.) Write $C=\operatorname{cone}(T)$, the polyhedral tangent cone of $T$ at zero. If $0\notin\operatorname{relint}T$, there is a supporting vector $b\in D$ with $\langle b,C\rangle\ge0$ that is strictly positive on some member of $C$. Solve the VI on $C$ with operator $M_0 d-b$ (or its projection onto $D$). Its solution $d$ cannot be zero, since $-b$ is not in the positive dual cone $C^*$. Testing the VI with $0,2d$ and then arbitrary points of $C$ gives $M_0d-b\in C^*$ in the sense of pairings on $D$. Thus $\langle M_0d,z\rangle\ge0$ for $z\in T$. Since $td\in T$ for all sufficiently small $t\ge0$, (3) gives $G'(0;d)=0$, contrary to (1), which gives $G'(0;d)\ge\eta\|d\|$. This proves the first assertion.

Now all directions in $D$ are feasible at zero. The map $B=P_D M_0|_D$ is invertible by (2), with $\|B\|\le L$. For $v\in D$, take $d=-B^{-1}v$ in (3) at zero. With $h_T$ denoting the support function of $T$, (1) gives
$$h_T(v)\ge\eta\|B^{-1}v\|\ge(\eta/L)\|v\|.$$
Separation gives the ball inclusion. This includes $D=\{0\}$ with the natural zero-dimensional convention.

For $z\in Y$, choose $d=z_N-B^{-1}P_D M_0 z_N$. Then $P_D M_0d=0$ and $d-z\in D$. The polyhedral tangent cone of $Y$ at zero contains $z$ and has $D$ in its lineality space, so $td\in Y$ for all small $t\ge0$. Equation (3) becomes $G'(0;d)=\langle p,d\rangle=\langle p,z\rangle$. Apply (1) and $\|d\|\ge\|z_N\|$. ∎

## 3. A feasible direction at every infeasible point

**Lemma 2.** If $a=\|y\|>0$, there is a nonzero $d$ with $y+d\in Y$ and
$$-G'(y;d)/\|d\|>\eta/\kappa.\tag{5}$$

*Proof.* Put $q=F(y)$, $M=M_y$ and $R=\eta/L$. First construct an auxiliary direction without any smallness assumption. On $A(y)$ solve the VI for $z\mapsto M(z-y)$, obtaining $z$. Let $d=z-y$ and $r=\|d\|$. Here $r>0$ because (1) excludes $y\in A(y)$. For every $u\in A(y)$, $\langle Md,z-u\rangle\le0$, with equality at $u=z$. Thus (3) yields
$$-G'(y;d)=G(y)+\langle Md,d\rangle\ge\eta a+\nu r^2.\tag{6}$$
This use of a VI *on the active face* treats ties among active vertices; an arbitrary active vertex need not do so.

If $a\ge R/(3\kappa)$, (6) gives
$$-G'(y;d)/r\ge2\sqrt{\nu\eta a}\ge (2/\sqrt3)\,\eta/\kappa>\eta/\kappa.$$
Suppose henceforth $0<a<R/(3\kappa)$. Lemma 1 and Lipschitz continuity give for every $z\in Y$
$$\langle q_N,z_N\rangle\ge(\eta-La)\|z_N\|,\qquad \eta-La>0.\tag{7}$$

If $q_D\ne0$, the point $-Rq_D/\|q_D\|$ belongs to $T\subset Y$. Every $z\in A(y)$ therefore satisfies $\langle q,z\rangle\le-R\|q_D\|$. By (7) this implies $\|z_D\|\ge R$. For the $z$ in (6) we obtain $r\ge R-a$. If $r\ge R$, then $\nu r\ge\eta/\kappa$ and the additional summand $\eta a/r$ is positive. If $r<R$, then
$$\nu r+\eta a/r>\nu(R-a)+La\ge \nu R=\eta/\kappa.$$
Both cases give (5).

If $q_D=0$, note first that $T=Y\cap p^\perp$ (as $\langle p,z\rangle\ge 0$ on $Y$ and $0\in T$), so $p\perp D$ immediately gives $Y\cap D=T$. Hence (7) implies $A(y)=T$: points in $T$ give zero, while every $z\in Y\setminus T$ has $z_N\ne 0$ and $\langle q,z\rangle=\langle q_N,z_N\rangle>0$. Put $B_y=P_D M|_D$ and take the unique $d$ such that $d_N=-y_N$ and $P_D Md=0$, namely $d=-y_N+B_y^{-1}P_D M y_N$. By (2),
$$\nu\|d\|^2\le\langle Md,d\rangle=\langle Md,-y_N\rangle
 \le L\|d\|\,\|y_N\|.$$
Consequently $\|d\|\le\kappa a$. Also $y_N\ne0$, since otherwise $\langle q-p,y\rangle=0$ would contradict strong monotonicity. Thus $d\ne0$. The endpoint $w=y+d\in D$ satisfies
$$\|w\|\le(1+\kappa)a<(1+\kappa)R/(3\kappa)<R,$$
so $w\in T$ by (4). Now $q,Md\perp D$, and $A(y)=T$, so (3) gives $-G'(y;d)=G(y)+\langle Md,d\rangle$. Dividing by $\|d\|$ and using (1) and $\|d\|\le\kappa a$ proves the strict inequality (5). ∎

*Proof of sufficiency.* At an infeasible local minimizer, the feasible direction $(0,d)$ of Lemma 2 would give a strictly negative derivative of $f+\mu G$, also at equality $\mu\eta=\kappa\beta$. This is impossible. Feasible penalized local minimizers restrict to local minimizers on the graph. Conversely the mean value inequality and (1) give
$$f(x,y)+\mu G(x,y)\ge f(x,s(x))+(\mu\eta-\beta)\|y-s(x)\|.$$
The solution $s$ is continuous: any cluster point of $s(x_j)$ for $x_j\to x$ solves the limiting VI by continuity and hence equals $s(x)$. The last display now preserves each graph-local minimizer. Global minimizers coincide as well, by compactness, feasibility of penalized global minimizers, and agreement of the objectives on the graph. ∎

## 4. Sharpness with an everywhere nonsymmetric Jacobian

Choose $0<\nu<L$, $b=\sqrt{L^2-\nu^2}$, $r\ge2$, and $h=1/(16r)$. Set $X=[-1,1]$, $Y=[-r,r]^3$ and write a point of $Y$ as $(t,u)$, $u\in\mathbb R^2$. Put
$$
 B=\begin{pmatrix}\nu&-b\\b&\nu\end{pmatrix},\quad
 A(t)=\int_0^t [L-(L-\nu)\psi(s)]\,ds,\quad
 F(x,t,u)=(A(t),Bu),\qquad f(x,t,u)=x^2-t .
$$
Here $\psi(t)=1$ for $|t-1|\le h$, equals $2-|t-1|/h$ for $h<|t-1|<2h$, and is zero elsewhere. The extensions to all of Euclidean space are $C^1$. This scalar notch is a flat-bottom variant of Kalmoun's one-dimensional example. Since $\nu\le A'\le L$, $\operatorname{Sym}B=\nu I$, and $B^TB=L^2I$, integration along segments gives the required global bounds. Both constants are best, already on the two-dimensional block. $F(0)=0$ in lower variables, so the unique VI solution is $(0,0)$ for each $x$; $\beta=1$.

The support function of the box gives the exact identity
$$G(t,u)=(r+|t|)|A(t)|+\nu\|u\|^2+r\|Bu\|_1.\tag{8}$$
For $t\le 1-2h$ the scalar summand is $(r+|t|)L|t|$. For $t\ge1-2h$, the positive deficit $Lt-A(t)$ (nonnegative at the left endpoint) is at most $3h(L-\nu)$, the total notch area times $L-\nu$. Thus, on this entire part of the box,
$$(r+t)(Lt-A(t))\le6rhL=3L/8<L(1-2h)^2\le Lt^2.$$
It follows that the scalar summand is always at least $rL|t|$. Since $\|Bu\|_1\ge\|Bu\|=L\|u\|$, (8) implies $G(t,u)\ge rL\sqrt{t^2+\|u\|^2}$. Taking $u=0$ and $t\to0$ shows that **the largest** constant in (1) is $\eta=rL$.

At $t=1$, $A(1)=L-\tfrac32h(L-\nu)$ and the scalar gap has derivative $g=A(1)+(r+1)\nu>0$. Choose $\mu=1/g$. For $|v|<h$ the scalar part is exactly quadratic:
$$G(1+v,0)-G(1,0)=gv+\nu v^2.$$
In particular the full directional gap derivative at $(1,0)$ is $g v+r\|Bk\|_1$ in direction $(v,k)$. More strongly, the actual increment of the penalized objective from $(x,t,u)=(0,1,0)$ to $(x,1+v,u)$ equals
$$x^2+\mu\nu v^2+\mu\big(\nu\|u\|^2+r\|Bu\|_1\big).$$
It is positive for every distinct sufficiently near point. This strict local minimizer has positive gap. Finally
$$\mu\eta/\beta=\frac{rL}{r\nu+\nu+L-\tfrac32h(L-\nu)}\longrightarrow L/\nu.$$
For example $r>c(L+\nu)/(L-c\nu)$ suffices for $\mu\eta/\beta>c$. This finishes the lower bound. The nonsymmetric block is not the cause of the scalar loss: its role is strictly to show that restricting to *genuinely nonsymmetric* operators does not remove the obstruction when $\kappa>1$.

**Fixed $\kappa=1$ sharpness.** To complete the equality $C_*(\kappa)=\kappa$ at the endpoint $\kappa=1$ without taking a limit, set $X=\{0\}$, $Y=[0,1]$, $F(y)=1+y$, and $f(y)=-y$. Then $s=0$, $G(y)=y+y^2$, and the best constants are $L=\nu=\eta=\beta=1$ (so $\kappa=1$). For any $0\le c<1$, pick $\mu$ with $\max(c,1/2)<\mu<1$; then $f(y)+\mu G(y)=\mu y^2-(1-\mu)y$ achieves its strict local (and global) minimum at the infeasible interior point $y=(1-\mu)/(2\mu)\in(0,1)$, whereas at $\mu=1$ the penalized objective is $y^2$ with unique minimizer $y=0$. (Note that in full dimension, $L=\nu$ forces equality in Cauchy–Schwarz for every increment, hence $F(y)-F(z)=\nu(y-z)$ is necessarily symmetric affine; thus genuine nonsymmetry is properly restricted to $\kappa>1$.)

## 5. Why endpoint interpolation is not a sharpness argument

With $e=(1,0)$, $v=(3,4)$, $M=\left(\begin{smallmatrix}3&4\\-4&3\end{smallmatrix}\right)$ and $d=(-9/5,-12/5)$, one has $Md=(-15,0)$, $\langle v+Md,e+d\rangle=0$ and $\|d\|=3$. This saturates the abstract algebraic step-length relaxation in Kalmoun's Lemma 7 (rather than an actual Newton step of a given VI). Exact attainment of that *secant and derivative* on the unit segment is impossible: equality in $\|\int_0^1 DF(te)e\,dt\|\le5$ forces its continuous integrand to equal $v$ everywhere (pair with $v/5$), contrary to $Me=(3,-4)$.

Approximation of the two jets alone is possible. Choose interior parameters $\nu'>\nu$ and $b'>0$ with $\sqrt{(\nu')^2+(b')^2}<L$ tending to $\nu,L$ respectively, and let $\delta\downarrow 0$; smoothly switch $s(t)$ from $b'$ to $-b'$ in a segment of length $\delta$ just before $1$ (with the strip half-width $\epsilon$ shrinking accordingly as $\delta\downarrow 0$). With $J$ the positive quarter-turn, set $M(t)=\nu'I+s(t)J$, $g(t)=\int_0^t M(u)e\,du$, $a(t)=M(t)e_2$ and $F(t,w)=g(t)+w a(t)$. The Jacobian differs from $M(t)$ by a matrix of norm at most $|w|\|a'\|_\infty$. Taking the half-width smaller than both strict margins divided by $1+\|a'\|_\infty$ gives (2) throughout the strip. The endpoint Jacobian and integral of its first column approach the proposed pair. But on $[0,1]\times[-\epsilon,\epsilon]$ with $F(0)=0$ the origin is not relatively interior to $A(0)=Y$, so no positive $\eta$ exists by Lemma 1. A shift preserving the origin as solution must have $F(0)=(H,0)$, $H\ge0$. For $H>0$, (4) forces $\eta\le L\epsilon$. Moreover $d$ is an infinitesimal feasible direction at $(1,0)$ but $(1,0)+d$ is not in this strip, and hence cannot be a feasible Newton endpoint. Other polytopes and dimensions do not evade Lemma 2. These are distinct obstructions to reading a penalty threshold off a decoupled step-length extremum.

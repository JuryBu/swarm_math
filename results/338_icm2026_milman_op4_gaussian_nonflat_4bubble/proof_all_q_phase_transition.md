# Inward planar Gaussian bubbles: existence at every scale, and a change of stability with scale

## Statement

Write $m$ for the number of exterior cells, each with its own volume constraint,
and $q=m+1$. Give the plane the density $w(x)=\exp(-|x|^2/2)$; dividing all
masses and perimeters by $2\pi$ gives the probability normalization. Put the
midpoint of one central interface at $(\epsilon,0)$.

1. For each integer $m\ge7$ and **every** $\epsilon>0$, there is an embedded
   stationary partition with a central cell, $m$ congruent smooth inward
   arcs, and $m$ straight exterior rays. The inward shooting solution is
   unique at this scale and depends smoothly on it. With the outward normal
   from the center, both the Euclidean curvature $k$ and the constant
   Gaussian curvature $\lambda$ on the arc are negative. In particular
   $\epsilon\lambda\to1-(2\sin(\pi/m))^{-1}$ as $\epsilon\downarrow0$.
2. For every $m\ge7$ and $0<\epsilon\le1/1000$ the partition is strictly
   unstable, even under separate volume constraints. A piecewise-affine
   test in frequency $\lfloor m/2\rfloor$ has Gaussian Rayleigh quotient
   less than $-189/161$.
3. **Instability does not hold at every radius.** For $m=7$ and
   $1/2\le\epsilon\le2/3$ the very same branch is stable, with kernel (among
   normal speeds in the weighted form domain) precisely the one-dimensional
   rotation space. Tangential reparametrizations supported on edge interiors
   correspond to zero normal speed; smooth compactly supported tests give the
   same nonnegativity by density, with global rotation lying in their energy
   closure. The result concerns all admissible normal variations, not just
   symmetric ones. Thus the sign of curvature, or the number of exterior cells,
   alone does not determine stability.
4. At $m=6$ the regular flat hexagon with six separately labeled exterior
   cells is stable at every size, with rotation its only null direction among
   normal speeds in the weighted form domain.
   Its Euclidean curvature is zero but its Gaussian curvature is
   $-\epsilon$, **not zero**. Merging alternating outside cells changes the
   constraints and is not the seven-cell stability problem.

No claim is made that the instability interval in (2) is maximal, or that
there is a single crossing radius. For $m=3,4,5$ the companion baseline construction in this directory
(`README.md` and `verify_milman_q456_and_cylinder.py`) concerns
$0<\epsilon\le10^{-3}$ and positive arc curvature; Claims 1-4 here do not
depend on that baseline proof, and no conclusion here extrapolates its
stability to large radii.

## Geometry and signs

Orient the central boundary counterclockwise with unit tangent
$T=(-\sin\alpha,\cos\alpha)$ and outward normal $N=(\cos\alpha,\sin\alpha)$.
In arclength $s$, $T'=-kN$, $N'=kT$, $k=\alpha'$. First variation of
$w\,ds$ in velocity $fN+gT$ gives
$(k-x\cdot N)fw\,ds+(wg)'ds$. Thus $k-x\cdot N=\lambda$ is the
pressure equation; it also gives $k'=k(x\cdot T)$ and $wk$ constant.
Start at $x=(\epsilon,0)$ with $\alpha=0$ and $k(0)=-p<0$.

Let $r=|x|$, $\theta=\arg x$, $b=\theta-\alpha$. From $x'=T$,
$$
 r'=\sin b,\qquad \theta'=\cos b/r,\qquad
 b'=\cos b/r+pE,\qquad E=\exp((r^2-\epsilon^2)/2).
$$
Indeed $k=-pE$, $\lambda=-p-\epsilon$ and $x\cdot N=r\cos b$.
Equivalently, if $\psi$ is the angle of $T$ relative to the radius,
$\psi=\pi/2-b$, $r'=\cos\psi$, $\theta'=\sin\psi/r$, and
$\psi'=\lambda+r\sin\psi-\sin\psi/r$. These signs use the right normal
for a counterclockwise boundary.

For $0\le b\le\pi/6$, the equation
$$
 r\cos b+p(E-1)=\epsilon                                             \tag{1}
$$
has exactly one solution in $[\epsilon,\epsilon\sec b]$, by endpoint
signs and the strictly positive $r$-derivative $D=\cos b+prE$.
It follows either by the above ODE or implicit differentiation that
$r_b=r\sin b/D$ and $\theta_b=\cos b/D$. These solve the arclength
system with $ds/db=r/D>0$. At $p=0$ the endpoint angle is $\pi/6$;
as $p\to\infty$ it tends to zero since $rE\ge\epsilon$. Moreover
$r_p=-(E-1)/D$, and a cancellation using (1) gives
$$
 \partial_p(prE)= E[2r\cos b-\epsilon+p r^2]/D>0.
$$
Here $2r\cos b\ge\sqrt3\epsilon$. The endpoint angle is therefore
smooth and strictly decreasing with strictly negative derivative.
It assumes $\gamma=\pi/m$ exactly once for each $m\ge7$. The implicit
function theorem yields a single smooth inward branch on $(0,\infty)$.

Write $R=r(\pi/6)$ and $L$ for this half-arc length. We have
$\epsilon\le r\le R<2\epsilon/\sqrt3$ and
$\theta'\ge(\sqrt3/2)/R>0$. The half-arc is strictly inside its angular
sector except at its ends; the strictly increasing polar coordinate is a
quantitative embedding certificate (a positive distance between *adjacent*
arcs at their common vertex would be impossible). Reflection in the
midpoint axis is smooth by uniqueness for the original arclength ODE.
Reflection across the radial vertex axis and rotations by $2\gamma$
produce the remaining arcs. At a vertex the two outward arc normals in
radial coordinates are $(\sqrt3/2,-1/2)$ and $(\sqrt3/2,1/2)$.
The two arc tangents pointing into their incident edges and the outward
radial unit tangent consequently sum to zero and are pairwise at 120
degrees. The rays are disjoint apart from their own attachment points.
The central and exterior pressures can be taken as $\lambda$ and $0$;
the ray interfaces have zero Gaussian curvature. The first-variation
formula then proves stationarity and Gaussian perimeter is finite.

Put $t=-\alpha$, $T_0=\pi/6-\gamma>0$, $a=\epsilon p$, and $x=\epsilon(X,Y)$.
In angle coordinates,
$$
 (X_t,Y_t)=(\sin t,\cos t)E^{-1}/a,\quad (X,Y)(0)=(1,0).
$$
The condition $Y\cos\gamma-X\sin\gamma=0$ at $t=T_0$ gives
$$
 a\sin\gamma=\int_0^{T_0}\cos(\gamma+t)E^{-1}\,dt.
$$
Throughout a closing arc, $1\le E\le\exp(\epsilon^2/6)$. Writing
$a_0=(2\sin\gamma)^{-1}-1>0$ gives the two-sided estimate
$a_0\exp(-\epsilon^2/6)\le a\le a_0$. Since
$\epsilon\lambda=-a-\epsilon^2$, it is the **product** with the midpoint
radius, not a quotient, that has a finite Euclidean limit. At
$\epsilon=0$ the scaled residual is $\sin\gamma(a_0/a-1)$ and its
$a$ derivative at $a_0$ is $-\sin\gamma/a_0\ne0$. Smooth parameter
dependence of this regular angle ODE gives the local implicit-function
construction as well, agreeing with the global shot.

## Second variation and admissible traces

Use signed arc normal speeds $u_i$ (outward) and ray normal speeds $v_i$
(pointing toward increasing polar angle) on the ray between arcs $i,i+1$.
Index cyclically. Put $w_J=w(R)$, $k_J=k(L)$. At the vertex the traces
and the first variations of all volumes impose exactly
$$
 v_i(R)=u_{i+1}(-L)-u_i(L),\qquad
 \int_{-L}^L u_iw\,ds=\int_R^\infty (v_i-v_{i-1})w\,dr.             \tag{2}
$$
The first identity is the signed sum-zero compatibility of three normals;
two of the normals are independent, so it suffices for a common vertex
velocity. The second comes from the three sides of exterior cell $i$.
Summation gives the central constraint. These are **cell** integrals,
not a rule requiring zero flux on each interface.

For completeness differentiate the first variation of perimeter minus
pressure times cell volumes. In velocity $fN+gT$ one has
$\partial_t T=(f'-kg)N$ and
$\partial_t k=-f''-k^2f+gk'$: indeed
$\partial_t ds=(kf+g')ds$ and $\partial_t\alpha=-f'+kg$.
Consequently
$$
 \partial_t(k-x\cdot N)=-f''+(x\cdot T)f'-(1+k^2)f+g(k-x\cdot N)'.
$$
The last term vanishes on a stationary arc. On a radial ray the operator
is $-v''+rv'-v$ with weight $e^{-r^2/2}$. The bulk quadratic integrand
after integration by parts is $(|f'|^2-(1+k^2)|f|^2)w$.

There is a remaining endpoint calculation. Assign $\sigma=+1$ to an
end and $-1$ to a start in its chosen arclength orientation. In
differentiating the first-variation vertex force, acceleration and
density-variation terms vanish since the three conormals sum to zero.
Differentiating the conormal leaves $\sigma wf(f'-kg)$; the $f'$ terms
cancel the endpoints from integrating the bulk Jacobi operator. Thus
the trace contribution is $-w_J\sum\sigma kfg$. In radial-tangential
velocity coordinates $(U,V)$ put $c=\sqrt3/2$. The two arc speeds are
$f_-=cU-V/2$, $f_+=cU+V/2$, their tangential components are
$g_-=U/2+cV$, $g_+=-U/2+cV$, and the ray speed is $V$.
Since $f_-g_--f_+g_+=c(U^2-V^2)$, the exact vertex contribution is
$$
 {k_Jw_J\over\sqrt3}\big(2|v_i(R)|^2-|u_i(L)|^2-|u_{i+1}(-L)|^2\big).   \tag{3}
$$
The quadratic form $Q$ is the sum of these vertex contributions and the
bulk integrals on each interface counted once. Complex fields denote
the sum of the forms on real and imaginary parts. These computations
also hold in the weighted $H^1$ form domain by density.

Here is the density detail needed to turn a strict negative value into
a smooth variation. Cut off Gaussian tails, then smooth on the interiors.
For smooth edge data with compatible values at a vertex, use their common
ambient vertex velocity as a constant field in a small vertex disk,
interpolating with the edge data on annular edge segments before extension
in disjoint tubes. The normal mismatch is $O(\delta)$ across a segment
of length $\delta$, so the gradient error costs $O(\delta)$; smoothing
does not change the limit. For general $H^1$ traces first approximate by
smooth one-dimensional fields keeping endpoint values. Finally fix the
$m$ small volume errors with $m$ smooth interior arc bumps of nonzero
integral, one per exterior cell; the Jacobian for the exterior volumes
is diagonal and nonsingular. Strict negativity survives, and if exact
rather than infinitesimal preservation is desired, the implicit function
theorem applied to the same $m$ auxiliary flows gives it. These arguments
require no variation at infinity.

## Elimination of an entire ray

For $z=\exp(2\pi i j/m)$ write $u_i=z^i u$, $v_i=z^i v$ and divide
quadratic form and norm by $m$. For $z\ne1$, put
$d=|z-1|^2$, $A=\int uw$, $B=z u(-L)-u(L)$ and
$M=A/(1-\overline z)$. Equation (2) says $v(R)=B$, $\int vw=M$.
In particular even the highest Fourier mode does not automatically
preserve all volumes. For constant arc speed 1 and constant ray speed
$z-1$, it would require a positive arc mass to equal $-d$ times a
positive ray mass.

Define $I=\int_R^\infty w$, $J=\int_{-L}^L w$ and
$H=\int_R^\infty(r-R)w=w_J-RI>0$. At fixed trace and mean the affine
function
$$
 v=B+C(r-R),\qquad C=(M-IB)/H
$$
minimizes the ray bulk energy. Its Jacobi operator is constant; hence
the cross term with a zero-trace zero-mean remainder vanishes. Such a
remainder $h$ has nonnegative form:
$\int(|h'|^2-|h|^2)w=\int r^2|(h/r)'|^2w$, by integration by parts
and the positive solution $r$ of the zero-energy equation. This first
holds on compact tails and passes to the form domain. Integration of
$r w$ and $r^2 w$ gives $\int(r-R)^2w=I-RH$, whence the minimum equals
$$
 Q_r=I|B|^2-2\Re(\overline B M)+{R\over H}|M-IB|^2.                 \tag{4}
$$

## An actual constrained high-frequency negative direction

Take $u=1$ and the minimizing affine ray above. Now $B=z-1$ and
$M=-JB/d$. Write $K_2=\int_{-L}^L k^2w$. The **full** form per copy is
$$
 F(d)=dI+J+{dR\over H}(I+J/d)^2
       +{2k_J w_J\over\sqrt3}(d-1)-K_2.                            \tag{5}
$$
For $j=\lfloor m/2\rfloor$, $d=4$ if $m$ is even and
$d=2+2\cos\gamma$ if $m$ is odd; in particular $3\le d\le4$.
On odd $m$ real and imaginary parts have equal form and norm by cyclic
orthogonality; on even $m$ take the real alternating field. Rotation
has frequency zero (its scalar normal data repeat from edge to edge);
translations have frequencies $1,m-1$. Orthogonality follows by summing
characters on the orbit of any one edge.

Here are conservative rational bounds sufficient for all $m$ at once.
$T_0\ge\pi/42>1/14$, $\sin\gamma<9/20$, and
$L\le R\sin\gamma/\cos T_0<3\epsilon/5$ by integrating the vertical
component of $T$. As $|k|$ is increasing, $|k_J|\ge T_0/L>100$ for
$\epsilon\le1/1000$. Also $J<1/500$, $R<1/500$, $w_J>99/100$,
$I\le\sqrt{\pi/2}<2$, and $H>49/50$. Dropping $-K_2$, the
positive terms in (5) are bounded by
$$
 8+1/500 + (4/500)(2+1/500)^2(50/49)<9.
$$
The negative trace term is less than $-198$, whence $F(d)<-189$.
The affine profile is $(z-1)(1-D(r-R))$, where $D=(I+J/d)/H<3$.
Its per-copy norm squared is at most $J+d(2I+2D^2 I)<161$, proving
the stated Rayleigh bound. This is an exact affine-element test with
Gaussian moments, not a lumped-mass approximation.

For the individual shots at $\epsilon=1/1000$, conservative strict
upper bounds for $Q/m$ in the same normalization are as follows. They
use $k_Jw_J=-a w(\epsilon)/\epsilon$ exactly and the interval-enclosed
arc mass, not a constant-curvature surrogate.

| $m$ | 7 | 8 | 9 | 10 | 12 | 20 |
|---:|---:|---:|---:|---:|---:|---:|
| $Q/m$ less than | -419 | -911 | -1322 | -1846 | -2787 | -6580 |

At these scales $F'(d)=I+(R/H)(I^2-J^2/d^2)+2k_Jw_J/\sqrt3<0$
for every $d>0$. Thus the highest mode gives the most negative
*numerator within this constant-arc family* at fixed arc amplitude,
strictly lower than $j=2$. The endpoint curvature symbol alone cannot
rank the spectrum of the constrained operator: neither its minimizing
eigenvalue nor a globally preferred Fourier mode for all radii follows.
Indeed at the scale below no Fourier mode is negative.

## A stable interval on the same inward branch

Take $m=7$, $1/2\le\epsilon\le2/3$. The following bounds use (1), turning
angle, and the vertical arc displacement:
$$
 R<0.78,\quad \rho:=w(\epsilon)/w_J<1.08,\quad
 L<0.35,\quad k_*:=\max|k|<3/8 .
$$
Indeed $R\le2\epsilon/\sqrt3$ and $\rho\le\exp(\epsilon^2/6)$;
$0.433<\sin\gamma<0.435$, $T_0<0.075$, $\cos T_0>0.997$, and
$\epsilon\sin\gamma\le L\le R\sin\gamma/\cos T_0$.
Then $k_*\le \rho T_0/(\epsilon\sin\gamma)<3/8$. The accompanying exact verifier certifies
all the rounded constants outward.

For any nonzero frequency set $c=B/(z-1)$ and $D_a=\int |u'|^2w$.
Since $-2\Re(\overline B M)=2\Re(\overline c A)$, (4) completes the
entire arc mass to a square:
$$
 -\int|u|^2w-2\Re(\overline B M)=J|c|^2-\int|u-c|^2w .
$$
In (3), the two arc endpoint terms are nonnegative. Bounding
$|u|^2\le2|u-c|^2+2|c|^2$ for the remaining curvature mass gives
$$
 Q/m\ \ge D_a-(1+2k_*^2)\int|u-c|^2w
   +\left[J(1-2k_*^2)+d(I-2k_*w_J/\sqrt3)\right]|c|^2.            \tag{6}
$$
Here and below $Q/m$ denotes the per-copy form. The discarded terms
include the nonnegative ray remainder. To control the first term
observe that $c=(z u(-L)-u(L))/(z-1)$. Express $u(s)-c$ by integrating
$u'$ from the two ends. The coefficients on the left and right subinterval
are $z/(z-1)$ and $1/(z-1)$, respectively, both of modulus $1/\sqrt d$.
Cauchy-Schwarz with $w\ge w_J$ gives
$$
 \int |u-c|^2w \le 4\rho L^2 D_a/d.
$$
Now $d\ge4\sin^2(\pi/7)>4(0.433)^2$; hence
$4\rho L^2(1+2k_*^2)/d<0.92$. Also
$I/w_J=\int_0^\infty\exp(-Rx-x^2/2)dx
\ge\int_0^1(1-Rx-x^2/2)dx=1-R/2-1/6>2(3/8)/\sqrt3$.
Both coefficients in (6) are strictly positive after absorbing the
gradient. If $D_a=c=0$, the arc vanishes and any nonzero ray remainder
with zero trace has strictly positive energy by the ground-state
identity. This settles **all** nonzero frequencies including $j=1$.

At zero frequency split $u$ into even and odd parts. The even part has
zero weighted mean, does not affect the ray trace, and its contribution
is strictly positive unless zero: on a half-arc use its zero mean
(or subtract a weighted average of differences) to get
$\int|u|^2w\le\rho L^2\int|u'|^2w$. For real parts this also follows
by choosing a zero. Here $(1+k_*^2)\rho L^2<1$ and the endpoint sign
is favorable. The odd part and the ray have $v(R)=-2u(L)$. The
rotation has speeds $g=-x\cdot T$ on the arc and $r$ on the ray.
It solves the zero Jacobi equation by rotational invariance;
$g(0)=0$, $g'=-1+k(x\cdot N)<0$ on the positive half and
$g(L)=-R/2$. Thus the ground-state transform is available separately
on both pieces. Its integrated endpoint terms cancel (3) since
$$
 2g(L)g'(L)-R-(2k_J/\sqrt3)g(L)^2+(2k_J/\sqrt3)R^2=0,
 \quad g'(L)=-1+(\sqrt3/2)Rk_J .
$$
The endpoint quotient values agree by compatibility. At zero the trace
term vanishes by approximation with smooth odd fields (or
$|u(s)|^2/s\le\int_0^s|u'|^2$). The result is the sum of
$2\int_0^L g^2|(u/g)'|^2w$ and $\int_R^\infty r^2|(v/r)'|^2w$.
Equality occurs only for a common multiple of the rotation. This proves
the counterexample to all-radius instability without a discretized
spectral assertion.

## The hexagon with individual exterior volumes

For $m=6$ take six straight segments with apothem $\epsilon$ and
pressure $-\epsilon$. Curvatures and endpoint terms vanish in (3);
$Q=D-M$ where $D=\sum\int|u'|^2w$ and $M=\sum\int |u|^2w$.
The zero-gradient fields in the compatible trace space are constants
$c_i$ on arcs and $c_{i+1}-c_i$ on rays. By (2) their $L^2(w)$
orthogonal complement is exactly the volume-preserving space.

Here is a direct graph proof of the required gap. The nonnegative
operator associated to $D$ on the compatible trace space is
$A=-\partial_s^2+h\partial_s$, $h=x\cdot T$ on each flat edge.
Integration by parts gives the natural derivative boundary condition:
the three signed outgoing derivatives are orthogonal to the trace
plane; hence the three derivatives have equal absolute value at each
vertex. The spectrum is discrete: on straight rays conjugation by
$w^{1/2}$ yields the half-line oscillator with potential $r^2/4-1/2$,
whose form has compact embedding by a tail bound and interval
compactness. Equivalently one may first impose Dirichlet conditions
at all vertices and then restore the finite-dimensional trace space.
For any eigenfunction, expanding $|Af|^2$ on each edge and integrating
the derivative of $wh|f'|^2$ (with $h'=1$) gives
$$
 \|Af\|^2=\sum\int\left(|f''|^2+|f'|^2\right)w.
$$
The boundary terms vanish at infinity by cutoff, or by oscillator
eigenfunction decay in the conjugated variable. At each vertex they
cancel since the derivative squares agree and the three projections
of $x$ on outward conormals sum to zero. Thus a positive eigenvalue
$\nu$ satisfies $\nu^2\ge\nu$, so $D\ge M$ off its constant kernel.
Equality at $\nu=1$ forces $f''=0$ on every edge and $f=h f'$.
The derivative condition propagates each slope, with prescribed signs,
from any one edge to the entire connected network. This gives at
most one parameter; rotation realizes it and preserves every volume.
This direct finite-graph proof establishes the entire energy-domain
stability claim and exact one-dimensional rotation kernel for the seven-cell
flat hexagon without borrowing external domain-density theorems; flat Gaussian
partition stability more generally is due to Milman and Xu [arXiv:2504.11185,
Corollary 1.10, Fact 1.9, and Remark 1.4], where the stated corollary applies
to physical fields in the image of the weighted Laplacian on its admissible
domain. A translation of the entire cluster need not preserve the
individual exterior volumes.

## Finite-radius certificates

The accompanying Python verifier uses a Taylor-Picard enclosure in the
scaled angle $v=t/T_0\in[0,1]$, with rational outward endpoints. With
$B=T_0/a$, the velocity is $B E^{-1}(\sin t,\cos t)$. On a step $h$,
monotonicity and $E\ge1$ enclose the whole trajectory by its start box
plus $[0,h B\sup\sin t]\times[0,h B\sup\cos t]$. Evaluate the ODE
and its differentiated velocity on this Picard tube; the endpoint is
enclosed by its start plus $h$ times start velocity plus $h^2/2$ times
the full acceleration interval. Sines, cosines, exponentials and $\pi$
use Taylor remainders and Machin's identity. Opposite signs in two
fixed-parameter shots prove an exact closing root by continuity, not
by treating a small residual as zero. Apply the sharper analytic
$a$-interval above to enclose the trajectory at a true root. The factor
$X\cos t-Y\sin t$ is the scaled support $x\cdot N/\epsilon$; strict
positivity directly certifies polar monotonicity.

For $C=X Y_v-Y X_v$, $S=X^2+Y^2$, $w=\exp(-\epsilon^2 S/2)$,
the central Euclidean and raw Gaussian areas are respectively
$m\epsilon^2\int C\,dv$ and $2m\int(1-w)C/S\,dv$ (radial integration).
The Euclidean and raw Gaussian perimeters of the central chamber are
$2m\epsilon B\int E^{-1}\,dv$ and $2m\epsilon B\int E^{-1} w\,dv$.
The total network Gaussian perimeter adds $mI$ to the latter. It is
also enclosed using $I=\sqrt{\pi/2}-\int_0^R\exp(-r^2/2)dr$ with an
alternating Taylor bound and exact integer square-root rounding. Rays are
not part of the central boundary. All 13 evaluations enclose both
areas and both central perimeters. The table gives looser outward
bounds at $\epsilon=1/2$ as an example; $P_w,A_w$ omit $1/(2\pi)$.

| $m$ | $\lambda$ | $A_w$ | $P_w$ | lower bound for $x\cdot N/\epsilon$ |
|---:|---:|---:|---:|---:|
| 7 | [-0.805,-0.792] | [0.772,0.838] | [2.954,3.095] | 0.975 |
| 8 | [-1.114,-1.088] | [0.766,0.830] | [2.948,3.086] | 0.959 |
| 9 | [-1.424,-1.386] | [0.762,0.823] | [2.943,3.080] | 0.946 |
| 10 | [-1.737,-1.685] | [0.759,0.818] | [2.939,3.074] | 0.937 |
| 12 | [-2.364,-2.287] | [0.755,0.811] | [2.933,3.067] | 0.923 |
| 20 | [-4.893,-4.713] | [0.746,0.795] | [2.921,3.050] | 0.898 |

## Context

- E. Milman, *Multi-Bubble Isoperimetric Problems*, ICM 2026, Vol. 4,
  678-697, final survey version [arXiv:2510.07078v2](https://arxiv.org/abs/2510.07078v2),
  Open Problems (4). A stable nonflat example is relevant to flatness,
  but does not classify stable planar partitions or prove minimality.
- E. Milman and B. Xu, *Standard bubbles (and other Moebius-flat partitions)
  on model spaces are stable*, [arXiv:2504.11185](https://arxiv.org/abs/2504.11185)
  (Corollary 1.10, Fact 1.9, and Remark 1.4 on physical fields in the image of
  the weighted Laplacian and domain-density technicalities). The stable flat
  Gaussian case above is not a new general theorem.
- E. Milman and J. Neeman, *The Gaussian double-bubble and multi-bubble
  conjectures*, [Ann. of Math. 195 (2022)](https://annals.math.princeton.edu/2022/195-1/p02),
  concern a different chamber-count regime.
- J.-E. Chang, *Stability of regular shrinkers in the network flow*,
  [arXiv:2107.04338](https://arxiv.org/abs/2107.04338).
  Shrinker instability is not the separate-volume constrained quadratic
  form at the nonzero pressures considered here.

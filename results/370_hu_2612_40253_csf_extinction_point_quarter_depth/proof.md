# Area Bisectors and the Extinction Point of Planar Curve Shortening

## Abstract

The convex hull of the midpoints of the area-bisecting chords of a smooth convex plane curve decreases under Euclidean curve shortening. We prove this via an angular evolution equation for the signed offset of the bisecting line: the turning angles at its two endpoints produce a positive divided difference of the arctangent. A separate affine area inequality places every midpoint of an area bisector in the quarter-depth region of the initial body, with equality only for triangles. Together these results prove that every smooth embedded closed convex plane curve evolving under Euclidean curve shortening has an extinction point of half-plane area depth strictly greater than $1/4$, while the infimum over all such smooth initial curves equals $1/4$, resolving and strictly strengthening Conjecture 1.5 of Hu (`arXiv:2612.40253v1`).

## 1. Statement

For a compact planar convex body $K$ with nonempty interior let $|K|$ denote its area and put
$$
 d_K(z)=\min_{|v|=1}\frac{|K\cap\{x:(x-z)\cdot v\geq 0\}|}{|K|}.
$$
This is depth for uniform **area**, not for arclength. For each unit normal $n$ there is a unique parallel line bisecting the area of $K$: the cap area is continuous in $(n,w)$ (any line has zero two-dimensional measure) and strictly decreasing in $w$ between the two supporting offsets (any strip strictly inside $K$ has positive area), so uniqueness and compactness make the bisecting offset continuous in $n$. Write $E(K)$ for the set of midpoints of the resulting area-bisecting chords and $B(K)=\operatorname{conv} E(K)$.

To see that $E(K)$ and $B(K)$ are compact for an arbitrary (not necessarily smooth) planar convex body $K$, observe that every area-bisecting line cuts the interior of $K$ (both open half-planes have positive area, so the open chord segment lies inside $\operatorname{int} K$). If bisecting lines converge, every limit of chord endpoints lies on the limiting chord; conversely, any point strictly inside the limiting chord lies in $\operatorname{int} K$, hence contains an open ball inside $K$ and is approximated by points of the moving chords via orthogonal projection. Thus both ordered chord endpoints vary continuously with the direction, without requiring boundary differentiability, making $E(K)$ and its planar convex hull $B(K)$ compact.

The static identification of the bisection envelope with the locus of chord midpoints and its angular tangency/cusp geometry are classical in fixed-body convex geometry (see Fechtor-Pradines [1, Proposition 2.5 and Theorem 1]; for fixed-body envelopes and cores of general $\alpha$-sections, see also Chevallier, Fruchard, and Vîlcu [4]). What is new here is the dynamic nesting of the **convex hull** $B(K(t))$ under Euclidean curve shortening flow and its coupling with the static quarter-depth inequality. The hull in the definition is essential: the midpoint envelope $E(K)$ itself need not be a convex curve.

**Theorem 1.** *Let $K(t)$ ($0 \le t < T$) be the compact convex body bounded by a smooth embedded closed convex plane curve evolving by Euclidean curve shortening flow at inward normal speed equal to its curvature $\kappa$, with extinction point $p$ and extinction time $T$. Then:*
1. *(Dynamic hull nesting)* $p \in B(K(t)) \subseteq B(K(s))$ for all $0 \le s \le t < T$.
2. *(Static quarter-depth inclusion and triangle rigidity)* For every compact planar convex body $K$ with nonempty interior, $B(K) \subseteq \{z : d_K(z) \ge 1/4\}$, and if $K$ is not a triangle then $d_K(z) > 1/4$ for all $z \in B(K)$.
3. *(Sharp extinction depth)* For every smooth embedded closed convex initial curve,
$$
 d_{K(0)}(p) > \frac{1}{4},
$$
*whereas the infimum of $d_{K(0)}(p)$ over all smooth embedded closed convex initial curves equals $1/4$.*

Convex point extinction is the theorem of Gage and Hamilton [2]. Hu [3, Theorem 1.2] proved $d_{K(0)}(p) > 1/16$ and conjectured $d_{K(0)}(p) \ge 1/4$ ([3, Conjecture 1.5], non-strict). Theorem 1 resolves Conjecture 1.5 and establishes strictness $d_{K(0)}(p) > 1/4$ for every smooth initial curve (the equality case in Part 2 belongs solely to triangles in the static lemma); the matching upper bound $\inf d_{K(0)}(p) \le 1/4$ imports the smooth symmetric approximating sequence of Hu [3, Corollary 7.2]. The dynamic part of our proof is strictly Euclidean, while the static part is affine invariant; we never apply a non-similarity to an evolving solution.

## 2. A Static Quarter-Area Inequality

**Lemma 1.** *The midpoint $z$ of any area-bisecting chord of a planar convex body $K$ satisfies $d_K(z) \ge 1/4$, with equality if and only if $K$ is a triangle (and $z$ is the midpoint of a median-like bisector achieving the $1/4$ cap, e.g., parallel to a median in the normalized coordinates below).*

**Proof.** Translate so that $z = 0 \in \operatorname{int} K$. Choose an oriented line through $0$ minimizing the positive half-plane area. Its chord is also centered at $0$: letting $R(\alpha) > 0$ be the continuous radial function of $K$ about the interior point $0$, the area in the angular sector $[\alpha, \alpha+\pi]$ is $A(\alpha) = \tfrac{1}{2}\int_\alpha^{\alpha+\pi} R(\beta)^2\,d\beta$, whose derivative $A'(\alpha) = \tfrac{1}{2}\bigl(R(\alpha+\pi)^2 - R(\alpha)^2\bigr)$ vanishes at every minimizer (no boundary smoothness or uniqueness of minimizers is assumed). If this minimizing line coincides with the original bisector, then $d_K(0) = 1/2 > 1/4$ and we are done.

Otherwise the two half-chord vectors are linearly independent. Apply the invertible affine map sending them to $(1,0)$ and $(0,1)$, choosing the sign of the vertical vector so that the minimal-area cap lies in $\{y \ge 0\}$ and the original bisector lies on the vertical axis $\{x = 0\}$. Area ratios are preserved by all nonsingular affine maps (including reflections). The two chords now have endpoints $(\pm 1, 0)$ and $(0, \pm 1)$. Write $a, b$ for the upper-right ($x\ge 0, y\ge 0$) and upper-left ($x\le 0, y\ge 0$) quadrant areas of $K$, respectively. The inscribed diamond $\operatorname{conv}\{(\pm 1,0),(0,\pm 1)\}$ lies inside $K$, so $a \ge 1/2$ and $b \ge 1/2$.

Take any supporting line to $K$ at $(0,-1)$. It cannot be vertical because $(\pm 1, 0) \in K$ straddle the vertical axis, so it has the form $y = -1 + s x$ with $K \subseteq \{y \ge -1 + s x\}$. Reversing the horizontal coordinate if necessary *before* naming the quadrants, we may assume $s \ge 0$. Then every point $(x,y)$ in the lower-right quadrant $K \cap \{x \ge 0, y \le 0\}$ satisfies $-1 \le y \le 0$. Moreover, the segment joining $(x,y)$ to $(0,1) \in K$ crosses the horizontal axis at $(x/(1-y), 0) \in K$, whence $x/(1-y) \le 1$, i.e., $0 \le x \le 1 - y$. Therefore the lower-right quadrant area $b_-$ satisfies
$$
 b_- \le \int_{-1}^{0} (1 - y)\,dy = \frac{3}{2}.
$$
Since the vertical axis bisects $|K|$, we have $|K| = 2(a + b_-)$, and hence
$$
 4(a + b) - |K| = 4(a + b) - 2(a + b_-) = 2\Bigl(a - \frac{1}{2}\Bigr) + 4\Bigl(b - \frac{1}{2}\Bigr) + 2\Bigl(\frac{3}{2} - b_-\Bigr) \ge 0,
$$
which gives $d_K(0) = (a + b)/|K| \ge 1/4$. $\square$

**Equality and uniform strictness.** Recall the symmetric equal-area containment fact for planar convex bodies: if $A \subseteq B$ are compact convex planar sets of equal positive area, then $A = B$ (any point in $B \setminus A$ together with an interior ball of $A$ spans a convex cone inside $B$ strictly increasing the area).

If equality holds in Lemma 1, then $a = b = 1/2$ and $b_- = 3/2$. Applying equal-area containment *upward* to the upper quadrants (each contains its inscribed diamond triangle of area $1/2$) shows that the upper part of $K$ is exactly the upper half of the diamond; applying equal-area containment *downward* to the lower-right quadrant (which is contained in the trapezoid $\{-1 \le y \le 0,\ 0 \le x \le 1-y\}$ of area $3/2$) shows that the lower-right part fills the full trapezoid. In particular $(2,-1) \in K$, forcing $-1 \ge -1 + 2s$ and hence $s = 0$. Now $K \subseteq \{y \ge -1\}$ globally, so the same segment argument on the left yields $-x \le 1 - y$ for all lower-left points of $K$. By bisection the lower-left quadrant has area $|K|/2 - b = 3/2$, so equal-area containment forces it to fill the left trapezoid as well. Thus $K$ is precisely the triangle with vertices $(0,1), (2,-1), (-2,-1)$, and conversely that triangle achieves equality.

For each fixed unit vector $v$, the condition $|K \cap \{x : (x - z)\cdot v \ge 0\}| \ge \lambda |K|$ defines a closed half-plane in $z$ because the cap area is nonincreasing in $z \cdot v$. Hence every superlevel set $\{z : d_K(z) \ge \lambda\}$ is convex. Taking $\lambda = 1/4$ gives $B(K) = \operatorname{conv} E(K) \subseteq \{z : d_K(z) \ge 1/4\}$. If $K$ is not a triangle (in particular, whenever $\partial K$ is smooth), Lemma 1 gives $d_K(z) > 1/4$ for every $z \in E(K)$. Since cap fractions vary jointly continuously in $(z, v)$ and the unit circle is compact, $d_K$ is continuous; by the compactness of $E(K)$ established in Section 1, $\lambda_* := \min_{z \in E(K)} d_K(z) > 1/4$. By convexity of the superlevel set $\{z : d_K(z) \ge \lambda_*\}$, every $z \in B(K)$ satisfies $d_K(z) \ge \lambda_* > 1/4$.

## 3. Evolution of an Area Bisector Under Curve Shortening

Let $n(\theta) = (\cos\theta, \sin\theta)$ and $u(\theta) = \partial_\theta n(\theta) = (-\sin\theta, \cos\theta)$. For $0 \le t < T$, let $m(\theta, t)$ be the unique signed offset such that the cap $K(t) \cap \{x : x \cdot n(\theta) \ge m(\theta, t)\}$ has area $|K(t)|/2$, and let $r(\theta, t) > 0$ be half the length of the bisecting chord. A tangent line to a smooth convex body is supporting and cannot divide the body into two positive-area regions, so every area-bisecting line intersects $\partial K(t)$ transversely at two points (even if $\kappa$ vanishes somewhere at $t = 0$). By the implicit function theorem (since the offset derivative of cap area equals $-2r \neq 0$), both endpoints and $m(\theta, t), r(\theta, t)$ depend smoothly on $(\theta, t)$ on every compact pre-extinction time interval $[0, T'] \subset [0, T)$. Primes denote differentiation in $\theta$.

As in fixed-body bisection geometry [1], differentiating the constant-area condition in $\theta$ at fixed $t$ gives
$$
 0 = \int_{\text{chord}} (x \cdot u - m')\,d\ell,
$$
so the midpoint and endpoints of the chord are
$$
 z(\theta, t) = m n + m' u, \qquad X_\pm(\theta, t) = z \pm r u.
$$
Half-turn symmetry gives $m(\theta + \pi, t) = -m(\theta, t)$, $r(\theta + \pi, t) = r(\theta, t)$, and $z(\theta + \pi, t) = z(\theta, t)$. Defining $M := m + m''$, we obtain the angular derivatives
$$
 z' = M u, \qquad X'_\pm = \mp r n + (M \pm r') u.
$$
Note that $X'_\pm$ never vanish because $r > 0$, even at cusps of the midpoint envelope where $M = 0$.

Now differentiate the cap area in time $t$ at fixed $\theta$. Let $\Theta(\theta, t) = \int_{\text{arc}} \kappa\,ds$ be the integrated curvature (total turning angle) of the boundary arc of $\partial K(t)$ lying in $x \cdot n \ge m$. For the full closed convex curve $\partial K(t)$, Gauss–Bonnet gives $\frac{d}{dt}|K(t)| = -\int_{\partial K(t)} \kappa\,ds = -2\pi$, so half the total area decreases at rate $-\pi$. On the cap, the curved boundary contributes $-\Theta$ while the moving chord edge (of length $2r$, outward normal $-n$, and outward normal velocity $-m_t$) contributes $-2r m_t$. Equating the two rates gives
$$
 2 r m_t = \pi - \Theta. \tag{1}
$$
To evaluate $\Theta$ without branch ambiguity, note that the outward unit normals at $X_+$ and $X_-$ are positively proportional to
$$
 (M + r') n + r u \qquad \text{and} \qquad (M - r') n - r u,
$$
respectively: they are orthogonal to $X'_\pm$, and by convexity and transversality the vector from either endpoint toward the other lies on the inward side of the boundary, fixing the signs of the $u$-components strictly. Tracing the positively oriented cap arc from $X_-$ to $X_+$, the outward normal passes monotonically through $n$ with total turn strictly between $0$ and $2\pi$. Measuring normal angles relative to $n$, the minus-endpoint normal angle lies in $(-\pi, 0)$ and equals $-\frac{\pi}{2} + \arctan\!\bigl(\frac{M - r'}{r}\bigr)$, while the plus-endpoint normal angle lies in $(0, \pi)$ and equals $\frac{\pi}{2} - \arctan\!\bigl(\frac{M + r'}{r}\bigr)$. Subtracting gives $\Theta = \pi - \arctan\!\bigl(\frac{r' + M}{r}\bigr) + \arctan\!\bigl(\frac{r' - M}{r}\bigr)$, so (1) becomes
$$
 2 r m_t = \arctan\!\left(\frac{r' + M}{r}\right) - \arctan\!\left(\frac{r' - M}{r}\right) = \int_{-1}^{1} \frac{r M\,ds}{r^2 + (r' + s M)^2}.
$$
Dividing by $2r > 0$ yields the exact evolution equation
$$
 m_t = c M, \qquad c(\theta, t) = \frac{1}{2} \int_{-1}^{1} \frac{ds}{r^2 + (r' + s M)^2} > 0. \tag{2}
$$
The integral form holds for all $M \in \mathbb{R}$ (including $M = 0$, where $c = (r^2 + r'^2)^{-1}$) without division by zero, so $c$ is strictly positive and smooth in $(\theta, t)$; it need not be independent of $\theta$.

## 4. Contraction of the Midpoint Convex Hull

Fix a unit vector $v \in S^1$, and set $F(\theta, t) := z(\theta, t) \cdot v$ and $H_v(t) := \max_{\theta \in S^1} F(\theta, t)$. We prove that $H_v(t)$ is nonincreasing on $[0, T)$.

At any fixed time $t \in [0, T)$, a global maximizer $\phi$ of $\theta \mapsto F(\theta, t)$ satisfies
$$
 0 = F'(\phi, t) = M(\phi, t)\bigl(u(\phi) \cdot v\bigr).
$$
There is a potentially exceptional case where $u(\phi) \cdot v = 0$, i.e., $n(\phi) = \pm v$. We prove that this forces the entire midpoint locus to collapse to a single point (hence $M \equiv 0$). If $n(\phi) = -v$, first replace $\phi$ by $\phi + \pi$; by the $\pi$-periodicity $z(\theta + \pi, t) = z(\theta, t)$ (not of $m$), $\phi + \pi$ is still a global maximizer of $F(\cdot, t)$ and now satisfies $n(\phi) = v$. Suppressing $t$ in the notation, define
$$
 q(\theta) := m(\theta) - z(\phi) \cdot n(\theta).
$$
Since $z(\phi) = m(\phi) n(\phi) + m'(\phi) u(\phi)$, both $q(\phi) = 0$ and $q'(\phi) = 0$. Because both $m$ and $z(\phi) \cdot n$ are $\pi$-antiperiodic, both $q(\phi + \pi) = 0$ and $q'(\phi + \pi) = 0$ as well. For every $\theta \in (\phi, \phi + \pi)$, writing $\delta = \theta - \phi \in (0, \pi)$ gives $n(\theta) \cdot v = \cos\delta$ and $u(\theta) \cdot v = -\sin\delta$, whence
$$
 F(\theta) - F(\phi) = q(\theta)\cos\delta - q'(\theta)\sin\delta = -\sin^2\delta \left(\frac{q(\theta)}{\sin\delta}\right)'.
$$
Since $F(\phi)$ is a **global** maximum on $S^1$, the left-hand side is $\le 0$, so $q(\theta)/\sin(\theta - \phi)$ is nondecreasing on the open interval $(\phi, \phi + \pi)$. Because $q$ vanishes to second order at both endpoints while $\sin(\theta - \phi)$ has only simple zeros there, the one-sided limits of $q(\theta)/\sin(\theta - \phi)$ as $\theta \downarrow \phi$ and $\theta \uparrow \phi + \pi$ are both $0$. Therefore $q \equiv 0$ on $(\phi, \phi + \pi)$, and by antiperiodicity on all of $S^1$. Consequently $z(\theta) \equiv z(\phi)$ is constant and $M \equiv 0$ at time $t$.

Thus **every** global maximizer $\phi$ of $F(\cdot, t)$ satisfies $M(\phi, t) = 0$. Differentiating $F = m(n\cdot v) + m'(u\cdot v)$ in time using (2), and twice in $\theta$, yields
$$
 F_t = c M (n \cdot v) + (c M)' (u \cdot v), \qquad F'' = M' (u \cdot v) - M (n \cdot v).
$$
Evaluating at any global maximizer $\phi$ (where $M(\phi, t) = 0$) cancels the terms with $M$ and $c' M$, leaving
$$
 F_t(\phi, t) = c(\phi, t) M'(\phi, t)(u(\phi) \cdot v) = c(\phi, t) F''(\phi, t) \le 0.
$$
This inequality holds at degenerate maximizers ($F'' = 0$) and in the point-envelope case ($F_t = 0$) alike; no regularity of the envelope or differentiability of a maximizing angle branch is needed.

On every compact slab $[0, T'] \subset [0, T)$, $F$ and $F_t$ are smooth on $S^1 \times [0, T']$, so $H_v(t) = \max_\theta F(\theta, t)$ is locally Lipschitz. For any $t \in [0, T')$, let $h_j \downarrow 0$ realize the upper right Dini derivative $D^+ H_v(t) = \limsup_{h \downarrow 0} \frac{H_v(t+h) - H_v(t)}{h}$ and pick maximizers $\theta_j$ of $F(\cdot, t + h_j)$. Passing to a convergent subsequence $\theta_j \to \theta_*$, continuity gives $F(\theta_*, t) = H_v(t)$, so $\theta_*$ is a global maximizer at time $t$. Since $H_v(t + h_j) - H_v(t) \le F(\theta_j, t + h_j) - F(\theta_j, t) = \int_t^{t + h_j} F_t(\theta_j, s)\,ds$, uniform continuity of $F_t$ gives
$$
 D^+ H_v(t) \le F_t(\theta_*, t) \le 0.
$$
Integrating the almost-everywhere derivative of the locally Lipschitz function $H_v$ shows that $H_v(t) \le H_v(s)$ for all $0 \le s \le t < T$. Since this holds for every unit vector $v \in S^1$, the support functions of $B(K(t))$ are nonincreasing in $t$, proving $B(K(t)) \subseteq B(K(s))$ for all $0 \le s \le t < T$.

Finally, $E(K(t)) \subseteq K(t)$ and $K(t) \to \{p\}$ in Hausdorff distance as $t \uparrow T$ by Gage–Hamilton [2]. For any fixed $s \in [0, T)$, choosing midpoints $z_j \in E(K(t_j)) \subseteq B(K(s))$ with $t_j \uparrow T$ gives $z_j \to p$, so compactness of $B(K(s))$ implies $p \in B(K(s))$. Taking $s = 0$ and combining with Part 2 gives $d_{K(0)}(p) > 1/4$ for every smooth embedded closed convex initial curve.

## 5. Sharpness and Scope

In the isosceles triangle with vertices $(-L, 0), (L, 0), (0, 1)$, the vertical chord is an area bisector whose midpoint $(0, 1/2)$ has upper horizontal cap fraction exactly $1/4$; thus Lemma 1 is sharp. For the flow itself, this static computation only shows optimality among triangles and does not locate the extinction point of a smooth flow. The matching upper bound $\inf d_{K(0)}(p) \le 1/4$ over smooth embedded closed convex initial curves is supplied by Hu [3, Corollary 7.2], which constructs smooth symmetric approximations to flat triangles whose extinction points have half-plane depth tending to $1/4$ as $L \to \infty$.

Identity (1) relies on the unweighted Euclidean turning angle $\Theta$ on the cap arc matching half the Gauss–Bonnet total curvature $2\pi$. For general anisotropic or weighted curvature flows, the arc integral is weighted and need not yield equation (2); no quarter-depth bound is asserted for weighted flows.

## References

1. N. Fechtor-Pradines, *Bisection envelopes*, Involve **8** (2015), 307–325, especially Proposition 2.5 and Theorem 1. [DOI](https://doi.org/10.2140/involve.2015.8.307).
2. M. Gage and R. S. Hamilton, *The heat equation shrinking convex plane curves*, J. Differential Geom. **23** (1986), 69–96. [DOI](https://doi.org/10.4310/jdg/1214439902).
3. B. Hu, *Half-Plane Depth of Extinction Points in Convex Planar Curve Flows*, [arXiv:2612.40253v1](https://arxiv.org/html/2612.40253v1) (2026), Theorem 1.2, Conjecture 1.5, and Corollary 7.2.
4. N. Chevallier, A. Fruchard, and C. Vîlcu, *Envelopes of $\alpha$-sections*, [arXiv:1509.02084](https://arxiv.org/abs/1509.02084) (2015).

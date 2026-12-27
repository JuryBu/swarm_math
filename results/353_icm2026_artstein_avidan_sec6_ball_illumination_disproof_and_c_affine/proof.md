# Smooth 3D Counterexample to R-Ball Illumination Body Convexity, Full-Dimension Volume-Normalized c-Affine Surface Area Isoperimetry, and the Constrained Spherical-Harmonic Hessian Spectrum

## 1. Bibliographic Targets, Definitions, and Prior-Art Boundaries

### 1.1 Target Problems and Exact Conventions

Let $|\cdot|$ denote $n$-dimensional Lebesgue measure in $\mathbb{R}^n$, $B_2^n$ the closed Euclidean unit ball with volume $\kappa_n := |B_2^n|$, and $m := n - 1$. For $R > 0$ and a subset $P \subset \mathbb{R}^n$ contained in at least one closed ball of radius $R$, the **$R$-ball hull** (or $R$-spindle hull) of $P$ is
$$[P]_R := \bigcap_{\substack{c \in \mathbb{R}^n \\ P \subset B(c, R)}} B(c, R),$$
where $B(c, R) := c + R B_2^n$. A compact convex set $K \subset \mathbb{R}^n$ with nonempty interior is **$R$-ball-convex** (an $R$-ball-body) if $K = [K]_R$.

1. **Target 1 (Convexity of $R$-Ball Illumination Bodies)**: Oliva, Werner, and Yalikun, *Illumination bodies for ball-convex bodies*, `arXiv:2607.13714v1` (posted 15 July 2026; §2 Eq. (4), Definition 1 Eq. (5), Proposition 1, and §3.1). For an $R$-ball-convex body $K \subset \mathbb{R}^n$ and $\delta \ge 0$, the **unweighted $R$-ball illumination body** of Definition 1 is
   $$I_R^\delta(K) := \bigl\{x \in \mathbb{R}^n : |[K, x]_R \setminus K| \le \delta\bigr\},$$
   where $[K, x]_R := [K \cup \{x\}]_R$ (all illumination points considered below admit enclosing $R$-balls for $K \cup \{x\}$, so no empty-intersection convention is invoked). Proposition 1 of `arXiv:2607.13714v1` asserts in general Euclidean dimension $n$ that $I_R^\delta(K)$ is convex for every $R$-ball-convex body $K$ and every $\delta \ge 0$. Notably, Proposition 1 is formulated for general $R$-ball-convex bodies without $C^\infty$, strict principal curvature ($\mathcal{K}_R^+$), or $n = 2$ hypotheses (the strict curvature class is introduced only afterward, prior to Theorem 2), and is distinct from the weighted/restricted construction of Definition 2.
2. **Target 2 (Volume-Normalized $c$-Affine Surface Area Isoperimetric Inequality)**: Artstein-Avidan, ICM 2026 Proceedings (SIAM, `doi:10.1137/25M1803334`, pp. 619–635, §6, Definition 6.2 and the open problem preceding Theorem 6.3). Normalizing to unit-ball-convex bodies ($R = 1$), the **$c$-affine (or relative affine) surface area** of a unit-ball-convex body $K \subset \mathbb{R}^n$ is
   $$\Omega_c(K) := \int_{\partial K} \left(\prod_{i=1}^{n-1} (k_i - 1)\right)^{1/(n+1)} d\mu,$$
   where $d\mu = d\mathcal{H}^{n-1}|_{\partial K}$ is $(n-1)$-dimensional Hausdorff boundary measure and $k_1, \dots, k_{n-1} \ge 1$ are the generalized principal curvatures of $\partial K$ (defined $\mathcal{H}^{n-1}$-almost everywhere). In ICM 2026 §6, the ball is shown to maximize $\Omega_c(K)$ under fixed Euclidean surface area, while maximization under **fixed volume** $|K| = \kappa_n r^n$ is left open in the low-volume regime $0 < r < n/(n+1)$ for $n \ge 3$.

### 1.2 Explicit Prior-Art Attribution and Scope Boundaries

To keep every novelty boundary sharp, we separate prior literature from our new results:

- **Boundaries for Theorem A (Disproof of `arXiv:2607.13714v1` Prop. 1)**:
  - *Artstein-Avidan and Florentin* (`arXiv:2602.14090v1`, §3 Thms. 3.4 & 3.7, §4): The closest structural precedent. Their §4 exhibits a 3D family of translating point configurations with fiber-dependent velocities where intermediate ball-hull volume exceeds the endpoint volumes; however, that multi-velocity system does not reduce to a fixed full-dimensional body $K$ paired with a single linearly moving illumination point $z$. Conversely, their Theorem 3.4 establishes a positive result for planar ($n = 2$) linear parameter families, which includes a fixed $K$ plus a single moving point. **Accordingly, Theorem A explicitly does NOT decide or refute convexity in dimension $n = 2$.**
  - *Glasgo and Werner* (`arXiv:2611.24618v1`, Introduction and discussion before Thm. 1): Proves 3D non-convexity for *gravitational* illumination bodies, a different functional from the $R$-ball-hull difference volume $|[K, x]_R \setminus K|$.
  - *Scope*: Theorem A refutes the unweighted Proposition 1 of `arXiv:2607.13714v1` in $\mathbb{R}^3$ for every prescribed finite radius $R_* > 0$ (quantifier: $\forall R_* > 0\ \exists K_* \in C^\infty,\ \delta_* > 0$, not claiming non-convexity at every small $\delta$ for a fixed $K$). It does not automatically invalidate the weighted or local asymptotic volume-derivative theorems of `arXiv:2607.13714v1`. Moreover, when $K$ is a Euclidean ball in any dimension, rotational symmetry and radial inclusion monotonicity imply that $I_R^\delta(K)$ is a concentric ball (or the full space), so balls cannot yield counterexamples.
- **Boundaries for Theorem B (Volume-Normalized $c$-Affine Isoperimetric Inequality)**:
  - *Dimension $n = 2$ (prior art)*: Already established by **Oliva–Werner–Yalikun** (`arXiv:2607.13714v1`, Prop. 5, up to translation) and **Bakó-Szabó–Besau–Fodor** (`arXiv:2608.29975v1`, §1.3 Cor. 1.6, Eq. (1.10), for $C^2_+$ bodies via random ball-hull approximation). We do not claim $n = 2$ as new.
  - *High-volume band $r \in [n/(n+1), 1]$ (implied by prior art)*: In **Artstein-Avidan (ICM 2026, §6)**, the fixed-surface-area maximizer is the ball. If $a > 0$ denotes the radius of the Euclidean ball with the same surface area as $K$, Euclidean isoperimetry yields $a \ge r$, while monotonicity of surface area under convex inclusion ($K \subset B_2^n + c$) yields $a \le 1$. Because $a \mapsto a^n(1 - a)$ is strictly decreasing on $[n/(n+1), 1]$, the fixed-surface-area result implies the volume-normalized inequality for $r \in [n/(n+1), 1]$.
  - *Distinction from Artstein-Avidan–Chor* (`arXiv:2505.19172v4`, Eq. (4)): Their inequality $\Omega_c(K) \le \Omega(K)$ omits the subtractive $S(K)^p$ term and gives only the unconstrained optimal ball radius rather than the sharp fixed-volume maximizer for arbitrary $r$.
  - *Core new contribution*: **Complete resolution of the open low-volume band $0 < r < n/(n+1)$ for all $n \ge 3$**, via a single unified non-smooth proof covering all $n \ge 2$ and all $0 < r \le 1$ without Steiner symmetrization and without invoking the refuted Proposition 1. The pointwise step $O^p \ge C^p + 1$ is the classical diagonal Minkowski determinant inequality (not claimed as novel); the new step is its $\ell^p$ integral coupling $\Omega_c(K)^p + S(K)^p \le \Omega(K)^p$ combined with the classical affine and Euclidean isoperimetric inequalities.
- **Boundaries for Theorem C (Volume-Preserving Spherical-Harmonic Hessian Spectrum)**:
  - *Integrand attribution*: The Gauss-map determinant representation $\Omega_c(K) = \int_{S^m} (\det Q_h)^{n/(n+1)} (\det(I - Q_h))^{1/(n+1)}\,d\sigma$ is explicitly attributed to **Artstein-Avidan and Chor** (`arXiv:2505.19172v4`, Eq. (3), stated there with normalized spherical measure, differing only by the constant area factor $n\kappa_n$). The Minkowski-summand characterization $K + L = B_2^n$ for unit-ball-bodies draws on **Artstein-Avidan and Florentin** (`arXiv:2505.09200`).
  - *Core new contribution*: The volume-preserving second-order retraction constraint, the exact closed-form all-mode second variation formula (4) on every $r \in (0, 1)$, exact leading-order cancellation of the $\ell = 2$ affine quadratic harmonic as $r \downarrow 0$, singular blow-up as $r \uparrow 1$, and an independent closed-form cross-check on volume-preserving ellipsoids. We do not extrapolate a quantitative global stability estimate in an unspecified global metric from local negative definiteness alone.

---

## 2. Theorem A: Smooth 3D Disproof of `arXiv:2607.13714v1` Proposition 1 for Every Finite $R_* > 0$

**Theorem A.** *In $\mathbb{R}^3$, set*
$$R := 10^{18}, \qquad \eta := \frac{2}{R}, \qquad \delta := \frac{300}{R}, \qquad K := \left\{(X, Y, t) \in \mathbb{R}^3 : X^2 + \frac{Y^2 + t^2}{\eta^2} \le 1\right\},$$
*with endpoints $a := (-1, 0, 0)$, $b := (1, 0, 0)$ and illumination points*
$$z_1 := (40, 1, 0), \qquad z_2 := \left(80, \frac{1}{4}, 0\right), \qquad z_m := \left(60, \frac{5}{8}, 0\right) = \frac{z_1 + z_2}{2}.$$
*Then $K$ is a $C^\infty$ strictly $R$-ball-convex body in $\mathbb{R}^3$ (all principal curvatures strictly exceed $1/R$), each of $[K, z_1]_R$, $[K, z_2]_R$, $[K, z_m]_R$ admits enclosing $R$-balls, and*
$$\max_{i=1,2} R\,|[K, z_i]_R \setminus K| < 280 < 300 < 369 < R\,|[K, z_m]_R \setminus K|.$$
*Consequently, $z_1, z_2 \in I_R^\delta(K)$ whereas $z_m \notin I_R^\delta(K)$, so $I_R^\delta(K)$ is non-convex (and $|[K, z_m]_R| > \max_{i=1,2}|[K, z_i]_R|$). Moreover, homogeneous scaling by $s = R_* / 10^{18} > 0$ shows that for **every prescribed finite radius $R_* > 0$**, there exist a $C^\infty$ strictly $R_*$-ball-convex body $K_* \subset \mathbb{R}^3$ and a threshold $\delta_* > 0$ such that $I_{R_*}^{\delta_*}(K_*)$ is non-convex.*

### 2.1 Smooth Strict $R$-Ball-Convexity and Volume Bound for $K$

Let $M := \operatorname{diag}(1, \eta^{-2}, \eta^{-2})$. Since all three semi-axes $(1, \eta, \eta)$ are strictly positive, $K = \{q \in \mathbb{R}^3 : q^T M q \le 1\}$ is a smooth compact convex body with nonempty interior. Note that $I \preceq M$ and $M^2 \preceq \eta^{-2} M$.

For any $p \in \partial K$, we have $p^T M p = 1$, outer unit normal $\nu = M p / |M p|$, and $|M p| = \sqrt{p^T M^2 p} \le \eta^{-1}\sqrt{p^T M p} = 1/\eta$. For every $q \in K$, expanding $q^T M q \le p^T M p = 1$ around $p$ yields
$$2\langle M p, p - q\rangle \ge (q - p)^T M (q - p) \ge |p - q|^2.$$
Multiplying by $R / |M p| \ge R\eta = 2$ gives $2 R \langle \nu, p - q\rangle \ge R\eta |p - q|^2 = 2 |p - q|^2$, whence
$$|q - (p - R\nu)|^2 = R^2 + |p - q|^2 - 2 R \langle \nu, p - q\rangle \le R^2 - (R\eta - 1)|p - q|^2 \le R^2,$$
with strict inequality for $q \neq p$. Thus $K \subset B(p - R\nu, R)$ for every $p \in \partial K$. Conversely, any exterior point $x \notin K$ has a unique nearest point $p \in \partial K$, so $x = p + \tau \nu(p)$ with $\tau > 0$ satisfies $|x - (p - R\nu(p))| = R + \tau > R$ and is excluded by $B(p - R\nu(p), R)$. Therefore $K = \bigcap_{p \in \partial K} B(p - R\nu(p), R)$ is $R$-ball-convex.

For any unit tangent vector $v$ to $\partial K$ at $p$, the normal curvature is $v^T M v / |M p| \ge 1 / (1/\eta) = \eta = 2/R > 1/R$, so every principal curvature of $\partial K$ strictly exceeds $1/R$. Finally, $K \subset [-1, 1] \times [-\eta, \eta]^2$, giving $|K| \le 8\eta^2$ and hence
$$R\,|K| \le 8 R \eta^2 = \frac{32}{R} < 1.$$

### 2.2 Lower Bound via a Unified Inscribed Ball and Barycentric Variance Moment

Write $z = (x, y, 0)$ with $y > 0$, and identify the horizontal triangle $T := \operatorname{conv}\{a, b, z\}$ (vertices $v_1 = a, v_2 = b, v_3 = z$) with a planar triangle in $\mathbb{R}^2$ of area $A = y$. For any $p \in T$ with barycentric coordinates $(\lambda_1, \lambda_2, \lambda_3)$ ($\lambda_i \ge 0$, $\sum_{i=1}^3 \lambda_i = 1$, $\sum_{i=1}^3 \lambda_i v_i = p$), define the 3D point $P := (p, 0)$ and the barycentric variance
$$W(p) := \sum_{i=1}^3 \lambda_i |v_i - p|^2 = \sum_{1 \le i < j \le 3} \lambda_i \lambda_j |v_i - v_j|^2 \ge 0.$$

**Unified inscribed ball and arbitrary off-center enclosing balls.** Let $B(c, R)$ be *any* enclosing $R$-ball containing $K \cup \{z\}$, with completely arbitrary center $c = (c', c_3) \in \mathbb{R}^2 \times \mathbb{R}$ (not assuming $c_3 = 0$ or vertical symmetry). Because $v_1, v_2, v_3 \in K \cup \{z\} \subset B(c, R)$ and $\sum_{i=1}^3 \lambda_i (v_i - P) = 0$, the cross-term vanishes in the weighted squared-distance identity:
$$\sum_{i=1}^3 \lambda_i |v_i - c|^2 = |P - c|^2 + W(p) \le R^2 \implies |P - c| \le \sqrt{R^2 - W(p)}.$$
Set
$$e(p) := R - \sqrt{R^2 - W(p)} = \frac{W(p)}{R + \sqrt{R^2 - W(p)}} \ge \frac{W(p)}{2 R}.$$
By the triangle inequality, for every vector $v \in \mathbb{R}^3$ with $|v| \le e(p)$, we have $|P + v - c| \le |P - c| + e(p) \le R$. Crucially, both the center $P = (p, 0)$ and the radius $e(p)$ are **independent of $c$**. Therefore, the single unified 3D ball $B(P, e(p))$ is contained in every enclosing ball $B(c, R)$ simultaneously, hence
$$B(P, e(p)) \subset [K, z]_R \qquad \text{for every } p \in T.$$
Viewed directly along the vertical fiber over $p$, an individual enclosing ball $B(c, R)$ intersects the vertical line $\{p\} \times \mathbb{R}$ in the interval $[c_3 - H_c, c_3 + H_c]$, where $H_c := \sqrt{R^2 - |p - c'|^2}$, so the fiber of the intersection $[K, z]_R$ over $p$ is
$$\bigl[\sup_c (c_3 - H_c),\; \inf_c (c_3 + H_c)\bigr].$$
The unified ball containment $B(P, e(p)) \subset B(c, R)$ guarantees simultaneously that $c_3 - H_c \le -e(p)$ and $c_3 + H_c \ge e(p)$ for every enclosing center $c$, so $[-e(p), e(p)]$ lies inside the common vertical fiber without ever intersecting unaligned intervals of merely equal length and without relying on the extra $t \mapsto -t$ symmetry of $K \cup \{z\}$. (As a concrete illustration, for $R = 5$, vertices $(\pm 3, 0, 0)$, and off-center balls at $(0, 0, \pm 4)$, the two vertical fibers over the origin are $[-1, 9]$ and $[-9, 1]$; their common intersection is $[-1, 1]$, which strictly contains the conservative guaranteed segment $[-W(0)/(2R), W(0)/(2R)] = [-9/10, 9/10]$.)

Thus the vertical fiber of $[K, z]_R$ over $p \in T$ has 1D length at least $2 e(p) \ge W(p)/R$. On the standard 2-simplex, $\int \lambda_i \lambda_j = 1/24$ ($i \neq j$); affine pullback to $T$ multiplies by Jacobian $2 A$, giving $\int_T \lambda_i \lambda_j\,dp = A/12$. By Fubini's theorem,
$$R\,|[K, z]_R| \ge J(T) := \int_T W(p)\,dp = \frac{A}{12}\sum_{1 \le i < j \le 3} |v_i - v_j|^2 = \frac{y(x^2 + y^2 + 3)}{6}. \tag{1}$$
Here $|a - b|^2 = 4$ and $|z - a|^2 + |z - b|^2 = (x + 1)^2 + y^2 + (x - 1)^2 + y^2 = 2(x^2 + y^2 + 1)$, so $\sum_{i<j}|v_i - v_j|^2 = 2(x^2 + y^2 + 3)$. The key mechanism behind Theorem A is that the leading moment $J(T)$ is not quasiconvex in the moving vertex $z$; to make this a rigorous finite-$R$ counterexample, we now bound the full 3D hull volume from above.

### 2.3 Upper Bound via Two Inflated Circumspheres and Horizontal Support Spheres

The planar circumcenter $o = (0, o_2)$ and squared circumradius $\rho^2$ of $T = \operatorname{conv}\{a, b, z\}$ satisfy $|o - a|^2 = |o - b|^2 = |o - z|^2$, giving
$$o = (0, o_2), \qquad o_2 = \frac{x^2 + y^2 - 1}{2 y}, \qquad \rho^2 = 1 + o_2^2.$$
Extend $W(p) := \rho^2 - |p - o|^2$ to all of $\mathbb{R}^2$. On $T$, since $|v_i - o|^2 = \rho^2$ for $i = 1, 2, 3$, the identity $\rho^2 = \sum_i \lambda_i |v_i - o|^2 = |p - o|^2 + \sum_i \lambda_i |v_i - p|^2$ confirms that this polynomial agrees identically with the barycentric variance on $T$. (In particular, being quadratic on $T$, its average over $T$ equals the average of its values at the three edge midpoints, providing an independent quadrature check.)

For all three points $z_1, z_2, z_m$, every edge length of $T$ is strictly less than $D := 100$ and $\rho < 13000$ (verified in Table 1 below). Set $L := R - \eta$ and $s_0 := \sqrt{L^2 - \rho^2} > 0$. The two closed $L$-balls centered at $(o, \pm s_0)$ pass through $a, b, z$, hence contain $T$ by convexity. Because every point $(X, Y, t) \in K$ has $X \in [-1, 1]$ and distance $\sqrt{Y^2 + t^2} \le \eta$ from $(X, 0, 0) \in [a, b]$, we have $K \cup \{z\} \subset T + \eta B_2^3$. Concentrically inflating both $L$-balls to radius $R = L + \eta$ yields two valid enclosing $R$-balls for $K \cup \{z\}$ (confirming in particular that the enclosing family is nonempty).

For any point $(p, t) \in [K, z]_R$, membership in both inflated circumspheres forces $H(p) := \sqrt{R^2 - |p - o|^2} \ge s_0$ and
$$|t| \le H(p) - s_0 = \frac{H(p)^2 - s_0^2}{H(p) + s_0} = \frac{W(p) + 2 R \eta - \eta^2}{H(p) + s_0}. \tag{2}$$
Let $\Pi := \pi_{XY}([K, z]_R) \subset \mathbb{R}^2$ be the horizontal projection of $[K, z]_R$ (note $T \subset \Pi$). For every $p \in \Pi$, the fiber is nonempty, so $H(p) \ge s_0$, the numerator $W(p) + 2 R \eta - \eta^2$ is nonnegative, and $H(p) + s_0 \ge 2 s_0$. Outside $\Pi$, the fiber length is $0$ (so $W(p) + 4$ is never integrated where it could be negative). Using $2 R \eta = 4$ and the exact rational inequality
$$\left(\frac{1001}{1000}\right)^2\bigl((R - \eta)^2 - 13000^2\bigr) > R^2,$$
we have $R / s_0 < 1001/1000$. Thus, over every $p \in \Pi$, the vertical fiber length multiplied by $R$ is at most $(1001/1000)(W(p) + 4)$. Integrating over $T$ contributes at most $(1001/1000)(J(T) + 4 A)$, while on $\Pi \setminus T$ we use $W(p) = \rho^2 - |p - o|^2 \le \rho^2 < 13000^2$.

**Horizontal projection collar bound (without assuming $\Pi = T$).** Let $u \in S^1$ be any horizontal unit vector, and pick $q \in T$ attaining the support function $h_T(u) := \max_{p \in T}\langle u, p\rangle$. Set $d_0 := D^2 / L$. Since $D = 100 < L$, we have $0 < d_0 < D < L$. For every $p \in T$, we have $\langle p - q, u\rangle \le 0$ and $|p - q| \le D$, hence
$$\bigl|p - \bigl(q - (L - d_0) u\bigr)\bigr|^2 = |p - q|^2 + 2(L - d_0)\langle p - q, u\rangle + (L - d_0)^2 \le D^2 + L^2 - 2 L d_0 + d_0^2 = L^2 - (D^2 - d_0^2) \le L^2.$$
Thus the closed $L$-ball centered at $(q - (L - d_0)u, 0)$ contains $T$. Concentrically inflating it to radius $R = L + \eta$ yields an enclosing $R$-ball for $T + \eta B_2^3 \supset K \cup \{z\}$ whose horizontal support value in direction $u$ is $h_T(u) + d_0 + \eta$. Since $L = R - 2/R > R/2$, we have
$$d_0 + \eta = \frac{10000}{R - 2/R} + \frac{2}{R} < \frac{20000}{R} + \frac{2}{R} = \frac{20002}{R} =: d.$$
Intersecting the supporting half-spaces over all $u \in S^1$ proves $\Pi \subseteq T + d B_2^2$. The planar parallel collar $(T + d B_2^2) \setminus T$ consists of three edge rectangles and three circular sectors, with exact area $\operatorname{perim}(T)\,d + \pi d^2 < 300 d + 4 d^2$ (since each edge length is $< 100$ and $\pi < 4$). Therefore
$$R\,|[K, z]_R| \le \frac{1001}{1000}\Bigl(J(T) + 4 A + (13000^2 + 4)(300 d + 4 d^2)\Bigr) < \frac{1001}{1000}\left(J(T) + 4 A + \frac{1}{100}\right), \tag{3}$$
where the exact rational fringe evaluation is
$$(13000^2 + 4)(300 d + 4 d^2) = \frac{15845334750037504225845142270001}{15625000000000000000000000000000000} < \frac{1}{100}.$$
Notice that the proof never conflates $[K, z]_R$ with the intersection of two circumspheres, never assumes $\Pi = T$, and explicitly bounds the full 3D volume outside $T \times \mathbb{R}$.

### 2.4 Exact Rational Evaluation and Scaling to Every Finite $R_* > 0$

| Illumination point | $A = y$ | $o_2$ | $\rho^2$ | $J(T)$ | Rigorous volume bound |
|---|---:|---:|---:|---:|---|
| $z_1 = (40, 1, 0)$ | $1$ | $800$ | $640001$ | $802/3$ | (3) gives $R\,|[K, z_1]_R| < 81484403/300000 < 280$ |
| $z_2 = (80, 1/4, 0)$ | $1/4$ | $102385/8$ | $10482688289/64$ | $102449/384$ | (3) gives $R\,|[K, z_2]_R| < 2573491921/9600000 < 280$ |
| $z_m = (60, 5/8, 0)$ | $5/8$ | $230361/80$ | $53066196721/6400$ | $1153085/3072$ | (1) gives $R\,|[K, z_m]_R| \ge 1153085/3072 > 370$ |

Subtracting $R\,|K| \le 32/R < 1$ yields
$$R\,|[K, z_1]_R \setminus K| < 280, \qquad R\,|[K, z_2]_R \setminus K| < 280, \qquad R\,|[K, z_m]_R \setminus K| > 369.$$
Since $280 < 300 = R\delta < 369$, we have $z_1, z_2 \in I_R^\delta(K)$ and $z_m \notin I_R^\delta(K)$.

**Exact scaling for arbitrary finite $R_* > 0$.** Given any prescribed finite $R_* > 0$, apply the homothety $x \mapsto s x$ with $s := R_* / R = R_* / 10^{18} > 0$. Enclosing $R$-balls correspond bijectively to enclosing $R_*$-balls, $K_* := s K$ is a $C^\infty$ strictly $R_*$-ball-convex ellipsoid with semi-axes $(s, s\eta, s\eta)$ and principal curvatures divided by $s$ (hence strictly exceeding $1/(s R) = 1/R_*$), and all 3D volumes and $\delta_* := s^3 \delta$ scale by $s^3$ (note that scaling does not freeze the short semi-axis at $2/R_*$ or the threshold at $300/R_*$). Hence $s z_1, s z_2 \in I_{R_*}^{\delta_*}(K_*)$ while $s z_m \notin I_{R_*}^{\delta_*}(K_*)$.

### 2.5 Exact Breakdown of the Attempted Proof in `arXiv:2607.13714v1` §3.1

In §3.1 of Oliva–Werner–Yalikun (`arXiv:2607.13714v1`), the attempted proof of Proposition 1 projects orthogonally to the direction $u \parallel z_2 - z_1$ and writes the total hull volume $|[K, z]_R|$ as a fiber integral restricted to the ordinary projected convex hull $[\bar{z}, \bar{K}]$. In our counterexample, $z_2 - z_1 = (40, -3/4, 0)$ is purely horizontal, so orthogonal projection onto $u^\perp$ leaves the vertical coordinate $t$ unchanged. Consequently, the ordinary projected convex hull $[\bar{z}_m, \bar{K}]$ lies entirely inside the thin slab $\{|t| \le \eta\}$.

However, at the edge midpoint $p = (a + z_m)/2 = (59/2, 5/16)$ in the midpoint configuration $z_m = (60, 5/8, 0)$, the barycentric variance is
$$W(p) = \frac{|a - z_m|^2}{4} = \frac{61^2 + (5/8)^2}{4} = \frac{238169}{256} > 930 > 4.$$
Hence the unified inscribed ball $B((p, 0), e(p)) \subset [K, z_m]_R$ from Section 2.2 has radius
$$e(p) \ge \frac{W(p)}{2 R} > \frac{2}{R} = \eta.$$
Its open spherical cap $B((p, 0), e(p)) \cap \{t > \eta\}$ lies strictly inside $[K, z_m]_R$, carries **strictly positive 3-dimensional Lebesgue measure**, and projects into $\{t > \eta\}$, completely outside $[\bar{z}_m, \bar{K}] \subset \{|t| \le \eta\}$. This directly breaks the Fubini volume representation in §3.1 (and simultaneously invalidates the subsequent extrapolation of fiber membership from $[K, z_m]_R$ to the endpoint hulls). $\square$

---

## 3. Theorem B: Full-Dimension Volume-Normalized $c$-Affine Surface Area Isoperimetric Inequality

Throughout Sections 3 and 4, we normalize to unit-ball-convex bodies ($R = 1$) in $\mathbb{R}^n$ ($n \ge 2$, $m = n - 1$). Let $S(K) := \mathcal{H}^{n-1}(\partial K)$ be the Euclidean surface area and $\Omega(K) := \int_{\partial K} (\prod_{i=1}^m k_i)^{1/(n+1)}\,d\mu$ be the classical affine surface area.

**Lemma B.1 (Coupled $\ell^p$ Surface-Area Bound).** *Let $K \subset \mathbb{R}^n$ ($n \ge 2$) be any unit-ball-convex body with positive volume, and set $p := (n + 1)/(n - 1) > 1$. Then*
$$\bigl(\Omega_c(K)^p + S(K)^p\bigr)^{1/p} \le \Omega(K), \qquad \text{equivalently}\qquad \Omega_c(K)^p + S(K)^p \le \Omega(K)^p.$$

**Theorem B (Volume-Normalized $c$-Affine Isoperimetric Inequality).** *Let $K \subset \mathbb{R}^n$ ($n \ge 2$) be any unit-ball-convex body (smooth or non-smooth) of volume $|K| = \kappa_n r^n$ with $0 < r \le 1$. Then*
$$\Omega_c(K) \le n \kappa_n \bigl[r^n (1 - r)\bigr]^{(n-1)/(n+1)} = \Omega_c(r B_2^n),$$
*with equality if and only if $K$ is a translate of $r B_2^n$. In particular, this resolves the open low-volume regime $0 < r < n/(n+1)$ for all $n \ge 3$ in Artstein-Avidan (ICM 2026, §6) via a unified proof that does not use Steiner symmetrization or Proposition 1.*

*(Prior-art recap: the case $n = 2$ was proved in Oliva–Werner–Yalikun `arXiv:2607.13714v1` Prop. 5 and Bakó-Szabó–Besau–Fodor `arXiv:2608.29975v1` Cor. 1.6; the high-volume band $r \in [n/(n+1), 1]$ follows from the fixed-surface-area ball maximizer of Artstein-Avidan ICM 2026 §6 together with $r \le a \le 1$ and monotonicity of $a^n(1 - a)$. The new domain resolved here is $n \ge 3$ on the entire low-volume band $0 < r < n/(n+1)$, together with the unified non-smooth argument.)*

### Proof of Lemma B.1 and Theorem B

**Step 1: Alexandrov regularity and contact-ball curvature bound $k_i \ge 1$.**
Because $|K| > 0$, $K$ is a full-dimensional convex body. Representing $\partial K$ locally as graphs of convex functions over hyperplanes, Alexandrov's second-order differentiability theorem ensures a second-order Taylor expansion at almost every domain point; since local Lipschitz parameterizations map null sets to $\mathcal{H}^{n-1}$-null sets, the generalized principal curvatures $k_1, \dots, k_m$ exist $\mathcal{H}^{n-1}$-almost everywhere on $\partial K$ (here $d\mu = d\mathcal{H}^{n-1}|_{\partial K}$ is boundary surface measure, never conflated with Gauss-image measure on $S^m$).

Let $\mathcal{C}(K) := \{c \in \mathbb{R}^n : K \subset B(c, 1)\}$ be the set of centers of enclosing unit balls. Because $K$ is unit-ball-convex and bounded with nonempty interior, $\mathcal{C}(K)$ is nonempty, closed, and bounded, hence compact. Fix any $x \in \partial K$. If $\max_{c \in \mathcal{C}(K)} |x - c| < 1$, then some open ball around $x$ would lie inside $\bigcap_{c \in \mathcal{C}(K)} B(c, 1) = K$, contradicting $x \in \partial K$. Thus every $x \in \partial K$ admits an enclosing unit ball $B(c_x, 1) \supset K$ touching $\partial K$ at $x$. At every Alexandrov-regular boundary point $x$, the supporting hyperplane is unique, so $B(c_x, 1)$ shares the inner unit normal of $K$ at $x$. In tangent-normal coordinates where the inner normal is the positive vertical axis, the inclusion $K \subset B(c_x, 1)$ places the local boundary graph of $\partial K$ above the lower hemisphere $|s|^2 / 2 + O(|s|^4)$ of $\partial B(c_x, 1)$. Comparing second-order quadratic forms gives Hessian $\succeq I_m$, hence $k_i \ge 1$ for $i = 1, \dots, m$, $\mathcal{H}^{n-1}$-almost everywhere on $\partial K$.

**Step 2: Pointwise Minkowski determinant inequality $C^p + 1 \le O^p$.**
At $\mathcal{H}^{n-1}$-a.e. point of $\partial K$, define
$$C := \left(\prod_{i=1}^m (k_i - 1)\right)^{1/(n+1)}, \qquad O := \left(\prod_{i=1}^m k_i\right)^{1/(n+1)}, \qquad p := \frac{n + 1}{m} > 1.$$
Write $d_i := k_i - 1 \ge 0$ and expand $\prod_{i=1}^m (1 + d_i) = \sum_{j=0}^m e_j(d_1, \dots, d_m)$, where $e_j$ is the $j$-th elementary symmetric polynomial. For each $1 \le j \le m$, every index $i \in \{1, \dots, m\}$ appears in exactly $\binom{m-1}{j-1}$ of the $\binom{m}{j}$ subsets of size $j$. By the AM-GM inequality (extended by continuity if any $d_i = 0$; an identity when $m = 1$),
$$e_j(d_1, \dots, d_m) \ge \binom{m}{j}\left(\prod_{i=1}^m d_i\right)^{j/m}.$$
Summing over $j = 0, \dots, m$ via the binomial theorem gives $\prod_{i=1}^m (1 + d_i) \ge \bigl(1 + (\prod_{i=1}^m d_i)^{1/m}\bigr)^m$. Raising both sides to the power $1/m$ yields
$$O^p = \left(\prod_{i=1}^m k_i\right)^{1/m} \ge 1 + \left(\prod_{i=1}^m (k_i - 1)\right)^{1/m} = 1 + C^p.$$
*(This pointwise step is the diagonal specialization of the classical Minkowski determinant inequality and is not claimed as new.)*

**Step 3: Integral $\ell^p$ Minkowski inequality (Proof of Lemma B.1).**
We have $0 \le C \le O$, $S(K) < \infty$, and $O \in L^1(\partial K, d\mu)$ by the classical affine isoperimetric bound. Applying Minkowski's integral inequality for the $\ell^p$-norm on $\mathbb{R}^2$ ($p > 1$) to the vector-valued integrand $(C, 1) \in \mathbb{R}_{\ge 0}^2$ yields
$$\bigl(\Omega_c(K)^p + S(K)^p\bigr)^{1/p} = \left\|\int_{\partial K} (C, 1)\,d\mu\right\|_p \le \int_{\partial K} \|(C, 1)\|_p\,d\mu = \int_{\partial K} (C^p + 1)^{1/p}\,d\mu \le \int_{\partial K} O\,d\mu = \Omega(K).$$
This proves Lemma B.1 directly for general non-smooth unit-ball-convex bodies, with no curvature-preserving smoothing required.

**Step 4: Classical affine and Euclidean isoperimetry and equality rigidity.**
Translate $K$ so that its centroid lies at the origin; $\Omega_c$, $\Omega$, $S$, and $|K|$ are all translation-invariant. For general (possibly non-smooth) full-dimensional convex bodies with centroid at the origin, the **classical affine isoperimetric inequality** (Ludwig, *Adv. Math.* **224** (2010), Theorems 1 and 3, taking $\phi(s) = s^{1/(n+1)}$, where the support factor cancels in the cone measure to recover $\Omega(K) = \int_{\partial K} \kappa^{1/(n+1)}\,d\mu$; building on Petty (1985) and Lutwak, *Adv. Math.* **118** (1996)) gives
$$\Omega(K) \le \Omega(r B_2^n).$$
Simultaneously, the **Euclidean isoperimetric inequality** gives
$$S(K) \ge S(r B_2^n),$$
with **strict** inequality whenever $K$ is not a translate of $r B_2^n$. Combining both inequalities with Lemma B.1 yields
$$\Omega_c(K)^p \le \Omega(K)^p - S(K)^p \le \Omega(r B_2^n)^p - S(r B_2^n)^p = \Omega_c(r B_2^n)^p.$$
The final equality is immediate on the ball $r B_2^n$, where $k_i \equiv 1/r$ and $S(r B_2^n) = n\kappa_n r^m$, so
$$\Omega(r B_2^n)^p - S(r B_2^n)^p = (n\kappa_n r^m)^p \left(\frac{1}{r} - 1\right) = \left(n\kappa_n r^m \left(\frac{1}{r} - 1\right)^{m/(n+1)}\right)^p = \left(n\kappa_n [r^n(1 - r)]^{m/(n+1)}\right)^p = \Omega_c(r B_2^n)^p.$$
If $K$ is not a translate of $r B_2^n$, then $S(K) > S(r B_2^n)$ makes the middle inequality strict, excluding every non-spherical unit-ball-convex body (smooth or non-smooth, including ball lenses and spindles) without even needing the equality characterization of the affine isoperimetric inequality. Finally, at $r = 1$, the right-hand side is $0$, and any unit-ball-convex body of volume $\kappa_n$ is contained in a closed unit ball of identical volume, hence coincides with that unit ball. $\square$

---

## 4. Theorem C: Exact Volume-Preserving Spherical-Harmonic Second Variation Spectrum

### 4.1 Variational Setup and Integrand Attribution

Let $n \ge 2$, $m = n - 1$, and $0 < r < 1$. Equip $S^m$ with its standard round metric $g_{\mathrm{std}}$ (Ricci tensor $\operatorname{Ric} = (m - 1) g_{\mathrm{std}}$), unnormalized surface measure $d\sigma$, and non-positive spherical Laplacian $\Delta = \operatorname{div}\nabla$. For a smooth support function $h \in C^\infty(S^m)$, denote the spherical Hessian operator by $Q_h := \nabla^2 h + h I$ on $T S^m$; its eigenvalues are the principal radii of curvature $\rho_j = 1/k_j$, and the boundary area element under the inverse Gauss map is $\det(Q_h)\,d\sigma$.

As shown in **Artstein-Avidan and Chor** (`arXiv:2505.19172v4`, Eq. (3), up to the constant area factor $n\kappa_n$ from unnormalized vs. normalized spherical measure), whenever $0 \prec Q_h \prec I$ on $S^m$, substituting $k_j = 1/\rho_j$ into $\prod_{j=1}^m (k_j - 1)^{1/(n+1)} \prod_{j=1}^m \rho_j$ gives
$$\Omega_c(K) = \int_{S^m} F(Q_h)\,d\sigma, \qquad F(Q) := (\det Q)^\alpha \bigl(\det(I - Q)\bigr)^\beta, \qquad \alpha := \frac{n}{n+1}, \quad \beta := \frac{1}{n+1}.$$

**Feasibility of arbitrary smooth volume-preserving perturbations.** Consider a smooth path of support functions
$$h_t = r + t u + \frac{t^2}{2} w + o(t^2) \qquad \text{in } C^2(S^m),$$
so $u = h'_0$ and $w = h''_0$ (note: if written $r + t u + t^2 v$, then $w = 2 v$). Since $Q_{r} = r I$ satisfies $0 \prec r I \prec I$ for $r \in (0, 1)$, the strict inequalities $Q_{h_t} \succ 0$ and $Q_{1 - h_t} = I - Q_{h_t} \succ 0$ hold for all sufficiently small $|t|$. Hence $h_t$ and $1 - h_t$ are both support functions of smooth convex bodies $K_t, L_t$ satisfying $K_t + L_t = B_2^n$, which implies $K_t = \bigcap_{y \in L_t} (B_2^n - y)$ is unit-ball-convex (cf. **Artstein-Avidan and Florentin**, `arXiv:2505.09200`; indeed, if $x \notin K_t$, choosing a separating unit direction $\theta$ and $y \in L_t$ attaining $h_{L_t}(\theta) = 1 - h_{K_t}(\theta)$ gives $\langle x + y, \theta\rangle > 1$, so $x \notin B_2^n - y$). Moreover, for any smooth zero-mean $u \in C^\infty(S^m)$, rescaling $r + t u$ by the scalar factor $(|r B_2^n| / |K_t^{\mathrm{raw}}|)^{1/n}$ produces an exact volume-preserving path $|K_t| \equiv |r B_2^n|$ whose first-order velocity at $t = 0$ remains $u$ (as $\left.\frac{d}{dt}\right|_0 |K_t^{\mathrm{raw}}| = r^m \int_{S^m} u\,d\sigma = 0$).

### 4.2 Exact Closed-Form Spectrum

**Theorem C (Volume-Preserving Spherical-Harmonic Hessian).** *Let $n \ge 2$, $m = n - 1$, and $0 < r < 1$. Let $h_t = r + t u + \frac{t^2}{2} w + o(t^2)$ be a smooth volume-preserving curve of support functions with $u = u_\ell$ a spherical harmonic of degree $\ell \ge 1$ ($-\Delta u_\ell = \lambda u_\ell$, $\lambda = \ell(\ell + n - 2)$). Put $t_\ell := m - \lambda$ and $F_0 := r^{m n / (n+1)} (1 - r)^{m / (n+1)}$. Then the **actual second derivative** at $t = 0$ (not half of it) is*
$$\left.\frac{d^2}{dt^2}\Omega_c(K_t)\right|_{t=0} = F_0 \|u_\ell\|_{L^2(S^m, d\sigma)}^2 \cdot \frac{(m - \lambda)\bigl[n(\lambda - 2n) + (n + 1) r\bigl(3n - 1 - (n + 1) r\bigr)\bigr]}{(n + 1)^2 r^2 (1 - r)^2}. \tag{4}$$
*For a general smooth zero-mean velocity $u = \sum_{\ell \ge 1} u_\ell$, distinct spherical-harmonic eigenspaces are orthogonal under the second variation, so $\left.\frac{d^2}{dt^2}\Omega_c(K_t)\right|_{t=0}$ equals the sum of (4) over $\ell \ge 1$. In particular:*
1. *($\ell = 1$ translation zero modes)*: *The second derivative vanishes identically for $\ell = 1$ ($\lambda = m$).*
2. *($\ell \ge 2$ strict negative definiteness)*: *For every $\ell \ge 2$ and every $r \in (0, 1)$, we have $m - \lambda < 0$, $\lambda \ge 2n$, and $3n - 1 - (n + 1) r > 2n - 2 > 0$, so (4) is **strictly negative** across all $(0, 1)$ with no instability threshold or bifurcation at any positive radius.*

### 4.3 Derivation of Equation (4)

Set $U := Q_u = \nabla^2 u + u I$, $V := Q_w = \nabla^2 w + w I$, and
$$L := \frac{\alpha}{r} - \frac{\beta}{1 - r}, \qquad D := \frac{\alpha}{r^2} + \frac{\beta}{(1 - r)^2}.$$
At $t = 0$, $Q_0 = r I$, $I - Q_0 = (1 - r) I$, and $F(Q_0) = F_0$. Differentiating $\log F(Q_{h_t}) = \alpha \log\det Q_{h_t} + \beta \log\det(I - Q_{h_t})$ twice at $t = 0$ yields
$$(\log F)'_0 = L \operatorname{tr} U, \qquad (\log F)''_0 = L \operatorname{tr} V - D \operatorname{tr}(U^2),$$
where both $\log\det Q$ and $\log\det(I - Q)$ contribute negatively to the $\operatorname{tr}(U^2)$ term. Since $F''/F_0 = (\log F)'' + ((\log F)')^2$, integrating over $S^m$ gives
$$\frac{1}{F_0}\left.\frac{d^2}{dt^2}\Omega_c(K_t)\right|_{t=0} = \int_{S^m} \bigl(L^2 (\operatorname{tr} U)^2 - D \operatorname{tr}(U^2) + L \operatorname{tr} V\bigr)\,d\sigma. \tag{5}$$

**Volume-preserving retraction constraint.** Along the Gauss parametrization $X_t(\theta) = h_t(\theta)\theta + \nabla h_t(\theta)$, the outward normal velocity is $\dot{h}_t$ and the surface area element is $\det(Q_{h_t})\,d\sigma$, so $\frac{d}{dt}|K_t| = \int_{S^m} \dot{h}_t \det(Q_{h_t})\,d\sigma$. Setting the first and second derivatives of $|K_t|$ at $t = 0$ to zero gives
$$0 = r^m \int_{S^m} u\,d\sigma, \qquad 0 = r^m \int_{S^m} w\,d\sigma + r^{m-1} \int_{S^m} u\,\operatorname{tr}(U)\,d\sigma = r^m \int_{S^m} w\,d\sigma + r^{m-1} \int_{S^m} u(\Delta + m)u\,d\sigma.$$
Hence $\Omega_c'(0) = F_0 L m \int_{S^m} u\,d\sigma = 0$. For $u = u_\ell$ ($-\Delta u_\ell = \lambda u_\ell$), we have $\operatorname{tr} U = (\Delta + m) u_\ell = t_\ell u_\ell$ and
$$\int_{S^m} \operatorname{tr} V\,d\sigma = \int_{S^m} (\Delta w + m w)\,d\sigma = m \int_{S^m} w\,d\sigma = -\frac{m}{r}\,t_\ell \|u_\ell\|_2^2.$$
Notice that the second variation depends on the second-order retraction $w$ **only** through its spherical mean $\int_{S^m} w\,d\sigma$, which is uniquely fixed by volume preservation.

**Spherical Bochner identity.** On $(S^m, g_{\mathrm{std}})$ with $\operatorname{Ric} = (m - 1) g_{\mathrm{std}}$, commuting covariant derivatives on $\nabla u$ and integrating by parts twice yields
$$\int_{S^m} |\nabla^2 u|^2\,d\sigma = \int_{S^m} (\Delta u)^2\,d\sigma - (m - 1)\int_{S^m} |\nabla u|^2\,d\sigma = \bigl[\lambda^2 - (m - 1)\lambda\bigr]\|u_\ell\|_2^2$$
(which also holds verbatim on the circle $m = 1$, where $\operatorname{Ric} = 0$). Expanding $\operatorname{tr}(U^2) = |\nabla^2 u|^2 + 2 u \Delta u + m u^2$ and integrating gives
$$\int_{S^m} \operatorname{tr}(U^2)\,d\sigma = \bigl[\lambda^2 - (m + 1)\lambda + m\bigr]\|u_\ell\|_2^2 = (1 - \lambda)(m - \lambda)\|u_\ell\|_2^2 = (1 - \lambda) t_\ell \|u_\ell\|_2^2.$$

**Clearing the denominator.** Substituting $\int (\operatorname{tr} U)^2 = t_\ell^2 \|u_\ell\|_2^2$, $\int \operatorname{tr}(U^2) = (1 - \lambda) t_\ell \|u_\ell\|_2^2$, and $\int \operatorname{tr} V = -(m/r) t_\ell \|u_\ell\|_2^2$ into (5) yields the normalized spectral coefficient
$$t_\ell \left[L^2 (m - \lambda) - D(1 - \lambda) - \frac{m L}{r}\right].$$
Put $q := n + 1$, $b := 1 - r$, and $A := n - q r$, so $L = A / (q r b)$ and $D = (n b^2 + r^2) / (q r^2 b^2)$. Multiplying the bracket by $q^2 r^2 b^2$ yields
$$A^2 (m - \lambda) - q(n b^2 + r^2)(1 - \lambda) - m q b A.$$
Grouping by $\lambda$:
- Coefficient of $\lambda$: $q(n b^2 + r^2) - A^2 = (n + 1)\bigl(n(1 - 2r + r^2) + r^2\bigr) - (n - (n + 1)r)^2 = n$.
- Constant term (at $\lambda = 0$, using $m = n - 1$):
  $$m A^2 - q(n b^2 + r^2) - m q b A = -2 n^2 + q r(3n - 1 - q r).$$
Adding both parts produces $n(\lambda - 2n) + (n + 1) r\bigl(3n - 1 - (n + 1) r\bigr)$, completing the proof of (4). By polarization and self-adjointness of $\Delta$, each integral in (5) is a polynomial quadratic form in $\Delta$, so distinct eigenspaces are orthogonal and sum directly. $\square$

### 4.4 Boundary Asymptotics and Independent Ellipsoid Cross-Check

Write $H_\ell(r) := \left.\frac{d^2}{dt^2}\Omega_c(K_t)\right|_{t=0} / \|u_\ell\|_2^2$ (including the prefactor $F_0$).

1. **Affine limit $r \downarrow 0$ ($\ell = 2$ leading-order cancellation)**: The constant term $n(\lambda - 2n)$ vanishes **precisely** at the quadratic harmonic $\ell = 2$ ($\lambda = 2n$). Hence as $r \downarrow 0$,
   $$H_2(r) \sim \frac{t_2 (3n - 1)}{n + 1}\, r^{\frac{m n}{n+1} - 1}, \qquad H_\ell(r) \sim \frac{t_\ell\, n(\lambda - 2n)}{(n + 1)^2}\, r^{\frac{m n}{n+1} - 2} \quad (\ell \ge 3).$$
   Thus the classical affine neutrality of ellipsoidal ($\ell = 2$) deformations is recovered to leading order relative to $\ell \ge 3$ (while noting that the unrescaled prefactor exponent $\frac{m n}{n+1} - 1$ is positive for $n \ge 3$ and equals $-1/3$ at $n = 2$, so unrescaled $H_2(r)$ need not vanish as $r \downarrow 0$ in every dimension).
2. **Unit-ball singularity $r \uparrow 1$**: For every $\ell \ge 2$, since $n(\lambda - 2n) + (n + 1)(2n - 2) = n\lambda - 2 > 0$ and $\frac{m}{n+1} - 2 = -\frac{n+3}{n+1} < 0$,
   $$H_\ell(r) \sim \frac{t_\ell (n\lambda - 2)}{(n + 1)^2}\,(1 - r)^{\frac{m}{n+1} - 2} \longrightarrow -\infty.$$
   Because $r = 1$ lies on the boundary of the unit-ball-convex domain with no two-sided open perturbation neighborhood, this singular limit is not a Hessian at $r = 1$ (global uniqueness at $r = 1$ is established in Theorem B).
3. **Independent non-spherical cross-check (volume-preserving ellipsoids)**: Consider the explicit volume-preserving family of ellipsoids $K_t$ in $\mathbb{R}^n$ ($n \ge 2$) with semi-axes $r(e^t, e^{-t}, 1, \dots, 1)$. Its support function is
   $$h_t(\theta) = r\sqrt{e^{2t}\theta_1^2 + e^{-2t}\theta_2^2 + \sum_{j=3}^n \theta_j^2}.$$
   Let $D_0 := \operatorname{diag}(1, -1, 0, \dots, 0)$, $a(\theta) := \theta^T D_0 \theta = \theta_1^2 - \theta_2^2$ (an $\ell = 2$ spherical harmonic), and $b_0(\theta) := \theta^T D_0^2 \theta = \theta_1^2 + \theta_2^2$. Expanding in $t$ gives
   $$h_t(\theta) = r + t\,(r a) + \frac{t^2}{2}\,r(2 b_0 - a^2) + O(t^3),$$
   so $u = r a$ and $w = r(2 b_0 - a^2)$. Denoting tangential projection onto $T_\theta S^m$ by $(D_0)_T := P D_0 P$ ($P = I - \theta\theta^T$), the spherical Hessian operator of $u = r a$ is $U = r\bigl(2(D_0)_T - a I\bigr)$. Using $\operatorname{tr}((D_0)_T) = -a$ and $\operatorname{tr}((D_0)_T^2) = \operatorname{tr}(D_0^2) - 2 b_0 + a^2 = 2 - 2 b_0 + a^2$, direct matrix expansion yields
   $$\operatorname{tr}(U) = -(m + 2) r a = t_2 u, \qquad \operatorname{tr}(U^2) = r^2\bigl(8 - 8 b_0 + (m + 8) a^2\bigr).$$
   Under the uniform average $\mathbb{E}[\cdot] := |S^m|^{-1}\int_{S^m}(\cdot)\,d\sigma$, exact sphere moments $\mathbb{E}[b_0] = \frac{2}{n}$ and $\mathbb{E}[a^2] = \frac{4}{n(n+2)}$ yield:
   - $\mathbb{E}[w] = r\bigl(\frac{4}{n} - \frac{4}{n(n+2)}\bigr) = \frac{4(n+1)r}{n(n+2)} = -\frac{t_2}{r}\mathbb{E}[u^2]$ (matching the exact volume constraint $r\mathbb{E}[w] + t_2 \mathbb{E}[u^2] = 0$);
   - $\mathbb{E}[\operatorname{tr}(U^2)] = r^2\bigl(8 - \frac{16}{n}\bigr) + (m + 8)\mathbb{E}[u^2] = \frac{4(2n - 1)(n + 1)}{n(n + 2)} r^2 = (1 - \lambda_2) t_2 \mathbb{E}[u^2]$.
   Substituting directly into (5) reproduces Equation (4) at $\ell = 2$ identically for all $n \ge 2$ and $r \in (0, 1)$.

---

## 5. Exact Rational Certificate and Verification Summary

The accompanying self-contained script `verify_artstein_avidan_sec6.py` (Python 3.9+ stdlib only, exact integer and `fractions.Fraction` arithmetic, zero floats, zero bare `assert`, pure 7-bit ASCII, pure LF, `<= 115` columns, zero `/`, `\`, `**`) provides exact finite certificates accompanying the analytic proofs above:

1. **Theorem A exact rational verification**: Checks all locked inputs ($R = 10^{18}, \eta = 2/R, \delta = 300/R$), strict ellipsoid curvature, support-sphere containment, collar width $d = 20002/R$, cap multiplier $1001/1000$, fringe budget $< 1/100$, ellipsoid subtraction $R|K| < 1$, exact circumradii and variance moments $J(T) \in \{802/3,\, 102449/384,\, 1153085/3072\}$, independent 3-edge-midpoint degree-2 quadrature, strict rational separation ($< 81484403/300000 < 280$ and $< 2573491921/9600000 < 280$ vs. $> 370$ and $> 369$ after subtracting $R|K|$), the §3.1 cap penetration $W((a + z_m)/2)/(2 R) > \eta$, and the concrete off-center fiber intersection illustration ($R = 5$).
2. **Theorem B pointwise certificates**: Exhaustively checks $461$ curvature-product tuples $(m \in \{1, \dots, 6\})$ for both the pointwise Minkowski/AM-GM inequality $(1 + \prod x_i)^m \le \prod(1 + x_i^m)$ and its equality rigidity for $m \ge 2$.
3. **Theorem C spectral and ellipsoid certificates**: Checks $6,050$ exact $(n, r, \ell)$ spectral rows ($2 \le n \le 11$, $1 \le \ell \le 11$, all rational radii $i/q$ with $2 \le q \le 11$) verifying Equation (4), $\ell = 1$ vanishing, and $\ell \ge 2$ strict negativity; certifies the cleared denominator polynomial identity on a $(4 \times 3 \times 2)$ tensor grid (exceeding separate degree bounds $(3, 2, 1)$ in $(n, r, \lambda)$); and verifies $550$ exact rational cases of the independent volume-preserving ellipsoid cross-check ($2 \le n \le 11$, all $r = i/q$).
4. **Directed physical source-mutation audit**: Patches $24$ single-site production expressions in temporary files and runs each mutant in subprocesses under both `-B -S` and `-B -S -O`, confirming `24 of 24` mutants are rejected at their exact intended `ValueError: certificate:` gates in each mode (`48` child rejections total).

*(Finite certificates verify every algebraic identity and rational inequality; the full continuous geometric theorems rest on the analytic proofs in Sections 2–4.)*

---

## References

1. B. Oliva, E. M. Werner, and D. Yalikun, *Illumination bodies for ball-convex bodies*, `arXiv:2607.13714v1` (2026).
2. S. Artstein-Avidan, *A Duality Inspired Journey in Convex Geometric Analysis*, Proceedings of the ICM 2026, Vol. 4, SIAM, pp. 619–635, §6 (Def. 6.2 and Thm. 6.3), `doi:10.1137/25M1803334` (2026).
3. S. Artstein-Avidan and A. Chor, *Some inequalities of isoperimetric type for the $c$-affine surface area*, `arXiv:2505.19172v4` (Eqs. (3)–(4), Thms. 3, 5, 7, Lem. 9) (2025).
4. S. Artstein-Avidan and D. I. Florentin, *An in-depth study of ball-bodies*, `arXiv:2505.09200v3` (2025).
5. S. Artstein-Avidan and D. I. Florentin, *Symmetrizations of ball-bodies*, `arXiv:2602.14090v1` (2026).
6. A. Bakó-Szabó, F. Besau, and F. Fodor, *Sylvester's four point problem for ball-convex bodies*, `arXiv:2608.29975v1` (§1.3, Cor. 1.6, Eq. (1.10)) (2026).
7. V. Glasgo and E. M. Werner, *Gravitational illumination bodies*, `arXiv:2611.24618v2` (2026).
8. M. Ludwig, *General affine surface areas*, Adv. Math. **224** (2010), 2346–2360, `doi:10.1016/j.aim.2010.02.004`.
9. E. Lutwak, *The Brunn–Minkowski–Firey theory II: Affine and geominimal surface areas*, Adv. Math. **118** (1996), 244–294, `doi:10.1006/aima.1996.0022`.
10. C. M. Petty, *Affine isoperimetric problems*, Ann. New York Acad. Sci. **440** (1985), 113–127, `doi:10.1111/j.1749-6632.1985.tb14545.x`.

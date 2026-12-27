# Explicit Strong-Type Extension Beyond the Roos–Seeger Fourth Side on the Quaternionic $(4,2)$-Métivier Group

## Abstract and Statement of Main Results

Let $G = \mathbb{H} \times \mathbb{R}^2 \cong \mathbb{R}^4 \times \mathbb{R}^2$ be the quaternionic $(4,2)$-Métivier group equipped with the skew-symmetric bilinear form
$$B(x, y) = \bigl(x^\top J_1 y,\; x^\top J_2 y\bigr), \qquad J_1 = L_i,\quad J_2 = L_j,$$
where $L_i, L_j \in \mathrm{SO}(4)$ denote left multiplication by the unit quaternions $i$ and $j$ in the standard basis $(1, i, j, k)$. Writing group elements as $X = (x, u), Y = (y, v) \in \mathbb{R}^4 \times \mathbb{R}^2$ with group law $(x, u) \cdot (y, v) = (x + y,\, u + v + B(x, y))$, the horizontal spherical averages at radius $t \in [1, 2]$ and the associated local horizontal spherical maximal operator are defined by
$$A_t f(x, u) = \int_{S^3} f\bigl(x - t\omega,\; u + B(x, x - t\omega)\bigr)\,d\sigma(\omega), \qquad \mathfrak{M}_{\mathrm{loc}} f(X) = \sup_{1 \le t \le 2} |A_t f(X)|,$$
where $\sigma$ is the normalized surface measure on $S^3 \subset \mathbb{R}^4$ (equivalently $y = x - t\omega$ and $v = u + B(x, y)$ since $B(x, x) = 0$).

In the type-set coordinates $(a, b) = (1/p, 1/q) \in [0, 1]^2$, the published strong-type region of Roos–Seeger–Srivastava (*IMRN* 2022, Theorem 1.2(ii)) and Roos–Seeger (`arXiv:2511.11283v2`, §7.3, Theorem 7.5) is the interior of the quadrilateral
$$\operatorname{conv}\bigl\{(0,0),\; V = (10/17,\, 5/17),\; U = (5/8,\, 3/8),\; D = (3/4,\, 3/4)\bigr\},$$
bounded on its fourth side by $11a - 5b \le 5$, while the known necessary region is the triangle
$$\operatorname{conv}\bigl\{(0,0),\; W = (3/5,\, 3/10),\; D = (3/4,\, 3/4)\bigr\}$$
defined by $b \le a$, $6a \le 3 + 2b$, and $a \le 2b$. Problem 7.6 of Roos–Seeger (`arXiv:2511.11283v2`, §7.3) asks to determine the sharp $L^p \to L^q$ boundedness region in higher-dimensional center settings $m \ge 2$, and in particular whether the fourth side $VU$ is sharp.

We establish three results: an all-scale quantitative thick incidence estimate, a completely self-contained explicit strong-type extension strictly crossing the Roos–Seeger fourth side, and a rotation-invariant continuous linear-programming dual certificate ruling out any narrowing of the outer necessary triangle within the six-scale unsheared full-cap box family.

**Theorem 1 (Explicit Strong-Type Extension).** *On the quaternionic $(4,2)$-Métivier group $G = \mathbb{H} \times \mathbb{R}^2$, the local horizontal spherical maximal operator $\mathfrak{M}_{\mathrm{loc}}$ is of strong type $L^p(G) \to L^q(G)$ for every $(1/p, 1/q) = (a, b)$ in the open convex quadrilateral*
$$\mathcal{R}_{\mathrm{new}} := \operatorname{int}\operatorname{conv}\Bigl\{(0,0),\; V = \Bigl(\frac{10}{17}, \frac{5}{17}\Bigr),\; Q = \Bigl(\frac{297}{476}, \frac{177}{476}\Bigr),\; D = \Bigl(\frac{3}{4}, \frac{3}{4}\Bigr)\Bigr\}. \tag{1}$$
*The vertex $Q$ lies on the necessary edge $6a = 3 + 2b$ and satisfies $11 a_Q - 5 b_Q - 5 = 1/238 > 0$. In particular, the explicit interior point*
$$S = \Bigl(\frac{583}{952},\; \frac{991}{2856}\Bigr) = \frac{V + Q + U}{3}$$
*is a certified strong-type exponent pair strictly inside the previously unknown wedge $\operatorname{int}(VUW)$, exceeding the Roos–Seeger fourth side by $11 a_S - 5 b_S - 5 = 1/714 > 0$. The new sufficient fourth side joining $V$ and $Q$ is the line $629a - 289b = 285$ (with $\mathcal{R}_{\mathrm{new}}$ on the $\le$ side), and the newly certified triangle $VQU$ has twice-area $1/32368$, occupying exactly $5/119$ of the area of the unknown wedge $VUW$ (whose twice-area is $1/1360$).*

**Theorem 2 (All-Scale Thick Incidence Lemma).** *Fix a bounded box $\mathcal{B} \subset \mathbb{R}^6$. Let $E, F \subset \mathcal{B}$ be measurable sets with Lebesgue measures $e = |E| > 0$ and $f = |F| > 0$, and let $t : F \to [1, 2]$ be any measurable radius selection. For $X = (x, u) \in F$ and $Y = (y, v) \in E$, define the incidence discrepancy and $\delta$-incidence density*
$$w(X, Y) := \max\bigl\{\bigl||x - y| - t(X)\bigr|,\; |v - u - B(x, y)|\bigr\}, \qquad \eta := \frac{|\{(X, Y) \in F \times E : w(X, Y) \le \delta\}|}{e f}.$$
*Then uniformly over all measurable $E, F \subset \mathcal{B}$, all measurable $t : F \to [1, 2]$, and all $\delta > 0$,*
$$\eta^{75} e^8 f^7 \lesssim \delta^{62}, \tag{2}$$
*where the implicit constant depends only on the fixed box $\mathcal{B}$ and the normalization of $G$.*

**Theorem 3 (Continuous LP Dual Certificate for Six-Scale Unsheared Full-Cap Boxes).** *Within the natural six-scale family of unsheared, termwise-constrained full-cap Knapp-type box tests with fixed radial segment along any unit horizontal direction $n \in S^3$, any orthonormal tangential frame $(v_1, v_2, v_3) \perp n$, and any orthogonal rotation of the center generators $(K_1, K_2)$, every resulting necessary inequality* $(2 + S_0 + B_0)a \le S_0 + (T_0 + B_0)b$ *has nonnegative slack at $W = (3/5, 3/10)$ satisfying*
$$10\bigl(S_0 + (T_0 + B_0)b_W - (2 + S_0 + B_0)a_W\bigr) = 3(T_0 + C_0) - 4 D_0 \ge \frac{1}{2} D_0 \ge 0,$$
*with equality attained at the isotropic configuration $s_i = \beta_l = 2$, $t_i = 0$ ($D_0 = 0$). Consequently, adjoining the entire continuous six-scale unsheared full-cap family to the classical necessary conditions yields zero shrinkage of the outer necessary triangle $\operatorname{conv}\{(0,0), W, D\}$.*

### Exact Scope Boundaries and Prior-Art Attribution

1. **Prior-art credit and logical independence.** The qualitative fact that the fourth side $VU$ is not sharp on the quaternionic $(4,2)$-Métivier group—together with the $5$-point simplex reduction, double-differencing, and dual-frequency kernel decomposition—was first established in the research preprint `hexagon:2612.07118v2` (24 December 2026, pp. 77–85; PDF SHA-256 `300d30a0999ad68a7cf2f84b5396166470839ceb949da23f579251e120ea82e9`; note that this Hexagon preprint identifier is completely distinct from the unrelated `arXiv:2612.07118v2`). That preprint obtains a qualitative strict enlargement by extracting an invariant limiting subspace under saturation of the old fourth side and invoking a discrete-grid incidence characterization (Theorem 7.7, pp. 82–85). By contrast, our main quantitative contributions are: (i) the all-scale thick incidence exponent (2) via the quaternionic short-word Hadamard gain; (ii) the resulting explicit closure vertex $Q$ and interior strong-type point $S$; and (iii) the rotation-invariant continuous LP dual certificate in Theorem 3. Moreover, Section 3 below gives a **completely self-contained proof** of Theorem 1 directly from (2) and the published strong-type region of **Roos–Seeger–Srivastava (*IMRN* 2022, Theorem 1.2(ii))**, without relying logically on the unrefereed Theorem 7.7 of `hexagon:2612.07118v2` (whose discrete-grid route is discussed in Remark 3.1).
2. **Unclosed region and non-claims.** The vertex $Q$ is a boundary vertex of the closure of $\mathcal{R}_{\mathrm{new}}$; we do **not** prove strong-type boundedness at the endpoint $Q$ (the diagonal frequency sum has zero decay at the critical weight $\lambda = 75/238$), nor do we claim that $Q$ or the exponent (2) is optimal. Boundedness or unboundedness at $W = (3/5, 3/10)$ remains open. The closure of the remaining two-dimensional gap between the necessary triangle $\operatorname{conv}\{0, W, D\}$ and the certified region $\overline{\mathcal{R}_{\mathrm{new}}}$ is the triangle $VQW$. The new line $629a - 289b = 285$ is solely a sufficient boundary, not a necessary condition. Finally, Theorem 3 applies strictly to unsheared, termwise-constrained, fixed-radial-segment full-cap boxes; it does not rule out curved tubes, partial spherical caps, sheared or horizontally varying central thicknesses, or multi-center superpositions.

---

## 1. Setup and Quaternionic Algebraic Structure

In the standard orthonormal basis $(1, i, j, k)$ of $\mathbb{H} \cong \mathbb{R}^4$, the matrices of $J_1 = L_i$ and $J_2 = L_j$ are
$$J_1 = \begin{pmatrix} 0 & -1 & 0 & 0 \\ 1 & 0 & 0 & 0 \\ 0 & 0 & 0 & -1 \\ 0 & 0 & 1 & 0 \end{pmatrix}, \qquad J_2 = \begin{pmatrix} 0 & 0 & -1 & 0 \\ 0 & 0 & 0 & 1 \\ 1 & 0 & 0 & 0 \\ 0 & -1 & 0 & 0 \end{pmatrix}.$$
They satisfy the Clifford/quaternionic relations
$$J_1^\top = -J_1,\quad J_2^\top = -J_2,\quad J_1^2 = J_2^2 = -I_4,\quad J_1 J_2 = -J_2 J_1.$$
In particular, $J_3 := J_1 J_2 = L_k$ is also orthogonal and skew-symmetric ($J_3^\top = J_2^\top J_1^\top = J_2 J_1 = -J_1 J_2 = -J_3$, $J_3^2 = -I_4$), and for every $(\lambda_1, \lambda_2) \in \mathbb{R}^2 \setminus \{0\}$ the linear combination $\lambda_1 J_1 + \lambda_2 J_2$ is skew-symmetric with $(\lambda_1 J_1 + \lambda_2 J_2)^\top (\lambda_1 J_1 + \lambda_2 J_2) = (|\lambda|^2) I_4$ (hence rank $4$, verifying the Métivier condition). For any orthogonal matrix $O \in \mathrm{O}(4)$, the conjugates $K_l := O^\top J_l O$ ($l = 1, 2$) preserve all of these identities:
$$K_l^\top = -K_l,\qquad K_l^2 = -I_4,\qquad K_1 K_2 = -K_2 K_1,\qquad (K_1 K_2)^\top = K_2^\top K_1^\top = -K_1 K_2.$$
Moreover, for any orthogonal rotation of the two-dimensional center coordinates, the rotated generators remain anticommuting orthogonal complex structures on $\mathbb{R}^4$.

---

## 2. All-Scale Thick Incidence Lemma (Proof of Theorem 2)

We prove $\eta^{75} e^8 f^7 \lesssim \delta^{62}$. If $\eta = 0$ the inequality is trivial; if $\delta \ge 1/4$, it follows immediately from $\eta \le 1$ and the uniform upper bounds $e, f \le |\mathcal{B}|$. Thus we assume throughout this section that $0 < \delta < 1/4$ and $\eta > 0$.

### 2.1. Five-Point Sampling, Jensen, and the Full Degenerate-Simplex Fubini Ledger

Set $A(X, Y) := \mathbf{1}_{w(X, Y) \le \delta}$ on $F \times E$. Define the fiber incidence fraction and the $5$-point common-neighborhood fraction by
$$h(Y) := \frac{1}{f} \int_F A(X, Y)\,dX, \qquad H(X_0, \dots, X_4) := \frac{1}{e} \int_E \prod_{i=0}^4 A(X_i, Y)\,dY.$$
Note that $dX = dx\,du$ is six-dimensional Lebesgue measure and $t(X)$ depends only on $X$; no regularity of $t$ beyond measurability is needed. By Tonelli's theorem, $e^{-1}\int_E h(Y)\,dY = \eta$, and for five independent uniform samples $X_0, \dots, X_4 \in F$, Tonelli and Jensen's inequality yield
$$\mathbb{E}_{F^5}[H] = \frac{1}{f^5} \int_{F^5} H(X_0, \dots, X_4)\,dX_0 \cdots dX_4 = \frac{1}{e} \int_E h(Y)^5\,dY \ge \Bigl(\frac{1}{e} \int_E h(Y)\,dY\Bigr)^5 = \eta^5.$$

For each $5$-tuple $(X_0, \dots, X_4) \in F^5$, let $d_i := x_i - x_0 \in \mathbb{R}^4$ ($i = 1, 2, 3, 4$) be column vectors, and let $M \in \mathbb{R}^{4 \times 4}$ be the matrix whose $i$-th row is $d_i^\top$. We claim that for every $s > 0$, the total contribution of tuples with $|\det M| \le s$ to $\mathbb{E}_{F^5}[H]$ is bounded by
$$\frac{1}{f^5} \int_{F^5} \mathbf{1}_{|\det M| \le s}\, H(X_0, \dots, X_4)\,dX_0 \cdots dX_4 \le \frac{C s \delta^2}{f},$$
where $C = 24 \cdot 16\pi = 384\pi$ (explicitly retaining only a single factor of $f^{-1}$, not $f^{-4}$).

*Proof of the degenerate-tuple bound.* Fix $X_0$ and reorder the four difference vectors $\{d_1, d_2, d_3, d_4\}$ by greedy maximum orthogonal residual: pick the vector of largest norm first; at step $i \in \{2, 3, 4\}$, among the remaining vectors pick one maximizing its Euclidean distance to the linear span of the previously chosen $i - 1$ vectors (breaking ties by original index). There are at most $4! = 24$ possible permutations. Fixing one ordering and relabeling the chosen sequence as $(1, 2, 3, 4)$, let $\Omega$ denote the measurable event that this ordering is selected. By Tonelli's theorem, the nonnegative contribution of $\Omega \cap \{|\det M| \le s\}$ equals the exact six-fold integral
$$\frac{1}{e f^5} \int_E dY \int_F dX_0 \int_F dX_1 \int_F dX_2 \int_F dX_3 \Bigl[\prod_{i=0}^3 A(X_i, Y)\Bigr] \int_{\mathbb{R}^4} dx_4 \int_{\mathbb{R}^2} du_4\,\mathbf{1}_F(X_4)\,A(X_4, Y)\,\mathbf{1}_{\Omega}\,\mathbf{1}_{|\det M| \le s}.$$
Fix the outer variables $Y, X_0, X_1, X_2, X_3$. Because the pushforward of Lebesgue measure on $F \subset \mathbb{R}^4 \times \mathbb{R}^2$ onto the horizontal coordinates is absolutely continuous with respect to $4$-dimensional Lebesgue measure, the exceptional set where $d_1, d_2, d_3$ are linearly dependent has zero measure. Outside this null set, let $\ell_1, \ell_2, \ell_3 > 0$ be the Gram–Schmidt orthogonal residual lengths of $d_1, d_2, d_3$ in an orthonormal basis $(e_1, e_2, e_3, e_4)$ adapted to $\operatorname{span}(d_1), \operatorname{span}(d_1, d_2), \operatorname{span}(d_1, d_2, d_3)$. On the event $\Omega$, the greedy selection rule at step $i \in \{1, 2, 3\}$ ensures that the orthogonal residual of $d_4$ modulo $\operatorname{span}(d_1, \dots, d_{i-1})$ has length at most $\ell_i$, and hence its coordinate along $e_i$ satisfies $|d_4 \cdot e_i| \le \ell_i$. Simultaneously, $|\det M| = \ell_1 \ell_2 \ell_3 |d_4 \cdot e_4| \le s$ forces $|d_4 \cdot e_4| \le s / (\ell_1 \ell_2 \ell_3)$. Therefore $x_4 = x_0 + d_4$ is confined to an axis-aligned orthotope in the $(e_1, e_2, e_3, e_4)$ basis of $4$-dimensional volume
$$(2\ell_1)(2\ell_2)(2\ell_3) \cdot \frac{2s}{\ell_1 \ell_2 \ell_3} = 16 s,$$
independently of how eccentric the lengths $\ell_1, \ell_2, \ell_3$ may be. Next, for each fixed $x_4$, the incidence condition $A(X_4, Y) = 1$ requires $|u_4 - (v - B(x_4, y))| \le \delta$, confining $u_4$ to a two-dimensional disk of area $\pi \delta^2$ (dropping $\mathbf{1}_F(X_4)$ and the radial condition only enlarges the inner integral). Thus the inner $(x_4, u_4)$ integral is at most $16\pi s \delta^2$. Dropping the outer indicators $\prod_{i=0}^3 A(X_i, Y) \le 1$ and integrating sequentially over $X_3, X_2, X_1, X_0 \in F$ and $Y \in E$ contributes $f^4 e$. Summing over all $24$ permutations yields
$$\frac{24 \cdot 16\pi s \delta^2 \cdot e f^4}{e f^5} = \frac{C s \delta^2}{f},$$
as claimed.

### 2.2. Good Simplex Selection, Horizontal Projection, and Double-Difference Signs

Choose $s := \eta^5 f / (2 C \delta^2)$. Then the remaining tuples with $|\det M| > s$ contribute at least $\eta^5 / 2$ to $\mathbb{E}_{F^5}[H]$. Hence there exists a $5$-tuple $(X_0, \dots, X_4) \in F^5$ such that
$$|\det M| > s = \frac{\eta^5 f}{2 C \delta^2}, \qquad \bigl|E_{\mathrm{com}}\bigr| \ge \frac{1}{4} \eta^5 e,$$
where $E_{\mathrm{com}} := \{Y \in E : w(X_i, Y) \le \delta \text{ for all } i = 0, \dots, 4\}$ (using $1/4$ avoids assuming attainment of a supremum). Define the horizontal projection
$$P := \bigl\{y \in \mathbb{R}^4 : \mathcal{L}^2\bigl(\{v \in \mathbb{R}^2 : (y, v) \in E_{\mathrm{com}}\}\bigr) > 0\bigr\}.$$
Then $P$ is measurable (up to null sets), and for every $y \in P$ the central fiber $\{v : (y, v) \in E_{\mathrm{com}}\}$ is contained in the disk $\{v : |v - u_0 - B(x_0, y)| \le \delta\}$ of area $\pi \delta^2$. By Fubini,
$$|P| \ge \frac{|E_{\mathrm{com}}|}{\pi \delta^2} \gtrsim \eta^5 e \delta^{-2}.$$

Fix a basepoint $y_* \in P$ and let $y \in P$ be arbitrary. By definition of $P$, there exist central coordinates $v, v_* \in \mathbb{R}^2$ such that $(y, v), (y_*, v_*) \in E_{\mathrm{com}}$ (in general $v \ne v_*$, so the central coordinates must be eliminated *before* differencing in $y$). Write $t_i := t(X_i) \in [1, 2]$. Since $||x_i - y| - t_i| \le \delta$ with $t_i \le 2$ and $\delta < 1/4$, the squared-distance residual satisfies $|x_i - y|^2 - t_i^2 = O(\delta)$ for every $i = 0, \dots, 4$. Subtracting the $i = 0$ relation from the $i$-th relation cancels $|y|^2$:
$$(|x_i|^2 - |x_0|^2) - 2(x_i - x_0)^\top y - (t_i^2 - t_0^2) = O(\delta).$$
Subtracting the same identity evaluated at $y_*$ cancels all constants and all $t_i^2$ terms (even though $t_0, \dots, t_4$ may be completely distinct), leaving
$$-2 d_i^\top (y - y_*) = O(\delta) \qquad (i = 1, 2, 3, 4).$$
Similarly, for each center component $l \in \{1, 2\}$, the incidence relation at $(y, v)$ reads $v_l - u_{i,l} - x_i^\top J_l y = O(\delta)$. First subtracting $i = 0$ from $i$ eliminates $v_l$ (which depends on $y$):
$$-(u_{i,l} - u_{0,l}) - d_i^\top J_l y = O(\delta).$$
Next subtracting the corresponding identity at $(y_*, v_*)$ eliminates $u_{i,l} - u_{0,l}$, leaving
$$-d_i^\top J_l (y - y_*) = O(\delta) \qquad (i = 1, 2, 3, 4,\; l = 1, 2).$$
Assembling the four rows $d_i^\top$ into $M$ (note carefully the matrix order $M J_l$, not $J_l M$), we obtain a constant $C_1 > 0$ depending only on $\mathcal{B}$ such that for every $y \in P$,
$$|M(y - y_*)| \le C_1 \delta, \qquad |M J_1(y - y_*)| \le C_1 \delta, \qquad |M J_2(y - y_*)| \le C_1 \delta. \tag{3}$$

Take a singular value decomposition $M = O_1 \operatorname{diag}(\sigma_1, \sigma_2, \sigma_3, \sigma_4) O^\top$ with $O_1, O \in \mathrm{O}(4)$ and $\sigma_i > 0$. Set $r_i := C_1 \delta / \sigma_i$ and $R := \operatorname{diag}(r_1, r_2, r_3, r_4)$. Since $|M(y - y_*)| \le C_1 \delta$ implies $|(R^{-1} O^\top (y - y_*))_i| \le 1$ for all $i$, writing $y = y_* + O R z$ places $P$ inside the orthotope $y_* + O R[-1, 1]^4$ of volume $V_0 := 16 \det R$. Define the occupancy fraction $\phi := |P| / V_0 \in (0, 1]$. From $|\det M| = \prod_{i=1}^4 \sigma_i > s = \eta^5 f / (2 C \delta^2)$ and $|P| \gtrsim \eta^5 e \delta^{-2}$, we obtain
$$V_0 = \frac{16 (C_1 \delta)^4}{|\det M|} \lesssim \frac{\delta^6}{\eta^5 f}, \qquad \phi = \frac{|P|}{V_0} \gtrsim \eta^{10} e f \delta^{-8}. \tag{4}$$

### 2.3. Spherical-Shell Shortest Axis and Quaternionic Short-Word Hadamard Gain

Conjugate $J_1, J_2$ into the right singular basis: $K_l := O^\top J_l O$ and $T_l := R^{-1} K_l R$ ($l = 1, 2$). Under the change of coordinates $y = y_* + O R z$, the image of $P$ is a subset $Z \subset [-1, 1]^4$ of measure $|Z| = 16\phi$ on which the second and third inequalities in (3) read
$$|T_l z| = |R^{-1} O^\top J_l O R z| = (C_1 \delta)^{-1} |M J_l (y - y_*)| \le 1 \qquad (l = 1, 2).$$
If $(T_l)_{ab} = L \ne 0$ is any nonzero entry of $T_l$, then for every fixed choice of the three coordinates $(z_c)_{c \ne b} \in [-1, 1]^3$, the constraint $|(T_l z)_a| \le 1$ restricts $z_b$ to an interval of length at most $2 / |L|$. Integrating over the other three coordinates by Fubini gives $16\phi = |Z| \le 2^3 \cdot (2 / |L|) = 16 / |L|$, so $|(T_l)_{ab}| \le \phi^{-1}$ for every entry. Since the operator norm of a $4 \times 4$ matrix is at most $4$ times its maximum entry magnitude,
$$\|T_l\|_{\mathrm{op}} \le \frac{4}{\phi} \quad (l = 1, 2), \qquad \|T_1 T_2\|_{\mathrm{op}} \le \frac{16}{\phi^2}.$$

Next we prove that the shortest box semi-axis $r_{\min} := \min_{1 \le i \le 4} r_i$ satisfies
$$r_{\min} \lesssim \frac{\delta}{\phi}.$$
Indeed, every $y \in P$ lies in the spherical shell $\bigl||y - x_0| - t_0\bigr| \le \delta$ with $t_0 \ge 1$ and $\delta < 1/4$, so $|y - x_0| \ge 3/4$. Writing $y - x_0 = O w$, at least one coordinate satisfies $|w_i| \ge \frac{1}{2}|w| \ge 3/8$. By the pigeonhole principle, there is a fixed index $i \in \{1, 2, 3, 4\}$ such that the subset $P_i := \{y \in P : |(O^\top(y - x_0))_i| \ge 3/8\}$ has measure $|P_i| \ge |P| / 4 = \phi V_0 / 4$. Fix the three orthogonal coordinates $(w_h)_{h \ne i}$; they lie in intervals of lengths $2 r_h$ (since $y \in y_* + O R[-1, 1]^4$). Because $|w|^2 = \sum_h w_h^2$ lies in the interval $[(t_0 - \delta)^2, (t_0 + \delta)^2]$ of length $4 t_0 \delta \le 8\delta$, the square $w_i^2$ is constrained to an interval of length at most $8\delta$. On the two branches $w_i \ge 3/8$ and $w_i \le -3/8$, the derivative of $w_i \mapsto w_i^2$ has magnitude at least $3/4$, so the $1$-dimensional measure of admissible $w_i$ is at most $2 \cdot \frac{8\delta}{3/4} = \frac{64}{3}\delta$. Integrating over the remaining three coordinates yields
$$\frac{\phi V_0}{4} \le |P_i| \le \frac{64}{3}\delta \prod_{h \ne i} (2 r_h) = \frac{64}{3} \delta \cdot \frac{V_0}{2 r_i},$$
and cancelling $V_0 > 0$ gives $r_{\min} \le r_i \le \frac{128}{3} \frac{\delta}{\phi} \lesssim \delta / \phi$.

Finally, let $v \in \mathbb{R}^4$ be the standard coordinate unit vector corresponding to $r_{\min}$, so that $|R v| = r_{\min}$. Consider the four vectors
$$u_0 := v, \qquad u_1 := K_1^\top v, \qquad u_2 := K_2^\top v, \qquad u_3 := (K_1 K_2)^\top v = K_2^\top K_1^\top v.$$
Because $K_1, K_2 \in \mathrm{O}(4)$ satisfy $K_l^\top = -K_l$, $K_l^2 = -I_4$, and $K_1 K_2 = -K_2 K_1$, each $u_a$ is a unit vector, and each of the six pairwise inner products $u_a^\top u_b$ ($a \ne b$) reduces to $\pm v^\top S v$ with $S \in \{K_1, K_2, K_1 K_2\}$ skew-symmetric, hence $u_a^\top u_b = 0$. Therefore $\{u_0, u_1, u_2, u_3\}$ is an orthonormal basis of $\mathbb{R}^4$.

From $T_l = R^{-1} K_l R$ we have $R K_l^\top = T_l^\top R$ ($l = 1, 2$), and carefully applying the transpose reversal order yields
$$R (K_1 K_2)^\top = R K_2^\top K_1^\top = T_2^\top R K_1^\top = T_2^\top T_1^\top R = (T_1 T_2)^\top R.$$
Consequently, the images of the orthonormal basis $\{u_0, u_1, u_2, u_3\}$ under $R$ satisfy
$$|R u_0| = r_{\min}, \qquad |R u_1| = |T_1^\top R v| \le \frac{4 r_{\min}}{\phi}, \qquad |R u_2| = |T_2^\top R v| \le \frac{4 r_{\min}}{\phi}, \qquad |R u_3| = |(T_1 T_2)^\top R v| \le \frac{16 r_{\min}}{\phi^2}.$$
The crucial point is that the four quaternionic short words have total word length $0 + 1 + 1 + 2 = 4$ (rather than applying the worst-case factor $\phi^{-2}$ to all four axes, which would lose $\phi^{-8}$). Applying Hadamard's determinant inequality to the matrix $R[u_0\; u_1\; u_2\; u_3]$ (whose orthonormal right factor has determinant $\pm 1$) gives
$$\det R \le |R u_0|\,|R u_1|\,|R u_2|\,|R u_3| \lesssim r_{\min}^4 \phi^{-4} \lesssim \delta^4 \phi^{-8}.$$
Multiplying by $16\phi$ gives $|P| = 16\phi \det R \lesssim \delta^4 \phi^{-7}$. Substituting the lower bounds $|P| \gtrsim \eta^5 e \delta^{-2}$ and $\phi \gtrsim \eta^{10} e f \delta^{-8}$ from (4), we obtain
$$\eta^5 e \delta^{-2} \lesssim \delta^4 \bigl(\eta^{10} e f \delta^{-8}\bigr)^{-7} = \delta^{60} \eta^{-70} e^{-7} f^{-7},$$
which rearranges identically to $\eta^{75} e^8 f^7 \lesssim \delta^{62}$, proving (2). $\square$

*Remarks on Theorem 2.*
- At the classical fourth-side critical scale $(e, f, \delta) = (h^{11}, h^5, h^2)$, the exponent ledger gives $62 \cdot 2 - 8 \cdot 11 - 7 \cdot 5 = 124 - 88 - 35 = 1$, producing the explicit power-law decay $\eta \lesssim h^{1/75}$ rather than merely ruling out $\eta = h^{o(1)}$.
- In higher-dimensional quaternionic Métivier groups $(4k, 2)$ with $k \ge 2$, the orbit $\{v, K_1^\top v, K_2^\top v, (K_1 K_2)^\top v\}$ of a single shortest axis spans only a $4$-dimensional subspace of $\mathbb{R}^{4k}$, so this Hadamard argument does not transfer verbatim without further structural input.

---

## 3. Self-Contained Strong-Type Extension (Proof of Theorem 1)

We now deduce Theorem 1 directly from Theorem 2 and the published strong-type estimates of Roos–Seeger–Srivastava (*IMRN* 2022, Theorem 1.2(ii)), completely bypassing unrefereed discrete-grid incidence characterizations.

### 3.1. Dual-Frequency Decomposition and Self-Contained Rank-4 $L^2$ Bound

Fix bounded input and output boxes $\mathcal{B}_{\mathrm{in}}, \mathcal{B}_{\mathrm{out}} \subset \mathbb{R}^6$ such that $(x - t\omega, u + B(x, x - t\omega)) \in \mathcal{B}_{\mathrm{in}}$ whenever $(x, u) \in \mathcal{B}_{\mathrm{out}}$, $t \in [1, 2]$, and $\omega \in S^3$. Choose a smooth compactly supported radial cutoff $\rho \in C_c^\infty((1/2, 5/2))$ satisfying $\rho(r) = 1$ on $[1, 2]$. Writing the squared-radius variable $s := t^2 / 4 \in [1/4, 1]$, we have $ds = \frac{1}{2} r\,dr$, while polar coordinates on $\mathbb{R}^4$ have volume element $r^3\,dr\,d\sigma(\omega)$. Hence for $s = t^2 / 4 \in [1/4, 1]$ and $g \in C_c^\infty(\mathbb{R}^6)$, the spherical average takes the distributional convolution form
$$A_t g(x, u) = c_0 \iint_{\mathbb{R}^4 \times \mathbb{R}^2} g(y, v)\,a(x - y)\,\delta_0\bigl(s - |x - y|^2 / 4\bigr)\,\delta_0\bigl(v - u - B(x, y)\bigr)\,dy\,dv,$$
where $a(z) := \rho(|z|)|z|^{-2} \in C_c^\infty(\mathbb{R}^4 \setminus \{0\})$ and $c_0 > 0$ is a dimensional constant.

Take standard smooth inhomogeneous Littlewood–Paley partitions of unity $\{\psi_j(\lambda)\}_{j \ge 0}$ on $\mathbb{R}^2$ and $\{\chi_k(\tau)\}_{k \ge 0}$ on $\mathbb{R}$, with $\operatorname{supp}\psi_0 \subset \{|\lambda| \le 2\}$, $\operatorname{supp}\psi_j \subset \{2^{j-1} \le |\lambda| \le 2^{j+1}\}$ ($j \ge 1$), and analogously for $\chi_k$. Writing the two Dirac deltas via Fourier inversion in $(\lambda, \tau) \in \mathbb{R}^2 \times \mathbb{R}$ splits $A_t g(x, u) = \sum_{j, k \ge 0} F_{jk}[g](x, u, t^2/4)$, where
$$F_{jk}[g](x, u, s) := c_1 \int_{\mathbb{R}^2} \int_{\mathbb{R}} \psi_j(\lambda)\,\chi_k(\tau)\,e^{i(\tau s + \lambda \cdot u)} \int_{\mathbb{R}^4} a(x - y)\,e^{i(\lambda \cdot B(x, y) - \tau |x - y|^2 / 4)}\,\widehat{g}^{(2)}(y, \lambda)\,dy\,d\tau\,d\lambda,$$
with $\widehat{g}^{(2)}(y, \lambda) = \int_{\mathbb{R}^2} e^{-i\lambda \cdot v} g(y, v)\,dv$ (so that the $(\lambda, \tau)$ phase is $\tau(s - |x - y|^2/4) + \lambda \cdot (u + B(x, y) - v)$, with standard $(2\pi)$ factors absorbed in $c_1$). Set $n := \max(j, k)$, $l := \min(j, k)$, and for measurable $E \subset \mathcal{B}_{\mathrm{in}}$, $F \subset \mathcal{B}_{\mathrm{out}}$, and measurable $t : F \to [1, 2]$, define
$$D_{jk} := \int_F \bigl|F_{jk}[\mathbf{1}_E]\bigl(X, t(X)^2 / 4\bigr)\bigr|\,dX.$$

**Lemma 3.1 (Self-contained dual-frequency $L^2$ estimate).** *For every $g \in L^2(\mathcal{B}_{\mathrm{in}})$ and all integers $j, k \ge 0$,*
$$\bigl\|\sup_{s \in [1/4, 1]} |F_{jk}[g](\cdot, \cdot, s)|\bigr\|_{L^2(\mathcal{B}_{\mathrm{out}})} \lesssim 2^{k - 2n} \|g\|_{L^2(\mathcal{B}_{\mathrm{in}})}.$$
*In particular, by Cauchy–Schwarz on $F$ with $g = \mathbf{1}_E$,*
$$D_{jk} \lesssim 2^{k - 2n} e^{1/2} f^{1/2}. \tag{5}$$

*Proof.* First consider the double low-pass block $j = k = 0$. Its physical kernel $K_{00}(x, u, s; y, v)$ is uniformly bounded on $\mathcal{B}_{\mathrm{out}} \times [1/4, 1] \times \mathcal{B}_{\mathrm{in}}$, so pointwise $|F_{00}[g](X, s)| \lesssim \|g\|_{L^1(\mathcal{B}_{\mathrm{in}})} \lesssim |\mathcal{B}_{\mathrm{in}}|^{1/2} \|g\|_{L^2}$, and integrating over $\mathcal{B}_{\mathrm{out}}$ yields the bound with $2^{0 - 0} = 1$ (avoiding any division by $|\det H|$ near $(\lambda, \tau) = (0, 0)$).

Now assume $n = \max(j, k) \ge 1$. For fixed $(\lambda, \tau) \in \operatorname{supp}(\psi_j \otimes \chi_k)$, expand the horizontal phase:
$$\lambda \cdot B(x, y) - \frac{\tau}{4}|x - y|^2 = -\frac{\tau}{4}|x|^2 - \frac{\tau}{4}|y|^2 + x^\top H y, \qquad H = H(\lambda, \tau) := \lambda_1 J_1 + \lambda_2 J_2 + \frac{\tau}{2} I_4.$$
Because $J_1, J_2$ are skew-symmetric, orthogonal, and anticommuting, every cross term cancels identically:
$$H^\top H = \Bigl(-\lambda_1 J_1 - \lambda_2 J_2 + \frac{\tau}{2} I_4\Bigr)\Bigl(\lambda_1 J_1 + \lambda_2 J_2 + \frac{\tau}{2} I_4\Bigr) = \Bigl(|\lambda|^2 + \frac{\tau^2}{4}\Bigr) I_4.$$
Thus all four singular values of $H$ equal $(|\lambda|^2 + \tau^2/4)^{1/2} \asymp 2^n$, and $|\det H| = (|\lambda|^2 + \tau^2/4)^2 \asymp 2^{4n}$. For any $h \in L^2(\mathbb{R}^4)$, the oscillatory integral operator $(T_H h)(x) := \int_{\mathbb{R}^4} e^{i x^\top H y} h(y)\,dy = \widehat{h}(-H^\top x)$ satisfies by Plancherel and the linear change of variable $\xi = -H^\top x$:
$$\|T_H h\|_{L^2(\mathbb{R}^4)} = (2\pi)^2 |\det H|^{-1/2} \|h\|_{L^2(\mathbb{R}^4)} \lesssim 2^{-2n} \|h\|_{L^2(\mathbb{R}^4)}.$$
Because $a \in C_c^\infty(\mathbb{R}^4)$ has integrable Fourier transform $\widehat{a} \in L^1(\mathbb{R}^4)$, writing $a(x - y) = (2\pi)^{-4} \int_{\mathbb{R}^4} \widehat{a}(\xi) e^{i\xi \cdot x} e^{-i\xi \cdot y}\,d\xi$ and absorbing the unimodular factors $e^{-i\tau|x|^2/4}$, $e^{-i\tau|y|^2/4}$, $e^{\pm i\xi \cdot x}$ into $L^2$-isometries gives, via Minkowski's integral inequality,
$$\Bigl\|\int_{\mathbb{R}^4} a(\cdot - y)\,e^{i(\lambda \cdot B(\cdot, y) - \tau|\cdot - y|^2 / 4)} \widehat{g}^{(2)}(y, \lambda)\,dy\Bigr\|_{L^2_x(\mathbb{R}^4)} \lesssim \|\widehat{a}\|_{L^1} \, 2^{-2n} \|\widehat{g}^{(2)}(\cdot, \lambda)\|_{L^2_y(\mathbb{R}^4)}$$
uniformly in $(\lambda, \tau) \in \operatorname{supp}(\psi_j \otimes \chi_k)$. Denote the inner $x, u$-function at fixed $\tau$ by $G_{jk}(x, u; \tau)$, so that
$$F_{jk}[g](x, u, s) = c_1 \int_{\mathbb{R}} e^{i\tau s} \chi_k(\tau)\, G_{jk}(x, u; \tau)\,d\tau.$$
Taking absolute values inside the $\tau$-integral *before* taking the supremum in $s$ yields
$$\sup_{s \in [1/4, 1]} |F_{jk}[g](x, u, s)| \le |c_1| \int_{\mathbb{R}} |\chi_k(\tau)|\,|G_{jk}(x, u; \tau)|\,d\tau.$$
Applying Minkowski's inequality in $L^2_{x, u}(\mathbb{R}^6)$, followed by Plancherel in the central variable $u \in \mathbb{R}^2$ for each fixed $\tau$, we obtain
$$\bigl\|\sup_{s \in [1/4, 1]} |F_{jk}[g](\cdot, \cdot, s)|\bigr\|_{L^2(\mathbb{R}^6)} \lesssim \int_{\operatorname{supp}\chi_k} 2^{-2n} \|\widehat{g}^{(2)}\|_{L^2_{y, \lambda}}\,d\tau \lesssim 2^{k - 2n} \|g\|_{L^2(\mathbb{R}^6)},$$
since $|\operatorname{supp}\chi_k| \lesssim 2^k$. Restricting to $\mathcal{B}_{\mathrm{out}}$ and applying Cauchy–Schwarz on $F$ with $g = \mathbf{1}_E$ gives (5). $\square$

### 3.2. Off-Diagonal-Lossless Layer-Cake Bound

In physical space, the kernel $K_{jk}(X, s; Y)$ of $F_{jk}$ is the bounded radial amplitude $a(x - y)$ multiplied by the inverse Fourier transforms of $\psi_j$ (in $\mathbb{R}^2$) and $\chi_k$ (in $\mathbb{R}$):
$$|K_{jk}(X, s; Y)| \lesssim_N 2^{2j + k} \bigl(1 + 2^j U\bigr)^{-N} \bigl(1 + 2^k |s - |x - y|^2 / 4|\bigr)^{-N}$$
for every fixed integer $N \ge 1$, where $U := |v - u - B(x, y)|$ and $V := ||x - y| - t|$. Note that every Schwartz seminorm is uniform in $j, k \ge 0$ (including the low-pass indices $0$). On the support of $a(x - y)$ we have $r := |x - y| \in [1/2, 5/2]$ and $t \in [1, 2]$, so
$$\bigl|s - r^2 / 4\bigr| = \frac{(t + r)\,|r - t|}{4} \ge \frac{3}{8} V \ge \frac{1}{4} V.$$
Crucially, letting $l = \min(j, k)$, we have the pointwise elementary lower bound
$$\bigl(1 + 2^j U\bigr)\bigl(1 + 2^k |s - r^2 / 4|\bigr) \ge \max\bigl(1 + 2^l U,\; 1 + 2^l V / 4\bigr) \ge \frac{1}{4}\bigl(1 + 2^l \max(U, V)\bigr) = \frac{1}{4}\bigl(1 + 2^l w(X, Y)\bigr).$$
Notice that the normalization prefactor remains $2^{2j + k}$—only the decay rate drops to $2^l$, with zero hidden off-diagonal loss. Hence for any fixed $N_0 \ge 1$,
$$|K_{jk}(X, t(X)^2 / 4; Y)| \lesssim_{N_0} 2^{2j + k} \bigl(1 + 2^l w(X, Y)\bigr)^{-N_0}.$$

Now rewrite Theorem 2 (which holds for **all** thicknesses $r > 0$) as the uniform tail-distribution bound
$$\mu(r) := \frac{|\{(X, Y) \in F \times E : w(X, Y) \le r\}|}{e f} \lesssim r^{62/75} e^{-8/75} f^{-7/75} \qquad (\forall\, r > 0).$$
Splitting $F \times E$ into the core region $\{w \le 2^{-l}\}$ and dyadic annuli $\{2^{d - l} < w \le 2^{d + 1 - l}\}$ ($d = 0, 1, 2, \dots$), and choosing $N_0 = 2 > 62/75$, we sum:
\begin{align*}
D_{jk} &\le \iint_{F \times E} |K_{jk}(X, t(X)^2 / 4; Y)|\,dY\,dX \\
&\lesssim 2^{2j + k} e f \Bigl[\mu(2^{-l}) + \sum_{d=0}^{\infty} 2^{-N_0 d}\,\mu(2^{d + 1 - l})\Bigr] \\
&\lesssim 2^{2j + k} e f \cdot 2^{-(62/75) l} e^{-8/75} f^{-7/75} \Bigl(1 + \sum_{d=0}^{\infty} 2^{-d(N_0 - 62/75)}\Bigr) \\
&\lesssim 2^{2j + k - (62/75) l} e^{67/75} f^{68/75}. \tag{6}
\end{align*}
Observe that (6) controls the **absolute value** of each dual-frequency block and requires no phase cancellation or wave-packet assumptions.

### 3.3. Geometric Mixing, Cone Summation, and Identification with $A_t$

For $\lambda \in [0, 1]$, take the geometric mean $D_{jk} \le (5)^{1-\lambda} (6)^\lambda$:
$$D_{jk} \lesssim 2^{(1-\lambda)(k - 2n) + \lambda(2j + k - \frac{62}{75} l)} e^{a_\lambda} f^{1 - b_\lambda},$$
where
$$a_\lambda := \frac{1 - \lambda}{2} + \frac{67}{75}\lambda = \frac{1}{2} + \frac{59}{150}\lambda, \qquad 1 - b_\lambda := \frac{1 - \lambda}{2} + \frac{68}{75}\lambda = \frac{1}{2} + \frac{61}{150}\lambda, \qquad b_\lambda = \frac{1}{2} - \frac{61}{150}\lambda.$$
We examine the two cones $j \ge k$ and $k \ge j$ separately (avoiding any conditional rearrangement):
- **Cone $j \ge k$:** Write $j = k + u$ with $k \ge 0, u \ge 0$ (so $n = k + u$, $l = k$). The exponent of $2$ equals
  $$(1 - \lambda)(-k - 2u) + \lambda\Bigl(\frac{163}{75} k + 2u\Bigr) = \Bigl(-1 + \frac{238}{75}\lambda\Bigr) k + (-2 + 4\lambda) u.$$
- **Cone $k \ge j$:** Write $k = j + v$ with $j \ge 0, v \ge 0$ (so $n = j + v$, $l = j$). The exponent of $2$ equals
  $$(1 - \lambda)(-j - v) + \lambda\Bigl(\frac{163}{75} j + v\Bigr) = \Bigl(-1 + \frac{238}{75}\lambda\Bigr) j + (-1 + 2\lambda) v.$$

For every $0 \le \lambda < 75/238$ (which automatically implies $\lambda < 1/2$), all three coefficients $-1 + \frac{238}{75}\lambda$, $-2 + 4\lambda$, and $-1 + 2\lambda$ are strictly negative. Thus the double geometric series $\sum_{j, k \ge 0} D_{jk}$ converges absolutely (including the zero-frequency blocks):
$$\sum_{j, k \ge 0} D_{jk} \lesssim_\lambda e^{a_\lambda} f^{1 - b_\lambda} \qquad \Bigl(0 \le \lambda < \frac{75}{238}\Bigr).$$
At the critical threshold $\lambda = 75/238$, the diagonal coefficient vanishes, so no convergence is claimed at the limiting point
$$Q = \lim_{\lambda \uparrow 75/238} (a_\lambda, b_\lambda) = \Bigl(\frac{1}{2} + \frac{59}{476},\; \frac{1}{2} - \frac{61}{476}\Bigr) = \Bigl(\frac{297}{476},\; \frac{177}{476}\Bigr).$$

**Identification with the true spherical average $A_t$.** Let $t : F \to [1, 2]$ be any measurable radius selection taking only **finitely many values** $\{t_1, \dots, t_m\} \subset [1, 2]$. For any smooth $g \in C_c^\infty(\mathcal{B}_{\mathrm{in}})$, Fourier inversion recovers $A_{t(X)} g(X) = \sum_{j, k \ge 0} F_{jk}[g](X, t(X)^2 / 4)$ pointwise. Choose a sequence $g_\nu \in C_c^\infty(\widetilde{\mathcal{B}}_{\mathrm{in}})$ (supported in a fixed slightly enlarged bounded box) converging to $\mathbf{1}_E$ in $L^2$. On the frequency side, Lemma 3.1 applied to $g_\nu - \mathbf{1}_E$ yields
$$\sum_{j, k \ge 0} \int_F \bigl|F_{jk}[g_\nu - \mathbf{1}_E](X, t(X)^2 / 4)\bigr|\,dX \lesssim f^{1/2} \|g_\nu - \mathbf{1}_E\|_{L^2} \sum_{j, k \ge 0} 2^{k - 2\max(j, k)} \longrightarrow 0$$
as $\nu \to \infty$ (note that $\sum_{j, k \ge 0} 2^{k - 2\max(j,k)} < \infty$ directly!). On the physical side, each fixed-radius average $A_{t_r}$ is an average of measure-preserving group translations and therefore an $L^2$-contraction; hence
$$\int_F |A_{t(X)}(g_\nu - \mathbf{1}_E)(X)|\,dX = \sum_{r=1}^m \int_{F_r} |A_{t_r}(g_\nu - \mathbf{1}_E)(X)|\,dX \le \sum_{r=1}^m |F_r|^{1/2} \|g_\nu - \mathbf{1}_E\|_{L^2} \le \sqrt{m}\, f^{1/2} \|g_\nu - \mathbf{1}_E\|_{L^2} \longrightarrow 0$$
where $F_r := \{X \in F : t(X) = t_r\}$ (the rate of approximation may depend on $m$, while the limiting constant does not). We never invoke $L^2$-contraction for an arbitrary uncountably-valued measurable choice $t(X)$. Passing to $\nu \to \infty$ proves the restricted bilinear estimate
$$\int_F A_{t(X)} \mathbf{1}_E(X)\,dX \le \sum_{j, k \ge 0} D_{jk} \lesssim_\lambda e^{a_\lambda} f^{1 - b_\lambda} \qquad \Bigl(0 \le \lambda < \frac{75}{238}\Bigr), \tag{7}$$
uniformly over all measurable $E \subset \mathcal{B}_{\mathrm{in}}$, $F \subset \mathcal{B}_{\mathrm{out}}$, and all finite-valued measurable $t : F \to [1, 2]$.

### 3.4. Strong-Type Boundedness on $\mathcal{R}_{\mathrm{new}}$ via Finite-Box Layer-Cake Interpolation and Group Tiling

We now upgrade (7) to full strong-type boundedness on $\mathcal{R}_{\mathrm{new}} = \operatorname{int}\operatorname{conv}\{(0,0), V, Q, D\}$ without invoking any external discrete incidence theorem.

**Step 1 (Convex hull of positive bilinear rectangle bounds).** Fix the bounded boxes $\mathcal{B}_{\mathrm{in}}, \mathcal{B}_{\mathrm{out}}$ and any finite-valued measurable choice $t : \mathcal{B}_{\mathrm{out}} \to [1, 2]$. Define the positive bilinear form
$$\Lambda_t(f, g) := \int_{\mathcal{B}_{\mathrm{out}}} g(X)\, A_{t(X)} f(X)\,dX.$$
For every $\lambda \in [0, 75/238)$, inequality (7) yields the rectangle bound $\Lambda_t(\mathbf{1}_A, \mathbf{1}_B) \le C_\lambda |A|^{a_\lambda} |B|^{1 - b_\lambda}$ for all measurable $A \subset \mathcal{B}_{\mathrm{in}}$, $B \subset \mathcal{B}_{\mathrm{out}}$, uniformly in $t$. On the other hand, by the published theorem of **Roos–Seeger–Srivastava (*IMRN* 2022, Theorem 1.2(ii))** (see also Roos–Seeger, `arXiv:2511.11283v2`, Theorem 7.5), $\mathfrak{M}_{\mathrm{loc}}$ is of strong type $L^p(G) \to L^q(G)$ for every $(a, b) \in \operatorname{int}\operatorname{conv}\{0, V, U, D\}$; by Hölder's inequality this yields the same rectangle bound $\Lambda_t(\mathbf{1}_A, \mathbf{1}_B) \le C_{a, b} |A|^a |B|^{1 - b}$ uniformly in $t$. Taking weighted geometric means of finitely many such bounds for the *same* form $\Lambda_t$ shows that whenever $z_* = (a_*, b_*)$ belongs to the convex hull of finitely many points drawn from $\operatorname{int}\operatorname{conv}\{0, V, U, D\} \cup \{(a_\lambda, b_\lambda) : 0 \le \lambda < 75/238\}$, there exists $C_{z_*}$ independent of $t$ such that
$$\Lambda_t(\mathbf{1}_A, \mathbf{1}_B) \le C_{z_*} |A|^{a_*} |B|^{1 - b_*} \qquad (\forall\, A \subset \mathcal{B}_{\mathrm{in}},\; B \subset \mathcal{B}_{\mathrm{out}}).$$

**Step 2 (Interior perturbation without assuming $Q$ as an endpoint).** Let $z = (a, b) \in \mathcal{R}_{\mathrm{new}}$ be any interior point (so $0 < a < 1$, $0 < b \le a < 1$). Since $\mathcal{R}_{\mathrm{new}}$ is open, pick $\varepsilon > 0$ small enough that $z' := (a + \varepsilon, b - \varepsilon)$ still lies in $\mathcal{R}_{\mathrm{new}}$. Choose a small nondegenerate triangle $\Delta \subset \mathcal{R}_{\mathrm{new}}$ containing $z'$ in its interior. Because points in $\operatorname{int}\operatorname{conv}\{0, V, U, D\}$ approximate $0, V, U, D$ arbitrarily closely and $(a_\lambda, b_\lambda) \to Q$ as $\lambda \uparrow 75/238$, each vertex of $\Delta$ can be approximated arbitrarily closely by a finite convex combination of accessible points from Step 1; strict containment of $z'$ in the interior of a triangle is stable under small vertex perturbations. Hence $z'$ lies in the convex hull of finitely many accessible points (never using the uncertified boundary point $Q$ itself), giving a uniform constant $C$ such that
$$\Lambda_t(\mathbf{1}_A, \mathbf{1}_B) \le C |A|^{a + \varepsilon} |B|^{1 - b + \varepsilon} \qquad (\forall\, A \subset \mathcal{B}_{\mathrm{in}},\; B \subset \mathcal{B}_{\mathrm{out}}).$$

**Step 3 (Two-variable layer-cake Tonelli interpolation on finite boxes).** Let $p := 1/a$, $q := 1/b$, and $q' := 1/(1 - b)$ (the conjugate exponent to $q$). Let $f \ge 0$ on $\mathcal{B}_{\mathrm{in}}$ with $\|f\|_{L^p} = 1$, and $g \ge 0$ on $\mathcal{B}_{\mathrm{out}}$ with $\|g\|_{L^{q'}} = 1$. By the layer-cake representation $f = \int_0^\infty \mathbf{1}_{\{f > \alpha\}}\,d\alpha$, $g = \int_0^\infty \mathbf{1}_{\{g > \beta\}}\,d\beta$, positivity of $\Lambda_t$, and Tonelli's theorem,
$$\Lambda_t(f, g) = \int_0^\infty \int_0^\infty \Lambda_t\bigl(\mathbf{1}_{\{f > \alpha\}},\, \mathbf{1}_{\{g > \beta\}}\bigr)\,d\alpha\,d\beta \le C \Bigl(\int_0^\infty |\{f > \alpha\}|^{a + \varepsilon}\,d\alpha\Bigr)\Bigl(\int_0^\infty |\{g > \beta\}|^{1 - b + \varepsilon}\,d\beta\Bigr).$$
By Chebyshev's inequality and the finite box measure, $|\{f > \alpha\}| \le \min(|\mathcal{B}_{\mathrm{in}}|, \alpha^{-p})$. Because $p(a + \varepsilon) = 1 + p\varepsilon > 1$, the first integral is uniformly bounded:
$$\int_0^\infty |\{f > \alpha\}|^{a + \varepsilon}\,d\alpha \le |\mathcal{B}_{\mathrm{in}}|^{a + \varepsilon} + \int_1^\infty \alpha^{-(1 + p\varepsilon)}\,d\alpha = |\mathcal{B}_{\mathrm{in}}|^{a + \varepsilon} + \frac{1}{p\varepsilon} < \infty.$$
Identically, $|\{g > \beta\}| \le \min(|\mathcal{B}_{\mathrm{out}}|, \beta^{-q'})$ and $q'(1 - b + \varepsilon) = 1 + q'\varepsilon > 1$, so the second integral is bounded by $|\mathcal{B}_{\mathrm{out}}|^{1 - b + \varepsilon} + 1/(q'\varepsilon) < \infty$. By homogeneity,
$$|\Lambda_t(f, g)| \le C_z \|f\|_{L^p(\mathcal{B}_{\mathrm{in}})} \|g\|_{L^{q'}(\mathcal{B}_{\mathrm{out}})},$$
uniformly over all finite-valued measurable $t : \mathcal{B}_{\mathrm{out}} \to [1, 2]$. By duality, $\|\sup_{r \in \mathcal{F}} A_r f\|_{L^q(\mathcal{B}_{\mathrm{out}})} \le C_z \|f\|_{L^p(\mathcal{B}_{\mathrm{in}})}$ for every finite subset $\mathcal{F} \subset [1, 2]$ and every $f \ge 0$, with $C_z$ independent of $\mathcal{F}$.

**Step 4 (Passage to full supremum, global group tiling, and measurable inputs).** For any nonnegative $f \in C_c(\mathbb{R}^6)$, the map $t \mapsto A_t f(X)$ is continuous on $[1, 2]$ for every $X$; taking an increasing sequence of finite dense grids $\mathcal{F}_N \subset [1, 2]$ and applying monotone convergence gives the localized full maximal bound
$$\|\mathfrak{M}_{\mathrm{loc}} f\|_{L^q(\mathcal{B}_{\mathrm{out}})} \le C_z \|f\|_{L^p(\mathcal{B}_{\mathrm{in}})} \qquad (\forall\, f \in C_c(\mathbb{R}^6),\; f \ge 0).$$
To globalize from $\mathcal{B}_{\mathrm{out}}$ to all of $G$: let $Q_0 = [0, 1)^4 \times [0, 1)^2$ be the unit cube. Under left translation by $(k, m) \in \mathbb{Z}^4 \times \mathbb{Z}^2$, the group action $(k, m) \cdot (x, u) = (x + k,\, u + m + B(k, x))$ has unit Jacobian and tiles $G$ disjointly: for each $k \in \mathbb{Z}^4$, the horizontal slab $(k + [0, 1)^4) \times \mathbb{R}^2$ is tiled disjointly by the sheared cubes $(k, m) \cdot Q_0$ as $m$ ranges over $\mathbb{Z}^2$ (because $B(k, x)$ depends only on $x$ and shifts each central fiber rigidly). Left-invariance of $\mathfrak{M}_{\mathrm{loc}}$ transfers the localized estimate to every tile $Q_{k, m} := (k, m) \cdot Q_0$ with companion enlarged input box $\widetilde{Q}_{k, m} := (k, m) \cdot \widetilde{Q}_0$. The family $\{\widetilde{Q}_{k, m}\}_{(k, m) \in \mathbb{Z}^6}$ has uniformly bounded overlap: a point $(y, v) \in \widetilde{Q}_{k, m}$ restricts $k \in \mathbb{Z}^4$ to $O(1)$ horizontal neighbors of $y$, and for each such $k$, $v - B(k, y - k)$ restricts $m \in \mathbb{Z}^2$ to $O(1)$ central neighbors. Since $z \in \mathcal{R}_{\mathrm{new}}$ satisfies $b \le a$, i.e. $q \ge p$, the embedding $\ell^p(\mathbb{Z}^6) \hookrightarrow \ell^q(\mathbb{Z}^6)$ gives
$$\|\mathfrak{M}_{\mathrm{loc}} f\|_{L^q(G)} = \Bigl(\sum_{k, m} \|\mathfrak{M}_{\mathrm{loc}} f\|_{L^q(Q_{k, m})}^q\Bigr)^{1/q} \le C_z \Bigl(\sum_{k, m} \|f\|_{L^p(\widetilde{Q}_{k, m})}^p\Bigr)^{1/p} \lesssim_z \|f\|_{L^p(G)}.$$
By density of $C_c(G)$ in $L^p(G)$, $\mathfrak{M}_{\mathrm{loc}}$ extends uniquely to a bounded sublinear operator $L^p(G) \to L^q(G)$. Moreover, if one insists on evaluating the pointwise supremum over all $t \in [1, 2]$ on an arbitrary nonnegative measurable representative $f \in L^p(G)$, choose for any $\varepsilon > 0$ open sets $O_j \supset \{f > 2^j\}$ ($j \in \mathbb{Z}$) such that $\sum_{j \in \mathbb{Z}} 2^{jp} |O_j| \lesssim_p \|f\|_{L^p}^p + \varepsilon$. The majorant $F_\varepsilon := 2 \sup_{j \in \mathbb{Z}} 2^j \mathbf{1}_{O_j}$ satisfies $f \le F_\varepsilon$ everywhere, $\|F_\varepsilon\|_{L^p}^p \lesssim_p \|f\|_{L^p}^p + \varepsilon$, and $F_\varepsilon$ is lower semicontinuous, hence the pointwise increasing limit of nonnegative functions $\varphi_N \in C_c(G)$. By positivity of $A_t$ and monotone convergence, $\mathfrak{M}_{\mathrm{loc}} f \le \mathfrak{M}_{\mathrm{loc}} F_\varepsilon = \lim_{N \to \infty} \mathfrak{M}_{\mathrm{loc}} \varphi_N$ (valid equally in the outer-measure sense), yielding $\|\mathfrak{M}_{\mathrm{loc}} f\|_{L^q} \lesssim_z (\|f\|_{L^p}^p + \varepsilon)^{1/p}$; letting $\varepsilon \downarrow 0$ and using $|A_t f| \le A_t |f|$ for general signed/complex inputs finishes the proof of strong-type boundedness on $\mathcal{R}_{\mathrm{new}}$.

### 3.5. Exact Geometry of $\mathcal{R}_{\mathrm{new}}$ and Remark on Discrete Incidence

Direct rational arithmetic verifies the geometric claims in Theorem 1:
- $Q = (297/476, 177/476)$ satisfies $6 a_Q - 2 b_Q = (1782 - 354)/476 = 1428/476 = 3$ (lying on the necessary edge $6a = 3 + 2b$ strictly between $W = (3/5, 3/10)$ and $U = (5/8, 3/8)$ since $3/5 < 297/476 < 5/8$), and exceeds the Roos–Seeger fourth side by $11 a_Q - 5 b_Q - 5 = (3267 - 885 - 2380)/476 = 2/476 = 1/238 > 0$.
- The line through $V = (10/17, 5/17)$ and $Q = (297/476, 177/476)$ is $629a - 289b = 285$: at $V$, $(6290 - 1445)/17 = 4845/17 = 285$; at $Q$, $(186813 - 51153)/476 = 135660/476 = 285$; at the origin $0 < 285$; at $W$, $629(3/5) - 289(3/10) = 2907/10 > 285$.
- The centroid $S = (V + Q + U)/3 = (583/952, 991/2856)$ lies strictly inside $\triangle VQU \subset \mathcal{R}_{\mathrm{new}}$, hence is a genuine strong-type point with fourth-side excess $11 a_S - 5 b_S - 5 = 1/714 > 0$.
- Twice the area of $\triangle VQU$ is $|\det(Q - V,\; U - V)| = 1/32368$, while twice the area of the unknown wedge $\triangle VUW$ is $|\det(W - V,\; U - V)| = 1/1360$; their exact ratio is $1360 / 32368 = 5/119$.

**Remark 3.1 (Discrete-grid incidence route and prior-art attribution).** Inequality (7) also connects directly to the discrete-grid framework of `hexagon:2612.07118v2` (24 December 2026, Theorem 7.7, pp. 82–85). Given input and output $\sigma$-grid sets $\mathcal{P}, \mathcal{Q}$ with incidence count $I$, taking $E$ to be the union of $C\sigma$-balls around $\mathcal{P}$ and $F$ the union of disjoint $(\sigma/4)$-balls around $\mathcal{Q}$ (each endowed with its center's chosen radius), every incidence supplies a spherical cap of measure $\gtrsim \sigma^3$ with uniformly $O(1)$ multiplicity (fixing an output point and direction restricts the horizontal input grid point to an $O(\sigma)$-ball and hence the central grid point to $O(1)$ choices). Applying (7) then yields
$$\sigma^9 I \lesssim_\lambda (\sigma^6 \#\mathcal{P})^{a_\lambda} (\sigma^6 \#\mathcal{Q})^{1 - b_\lambda},$$
which places every $(a_\lambda, b_\lambda)$, and by closure $Q$, in all defining half-planes of the normalized incidence set $\mathcal{K}$ of `hexagon:2612.07118v2` (p. 82). While this confirms complete consistency with that formulation, Sections 3.1–3.4 above eliminate any logical dependence on the unrefereed Theorem 7.7. We explicitly retain full attribution to `hexagon:2612.07118v2` (pp. 77–85) for the qualitative discovery that the fourth side is not sharp on $(4,2)$ and for introducing the simplex/double-difference/dual-frequency framework.

---

## 4. Rotation-Invariant Continuous LP Dual Certificate for Six-Scale Unsheared Full-Cap Boxes (Proof of Theorem 3)

We clearly separate the model test family from the true operator $\mathfrak{M}_{\mathrm{loc}}$. Consider the natural six-scale family of **unsheared, full-cap, termwise-constrained** Knapp-type tests passing through the origin: fix a horizontal unit radial direction $n \in S^3$, choose $t(x) = |x|$ on the output set, require the output set to include a radial segment of length $\asymp 1$ along $n$ ($x_0 \asymp 1$), impose zero horizontal-central shear, and demand termwise smallness so that the **entire** tangential input cap lies inside the input box $E$.

Parametrize the small scale by $h \in (0, 1)$. Let the input box $E$ have radial semi-axis $h^2$, three orthonormal tangential semi-axes $h^{s_i}$ with $1 \le s_i \le 2$ ($i = 1, 2, 3$), and two central semi-axes $h^{\beta_l}$ with $0 \le \beta_l \le 2$ ($l = 1, 2$). The upper bound $\beta_l \le 2$ is forced in this model because the radial segment along $n$ has nonzero skew-symmetric coupling with the tangential space while the narrowest input axis has exponent $2$. Write the deficits relative to $2$:
$$d_0 := 0, \qquad d_i := 2 - s_i \in [0, 1] \quad (i = 1, 2, 3), \qquad c_l := 2 - \beta_l \in [0, 2] \quad (l = 1, 2),$$
$$D_0 := \sum_{i=1}^3 d_i, \qquad C_0 := c_1 + c_2, \qquad S_0 := \sum_{i=1}^3 s_i = 6 - D_0, \qquad B_0 := \beta_1 + \beta_2 = 4 - C_0.$$

### 4.1. Coordinate LP in the Standard Quaternionic Frame

First align $(n, v_1, v_2, v_3) = (1, i, j, k)$ with the standard basis and label indices $0, 1, 2, 3$ so that $J_1, J_2$ are signed permutations with nonzero entry in row $i$ at column $i \oplus 1$ and $i \oplus 2$, respectively (bitwise XOR on $\{0, 1, 2, 3\}$). Let the horizontal output box $F$ have tangential semi-axes $h^{t_i}$ ($i = 1, 2, 3$, with radial exponent $t_0 = 0$) and central semi-axes $h^{\beta_l}$. In the sphere equation $2 x \cdot y = |y|^2$, since $s_i \ge 1$ gives $|y'|^2 = O(h^2)$ and $x_0 \asymp 1$, the near-origin branch solves implicitly for $|y_0| \lesssim h^2$ with uniformly bounded cap Jacobian provided the linear terms satisfy $t_i + s_i \ge 2$ (i.e. $t_i \ge d_i$). In the central forms $x^\top J_l y$, termwise smallness $O(h^{\beta_l})$ requires $t_i + s_{i \oplus l} \ge \beta_l$ for all $i \in \{0, 1, 2, 3\}$, which for $i = 0$ ($t_0 = 0, s_0 = 2$) forces $c_l \ge d_l$ and for $i \in \{1, 2, 3\}$ forces $t_i \ge d_{i \oplus l} - c_l$. Thus the exact coordinate linear program for valid full-cap exponents is
$$c_1 \ge d_1,\qquad c_2 \ge d_2,\qquad t_i \ge \max\bigl(d_i,\; d_{i \oplus 1} - c_1,\; d_{i \oplus 2} - c_2\bigr) \quad (i = 1, 2, 3). \tag{8}$$
Conversely, taking $t_i$ equal to this maximum (increasing $t_i$ only shrinks the output volume and weakens the test) suffices to include the entire tangential cap after harmless constant-factor rescalings. Setting $T_0 := \sum_{i=1}^3 t_i$, the input volume, output volume, and spherical cap measure scale as $h^{2 + S_0 + B_0}$, $h^{T_0 + B_0}$, and $h^{S_0}$, respectively, yielding the necessary condition
$$(2 + S_0 + B_0) a \le S_0 + (T_0 + B_0) b. \tag{9}$$
Evaluating the slack of (9) at $W = (3/5, 3/10)$ and multiplying by $10$ gives
$$10\bigl(S_0 + (T_0 + B_0)\tfrac{3}{10} - (2 + S_0 + B_0)\tfrac{3}{5}\bigr) = 4 S_0 + 3 T_0 - 3 B_0 - 12 = 3(T_0 + C_0) - 4 D_0.$$

### 4.2. Coordinate- and Rotation-Invariant Dual Certificate

Now let $(n, v_1, v_2, v_3)$ be an **arbitrary** orthonormal basis of $\mathbb{R}^4$ and let $(K_1, K_2)$ be any orthogonal rotation of the center generators $(J_1, J_2)$ (still anticommuting orthogonal complex structures on $\mathbb{R}^4$). We do **not** assume that the input and output sets are diagonalized in the same basis. Let $T_0 \ge 0$ denote the exponent of the $4$-dimensional horizontal volume of the admissible output set (any smaller output set only increases $T_0$). Define
$$r := \max_{1 \le i \le 3} d_i, \qquad L := T_0 + C_0.$$
We prove the two universal, coordinate-free algebraic inequalities
$$L \ge 2 D_0 - r, \qquad L \ge 3 r. \tag{10}$$

*Proof of (10).* For every $x$ in the horizontal output set, termwise smallness over the entire tangential input cap requires $|x \cdot v_i| \lesssim h^{2 - s_i} = h^{d_i}$ (from the sphere equation) and $|x \cdot K_l v_i| \lesssim h^{\beta_l - s_i} = h^{d_i - c_l}$ (from the central forms), for all $i \in \{1, 2, 3\}$ and $l \in \{1, 2\}$. Thus the horizontal output set lies inside the intersection of the slabs
$$|x \cdot v_i| \lesssim h^{d_i}, \qquad |x \cdot K_l v_i| \lesssim h^{d_i - c_l} \qquad (i = 1, 2, 3;\; l = 1, 2).$$

1. **Proof of $L \ge 2 D_0 - r$ via Binet–Cauchy rank-$2$ matching.** The three slabs $|x \cdot v_i| \lesssim h^{d_i}$ are pairwise orthogonal, while the fourth orthogonal direction $n$ has length $O(1)$; hence the $4$-dimensional horizontal volume is at most $O(h^{d_1 + d_2 + d_3}) = O(h^{D_0})$, giving $T_0 \ge D_0$. Next, consider the $2 \times 3$ matrix $A$ with entries $A_{l i} := n^\top K_l v_i$ ($l \in \{1, 2\}$, $i \in \{1, 2, 3\}$). Since $K_1, K_2$ are skew-symmetric, $K_1^\top n$ and $K_2^\top n$ are orthogonal to $n$ and therefore lie entirely in $\operatorname{span}(v_1, v_2, v_3)$; moreover they are orthonormal because $K_1, K_2$ are orthogonal and anticommuting. Consequently $A A^\top = I_2$. By the Cauchy–Binet formula, the sum of squares of the three $2 \times 2$ minors of $A$ equals $\det(A A^\top) = 1$. Hence at least one $2 \times 2$ minor has absolute value $\ge 1/\sqrt{3}$, and therefore at least one of its two permutation products has magnitude $\ge 1/(2\sqrt{3})$. Since every entry satisfies $|A_{li}| \le 1$, both matched entries individually satisfy $|A_{1, i_1}| \ge 1/(2\sqrt{3})$ and $|A_{2, i_2}| \ge 1/(2\sqrt{3})$ for two **distinct** indices $i_1 \ne i_2 \in \{1, 2, 3\}$. Evaluating the central constraints $|x \cdot K_l v_i| \lesssim h^{d_i - c_l}$ on the radial segment $x = \rho n$ ($\rho \asymp 1$) forces $h^0 \lesssim h^{d_{i_1} - c_1}$ and $h^0 \lesssim h^{d_{i_2} - c_2}$, i.e., $c_1 \ge d_{i_1}$ and $c_2 \ge d_{i_2}$ (if the basis or exponents vary with $h$, pass to a subsequence selecting one of the finitely many index pairs $(i_1, i_2)$ and taking cluster points; the constant $1/(2\sqrt{3})$ is completely uniform in $h$). Because $i_1 \ne i_2$,
   $$C_0 = c_1 + c_2 \ge d_{i_1} + d_{i_2} \ge D_0 - r.$$
   Adding $T_0 \ge D_0$ gives $L = T_0 + C_0 \ge 2 D_0 - r$.

2. **Proof of $L \ge 3r$ via the $4$-dimensional orthonormal slab bound.** Pick an index $i_* \in \{1, 2, 3\}$ attaining $d_{i_*} = r$, and set $v := v_{i_*}$. In the **full four-dimensional space $\mathbb{R}^4$** (not by projecting into the $3$-dimensional tangent space), the three unit vectors $v, K_1 v, K_2 v$ are pairwise orthonormal (since $K_l^\top = -K_l$, $K_l^2 = -I_4$, and $K_1 K_2 = -K_2 K_1$). Complete them to an orthonormal basis $(v, K_1 v, K_2 v, w_4)$ of $\mathbb{R}^4$. Along the first three orthonormal directions, the horizontal output set is confined to slabs of widths $O(h^r)$, $O(h^{r - c_1})$, and $O(h^{r - c_2})$ respectively (even if an exponent $r - c_l$ is negative, the slab bound remains a valid upper bound on the $O(1)$ box), while along $w_4$ the width is $O(1)$. Since orthogonal changes of coordinates preserve Lebesgue measure, the $4$-dimensional horizontal volume is at most $O(h^{r + (r - c_1) + (r - c_2)}) = O(h^{3r - C_0})$. Therefore $T_0 \ge 3r - C_0$, i.e., $L = T_0 + C_0 \ge 3r$.

**Dual combination and exact slack.** Combining the two inequalities in (10) with nonnegative dual weights $(3/4, 1/4)$ eliminates $r$ identically:
$$L \ge \frac{3}{4}(2 D_0 - r) + \frac{1}{4}(3 r) = \frac{3}{2} D_0.$$
Substituting into the $10$-fold slack at $W = (3/5, 3/10)$ yields
$$3 L - 4 D_0 \ge \frac{9}{2} D_0 - 4 D_0 = \frac{1}{2} D_0 \ge 0,$$
with equality attained when $d_i = c_l = t_i = 0$ ($s_i = \beta_l = 2$, $t_i = 0$). Because every legitimate necessary inequality (9) is a closed half-space containing the known closure vertices $(0,0)$ and $D = (3/4, 3/4)$ as well as $W = (3/5, 3/10)$, convexity implies that adjoining the entire continuous family (9) leaves the necessary outer triangle $\operatorname{conv}\{(0,0), W, D\}$ completely unchanged. $\square$

### 4.3. Worked Complex-Plane Example and Model Boundaries

As an explicit illustration of (8)–(9), consider the complex-plane input scaling $(s_0, s_1, s_2, s_3) = (2, 2, 3/2, 3/2)$, i.e. $(d_1, d_2, d_3) = (0, 1/2, 1/2)$. The narrowest feasible central scales permitted by $c_1 \ge d_1 = 0$ and $c_2 \ge d_2 = 1/2$ are $(\beta_1, \beta_2) = (2, 3/2)$, i.e. $(c_1, c_2) = (0, 1/2)$ (shrinking $\beta_2$ to $2$ violates $c_2 \ge d_2$ by omitting the radial-$J_2$ coupling term). Equation (8) then gives the widest admissible output scales $(t_1, t_2, t_3) = (0, 1/2, 1/2)$, so $S_0 = 5$, $B_0 = 7/2$, $T_0 = 1$. Multiplying (9) by $2$ yields $21a \le 10 + 9b$, whose slack at $W = (3/5, 3/10)$ is $10 + \frac{27}{10} - \frac{63}{5} = \frac{1}{10} > 0$.

**Exact scope of the obstruction.** Theorem 3 certifies only that no unsheared, fixed-radial-segment, termwise-constrained full-cap box test can narrow $\operatorname{conv}\{0, W, D\}$. It is **not** a converse theorem reducing arbitrary Knapp-type constructions to these slabs: curved tubes, partial spherical caps, sheared or horizontally varying central scales, and multi-center superpositions remain outside the scope of Theorem 3. Closing the remaining triangle $VQW$ requires either a stronger analytic estimate than (2) or a genuine counterexample outside the unsheared full-cap model.

---

## 5. Exact Symbolic Verification and Scope of Computation

The companion script `verify_roos_seeger_quaternion_42.py` (Python 3.9+ standard library only; exact integer and `fractions.Fraction` arithmetic; zero floating-point operations, zero bare `assert` statements, pure 7-bit ASCII and LF) independently verifies:
1. the quaternionic orthogonality and skew-symmetry relations of $\{I_4, J_1, J_2, J_1 J_2\}$;
2. the exact rank-$4$ phase Gram identity $(2H)^\top(2H) = (4\lambda_1^2 + 4\lambda_2^2 + \tau^2) I_4$ and the exact double-difference signs $-2 d_i^\top (y - y_*)$ and $-d_i^\top J_l (y - y_*)$;
3. the thick-incidence exponent ledger from (4) and word lengths $(0, 1, 1, 2)$ to $\eta^{75} e^8 f^7 \lesssim \delta^{62}$;
4. the continuous LP dual weights $(3/4, 1/4)$, the $W$-slack $D_0/2$, the permutation matching inequality, supplemental grid checks of (8), and the complex-plane example $21a \le 10 + 9b$;
5. the two-cone mixing exponents at $\lambda = 75/238$, the coordinates of $Q$, $S$, the new facet $629a - 289b = 285$, fourth-side excesses $1/238$ and $1/714$, and the exact area ratio $5/119$; and
6. $17/17$ single-point physical source mutations executed in both normal (`-B -S`) and optimized (`-B -S -O`) modes, each rejected at its designated `ValueError: CHECK:<tag>` gate.

The supplemental finite-grid checks do not replace the continuous analytic proofs in Sections 2–4; all measure-theoretic, Fourier-analytic, interpolation, and continuous LP statements are established analytically above.

---

*(Background on spherical maximal functions on two-step nilpotent and Métivier groups appears in Müller–Seeger [4] and Ryu–Seeger [5].)*

## References

1. J. Roos and A. Seeger, *Problems on spherical maximal functions*, `arXiv:2511.11283v2` (2026), §7.3, Theorem 7.5 and Problem 7.6.
2. J. Roos, A. Seeger, and R. Srivastava, *Lebesgue space estimates for spherical maximal functions on Heisenberg groups*, Int. Math. Res. Not. IMRN **2022**, no. 24, 19222–19257, DOI `10.1093/imrn/rnab246` (`arXiv:2103.09734`).
3. J. Roos and A. Seeger (sponsors; prepared by GPT Astra 6.3 Pro, `no-human-author-claimed`), *Solutions to problems on spherical maximal functions*, HexagonMath preprint `hexagon:2612.07118v2` (published `2026-12-24T10:23:28Z`), Problem 7.6 / Theorem 7.6 (pp. 77–81) and Problem 7.7 / Theorem 7.7 (pp. 82–85), PDF SHA-256 `300d30a0999ad68a7cf2f84b5396166470839ceb949da23f579251e120ea82e9` (distinct from the unrelated `arXiv:2612.07118v2`); companion Lean 4 formalization at `https://github.com/roos-j/lean-spherical` (`LeanSpherical/Auto/Problems/P7_6_MetivierGroups.lean`, commit `2be7246d13`, `2026-12-24T08:03:09Z`).
4. D. Müller and A. Seeger, *Singular spherical maximal operators on a class of two step nilpotent Lie groups*, Israel J. Math. **141** (2004), 315–340, DOI `10.1007/BF02772226` (`arXiv:math/0307042`).
5. J. Ryu and A. Seeger, *Spherical maximal functions on two step nilpotent Lie groups*, Adv. Math. **453** (2024), Paper No. 109846, 40 pp., DOI `10.1016/j.aim.2024.109846` (`arXiv:2309.07725v2`).

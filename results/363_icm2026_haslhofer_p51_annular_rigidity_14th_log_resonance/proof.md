# Cylindrical-End Self-Shrinkers: All-Dimensional One-Sided Annular Comparison, 14th-Order Forced Logarithmic Resonance, and 4th-Order Tilted-Cylinder Obstruction

## Abstract

Problem 5.1 of Robert Haslhofer's ICM 2026 Invited Lecture (*Proceedings of the ICM 2026*, SIAM, Volume 4: Invited Lectures (Sections 5–8), pp. 160–178, `10.1137/25M1803383`; originating in Tom Ilmanen's Lecture Notes, printed p. 37 / PDF p. 39) asks whether every complete, smoothly embedded self-shrinker in $\mathbb{R}^3$ possessing an asymptotically cylindrical end must be a round cylinder. We establish four rigorous results covering one-sided exterior annuli in all dimensions, $C^{14}$-compactifiable ends in $\mathbb{R}^3$, formal whole-cylinder tilted-axis deformations, and exact linear connection/Carleman identities:

1. **Theorem 1 (All-Dimensional One-Sided Exterior Annular Comparison and Rigidity)**: For arbitrary $d, k \ge 1$, let $(Y, r_0 q(Y, \omega)\omega) \in \mathbb{R}^k \times \mathbb{R}^{d+1}$ ($r_0 = \sqrt{2d}$) be a positive-radius smooth radial self-shrinker graph over an annulus $a \le |Y| \le b$ with $a^2 \ge 2k$. If $h = \sigma(q - 1) \ge 0$ for a fixed sign $\sigma \in \{+1, -1\}$ throughout the annulus, then
   $$h(Y, \omega) \;\ge\; \left(\min_{|Y'| = a,\,\omega' \in S^d} h(Y', \omega')\right)\frac{b^2 - |Y|^2}{b^2 - a^2}.$$
   Letting $b \to \infty$, any connected one-sided exterior end with $\liminf_{|Y| \to \infty} h = 0$ coincides with the cylinder, and hence any complete, connected, smoothly embedded self-shrinker containing such an end is the round cylinder—requiring neither global one-sidedness of the whole hypersurface nor any a priori decay rate. We explicitly articulate the interface between this finite-annulus barrier bound and the global two-sided theorems and local radius identities of Cavalcante–Espinar (*BLMS* 2016, Thms. 1.2 & 1.3), Impera–Pigola–Rimoldi (`arXiv:1803.02332`, §2, Thm. A & Eqs. (4)–(7)), Hieu–Duyen (`arXiv:2012.04509`, §3.3), and Colding–Minicozzi (*Compositio Math.* 2025, `arXiv:2306.08078`).
2. **Theorems 2 & 3 (Full Formal Jet Classification Through $x^{14}$ and First Forced Quartic Logarithmic Resonance)**: On the 3D cylinder $\mathbb{S}^1(\sqrt{2}) \times \mathbb{R}$ in inverse axial coordinate $x = 1/y$ and $\ell = \log y$, building on the linear variable separation and slow algebraic modes $z^{2(1-\mu_j)}$ of Lu Wang (*Crelle* 715 (2016), §4.1, Eq. (4.1) & Lemma 4.1), we solve the full nonlinear radial-graph PDE recursively to order $x^{14}$ in $\mathbb{Q}[x, z, z^{-1}, a, B_+, B_-, \ell]/(x^{15})$, retaining independent symbolic amplitudes for both the leading quadratic mode $U_2 = a\cos 2\theta$ and the free cubic mode $U_7 = B_+ z^3 + B_- z^{-3}$. No logarithm is forced through order $x^{13}$. At order $x^{14}$, a quartic logarithmic term $+x^{14}\ell\,\mathcal{R}(a)\cos 4\theta$ is forced with exact resonance polynomial
   $$\mathcal{R}(a) \;=\; 760320\,a^2 + \frac{268529292}{3575}\,a^4 - \frac{124416}{46475}\,a^6,$$
   completely independent of $(B_+, B_-)$ and having a unique positive root $a_* \in (167, 168)$ certified in exact rational arithmetic. Consequently, every genuine self-shrinker end admitting a fixed-axis $C^{14}([0, \varepsilon)_x; C^2(S^1))$-compactification with $0 \le a < 167$ must satisfy $a = 0$ and $q - 1 = O(y^{-7})$. We supply the complete exact table of all nonzero Fourier modes for every even order $j = 2, 4, 6, 8, 10, 12$.
3. **Theorem 4 (Whole-Cylinder Tilted-Axis Radial Graph Offset and 4th-Order Hermite Obstruction)**: Building on the cylindrical Jacobi kernel decomposition, Gaussian Hermite moments $\langle h_2^2 \rangle = 8$ and $\langle h_2^3 \rangle = 64$, and second-order projection obstruction of Jonathan J. Zhu (`arXiv:2011.01633`, §§4 & 6, Props. 4.3 & 4.8), we show that the genuine rotated cylinder radial graph has second-order coefficient $W_2 - \frac{1}{4}\rho^2 h_2$ rather than the kernel-orthogonal inverse $W_2$ alone. After untwisting the first-order tilt, the fourth-order neck-pinch Hermite projection is $8(\alpha + \rho^2/4)^2$, uniquely locking $\alpha = -\rho^2/4$ and implying all-order formal rotational rigidity in the polynomial–trigonometric jet ring.
4. **Linear Connection, Weighted Carleman Commutator, and Killing Flux**: For every angular frequency $m \ge 2$ ($p = m^2 - 2$), we prove the exact real-axis connection formula $f_p(y) - (-1)^p f_p(-y) = \frac{(-\partial_y)^{p-1}(\sqrt{\pi}e^{y^2/4})}{(p-1)!}$ (explicitly related to the parabolic cylinder function $U(p - 1/2, y/\sqrt{2})$ in NIST DLMF 12.5.1), derive a positive weighted Carleman commutator inequality for $\tau > 1$, and record rotational Killing flux conservation along ends of polynomial growth.

**Honest Scope Statement**: These theorems resolve key one-sided annular, $C^{14}$-compactified, and formal-deformation regimes, and **do not** constitute a full unconditional proof of Haslhofer Problem 5.1 for arbitrary non-one-sided, non-compactified cylindrical ends, nor do they construct a mixed-end counterexample. All exact polynomial, rational, and jet identities are independently certified by [`verify_haslhofer_p51_cylinder_rigidity.py`](verify_haslhofer_p51_cylinder_rigidity.py), whereas maximum principles, analytic continuation, geodesic completeness, and $C^{14}$ functional regularity rest strictly on the analytical PDE proofs below.

---

## 1. Problem Statement, Summary of Results, and Scope Boundaries

### 1.1 Target Problem and Conventions

A smooth hypersurface $\Sigma^n \subset \mathbb{R}^{n+1}$ is a **self-shrinker** for mean curvature flow (normalized to extinguish at time $T = 0$ from $t = -1$) if its position vector $X$ satisfies
$$\Delta_\Sigma X \;=\; -\frac{1}{2}\,X^\perp, \qquad\text{equivalently}\qquad \mathbf{H} + \frac{1}{2}\,X^\perp = 0,$$
where $\mathbf{H} = \Delta_\Sigma X$ is the mean curvature vector. Under this normalization, the standard round generalized cylinder $\mathbb{S}^d(\sqrt{2d}) \times \mathbb{R}^k \subset \mathbb{R}^{d+1} \times \mathbb{R}^k$ ($d, k \ge 1$, $n = d + k$) has cross-sectional radius $r_0 = \sqrt{2d}$; in $\mathbb{R}^3$ ($d = k = 1$), the round cylinder is $\mathbb{S}^1(\sqrt{2}) \times \mathbb{R}$.

**Target Problem (Haslhofer, ICM 2026, §5.1, Problem 5.1 [Has26]; Ilmanen [Ilm98], printed p. 37 / PDF p. 39)**:
*Must every complete, smoothly embedded self-shrinker $\Sigma^2 \subset \mathbb{R}^3$ possessing an asymptotically cylindrical end (meaning that axial translations $\Sigma - (0, 0, y_j)$ converge smoothly on compact sets to $\mathbb{S}^1(\sqrt{2}) \times \mathbb{R}$ as $y_j \to +\infty$) coincide globally with the round cylinder $\mathbb{S}^1(\sqrt{2}) \times \mathbb{R}$?*

Two structural distinctions emphasized in the primary sources are essential throughout:
- **Spatial ends versus tangent flows**: Problem 5.1 concerns a **spatial cylindrical end** of a static complete embedded self-shrinker, and is logically distinct from the backward-time tangent-flow uniqueness conjecture (**Conjecture 5.2** of [Has26], preprint p. 15).
- **Conical blow-downs versus cylindrical translations**: As recorded in Ilmanen's Lecture Notes ([Ilm98], printed p. 37 / PDF p. 39, including Footnote 3), conical ends are detected by scaling blow-downs whereas cylindrical ends are detected by axial translations without rescaling; Footnote 3 mentions Angenent's conjectural desingularization heuristic rather than an existence theorem.

Throughout this paper, we fix the shrinkage center at the origin (no axial translation) and write radial graphs over $\mathbb{S}^d(\sqrt{2d}) \times \mathbb{R}^k$ in physical radius $r_0 q$ with $q = 1 + u > 0$.

### 1.2 Architecture of Results and Verification Split

| Result | Setting & Hypotheses | Core Conclusion | Proof Method / Mechanical Certificate |
|---|---|---|---|
| **Theorem 1** (§3) | All $d, k \ge 1$; radial graph over $a \le |Y| \le b$ ($a^2 \ge 2k$) with $h = \pm(q-1) \ge 0$ | Quantitative bound $h(Y,\omega) \ge (\min_{|Y'|=a} h)\frac{b^2 - |Y|^2}{b^2 - a^2}$; one-sided end rigidity without global one-sidedness or decay rate | Analytical PDE maximum principle, analytic continuation, geodesic completeness (§3); signed critical eq., Sherman–Morrison inverse & barrier algebra mechanized |
| **Theorem 2** (§4) | 3D cylinder, formal ring $x = 1/y$, $\ell = \log y$, $z = e^{i\theta}$ | Recursive classification $(j + 2 - m^2 - \partial_\ell) U_{j,m} = -F_{j,m}$; free complex mode at $j = m^2 - 2$ ($|m| \ge 2$); no slow $\ell^{-\gamma}$ leading mode | Analytical inductive recursion (§4.1); linear slow modes explicitly credited to Lu Wang [Wan16, §4.1, Lemma 4.1] |
| **Theorem 3** (§4) | 3D cylinder, $U_2 = a\cos 2\theta$, free $U_7 = B_+ z^3 + B_- z^{-3}$; real ends in $C^{14}([0, \varepsilon)_x; C^2(S^1))$ | First forced log at $x^{14}\ell\,\mathcal{R}(a)\cos 4\theta$ independent of $(B_+, B_-)$; unique positive root $a_* \in (167, 168)$; $0 \le a < 167 \Rightarrow a = 0,\, u = O(y^{-7})$ | Dual independent PDE engines (Gaussian-area EL divergence & metric adjugate) mechanized through $x^{14}$ over $\mathbb{Q}[x, z^{\pm 1}, a, B_\pm, \ell]$; $C^{14}_x(C^2_\theta)$ Taylor remainder & angular ODE induction proved analytically (§4.3) |
| **Theorem 4** (§5) | Whole 3D cylinder, polynomial–trigonometric formal deformation jets | Exact tilted-cylinder 2nd jet $W_2 - \frac{1}{4}\rho^2 h_2$; 4th-order Hermite neck obstruction $8(\alpha + \rho^2/4)^2 = 0$; all-order formal rotational rigidity | Analytical inverse-rotation reparametrization & induction (§5.2–§5.3); exact tilt jet through $t^4$, chart differential, Gaussian moments $8, 64$, 3rd correction & 4th projection mechanized; 2nd-order framework credited to Zhu [Zhu20] |
| **Propositions 1–3** (§6) | 3D linear axial ODE ($m \ge 2$, $p = m^2 - 2$), weighted $L^2$ on $\mathbb{R}$, Killing fields on $\Sigma$ | Exact real-axis connection formula (8) (DLMF 12.5.1), positive Carleman commutator (9) for $\tau > 1$, zero rotational Killing flux on polynomial-growth ends | Analytical contour/integration proofs (§6); connection formula ($1 \le p \le 22$), Watson recurrence, and symbolic Carleman commutator mechanized |

### 1.3 Honest Scope Boundaries

To prevent any misreading of these results:
- **Theorem 1** requires the exterior end to lie on one side of the cylinder ($q \ge 1$ or $0 < q \le 1$ for $|Y| \ge a$); it does **not** treat ends whose signed height $q - 1$ changes sign on every large cross-section.
- **Theorems 2 and 3** establish formal classification and a necessary algebraic condition $\mathcal{R}(a) = 0$ for real ends admitting a fixed-axis $C^{14}([0, \varepsilon)_x; C^2(S^1))$-compactification. They do **not** prove that every asymptotically cylindrical end possesses such a compactification, do **not** claim convergence or summability of the formal power–log series, do **not** assert that the exceptional amplitude $a_* \in (167, 168)$ is realized by an actual self-shrinker, and do **not** exclude higher-order modes with $a = 0$.
- **Theorem 4** is a formal jet statement on the whole cylinder; it does not prove local isolation of arbitrary half-ends in weighted spaces (indeed, Lu Wang [Wan16, Thm. 1.3] constructed non-rotational local cylindrical ends with arbitrary prescribed finite polynomial decay rates), nor can an actual tilted cylinder be represented globally as a single-valued positive radial graph over the original axis for all $y \in \mathbb{R}$.
- **Propositions 1–3** do not assert nonlinear Borel–Stokes gluing constants, do not replace Lu Wang's nonlinear infinite-order unique continuation theorem with a linear Carleman inequality, and show explicitly why zero rotational Killing flux cannot rule out mixed-end shrinkers.

---

## 2. Dual Derivations of the 3D Cylindrical Self-Shrinker Equation

Let $(e_r(\theta), e_\theta(\theta), e_y)$ be the orthonormal cylindrical frame in $\mathbb{R}^3$, where $e_r'(\theta) = e_\theta(\theta)$ and $e_\theta'(\theta) = -e_r(\theta)$. A radial graph over $\mathbb{S}^1(\sqrt{2}) \times \mathbb{R}$ is parametrized by
$$X(\theta, y) \;=\; \sqrt{2}\,q(\theta, y)\,e_r(\theta) + y\,e_y, \qquad q = 1 + u > 0.$$
Write $g := q_y$, $s := q_\theta$, $A := 1 + 2g^2$, and $T := q^2 A + s^2 = q^2(1 + 2g^2) + s^2 > 0$.

### 2.1 Derivation 1: First Fundamental Form and Adjugate Contraction

The coordinate tangent vectors are
$$X_y = \sqrt{2}\,g\,e_r + e_y, \qquad X_\theta = \sqrt{2}\,(s\,e_r + q\,e_\theta),$$
so the first fundamental form $I$ and its determinant are
$$I \;=\; \begin{pmatrix} g_{yy} & g_{y\theta} \\ g_{y\theta} & g_{\theta\theta} \end{pmatrix} \;=\; \begin{pmatrix} 1 + 2g^2 & 2gs \\ 2gs & 2(q^2 + s^2) \end{pmatrix}, \qquad \det I \;=\; 2T.$$
An unnormalized normal vector is
$$N \;=\; e_r - \frac{s}{q}\,e_\theta - \sqrt{2}\,g\,e_y, \qquad |N|^2 \;=\; 1 + \frac{s^2}{q^2} + 2g^2 \;=\; \frac{T}{q^2}.$$
Differentiating the tangent vectors yields
$$X_{yy} = \sqrt{2}\,q_{yy}\,e_r, \qquad X_{y\theta} = \sqrt{2}\,(q_{y\theta}\,e_r + g\,e_\theta), \qquad X_{\theta\theta} = \sqrt{2}\,\bigl((q_{\theta\theta} - q)\,e_r + 2s\,e_\theta\bigr).$$
Taking inner products with $N$ and dividing by $\sqrt{2}$ gives the normal components of the second derivatives and position vector:
$$\frac{1}{\sqrt{2}}\,(X_{yy}, X_{y\theta}, X_{\theta\theta}) \cdot N \;=\; \left(q_{yy},\; q_{y\theta} - \frac{gs}{q},\; q_{\theta\theta} - q - \frac{2s^2}{q}\right), \qquad \frac{X \cdot N}{\sqrt{2}} \;=\; q - yg.$$
Note carefully the **minus sign** in $X \cdot N / \sqrt{2} = q - yg$; it cannot be flipped. The self-shrinker condition $\Delta_\Sigma X \cdot N + \frac{1}{2} X \cdot N = 0$ is $g^{ij} (X_{ij} \cdot N) + \frac{1}{2} X \cdot N = 0$. Substituting $I^{-1} = (2T)^{-1} \begin{pmatrix} 2(q^2+s^2) & -2gs \\ -2gs & A \end{pmatrix}$ and multiplying through by the strictly positive denominator $2qT/\sqrt{2}$, the two algebraic terms $\pm 4 g^2 s^2$ coming from $-2gs(-gs/q)$ and $A(-2s^2/q)$ cancel identically, producing the exact geometric self-shrinker operator:
$$G(q) \;:=\; 2q(q^2 + s^2)\,q_{yy} + q A\,q_{\theta\theta} - 4qsg\,q_{y\theta} - q^2 A - 2s^2 + q(q - yg)\,T \;=\; 0. \tag{1}$$

### 2.2 Derivation 2: Gaussian-Weighted Area Euler–Lagrange Divergence

Independently, self-shrinkers are critical points of Huisken's Gaussian area functional $\int_\Sigma e^{-|X|^2/4}\,d\mathcal{H}^2$. Since $|X|^2/4 = y^2/4 + q^2/2$ and $\sqrt{\det I} = \sqrt{2T}$, the Lagrangian density up to the constant factor $\sqrt{2}$ is
$$\mathcal{E}(y, q, g, s) \;=\; w\,\sqrt{T}, \qquad w := e^{-y^2/4 - q^2/2}.$$
Its partial derivatives are
$$\frac{\partial \mathcal{E}}{\partial g} = \frac{2 w q^2 g}{\sqrt{T}}, \qquad \frac{\partial \mathcal{E}}{\partial s} = \frac{w s}{\sqrt{T}}, \qquad \frac{\partial \mathcal{E}}{\partial q} = w\left(\frac{q A}{\sqrt{T}} - q\sqrt{T}\right).$$
Forming the Euler–Lagrange expression $\partial_y(\mathcal{E}_g) + \partial_\theta(\mathcal{E}_s) - \mathcal{E}_q$ and multiplying by the strictly positive factor $T^{3/2}/w$, we obtain
$$T\bigl[\partial_y(2q^2 g) + q_{\theta\theta} - q A + q^3 - y q^2 g\bigr] - q^2 g\,\partial_y T - \frac{1}{2}\,s\,\partial_\theta T \;=\; q\,G(q). \tag{1'}$$
Identity (1') holds algebraically for **arbitrary** unconstrained 2-jets $(q, g, s, q_{yy}, q_{y\theta}, q_{\theta\theta}, y)$, not merely along solutions. In our companion verifier [`verify_haslhofer_p51_cylinder_rigidity.py`](verify_haslhofer_p51_cylinder_rigidity.py), Equation (1') is used as the recursive solver while Equation (1) is evaluated independently at every grade.

### 2.3 Linearization Around the Cylinder

Setting $q = 1 + \varepsilon u$ in either (1) or (1') and extracting the $O(\varepsilon)$ term gives
$$DG(1)\,u \;=\; 2 L u \;=\; 2 u_{yy} - y u_y + u_{\theta\theta} + 2 u. \tag{2}$$
**Sign remark**: The drift term is $-y u_y$. On a monomial $y^{-j}$ ($j > 0$), we have $-y \partial_y (y^{-j}) = +j y^{-j}$, **not** $-j y^{-j}$. Consequently, the zero-order plus drift action on $y^{-j} \cos m\theta$ is $(j + 2 - m^2) y^{-j} \cos m\theta$, which vanishes precisely at the positive indicial orders $j = m^2 - 2$ for $|m| \ge 2$ ($j = 2, 7, 14, 23, \dots$).

---

## 3. Theorem 1: All-Dimensional One-Sided Exterior Annular Comparison and Rigidity

### 3.1 Statement and Complete Proof

**Theorem 1 (All-Dimensional One-Sided Exterior Annular Comparison and Rigidity).**
*Let $d, k \ge 1$, $n = d + k$, and $r_0 = \sqrt{2d}$. Consider a smooth positive-radius radial graph*
$$X(Y, \omega) \;=\; \bigl(Y,\, r_0\,q(Y, \omega)\,\omega\bigr) \;\in\; \mathbb{R}^k \times \mathbb{R}^{d+1}, \qquad \omega \in S^d, \quad r := |Y|,$$
*satisfying the self-shrinker equation $\Delta_\Sigma X = -\frac{1}{2} X^\perp$ over the closed exterior annulus $\mathcal{A}_{a,b} := \{Y \in \mathbb{R}^k : a \le |Y| \le b\} \times S^d$, where $a^2 \ge 2k$ and $b > a$ (when $k = 1$, $\mathcal{A}_{a,b}$ may be taken on either single half-axis $[a, b] \times S^d$ or $[-b, -a] \times S^d$). Assume there exists a fixed sign $\sigma \in \{+1, -1\}$ such that*
$$h(Y, \omega) \;:=\; \sigma\bigl(q(Y, \omega) - 1\bigr) \;\ge\; 0 \qquad \text{for all } (Y, \omega) \in \mathcal{A}_{a,b}.$$
*Then for every $(Y, \omega) \in \mathcal{A}_{a,b}$,*
$$h(Y, \omega) \;\ge\; \left(\min_{|Y'| = a,\,\omega' \in S^d} h(Y', \omega')\right)\frac{b^2 - |Y|^2}{b^2 - a^2}. \tag{3}$$
*In particular:*
1. *If the one-sided condition $h \ge 0$ holds on an entire connected exterior end $\{|Y| \ge a\} \times S^d$ ($a^2 \ge 2k$; or $[a, \infty) \times S^d$ when $k = 1$), then letting $b \to \infty$ gives $h(Y, \omega) \ge \min_{|Y'| = a,\,\omega' \in S^d} h(Y', \omega')$ everywhere on the end.*
2. *Consequently, if such a connected one-sided exterior end admits a sequence $(Y_j, \omega_j)$ with $|Y_j| \to \infty$ and $h(Y_j, \omega_j) \to 0$, then $q \equiv 1$ identically on the end.*
3. *If $\Sigma^n \subset \mathbb{R}^{n+1}$ is a connected, boundaryless, smoothly embedded, complete self-shrinker containing such a one-sided cylindrical end (with no assumption that the rest of $\Sigma$ stays on one side of the cylinder, and with no a priori decay rate), then $\Sigma = \mathbb{R}^k \times \mathbb{S}^d(\sqrt{2d})$.*

**Proof.**
Let $m_0 := \min_{|Y'| = a, \omega' \in S^d} h(Y', \omega') \ge 0$. If $m_0 = 0$, inequality (3) is trivial since $h \ge 0$. Assume therefore that $m_0 > 0$.

*Step 1: Exclusion of interior touching points ($h > 0$ on $\operatorname{int}(\mathcal{A}_{a,b})$).*
Suppose $h(Y_*, \omega_*) = 0$ at an interior point $(Y_*, \omega_*)$ with $a < |Y_*| < b$. In a neighborhood of $(Y_*, \omega_*)$, both $q$ and the constant function $1$ solve the same smooth quasilinear elliptic self-shrinker graph PDE, with $h = \sigma(q - 1) \ge 0$ and $h(Y_*, \omega_*) = 0$. Writing the difference of the two solutions via the fundamental theorem of calculus yields a smooth linear locally uniformly elliptic operator $P h = a^{ij} \partial_{ij} h + b^i \partial_i h + c_0 h = 0$ with locally bounded smooth coefficients. Splitting $c_0 = c_0^+ - c_0^-$ with $c_0^\pm \ge 0$ and moving the non-negative zero-order term $c_0^+ h \ge 0$ to the right-hand side gives $a^{ij}\partial_{ij} h + b^i \partial_i h - c_0^- h = -c_0^+ h \le 0$. By the strong minimum principle (Hopf/Gilbarg–Trudinger), $h \equiv 0$ on a neighborhood of $(Y_*, \omega_*)$, and by connectedness on the entire connected component of $\mathcal{A}_{a,b}$, contradicting $m_0 > 0$ on $|Y| = a$. Notice that this step requires no assumption that off-diagonal metric blocks vanish globally on $\mathcal{A}_{a,b}$.

*Step 2: Exact signed PDE at an angular critical point.*
Fix any $b' \in (a, b)$ and set $D := b'^2 - a^2 > 0$. By Step 1 and compactness of $\{|Y| = b'\} \times S^d$, we have $\min_{|Y| = b'} h > 0$. Define the radial barrier
$$\phi(Y) \;:=\; \frac{b'^2 - |Y|^2}{D},$$
which satisfies $\phi = 1$ on $|Y| = a$, $\phi = 0$ on $|Y| = b'$, and $\phi > 0$ on $a \le |Y| < b'$. Suppose for contradiction that there exists $(Y_1, \omega_1)$ with $a < |Y_1| < b'$ such that $h(Y_1, \omega_1) < m_0 \phi(Y_1)$. Since $h/\phi = h \ge m_0$ on $|Y| = a$ and $h/\phi \to +\infty$ uniformly as $|Y| \uparrow b'$, the positive ratio $h/\phi$ attains a strictly positive interior minimum
$$m \;:=\; \min_{a \le |Y| < b',\,\omega \in S^d} \frac{h(Y, \omega)}{\phi(Y)} \;\in\; (0, m_0)$$
at some interior point $p_0 = (Y_0, \omega_0)$ with $a < r_0' := |Y_0| < b'$.

Because $\phi$ is independent of $\omega$, the angular gradient vanishes at $p_0$: $D_\omega q(p_0) = 0$. Introduce geodesic normal coordinates $(\theta^1, \dots, \theta^d)$ on $S^d$ centered at $\omega_0$ and standard Euclidean coordinates $(Y^1, \dots, Y^k)$ on $\mathbb{R}^k$. At $p_0$, the tangent vectors are
$$X_{Y^i} = (e_i,\; r_0 q_{Y^i} \omega_0), \qquad X_{\theta^\mu} = (0,\; r_0 q\, e_\mu),$$
where $\{e_\mu\}_{\mu=1}^d$ is an orthonormal frame of $T_{\omega_0} S^d$. Hence the induced metric at $p_0$ is block-diagonal (zero mixed axial–angular block):
$$g_{ij} = \delta_{ij} + r_0^2 q_{Y^i} q_{Y^j}, \qquad g_{i\mu} = 0, \qquad g_{\mu\nu} = r_0^2 q^2 \delta_{\mu\nu}.$$
Its inverse has axial block $B := (I_k + r_0^2 D_Y q \otimes D_Y q)^{-1}$ (explicitly $B = I_k - \frac{r_0^2}{1 + r_0^2 |D_Y q|^2} D_Y q \otimes D_Y q$ by Sherman–Morrison, satisfying $0 < B \le I_k$) and angular block $(r_0^2 q^2)^{-1} I_d$. An unnormalized normal vector at $p_0$ is $N = (-r_0 D_Y q,\, \omega_0)$. Computing second derivatives at $p_0$ in spherical normal coordinates gives
$$X_{Y^i Y^j} \cdot N = r_0 q_{Y^i Y^j}, \qquad X_{\theta^\mu \theta^\nu} \cdot N = r_0(q_{\theta^\mu \theta^\nu} - q\,\delta_{\mu\nu}), \qquad X \cdot N = r_0 q - r_0 Y \cdot D_Y q.$$
Contracting with the block-diagonal inverse metric and adding $\frac{1}{2} X \cdot N = 0$ yields at $p_0$:
$$r_0\,B : D_Y^2 q + \frac{1}{r_0 q^2}\Delta_{S^d} q - \frac{d}{r_0 q} - \frac{r_0}{2} Y \cdot D_Y q + \frac{r_0 q}{2} \;=\; 0.$$
Using $r_0^2 = 2d$, the physical zero-order term combines exactly as
$$-\frac{d}{r_0 q} + \frac{r_0 q}{2} \;=\; r_0\,\frac{q^2 - 1}{2q} \;=\; r_0\,\frac{(q - 1)(q + 1)}{2q}.$$
Notice the sign physics for both branches: on the interior branch $0 < q < 1$, this unsigned zero-order term is negative, and multiplying by $\sigma = -1$ produces $+r_0 c h$ with $h = 1 - q > 0$ and strictly positive $c := (q + 1)/(2q) > 0$. Dividing by $r_0$ and multiplying by $\sigma \in \{+1, -1\}$ yields the unified signed equation at $p_0$:
$$B : D_Y^2 h + \frac{1}{r_0^2 q^2}\Delta_{S^d} h - \frac{1}{2} Y \cdot D_Y h + c\,h \;=\; 0, \qquad c = \frac{q + 1}{2q} > 0. \tag{3'}$$

*Step 3: Barrier contradiction and limit $b' \uparrow b$.*
The auxiliary function $w := h - m\phi$ attains a local minimum $0$ at the interior point $p_0$, so at $p_0$ we have $D_Y h = m D_Y \phi = -\frac{2m}{D} Y$, $D_Y^2 h \ge m D_Y^2 \phi = -\frac{2m}{D} I_k$, $\Delta_{S^d} h \ge 0$, and $h = m\phi$. Substituting these inequalities into (3') and using $B > 0$ gives
$$0 \;=\; B : D_Y^2 h + \frac{1}{r_0^2 q^2}\Delta_{S^d} h - \frac{1}{2} Y \cdot D_Y h + c\,h \;\ge\; m\left(\frac{|Y_0|^2 - 2\operatorname{tr} B}{D} + c\,\phi(Y_0)\right).$$
Because $0 < B \le I_k$ implies $k - \operatorname{tr} B \ge 0$, and since $a < |Y_0| < b'$ and $a^2 \ge 2k$, we have the strict decomposition
$$|Y_0|^2 - 2\operatorname{tr} B \;=\; (|Y_0|^2 - a^2) + (a^2 - 2k) + 2(k - \operatorname{tr} B) \;>\; 0.$$
Notice that strict positivity holds even at the sharp threshold $a^2 = 2k$ and even if $D_Y q(p_0) = 0$ (where $\operatorname{tr} B = k$), because $|Y_0| > a$ strictly at an interior point. Since $m > 0$, $c > 0$, and $\phi(Y_0) > 0$, the right-hand side is strictly positive, a contradiction. Hence $h(Y, \omega) \ge m_0 (b'^2 - |Y|^2)/(b'^2 - a^2)$ for all $a \le |Y| \le b'$. Letting $b' \uparrow b$ proves (3).

*Step 4: Exterior-end rigidity and global completion.*
If $h \ge 0$ holds on $\{|Y| \ge a\} \times S^d$ (or $[a, \infty) \times S^d$ when $k = 1$), fixing $(Y, \omega)$ and letting $b \to \infty$ in (3) gives $h(Y, \omega) \ge m_0$. If the end did not coincide with the cylinder, then Step 1 (applied on an enlarged annulus with inner radius $a_1 \ge \sqrt{2k}$) would force $\min_{|Y'| = a_2} h > 0$ on every compact cross-section $|Y'| = a_2 > a_1$, preventing any sequence $(Y_j, \omega_j)$ with $|Y_j| \to \infty$ and $h(Y_j, \omega_j) \to 0$. Thus $q \equiv 1$ on the exterior end.

Finally, suppose $\Sigma^n \subset \mathbb{R}^{n+1}$ is a connected, boundaryless, smoothly embedded, complete self-shrinker containing this cylindrical end. Locally, every smooth self-shrinker is a graph solving a real-analytic, non-degenerate quasilinear elliptic PDE, and is therefore real-analytic. Let $Z : \mathbb{R}^{n+1} \to \mathbb{R}^{d+1}$ be orthogonal projection onto the transverse factor. The real-analytic function $|Z|^2 - 2d$ on $\Sigma$ vanishes identically on the open cylindrical end, hence vanishes identically on the connected manifold $\Sigma$. Thus $\Sigma$ is an embedded $n$-dimensional submanifold of the $n$-dimensional round cylinder $\mathcal{C} := \mathbb{R}^k \times \mathbb{S}^d(\sqrt{2d})$, hence an open subset of $\mathcal{C}$. If $\Sigma \subsetneq \mathcal{C}$ were a proper open subset, choose $p \in \Sigma$ and $q_1 \in \mathcal{C} \setminus \Sigma$ joined by a finite-length geodesic $\gamma : [0, L] \to \mathcal{C}$, and let $t_* := \inf\{t \in [0, L] : \gamma(t) \notin \Sigma\} \in (0, L]$. Then $\gamma([0, t_*)) \subset \Sigma$ defines a Cauchy sequence in the induced metric of $\Sigma$ having no limit in $\Sigma$, contradicting completeness of $\Sigma$ (with no need to assume a priori that the embedded image is closed in $\mathbb{R}^{n+1}$). Therefore $\Sigma = \mathcal{C}$. $\square$

### 3.2 Exact Prior-Art Positioning and Interface with Local Radius Identities

Theorem 1 sits within a substantial literature on one-sided and localized cylindrical rigidity. It is essential to distinguish precisely what is established prior art from the specific annular step proven above:

1. **Cavalcante–Espinar (*Bull. London Math. Soc.* 48 (2016), 242–250 [CE16], published Theorems 1.2 & 1.3)**: Establish **both interior and exterior global one-sided rigidity** for properly immersed self-shrinkers lying globally on one side of a round cylinder (note that the published theorem numbering differs from early arXiv v1). Prior literature therefore is **not** restricted to hypersurfaces lying "inside the cylinder."
2. **Impera–Pigola–Rimoldi (`arXiv:1803.02332` [IPR18], §2, Theorem A and Equations (4)–(7))**: Independently establish global two-sided cylindrical rigidity via two fundamental local radius identities for the drift Laplacian $\mathcal{L} := \Delta_\Sigma - \frac{1}{2} X^\top \cdot \nabla_\Sigma$. Under our normalization $\Delta_\Sigma X = -\frac{1}{2} X^\perp$, their local identities read
   $$\mathcal{L}|Z| \;=\; \frac{d - |\nu_{\mathrm{ang}}|^2}{|Z|} - \frac{|Z|}{2}, \qquad \mathcal{L}|Y|^2 \;=\; 2\bigl(k - |\nu_Y|^2\bigr) - |Y|^2, \tag{IPR}$$
   where $Z$ is the transverse projection onto $\mathbb{R}^{d+1}$ ($|Z| = r_0 q$), $\nu_{\mathrm{ang}}$ is the component of the unit normal tangent to the transverse sphere $S^d$, and $\nu_Y$ is its projection onto the axial factor $\mathbb{R}^k$. Both identities follow immediately by taking the tangential trace of the ambient Hessians of $|Z|$ and $|Y|^2$ along $\Sigma$.
   - **Exact interface with Theorem 1**: At an angular critical point $p_0$ of $h/\phi$ in Step 2 above, we have $\nu_{\mathrm{ang}} = 0$, so the first identity in (IPR) simplifies directly to $\mathcal{L} h = -c\,h$ with $c = (q+1)/(2q)$, while in the second identity $k - |\nu_Y|^2 = \operatorname{tr} B$. Applying $\mathcal{L}$ directly to $h - m\phi$ with $\phi = (b'^2 - |Y|^2)/(b'^2 - a^2)$ recovers the exact same strict contradiction $m[(|Y_0|^2 - 2\operatorname{tr}B)/(b'^2 - a^2) + c\phi] > 0$!
   - **Delimited distinction**: Theorem A of [IPR18] itself is a global theorem without an inner boundary and does not state the finite-annulus quantitative lower bound (3); however, their local identities (IPR) provide a strong, directly reusable geometric precedent for the differential inequality at the contact point. The contribution of Theorem 1 is combining this local structure with the finite-annulus barrier $\phi = (b'^2 - r^2)/(b'^2 - a^2)$ ($a^2 \ge 2k$) to obtain the explicit quantitative lower bound (3) with an **uncontrolled inner boundary** $|Y| = a$, thereby allowing the compact core and all other ends of $\Sigma$ to cross the cylinder arbitrarily.
3. **Hieu–Duyen (`arXiv:2012.04509` [HD20], §3.3)**: Extends global one-sided cylindrical rigidity to higher codimension; like [CE16] and [IPR18], it does not directly handle a single radial end bounded by an uncontrolled inner cross-section.
4. **Colding–Minicozzi strong Frankel theorem (*Compositio Math.* 161 (2025), 947–958 [CM25]; `arXiv:2306.08078`, Corollary 0.5, Theorems 0.7 & 2.29)**: Provides powerful global one-sided rigidity and localized large-ball rigidity theorems. Crucially, both the global theorem and the large-ball localization impose control on the hypersurface inside the central ball and along its boundary, whereas an exterior annulus $a \le |Y| \le b$ has an uncontrolled inner boundary $|Y| = a$ enclosing an arbitrary interior region of $\Sigma$.

Theorem 1 excludes every cylindrical end approaching from purely inside or purely outside the cylinder, but it does **not** exclude an end whose height $q - 1$ changes sign on every large cross-section. We now analyze the fixed-axis nonlinear asymptotics of such oscillating ends in dimension $3$.

---

## 4. Theorems 2 & 3: Formal Jet Classification and 14th-Order Forced Quartic Logarithmic Resonance

### 4.1 Formal Ring and Attribution of the Linear Indicial Spectrum

Set $x := 1/y$, $\ell := \log y$, and $z := e^{i\theta}$. We work in the formal ring of power–logarithmic Fourier–Laurent series
$$q \;=\; 1 + \sum_{j \ge 1} x^j\,U_j(\ell, \theta),$$
where each $U_j(\ell, \theta)$ is a polynomial in $\ell$ with coefficients that are finite real trigonometric polynomials in $\theta$ (equivalently, finite Laurent polynomials in $z = e^{i\theta}$ with conjugate symmetry $\overline{U_{j,-m}} = U_{j,m}$). Treating $x$ and $\ell$ as independent formal symbols, the axial differential operators act as
$$y\partial_y \;=\; -x\partial_x + \partial_\ell, \qquad \partial_y \;=\; x(-x\partial_x + \partial_\ell), \qquad \partial_\theta \;=\; i z\partial_z.$$

**Prior-Art Attribution for the Linear Indicial Structure**:
The linear variable separation of the cylindrical Jacobi operator and the complete tower of slow algebraic modes $z^{2(1-\mu_j)}$ were established by **Lu Wang**, *Uniqueness of self-similar shrinkers with asymptotically cylindrical ends*, *J. Reine Angew. Math. (Crelle)* **715** (2016), 207–230 (`doi:10.1515/crelle-2014-0006`, [Wan16]):
- **Section 4.1, Equation (4.1) & Lemma 4.1** of [Wan16] separate the cylindrical linearized equation into spherical eigenfunctions with eigenvalues $-\mu_j$ and identify the slow algebraic decaying modes of order $y^{-2(\mu_j - 1)}$ (on $S^1$, $\mu_m = m^2/2$, giving $2(\mu_m - 1) = m^2 - 2$).
- **Theorem 1.1** of [Wan16] proves infinite-order uniqueness for cylindrical ends represented as uniformly bounded $C^2$ normal graphs satisfying $r^\ell \|u\|_{L^\infty(\{ |Y|=r \})} \to 0$ for all $\ell > 0$.
- **Theorem 1.3** of [Wan16] constructs, for each prescribed finite polynomial rate $\ell > 0$, non-rotational local self-shrinker ends on $S^{n-1} \times (R, \infty)$ decaying at that finite rate (these distinct finite-order examples cannot be patched together to produce an infinite-order counterexample).
- Related foundational results of Lu Wang include uniqueness of ends asymptotic to a regular cone (*J. Amer. Math. Soc.* **27** (2014), 613–638 [Wan14]) and the finite-topology conical/cylindrical end dichotomy (`arXiv:1610.04904`, Theorem 1.1 [Wan16b]).

Accordingly, **the novel verified content of this section is the nonlinear 14th-order forced logarithmic resonance polynomial $\mathcal{R}(a)$ in Theorem 3, its invariance under arbitrary cubic modes $U_7$, and its $C^{14}$-compactified rigidity consequence**—not the discovery of the linear indicial exponents $m^2 - 2$.

### 4.2 Theorem 2: All-Order Formal Classification

**Theorem 2 (Formal Jet Classification with Free Indicial Data).**
*For every $j \ge 1$, substitute the partial sum $q_{<j} := 1 + \sum_{r=1}^{j-1} x^r U_r(\ell, \theta)$ into (1) and let $F_j(\ell, \theta) := [x^j] G(q_{<j})$ denote the coefficient of $x^j$, with Fourier decomposition $F_j = \sum_m F_{j,m}(\ell) z^m$. Then $q = 1 + \sum_{j \ge 1} x^j U_j(\ell, \theta)$ solves $G(q) = 0$ formally if and only if for every $j \ge 1$ and every $m \in \mathbb{Z}$,*
$$(j + 2 - m^2 - \partial_\ell)\,U_{j,m}(\ell) \;=\; -F_{j,m}(\ell). \tag{4}$$
*Specifically:*
1. *If $d_{j,m} := j + 2 - m^2 \neq 0$ (non-resonant), $U_{j,m}$ is uniquely determined as the finite Neumann series*
   $$U_{j,m}(\ell) \;=\; -\sum_{r \ge 0} d_{j,m}^{-1-r}\,\partial_\ell^r F_{j,m}(\ell).$$
2. *If $d_{j,m} = 0$ (resonant, i.e., $|m| \ge 2$ and $j = m^2 - 2$), then $\partial_\ell U_{j,m} = +F_{j,m}$ (note the **plus** sign, not minus), so*
   $$U_{j,m}(\ell) \;=\; \int_0^\ell F_{j,m}(s)\,ds + c_{j,m},$$
   *where $c_{j,m} \in \mathbb{C}$ is an arbitrary integration constant (subject to $c_{j,-m} = \overline{c_{j,m}}$ for real solutions).*
3. *Conversely, any choice of complex constants $\{c_{m^2-2, m}\}_{m \ge 2}$ generates a unique formal solution $q$ in this ring (with forced logarithmic terms whenever $F_{m^2-2, m} \neq 0$). No purely logarithmic leading mode $\ell^{-\gamma} V(\theta)$ ($\gamma > 0$) with lower-order differentiable remainder exists.*

**Proof.**
Because $q - 1$ begins at positive $x$-order $j \ge 1$, $\partial_y = x(-x\partial_x + \partial_\ell)$ raises $x$-order by $1$ and $\partial_{yy}$ raises $x$-order by $2$. Hence, in Equation (1), the unknown $x^j U_j$ enters at grade $x^j$ exclusively through the linear drift-angular-zero-order part of (2), namely
$$(-y\partial_y + \partial_{\theta\theta} + 2)(x^j U_j) \;=\; x^j\bigl((j + 2 + \partial_{\theta\theta} - \partial_\ell) U_j\bigr).$$
All remaining linear ($2 u_{yy}$) and nonlinear terms in $G(q)$ involve strictly lower orders $r < j$ and contribute solely to $F_j$. Extracting the $z^m$-Fourier mode yields (4). Since $F_{j,m}(\ell)$ is a polynomial in $\ell$, the operator $\partial_\ell$ is nilpotent on polynomials of bounded degree, so $(d_{j,m} - \partial_\ell)^{-1} = \sum_{r \ge 0} d_{j,m}^{-1-r}\partial_\ell^r$ is an exact finite sum when $d_{j,m} \neq 0$; when $d_{j,m} = 0$, Equation (4) reads $-\partial_\ell U_{j,m} = -F_{j,m}$, i.e. $\partial_\ell U_{j,m} = +F_{j,m}$, which integrates uniquely up to $c_{j,m}$. Finite Fourier sums with polynomial $\ell$-coefficients are closed under multiplication and differentiation, yielding formal existence and uniqueness for any prescribed constants $\{c_{m^2-2, m}\}_{m \ge 2}$ (without asserting convergence, summability, or real-end existence).

Finally, if a smooth end had a purely logarithmic leading ansatz $q - 1 = \ell^{-\gamma} V(\theta) + o(\ell^{-\gamma})$ ($\gamma > 0$) with differentiable remainder of strictly lower order, substituting into (1) yields at leading order $\ell^{-\gamma}(2 + \partial_{\theta\theta})V(\theta) = 0$. Since $2$ is not an integer square $m^2$, the only $2\pi$-periodic solution is $V \equiv 0$. (This does not preclude pathological non-asymptotic oscillations lacking a leading mode.) $\square$

### 4.3 Theorem 3: First Forced Quartic Logarithmic Resonance and Complete Even Jet Table

**Theorem 3 (First Forced Quartic Logarithmic Resonance at $x^{14}\log y$ and Exceptional Root).**
*By an axial rotation around the $y$-axis (not a tilt), normalize the leading $x^2$ mode to $U_2 = a\cos 2\theta$ with $a \ge 0$, and allow an arbitrary free cubic mode at order $x^7$:*
$$U_7(\theta) \;=\; B_+ z^3 + B_- z^{-3} \qquad (\text{real form: } b\cos 3\theta + c\sin 3\theta, \; B_\pm = (b \mp ic)/2).$$
*Then:*
1. *Every odd jet $U_1, U_3, U_5$ vanishes, and all forced logarithmic sources vanish identically through order $x^{13}$ ($F_{j,m} = 0$ for all resonant pairs $(j, m)$ with $j \le 13$).*
2. *At order $x^{14}$ (the quartic resonance $14 + 2 - 4^2 = 0$), the forced coefficient of $x^{14}\ell\cos 4\theta$ in $q$ is uniquely and independently of $(B_+, B_-)$ given by*
   $$\mathcal{R}(a) \;=\; 760320\,a^2 + \frac{268529292}{3575}\,a^4 - \frac{124416}{46475}\,a^6, \tag{5}$$
   *while the forced coefficient of $x^{14}\ell\sin 4\theta$ is identically $0$. The two log-free integration constants $c_{14, \pm 4}$ remain free and cannot cancel the forced logarithm.*
3. *The reduced quadratic $\mathcal{R}(a)/a^2$ in $t = a^2$ has a unique positive root $a_*^2 > 0$, satisfying the exact rational bracket*
   $$167 \;<\; a_* \;<\; 168, \qquad \frac{\mathcal{R}(167)}{167^2} = \frac{622203318108}{46475} > 0, \qquad \frac{\mathcal{R}(168)}{168^2} = -\frac{547105542912}{46475} < 0.$$
4. *($C^{14}$-Compactified End Rigidity) If a genuine self-shrinker radial graph $q(y, \theta)$ over $y \gg 1$ extends in $x = 1/y$ to a function $q \in C^{14}([0, \varepsilon)_x; C^2(S^1))$ with $q(0, \cdot) \equiv 1$, then necessarily $\mathcal{R}(a) = 0$, so $a = 0$ or $a = a_*$. In particular, whenever $0 \le a < 167$, one must have $a = 0$ and $q(y, \theta) - 1 = O(y^{-7})$ as $y \to +\infty$.*

#### Exact Complete Table of All Nonzero Fourier Coefficients for All Even Orders $j = 2, 4, 6, 8, 10, 12$

With $C_m := \cos m\theta$, the complete exact even-order coefficients $U_j$ (every omitted Fourier mode vanishes identically, and every even order $j \le 12$ is identically independent of $B_+, B_-$) are:

| Order $j$ | Complete Nonzero Fourier Coefficients $[m]: P(a)$ representing $P(a)\cos(m\theta)$ |
|---:|---|
| $2$ | $[2]:\; a$ |
| $4$ | $[0]:\; -\dfrac{1}{4}a^2$;\quad $[2]:\; -6a$;\quad $[4]:\; \dfrac{11}{20}a^2$ |
| $6$ | $[0]:\; \dfrac{7}{2}a^2$;\quad $[2]:\; 60a - \dfrac{33}{40}a^3$;\quad $[4]:\; -\dfrac{11}{2}a^2$;\quad $[6]:\; \dfrac{51}{280}a^3$ |
| $8$ | $[0]:\; -\dfrac{264}{5}a^2 + \dfrac{489}{1600}a^4$;\quad $[2]:\; -840a + \dfrac{108}{5}a^3$;\quad $[4]:\; 66a^2 - \dfrac{51}{112}a^4$;\quad $[6]:\; -\dfrac{77}{65}a^3$;\quad $[8]:\; -\dfrac{843}{11200}a^4$ |
| $10$ | $[0]:\; \dfrac{4668}{5}a^2 - \dfrac{4547}{400}a^4$;\quad $[2]:\; 15120a - \dfrac{5097}{10}a^3 + \dfrac{12109}{11200}a^5$;\quad $[4]:\; -924a^2 + \dfrac{3421}{182}a^4$;\quad $[6]:\; \dfrac{441}{130}a^3 + \dfrac{843}{3200}a^5$;\quad $[8]:\; \dfrac{1835109}{473200}a^4$;\quad $[10]:\; -\dfrac{44029}{246400}a^5$ |
| $12$ | $[0]:\; -\dfrac{135636}{7}a^2 + \dfrac{39343}{112}a^4 - \dfrac{162257}{313600}a^6$;\quad $[2]:\; -332640a + \dfrac{318459}{25}a^3 - \dfrac{4713101}{72800}a^5$;\quad $[4]:\; 19140a^2 - \dfrac{10001}{52}a^4 + \dfrac{12699}{89600}a^6$;\quad $[6]:\; \dfrac{24975}{143}a^3 - \dfrac{13574937}{2974400}a^5$;\quad $[8]:\; -\dfrac{43205427}{473200}a^4 + \dfrac{396261}{492800}a^6$;\quad $[10]:\; \dfrac{499887301}{81390400}a^5$;\quad $[12]:\; -\dfrac{12147139}{89689600}a^6$ |

**Proof of Theorem 3.**
*Step 1: Exact finite recursion and dual-PDE cross-verification.*
Define the formal operators $D := z\partial_z$ (so $\partial_\theta = i D$, $\partial_{\theta\theta} = -D^2$), $Y(x^r) := -r x^{r+1}$, and $E(x^r) := -r x^r$ on the truncated rational Laurent polynomial ring $\mathbb{Q}[x, z, z^{-1}, a, B_+, B_-]/(x^{15})$. Starting from $Q = 1$, for each $j = 1, \dots, 14$:
1. Evaluate the Gaussian-area Euler–Lagrange divergence $q G(q)$ from (1') with $A = 1 + 2(YQ)^2$ and $T = Q^2 A - (DQ)^2$ (since angular derivatives appear in pairs, factors of $i^2 = -1$ stay purely rational), and extract the grade-$x^j$ source $F_j = \sum_m F_{j,m} z^m$.
2. For every non-resonant mode ($j + 2 - m^2 \neq 0$), set $\Delta Q_{j,m} = -F_{j,m}/(j + 2 - m^2)$ (extracted synchronously before updating $Q$). Retain any resonant remainder $F_{j,m}$ where $j + 2 - m^2 = 0$. Add $a x^2 (z^2 + z^{-2})/2$ at $j = 2$ and $x^7 (B_+ z^3 + B_- z^{-3})$ at $j = 7$.
3. Independently evaluate the first-fundamental-form adjugate equation (1) on the updated full $j$-jet $Q$:
   $$G(Q) = 2Q\bigl(Q^2 - (DQ)^2\bigr)Y^2 Q - Q A D^2 Q + 4Q(DQ)(YQ)D(YQ) - Q^2 A + 2(DQ)^2 + Q(Q - EQ)T,$$
   and verify that $G(Q) \equiv \text{(resonant remainder)} \pmod{x^{j+1}}$.

Because the recursion executes symbolically in the three independent parameters $(a, B_+, B_-)$ (never interpolating from numeric amplitudes), it produces the complete table above for $j = 2, 4, 6, 8, 10, 12$, confirms $U_1 = U_3 = U_5 = 0$ and zero resonance through $j = 13$, and yields at $j = 14$ the exact residual $x^{14} \mathcal{R}(a) (z^4 + z^{-4})/2 = x^{14}\mathcal{R}(a)\cos 4\theta$ in BOTH Equations (1) and (1'). Adding $+x^{14}\ell\,\mathcal{R}(a)\cos 4\theta$ (with $\partial_\ell$ restored in $E \mapsto E + \partial_\ell$, $Y \mapsto x(E + \partial_\ell)$) annihilates both $G$ and $qG$ identically through $x^{14}$, confirming the **plus** sign of the forced logarithm.

*Step 2: Structural proof of independence from $U_7$.*
Every term in (1) has even parity in $\partial_y$ (since $\partial_{yy}$ shifts $x$-order by $2$, $g^2$ shifts by $2$, and $E = y\partial_y$ shifts by $0$) and preserves total angular frequency. All modes generated by $U_2 = a\cos 2\theta$ have even $x$-order and even Fourier frequency $m$. A single factor of $U_7 = B_+ z^3 + B_- z^{-3}$ multiplied by any combination of even modes has odd $x$-order ($7, 9, 11, 13, \dots$) and odd angular frequency; hence it cannot enter any even order $j \le 12$ or the even frequency $m = \pm 4$ at $j = 14$. Two factors of $U_7$ have minimal $x$-order $7 + 7 = 14$, so at order $x^{14}$ they can only combine as pure $U_7$ and its angular derivatives, producing exclusively frequencies $3 + 3 = 6$, $3 - 3 = 0$, and $-3 - 3 = -6$—never $\pm 4$. This confirms conceptually what the symbolic engine verifies identically.

*Step 3: Exact root bracket.*
Writing $t = a^2 > 0$, we have $\mathcal{R}(a)/a^2 = 760320 + \frac{268529292}{3575}\,t - \frac{124416}{46475}\,t^2$. Since the constant term is strictly positive and the leading $t^2$-coefficient is strictly negative, the product of the two real roots is strictly negative, so there is a **unique** positive root $t_* = a_*^2 > 0$. Exact rational evaluation at $a = 167$ and $a = 168$ gives
$$\frac{\mathcal{R}(167)}{167^2} = \frac{622203318108}{46475} > 0, \qquad \frac{\mathcal{R}(168)}{168^2} = -\frac{547105542912}{46475} < 0,$$
certifying $167 < a_* < 168$ without any floating-point arithmetic.

*Step 4: Sufficiency of $C^{14}([0, \varepsilon)_x; C^2(S^1))$ regularity.*
Suppose a genuine self-shrinker graph $q(y, \theta)$ extends to $q \in C^{14}([0, \varepsilon)_x; C^2(S^1))$ with $q(0, \cdot) \equiv 1$. By Taylor's theorem in the Banach space $C^2(S^1)$, there exist functions $V_j \in C^2(S^1)$ ($1 \le j \le 14$) such that as $x \downarrow 0$:
$$q(x, \cdot) = 1 + \sum_{j=1}^{14} x^j V_j + o(x^{14}), \qquad q_x = \sum_{j=1}^{14} j x^{j-1} V_j + o(x^{13}), \qquad q_{xx} = \sum_{j=2}^{14} j(j-1) x^{j-2} V_j + o(x^{12}),$$
all in the $C^2(S^1)$ norm. Substituting into the exact chain-rule identities
$$y q_y = -x q_x, \qquad q_y = -x^2 q_x, \qquad q_{yy} = x^4 q_{xx} + 2 x^3 q_x, \qquad q_{y\theta} = -x^2 q_{x\theta},$$
observe that **no term loses any $x^{14}$-order accuracy**: $x q_x$ is accurate to $o(x^{14})$ in $C^2_\theta$; $x^4 q_{xx}$ is accurate to $x^4 \cdot o(x^{12}) = o(x^{16})$ in $C^2_\theta$; $x^2 q_{x\theta}$ is accurate to $o(x^{15})$ in $C^1_\theta$; and $q_{\theta\theta}$ is accurate to $o(x^{14})$ in $C^0_\theta$. Thus $G(q)(x, \cdot) = \sum_{j=1}^{14} x^j \mathcal{G}_j(\theta) + o(x^{14})$ in $C^0(S^1)$, forcing $\mathcal{G}_j(\theta) \equiv 0$ on $S^1$ for every $1 \le j \le 14$.

Even though the Taylor coefficients $V_j$ are initially assumed only to belong to $C^2(S^1)$ (not finite Fourier sums), at each grade $j = 1, \dots, 14$ Equation $\mathcal{G}_j = 0$ is the constant-coefficient periodic angular ODE
$$V_j''(\theta) + (j + 2)\,V_j(\theta) \;=\; -F_j(\theta).$$
By induction on $j$, the right-hand side $-F_j$ is a finite trigonometric polynomial determined by $V_1, \dots, V_{j-1}$, and the homogeneous $2\pi$-periodic kernel of $\partial_\theta^2 + (j + 2)$ consists solely of $\operatorname{span}\{\cos m\theta, \sin m\theta\}$ when $j + 2 = m^2$ (and $\{0\}$ otherwise). Hence every $V_j$ is automatically a finite trigonometric polynomial coinciding identically with $U_j$ above through $j = 13$! At $j = 14$, taking the $L^2(S^1)$ inner product of $V_{14}'' + 16 V_{14} = -F_{14}$ against $\cos 4\theta$ integrates by parts to $0 = -\int_0^{2\pi} F_{14}(\theta)\cos 4\theta\,d\theta = -\pi\,\mathcal{R}(a)$, forcing $\mathcal{R}(a) = 0$. Therefore $a = 0$ or $a = a_*$. If $0 \le a < 167$, then $a = 0$, so $V_1 = \dots = V_6 = 0$ and $q(y, \theta) - 1 = O(y^{-7})$. $\square$

*Remark on regularity sharpness*: Merely continuous convergence $q \to 1$, pointwise $O(x^{14})$ height bounds without derivative bounds, or pointwise radial smoothness alone do not suffice for Step 4; $C^{14}_x(C^2_\theta)$ is a clean, explicit sufficient regularity class. Neither does $\mathcal{R}(a_*) = 0$ imply existence of a real self-shrinker with $a = a_*$, nor does $a = 0$ exclude higher modes $U_7, U_{14}, \dots$.

### 4.4 Cross-Sectional Intersections and Higher-Dimensional Comparison

**Corollary 1 (Cross-Sectional Transversal Intersections).**
*Suppose a genuine cylindrical end over a fixed axis satisfies $q(y, \theta) - 1 = y^{-p}(A\cos m\theta + B\sin m\theta) + y^{-p}\eta(y, \theta)$ with $A^2 + B^2 > 0$, $m \ge 2$, and $\|\eta(y, \cdot)\|_{C^1(S^1)} \to 0$ as $y \to +\infty$. Then for all sufficiently large $y$, the cross-section $\{q(y, \cdot) = 1\}$ intersects the round cylinder transversely in **exactly** $2m \ge 4$ points.*

**Proof.** Rescale to $f_y(\theta) := y^p(q(y, \theta) - 1) = R\cos(m\theta - \theta_0) + \eta(y, \theta)$ with $R = \sqrt{A^2 + B^2} > 0$. On small fixed neighborhoods of each of the $2m$ simple zeros of $\cos(m\theta - \theta_0)$, the derivative $f_y'(\theta)$ is strictly signed and $f_y$ has opposite signs at the endpoints once $\|\eta\|_{C^1}$ is sufficiently small, yielding a unique simple zero in each neighborhood; outside those neighborhoods, $|f_y|$ is bounded strictly away from $0$. (A $C^0(S^1)$ error bound alone does not exclude multiple oscillations inside a zero neighborhood and cannot yield exact count $2m$.) Any $C^k$-compactified end with a non-flat leading Taylor jet satisfies this hypothesis by Theorem 2. $\square$

**Remark (Higher-Dimensional Cylinders $\mathbb{R}^k \times \mathbb{S}^d(\sqrt{2d})$).**
In general dimensions, the linearized operator is $\Delta_Y - \frac{1}{2} Y \cdot D_Y + \frac{1}{2d}\Delta_{S^d} + 1$. For a spherical harmonic $Y_\nu(\omega)$ of degree $\nu$ (eigenvalue $-\nu(\nu + d - 1)$), the Euler part $-\frac{1}{2} r \partial_r + 1 - \frac{\nu(\nu+d-1)}{2d}$ acting on $r^{-p} B(Y/r) Y_\nu(\omega)$ has indicial root $p = \nu(\nu + d - 1)/d - 2$. For $\nu = 2$, the first positive indicial root is $p = 2/d$, which is non-integral for all $d \ge 3$; moreover, for $k \ge 2$, the axial Laplacian $\Delta_Y$ couples axial angular harmonics at order $r^{-p-2}$. Consequently, the 3D integer jet table cannot be extrapolated mechanically to higher dimensions—whereas Theorem 1 requires no such formal expansion and holds uniformly for all $d, k \ge 1$.

---

## 5. Theorem 4: Whole-Cylinder Tilted-Axis Radial Graph Offset and 4th-Order Hermite Obstruction

### 5.1 Whole-Cylinder Spectrum and Credit to Jonathan J. Zhu

We now work on the **entire** 3D cylinder $\mathbb{S}^1(\sqrt{2}) \times \mathbb{R}$ in the ring of formal power series in $t$ whose coefficients are polynomial–trigonometric functions $w(y, \theta) \in \mathbb{R}[y, \cos\theta, \sin\theta]$. Equip this space with the product inner product of uniform measure $(2\pi)^{-1} d\theta$ on $S^1$ and the variance-$2$ Gaussian measure $(4\pi)^{-1/2} e^{-y^2/4}\,dy$ on $\mathbb{R}$. The monic Hermite polynomials
$$h_0(y) = 1, \qquad h_1(y) = y, \qquad h_{j+1}(y) = y\,h_j(y) - 2j\,h_{j-1}(y)$$
satisfy $2 h_j'' - y h_j' = -j h_j$ and $\langle h_j, h_k \rangle = 2^j j!\,\delta_{jk}$. In particular, $h_2(y) = y^2 - 2$, $h_4(y) = y^4 - 12 y^2 + 12$,
$$\langle h_2^2 \rangle \;=\; 8, \qquad \langle h_2^3 \rangle \;=\; 64, \qquad h_2^2 \;=\; h_4 + 8 h_2 + 8.$$
On the Hermite–Fourier basis $h_j(y) e^{i m \theta}$, the linearized operator $2L = 2\partial_{yy} - y\partial_y + \partial_{\theta\theta} + 2$ from (2) has eigenvalue $2 - j - m^2$. Its kernel is three-dimensional:
$$\ker(L) \;=\; \operatorname{span}\bigl\{h_2(y) = y^2 - 2,\; y\cos\theta,\; y\sin\theta\bigr\},$$
corresponding respectively to neck-pinch deformation ($h_2$) and infinitesimal rotations of the cylinder axis ($y\cos\theta, y\sin\theta$).

**Explicit Prior-Art Attribution to Jonathan J. Zhu (`arXiv:2011.01633` [Zhu20], §§4 & 6, Propositions 4.3 & 4.8)**:
The cylindrical Jacobi kernel decomposition, the exact Gaussian Hermite moments $\langle h_2^2 \rangle = 8$ and $\langle h_2^3 \rangle = 64$, the second-order projection obstruction for non-rotational Jacobi fields, the rotational gauge slice, and the isolation of the round cylinder in appropriate weighted topologies were established in generality by **Jonathan J. Zhu** [Zhu20]. We do **not** claim novelty for the second-order obstruction, the constants $8$ and $64$, or whole-cylinder isolation. Our delimited contribution in Theorem 4 is **computing the exact fixed-axis radial-graph offset $-\frac{1}{4}\rho^2 h_2$ of a genuinely tilted cylinder** (showing that naive kernel-orthogonal inversion $W_2$ fails to reconstruct the rotated cylinder at second order) and exhibiting the resulting fourth-order tilt-coupled projection expression $8(\alpha + \rho^2/4)^2 = 0$, which is Zhu's second-order obstruction applied after untwisting the first-order tilt to the leading $t^2$ deviation.

### 5.2 Statement and Proof of Theorem 4

**Theorem 4 (Exact Second-Order Tilted-Cylinder Kernel Offset and Fourth-Order Hermite Obstruction).**
*Consider a formal whole-cylinder self-shrinker radial-graph deformation $q = 1 + \sum_{k \ge 1} t^k q_k(y, \theta)$ in $\mathbb{R}[y, \cos\theta, \sin\theta][[t]]$ with purely rotational leading tangent $q_1 = y V(\theta)$, where $V(\theta) = b_1\cos\theta + b_2\sin\theta$ and $\rho^2 := b_1^2 + b_2^2$. Define the kernel-orthogonal second-order inverse*
$$W_2(y, \theta) \;:=\; \frac{y^2 + 2}{4}\Bigl[(b_1^2 - b_2^2)\cos 2\theta + 2 b_1 b_2 \sin 2\theta\Bigr].$$
*Then:*
1. *Every formal solution through order $t^2$ has the form*
   $$q_2(y, \theta) \;=\; W_2(y, \theta) + \alpha\,h_2(y) + y\bigl(\beta_1\cos\theta + \beta_2\sin\theta\bigr)$$
   *for scalars $\alpha, \beta_1, \beta_2 \in \mathbb{R}$.*
2. *Given $(q_1, q_2)$ of this form, there exist $(q_3, q_4)$ extending $q$ to a formal solution through order $t^4$ if and only if*
   $$\alpha \;=\; -\frac{\rho^2}{4}. \tag{6}$$
   *More precisely, after untwisting the first-order tilt (or equivalently after solving the uniquely un-obstructed third-order equation in the fixed-axis frame), the fourth-order neck-pinch Hermite projection of the normalized negative geometric residual onto $h_2$ equals $8(\alpha + \rho^2/4)^2\,h_2$.*

**Proof.**
*Step 1: Quadratic source and kernel-orthogonal inverse.*
Substituting $q = 1 + t v + t^2 w + O(t^3)$ into (1) with $Lv = 0$, the $O(t)$ term is $2Lv = 0$ and the $O(t^2)$ term is $2Lw - S_2(v) = 0$, where the quadratic source of the negative geometric residual is
$$S_2(v) \;=\; v^2 + 2 v v_{\theta\theta} + v_\theta^2.$$
For a general kernel element $v = A_0 h_2 + y V(\theta)$ with $V'' = -V$, the cross-term between $A_0 h_2$ and $y V$ equals $2 A_0 h_2 y (V + V'') = 0$ identically, leaving
$$S_2(A_0 h_2 + y V) \;=\; A_0^2 h_2^2 + y^2\bigl((V')^2 - V^2\bigr) \;=\; A_0^2 h_2^2 - y^2\Bigl[(b_1^2 - b_2^2)\cos 2\theta + 2 b_1 b_2 \sin 2\theta\Bigr].$$
Because the second term has pure angular frequency $2$, it is orthogonal to $h_2$, while $\langle S_2, h_2 \rangle / \langle h_2, h_2 \rangle = A_0^2 \langle h_2^3 \rangle / \langle h_2^2 \rangle = 8 A_0^2$ (reproducing Zhu's second-order obstruction $A_0 = 0$). When $A_0 = 0$, direct differentiation confirms $2 L W_2 = S_2(y V)$ and $W_2 \perp \ker(L)$, proving part (1).

*Step 2: Exact radial-graph equation of a genuinely tilted cylinder.*
By an axial rotation we may assume without loss of generality that $V(\theta) = \rho\cos\theta$ ($\rho \ge 0$). Set $s := \rho t$ and consider the genuine round cylinder of radius $\sqrt{2}$ whose axis is the unit vector $e(s) = (\sqrt{2}\,s, 0, 1)/\sqrt{1 + 2s^2} \in \mathbb{R}^3$. A point $X = (\sqrt{2}\,q\cos\theta, \sqrt{2}\,q\sin\theta, y)$ lies on this tilted cylinder if and only if $|X|^2 - (X \cdot e(s))^2 = 2$. Clearing the denominator $1 + 2s^2$ yields the exact quadratic implicit equation
$$(1 + 2 s^2 \sin^2\theta)\,q^2 - 2 s y \cos\theta\,q + s^2 y^2 \;=\; 1 + 2 s^2. \tag{7}$$
At $s = 0, q = 1$, the derivative of the left-hand side with respect to $q$ is $2 \neq 0$, so (7) defines a unique formal power series $q_{\mathrm{rot}}(t) = 1 + t q_{\mathrm{rot}, 1} + t^2 q_{\mathrm{rot}, 2} + \cdots$ in $\mathbb{R}[y, \cos\theta, \sin\theta][[t]]$ solving (1) to all orders. Expanding (7) at orders $s$ and $s^2$ immediately gives
$$q_{\mathrm{rot}, 1} = \rho y \cos\theta, \qquad q_{\mathrm{rot}, 2} = \rho^2\left(\cos^2\theta - \frac{1}{2} y^2 \sin^2\theta\right) = \frac{\rho^2}{4}(y^2 + 2)\cos 2\theta - \frac{\rho^2}{4}(y^2 - 2) = W_2 - \frac{\rho^2}{4}\,h_2.$$
In particular, along the orthogonal meridian $\theta = \pi/2$, the true rotated cylinder has $q_{\mathrm{rot}, 2}(y, \pi/2) = -\frac{1}{2}\rho^2 y^2$, whereas $W_2(y, \pi/2) = -\frac{1}{4}\rho^2(y^2 + 2)$; their difference is precisely $-\frac{1}{4}\rho^2 h_2(y)$.

*Step 3: Inverse-rotation reparametrization and fourth-order projection.*
Apply the inverse physical rotation $R(s)^{-1} \in \mathrm{SO}(3)$ sending $e(s) \mapsto e_y$ to the candidate formal graph $q(t)$, and re-express the rotated surface as a formal radial graph $\tilde{q}(t)$ over the standard axis $e_y$. Explicitly, the rotated transverse squared radius divided by $2$ is
$$\tilde{q}^2 \;=\; \frac{(q\cos\theta - s y)^2}{1 + 2 s^2} + q^2 \sin^2\theta.$$
Write $q(t) = q_{\mathrm{rot}}(t) + t^2 \delta + O(t^3)$, where $\delta := (\alpha + \rho^2/4) h_2 + y(\beta_1\cos\theta + \beta_2\sin\theta)$. The derivative of the right-hand side with respect to $q$ at $s = 0, q = 1$ equals $2$, cancelling the derivative $2\tilde{q}$ of $\tilde{q}^2$ at $\tilde{q} = 1$. Meanwhile, the new axial and angular coordinates $(\tilde{y}, \tilde{\theta})$ agree with $(y, \theta)$ up to $O(t)$, and since $q_{\mathrm{rot}}(t)$ transforms to the constant background $\tilde{q}_{\mathrm{rot}} \equiv 1$, the base-coordinate shift produces no additional $O(t^2)$ change in the difference $\tilde{q} - 1$. Therefore
$$\tilde{q}(t) \;=\; 1 + t^2\,\delta(\tilde{y}, \tilde{\theta}) + t^3\,\tilde{q}_3 + t^4\,\tilde{q}_4 + O(t^5).$$
Because the self-shrinker equation is $\mathrm{SO}(3)$-invariant and the coordinate/normalization Jacobian agrees with the identity up to $O(t)$, $\tilde{q}$ solves (1) to order $t^4$ if and only if $q$ does. At order $t^3$, $2 L \tilde{q}_3 = 0$ simply requires $\tilde{q}_3 \in \ker(L)$, which does not enter the $O(t^4)$ quadratic source! At order $t^4$, the equation is $2 L \tilde{q}_4 = S_2(\delta)$. By Step 1, the $h_2$-projection of $S_2(\delta)$ is precisely $8(\alpha + \rho^2/4)^2\,h_2$. Solvability at order $t^4$ therefore forces $\alpha = -\rho^2/4$. Conversely, if $\alpha = -\rho^2/4$, adding a $t^2$-order genuine axis tilt realizes arbitrary $(\beta_1, \beta_2)$ and extends to an exact rotated cylinder to all orders. (In [`verify_haslhofer_p51_cylinder_rigidity.py`](verify_haslhofer_p51_cylinder_rigidity.py), we additionally verify the exact same fourth-order projection $8(\alpha + \rho^2/4)^2 h_2$ directly in the unrotated fixed-axis frame after explicitly solving the unobstructed third-order equation for $q_3$.) $\square$

### 5.3 Corollary: All-Order Formal Rotational Rigidity

**Corollary 2 (All-Order Formal Rotational Rigidity on the Whole Cylinder).**
*Every formal solution $q(t) = 1 + \sum_{k \ge 1} t^k q_k$ of (1) in $\mathbb{R}[y, \cos\theta, \sin\theta][[t]]$ coincides to every order in $t$ with a formal $\mathrm{SO}(3)$-rotation orbit of the round cylinder.*

**Proof.** We induct on the lowest non-vanishing order $j \ge 1$ remaining after composing with a finite sequence of formal axis rotations. If $q = 1 + t^j v + O(t^{j+1})$ solves (1), then $Lv = 0$, so $v = A_0 h_2 + y V(\theta)$. At order $t^{2j}$, no intermediate coefficient $q_i$ with $j < i < 2j$ can interact nonlinearly with $v$ to reach $t^{2j}$ (since $j + i > 2j$); the only nonlinear source at $t^{2j}$ is $S_2(v)$, yielding $2 L q_{2j} = S_2(v)$ and hence $8 A_0^2 = 0$, forcing $A_0 = 0$. Composing with an inverse axis tilt of order $t^j$ matching $y V(\theta)$ preserves the polynomial–trigonometric ring and raises the lowest non-vanishing order strictly above $j$. Since every fixed coefficient $t^N$ is affected by at most $N$ rotations, the formal composition converges in the $t$-adic topology to a formal $\mathrm{SO}(3)$-rotation orbit. $\square$

---

## 6. Real-Axis Linear Connection, Weighted Carleman Commutator, and Killing Flux

### 6.1 Linear Decaying Branch and Exact Real-Axis Connection Formula

For each angular frequency $m \ge 2$, set $p := m^2 - 2 \ge 2$. Separating variables $u(y, \theta) = f(y)\cos m\theta$ in $Lu = 0$ yields the axial ODE
$$f''(y) - \frac{y}{2}\,f'(y) - \frac{p}{2}\,f(y) \;=\; 0.$$

**Proposition 1 (Linear Decaying Branch, Laplace–Watson Series, and Real-Axis Connection).**
*For every integer $p \ge 1$, the convergent Laplace integral*
$$f_p(y) \;:=\; \frac{1}{(p - 1)!}\int_0^\infty t^{p-1} e^{-yt - t^2}\,dt$$
*defines a global smooth solution of $2 f'' - y f' - p f = 0$ on $\mathbb{R}$ satisfying:*
1. *(Positive half-axis asymptotic expansion) As $y \to +\infty$, $f_p(y) \sim y^{-p}\sum_{j \ge 0} c_j y^{-2j}$, with $c_0 = 1$ and*
   $$c_j \;=\; (-1)^j\,\frac{(p)_{2j}}{j!} \;=\; -\frac{(p + 2j - 2)(p + 2j - 1)}{j}\,c_{j-1},$$
   *where $(p)_{2j} = p(p+1)\cdots(p+2j-1)$.*
2. *(Exact real-axis connection formula) For all $y \in \mathbb{R}$,*
   $$f_p(y) - (-1)^p f_p(-y) \;=\; \frac{(-1)^{p-1}\sqrt{\pi}}{(p - 1)!}\,\frac{d^{p-1}}{dy^{p-1}}\bigl(e^{y^2/4}\bigr). \tag{8}$$
   *Consequently, $f_p(-y)$ is linearly independent of $f_p(y)$ and grows as $y \to +\infty$ with leading coefficient $+\frac{\sqrt{\pi}}{2^{p-1}(p-1)!}\,e^{y^2/4} y^{p-1}$ (and no secondary real decaying Gaussian homogeneous branch exists).*
3. *(Parabolic cylinder identification) In the standard notation of NIST DLMF 12.5.1 [DLMF],*
   $$f_p(y) \;=\; 2^{-p/2}\,e^{y^2/8}\,U\!\left(p - \tfrac{1}{2},\; \frac{y}{\sqrt{2}}\right).$$

**Proof.** Integrating the total derivative $\frac{d}{dt}(t^p e^{-yt - t^2}) = (p t^{p-1} - y t^p - 2 t^{p+1}) e^{-yt - t^2}$ from $0$ to $\infty$ gives $2 f_p'' - y f_p' - p f_p = 0$. Substituting $s = y t$ ($y > 0$) gives $f_p(y) = \frac{y^{-p}}{(p-1)!}\int_0^\infty s^{p-1} e^{-s} e^{-s^2/y^2}\,ds$; expanding $e^{-s^2/y^2}$ by Taylor's formula with bounded remainder yields $c_j = (-1)^j (p)_{2j}/j!$ (an asymptotic, generically divergent series).

For (8), substitute $t \mapsto -t$ in $f_p(-y)$ to obtain
$$(p - 1)!\bigl[f_p(y) - (-1)^p f_p(-y)\bigr] \;=\; \int_{-\infty}^\infty t^{p-1} e^{-yt - t^2}\,dt \;=\; (-\partial_y)^{p-1}\int_{-\infty}^\infty e^{-yt - t^2}\,dt \;=\; (-\partial_y)^{p-1}\bigl(\sqrt{\pi}\,e^{y^2/4}\bigr).$$
Dividing by $(p - 1)!$ proves (8). Since $\partial_y^{p-1}(e^{y^2/4}) \sim (y/2)^{p-1} e^{y^2/4}$ as $y \to +\infty$ and $(-1)^{p-1}/(-(-1)^p) = +1$, the leading growth coefficient of $f_p(-y)$ is $+\sqrt{\pi}/[2^{p-1}(p-1)!]$. For $m = 0, 1$, the polynomial solutions $h_2(y) = y^2 - 2$ and $h_1(y) = y$ have reduction-of-order partners $h(y)\int^y e^{s^2/4} h(s)^{-2}\,ds$ that also grow like $e^{y^2/4}$ on zero-free half-lines. Finally, changing variables $u = \sqrt{2}\,t$ in the integral representation $U(a, z) = \frac{e^{-z^2/4}}{\Gamma(a + 1/2)}\int_0^\infty u^{a-1/2} e^{-zu - u^2/2}\,du$ ([DLMF], 12.5.1) with $a = p - 1/2$ and $z = y/\sqrt{2}$ immediately gives $f_p(y) = 2^{-p/2} e^{y^2/8} U(p - 1/2, y/\sqrt{2})$. $\square$

*Scope remark*: Equation (8) is an exact **linear** real-axis connection coefficient under explicitly specified sector normalizations; it must not be mischaracterized as a nonlinear multi-end Borel–Stokes gluing constant. On a single positive half-axis, the convergent integral $f_p(y)$ already selects the unique decaying linear mode. For genuine infinite-order cylindrical ends satisfying Lu Wang's Theorem 1.1 [Wan16], uniqueness already forces the end to coincide with the cylinder, so no exponentially small gluing perturbation exists in that class; conversely, Lu Wang's Theorem 1.3 [Wan16] shows that finite-order non-rotational local ends do exist for every prescribed finite polynomial rate.

### 6.2 Positive Weighted Carleman Commutator Identity

Fix an angular mode $m \in \mathbb{Z}$ and denote the axial operator $L_m := \partial_y^2 - \frac{1}{2} y \partial_y + (1 - \frac{1}{2} m^2)$. Conjugating by the Gaussian weight $e^{y^2/8}$ puts $L_m$ into symmetric Schrödinger form:
$$H \;:=\; e^{-y^2/8} L_m e^{y^2/8} \;=\; \partial_y^2 + V_m(y), \qquad V_m(y) \;=\; \frac{5}{4} - \frac{m^2}{2} - \frac{y^2}{16}.$$

**Proposition 2 (Weighted Carleman Commutator Inequality).**
*For any $\tau > 1$, set $\phi(y) := \tau y^2 / 8$ and $\eta(y) := \phi'(y) = \tau y / 4$. Then for every smooth compactly supported function $v \in C_c^\infty(\mathbb{R})$,*
$$\|e^\phi H e^{-\phi} v\|_{L^2(\mathbb{R})}^2 \;\ge\; \tau\,\|v'\|_{L^2(\mathbb{R})}^2 + \frac{\tau(\tau^2 - 1)}{16}\,\|y v\|_{L^2(\mathbb{R})}^2. \tag{9}$$

**Proof.** Direct calculation splits $e^\phi H e^{-\phi} = A + B$ into its formal $L^2$-symmetric and skew-symmetric parts:
$$A \;=\; \partial_y^2 + \eta^2 + V_m, \qquad B \;=\; -2\eta \partial_y - \eta', \qquad A^* = A, \quad B^* = -B.$$
Integrating by parts on $v \in C_c^\infty(\mathbb{R})$ yields
$$\|(A + B)v\|_2^2 \;=\; \|Av\|_2^2 + \|Bv\|_2^2 + \langle (A^* B + B^* A)v, v \rangle \;=\; \|Av\|_2^2 + \|Bv\|_2^2 + \langle [A, B]v, v \rangle.$$
Let $W := \eta^2 + V_m = \frac{5}{4} - \frac{m^2}{2} + \frac{\tau^2 - 1}{16} y^2$. Since $\eta' = \tau/4$ is constant, the commutator evaluates exactly to
$$[\partial_y^2,\, -2\eta\partial_y - \eta'] = -4\eta'\partial_y^2 = -\tau\partial_y^2, \qquad [W,\, -2\eta\partial_y - \eta'] = 2\eta W' = \frac{\tau(\tau^2 - 1)}{16}\,y^2.$$
Hence $\langle [A, B]v, v \rangle = \tau\|v'\|_2^2 + \frac{\tau(\tau^2 - 1)}{16}\|y v\|_2^2$. Dropping the non-negative squares $\|Av\|_2^2 + \|Bv\|_2^2$ gives (9). Writing $\tau = 1 + h$ ($h > 0$), we have $\tau(\tau^2 - 1) = 2h + 3h^2 + h^3 > 0$. $\square$

*Scope remark*: While (9) allows interior cutoffs and Fourier summation on a half-axis, removing an outer cutoff produces boundary terms amplified by $e^{\tau y^2/8}$, which cannot be driven to zero for an unknown solution possessing only algebraic decay, nor does (9) absorb nonlinear remainders. We therefore do **not** present (9) as a substitute for Lu Wang's nonlinear unique continuation theorem [Wan16, Thm. 1.1].

### 6.3 Rotational Killing Flux Conservation and Global Obstructions

**Proposition 3 (Rotational Killing Flux Conservation).**
*Let $\Sigma^n \subset \mathbb{R}^{n+1}$ be a smooth self-shrinker, let $\varrho(X) := e^{-|X|^2/4}$, and let $K(X) := M X$ be any infinitesimal rotation around the origin ($M^T = -M$). Then*
$$\operatorname{div}_\Sigma\bigl(\varrho\,K^\top\bigr) \;=\; 0 \qquad \text{identically on } \Sigma.$$
*Consequently, the weighted flux $\int_{\Sigma \cap \{y = R\}} \varrho\,\langle K^\top, \nu_{\mathrm{bdry}}\rangle\,d\mathcal{H}^{n-1}$ is independent of $R$ along any smooth end, and vanishes identically on every cylindrical or conical end whose cross-sectional area and $|K|$ grow at most polynomially with $|X| \ge R$.*

**Proof.** Choosing an orthonormal tangent frame $\{e_i\}_{i=1}^n$ at $p \in \Sigma$, we compute
$$\operatorname{div}_\Sigma(K^\top) = \sum_{i=1}^n \langle D_{e_i}(K - K^\perp), e_i \rangle = \sum_{i=1}^n \langle M e_i, e_i \rangle + \langle K^\perp, \mathbf{H} \rangle = 0 - \frac{1}{2}\langle K^\perp, X^\perp \rangle,$$
where the tangential trace vanishes because $M$ is skew-symmetric and we used $\mathbf{H} = -\frac{1}{2} X^\perp$. Since $\nabla_\Sigma \varrho = -\frac{1}{2}\varrho X^\top$, we obtain
$$\operatorname{div}_\Sigma(\varrho K^\top) \;=\; \varrho\left(-\frac{1}{2}\langle X^\top, K^\top \rangle - \frac{1}{2}\langle X^\perp, K^\perp \rangle\right) \;=\; -\frac{1}{2}\varrho\,\langle X, M X \rangle \;=\; 0.$$
(By contrast, a constant translational vector $v \in \mathbb{R}^{n+1}$ yields $\operatorname{div}_\Sigma(\varrho v^\top) = -\frac{1}{2}\varrho \langle X, v \rangle \neq 0$.) Applying the divergence theorem to the compact slab between two cross-sections shows flux constancy; if cross-sectional area and $|K|$ grow at most polynomially while $|X| \ge R$, the Gaussian factor $e^{-R^2/4}$ drives the flux to $0$ as $R \to \infty$. $\square$

**Global Obstruction Diagnosis**: Proposition 3 explains why simple conservation laws cannot resolve Problem 5.1: every cylindrical end and every polynomial-growth conical end carries zero rotational flux, so flux summation across ends neither rules out mixed cylindrical–conical shrinkers nor constructs them. Likewise, translating a truncated Gaussian integral along a cylindrical end yields only a *lower* bound on Huisken's global entropy $\lambda(\Sigma) \ge \lambda(\mathbb{S}^1 \times \mathbb{R})$, never an upper bound below low-entropy classification thresholds, and an asymmetric compact core supplies no initial reflection ordering for moving planes. Bridging the remaining gap to Haslhofer Problem 5.1 requires quantitatively propagating **global complete embeddedness and compact-core topology** into the asymptotic tail—either proving an unassumed asymptotic expansion (without presupposing $C^{14}$ compactification) or deriving one-sidedness, cross-sectional intersection bounds, or global entropy control directly from embeddedness.

---

## 7. Primary Literature Matrix and Exact Boundaries

The following table aligns every primary source cited in this paper with its exact scope and logical boundary relative to Theorems 1–4 and Haslhofer Problem 5.1:

| Primary Source | Established Scope & Exact Reference | Boundary Relative to This Paper & Problem 5.1 |
|---|---|---|
| **Haslhofer** [Has26]; **Ilmanen** [Ilm98] | ICM 2026 Invited Lecture, SIAM **Vol. 4**, pp. 160–178 (`10.1137/25M1803383`, §5.1, Problem 5.1; `arXiv:2510.01355` p. 15); Ilmanen Lecture Notes **printed p. 37 (PDF p. 39)** & Footnote 3. | Defines Problem 5.1 (spatial cylindrical end of a complete embedded shrinker), explicitly distinct from backward-time tangent-flow uniqueness Conjecture 5.2; Footnote 3 records Angenent's conjectural desingularization. |
| **Lu Wang** [Wan14], [Wan16], [Wan16b] | *JAMS* 27 (2014), 613–638 (uniqueness of regular conical ends); *Crelle* 715 (2016), 207–230 (**Thm. 1.1** infinite-order cylindrical end uniqueness under bounded $C^2$ graphs with $r^\ell\|u\|_\infty \to 0$ $\forall \ell$; **Thm. 1.3** existence of non-rotational local ends on $S^{n-1} \times (R,\infty)$ for each finite rate $\ell$; **§4.1, Eq. (4.1) & Lemma 4.1** linear separation & slow modes $z^{2(1-\mu_j)}$); `arXiv:1610.04904` **Thm. 1.1** (finite-topology conical/cylindrical dichotomy). | Directly credited for the linear slow modes $m^2 - 2$, infinite-order cylindrical uniqueness, and finite-order local non-rotational ends. Our Theorem 3 adds the nonlinear 14th-order logarithmic resonance $\mathcal{R}(a)$ and $C^{14}$-compactified rigidity for $0 \le a < 167$. |
| **Cavalcante–Espinar** [CE16]; **Impera–Pigola–Rimoldi** [IPR18]; **Hieu–Duyen** [HD20] | [CE16] *BLMS* 48 (2016), 242–250 (**Thms. 1.2 & 1.3**: global interior AND exterior one-sided rigidity); [IPR18] `1803.02332` (**§2 Thm. A & Eqs. (4)–(7)**: global two-sided theorem + local radius identities (IPR)); [HD20] `2012.04509` (**§3.3** higher-codimension extension). | Directly credited for global two-sided rigidity and the local identities (IPR) that interface directly with our barrier at an angular minimum. None states the finite-annulus lower bound (3) with uncontrolled inner boundary $|Y| = a$. |
| **Colding–Minicozzi** [CM25] | Strong Frankel theorem, *Compositio Math.* 161 (2025), 947–958 (`10.1112/S0010437X24007747`; `arXiv:2306.08078`, **Cor. 0.5, Thms. 0.7 & 2.29**). | Global and large-ball one-sided rigidity; large-ball version requires hypotheses on the hypersurface inside the central ball and its boundary, whereas Theorem 1 works on an exterior annulus with uncontrolled inner boundary. |
| **Jonathan J. Zhu** [Zhu20] | `arXiv:2011.01633`, **§§4 & 6, Props. 4.3 & 4.8**: cylindrical Jacobi kernel decomposition, Gaussian Hermite moments $8$ and $64$, second-order projection obstruction, rotational gauge slice, and isolation in weighted topologies. | Directly credited for the whole-cylinder second-order obstruction and isolation theory. Our Theorem 4 supplies the exact fixed-axis radial-graph offset $-\frac{1}{4}\rho^2 h_2$ and resulting fourth-order tilt-coupled projection $8(\alpha + \rho^2/4)^2 = 0$. |
| **Colding–Minicozzi** [CM12], [CM15]; **Colding–Ilmanen–Minicozzi** [CIM15] | Entropy stability (*Ann. Math.* 175, 2012), uniqueness of cylindrical tangent flows & Łojasiewicz (*Ann. Math.* 182, 2015), large-ball cylindrical rigidity (`arXiv:1304.6356`). | Stability, temporal tangent flows, and large central-ball control do not imply global rigidity from a single spatial cylindrical end. |
| **Guang–Zhu** [GZ17]; **Brendle** [Bre16]; **Bernstein–Wang** [BW17] | [GZ17] `1603.09435` (rigidity under mean convexity in a large ball plus dimensional/entropy/quantitative hypotheses); [Bre16] `1411.4640` (proper embedding + vanishing intersection form / genus 0 classification); [BW17] `1504.01996`, **Cor. 1.2** (low global entropy gap). | None of these global hypotheses (large-ball mean convexity, genus zero, or low global entropy upper bound) follows automatically from possessing a single cylindrical end. |
| **Chodosh–Choi–Schulze** [CCS23]; **Chodosh–Choi–Mantoulidis–Schulze** [CCMS25] | [CCS23] `2302.08409`, **Lemma 3.6** (first eigenfunction decay and generic avoidance of non-cylindrical cylindrical-end shrinkers); [CCMS25] *Crelle* 2025 (`10.1515/crelle-2025-0064`). | First-eigenfunction decay differs from height expansion of $\Sigma$ itself; generic avoidance of non-cylindrical models does not rule out non-generic special shrinkers. |
| **Sun–Wang** [SW20]; **Choi–Haslhofer–Hershkovits** [CHH22]; **Choi–Haslhofer–Hershkovits–White** [CHHW22]; **Bamler–Kleiner** [BK24] | [SW20] `1811.05387` (fixed-genus bounded-entropy compactness); [CHH22] `1810.08467` & [CHHW22] *Invent. Math.* 2022 (ancient asymptotically cylindrical flows); [BK24] `2312.02106v3` (multiplicity one for 3D MCF). | End-count compactness, temporal ancient flows, and multiplicity-one tangent flows do not classify spatial ends of static shrinkers. |
| **Du–Zhu** [DZ25]; **Silva Neto** [SN26]; **Liu** [Liu26]; **Goel** [Goe26] | [DZ25] *Adv. Math.* 2025 (ancient-flow spectral quantization); [SN26] `2610.25831` (bi-rotational symmetry, invariant cylinders, crossing/conical ends); [Liu26] `2611.02303` (local blow-down to singular cone $C \times \mathbb{R}^k$ away from singular axis); [Goe26] `hexagonmath.org/2612.03106v2` (claims backward-time tangent-flow uniqueness Conjecture 5.2 without assuming Problem 5.1; not independently audited here). | None covers arbitrary asymmetric spatial cylindrical ends or the 14th-order resonance polynomial (5); [Goe26] targets Conjecture 5.2 rather than Problem 5.1. |
| **NIST DLMF** [DLMF] | Equation 12.5.1 (`https://dlmf.nist.gov/12.5.E1`), integral representation of parabolic cylinder functions $U(a, z)$. | Identifies the linear real-axis connection formula (8) explicitly as a real-parameter specialization of parabolic cylinder integrals. |

---

## 8. Exact Rational Verification and Reproducibility

All algebraic, symbolic, and formal-jet claims of this monograph are independently verified by the standalone, offline, Python 3.9+ standard-library script [`verify_haslhofer_p51_cylinder_rigidity.py`](verify_haslhofer_p51_cylinder_rigidity.py) (zero floating-point arithmetic, zero external dependencies, pure 7-bit ASCII, pure LF). Specifically:

- **Mechanized exact rational certificates**:
  1. Unrestricted 2-jet identity $\mathrm{div}_{\mathrm{EL}} = q G$ between Equations (1') and (1); inner/outer signed quotient $\sigma(q^2 - 1) = (q+1)h$; all-dimensional signed critical-point equation (3'); $3 \times 3$ generic-frame Sherman–Morrison axial inverse $B$; and annular barrier positivity identity $r^2 - 2\operatorname{tr} B = (r^2 - a^2) + (a^2 - 2k) + 2(k - \operatorname{tr} B)$.
  2. Complete formal Laurent–Fourier jet recursion $x^1 \dots x^{14}$ over $\mathbb{Q}[x, z, z^{-1}, a, B_+, B_-, \ell]/(x^{15})$ with independent symbolic $(a, B_+, B_-)$, solving via Equation (1') and checking every grade independently via Equation (1), certifying every entry of the complete even table $U_2, U_4, U_6, U_8, U_{10}, U_{12}$, zero early logarithms, the exact resonance polynomial $\mathcal{R}(a)$ in (5), exact annihilation of both PDEs upon adding $+x^{14}\ell\,\mathcal{R}(a)\cos 4\theta$, and the rational root bracket $167 < a_* < 168$.
  3. Whole-cylinder Hermite–Fourier eigenvalues $2 - n - m^2$, exact tilted-cylinder implicit solution (7) through $t^4$ satisfying (1), second-order kernel offset $-\frac{1}{4}\rho^2 h_2$, inverse-rotation chart differential, Gaussian moments $\langle h_2^2 \rangle = 8$ and $\langle h_2^3 \rangle = 64$, rotated fourth-order Hermite projection $8(\alpha + \rho^2/4)^2$, and explicit fixed-axis third-order correction yielding the same fourth-order obstruction.
  4. Real-axis connection identity (8) for $1 \le p \le 22$ via two independent polynomial computations, Laplace–Watson recurrence for $1 \le j \le 8$, symbolic Carleman symmetric–skew commutator $[A, B] = -\tau\partial_y^2 + \frac{\tau(\tau^2-1)}{16}y^2$, and $\tau = 1 + h$ coefficientwise positivity.
- **Analytical PDE theorems (not claimed as mechanized)**: Strong minimum principle on $\mathcal{A}_{a,b}$, analytic continuation and geodesic completeness in Theorem 1, $C^{14}([0, \varepsilon)_x; C^2(S^1))$ Taylor remainder and periodic ODE induction in Theorem 3, cross-sectional perturbation in Corollary 1, integral convergence in Proposition 1, $L^2$ integration by parts in Proposition 2, and divergence theorem in Proposition 3.

### Reproducible Execution Record

Tested on Windows x86-64 under CPython 3.9.13 with `PYTHONUTF8=0` in both `-B -S` and `-B -S -O` modes:

```sh
PYTHONUTF8=0 python -B -S verify_haslhofer_p51_cylinder_rigidity.py
PYTHONUTF8=0 python -B -S -O verify_haslhofer_p51_cylinder_rigidity.py
PYTHONUTF8=0 python -B -S verify_haslhofer_p51_cylinder_rigidity.py --tables
PYTHONUTF8=0 python -B -S -O verify_haslhofer_p51_cylinder_rigidity.py --tables
PYTHONUTF8=0 python -B -S verify_haslhofer_p51_cylinder_rigidity.py --mutate
PYTHONUTF8=0 python -B -S -O verify_haslhofer_p51_cylinder_rigidity.py --mutate
```

- **Script file**: `verify_haslhofer_p51_cylinder_rigidity.py` (`24,692` bytes, `628` lines, max width `111` cols), SHA-256 `19abebf87b7498de3bc183dc1601ecfbed9a60cac18b5e1995b74e85b0e86da7`.
- Across all $6$ executions: exit code `0`, `0` bytes on `stderr`, and byte-identical ASCII/LF `stdout` between `-B -S` and `-B -S -O`:

| Mode | `stdout` Bytes | Shared Dual-Mode `stdout` SHA-256 |
|---|---:|---|
| Default (no flags) | `346` | `20fc4a47b6deb4f4e063f450868f710dbaa965acaef36698c6081461d26436ff` |
| `--tables` (complete $U_2 \dots U_{12}$) | `1,129` | `a1fd1f003229e871f9a164cbaa5e5754a7e1c4d297a73a2e911c73164270467a` |
| `--mutate` (`41/41` physical source mutants killed) | `395` | `9a3b0f1865fde1b8f9b77d01786a562bc95ff88e2b9bce9492953f23afcb978a` |

Each of the $41$ physical single-edit semantic mutations writes an isolated temporary `.py` file and runs it in a child subprocess under the identical interpreter flags (`-B -S` or `-B -S -O`, `PYTHONUTF8=0`), counting a kill only if the subprocess exits non-zero with `RuntimeError: FAIL:` on `stderr` and empty `stdout` (excluding syntax or import errors).

---

## References

- **[BK24]** R. Bamler and B. Kleiner, *Multiplicity one for mean curvature flow of surfaces*, `arXiv:2312.02106v3` (2024).
- **[BW17]** J. Bernstein and L. Wang, *A topological property of asymptotically conical self-shrinkers of small entropy*, *Duke Math. J.* **166** (2017), no. 3, 403–435, `arXiv:1504.01996` (Corollary 1.2).
- **[Bre16]** S. Brendle, *Embedded self-similar shrinkers of genus 0*, `arXiv:1411.4640` (vanishing intersection form classification).
- **[CE16]** M. P. Cavalcante and J. M. Espinar, *Bull. London Math. Soc.* **48** (2016), 242–250 (`doi:10.1112/blms/bdv099`, Theorems 1.2 & 1.3).
- **[CCMS25]** O. Chodosh, K. Choi, C. Mantoulidis, and F. Schulze, *Mean curvature flow with generic initial data II*, *J. Reine Angew. Math.* **835** (2026), 219–232, `doi:10.1515/crelle-2025-0064`.
- **[CCS23]** O. Chodosh, K. Choi, and F. Schulze, *Mean curvature flow with generic initial data*, `arXiv:2302.08409` (Lemma 3.6).
- **[CHH22]** K. Choi, R. Haslhofer, and O. Hershkovits, *Ancient low-entropy flows*, `arXiv:1810.08467`.
- **[CHHW22]** K. Choi, R. Haslhofer, O. Hershkovits, and B. White, *Ancient asymptotically cylindrical flows and applications*, *Invent. Math.* **229** (2022), no. 1, 139–241, `doi:10.1007/s00222-022-01103-2`.
- **[CIM15]** T. H. Colding, T. Ilmanen, and W. P. Minicozzi II, *Rigidity of generic singularities of mean curvature flow*, `arXiv:1304.6356`.
- **[CM12]** T. H. Colding and W. P. Minicozzi II, *Generic mean curvature flow I: generic singularities*, *Ann. of Math.* **175** (2012), 755–833, `doi:10.4007/annals.2012.175.2.7`.
- **[CM15]** T. H. Colding and W. P. Minicozzi II, *Uniqueness of blowups and Łojasiewicz inequalities*, *Ann. of Math.* **182** (2015), 221–285, `doi:10.4007/annals.2015.182.1.5`.
- **[CM25]** T. H. Colding and W. P. Minicozzi II, *Strong Frankel theorem for self-shrinkers*, *Compositio Math.* **161** (2025), 947–958 (`doi:10.1112/S0010437X24007747`; `arXiv:2306.08078`, Cor. 0.5, Thms. 0.7 & 2.29).
- **[DLMF]** NIST Digital Library of Mathematical Functions, *Parabolic Cylinder Functions*, §12.5, Equation 12.5.1 (`https://dlmf.nist.gov/12.5.E1`).
- **[DZ25]** Wenkui Du and Jingze Zhu, *Spectral quantization for ancient asymptotically cylindrical flows*, *Adv. Math.* **479** (2025), Paper No. 110422, `doi:10.1016/j.aim.2025.110422`.
- **[Goe26]** Dave Goel, *Tangent Flows Are Unique at All Singular Times in Surface Mean Curvature Flow*, HexagonMath `2612.03106v2` (2026), `doi:10.5281/zenodo.25308404` (preprint addressing Conjecture 5.2 without assuming Problem 5.1; not independently audited here).
- **[GZ17]** Q. Guang and J. J. Zhu, *Rigidity and curvature estimates for graphical self-shrinkers*, *Int. Math. Res. Not. IMRN* **2018**, no. 20, 6406–6425, `arXiv:1603.09435`.
- **[Has26]** R. Haslhofer, *Mean Curvature Flow through Singularities*, in *Proceedings of the International Congress of Mathematicians 2026*, SIAM, **Volume 4: Invited Lectures (Sections 5–8)**, pp. 160–178 (`doi:10.1137/25M1803383`; `arXiv:2510.01355`, p. 15, §5.1, Problem 5.1).
- **[HD20]** D. T. Hieu and N. T. Duyen, *Higher-codimension cylindrical halfspace-type rigidity*, `arXiv:2012.04509`, §3.3.
- **[Ilm98]** T. Ilmanen, *Lectures on Mean Curvature Flow and Related Equations*, printed p. 37 (PDF p. 39), `https://math.jhu.edu/~js/Math745/ilmanen.mcflow.pdf#page=39`.
- **[IPR18]** D. Impera, S. Pigola, and M. Rimoldi, *Two-sided cylindrical rigidity and local radius identities*, `arXiv:1803.02332`, §2, Theorem A and Equations (4)–(7).
- **[Liu26]** Yile Liu, *Uniqueness of self-shrinking ends asymptotic to a cylindrical cone*, `arXiv:2611.02303v1` (2026).
- **[SN26]** G. Silva Neto, *Bi-rotational self-shrinkers and invariant cylinders*, `arXiv:2610.25831`.
- **[SW20]** A. Sun and Z. Wang, *Compactness of self-shrinkers with fixed genus and bounded entropy*, `arXiv:1811.05387`.
- **[Wan14]** L. Wang, *Uniqueness of self-similar shrinkers with asymptotically conical ends*, *J. Amer. Math. Soc.* **27** (2014), 613–638 (`arXiv:1110.0450`).
- **[Wan16]** L. Wang, *Uniqueness of self-similar shrinkers with asymptotically cylindrical ends*, *J. Reine Angew. Math. (Crelle)* **715** (2016), 207–230 (`doi:10.1515/crelle-2014-0006`; Theorems 1.1 & 1.3, §4.1, Eq. (4.1) & Lemma 4.1).
- **[Wan16b]** L. Wang, *Asymptotic structure of self-shrinkers with finite topology*, `arXiv:1610.04904`, Theorem 1.1.
- **[Zhu20]** J. J. Zhu, *Cylindrical Jacobi kernel, second-order obstruction, and isolation*, `arXiv:2011.01633`, §§4 & 6, Propositions 4.3 & 4.8.

# A Bishop Dichotomy for Powers of a Real-Linear Coordinate

## Abstract

We settle Conjecture 1.10 of Gorai, Karak, and Mondal (arXiv:2607.17016v1) for real surfaces in $\mathbb{C}^2$ locally defined as graphs $w = (z + t\bar{z})^k + R(z)$ of any integer order $k \ge 3$ with $R \in C^k$ and $R = o(|z|^k)$, bridging the full missing parameter ranges $1/(k-2) \le t < 1$ and $1 < t \le \csc(\pi/k)$ for general perturbed graphs. For $t > 1$, we extract a local $k$-th root of the graphing function, extend it to a global $C^1$ orientation-reversing diffeomorphism of $\mathbb{C}$, and apply the finite-fiber polynomial approximation theorem of O'Farrell and Preskenis to deduce local polynomial convexity. For $0 < t < 1$, we construct an auxiliary index-one graph whose real part is strictly subharmonic on a punctured neighborhood; pullback by squaring makes the auxiliary graph $C^2$ at the origin with vanishing $2$-jet, even for odd $k$ where the homogeneous model has a nonintegral angular exponent. Pushing forward the analytic discs supplied by Wiegerinck's theorem via a polynomial map yields analytic discs attached to every sufficiently small ball section of the original graph. Neither branch requires real analyticity. The parabolic threshold $t = 1$ is excluded.

## 1. Statement and Context

Let $L(z) = z + t\bar{z}$ with $t > 0$, let $k \ge 3$ be an integer, and let $f = L^k + R$ on a neighborhood of $0 \in \mathbb{C}$, where $R$ is complex-valued of class $C^k$ and $R(z) = o(|z|^k)$ as $z \to 0$. Write $S_f = \{(z, f(z))\}$ for the graph of $f$ in $\mathbb{C}^2$. For a compact set $K \subset \mathbb{C}^2$, its polynomial hull $\widehat{K}$ consists of all $x \in \mathbb{C}^2$ such that $|P(x)| \le \sup_K |P|$ for every holomorphic polynomial $P \in \mathbb{C}[z, w]$. By an *analytic disc* we mean a nonconstant holomorphic map $\mathbb{D} \to \mathbb{C}^2$ that extends continuously to $\overline{\mathbb{D}}$.

**Theorem 1.** Let $k \ge 3$ and $f = (z + t\bar{z})^k + R$ with $R \in C^k$ and $R = o(|z|^k)$.
1. If $t > 1$, then $S_f$ is locally polynomially convex at the origin; indeed, holomorphic polynomials are uniformly dense in $C(K)$ on every compact subset $K$ of a sufficiently small patch of $S_f$.
2. If $0 < t < 1$, then for every sufficiently small closed Euclidean ball $\overline{B}_\rho$ centered at $0 \in \mathbb{C}^2$, the polynomial hull $\widehat{S_f \cap \overline{B}_\rho}$ contains an analytic disc with boundary in $S_f \cap \overline{B}_\rho$ that is not contained in $S_f$.

**Context relative to prior work.** This resolves Conjecture 1.10 of Gorai, Karak, and Mondal [1]. Earlier results in [1] proved local polynomial convexity on the high side for $t > \csc(\pi/k)$ (Theorem 1.7), local nonconvexity on the low side for $0 < t < 1/(k-2)$ together with stronger disc-family/hull-filling conclusions on $0 < t < \min(1/(k-2), \sin(\pi/k))$ (Theorem 1.5), and treated the homogeneous quartic on a further range (Theorem 1.6); in addition, the cubic case $k = 3$ on the low side (converted to Gorai's normal form via $w \mapsto (w - z^3)/(3t)$) was previously studied with finer hull descriptions in [4]. The new contribution here is complete coverage of all parameters $t \in (0, 1) \cup (1, \infty)$ for all degrees $k \ge 3$ and general $C^k$ perturbations $R = o(|z|^k)$. The theorem makes no assertion at the parabolic value $t = 1$ and does not describe the full hull or its regularity.

## 2. Derivative Bookkeeping

Call a function on a punctured disc about $0 \in \mathbb{C}$ *small of order $d$ through $s$ derivatives* if every real partial derivative of order $\ell \le s$ is $o(|z|^{d-\ell})$ as $z \to 0$; the corresponding *bounded* notion replaces $o$ by $O$.

Expanding $R \in C^k$ along real rays $r \xi$ ($|\xi| = 1$, $r \downarrow 0$) via Taylor's theorem gives $R(r\xi) = \sum_{j=0}^k r^j P_j(\xi) + o(r^k)$, where each $P_j$ is real-homogeneous of degree $j$. Since $R = o(|z|^k)$, dividing by the lowest potentially nonzero power of $r$ along each ray forces $P_j \equiv 0$ for all $0 \le j \le k$, so the entire $k$-jet of $R$ at $0$ vanishes. Applying Taylor–Peano to each partial derivative $D^\alpha R$ with $|\alpha| = \ell < k$ yields $D^\alpha R(z) = o(|z|^{k-\ell})$; for $|\alpha| = k$, continuity of $D^\alpha R$ with $D^\alpha R(0) = 0$ gives $D^\alpha R(z) = o(1)$. Thus $R$ is small of order $k$ through $k$ derivatives.

For $t \neq 1$, writing $L(X + iY) = (1+t)X + i(1-t)Y$ gives $|L(z)| \ge |1-t|\,|z|$. On $\mathbb{C} \setminus \{0\}$, $L^{-k}$ is smooth and real-homogeneous of degree $-k$, so by compactness of the unit circle its derivatives of order $\ell$ are $O(|z|^{-k-\ell})$ (at fixed $t \neq 1$). By Leibniz's rule, $e := R/L^k$ is small of order $0$ through $k$ derivatives. Shrinking the disc so that $|e| \le 1/2$, for any fixed real exponent $a$, the analytic branch of $(1 + e)^a - 1$ vanishing at $e = 0$ has bounded derivatives on $|e| \le 1/2$; by the chain rule, every term at order $\ell > 0$ is a product of differentiated factors $D^{\alpha_i} e$ ($|\alpha_i| \ge 1$, $\sum |\alpha_i| = \ell$), so $(1+e)^a - 1$ is also small of order $0$ through $k$ derivatives.

Inductively, a function on a punctured disc that is bounded of order $b > s$ through $s$ derivatives (or small of order $b \ge s$ through $s$ derivatives) extends by $0$ at the origin to a $C^s$ function with vanishing $s$-jet: at each order, the previous derivative is $o(|z|)$ and therefore differentiable at $0$ with derivative $0$, while the punctured derivative of the next order tends to $0$.

## 3. The Direction-Reversing Case ($t > 1$)

Assume $t > 1$. On a small punctured disc where $|e| \le 1/2$, set $h(z) := L(z)(1 + e(z))^{1/k}$ (using the principal branch) and extend by $h(0) = 0$, so $h^k = f$. Writing $h = L + E$ with $E = L((1+e)^{1/k} - 1)$, Section 2 gives $E = o(|z|)$ and $DE = o(1)$, so $h$ is $C^1$ across $0$ with $Dh(0) = L$. Note that $L$ has real singular values $t + 1$ and $t - 1$, conorm $t - 1 > 0$, and real Jacobian determinant $1 - t^2 < 0$.

Fix a smooth cutoff $\chi$ equal to $1$ on $|z| \le 1$ and $0$ on $|z| \ge 2$, set $\chi_r(z) := \chi(z/r)$ for small $r > 0$ (with $2r$ inside the patch), and extend $H := L + \chi_r E$ to all of $\mathbb{C}$ by $H = L$ outside $|z| \le 2r$. Let $\| \cdot \|_{\mathrm{op}}$ denote the real Euclidean induced operator norm on $2 \times 2$ real matrices. Since $D\chi_r = O(1/r)$ is supported on $r \le |z| \le 2r$ where $E = o(r)$ and $DE = o(1)$, we have $\delta_r := \sup_{\mathbb{C}} \|D(\chi_r E)\|_{\mathrm{op}} \to 0$ as $r \downarrow 0$. Choose $r > 0$ small enough that $\delta_r < t - 1$. Integrating $D(\chi_r E)$ along line segments yields $|(\chi_r E)(x) - (\chi_r E)(y)| \le \delta_r |x - y|$, and hence
$$
|H(x) - H(y)| \ge (t - 1 - \delta_r)|x - y| \qquad (\forall x, y \in \mathbb{C}).
$$
The same conorm bound applies pointwise along the homotopy $L + s D(\chi_r E)$ ($0 \le s \le 1$), so $DH$ is everywhere nonsingular with strictly negative real determinant. Thus $H$ is injective, open by the inverse function theorem, and proper (since $H = L$ outside a compact set), hence closed; connectedness of $\mathbb{C}$ implies that $H : \mathbb{C} \to \mathbb{C}$ is a global $C^1$ orientation-reversing diffeomorphism with $H^{-1}(0) = \{0\}$.

We now invoke the finite-fiber approximation theorem of O'Farrell and Preskenis [2, pp. 529–530] (specifically the consequence on p. 530 for $\mathbb{C}[\phi, p(\psi)]$ with opposite-orientation plane diffeomorphisms): for a continuous proper map $F : \mathbb{C} \to \mathbb{C}$ and a closed exceptional set $E_0 \subset \mathbb{C}$ with empty interior and no bounded complementary components, if $F$ is locally $C^1$, nonsingular, and orientation-reversing off $E_0$, and if there is a fixed integer $m_0 \ge 1$ such that for every $a \notin E_0$ the fiber $F^{-1}(F(a))$ lies outside $E_0$ and has cardinality $m_0$, then polynomials in $z$ and $F(z)$ are dense in $C(\mathbb{C})$ in the compact-open topology. Apply this to $F(z) := H(z)^k$ with $E_0 = \{0\}$ and $m_0 = k$: properness holds by composition; every nonzero value has $k$ distinct $k$-th roots and hence $k$ distinct preimages under $H$, none at $0$; and off $0$, $\det_{\mathbb{R}} DF = |k H^{k-1}|^2 \det_{\mathbb{R}} DH < 0$.

Consequently, for any compact set $A$ contained in the uncut disc $|z| \le r$, extending any continuous function from $A$ to $\mathbb{C}$ via Tietze's theorem shows that polynomials in $z$ and $f$ are uniformly dense in $C(A)$. Identifying the compact graph $\Gamma_A$ over $A$ with $A$ gives $P(\Gamma_A) = C(\Gamma_A)$, whose maximal ideal space consists solely of point evaluations on $\Gamma_A$; hence $\widehat{\Gamma_A} = \Gamma_A$. In particular, for every sufficiently small closed Euclidean ball $\overline{B}_\rho$ about $0 \in \mathbb{C}^2$, the compact graph section $S_f \cap \overline{B}_\rho$ projects into $|z| \le r$ and is therefore polynomially convex. This proves part (1).

## 4. The Positive-Index Case ($0 < t < 1$)

Assume $0 < t < 1$. Set
$$
m := \lfloor k/2 \rfloor \ge 1, \qquad b := k - 2m \in \{0, 1\}, \qquad p := \frac{k}{m} = 2 + q, \qquad q \in [0, 1]
$$
(specifically $q = 0$ for even $k \ge 4$, $q = 1$ for $k = 3$, and $q = 1/m \in (0, 1/2]$ for odd $k \ge 5$). For $Z \neq 0$, put $u := t \bar{Z}/Z$ (so $|u| = t < 1$ and $\Re(1+u) \ge 1 - t > 0$) and define $A(Z) := Z^2 (1 + u)^p$ using the principal logarithm on the right half-plane. Pulling back by $Z = x^2$, define on a small disc about $0 \in \mathbb{C}$
$$
G_0(x) := A(x^2) = x^4 \left(1 + t \frac{\bar{x}^2}{x^2}\right)^p, \qquad
G(x) := G_0(x)\bigl(1 + e(x^2)\bigr)^{1/m}, \qquad G(0) := 0.
$$
With the holomorphic polynomial map $T(x, v) := (x^2, x^{2b} v^m)$ (where $x^0 \equiv 1$ when $b = 0$), we obtain an exact algebraic identity of graphs across $0$:
$$
T(x, G(x)) = \bigl(x^2,\ x^{2b} G(x)^m\bigr) = \bigl(Z,\ Z^{b + 2m}(1 + t\bar{Z}/Z)^k (1 + e(Z))\bigr) = (Z, f(Z)).
$$
(Note that $T$ is a polynomial map rather than a finite proper cover: when $b = 1$, $T$ collapses the entire vertical line $\{x = 0\}$ to $(0, 0)$, which causes no difficulty below.)

**$C^2$ regularity.** Since $\Re(1 + t \bar{x}^2/x^2) \ge 1 - t > 0$, $G_0$ is smooth on $\mathbb{C} \setminus \{0\}$ and positively homogeneous of real degree $4$, so $D^\ell G_0 = O(|x|^{4-\ell})$ for every $\ell \ge 0$. In particular, $G_0$ extends to $0$ as a $C^2$ function with vanishing $2$-jet (for all $k \ge 3$, including odd degrees where $G_0$ is not $C^4$). Write $B(Z) := (1 + e(Z))^{1/m} - 1$ and $U(x) := B(x^2)$. By Section 2, $B$ is small of order $0$ through $k \ge 2$ derivatives, so by the chain rule for every pair of real coordinate directions $i, j$:
$$
U_i = DB(x^2) P_i = o(|x|^{-2}) O(|x|) = o(|x|^{-1}), \qquad
U_{ij} = D^2 B(x^2)[P_i, P_j] + DB(x^2) P_{ij} = o(|x|^{-4}) O(|x|^2) + o(|x|^{-2}) O(1) = o(|x|^{-2}),
$$
where $P(x) = x^2$. Hence $G - G_0 = G_0 U$ satisfies $D^\ell(G - G_0) = o(|x|^{4-\ell})$ for $0 \le \ell \le 2$ (including all pure and mixed second partials), so $G$ extends as a $C^2$ function across $0$ with vanishing $2$-jet.

**Isolated index-one complex point.** Off $0$, direct Wirtinger differentiation using $u_{\bar{Z}} = t/Z$ and $u_Z = -u/Z$ yields
$$
A_{\bar{Z}} = p t Z (1 + u)^{p-1}, \qquad
A_{Z\bar{Z}} = p t (1 + u)^{p-2}\bigl((1 + u) - (p - 1)u\bigr) = p t (1 + u)^q (1 - q u).
$$
Pulling back via the holomorphic map $Z = x^2$ multiplies $\partial_{\bar{Z}}$ by $2\bar{x}$ and $\partial_{Z\bar{Z}}$ by $4|x|^2$, giving
$$
G_{\bar{x}} = 2 p t |x|^2 x (1 + u)^{p-1} + o(|x|^3).
$$
Because $|u| = t < 1$, $(1+u)^{p-1}$ has a continuous logarithm on $|u| = t$ and modulus bounded below by $(1 - t)^{p-1} > 0$. Thus $G_{\bar{x}} \neq 0$ on a sufficiently small punctured disc, and its winding number around a small positively oriented circle is $+1$. For a complex-valued graph $(x, G(x))$, the complex determinant of the oriented real tangent frame $(1, G_X), (i, G_Y)$ is $G_Y - i G_X = -2i G_{\bar{x}}$, so $0$ is an isolated CR singularity of index $j = 1$.

**Strict subharmonicity of $\Re G$.** For any $u$ with $|u| = t < 1$ and any $q \in [0, 1]$, both $1 + u$ and $1 - q u$ lie in the open right half-plane. When $\Im u \ge 0$, we have $\alpha := \arg(1+u) \in [0, \pi/2)$ and $\beta := \arg(1-qu) \in (-\pi/2, 0]$, whence $-\pi/2 < \beta \le q\alpha + \beta \le q\alpha < \pi/2$ (and symmetrically for $\Im u \le 0$ by complex conjugation). Thus $\Re[(1+u)^q(1-qu)] > 0$ everywhere on the compact circle $|u| = t$, with a positive minimum for each fixed $k, t$. (In fact, expanding $(1-v)^q(1+qv) = 1 + \sum_{n\ge 2} d_n v^n$ with $v = -u$ gives $d_n \le 0$ for all $n \ge 2$ and $\sum_{n\ge 2} |d_n| \le 1$, yielding the explicit uniform lower bound $\Re[(1+u)^q(1-qu)] \ge 1 - t^2 > 0$.) Consequently,
$$
\frac{1}{4}\Delta(\Re G) = (\Re G)_{x\bar{x}} = 4 p t |x|^2 \Re\bigl[(1+u)^q(1-qu)\bigr] + o(|x|^2) > 0
$$
on a small punctured disc about $0$, so $\Re G$ is strictly subharmonic there.

**Attachment and pushforward of analytic discs.** We apply Wiegerinck's Theorem 3.1 [3, pp. 906–907]: for a $C^s$ ($s \ge 2$) graphing function over a disc about $0$ with an isolated complex point of index $0 < j < s$ such that $\Re(G(x)/x^{j-1})$ is strictly subharmonic on a punctured neighborhood of $0$, for every sufficiently small base radius $\delta > 0$ the polynomial hull of the cutoff graph $\Gamma_{G,\delta} := \{(x, G(x)) : |x| \le \delta\}$ contains an analytic disc attached to $\Gamma_{G,\delta}$. Taking $s = 2$ and $j = 1$ (no division by $x^{j-1}$ and no $C^3$ or $C^4$ assumption is needed), fix any sufficiently small target ball radius $\rho > 0$ downstairs, and choose $\delta > 0$ small enough that $|x| \le \delta$ implies $\|(x^2, f(x^2))\| < \rho$ (and lies inside the patch where $f_{\bar{z}} \neq 0$ off $0$). Let $(a, h) : \overline{\mathbb{D}} \to \mathbb{C}^2$ be a nonconstant analytic disc attached to $\Gamma_{G,\delta}$ given by Wiegerinck's theorem. Then $a$ cannot be constant (otherwise $h = G(a)$ would be constant on $\partial \mathbb{D}$ and hence on $\mathbb{D}$), so $g := a^2$ is also nonconstant by the open mapping theorem. Thus $\Phi := T \circ (a, h) = (g, h_1)$ is a nonconstant analytic disc whose boundary lies in $S_f \cap \overline{B}_\rho$. Composing $\Phi$ with every holomorphic polynomial $P \in \mathbb{C}[z, w]$ and applying the maximum modulus principle shows that $\Phi(\overline{\mathbb{D}}) \subset \widehat{S_f \cap \overline{B}_\rho}$. Finally, $\Phi(\mathbb{D})$ cannot lie entirely inside $S_f$: on the small punctured patch, $|k t L^{k-1}| \ge k t (1-t)^{k-1} |z|^{k-1}$ dominates $R_{\bar{z}} = o(|z|^{k-1})$, so $f_{\bar{z}} \neq 0$ off $0$; if $h_1 = f \circ g$ held on $\mathbb{D}$, then $0 = \partial_{\bar{\zeta}} h_1 = f_{\bar{z}}(g) \overline{g'}$ would contradict the existence of points in $\mathbb{D}$ with $g(\zeta) \neq 0$ and $g'(\zeta) \neq 0$. This proves part (2).

## 5. Power-Map Interpretation for the Homogeneous Union

Consider the finite proper holomorphic map $\pi(z, v) := (z, v^k)$ (distinct from the non-proper map $T$ in Section 4). For the homogeneous model $f_0 = L^k$, the preimage $U := \pi^{-1}(S_{f_0})$ is the union of the $k$ totally real planes $v = \omega^j L(z)$ ($\omega = e^{2\pi i/k}$), meeting pairwise only at $0$ when $t \neq 1$; for perturbed graphs $f = L^k(1+e)$, $\pi^{-1}(S_f)$ consists of the $k$ root sheets $v = \omega^j L(z)(1+e)^{1/k}$.

For every compact $K \subset \mathbb{C}^2$, one has $\widehat{\pi^{-1}(K)} = \pi^{-1}(\widehat{K})$. As a proper-map consequence, this follows directly from Stout [5, Theorem 1.3.9] (reproduced in [1, Result 2.2]): the hull $C := \widehat{\pi^{-1}(K)}$ is invariant under the cyclic deck rotations $(z, v) \mapsto (z, \omega v)$, so $C = \pi^{-1}(\pi(C))$, while $\pi(C)$ is polynomially convex and contains $K$, hence contains $\widehat{K}$. We also record an elementary self-contained proof via cyclic fiber sums: $\widehat{\pi^{-1}(K)} \subseteq \pi^{-1}(\widehat{K})$ holds by composition with polynomials; conversely, if $y \in \mathbb{C}^2$ is separated from $\pi^{-1}(K)$ by a rescaled polynomial $Q$ with $|Q(y)| > 1 \ge \sup_{\pi^{-1}(K)} |Q|$, then for each $n \ge 0$ the fiber sum $s_n(z, w)$ of $Q^n$ over $\pi^{-1}(z, w)$ (counted with multiplicity, descending to $k \sum_{k \mid j} c_{ij} z^i w^{j/k}$ when $Q^n = \sum c_{ij} z^i v^j$) is a polynomial bounded by $k$ on $K$, whereas $\sum_{n \ge 0} s_n(\pi(y)) s^n = \sum_\ell (1 - \lambda_\ell s)^{-1}$ over the fiber values $\lambda_\ell$ has a nonremovable pole inside $|s| < 1$ (since equal summands add with positive multiplicity), forcing $|s_n(\pi(y))| > k$ for some $n$ and separating $\pi(y)$ from $K$.

Applying this identity to the homogeneous union $U = \pi^{-1}(S_{f_0})$ yields local ball conclusions without inferring union convexity from pairwise convexity:
- For $t > 1$, let $K$ be a compact polynomially convex section of $S_{f_0}$ containing a relative neighborhood of $0$ in $S_{f_0}$. By continuity, for sufficiently small $r > 0$ we have $\pi(U \cap \overline{B}_r) \subset K$, so $U \cap \overline{B}_r = \pi^{-1}(K) \cap \overline{B}_r$ is the intersection of two compact polynomially convex sets and is hence polynomially convex.
- For $0 < t < 1$, fix any small $r > 0$ and pick $\eta > 0$ small enough that $\eta^2 + \eta^{2/k} \le r^2$, so that $K := S_{f_0} \cap \overline{B}_\eta$ satisfies $\pi^{-1}(K) \subset U \cap \overline{B}_r$. By Theorem 1(2), some point $a \in \widehat{K}$ lies outside $S_{f_0}$; every lift of $a$ lies in $\widehat{\pi^{-1}(K)} \subset \widehat{U \cap \overline{B}_r}$ and outside $U$, so $U \cap \overline{B}_r$ is not polynomially convex.

## References

[1] S. Gorai, S. Karak, and G. M. Mondal, *Certain real surfaces in $\mathbb{C}^2$ with degenerated CR singularities*, arXiv:2607.17016v1 (2026), Theorems 1.5–1.7, Result 2.2, and Conjecture 1.10.

[2] A. G. O'Farrell and K. J. Preskenis, *Uniform approximation by polynomials in two functions*, Math. Ann. 284 (1989), 529–535.

[3] J. Wiegerinck, *Local polynomially convex hulls at degenerated CR singularities of surfaces in $\mathbb{C}^2$*, Indiana Univ. Math. J. 44 (1995), 897–915. doi:10.1512/iumj.1995.44.2014.

[4] S. Gorai, *Local polynomial convexity of the union of three totally-real surfaces at an isolated intersection*, Ann. Inst. Fourier (Grenoble) 67 (2017), 1605–1635. doi:10.5802/aif.3796.

[5] E. L. Stout, *Polynomial Convexity*, Progress in Mathematics 261, Birkhäuser, Boston, 2007, Theorem 1.3.9.

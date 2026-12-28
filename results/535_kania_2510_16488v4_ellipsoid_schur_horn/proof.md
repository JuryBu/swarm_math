# Equal Diagonals with a Prescribed Barycentre

## Abstract

We solve Problem 6.1 of Tomasz Kania (*Parallelepipeds of maximal facet area and total edge length in ellipsoids, through prescribed boundary points*, Results Math. **81** (2026), 186; [arXiv:2510.16488v4](https://arxiv.org/abs/2510.16488v4)), characterizing orthogonal equal-diagonalization of a real symmetric matrix when the sum of the orthonormal basis vectors is prescribed. On the two-sphere ($n=3$) the admissible locus is an explicit quartic whose topology bifurcates from four disjoint circles to a connected four-valent graph with eight vertices and sixteen edges when the middle centered eigenvalue vanishes. In dimension four, admissibility is equivalent to the intersection of two explicit quadrics on $S^2$, yielding an explicit quantifier-free finite sign inequality in the input data alone. For the principal-axis problem ($b=0$), every traceless compression is admissible if and only if $n$ is even -- proved via ordinary real Schur--Horn without any Hadamard-order assumption, which also implies symmetric doubly stochastic realizability of every normalized Suleĭmanova spectrum of arbitrary even order -- whereas every odd dimension admits explicit rank-one obstructions. For all dimensions, we establish a finite coefficient-sign decision test on the complete marked-spectrum invariants $(p_D, q_{D,y})$, a sharp fixed-spectrum radius formula via real-rooted primitives (exhibiting strict separation $R^2 = 8/3 < 3$ in dimension five), and a stronger directional moment test for uniaxial compressions.

---

## 1. The Simplex and Its Marked Orbit

Let $C = C^t \in \mathbb{R}^{n \times n}$, $|y| = 1$, $n \ge 3$, and $d = n - 1$. We seek an orthogonal matrix $U \in O(n)$ such that $U^t y = \mathbf{1}/\sqrt{n}$ and $U^t C U$ has constant diagonal. For positive definite $C$, Kania [1, Proposition 5.2] identifies the image of the admissible locus under $y \mapsto C^{-1/2} y$ with the set of prescribed boundary vertices of the ellipsoid $\{x : x^t C^{-1} x = 1\}$ admitting an inscribed parallelepiped of **global** maximal facet area. Subtracting a scalar multiple of $I$ from $C$ changes nothing.

Write $P = I - y y^t$, $H = y^\perp$, $b = P C y$, and $A = (P C P)|_H - \frac{\operatorname{tr}((P C P)|_H)}{d} I_H$. The columns of $U$ are precisely
$$u_i = n^{-1/2}\bigl(y + \sqrt{d}\, w_i\bigr), \qquad w_i \cdot w_j = -\frac{1}{d}\quad (i \ne j),\quad |w_i| = 1,\quad w_i \in H.$$
Indeed, these formulas reproduce the identity Gram matrix in both directions. The regular simplex $\{w_i\}$ spans $H$, sums to zero, and has frame operator $(n/d) I_H$ by its Gram matrix. The constant-diagonal requirement becomes
$$w_i^t A w_i + \frac{2}{\sqrt{d}}\, b \cdot w_i = 0 \qquad (i = 1, \dots, n). \tag{1}$$
The normal scalar $y^t C y$ and the scalar part of the compression cancel identically. Conversely, every real pair $(A, b)$ with $\operatorname{tr}(A) = 0$ arises from a positive definite $C$ by adding a sufficiently large scalar to the block matrix.

Set $e = \mathbf{1}/\sqrt{n}$, $E = e^\perp$, and $J = I - e e^t$. The reference regular simplex in $E$ is $\{\sqrt{n/d}\, J e_i\}_{i=1}^n$ (where $e_i$ are standard coordinate vectors). Transporting $(A, b)$ to $E$ via any isometry $H \to E$ and extending the transported operator $M$ by zero on $e$, equation (1) becomes
$$b' = -\frac{\sqrt{n}}{2} \operatorname{diag}(M). \tag{2}$$
Hence for fixed $A$ the attainable set of vectors $b$ is a compact orthogonal orbit image, and is centrally symmetric (negating the isometry fixes $M$ while reversing $b'$). A zero compression forces $b = 0$.

---

## 2. Three Dimensions: Exact Quartic and Complete Topology

**Theorem 1.** *For $n = 3$, in compression eigen-coordinates $A = \operatorname{diag}(\mu, -\mu)$, admissibility holds if and only if $2|b|^2 = \mu^2$. Intrinsically, setting $D = C - \frac{\operatorname{tr}(C)}{3} I$, $s = y^t D y$, $t = y^t D^2 y$, and $T = \operatorname{tr}(D^2)$, the admissible locus on $S^2$ is precisely*
$$9 s^2 - 12 t + 2 T = 0. \tag{3}$$

*Proof.* At angles $\alpha_k = \theta + 2\pi k/3$, the quadratic harmonic folds onto the linear harmonic via $e^{2 i \alpha_k} = e^{3 i \theta} e^{-i \alpha_k}$. Thus (1) says that $\operatorname{Re}\bigl((\mu e^{3 i \theta} + \sqrt{2}(b_1 + i b_2)) e^{-i \alpha_k}\bigr) = 0$ for $k = 0, 1, 2$. Since the three directions span the plane, this holds if and only if the complex coefficient vanishes. As $e^{3 i \theta}$ sweeps the unit circle, solvability is equivalent to $2|b|^2 = \mu^2$ (including $\mu = 0$). Direct expansion gives $|b|^2 = t - s^2$ and $2 \mu^2 = T - 2 t + s^2/2$, whose elimination yields (3). When $y$ is an eigenvector ($b = 0$), $\mu = 0$ recovers equality of the remaining two eigenvalues [1, Theorem 5.5]. $\square$

**Complete Topological Classification.** Let $a \le h \le c$ be the eigenvalues of $D$ ($a + h + c = 0$):
* *Simple spectrum, $h \ne 0$*: **four disjoint smooth circles**.
* *Simple spectrum, $h = 0$*: a **connected $4$-valent graph with $8$ vertices and $16$ edges** ($\chi = -8$, $b_1 = 9$).
* *Double eigenvalue (non-scalar)*: **two disjoint circles and two isolated points**.
* *Scalar $D = 0$*: the **entire sphere $S^2$**.

*Proof.* For simple spectrum $a < h < c$, the coordinate-squaring map sends the probability simplex affinely (by the Vandermonde determinant) onto the moment triangle with vertices $(g, g^2)$ for $g \in \{a, h, c\}$, where (3) cuts out the parabola $t = \frac{3}{4} s^2 + \frac{1}{6} T$. At each vertex $i$, the left side of (3) is the square of the opposite eigenvalue gap (strictly positive); along the edge joining $j, k$ (omitting $i$), it equals
$$(3 s + 2 i)^2 + 8 j k. \tag{4}$$
Over $[a, c]$, the upper edge is $ac$ and the lower edges are $ah, hc$. If $h > 0$, then $ac$ and $ah$ each have two transverse zeros (minima at $-2h/3$ and $-2c/3$, strictly inside the respective intervals since $a = -h - c$, with negative values), whereas $hc$ has none. Because the edges are vertically ordered and (3) decreases strictly with $t$ at fixed $s$, the negative interval on $ah$ lies strictly inside that on $ac$. Thus two arcs survive, each joining the coordinate-zero faces $y_h = 0$ and $y_c = 0$. Lifting across the eight octant sign triples and gluing along vanishing coordinates preserves $\operatorname{sign}(y_a)$, assembling two four-arc circles for each sign of $y_a$, hence four disjoint circles in total. The case $h < 0$ follows by negating $D$.

If $h = 0$ and $c = -a > 0$, the upper edge crosses transversely at $s = \pm \frac{2\sqrt{2}}{3} c$, while the two lower edges are tangent at $s = \pm \frac{2}{3} c$. Take eight copies of the interval $[-2\sqrt{2}c/3, 2\sqrt{2}c/3]$ indexed by sign triples $(\varepsilon_a, \varepsilon_h, \varepsilon_c) \in \{\pm 1\}^3$. At both endpoints identify pairs differing in $\varepsilon_h$ (smooth valence-$2$ gluings); at the negative interior contact $s = -2c/3$ identify pairs differing in $\varepsilon_c$; at the positive contact $s = +2c/3$ identify pairs differing in $\varepsilon_a$. Each interior tangency is a transverse nodal crossing because the corresponding squared coordinate has a double zero with strictly positive quadratic coefficient while the other two coordinates remain nonzero. Erasing the $8$ valence-$2$ endpoints yields $8$ vertices (four at each contact) and $16$ edges (two pairs of double edges on each outer side, plus eight single edges across the middle preserving $\varepsilon_h$), all $4$-valent; every sign flip is realized by traversing to the corresponding gluing point, proving connectivity and uniquely specifying the graph isomorphism type.

For any non-scalar matrix with a single distinct eigenvalue of multiplicity $1$ in *any* dimension $n \ge 3$, write $C = \alpha I + \beta v v^t$ ($|v| = 1$). Then admissibility holds if and only if
$$v \cdot y \in \left\{-1,\, -1 + \frac{2}{n},\, \dots,\, 1\right\}, \tag{5}$$
because $U^t y = e$ and $U^t v$ must be a $\pm 1/\sqrt{n}$ sign vector, and matching the $2 \times 2$ Gram matrices extends to an orthogonal map (even when $v, y$ are dependent). For $n = 3$, this gives the two latitudes $v \cdot y = \pm 1/3$ and the two poles $v \cdot y = \pm 1$. For scalar $C$, every $y \in S^2$ is admissible. $\square$

---

## 3. Dimension Four: Two-Quadric Criterion and Quantifier-Free Sign Test

For $n = 4$, set $D = C - \frac{\operatorname{tr}(C)}{4} I$, with $s = y^t D y$, $t = y^t D^2 y$, $T = \operatorname{tr}(D^2)$. For a candidate first column $u \in S^3$ with $u \cdot y = 1/2$, put $v = y^t D u$, $h = y^t D^2 u$, $k = u^t D^2 u$, and define
$$L(u) = u^t D u, \qquad K(u) = 8 s^2 - 16 s v + 16 v^2 - 8 t + 8 h - 4 k + T. \tag{6}$$

**Theorem 2.** *For $n = 4$, admissibility is equivalent to the existence of $w \in S(y^\perp)$ such that $u = (y + \sqrt{3}\, w)/2$ satisfies $L(u) = K(u) = 0$. Equivalently, it is equivalent to the finite quantifier-free coefficient sign inequality (8) below.*

*Proof.* Deleting the first column $u$ leaves the unit mark $y' = (2y - u)/\sqrt{3} \in u^\perp$. Under $L(u) = 0$, the compression $D' = (I - u u^t) D|_{u^\perp}$ is traceless, and inserting $I - u u^t$ between factors of $D$ yields
$$s' = \frac{4(s - v)}{3}, \qquad t' = \frac{4t - 4h + k - 4v^2}{3}, \qquad T' = T - 2k.$$
Hence $9(s')^2 - 12 t' + 2 T' = 2 K(u)$. By Theorem 1, $K(u) = 0$ is necessary and sufficient for $u^\perp$ to admit an orthonormal triple equal-diagonalizing $D'$ with inner products $1/\sqrt{3}$ against $y'$; since $y = (\sqrt{3}\, y' + u)/2$, each resulting column has inner product $1/2$ with $y$. $\square$

**Explicit Quantifier-Free Sign Inequality.** Choose orthonormal coordinates on $y^\perp$ semialgebraically via the first three columns of the Householder reflection taking $e_4$ to $y$ (using the standard basis when $y = e_4$). Stereographically parameterize $S(y^\perp) \setminus \{w_0\}$ (with omitted south pole $w_0 = (0, 0, -1)$, $u_0 = (y + \sqrt{3}\, w_0)/2$) by $W = 1 + X^2 + Z^2$ and $w = (2X, 2Z, 1 - X^2 - Z^2)/W$. Clear denominators to obtain polynomials of total degree at most four in $(X, Z)$:
$$p = W^2 L(u), \qquad q = W^2 K(u), \qquad g = p^2 + q^2$$
(so $\deg_Z g \le 8$, and $g(X, Z) = 0$ over $\mathbb{R}$ iff $p = q = 0$, immune to vanishing resultants or nonreal common factors).

For a real polynomial $f(Z)$ of positive degree, define the Hermite trace-form signature $S(f, H)$ as the signature of the real symmetric matrix $\bigl(\operatorname{Tr}(m_{H Z^{i+j}})\bigr)_{0 \le i,j < \deg f}$ on $\mathbb{R}[Z]/(f)$, computable from companion-matrix powers and Descartes' rule of signs on the real-rooted characteristic polynomial $\chi(Z)$ (skipping zero coefficients; setting $S = 0$ for nonzero constant $f$). By classical real algebraic geometry [5, §§4.3, 10],
$$S(f, H) = \sum_{r \in \mathbb{R} :\, f(r) = 0} \operatorname{sign}\bigl(H(r)\bigr), \tag{7}$$
summed over *distinct* real roots (each real root of multiplicity $m$ contributes $m \operatorname{sign}(H(r))$ to the local form, hence one sign; complex conjugate root pairs contribute split signature $(1,1)$, i.e. $0$; nilpotent directions lie in the radical).

At fixed $X$, set $B(X) = 1$ if $g(X, \cdot) \equiv 0$ or $S(g(X, \cdot), 1) > 0$, and $B(X) = 0$ otherwise. Branching over all possible actual $Z$-degrees of $g(X, Z)$ (by checking leading nonzero coefficients before evaluating any quotient), $B(X)$ is a finite Boolean function of the signs of a finite polynomial list $F = (F_j(X))$. Let $p_F$ be the product of all nonconstant nonzero members of $F$ (or $1$ if none), and set $f = p_F p_F'$ if $p_F$ is nonconstant (else $f = 1$). Let $B_\pm \in \{0, 1\}$ be the two tail evaluations at $X \to \pm\infty$. For each sign tuple $\sigma \in \{-1, 0, 1\}^{|F|}$, define the distinct-root counter
$$N_\sigma = \sum_\nu c_{\sigma,\nu}\, S\Bigl(f,\, \prod_j F_j^{\nu_j}\Bigr),$$
where $c_{\sigma,\nu}$ are the coefficients of $\prod_j \ell_{\sigma_j}(z_j)$ with $\ell_0(z) = 1 - z^2$, $\ell_+(z) = (z^2 + z)/2$, $\ell_-(z) = (z^2 - z)/2$. Then admissibility in dimension four is equivalent to
$$\boxed{\;\mathbf{1}_{L(u_0) = K(u_0) = 0} + B_- + B_+ + \sum_{\sigma \in \{-1,0,1\}^{|F|}} B(\sigma)\, N_\sigma > 0.\;} \tag{8}$$
Indeed, by (7) the sum counts distinct accepted sample points among the roots of $p_F$ (walls) and of $p_F'$ (which by Rolle's theorem samples every bounded open complementary interval), while $B_\pm$ sample the two unbounded intervals. Thus (8) eliminates all free real variables cleanly even under degeneracy, tangency, or degree drop.

**Tetrahedral Chart and Open Neighborhood for Simple Compression.** Taking the four even-parity sign triples $(\pm 1, \pm 1, \pm 1)/\sqrt{3}$ in $y^\perp$, their three nonconstant characters give $A_{23} = -b_1$, $A_{31} = -b_2$, $A_{12} = -b_3$. Diagonalizing $A$ immediately solves $b = 0$ in dimension four. Moreover, if $A$ has three distinct eigenvalues, the smooth map $SO(3) \ni R \mapsto -R ( (R^t A R)_{23}, (R^t A R)_{31}, (R^t A R)_{12} )^t$ vanishes at $I$ with Jacobian multiplying the three skew coordinates by the three nonzero eigenvalue gaps; by the inverse function theorem, the admissible $b$-set contains an open neighborhood of $0$ (this fails for repeated eigenvalues, as shown by (11)).

---

## 4. The Principal-Axis Problem ($b = 0$): Exact Even/Odd Dichotomy

**Theorem 3.** *Every traceless compression $A$ on $H = y^\perp$ is admissible with $b = 0$ if and only if $n$ is even. For any specific odd-dimensional spectrum, the spectrum-only elimination test below is necessary and sufficient.*

*Proof in even dimensions.* Write $n = 2m$ ($m \ge 2$). From the $2m - 1$ eigenvalues of $A$, let $F$ consist of the $m$ eigenvalues largest in absolute value, and let $G$ consist of the remaining $m - 1$ eigenvalues together with one distinguished adjoined zero. Let $F^\downarrow = (f_1, \dots, f_m)$ and $(-G)^\downarrow = (g_1, \dots, g_m)$ be their decreasing rearrangements, and let $c$ be the absolute-value cutoff between $F$ and $G$. Since $\sum f_i = \sum g_i$ (as $\operatorname{tr}(A) = 0$), every $f_i > 0$ satisfies $f_i \ge c \ge g_i$, every $f_i < 0$ satisfies $f_i \le -c \le g_i$, and if some $f_i = 0$ then all entries of $G$ are zero. Thus the sequence $(f_i - g_i)$ changes sign at most once, from nonnegative to nonpositive, so every prefix sum is nonnegative: $-G \prec F$ in the ordinary majorization order.

Choose a real symmetric $m \times m$ matrix $S$ with spectrum $G$ and $S \mathbf{1}_m = 0$ (assign the distinguished adjoined zero to the eigenvector $\mathbf{1}_m / \sqrt{m}$ and place the remaining $m - 1$ eigenvalues on $\mathbf{1}_m^\perp$). By the ordinary real Schur--Horn theorem [2], $-\operatorname{diag}(S) \prec -G \prec F$, so there exists a real symmetric $m \times m$ matrix $V$ with spectrum $F$ and $\operatorname{diag}(V) = -\operatorname{diag}(S)$. Transforming the block matrix $\operatorname{diag}(S, V)$ by the orthogonal sum-difference matrix $2^{-1/2} \bigl(\begin{smallmatrix} I_m & I_m \\ I_m & -I_m \end{smallmatrix}\bigr)$ yields the $2m \times 2m$ real symmetric matrix
$$M = \frac{1}{2}\begin{pmatrix} S + V & S - V \\ S - V & S + V \end{pmatrix}.$$
Its diagonal is $\frac{1}{2}(\operatorname{diag}(S) + \operatorname{diag}(V)) = 0$, it kills $\mathbf{1}_{2m}$ (since $\mathbf{1}_{2m}$ lies purely in the $S$-block where $S \mathbf{1}_m = 0$), and its restriction to $E = \mathbf{1}_{2m}^\perp$ has spectrum $(G \setminus \{0\}) \cup F$, which is precisely the spectrum of $A$. Applying (2) solves $b = 0$ for every traceless $A$ in every even dimension $n = 2m$, with no Hadamard-matrix assumption.

*Odd-dimensional obstruction.* For odd $n \ge 3$, let $A = v v^t - \frac{1}{d} I_H$ ($|v| = 1$). By (2), admissibility with $b = 0$ requires $M = z z^t - \frac{1}{d} J$ ($z \in E$, $|z| = 1$) to have zero diagonal, forcing $z_i^2 = \frac{1}{d}(1 - 1/n) = 1/n$, i.e. $z_i = \pm 1/\sqrt{n}$ for all $i = 1, \dots, n$. Because $n$ is odd, $\sum_{i=1}^n z_i = 0$ is impossible. (Not all nonzero odd-dimensional spectra fail: for any $n \ge 4$, a signed $4$-cycle with alternating weights $1, -1, 1, -1$ padded by zeros gives a nonzero hollow centered matrix.) $\square$

**Connection to the Symmetric Doubly Stochastic Inverse Eigenvalue Problem (SDIEP) and Consequence for Even Orders.** Shifting a centered hollow realization $M$ by adding $c(\mathbf{1}\mathbf{1}^t - I)$ (with $c > 0$ large enough that $\alpha_i - c \le 0$ for all $i$) and dividing by $dc$ produces a trace-zero symmetric doubly stochastic matrix $B$ with spectrum $(1, \frac{\alpha_1 - c}{dc}, \dots, \frac{\alpha_d - c}{dc})$: entrywise nonnegativity follows directly from $-2 B_{ij} = (e_i - e_j)^t B (e_i - e_j) \le 0$ (since $B|_E \le 0$ and $B_{ii} = 0$). Conversely, every trace-zero symmetric doubly stochastic realization of a normalized Suleĭmanova list $(1, \lambda_2, \dots, \lambda_n)$ ($\lambda_i \le 0$) reverses this transformation.
* Under this equivalence, negating our odd-order obstruction to $-A$ with $c = 1/d$ recovers the classic odd-order forbidden Suleĭmanova spectrum $(1, 0, \dots, 0, -1)$ of Nader et al. [7]; thus the odd-order non-universality is directly linked to that known SDIEP obstruction (while correcting the early preprint [1, v1], which had claimed an all-order principal-axis result via a non-monotone variance descent later removed in [1, v4]).
* Previously, Johnson--Paparella [6, Theorem 6.3, Corollary 6.5] proved symmetric doubly stochastic realizability of normalized Suleĭmanova spectra at Hadamard orders (and powers of $2$), while Gnacik--Kania [10] and Kania [11] established fixed-basis / phase-optimized sufficient thresholds with positive trace margins. By contrast, our even-order construction in Theorem 3 selects a spectrum-adapted basis via ordinary Schur--Horn without any Hadamard hypothesis and immediately yields:

**Corollary (Even-Order Suleĭmanova SDIEP).** *For every even integer $n = 2m \ge 4$, every normalized Suleĭmanova spectrum $(1, \lambda_2, \dots, \lambda_n)$ with $\lambda_i \le 0$ and $\sum_{i=2}^n \lambda_i \ge -1$ is realized by a symmetric doubly stochastic matrix.*

*Proof.* Set $t = -\sum_{i=2}^n \lambda_i \in [0, 1]$. If $t = 0$, take $\frac{1}{n}\mathbf{1}\mathbf{1}^t$. If $t > 0$, apply Theorem 3 with $\alpha_i = 1 + d \lambda_i / t$ (so $\sum \alpha_i = 0$ and $\alpha_i \le 1$) and shift with $c = 1$ to obtain a trace-zero symmetric doubly stochastic matrix $B_0$ with spectrum $(1, \lambda_2/t, \dots, \lambda_n/t)$. Then $B = t B_0 + (1 - t)\frac{1}{n}\mathbf{1}\mathbf{1}^t$ is symmetric doubly stochastic with spectrum $(1, \lambda_2, \dots, \lambda_n)$. $\square$

**Spectrum-Only Decision Test (Including Odd Dimensions).** Parameterize all hollow symmetric matrices $X$ satisfying $X \mathbf{1} = 0$ by the $\binom{n-1}{2} - 1 = n(n-3)/2$ independent edges among the first $n - 1$ vertices (setting the sum of those edges to zero, and fixing edges to vertex $n$ as minus the row sums on the first $n - 1$ vertices). Applying the finite elimination rule of §6 to the vanishing of all coefficients of $\det(z I - X) - z \det(z I_H - A)$ decides exact principal-axis admissibility for any fixed spectrum in any dimension.

---

## 5. Sharp Fixed-Spectrum Radius and Uniaxial Directional Refinement

Let $\alpha_1 \ge \cdots \ge \alpha_d$ be the eigenvalues of $A$ ($\sum \alpha_i = 0$). Define $\mathcal{K}_n$ to be the set of decreasing $d$-tuples $\eta = (\eta_1 \ge \cdots \ge \eta_d)$ satisfying $\sum \eta_i = 0$, $\sum \eta_i^2 = (n-2)/n$, and the finite critical-value inequalities for $Q(x) = n \int_0^x \prod_{i=1}^d (t - \eta_i)\, dt$:
$$\max_{j\text{ odd}} Q(\eta_j) \;\le\; \min_{j\text{ even}} Q(\eta_j). \tag{9}$$
Condition (9) is the alternating critical-value criterion of Souroujon--Stoyanov [9] (see also Pereira [4, Lemma 1.1] for the original max/min form and [4, Lemma 1.2] for the non-adjacent reduction): it holds if and only if some vertical translate of $Q$ has $n$ real roots (counting multiplicity). Note that (9) remains valid with repeated critical points: if $\eta_i$ has multiplicity $r$, its indices span both odd and even parities, forcing $Q(\eta_i)$ to attain the common threshold value and giving $Q(x) - Q(\eta_i)$ a root of multiplicity $r + 1$ at $\eta_i$; counting roots across the alternating monotonic intervals accounts for all $n$ real roots.

**Theorem 4.** *For any traceless compression $A$ with ordered spectrum $\alpha$, the largest attainable Euclidean norm of $b$ is*
$$R(\alpha) = \frac{\sqrt{n}}{2} \max_{\eta \in \mathcal{K}_n} \sum_{j=1}^d \alpha_j \eta_j, \qquad |b|^2 \le \frac{n - 2}{4} \operatorname{tr}(A^2). \tag{10}$$
*The second bound is sharp uniformly in $A$; for $A \ne 0$, equality holds at a given spectrum $\alpha$ if and only if the positively rescaled spectrum $\tilde{\alpha}$ with $|\tilde{\alpha}|^2 = (n-2)/n$ satisfies (9).*

*Proof.* Dualizing (2) over unit vectors $z \in E$, the support pairing is $\frac{\sqrt{n}}{2} \operatorname{tr}\bigl(M J \operatorname{diag}(z) J\bigr)$ (with $z \mapsto -z$ removing the minus sign). By the classical differentiator identity [8], the characteristic polynomial of the compressed operator $(J \operatorname{diag}(z) J)|_E$ is $p'(x)/n$ where $p(x) = \prod_{i=1}^n (x - z_i)$, since $e^t \operatorname{adj}(x I - \operatorname{diag}(z)) e = p'(x)/n$. Taking the first two traces gives $\sum \eta_i = 0$ and $\sum \eta_i^2 = (n-2)/n$. Conversely, any $\eta \in \mathcal{K}_n$ yields a real-rooted monic primitive $p(x)$ whose roots satisfy $\sum z_i = 0$ and $\sum z_i^2 = 1$ by comparing the first two nonleading coefficients. Thus $\mathcal{K}_n$ is precisely the set of attainable ordered spectra of $(J \operatorname{diag}(z) J)|_E$. For fixed $z$, maximizing $\operatorname{tr}(M J \operatorname{diag}(z) J)$ over orthogonal conjugates of $A$ gives $\sum \alpha_j \eta_j$ (squared eigenframe overlaps form a doubly stochastic matrix, and like-ordered alignment achieves equality). Compactness of $\mathcal{K}_n$ ensures attainment, and Cauchy--Schwarz yields the universal bound and its equality condition (attained by setting $A$ proportional to a compressed diagonal operator). $\square$

For $n = 3, 4$ ($d \le 3$), every real-rooted polynomial of degree $\le 3$ has a real-rooted primitive [4], so the universal bound is sharp for every spectrum. For general $n$, eliminating $\eta$ in §6 over (9), the trace/norm/order constraints, and $\sum \alpha_j \eta_j \ge 2r/\sqrt{n}$ computes the exact sharp radius $R(\alpha)$ as the rightmost root of a resulting univariate sign polynomial.

**Strict Separation in Dimension Five ($R^2 = 8/3 < 3$).** Take $n = 5$ and $\alpha = (1, 1, -1, -1)$ (so the universal Hilbert--Schmidt bound gives $\frac{5-2}{4} \cdot 4 = 3$). Let $(x, y, z)$ be the three nonnegative consecutive gaps of $\eta \in \mathcal{K}_5$, and set $u = (x+z)/2$, $v = (x-z)/2$, $w = u + y > 0$. By Pereira's quartic gap matrix criterion [4, Theorem 2.4], $\eta$ admits a real-rooted primitive if and only if $u^2 + 5v^2 + uy - y^2 \ge 0$. Here $|\eta|^2 = w^2 + u^2 + v^2$ and $\sum \alpha_j \eta_j = 2w$. Setting $k = u/w$ and $\ell = v/w$, we have $|\ell| \le k$ and $a := 5\ell^2 - k^2 + 3k - 1 \ge 0$. The global algebraic sum-of-squares identity
$$40(k^2 + \ell^2) - 5 = 8 a + 3(4k - 1)^2 \ge 0$$
immediately proves $k^2 + \ell^2 \ge 1/8$, with equality iff $k = |\ell| = 1/4$ (gap ratios $0:3:2$ or $2:3:0$). Under $|\eta|^2 = 3/5$, this gives $R(\alpha)^2 = \frac{5}{4}(2w)^2 = \frac{3}{1 + k^2 + \ell^2} \le \frac{8}{3} < 3$. Equality is witnessed both by the primitive $(x+2)^3(x-3)^2$ (whose normalized derivative roots are $-2, -2, 1, 3$) and directly by the rational matrix $M = J - 2P$ where $P = (I_3 - \frac{1}{3}\mathbf{1}_3\mathbf{1}_3^t) \oplus 0_2$: it satisfies $M\mathbf{1}_5 = 0$, $M^2 = J$, $\operatorname{tr}(M) = 0$ (hence restricted spectrum $(1,1,-1,-1)$), and $\operatorname{diag}(M) = (-8/15, -8/15, -8/15, 4/5, 4/5)$, giving $\frac{5}{4}|\operatorname{diag}(M)|^2 = 8/3$.

**Directional Obstruction for Uniaxial Compressions.** For $A = \kappa(v v^t - \frac{1}{d} I_H)$ ($|v| = 1$, $\kappa \ne 0$), (2) holds if and only if there exists $z \in \mathbb{R}^n$ with Newton power sums
$$p_1 = 0, \qquad p_2 = 1, \qquad p_3 = -\frac{2(b \cdot v)}{\sqrt{n}\,\kappa}, \qquad p_4 = \frac{1}{n} + \frac{4|b|^2}{n \kappa^2}. \tag{11}$$
Necessity follows directly from $b' = -\frac{\sqrt{n}\,\kappa}{2}(z_i^2 - 1/n)_i$; sufficiency follows by matching the Gram matrix of $(v, b)$ to that of $(z, b')$ in $E$ and extending isometrically. In dimension four, real-rootedness of the unique monic quartic determined by $(p_1, p_2, p_3, p_4)$ is necessary and sufficient. When $b \parallel v$, (2) forces $z$ to take at most two distinct values, hence (by $p_1 = 0, p_2 = 1$) exactly two values with multiplicities $j$ and $n - j$ ($1 \le j < n$), restricting the attainable parallel lengths to the discrete set
$$|b| = \frac{|\kappa|\, |n - 2j|}{2\sqrt{j(n - j)}} \qquad (1 \le j < n).$$
In particular, for $n = 4$ and $\kappa = 3$, the parallel lengths are $0$ and $\sqrt{3}$, so $b = v$ ($|b| = 1$) is inadmissible even though it lies strictly below the universal radius bound.

---

## 6. All Dimensions: Finite Coefficient-Sign Decision on the Marked Spectrum

Let $D = C - \frac{\operatorname{tr}(C)}{n} I$. For any symmetric matrix $B$ and unit vector $h$, define the marked spectral polynomials
$$p_B(z) = \det(z I - B), \qquad q_{B,h}(z) = h^t \operatorname{adj}(z I - B) h.$$

**Theorem 5.** *Let $X$ be a generic real symmetric hollow $n \times n$ matrix in $\binom{n}{2}$ independent edge variables. Starting from the Boolean condition that all coefficients of $p_X - p_D$ and $q_{X,e} - q_{D,y}$ vanish, apply the finite sign-elimination rule below once per edge variable. The resulting quantifier-free truth value in the coefficients of $(p_D, q_{D,y})$ is necessary and sufficient for admissibility of $(C, y)$.*

**Finite Elimination Rule.** Given a Boolean formula in the signs of a finite polynomial list $F$ whose last variable is $Z$: branch over all possible actual $Z$-degrees of the members of $F$ (including identically zero) using leading-coefficient signs. Let $P$ be the product of all positive-degree members in this branch; if none exist, evaluate the remaining constant signs directly. Otherwise set $f = P P'$ in $Z$ and accept precisely when either of the two asymptotic sign tuples as $Z \to \pm\infty$ accepts, or $\sum_{\sigma} B(\sigma) N_\sigma > 0$ using (7) and the indicator expansion of (8). Every signature and tail sign reduces to polynomial signs in the remaining variables (divisions occur only on nonzero leading-coefficient branches). Iterating over all edge variables yields a finite coefficient-sign decision procedure (built on classical real algebraic geometry [5]; its size grows rapidly with $n$, and it is an exact algebraic decision criterion rather than a low-degree Schur--Horn inequality).

*Proof.* Soundness and completeness of each elimination step follow exactly as in Theorem 2. It remains to verify that $(p_B, q_{B,h})$ is a complete $O(n)$-orbit invariant of $(B, h)$ even with arbitrary repeated eigenvalues or zero projections. Retaining all multiplicities in $p_B$, the partial-fraction expansion
$$\frac{q_{B,h}(z)}{p_B(z)} = \sum_{\lambda \in \operatorname{spec}(B)} \frac{|P_\lambda h|^2}{z - \lambda}$$
recovers $|P_\lambda h|^2 = \lim_{z \to \lambda} (z - \lambda) q_{B,h}(z)/p_B(z)$ for every distinct eigenvalue $\lambda$ (giving $0$ when there is no pole). Thus $(p_X, q_{X,e}) = (p_D, q_{D,y})$ if and only if $X$ and $D$ have identical eigenvalues with equal multiplicities and equal squared norms of the projections of $e$ and $y$ onto each eigenspace. Choosing orthogonal isometries between corresponding eigenspaces mapping $P_\lambda^D y$ to $P_\lambda^X e$ (picking any isometry when both projections vanish) and taking their direct sum gives $U \in O(n)$ with $U^t D U = X$ and $U^t y = e$, and conversely. $\square$

---

### References

1. T. Kania, *Parallelepipeds of maximal facet area and total edge length in ellipsoids, through prescribed boundary points*, Results Math. **81** (2026), 186. [arXiv:2510.16488v4](https://arxiv.org/abs/2510.16488v4); [doi:10.1007/s00025-026-02757-7](https://doi.org/10.1007/s00025-026-02757-7).
2. A. Horn, *Doubly stochastic matrices and the diagonal of a rotation matrix*, Amer. J. Math. **76** (1954), 620--630. [doi:10.2307/2372705](https://doi.org/10.2307/2372705).
3. T. Damm and H. Faßbender, *Simultaneous hollowization, joint numerical range, and stabilization by noise*, SIAM J. Matrix Anal. Appl. **41** (2020), 695--711. [doi:10.1137/19M1294265](https://doi.org/10.1137/19M1294265).
4. R. Pereira, *Which quartic polynomials have a hyperbolic antiderivative?*, [arXiv:1901.08156](https://arxiv.org/abs/1901.08156), Lemmas 1.1--1.2 and Theorem 2.4.
5. S. Basu, R. Pollack, and M.-F. Roy, *Algorithms in Real Algebraic Geometry*, 2nd ed., Springer, 2006, §§4.3, 10. [doi:10.1007/3-540-33099-2](https://doi.org/10.1007/3-540-33099-2).
6. C. R. Johnson and P. Paparella, *Perron spectratopes and the real nonnegative inverse eigenvalue problem*, Linear Algebra Appl. **493** (2016), 381--400, Theorem 6.3 and Corollary 6.5. [arXiv:1508.07400](https://arxiv.org/abs/1508.07400).
7. R. Nader, B. Mourad, A. Bretto, and H. Abbas, *A note on the real inverse spectral problem for doubly stochastic matrices*, Linear Algebra Appl. **569** (2019), 206--240. [doi:10.1016/j.laa.2019.01.021](https://doi.org/10.1016/j.laa.2019.01.021).
8. R. Pereira, *Differentiators and the geometry of polynomials*, J. Math. Anal. Appl. **285** (2003), 336--348. [doi:10.1016/S0022-247X(03)00465-7](https://doi.org/10.1016/S0022-247X(03)00465-7).
9. D. Souroujon and G. Stoyanov, *About the primitive polynomials of polynomials with real zeros*, J. Anal. Appl. **14** (2016), no. 1, 21--31.
10. M. Gnacik and T. Kania, *The symmetric doubly stochastic inverse eigenvalue problem*, [arXiv:1909.01291](https://arxiv.org/abs/1909.01291).
11. T. Kania, *Phase optimization and the symmetric doubly stochastic inverse eigenvalue problem*, [arXiv:2509.24079](https://arxiv.org/abs/2509.24079).

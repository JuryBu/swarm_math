# Affirmative Resolution of Sharipova's Question 2.3 on 4-Periodic Multidimensional Outer Billiards (`arXiv:2612.31983v1`)

## Bibliographic Target and Verbatim Statement

- **Target preprint**: Anastasiia Sharipova (Department of Mathematics, Stanford University), *Ivrii's Conjecture for 3-periodic multidimensional outer billiards*, `arXiv:2612.31983v1` (`math.DS`; cross-listed `math.SG`), submitted `Sat, 19 Dec 2026 05:54:38 UTC`, 5 pages, 2 figures.
- **Location**: Section 2 (*Preliminaries and proof of the theorem*), p. 4, immediately following Lemma 2.1 and Remark 2.2.
- **Verbatim statement**:
  > **Remark 2.2.** In [12] it was shown that the same idea works for the 4-periodic planar case and does not work for periods 5 and higher even in the planar case. For period 4 this could be the next question.
  >
  > **Question 2.3.** Is it possible that for some $z \in \partial X$ there is at least two 4-periodic trajectories passing through $z$?

Here $X \subset (\mathbb{R}^{2n}, \omega)$ is a compact strictly convex body with smooth ($C^\infty$) boundary $\partial X$.

---

## Main Result

**Theorem 1 (Affirmative Resolution of Question 2.3 in Every Even Dimension $2n \ge 4$).**
*For every integer $n \ge 2$, there exists a compact, uniformly strongly convex (in particular strictly convex) body $X_{2n} \subset (\mathbb{R}^{2n}, \omega)$ with $C^\infty$ boundary $\partial X_{2n}$ and a boundary point $\tilde{z}_1 = 0 \in \partial X_{2n}$ through which there pass two distinct primitive $4$-periodic positively oriented outer (symplectic) billiard trajectories with pairwise disjoint exterior vertex sets $\{x_1, x_2, x_3, x_4\}$ and $\{x'_1, x'_2, x'_3, x'_4\}$ in $\mathbb{R}^{2n} \setminus X_{2n}$ (and whose first edges lie collinearly on the same characteristic line at $\tilde{z}_1 = 0$, with $[-2, 2] \subset [-4, 4]$ along the $p_1$-axis).*

- **Dimensional dichotomy and prior-art boundaries**:
  - In the planar case $2n = 2$, under the standing assumption of a smooth **strongly convex** body (`[12]`, Section 2.1, Proposition 2.2), Sharipova proved that every boundary point $z \in \partial X$ belongs to at most one $4$-periodic outer billiard trajectory. Theorem 1 proves that this boundary-uniqueness property fails in every higher even dimension $2n \ge 4$, so the boundary-uniqueness step of Lemma 2.1 / Corollary 2.4 in `arXiv:2612.31983v1` (for $3$-periodic orbits) does not carry over to period $4$ in higher dimensions.
  - Note on closely related literature: Berezovik and Bialy (*Math. Ann.*, DOI `10.1007/s00208-026-03400-0`, Theorem 3.1; `arXiv:2501.12165v1`, Theorem 3.2) construct on every symplectically self-polar body with $C^1$ boundary **one** canonical centrally symmetric $4$-periodic trajectory through each boundary point $z$ (with tangency points $z, f(z), -z, -f(z)$, $f^2 = -\mathrm{id}$); re-indexing those four points only shifts the same orbit and does not yield a second distinct trajectory through $z$. Likewise, for standard ellipsoids in symplectic principal axes, the 4-periodic closure equation forces $t a_j = 1$ on every active $2$-plane, leaving at most one half-edge parameter $t$ at a given $z$. We do not claim that this two-orbit construction produces a positive-measure set of periodic points or refutes Ivrii's conjecture.

---

## 1. Symplectic Conventions and Outer Billiard Reflection Law

Following Section 2 of `arXiv:2612.31983v1`, equip $\mathbb{R}^{2n}$ with coordinates
$$u = (q_1, \dots, q_n, p_1, \dots, p_n)^T \in \mathbb{R}^{2n},$$
the standard complex structure
$$J_{2n} = \begin{pmatrix} 0 & I_n \\ -I_n & 0 \end{pmatrix}, \qquad J_{2n}^T = -J_{2n}, \qquad J_{2n}^2 = -I_{2n}, \qquad J_{2n}^T J_{2n} = I_{2n},$$
and the standard symplectic form $\omega(u, v) = u^T J_{2n} v$, so $\omega(J_{2n} u, v) = u^T v$.

Let $X \subset \mathbb{R}^{2n}$ be a compact strictly convex body with $C^\infty$ boundary $\partial X$, and let $N_z \neq 0$ be an outward normal vector to $\partial X$ at $z \in \partial X$. On $T_z \partial X = N_z^\perp$, $\omega(J_{2n} N_z, t) = N_z^T t = 0$ and $N_z^T J_{2n} N_z = 0$; since $\omega$ is nondegenerate, $\ker(\omega|_{T_z\partial X}) = \operatorname{span}(J_{2n} N_z)$, oriented positively along $J_{2n} N_z$. By Tabachnikov [14], for every exterior point $x \in \mathbb{R}^{2n} \setminus X$ there exists a **unique** boundary point $z \in \partial X$ such that $z - x \in \mathbb{R}_{>0} J_{2n} N_z$, and the outer billiard map $T : \mathbb{R}^{2n} \setminus X \to \mathbb{R}^{2n} \setminus X$ is $T(x) = 2z - x$.

A sequence of four distinct exterior points $(x_1, x_2, x_3, x_4)$ is a primitive positively oriented $4$-periodic trajectory with tangency points $(z_1, z_2, z_3, z_4) \in (\partial X)^4$ if and only if for each $i \in \{1, 2, 3, 4\}$ (indices mod $4$): (1) $z_i = \frac{1}{2}(x_i + x_{i+1}) \in \partial X$; (2) $v_i := x_{i+1} - z_i = z_i - x_i \in \mathbb{R}_{>0} J_{2n} N_{z_i}$; and (3) $x_i \in \mathbb{R}^{2n} \setminus X$.

---

## 2. Exact Integer Seven-Point Witness in $\mathbb{R}^4$

Work first in $\mathbb{R}^4$ with coordinates $(q_1, q_2, p_1, p_2)$, so $J_4(a, b, c, d) = (c, d, -a, -b)$, $-J_4(a, b, c, d) = (-c, -d, a, b)$, and
$$\omega(u, v) = (u_1 v_3 - u_3 v_1) + (u_2 v_4 - u_4 v_2) =: \omega_1(u, v) + \omega_2(u, v).$$

Define two closed $4$-tuples of nonzero integer half-edge vectors:
- **Orbit 1**: $v_1 = (0, 0, -2, 0)$, $v_2 = (-1, 2, 2, 1)$, $v_3 = (0, 1, 3, -1)$, $v_4 = (1, -3, -3, 0)$.
- **Orbit 2**: $w_1 = (0, 0, -4, 0) = 2 v_1$, $w_2 = (-2, 1, 2, -2)$, $w_3 = (0, -2, 2, 1)$, $w_4 = (2, 1, 0, 1)$.

Both satisfy $v_1 + v_2 + v_3 + v_4 = 0$ and $w_1 + w_2 + w_3 + w_4 = 0$. Setting $z_1 = (0, 0, 0, 0)$ yields $7$ distinct integer boundary points $P = (z_1, z_2, z_3, z_4, y_2, y_3, y_4)$ with characteristic vectors $V = (v_1, v_2, v_3, v_4, w_2, w_3, w_4)$ and outer normals $N_p = -J_4 V_p$ (so $J_4 N_p = V_p$ and $N_p^T u = \omega(V_p, u)$):

| Index $p$ | Point $P_p \in \mathbb{Z}^4$ | Half-edge $V_p \in \mathbb{Z}^4$ | Outer normal $N_p = -J_4 V_p \in \mathbb{Z}^4$ |
| :--- | :--- | :--- | :--- |
| $z_1$ | $(0, 0, 0, 0)$ | $(0, 0, -2, 0)$ (Orbit 1); $(0, 0, -4, 0)$ (Orbit 2) | $(2, 0, 0, 0)$ |
| $z_2$ | $(-1, 2, 0, 1)$ | $(-1, 2, 2, 1)$ | $(-2, -1, -1, 2)$ |
| $z_3$ | $(-2, 5, 5, 1)$ | $(0, 1, 3, -1)$ | $(-3, 1, 0, 1)$ |
| $z_4$ | $(-1, 3, 5, 0)$ | $(1, -3, -3, 0)$ | $(3, 0, 1, -3)$ |
| $y_2$ | $(-2, 1, -2, -2)$ | $(-2, 1, 2, -2)$ | $(-2, 2, -2, 1)$ |
| $y_3$ | $(-4, 0, 2, -3)$ | $(0, -2, 2, 1)$ | $(-2, -1, 0, -2)$ |
| $y_4$ | $(-2, -1, 4, -1)$ | $(2, 1, 0, 1)$ | $(0, -1, 2, 1)$ |

The eight exterior orbit vertices are:
- **Orbit 1**: $x_1 = (0, 0, 2, 0)$, $x_2 = (0, 0, -2, 0)$, $x_3 = (-2, 4, 2, 2)$, $x_4 = (-2, 6, 8, 0)$.
- **Orbit 2**: $x'_1 = (0, 0, 4, 0)$, $x'_2 = (0, 0, -4, 0)$, $x'_3 = (-4, 2, 0, -4)$, $x'_4 = (-4, -2, 4, -2)$.

All $8$ exterior vertices are pairwise distinct (so even quotienting by time reversal cannot identify the two orbits), while the first edges $x_1 x_2 = \{0\}\times\{0\}\times[-2, 2]\times\{0\}$ and $x'_1 x'_2 = \{0\}\times\{0\}\times[-4, 4]\times\{0\}$ are collinear segments sharing their midpoint $z_1 = 0$.

**Lemma 1 (Strict Supporting-Hyperplane Separation).**
*For all $p \neq q$ in $\{1, \dots, 7\}$, $M_{pq} := N_p^T (P_q - P_p) = \omega(V_p, P_q - P_p)$ satisfies $-17 \le M_{pq} \le -1$.*

| $p \setminus q$ | $z_1$ | $z_2$ | $z_3$ | $z_4$ | $y_2$ | $y_3$ | $y_4$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $z_1$ | $0$ | $-2$ | $-4$ | $-2$ | $-4$ | $-8$ | $-4$ |
| $z_2$ | $-2$ | $0$ | $-6$ | $-8$ | $-1$ | $-2$ | $-3$ |
| $z_3$ | $-12$ | $-6$ | $0$ | $-6$ | $-7$ | $-3$ | $-8$ |
| $z_4$ | $-2$ | $-8$ | $-6$ | $0$ | $-4$ | $-3$ | $-1$ |
| $y_2$ | $-8$ | $-1$ | $-3$ | $-10$ | $0$ | $-7$ | $-15$ |
| $y_3$ | $-14$ | $-16$ | $-17$ | $-15$ | $-7$ | $0$ | $-7$ |
| $y_4$ | $-8$ | $-9$ | $-2$ | $-1$ | $-15$ | $-7$ | $0$ |

---

## 3. Symplectic Inclusion into $\mathbb{R}^{2n}$ and Exact Quadratic Separation

Fix $\varepsilon := \frac{1}{300}$, $t_0 := -\frac{1}{4}$, and $z_{\mathrm{int}} := (-2, 1, 2, -1) \in \mathbb{Z}^4$. For every $n \ge 2$, define the isometric symplectic inclusion $\iota : \mathbb{R}^4 \hookrightarrow \mathbb{R}^{2n}$ (matching the $(q_1, \dots, q_n, p_1, \dots, p_n)$ coordinate order of `arXiv:2612.31983v1`) by
$$\iota(q_1, q_2, p_1, p_2) := (q_1, q_2, \underbrace{0, \dots, 0}_{n-2}, p_1, p_2, \underbrace{0, \dots, 0}_{n-2}),$$
which satisfies $J_{2n} \circ \iota = \iota \circ J_4$ and $\iota(u)^T \iota(v) = u^T v$. Set $\tilde{P}_p := \iota(P_p)$, $\tilde{N}_p := \iota(N_p)$, $\tilde{z}_{\mathrm{int}} := \iota(z_{\mathrm{int}})$, and define on $\mathbb{R}^{2n}$:
$$g_p(u) := \tilde{N}_p^T (u - \tilde{P}_p) + \frac{1}{300} \|u - \tilde{P}_p\|^2 \qquad (p = 1, \dots, 7).$$
Notice that for any $w \in \iota(\mathbb{R}^4)^\perp$, $g_p(\iota(v) + w) = g_p(\iota(v)) + \frac{1}{300}\|w\|^2$.

**Lemma 2 (Uniform Quadratic Separation).**
*For every even dimension $2n \ge 4$:*
1. *$g_p(\tilde{P}_p) = 0$ and $\nabla g_p(\tilde{P}_p) = \tilde{N}_p$ for all $p \in \{1, \dots, 7\}$.*
2. *$300\, g_p(\tilde{P}_q) \le -281 < -75$ (i.e. $g_p(\tilde{P}_q) \le -\frac{281}{300} < -\frac{1}{4}$) for all $p \neq q$ in $\{1, \dots, 7\}$, with the sharp maximum $-281$ attained precisely at $(p, q) \in \{(z_4, y_4), (y_4, z_4)\}$.*
3. *$300\, g_p(\tilde{z}_{\mathrm{int}}) \le -885 < -75$ for all $p \in \{1, \dots, 7\}$.*

*Proof.* (1) Direct differentiation gives $\nabla g_p(u) = \tilde{N}_p + \frac{1}{150}(u - \tilde{P}_p)$.
(2) Across the $42$ off-diagonal pairs, the global maximum squared Euclidean distance is $\max_{p \neq q} \|P_q - P_p\|^2 = 74$ (attained at $(z_3, y_2)$ and $(y_2, z_3)$). Whenever $M_{pq} \le -2$, we have $300 g_p(\tilde{P}_q) \le 300(-2) + 74 = -526$. The only ordered pairs with $M_{pq} = -1$ are $(z_2, y_2), (y_2, z_2)$ (squared distance $15$, giving $-285$) and $(z_4, y_4), (y_4, z_4)$ (squared distance $19$, giving $-281$). Hence $\max_{p \neq q} 300 g_p(\tilde{P}_q) = -281 < -75$.
(3) Direct evaluation at $\tilde{z}_{\mathrm{int}}$ gives `(-1190, -890, -1771, -885, -2083, -2691, -1792)`, all $\le -885 < -75$. $\square$

---

## 4. Explicit $C^\infty$ Uniformly Strongly Convex Body $X_{2n} \subset \mathbb{R}^{2n}$

Let $\psi \in C^\infty(\mathbb{R})$ be $\psi(s) = \exp(-1/s)$ for $s > 0$ and $0$ for $s \le 0$, and define its double antiderivative anchored at $t_0 = -\frac{1}{4}$:
$$h(t) := \int_{-1/4}^{t} \int_{-1/4}^{u} \psi\!\left(s + \tfrac{1}{4}\right)\,\mathrm{d}s\,\mathrm{d}u.$$
Then $h \in C^\infty(\mathbb{R})$ satisfies $h = h' = h'' = 0$ on $(-\infty, -\frac{1}{4}]$, $h, h', h'' > 0$ on $(-\frac{1}{4}, \infty)$, and $h(t) \ge h(0) + h'(0) t \to +\infty$ as $t \to +\infty$. Define
$$F_{2n}(u) := \sum_{p=1}^{7} h\big(g_p(u)\big) - h(0), \qquad X_{2n} := \big\{u \in \mathbb{R}^{2n} : F_{2n}(u) \le 0\big\}.$$

**Lemma 3 (Properties of $X_{2n}$).**
*For every integer $n \ge 2$:*
1. *$F_{2n} \in C^\infty(\mathbb{R}^{2n})$ is convex on $\mathbb{R}^{2n}$, and $X_{2n}$ is compact with non-empty interior containing $\tilde{z}_{\mathrm{int}}$. (Note: on a small interior neighborhood of $\tilde{z}_{\mathrm{int}}$ where all $g_p < -\frac{1}{4}$, $F_{2n}$ is constant with $\nabla^2 F_{2n} = 0$; this interior plateau does not affect the strict convexity or positive boundary curvature of $X_{2n}$.)*
2. *At every boundary point $u \in \mathbb{R}^{2n}$ with $F_{2n}(u) = 0$ (including every cutoff interface), $\nabla F_{2n}(u) \neq 0$ and $\nabla^2 F_{2n}(u) \succ 0$.*
3. *Consequently, $\partial X_{2n} = \{u \in \mathbb{R}^{2n} : F_{2n}(u) = 0\}$ is a smooth compact hypersurface with strictly positive principal curvatures everywhere (uniformly strongly convex, hence strictly convex).*
4. *For every $q \in \{1, \dots, 7\}$, $\tilde{P}_q \in \partial X_{2n}$ and $\nabla F_{2n}(\tilde{P}_q) = h'(0)\,\tilde{N}_q$ with $h'(0) > 0$.*

*Proof.* (1) Each $h \circ g_p$ is smooth and convex; as $\|u\| \to \infty$, $g_1(u) \to +\infty$ forces $F_{2n}(u) \to +\infty$, so $X_{2n}$ is closed and bounded. By Lemma 2(3), $F_{2n}(\tilde{z}_{\mathrm{int}}) = -h(0) < 0$.
(2) On $\{F_{2n} = 0\}$, convexity gives $\nabla F_{2n}(u)^T (u - \tilde{z}_{\mathrm{int}}) \ge h(0) > 0$, so $\nabla F_{2n}(u) \neq 0$. Also $\sum_{p=1}^7 h(g_p(u)) = h(0) > 0$ implies some $p_0$ has $g_{p_0}(u) > -\frac{1}{4}$, hence $h'(g_{p_0}(u)) > 0$, and
$$\nabla^2 F_{2n}(u) = \sum_{p=1}^{7} \Big( h''(g_p(u))\,\nabla g_p(u)\nabla g_p(u)^T + \tfrac{1}{150}\, h'(g_p(u))\, I_{2n} \Big) \succeq \tfrac{1}{150}\, h'(g_{p_0}(u))\, I_{2n} \succ 0.$$
(3) Regular Value Theorem gives a smooth compact hypersurface $\partial X_{2n} = \{F_{2n} = 0\}$ whose second fundamental form is $(\nabla^2 F_{2n}|_{T\partial X_{2n}})/\|\nabla F_{2n}\| \succ 0$, uniformly bounded below on the compact manifold $\partial X_{2n}$, ruling out any boundary line segment and yielding strict convexity.
(4) At $\tilde{P}_q$, $g_q(\tilde{P}_q) = 0$ while $g_p(\tilde{P}_q) \le -\frac{281}{300} < -\frac{1}{4}$ for all $p \neq q$, so $h$ and $h'$ vanish identically for $p \neq q$, giving $F_{2n}(\tilde{P}_q) = 0$ and $\nabla F_{2n}(\tilde{P}_q) = h'(0)\,\tilde{N}_q$. $\square$

---

## 5. Proof of Theorem 1

Set $\tilde{x}_i := \iota(x_i)$, $\tilde{x}'_i := \iota(x'_i)$, $\tilde{v}_i := \iota(v_i)$, and $\tilde{w}_i := \iota(w_i)$ ($i = 1, 2, 3, 4$).
1. **Strict exteriority**: For each edge midpoint $\tilde{z}_i$ (index $p(i)$), $\tilde{x}_i = \tilde{z}_i - \tilde{v}_i$ has $\tilde{N}_{p(i)}^T \tilde{v}_i = 0$ and $\|\tilde{v}_i\|^2 > 0$, so $g_{p(i)}(\tilde{x}_i) = \|\tilde{v}_i\|^2 / 300 > 0$ and $F_{2n}(\tilde{x}_i) \ge h(g_{p(i)}(\tilde{x}_i)) - h(0) > 0$. Likewise for Orbit 2, $\tilde{w}_1 = 2 J_{2n} \tilde{N}_1$ still satisfies $\tilde{N}_1^T \tilde{w}_1 = 0$ and $\|\tilde{w}_1\|^2 = 16 > 0$, and for $i = 2, 3, 4$, $\tilde{N}'_i{}^T \tilde{w}_i = 0$ with $\|\tilde{w}_i\|^2 > 0$; thus all $8$ vertices lie strictly outside $X_{2n}$.
2. **Positive characteristic reflection**: Since $J_{2n} \circ \iota = \iota \circ J_4$, Lemma 3(4) gives $\tilde{z}_i - \tilde{x}_i = \tilde{v}_i = \frac{1}{h'(0)} J_{2n} \nabla F_{2n}(\tilde{z}_i) \in \mathbb{R}_{>0} J_{2n} N_{\tilde{z}_i}$ for Orbit 1 ($i=1,2,3,4$), $\tilde{z}_1 - \tilde{x}'_1 = \tilde{w}_1 = \frac{2}{h'(0)} J_{2n} \nabla F_{2n}(\tilde{z}_1) \in \mathbb{R}_{>0} J_{2n} N_{\tilde{z}_1}$ for Orbit 2 at $i = 1$, and $\tilde{y}_i - \tilde{x}'_i = \tilde{w}_i = \frac{1}{h'(0)} J_{2n} \nabla F_{2n}(\tilde{y}_i) \in \mathbb{R}_{>0} J_{2n} N_{\tilde{y}_i}$ for $i = 2, 3, 4$. By Tabachnikov's uniqueness [14], $T(\tilde{x}_i) = 2\tilde{z}_i - \tilde{x}_i = \tilde{x}_{i+1}$ and $T(\tilde{x}'_i) = 2\tilde{z}'_i - \tilde{x}'_i = \tilde{x}'_{i+1}$.
3. **Distinctness**: All $8$ exterior vertices are pairwise distinct, so the two trajectories are distinct primitive $4$-periodic positively oriented outer billiard trajectories passing through the shared boundary tangency point $\tilde{z}_1 = 0 \in \partial X_{2n}$. $\square$

---

## 6. Symplectic Rescue Mechanism in This Example

Decomposing $\omega = \omega_1 + \omega_2$ along $(q_1, p_1) \oplus (q_2, p_2)$, exactly $7$ of the $42$ off-diagonal ordered pairs $(P_p, P_q)$ have $\omega_1(V_p, P_q - P_p) \ge 0$ (`(z_2,y_2): +4/-5`, `(z_2,y_3): +4/-6`, `(z_3,y_2): 0/-7`, `(z_3,y_3): +6/-9`, `(z_3,y_4): 0/-8`, `(y_4,z_3): +2/-4`, `(y_4,z_4): +2/-3`), and each is made strictly negative by $\omega_2 < 0$, illustrating how the second symplectic plane bypasses the planar obstruction of [12].

---

## References *(local labels `[A],[B]` for the target and Berezovik–Bialy; `[12],[14]` preserve the numbering of `arXiv:2612.31983v1`)*

- [A] A. Sharipova, *Ivrii's Conjecture for 3-periodic multidimensional outer billiards*, `arXiv:2612.31983v1` [math.DS], 19 Dec 2026.
- [B] M. Berezovik and M. Bialy, *Outer billiards of symplectically self-polar convex bodies*, Math. Ann. **394** (2026), no. 1, Art. 5, DOI `10.1007/s00208-026-03400-0` (`arXiv:2501.12165v2`).
- [12] A. Sharipova, *Ivrii's conjecture for some cases in outer and symplectic billiards*, Discrete Contin. Dyn. Syst. **45** (2025), no. 3, 896–907, DOI `10.3934/dcds.2024117`.
- [14] S. Tabachnikov, *Dual billiards*, Russian Math. Surveys **48** (1993), no. 6, 81–109, DOI `10.1070/RM1993v048n06ABEH001092`.

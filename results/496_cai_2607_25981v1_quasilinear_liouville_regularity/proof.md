# A Regularity Obstruction for the Finite-Mass $n$-Liouville Equation

## Abstract

On a complete noncompact Riemannian manifold $(M^n, g)$ ($n \ge 2$) with nonnegative Ricci curvature and positive asymptotic volume ratio, any continuous weak solution $u \in C^0(M) \cap W^{1,n}_{\mathrm{loc}}(M)$ of the quasilinear $n$-Liouville equation $-\Delta_n u = e^u$ with finite total mass $\int_M e^u\,dV < \infty$ satisfies $u(x) \to -\infty$ uniformly as $r(x) \to \infty$, and therefore attains a global maximum. The proof applies the doubling point-selection lemma of Poláčik–Quittner–Souplet at the scale set by the exponential density $e^{u/n}$ together with Kasue's local Harnack inequality with bounded dimensionless potential to capture a uniform positive quantum of mass on a ball near any high point. In dimensions $n \ge 3$, a globally $C^2$ solution cannot attain a critical point because the flux map $A(\xi) = |\xi|^{n-2}\xi$ is $C^1$ with $DA(0) = 0$. Consequently, no finite-mass globally $C^2$ solution exists when $n \ge 3$ and $\mathrm{AVR}(M^n, g) > 0$, resolving the literal global $C^3$ statement of Conjecture 3.1 of Cai (arXiv:2607.25981v1) without needing its $\liminf$ decay assumption. In contrast to the sphere-infimum lower bounds of Catino–Monticelli–Roncoroni, the result controls all escaping sequences simultaneously, while leaving the logarithmic lower-bound question for general $C^{1,\alpha}$ weak solutions open.

## 1. Statement and Scope

Let $(M^n, g)$ be a connected, complete, noncompact smooth Riemannian manifold without boundary, fix a base point $o \in M$, write $r(x) := d(o, x)$, and let $dV$ denote its Riemannian volume measure. Let $\omega_n$ be the volume of the Euclidean unit ball in $\mathbb{R}^n$, and define the asymptotic volume ratio
$$
\theta := \mathrm{AVR}(M^n, g) = \lim_{R \to \infty} \frac{\mathrm{Vol}(B(o, R))}{\omega_n R^n} \in [0, 1].
$$
Throughout, we use the divergence convention $\Delta_p u := \mathrm{div}(|\nabla u|^{p-2}\nabla u)$. A function $u \in C^0(M) \cap W^{1,n}_{\mathrm{loc}}(M)$ is a weak solution of $-\Delta_n u = e^u$ if
$$
\int_M |\nabla u|^{n-2} \langle \nabla u, \nabla \phi \rangle \, dV = \int_M e^u \phi \, dV
$$
for every $\phi \in C_c^\infty(M)$.

**Theorem 1.** Suppose $n \ge 2$, $\mathrm{Ric} \ge 0$, and $\theta = \mathrm{AVR}(M^n, g) > 0$. Let $u \in C^0(M) \cap W^{1,n}_{\mathrm{loc}}(M)$ be a weak solution of
$$
-\Delta_n u = e^u \quad \text{on } M, \qquad \int_M e^u \, dV < \infty.
$$
Then $u(x) \to -\infty$ uniformly as $r(x) \to \infty$, and in particular $u$ attains its global supremum on $M$. Moreover, if $n \ge 3$, no such finite-mass solution belongs to $C^2(M)$.

**Corollary 2.** In every dimension $n \ge 3$, if $u \in C^3(M^n)$ solves $-\Delta_n u = e^u$ on a complete noncompact Riemannian manifold $(M^n, g)$ with $\mathrm{Ric} \ge 0$ and satisfies
$$
\liminf_{r(x) \to \infty} \frac{u(x)}{\log r(x)} = -\infty,
$$
then either $\int_M e^u\,dV = +\infty$, or $\int_M e^u\,dV < +\infty$ and $\mathrm{AVR}(M^n, g) = 0$. In fact, this alternative holds unconditionally for every $u \in C^2(M^n)$ without assuming the displayed decay hypothesis.

This resolves the literal global $C^3$ statement of Conjecture 3.1 (`\label{conj. converse of prop}`) in Cai [1] for all $n \ge 3$ (the $n = 2$ case is already addressed by [1, Theorem 3.3], and the stronger $\limsup$ hypothesis by [1, Theorem 3.4]). In contrast to the curved-manifold results of Catino, Monticelli, and Roncoroni [5]—whose Example 3.4 exhibits curved radial weak solutions with finite mass and whose Lemma 4.4 bounds $\liminf_{R\to\infty}(-\inf_{\partial B_R} u)/\log R$ from below (controlling a low point on large spheres rather than all escaping sequences)—Theorem 1 gives unconditional uniform upper decay $u(x) \to -\infty$ on every noncollapsed manifold with $\mathrm{Ric} \ge 0$, without proving a logarithmic lower bound for general $C^{1,\alpha}$ weak solutions.

## 2. Uniform Local Estimates

By Bishop–Gromov volume comparison, for every center $y \in M$ and every radius $s > 0$,
$$
\mathrm{Vol}(B(y, 2s)) \le 2^n \mathrm{Vol}(B(y, s)), \qquad \mathrm{Vol}(B(y, s)) \ge \theta \omega_n s^n. \tag{1}
$$
Indeed, for fixed $y$ and $d := d(o, y)$, the inclusions $B(o, R - d) \subset B(y, R) \subset B(o, R + d)$ for $R > d$ show that $\lim_{R \to \infty} \mathrm{Vol}(B(y, R))/(\omega_n R^n) = \theta$, while the volume ratio at $y$ is nonincreasing in $s$.

To control the solution uniformly across moving centers and scales, we invoke the local Harnack inequality of Kasue [2, Section 3, Theorem 3.1, p. 2256]. Fix $1 < p < \infty$ on a complete noncompact Riemannian manifold (taking the unweighted case $f = 0$ in [2], where the divergence convention agrees with ours). Assume that on every ball $B(x, 2s) \subset M$ we have volume doubling $\mathrm{Vol}(B(x, s)) \le C_D \mathrm{Vol}(B(x, s/2))$ and the scaled weak $L^p$ Poincaré inequality
$$
\int_{B(x, s/2)} |w - w_{B(x, s/2)}|^p \, dV \le C_P s^p \int_{B(x, s)} |\nabla w|^p \, dV \qquad \bigl(w \in W^{1,p}_{\mathrm{loc}}(B(x, 2s))\bigr).
$$
Then for any nonnegative weak function $v \in W^{1,p}_{\mathrm{loc}}(B(y, 2t))$ satisfying
$$
-\lambda |v|^{p-2} v \le \Delta_p v \le \Lambda |v|^{p-2} v \quad \text{weakly on } B(y, 2t)
$$
with positive constants $\lambda, \Lambda$, one has
$$
\sup_{B(y, t)} v \le C \inf_{B(y, t)} v, \tag{2}
$$
where $C$ depends only on $C_D, C_P, p, t^p \lambda$, and $t^p \Lambda$. No global linear diameter growth hypothesis, positive injectivity radius, sectional curvature upper bound, or restriction $p < n$ is required in Theorem 3.1 of [2] (the auxiliary Sobolev dimension exponent is $\nu = \max\{p+1, \log_2 C_D\} > p$, so $p = n$ is directly admissible), and continuity of $v$ converts essential extrema to pointwise extrema.

The required uniform $L^p$ Poincaré inequality with constant $C_P$ depending only on $n$ follows immediately from the segment inequality of Cheeger and Colding [3, Theorem 2.11, pp. 198–200]. Fix $B := B(x, s/2)$ and $W := B(x, s)$. Almost every pair $(a, b) \in B \times B$ is joined by a unique minimizing geodesic $\gamma_{a,b}$ of length $< s$, and every point of $\gamma_{a,b}$ lies within distance $< s/2$ of its nearer endpoint, hence inside $W = B(x, s)$. For smooth $w$, integrating along $\gamma_{a,b}$ and applying Hölder's inequality gives $|w(a) - w(b)|^p \le s^{p-1} \int_{\gamma_{a,b}} |\nabla w|^p$. By [3, Theorem 2.11 and (2.12)] under $\mathrm{Ric} \ge 0$, integrating over $(a, b) \in B \times B$ yields
$$
\int_B \int_B |w(a) - w(b)|^p \, dV(b)\,dV(a) \le 2^n s^p \mathrm{Vol}(B) \int_{B(x, s)} |\nabla w|^p \, dV.
$$
Applying Jensen's inequality in $b$ and dividing by $\mathrm{Vol}(B)$ gives the desired scaled $L^p$ Poincaré inequality with $C_P = 2^n$, which extends from smooth functions to $W^{1,p}_{\mathrm{loc}}(B(x, 2s))$ by local Sobolev approximation.

## 3. Scale Selection, Uniform Mass Quantum, and Uniform Decay

Set $m(x) := e^{u(x)/n} > 0$, which is continuous on the complete metric space $(M, d)$. By the doubling point-selection lemma of Poláčik, Quittner, and Souplet [6, Lemma 5.1 and Remark 5.2(a)] (applied with $D = \Sigma = M$ and parameter $k = 1$), for every $x \in M$ there exists $y \in M$ such that, setting $M_y := m(y)$,
$$
M_y \ge m(x), \qquad d(x, y) < \frac{2}{m(x)}, \qquad m(z) \le 2 M_y \quad \text{for all } z \in B\bigl(y, M_y^{-1}\bigr). \tag{3}
$$
Indeed, starting at $z_0 = x$, if the last inequality fails at $z_j$, pick $z_{j+1} \in B(z_j, m(z_j)^{-1})$ with $m(z_{j+1}) > 2 m(z_j)$; the cumulative displacement stays strictly less than $\sum_{j=0}^\infty 2^{-j} m(x)^{-1} = 2/m(x)$, so an infinite sequence would remain inside the compact closed ball $\overline{B(x, 2/m(x))}$ (by Hopf–Rinow) while $m(z_j) \to \infty$, contradicting continuity of $m$.

Put $t := (2 M_y)^{-1}$, so $B(y, 2t) = B(y, M_y^{-1})$, and define on $B(y, 2t)$
$$
v(z) := 1 + n \log(2 M_y) - u(z).
$$
By (3), $v(z) \ge 1$ everywhere on $B(y, 2t)$ and $v(y) = 1 + n \log 2$. Because the $n$-flux $A(\xi) = |\xi|^{n-2}\xi$ is odd for every $n \ge 2$ and translation-invariant in $u$, testing against smooth compactly supported functions gives
$$
-\int_M \langle A(\nabla v), \nabla \phi \rangle \, dV = \int_M \langle A(\nabla u), \nabla \phi \rangle \, dV = \int_M e^u \phi \, dV,
$$
so $\Delta_n v = e^u$ weakly on $B(y, 2t)$. Since $e^u = m^n \le (2 M_y)^n$ and $v \ge 1$ on $B(y, 2t)$, the continuous density $e^u$ satisfies
$$
-(2 M_y)^n v^{n-1} \le 0 < e^u = \Delta_n v \le (2 M_y)^n v^{n-1} \quad \text{weakly on } B(y, 2t).
$$
Taking $p = n$ and $\lambda = \Lambda = (2 M_y)^n$ in (2), both dimensionless parameters equal $t^n \lambda = t^n \Lambda = 1$. Hence (2) yields a constant $C = C(n)$ independent of $x, y, M_y$ such that
$$
\sup_{B(y, t)} v \le C \inf_{B(y, t)} v \le C v(y) = C(1 + n \log 2).
$$
Rewriting in terms of $u$ and integrating over $B(y, t)$ using (1) gives
$$
e^{u(z)} \ge (2 M_y)^n \exp\bigl(1 - C(1 + n \log 2)\bigr) \quad (z \in B(y, t)),
$$
$$
\int_{B(y, t)} e^u \, dV \ge (2 M_y)^n \exp\bigl(1 - C(1 + n \log 2)\bigr) \cdot \theta \omega_n t^n = \theta \omega_n \exp\bigl(1 - C(1 + n \log 2)\bigr) =: c(n, \theta) > 0, \tag{4}
$$
where $(2 M_y)^n$ cancels $t^n = (2 M_y)^{-n}$ identically.

Now suppose toward a contradiction that $u(x)$ does not tend to $-\infty$ as $r(x) \to \infty$. Then there exist $K \in \mathbb{R}$ and a sequence $x_j \in M$ with $r(x_j) \to \infty$ and $u(x_j) \ge K$ (hence $m(x_j) \ge e^{K/n}$). Applying (3) and (4) at each $x_j$ yields a ball $B(y_j, t_j)$ of mass at least $c(n, \theta) > 0$ whose points all lie within distance
$$
d(x_j, y_j) + t_j < \frac{2}{m(x_j)} + \frac{1}{2 M_{y_j}} \le \frac{5}{2} e^{-K/n}
$$
of $x_j$. Since $\int_M e^u\,dV < \infty$, pick $R > 0$ large enough that $\int_{M \setminus B(o, R)} e^u\,dV < c(n, \theta)$. For all sufficiently large $j$, $r(x_j) > R + \frac{5}{2} e^{-K/n}$, so $B(y_j, t_j) \subset M \setminus B(o, R)$, contradicting (4). Thus $u(x) \to -\infty$ uniformly as $r(x) \to \infty$. Choosing $R_0 > 0$ so that $u(x) < u(o) - 1$ outside $B(o, R_0)$, compactness of $\overline{B(o, R_0)}$ implies that $u$ attains a global maximum at some $x_0 \in M$.

## 4. The Critical Point Obstruction and Regularity Threshold

Suppose $n \ge 3$ and $u \in C^2(M)$ attains a global maximum at $x_0 \in M$, so $\nabla u(x_0) = 0$. On $\mathbb{R}^n$, the flux map $A(\xi) = |\xi|^{n-2} \xi$ satisfies $|A(\xi)|/|\xi| = |\xi|^{n-2} \to 0$ as $\xi \to 0$, so $A$ is differentiable at $0$ with $DA(0) = 0$; away from $0$, $DA(\xi)$ has eigenvalues $|\xi|^{n-2}$ (tangentially) and $(n-1)|\xi|^{n-2}$ (radially), so $\|DA(\xi)\| \le (n-1)|\xi|^{n-2} \to 0$. Thus $A \in C^1(\mathbb{R}^n)$ with $DA(0) = 0$.

Working in normal coordinates (or a smooth local orthonormal frame) centered at $x_0$, the components of $A(\nabla u)$ are $C^1$ by composition, and their first derivatives vanish at $x_0$ (with Christoffel/frame-derivative terms multiplying $A(\nabla u(x_0)) = 0$). Alternatively, a stronger local estimate is that in normal coordinates $|\nabla u(x)| = O(d(x, x_0))$, so each flux component is $O(d(x, x_0)^{n-1}) = o(d(x, x_0))$, confirming directly that its first partial derivatives vanish at $x_0$. Consequently $\mathrm{div}(A(\nabla u))$ is continuous on $M$ and equals $0$ at $x_0$. Integrating by parts in the weak equation shows that the continuous function $\mathrm{div}(A(\nabla u)) + e^u$ integrates to $0$ against every $\phi \in C_c^\infty(M)$, and hence vanishes identically on $M$. Evaluating at $x_0$ yields $e^{u(x_0)} = 0$, a contradiction. This proves Theorem 1 and Corollary 2.

**Sharpness of the regularity threshold ($n = 2$ and Euclidean bubbles).** At $n = 2$, $A(\xi) = \xi$ has $DA(0) = I$, so a negative Laplacian at a maximum poses no contradiction (and the $n = 2$ conjecture is already handled by [1, Theorem 3.3]). For $n \ge 3$, the finite-mass Euclidean radial solutions classified by Esposito [4, Theorem 1.1] take the form
$$
u(x) = a - n \log\bigl(1 + b r^q\bigr), \qquad q := \frac{n}{n-1}, \quad r := |x - x_0|, \quad b > 0, \quad e^a = n (n b q)^{n-1}
$$
(note that $b > 0$ fixes the peak height $a$; arbitrary vertical shifts at fixed $b$ do not preserve the equation). These solutions are smooth off $x_0$, have finite total mass $|S^{n-1}|(nq)^{n-1}$ and $\theta = 1$, and satisfy $u(x) \to -\infty$ in agreement with the first part of Theorem 1. However, because $1 < q < 2$ for $n \ge 3$, the symmetric second difference quotient along any unit direction behaves as $-2 n b r^{q-2} \to -\infty$ as $r \downarrow 0$ (while $|\nabla u| \sim r^{1/(n-1)}$ is only locally $C^{0,1/(n-1)}$ at $x_0$); thus they lie in the natural weak $C^{1,\alpha}$ class rather than $C^2(\mathbb{R}^n)$ and do not contradict Theorem 1. The same distinction applies to curved radial weak solutions such as [5, Example 3.4]. Finally, uniform decay $u(x) \to -\infty$ alone does not rule out super-logarithmic decay rates (e.g. $-(\log r)^2$), so the logarithmic lower-bound problem for general weak solutions remains open.

## References

[1] X. Cai, *Sharp rigidity for quasilinear Liouville equation on manifolds with nonnegative Ricci curvature*, arXiv:2607.25981v1 (2026), Section 3, Conjecture 3.1 (`\label{conj. converse of prop}`), Proposition 1.3, and Theorems 3.3–3.4.

[2] A. Kasue, *Positive solutions of the $p$-Laplacian with potential terms on weighted Riemannian manifolds with linear diameter growth*, Revista Matemática Iberoamericana 39 (2023), 2233–2288, Section 3, Theorem 3.1, p. 2256. doi:10.4171/RMI/1432.

[3] J. Cheeger and T. H. Colding, *Lower bounds on Ricci curvature and the almost rigidity of warped products*, Annals of Mathematics 144 (1996), 189–237, Theorem 2.11, pp. 198–200. doi:10.2307/2118589.

[4] P. Esposito, *A classification result for the quasi-linear Liouville equation*, Annales de l'Institut Henri Poincaré C, Analyse non linéaire 35 (2018), 781–801, Theorem 1.1. doi:10.1016/j.anihpc.2017.08.002.

[5] G. Catino, D. D. Monticelli, and A. Roncoroni, *On the critical $p$-Laplace equation on Riemannian manifolds*, arXiv:2606.14513v2 (2026), Example 3.4 and Lemma 4.4.

[6] P. Poláčik, P. Quittner, and P. Souplet, *Singularity and decay estimates in superlinear problems via Liouville-type theorems, I: Elliptic equations and systems*, Duke Mathematical Journal 139 (2007), 555–579, Lemma 5.1 and Remark 5.2(a).

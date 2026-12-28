# Transverse Symplectic Stars, Horizontal Transport, and Disproof of Basic Harmonic Cohomology Doubling (Katz, `arXiv:2502.09773v2`, Conjecture 4.1)

## Abstract

We disprove **Conjecture 4.1** of Gabriel Katz, *Contact de Rham cohomology and Hodge structures transversal to the Reeb foliations* (`arXiv:2502.09773v2`, §4; published as Conjecture 2 in *Mathematics* **14** (2026), 1450, DOI `10.3390/math14091450`), and determine the exact degreewise cohomology of the defined complex together with the behavior of the alternative Riemannian operator on smooth and branched quotients.

1. **Symplectic-Star Vanishing of the Printed Laplacian:** The transverse star operator $\star_b$ defined by equations (4.1)–(4.3) of `arXiv:2502.09773v2` (and equations (5)–(7) of *Mathematics* **14**:1450) is induced by the inverse of the skew-symmetric transverse symplectic pairing $\omega = d\beta|_{\xi_\beta}$, not by a positive-definite Riemannian metric. By the classical Koszul–Brylinski symplectic star identity, $\delta_b = \pm[\Lambda, d]$ locally in transverse Darboux coordinates, whence $\Delta_b = d\delta_b + \delta_b d \equiv 0$ identically on the entire basic complex $B^\bullet(X, v)$ up to the boundary, regardless of tangency pattern.
2. **Smooth Horizontal Transport Without Exit Times & Quasi-Isomorphism:** On any compact smooth manifold $X$ with boundary carrying a vector field $v$ admitting a smooth strict Lyapunov function $f$ ($df(v) > 0$), we construct a smooth horizontal primitive $u$ solving $\mathcal{L}_w u = \eta$ ($w = v / df(v)$) for every smooth horizontal form $\eta$ via Lyapunov-graph embedding $j(x) = (x, f(x))$ into a complete extension on $Y \times \mathbb{R}$, completely avoiding nonsmooth boundary exit times at grazing trajectories. Consequently, the inclusion $B^\bullet(X, v) \hookrightarrow \Omega^\bullet(X)$ induces an isomorphism of graded real cohomology algebras.
3. **Exact Replacement Criterion & Disproof:** For every compact connected smooth manifold $X$ with boundary carrying a traversing Reeb field (or any traversing field equipped with a closed basic transverse symplectic form),
   $$
   H^k(\ker \Delta_b, d) \cong H^k(X; \mathbb{R}).
   $$
   Thus the conjectured doubling isomorphism $H^k(X;\mathbb{R}) \oplus H^{k-1}(X;\mathbb{R})$ holds in degree $k$ **if and only if $b_{k-1}(X) = 0$** (with $b_{-1} = 0$); in particular it fails in degree $k = 1$ for **every** nonempty connected example (including the boundary-generic contact solid ball $D^3$ and solid torus $D^2 \times S^1$).
4. **Alternative Transverse Riemannian Operator — Smooth vs. Branched Quotients:** Replacing the symplectic star by a genuine transverse Riemannian star changes the problem: doubling fails on closed smooth quotients $M \times [0,1]$ (ordinary closed Hodge cohomology), holds on smooth oriented quotients with nonempty smooth boundary by Cappell–DeTurck–Gluck–Miller (`math/0508372`), and **still fails** on an explicit boundary-generic contact Reeb flow on the thickened torus $\mathrm{Annulus} \times S^1$ ($1 \le x^2 + t^2 \le 4$, $\beta = dt + x\,d\theta$), whose trajectory space is a branched $4$-edge graph times $S^1$: matching smooth boundary jets at the inner concave fold forces each angular Fourier mode difference to satisfy $D_m'' = m^2 D_m$ with $D_m(1) = D_m'(1) = 0$, collapsing the branched flat-metric harmonic complex to the unbranched dimensions $(1, 2, 1)$ rather than the doubled prediction $(1, 3, 3)$.

---

## 1. The Printed Operator and Vanishing of $\Delta_b$

Let $X$ be a compact connected smooth manifold with boundary carrying a nowhere-vanishing smooth vector field $v$. Write $\iota_v$ for interior multiplication. The basic de Rham complex is
$$
B^k(X, v) = \{\alpha \in \Omega^k(X) : \iota_v \alpha = 0,\; \iota_v d\alpha = 0\},
$$
where smoothness means smooth up to $\partial X$, with no boundary conditions imposed.

### 1.1 Exact Formula Audit and Printed vs. Intended Operator

In `arXiv:2502.09773v2` (pp. 11–12, equations (4.1)–(4.3), `Hodge_structures_26.tex` L628–655) and verbatim in the published version (*Mathematics* **14** (2026), 1450, pp. 13–14, equations (5)–(7) and §6 Conjecture 2), for a Reeb vector field $v = v_\beta$ of a contact form $\beta$ on $X^{2n+1}$ with $\xi_\beta = \ker\beta$ and $\omega = d\beta|_{\xi_\beta}$, the transverse pairing $K_p$ on $\Lambda^p \xi_\beta^*$ is induced pointwise by the inverse of the skew-symmetric bundle isomorphism $\omega^\flat : \xi_\beta \to \xi_\beta^*$. The transverse star $\star_b : B^p \to B^{2n-p}$ is defined by
$$
a \wedge \star_b b = K_p(a, b)\,\frac{\omega^n}{n!}, \qquad \delta_b\big|_{B^p} = (-1)^{p+1} \star_b d \star_b, \qquad \Delta_b = d\delta_b + \delta_b d.
$$
Because $K_p$ is induced by a skew pairing, $K_p$ is skew-symmetric in odd degree and symmetric in even degree; in particular $K_1(dx, dx) = 0$ on a symplectic plane, whereas any Riemannian inverse metric pairs positively. Neither a Riemannian metric nor a compatible almost-complex structure $J_b$ appears in (4.1)–(4.3).

*Remark (Editorial Context & Attribution).* Katz's informal remark after (4.3) claiming zero harmonic differential on closed manifolds (cf. the published equation (8) invoking Hodge decomposition) and the later introduction in the same section of an invariant compatible metric $(g, J_b)$ and $J_b$-twisted star (`v2` p. 15, (4.5)–(4.9); published (11)–(13)) indicate Riemannian intent, but do not alter the algebraic operator actually defined in (4.1)–(4.3). Indeed, on a closed regular Reeb fibration such as the Hopf fibration, pulling back any nonconstant function from the base yields a literal harmonic function ($\Delta_b f = 0$) with $df \neq 0$. The distinction between the basic symplectic star $\star_s$ and the basic Riemannian star $\star_b = J \star_s$ for a compatible triple is systematically articulated in **Raźny** (*Geom. Dedicata* **217**:58 (2023), `arXiv:2207.04112`, §2). Furthermore, for an arbitrary bare traversing vector field without contact or transverse symplectic data, (4.1) does not even define a star operator.

### 1.2 Two-Dimensional Sign Calibration and Koszul–Brylinski Vanishing

**Theorem 1.1.** *Under equations (4.1)–(4.3) of `arXiv:2502.09773v2` (and (5)–(7) of Mathematics 14:1450), $\Delta_b = 0$ identically on $B^\bullet(X, v)$ for every contact Reeb field, with or without boundary. The same holds for any flow equipped with a closed basic transversely symplectic $2$-form $\omega$.*

*Proof.* In any interior flow box, Cartan's formula gives $\mathcal{L}_v d\beta = d(\iota_v d\beta) + \iota_v d^2\beta = 0$, so $\omega$ descends unambiguously to a closed nondegenerate $2$-form on the local transversal, and basic forms pull back from the transversal. Choose local transverse Darboux coordinates $(x_1, y_1, \ldots, x_n, y_n)$ with $\omega = \sum_{a=1}^n dx_a \wedge dy_a$, volume form $\omega^n/n! = dx_1 \wedge dy_1 \wedge \cdots \wedge dx_n \wedge dy_n$, and inverse pairing normalization $K_1(dx_a, dy_a) = +1$, $K_1(dy_a, dx_a) = -1$. Let $L_0 = \sum_{a=1}^n \iota_{\partial_{y_a}} \iota_{\partial_{x_a}}$ be contraction with the transverse Poisson bivector.

- *Explicit $2$-dimensional calibration ($n=1$):* With $\omega = dx \wedge dy$ and $K_1(dx, dy) = +1$, the wedge identity yields $\star_b 1 = dx \wedge dy$, $\star_b(dx \wedge dy) = 1$, $\star_b(dx) = dx$, and $\star_b(dy) = dy$. Consequently,
  $$
  \delta_b(x\,dy) = (-1)^{1+1} \star_b d(x\,dy) = \star_b(dx \wedge dy) = +1, \qquad
  \delta_b(y\,dx) = \star_b(-dx \wedge dy) = -1,
  $$
  matching $[L_0, d](x\,dy) = L_0(dx \wedge dy) = \iota_{\partial_y}\iota_{\partial_x}(dx \wedge dy) = +1$ and $[L_0, d](y\,dx) = -1$.

In arbitrary Darboux dimension $2n$, the classical **Koszul–Brylinski** symplectic star identity (Brylinski 1988, §1.2 and Thm. 2.2.1; Tseng–Yau 2012, (2.6)–(2.8)) gives
$$
\delta_b = (-1)^{p+1} \star_b d \star_b = [L_0, d] = L_0 d - d L_0.
$$
Directly on coordinate symbols: for every $a$, $[L_0, dx_a \wedge] = \iota_{\partial_{y_a}}$ and $[L_0, dy_a \wedge] = -\iota_{\partial_{x_a}}$; on the star side, for a sorted basis monomial $J$, the unique testing monomial $I$ with $K(I, J) \neq 0$ is the sorted Darboux-partner set, with $K(I, J)$ equal to the sorting sign times $(-1)^{\#\{dx_a \in J\}}$, and conjugating exterior multiplication by $\star_b$ reproduces the exact same constant-coefficient contractions with zero zeroth-order term. (Transposing the inverse pairing $K_1$ multiplies $\star_b$ on degree $p$ by $(-1)^p$; since the two stars in $\delta_b$ act in degrees $p$ and $2n - p + 1$, the entire operator $\delta_b$ flips sign uniformly, leaving the anticommutator unchanged.)

Since $d^2 = 0$, we obtain immediately on the interior of $X$:
$$
\Delta_b = d\delta_b + \delta_b d = d(L_0 d - d L_0) + (L_0 d - d L_0) d = d L_0 d - d L_0 d = 0.
$$
Because $\Delta_b \alpha$ is smooth up to $\partial X$ for every $\alpha \in B^\bullet(X, v)$ and vanishes identically on the dense interior, it vanishes everywhere on $X$ including grazing and higher boundary tangencies. Hence $\ker \Delta_b = B^\bullet(X, v)$. $\square$

---

## 2. Smooth Horizontal Transport and Basic-to-Ordinary Quasi-Isomorphism

Katz (`arXiv:2309.14604`, Lemma 6.1 / Cor. 6.1) previously constructed a smooth scalar clock function satisfying $dg(v) = 1$ for a traversing field, and in `arXiv:2502.09773v2` §3 used it to show that $d\beta$ is basic-exact under the Lyapunov hypothesis. We strengthen this to smooth surjectivity of $\mathcal{L}_w$ on horizontal forms of **all degrees**, without ever invoking nonsmooth boundary exit times.

**Lemma 2.1 (Smooth Horizontal Transport).** *Let $X$ be a compact smooth manifold with boundary, $w$ a smooth vector field on $X$, and $f : X \to \mathbb{R}$ a smooth function with $w(f) = 1$. For every smooth horizontal $r$-form $\eta \in \Omega^r(X)$ ($\iota_w \eta = 0$), there exists a smooth horizontal $r$-form $u \in \Omega^r(X)$ satisfying $\iota_w u = 0$ and $\mathcal{L}_w u = \eta$.*

*Proof.* Embed $X$ as a compact domain inside a boundaryless smooth manifold $Y$ (e.g. its double). Using collar neighborhoods and a partition of unity, extend $w$ to a compactly supported (hence complete) smooth vector field $W$ on $Y$ with $W|_X = w$, and extend $\eta$ to a smooth $r$-form $\widetilde{\eta}$ on $Y$. Let $\phi_s : Y \to Y$ ($s \in \mathbb{R}$) denote the global flow of $W$.

On $Y \times \mathbb{R}$, define the complete vector field $V := W + \partial_s$ and the smooth graph embedding $j : X \to Y \times \mathbb{R}$, $j(x) = (x, f(x))$. Because $w(f) = 1$ throughout $X$ (including at boundary points where trajectories exit or graze $\partial X$), the differential satisfies $dj_x(w_x) = (w_x, 1) = V_{j(x)}$, so $w$ is $j$-related to $V$. Let $E := \mathrm{pr}_1^* \widetilde{\eta}$ on $Y \times \mathbb{R}$, and define the modified form
$$
E' := E - ds \wedge \iota_V E.
$$
(For $r = 0$, $\iota_V E = 0$ and $E' = E$.) Then:
1. $\iota_V E' = \iota_V E - ds(V)\,\iota_V E + ds \wedge \iota_V^2 E = \iota_V E - \iota_V E + 0 = 0$;
2. $j^* E' = j^* E - j^*(ds) \wedge j^*(\iota_V E) = \eta - df \wedge \iota_w(j^* E) = \eta - df \wedge \iota_w \eta = \eta$ **identically on $X$**.

Now consider the global diffeomorphism $F : Y \times \mathbb{R} \to Y \times \mathbb{R}$ given by $F(y, s) = (\phi_s(y), s)$, with inverse $F^{-1}(y, s) = (\phi_{-s}(y), s)$. Clearly $F_*(\partial_s) = V$, so $\iota_{\partial_s}(F^* E') = 0$ everywhere on $Y \times \mathbb{R}$. Writing $F^* E'$ as a smooth $s$-parametrized family of spatial $r$-forms $a_s \in \Omega^r(Y)$, define the oriented coefficientwise integral
$$
U_s(y) := \int_0^s a_\tau(y)\,d\tau \qquad (y \in Y,\; s \in \mathbb{R}).
$$
Since $W$ is complete, $U$ is smooth on all of $Y \times \mathbb{R}$ (for both positive and negative $s$), horizontal for $\partial_s$ ($\iota_{\partial_s} U = 0$), and satisfies $\mathcal{L}_{\partial_s} U = F^* E'$. Set $u := j^*(F^{-1})^* U \in \Omega^r(X)$. Because $w$ is $j$-related to $V$ and $V$ is $F$-related to $\partial_s$, naturality of interior product and Lie differentiation under related vector fields yields
$$
\iota_w u = j^*(F^{-1})^*(\iota_{\partial_s} U) = 0, \qquad
\mathcal{L}_w u = j^*(F^{-1})^*(\mathcal{L}_{\partial_s} U) = j^*(F^{-1})^*(F^* E') = j^* E' = \eta
$$
everywhere on $X$, including all boundary tangencies. $\square$

**Theorem 2.2 (Basic-to-Ordinary Quasi-Isomorphism).** *Let $X$ be a compact smooth manifold with boundary and $v$ a smooth vector field on $X$ admitting a smooth strict Lyapunov function $f$ ($df(v) > 0$). Then the inclusion $B^\bullet(X, v) \hookrightarrow \Omega^\bullet(X)$ induces an isomorphism of graded real cohomology algebras $H^\bullet(B^\bullet(X, v), d) \xrightarrow{\;\sim\;} H^\bullet_{\mathrm{dR}}(X; \mathbb{R})$.*

*Proof.* Set $w := v / df(v)$, so $w(f) = 1$; rescaling by a strictly positive smooth function leaves $B^\bullet(X, v)$ unchanged. Given any smooth form $\alpha \in \Omega^k(X)$ with $k \ge 1$, the $(k-1)$-form $\eta := \iota_w \alpha$ is horizontal ($\iota_w \eta = 0$). By Lemma 2.1, choose horizontal $u \in \Omega^{k-1}(X)$ with $\mathcal{L}_w u = \iota_w \alpha$. Cartan's magic formula gives $\iota_w du = \mathcal{L}_w u - d(\iota_w u) = \iota_w \alpha$, so $\widetilde{\alpha} := \alpha - du$ satisfies $\iota_w \widetilde{\alpha} = 0$ and $d\widetilde{\alpha} = d\alpha$.

- *Surjectivity:* If $\alpha \in \Omega^k(X)$ is closed ($k \ge 1$), then $\widetilde{\alpha} = \alpha - du$ is closed and horizontal, hence $\iota_w d\widetilde{\alpha} = 0$, so $\widetilde{\alpha} \in B^k(X, v)$ represents the same de Rham class. For $k = 0$, any closed function is locally constant, hence automatically basic.
- *Injectivity:* Suppose $\alpha \in B^k(X, v)$ satisfies $\alpha = d\gamma$ in $\Omega^k(X)$. If $k = 1$, then $\gamma \in \Omega^0(X)$ satisfies $w(\gamma) = \iota_w d\gamma = \iota_w \alpha = 0$, so $\gamma \in B^0(X, v)$ immediately (note this degree-$1$ injectivity requires no transport lemma). If $k \ge 2$, apply the horizontalization step to $\gamma$ to obtain horizontal $\widetilde{\gamma} = \gamma - du \in \Omega^{k-1}(X)$ with $d\widetilde{\gamma} = d\gamma = \alpha$; since $\iota_w d\widetilde{\gamma} = \iota_w \alpha = 0$, we have $\widetilde{\gamma} \in B^{k-1}(X, v)$. For $k = 0$, injectivity is immediate.

Since the isomorphism is induced by a DGA inclusion, it preserves wedge products. $\square$

**Corollary 2.3 (Disproof and Sharp Replacement of Katz Conjecture 4.1).** *For every compact connected smooth manifold $X$ with boundary carrying a traversing Reeb field (or any traversing field with a closed basic transverse symplectic form),*
$$
H^k(\ker \Delta_b, d) \cong H^k(X; \mathbb{R}) \qquad \text{for all } k \ge 0.
$$
*Since $X$ is compact, its Betti numbers $b_k(X)$ are finite, so the doubling isomorphism $H^k(\ker \Delta_b, d) \cong H^k(X;\mathbb{R}) \oplus H^{k-1}(X;\mathbb{R})$ proposed in Conjecture 4.1 of `arXiv:2502.09773v2` holds in degree $k$ **if and only if $b_{k-1}(X) = 0$** (taking $b_{-1} = 0$). In particular, it fails in degree $k = 1$ (where $b_0(X) = 1$) for **every** nonempty connected manifold $X$ and every boundary tangency pattern.*

*Remark (Secondary Consequence for Topological Invariance).* Combining Theorem 2.2 with the cohomological comparison of Katz (`arXiv:1407.2984`, Theorem 5.1—note that the cohomology equivalence holds for traversing fields, while weak homotopy equivalence is the stronger traversally generic statement) directly yields $H^\bullet(B^\bullet(X, v), d) \cong H^\bullet(\mathcal{T}(v); \mathbb{R})$, addressing the topological-invariance question in Conjecture 4.2 of `arXiv:2502.09773v2` under its stated hypotheses.

---

## 3. Contact Fold Models and the Alternative Transverse Riemannian Problem

### 3.1 Boundary-Generic Contact Counterexamples (With Quotient Boundary)

1. **Contact Solid Ball $D^3$:** On $X = \{(x, y, t) \in \mathbb{R}^3 : x^2 + y^2 + t^2 \le 1\}$, let $\beta = dt + x\,dy$. Then $d\beta = dx \wedge dy$, $\beta \wedge d\beta = dt \wedge dx \wedge dy \neq 0$, and the Reeb field is $v = \partial_t$ (strict Lyapunov function $f = t$). For the boundary defining function $\rho = x^2 + y^2 + t^2 - 1$, $v(\rho) = 2t$ and $v^2(\rho) = 2 > 0$; along the fold circle $\{t = 0, x^2 + y^2 = 1\}$, $\nabla_{x,y}\rho = (2x, 2y) \neq 0$, so $v$ is boundary-generic in the sense of Katz (`arXiv:1407.1345`, Def. 2.1) with nonempty fold locus and trajectory space the closed $2$-disk $D^2$. The literal basic harmonic cohomology dimensions in degrees $(0, 1, 2)$ are **$(1, 0, 0)$**, whereas Conjecture 4.1 predicts **$(1, 1, 0)$**—already refuting Conjecture 4.1 in degree $1$ directly via $t = 0$ smooth descent without even invoking Theorem 2.2.
2. **Contact Solid Torus $D^2 \times S^1$:** On $X = \{(x, t, \theta) \in \mathbb{R}^2 \times S^1 : x^2 + t^2 \le 1\}$, let $\beta = dt + x\,d\theta$ (with $d\theta$ the global invariant $1$-form on $S^1$). Again $v = \partial_t$ is a boundary-generic traversing Reeb field with fold circles at $t = 0, x = \pm 1$ and smooth cylinder quotient $\mathcal{T}(v) = [-1, 1] \times S^1$. Literal dimensions are **$(1, 1, 0)$** versus the conjectured **$(1, 2, 1)$**.

### 3.2 Replacing the Symplectic Star by a Genuine Transverse Riemannian Star

Suppose instead we replace the printed skew star by the Hodge star of a projectable transverse Riemannian metric $h$. Three distinct regimes arise:

1. **Closed Smooth Quotient ($M \times [0,1]$, $v = \partial_t$):** The boundary is everywhere transverse (vacuously boundary-generic, Katz `1407.1345` Def. 2.1), and basic forms identify with $\Omega^\bullet(M)$. For any Riemannian metric $h$ on closed oriented $M$, unrestricted harmonic forms are closed and coclosed by ordinary closed Hodge theory, so $d = 0$ and the cohomology is $H^k(M;\mathbb{R})$ with **no doubling** (e.g., $S^1 \times I$: $(1, 1)$ vs. $(1, 2)$; $T^2 \times I$: $(1, 2, 1)$ vs. $(1, 3, 3)$; $S^2 \times I$: $(1, 0, 1)$ vs. $(1, 1, 1)$). Note this is strictly a Riemannian comparison, not a contact counterexample: a positive-dimensional closed section $M \times \{0\}$ cannot carry an exact symplectic form $d(\beta|_M)$ by Stokes' theorem.
2. **Smooth Oriented Quotient With Nonempty Smooth Boundary:** When smooth basic forms pull back isomorphically from $\Omega^\bullet(M)$ on a compact connected oriented Riemannian manifold $(M, h)$ with $\partial M \neq \varnothing$, the intrinsic transverse Riemannian Laplacian intertwines with $\Delta_M$, so **Cappell–DeTurck–Gluck–Miller** (`arXiv:math/0508372`, Theorem 1) yields genuine doubling $H^k(\mathsf{Harm}^\bullet(M), d) \cong H^k(M;\mathbb{R}) \oplus H^{k-1}(M;\mathbb{R})$ for $0 \le k \le \dim M$ (for the interval $[-1,1]$: $[x\,dx]$ survives because its primitive is not affine; for the flat cylinder $[-1,1] \times S^1$: the zero angular mode gives $(1, 2, 1)$ via $1;\; d\theta, x\,dx;\; x\,dx \wedge d\theta$, while nonzero angular modes are killed by the smooth periodic contracting homotopy $\iota_{\partial_\theta} \circ I_\theta$ preserving flat harmonicity). With a nonconstant transverse metric $h = (1+3x^2)^2 dx^2 + d\theta^2$, substituting arclength $s = x + x^3$ replaces $x\,dx$ by $s\,ds$, and lifts to a nonproduct upstairs metric $g = q^* h + (2+x)^2(dt + x\,d\theta)^2$ on the solid torus ($2+x > 0$) whose horizontal Schur complement recovers $h$. Conversely, a nonprojectable upstairs metric such as $dt^2 + (2+t)^2 dx^2$ on the closed unit disk $x^2 + t^2 \le 1$ (strictly positive definite everywhere since $2+t \ge 1$; note $dt^2 + (1+t)^2 dx^2$ works locally on $t > -1$ but degenerates at $(0,-1)$) sends $1 \mapsto (2+t)\,dx$, which is not basic, showing that an arbitrary upstairs metric does not even preserve $B^\bullet$.
3. **Branched Quotient With Genuine Convex and Concave Reeb Folds (Annulus $\times S^1$):** Replace the disk in $D^2 \times S^1$ by the closed annulus $X = \{(x, t, \theta) : 1 \le x^2 + t^2 \le 4,\; \theta \in S^1\}$ with the same contact form $\beta = dt + x\,d\theta$ and Reeb field $v = \partial_t$. Both the outer circles ($x^2+t^2 = 4, t=0$, convex folds) and inner circles ($x^2+t^2 = 1, t=0$, concave folds) satisfy the boundary-generic derivative conditions ($v(\rho) = 2t$, $v^2(\rho) = 2$, $\partial_x\rho = 2x \neq 0$). The trajectory space $\mathcal{T}(v)$ is a $4$-edge graph (two tails over $[-2,-1]$ and $[1,2]$ joined by two parallel middle edges over $(-1,1)$) times $S^1$, homotopic to $X \simeq T^2$. Literal symplectic-star dimensions are **$(1, 2, 1)$**, whereas doubling predicts **$(1, 3, 3)$**.

**Proposition 3.1 (Branched Flat-Metric Collapse).** *On $X = \mathrm{Annulus} \times S^1$ with the alternative flat transverse Riemannian Laplacian in coordinates $(x, \theta)$, every smooth basic harmonic form descends to the **unbranched** cylinder $[-2, 2] \times S^1$. Consequently, even for the flat transverse Riemannian operator, the basic harmonic cohomology dimensions are **$(1, 2, 1)$** rather than the doubled prediction **$(1, 3, 3)$**.*

*Proof.* Express any horizontal basic form in the global frame $\{1;\; dx, d\theta;\; dx \wedge d\theta\}$. Each coefficient function is constant along every connected vertical trajectory segment. Near the inner fold $x = 1$, choose two fixed-height interior sections $t = +\frac{1}{2}$ and $t = -\frac{1}{2}$ (both lie strictly inside $1 < x^2 + t^2 < 4$ for $x$ near $1$ on both sides). For $x > 1$ (the single-sheet tail), the vertical segment is connected and meets both sections, so the pulled-back coefficient functions $u_+(x, \theta)$ and $u_-(x, \theta)$ agree identically for $x > 1$. By smoothness of the basic form up to the junction, $u_+ - u_-$ and **all** its $x$-derivatives vanish at $x = 1$. (Smoothness alone permits a compactly supported non-harmonic bump on one middle sheet.) For a flat-harmonic basic form, each angular Fourier coefficient $D_m(x)$ of $u_+ - u_-$ on $(-1, 1)$ solves the scalar ODE $D_m''(x) = m^2 D_m(x)$ with initial conditions $D_m(1) = D_m'(1) = 0$ (including $m = 0$, where $D_0'' = 0$ gives $D_0 \equiv 0$). By ODE uniqueness, $D_m \equiv 0$ on $(-1, 1)$ for all $m \in \mathbb{Z}$, so the two middle sheets coincide identically; outer smoothness follows from the section $t = 0$ near $x = \pm 2$. Conversely, pulling back any smooth harmonic form on the unbranched cylinder $[-2,2] \times S^1$ yields a smooth basic harmonic form on $X$. Hence the complexes are isomorphic and have cohomology dimensions $(1, 2, 1) \neq (1, 3, 3)$. $\square$

---

## 4. Independent Exact Computational Verification

Two independent, zero-shared-code pure Python 3.9 standard-library verifiers certify every algebraic symbol identity, horizontal transport differential-form identity, metric/fold calculation, and Fourier ODE jet-matching check using exact integer/rational arithmetic (zero floats, zero external dependencies):

- **`verify_katz_harmonic_cohom_double.py`**: Independently compares the inverse-pairing symplectic star and bivector contraction across `624` exterior-basis/covector combinations in Darboux dimensions $2, 4, 6$, checks integer Fourier symbols, affine vs. quadratic interval/cylinder polynomial complexes by exact matrix rank, convex/concave fold derivatives, four-edge incidence matching, nonconstant pullback metric Schur complements, horizontal transport inverse on test polynomials, and kills `28/28` single-line physical mathematical mutations in both `-B -S` and `-B -S -O`.
- **`verify_katz_harmonic_referee.py`**: Clean-room independent verifier enumerating `912` signed symplectic symbols in dimensions $2, 4, 6$ under both inverse conventions (including polarized quadratic cross-symbols), verifying horizontal transport on `8` polynomial/trigonometric form families under a nontrivial shearing flow $w = \partial_t + x\partial_z$ ($f = t + x$) specialized at both fold radii, verifying exact Fourier jets ($m = 0, 1, 2, 5, 11$) with first-derivative mismatch controls, metric/nonprojectable checks, and killing `36/36` single-line physical mathematical mutations in both `-B -S` and `-B -S -O`.

All continuum, all-mode, and global manifold statements are established by the proofs in Sections 1–3; finite computation independently certifies the algebraic identities and concrete models.

---

## References

- G. Katz, *Contact de Rham cohomology and Hodge structures transversal to the Reeb foliations*, `arXiv:2502.09773v2` (§4, Conjecture 4.1); published as *Mathematics* **14** (2026), 1450, DOI `10.3390/math14091450` (equations (5)–(7), §6 Conjecture 2).
- J.-L. Brylinski, *A differential complex for Poisson manifolds*, *J. Differential Geom.* **28** (1988), 93–114, §1.2 and Theorem 2.2.1. DOI `10.4310/jdg/1214442161`.
- L.-S. Tseng and S.-T. Yau, *Cohomology and Hodge theory on symplectic manifolds: I*, *J. Differential Geom.* **91** (2012), 383–416, `arXiv:0909.5418`, (2.6)–(2.8).
- P. Raźny, *Basic Hodge theory for transversely symplectic foliations*, *Geom. Dedicata* **217** (2023), 58, `arXiv:2207.04112`, §2.
- S. Cappell, D. DeTurck, H. Gluck, and E. Y. Miller, *Cohomology of harmonic forms on Riemannian manifolds with boundary*, `arXiv:math/0508372`, Theorem 1.
- G. Katz, *Traversally generic and versal flows: semi-algebraic models of tangency to the boundary*, `arXiv:1407.1345`, Definition 2.1; *The stratified spaces of real polynomials and trajectory spaces of traversing flows*, `arXiv:1407.2984`, Theorem 5.1; *Recovering contact forms from boundary data*, `arXiv:2309.14604`, Lemma 6.1 / Corollary 6.1.
- A. El Kacimi-Alaoui and G. Hector, *Décomposition de Hodge basique pour un feuilletage riemannien*, *Ann. Inst. Fourier* **36**(3) (1986), 207–227; P. Tondeur, *Geometry of Foliations*, Birkhäuser, 1997.

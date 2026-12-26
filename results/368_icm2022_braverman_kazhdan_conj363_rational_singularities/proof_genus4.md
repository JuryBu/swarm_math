# Canonical and Rational Singularities of Incidence Varieties for All Smooth Curves of Genus Four

**Abstract.** Let $C$ be any smooth complex projective connected curve of genus $g = 4$, and let $E$ be any stable vector bundle on $C$ of rank $2$ and degree $7$. We prove that the Braverman--Kazhdan incidence fourfold $F_E = \{(L, [s]) : L \in \operatorname{Pic}^0(C),\ [s] \in \mathbb{P}H^0(C, E \otimes L)\}$ has canonical—and hence rational—singularities. The proof covers all smooth genus-$4$ curves unconditionally: non-hyperelliptic curves whose canonical image lies on a smooth quadric $Q \cong \mathbb{P}^1 \times \mathbb{P}^1$, non-hyperelliptic curves whose canonical image lies on a singular quadric cone $Q_0$, and all hyperelliptic curves of genus $4$. We construct a synchronous all-order presentation of $R\pi_*$ on a common base by contracting only endpoint acyclic blocks, establish log canonicity along the blow-up of the fixed-subbundle locus via exact scaling product deformations (as germs along the fiber) and projective double slices on fixed equations, transfer analytic log canonicity to algebraic open neighborhoods before invoking Ein--Mustață embedded LCI inversion of adjunction on closed valuation centers, treat both $k=2$ and $k=1$ layers of the codimension-two ($h=2$) hyperelliptic window without denominator degeneration across all root multiplicities, and control every positive-dimensional valuation center via finiteness of saturated degree-$3$ subbundles and a codimension-$2$ secondary blow-up along general fibers of $d=2$ curve centers.

---

## 1. Context, Literature Boundaries, and Main Theorem

Braverman and Kazhdan [BK, Conjecture 3.6(3), `arXiv:2112.08139v2`, p. 9] conjectured that for a stable rank-$2$ vector bundle $E$ of degree $2g-1$ on a smooth projective curve $C$ of genus $g$, the incidence variety $F_E$ has rational singularities (Conjecture 3.6(1)--(2) concern irreducibility and dimension). Kazhdan and Polishchuk [KP, Theorems 4.20 and 4.34, `arXiv:2408.10551v3`] proved rational singularities for $g = 2$ and for non-hyperelliptic curves of genus $3$ (their Theorem 4.13 assumes $\operatorname{End}(J_C) = \mathbb{Z}$ and establishes Conjecture C(i), not the genus-$4$ Conjecture B). Debarre [Deb, Theorem 2, Proposition 4, Lemmas 6--8, `arXiv:2411.02069v1`] proved that for every stable rank-$2$ bundle $E$ of degree $2g-1$, $F_E$ is an irreducible, normal local complete intersection (LCI) of pure dimension $g$, smooth for general $E$, and gave Brill--Noether dimension bounds on $B_r(E) := \{L \in \operatorname{Pic}^0(C) : h^1(E \otimes L) \ge r\}$; in genus $4$, Lemmas 6--8 yield $\dim B_1(E) = 2$, $\dim B_2(E) \le 1$, and via $\dim B_r \le \dim B_{r-2} - 2$ also $\dim B_3(E) \le 0$ (so $B_3(E)$ is finite in $J$) and $B_4(E) = \emptyset$.

**Main Theorem.** *Let $C$ be any smooth complex projective connected curve of genus $4$, and let $E$ be any stable rank-$2$ vector bundle on $C$ of degree $7$. Then $F_E$ has canonical—and equivalently, rational—singularities.*

Scope boundaries: our proof is over $\mathbb{C}$ for smooth connected projective genus-$4$ curves and stable rank-$2$ degree-$7$ bundles. It does not address $g \ge 5$, positive characteristic, a complete analytic classification of individual local singularities, or exact numerical values of all minimal exponents.

---

## 2. Synchronous All-Order Local Model and the Exact Quadratic Term

Fix a closed point $x = (L, [s]) \in F_E$ and set $G = E \otimes L$. Translating in $J = \operatorname{Pic}^0(C)$, we assume the base point is $0 \in J$. Saturating the nonzero section $s \in H^0(C, G)$ produces a short exact sequence
$$
0 \longrightarrow A = \mathcal{O}_C(D) \longrightarrow G \longrightarrow B \longrightarrow 0,
$$
where $D \ge 0$ is an effective divisor of degree $d = \deg D$. Stability of $G$ ($\mu(G) = 7/2$) forces $0 \le d \le 3$. Write
$$
m = h^1(A), \qquad k = h^0(A), \qquad n = h^0(B), \qquad h = h^1(B), \qquad \rho = \operatorname{rank}(\delta_e), \qquad r = h^1(G),
$$
where $\delta_e : H^0(B) \to H^1(A)$ is the connecting homomorphism associated with the extension class $e \in \operatorname{Ext}^1(B, A)$. Note carefully the distinction between $r = h^1(G)$ (which indexes the Brill--Noether strata $B_r(E) \subset J$) and $h = h^1(B)$ (which gives the local codimension of $F_E$ in the smooth ambient space $W$ below). Riemann--Roch and the cohomology long exact sequence give
$$
m = k + 3 - d, \qquad n = 4 - d + h, \qquad r = h + m - \rho, \qquad h^0(G) = r + 1 = k + n - \rho.
$$
By Debarre [Deb, Lemmas 6--8], $r \le 3$ everywhere on $J$, and $B_3(E) \subset J$ is finite.

Choose an algebraic Poincaré family near $0 \in J$ and a single sufficiently positive effective divisor $N$ on $C$ such that $H^1(T(N)) = 0$ simultaneously for $T \in \{A, B, G\}$ in an algebraic Zariski open neighborhood of $0 \in J$. Representing $R\pi_* T$ uniformly on this neighborhood by the evaluation complex $[\pi_* T(N) \to \pi_*(T(N)|_N)]$, both terms are locally free and commute individually with arbitrary base change, so this two-term complex computes the derived pushforward $R\pi_* T$ after arbitrary base change (we do **not** claim that individual cohomology sheaves commute with arbitrary base change—for instance, a general twist of $A$ has no global section—and the proof uses kernels of base-changed matrices rather than base changes of kernel sheaves). The short exact sequence of evaluation complexes is termwise locally split, giving an upper-triangular block complex. On the special fiber $t = 0$, first choose **constant** source and target bases on each endpoint separately, separating kernel, cokernel, and isomorphism summands, with $s$ as the first column of the source of $A$. Then eliminate **only the endpoint contractible (isomorphism) blocks** via Schur complements with local unit pivots (never eliminating a nonzero-rank block of $\delta_e$). This produces an algebraic synchronous all-order block matrix on an algebraic/étale neighborhood of $0 \in J$:
$$
D(t) = \begin{pmatrix} U(t) & M(t) \\ 0 & V(t) \end{pmatrix}, \qquad U(0) = V(0) = 0, \qquad M(0) = \delta_e.
$$
Because $U(0) = 0$ and $V(0) = 0$, any moving endpoint gauge change $P(t), Q(t)$ normalized to $P(0) = I, Q(0) = I$ preserves the first-order differentials $d(PUQ)(0) = dU(0)$ and $d(PVQ)(0) = dV(0)$ (we make **no** claim that $dM(0)$ is invariant under such moving gauges, since nothing in the proof uses $dM(0)$: the proof depends only on the first-order cup-product differentials $dU(0), dV(0)$ and the zero-order value $M(0) = \delta_e$). Equivalently, taking the mapping cone of minimal endpoint complexes shifts $M \mapsto M + UL + RV$, realized by upper-triangular unipotent source/target shears that fix the basepoint $(s, 0)$ when $b = 0$. We never replace $M(t)$ by $M(0)$ in the equations and never conflate matrices evaluated at $t$ and $-t$.

Over any local test ring, the kernel-line functor near $x = (0, [s])$ realizes the subline as a local direct summand whose first coordinate is a unit and hence uniquely normalized to $1$. Writing the column vector as $((1, z)^t, b)^t$ with $z \in \mathbb{C}^{k-1}$ and $b \in \mathbb{C}^n$, the exact all-order equations of this affine chart are
$$
U(t)(1, z)^t + M(t)b = 0, \qquad V(t)b = 0. \tag{1}
$$
The first-order differentials $dU(0)$ and $dV(0)$ on $T_0 J \cong H^1(\mathcal{O}_C)$ are the cup-product maps. Multiplication by $s$ on $H^1(\mathcal{O}_C) \to H^1(A)$ is Serre dual to $W_0 := H^0(K_C(-D)) \xrightarrow{\cdot s} H^0(K_C)$, which is injective since $C$ is smooth and integral. Hence the $m$ top equations $U(t)(1, z)^t + M(t)b = 0$ have a unit Jacobian minor with respect to $m$ base coordinates of $J$. Their zero locus is therefore a smooth algebraic ambient variety $W$ of dimension $4 + (k - 1) + n - m = 4 + h$, carrying local étale (and convergent analytic) coordinates $(p, z, b)$ in which $p \in \mathbb{C}^{4-m}$ are the remaining base coordinates, **all $n$ coordinates of $b$ are retained**, and $t = t(p, z, b)$ is the unique all-order implicit solution.

Inside $W$, $X = F_E$ is cut out by the $h$ fixed algebraic equations $F_i(p, z, b) := (V(t(p, z, b))b)_i = 0$ ($1 \le i \le h$). Since $F_E$ is pure of dimension $4$ and normal ([Deb, Theorem 2]), $(F_1, \dots, F_h)$ is a regular sequence in $\mathcal{O}_{W, x}$. The locus $S := \{b = 0\} \subset W$, parametrized by $(p, z)$, is smooth of codimension $n$ in $W$ and genuinely contained in $X$ (it is the local section locus of the fixed subbundle $A \otimes L^{-1} \subset E$; we do not claim $S$ is the smooth locus of $X$).

**Exact quadratic term for $h \le 1$.** If $h = 0$, then $X = W$ is smooth at $x$. Suppose $h = 1$. Pick a nonzero map $\alpha : B \to K_C$ with divisor $P = \operatorname{div}(\alpha)$, and set
$$
I := s W_0 \subset H^0(K_C), \qquad J_0 := \alpha H^0(B) \subset H^0(K_C).
$$
Since $t(0, z, 0) = 0$ for every $z$, the first-order $z$-derivative of $t$ vanishes, and expanding $t$ to first order gives $t = p + t_b + O(2)$ with $p \in I^\perp \subset H^1(\mathcal{O}_C)$ and $t_b \cup s = -\delta_e b$ in $H^1(A)$. Because $V(0) = 0$, $dM(0)$ does not enter the quadratic term of $F_1 = V(t)b$, whose exact quadratic homogeneous part is
$$
F_1^{[2]} = (p + t_b)(\alpha b) \qquad (p \in I^\perp).
$$
- If $J_0 \not\subset I$, choosing $p \in I^\perp$ and $b$ with $c := p(\alpha b) \neq 0$ produces a $2 \times 2$ Hessian submatrix $\begin{pmatrix} 0 & c \\ c & * \end{pmatrix}$ of determinant $-c^2 \neq 0$, so the Hessian rank of $F_1$ is at least $2$.
- If $J_0 \subset I$, comparing dimensions gives $n = 5 - d \le m = k + 3 - d$, forcing $k \ge 2$. By Clifford's theorem for effective $D$ of degree $d \le 3$, $k \le 2$; hence $k = 2$, $\dim J_0 = \dim I$, and $J_0 = I$. Then $j : H^0(B) \xrightarrow{\sim} W_0$, $b \mapsto \alpha b / s$, is an isomorphism. For every $b \in H^0(B)$, $t_b(\alpha b) = t_b(s \cdot j(b)) = (t_b \cup s)(j(b)) = -\langle \delta_e b, j(b) \rangle = -\langle e, b \cdot j(b) \rangle$. Its polarization is symmetric because $b \cdot j(c) = c \cdot j(b)$ in $\mathbb{C}(C)$, and the rank of this symmetric form (with $p, z$ in its kernel) equals **strictly $\rho = \operatorname{rank}(\delta_e)$**. In particular, for $\rho = 1$ the Hessian rank is $1$, and for $\rho = 0$ the quadratic term vanishes identically.

Whenever the Hessian rank of $F_1$ is at least $2$, $F_1$ splits analytically as $uv + g$ in the remaining coordinates; $g \not\equiv 0$ since otherwise $uv = 0$ is non-integral, contradicting normality of $\mathcal{O}_{X, x}$. By [KP, Lemma 4.17(i)] (or by taking a general line where $g$ restricts nontrivially to obtain an $A_{j-1}$ rational surface singularity and releasing slicing parameters one by one via flatness and deformation of rational singularities), $X$ has a rational singularity at $x$. Thus, for $h = 1$, only $I = J_0$ with $\rho \le 1$ remains.

---

## 3. Blow-Up Discrepancy Bound, Algebraic Globalization, and Scaling Product Deformation

Let $A_W(v)$ denote the log discrepancy on the smooth variety $W$ and $I_X = (F_1, \dots, F_h)$ on the fixed algebraic/étale chart $W$ from Section 2. Let $\pi : \widetilde{W} = \operatorname{Bl}_S W \to W$ be the blow-up along the smooth codimension-$n$ center $S = \{b = 0\}$, with exceptional divisor $T \cong S \times \mathbb{P}^{n-1}$. On the standard affine chart $b_i = \tau$, $b_j = \tau v_j$ ($j \neq i$), the Jacobian determinant is $\pm \tau^{n-1}$, and pulling back each fixed generator $F_\ell$ yields $\tau \cdot (V(t(p, z, \tau v))v)_\ell$. Whenever each $F_\ell$ has a non-identically-zero first-order normal part along $S$ (verified in Sections 4--5 below; we do not require it to be nonzero at every point of $S$), the generic multiplicity of $F_\ell$ along $S$ is exactly $1$, and the strict transform $D_\ell = \pi^* \operatorname{div}(F_\ell) - T$ satisfies the **exact all-order restriction**
$$
D_\ell|_T = (V(t(p, z, 0))v)_\ell. \tag{2}
$$
(Here the term $M(t)b$ vanishes identically upon setting $b = 0$ when restricting to $T$, while $M(t)$ remains fully present in (1) when determining $t(p, z, b)$.)

**Discrepancy bound.** Suppose the algebraic pair $(T, \sum_{\ell=1}^h D_\ell|_T)$ is log canonical (lc) in an analytic neighborhood of the entire projective fiber $\pi^{-1}(x) = \{p = 0, z = 0\} \times \mathbb{P}^{n-1} \subset T$. By complex-analytic smooth Cartier inversion of adjunction ([Fuj, Theorem 1.1, `arXiv:2308.03498`]), the pair $(\widetilde{W}, T + \sum_{\ell=1}^h D_\ell)$ is analytically lc in an analytic neighborhood of $\pi^{-1}(x)$. Now transfer to an algebraic neighborhood before invoking embedded inversion: take any **algebraic** log resolution $\mu : Y \to \widetilde{W}$ of the algebraic pair $(\widetilde{W}, T + \sum_{\ell=1}^h D_\ell)$. Its analytification remains a log resolution with identical Jacobian orders and pullback coefficients, so the closed algebraic non-lc locus $\operatorname{Nlc}(\widetilde{W}, T + \sum_{\ell=1}^h D_\ell)$ (the union of images of SNC components with negative log discrepancy) cannot intersect the fiber $\pi^{-1}(x)$. Since $\pi : \widetilde{W} \to W$ is proper, the complement $U := W \setminus \pi(\operatorname{Nlc}(\widetilde{W}, T + \sum_{\ell=1}^h D_\ell))$ is a **Zariski (or étale) algebraic open neighborhood** of $x$ in $W$ on which $(\pi^{-1}(U), T + \sum_{\ell=1}^h D_\ell)$ is algebraically lc (étale pullback preserves all local discrepancies).

For every algebraic divisorial valuation $v$ over $U$ with center contained in $S \cap U$ (set-theoretic containment $c_U(v) \subset S$ already ensures $t_v := v(I_S) = v(T) \ge 1$ for every normalized prime divisor), non-negativity of $A_{(\widetilde{W}, T + \sum D_\ell)}(v)$ gives
$$
0 \le A_W(v) - (n - 1)t_v - t_v - \sum_{\ell=1}^h \big(v(F_\ell) - t_v\big) = A_W(v) - \sum_{\ell=1}^h v(F_\ell) - (n - h)t_v.
$$
Since $v(I_X) = \min_{1 \le \ell \le h} v(F_\ell)$ satisfies $h\,v(I_X) \le \sum_{\ell=1}^h v(F_\ell)$, we obtain
$$
A_W(v) - h\,v(I_X) \ge A_W(v) - \sum_{\ell=1}^h v(F_\ell) \ge (n - h)\,t_v \ge n - h. \tag{3}
$$
In all remaining windows, $n - h = 4 - d \ge 1$ (and $n - h = 2$ for $d = 2$). By Ein--Mustață's embedded LCI inversion of adjunction [EM2, Theorem 8.1, `arXiv:math/0612862`, Section 8] (specialized to the normal LCI $X \cap U \subset U$ of codimension $h$ with no extra boundary, where the non-LCI correction ideal is trivial; cf. [EM1, `arXiv:math/0301164`] for the Cartier case), for every **proper closed subset** $Z' \subset X \cap U$ with $Z' \subset S \cap U$,
$$
\operatorname{mld}(Z'; X \cap U) = \operatorname{mld}(Z'; U, I_X^h) \ge n - h.
$$
If $Z \subset X$ is the closed center of an algebraic divisorial valuation $v$ on $X$ with $x \in Z$ and $Z \subset S$ near $x$, then $Z' := Z \cap U$ is closed in $X \cap U$ and contained in $S \cap U$, so $A_X(v) \ge \operatorname{mld}(Z'; X \cap U) \ge n - h$. Valuations whose centers cross $S$ (not contained in $S$) are controlled separately in Sections 6 and 7.

We repeatedly apply two precise lc principles:
- **(i) Smooth Cartier inversion of adjunction** ([Kaw, `arXiv:math/0511254`]; complex-analytic [Fuj, Theorem 1.1]): let $Y \subset M$ be a smooth Cartier divisor in a smooth ambient space, and let $\Delta$ be an effective $\mathbb{R}$-Cartier divisor with no component equal to $Y$. If $(Y, \Delta|_Y)$ is lc near a point $y \in Y$, then $(M, Y + \Delta)$ is lc near $y$; by effectivity, $(M, \Delta)$ is also lc near $y$ if $Y$ is an auxiliary slice, whereas if $Y$ is already a coefficient-$1$ component of the boundary, only that single copy of $Y$ is stripped off before restricting $\Delta$.
- **(ii) Holomorphic scaling product deformation (as germs along the fiber)**: let $H_1(p, z, v), \dots, H_h(p, z, v)$ be fixed holomorphic functions with $H_\ell(0, z, v) \equiv 0$. Introduce a scalar parameter $\sigma \in \mathbb{C}$ and set $\widetilde{H}_\ell(\sigma, p, z, v) := H_\ell(\sigma p, z, v)/\sigma$, which is holomorphic everywhere and restricts at $\sigma = 0$ to the exact linear-in-$p$ part of $H_\ell$. Suppose that at every point of the fiber $\{p = 0, z = 0\} \times \mathbb{P}^{n-1}$ inside $\{\sigma = 0\}$, the sum $\sum_{\ell=1}^h \operatorname{div}(\widetilde{H}_\ell|_{\sigma=0})$ is lc and no $\widetilde{H}_\ell|_{\sigma=0}$ vanishes identically (so $\{\sigma = 0\}$ is not a component of $\sum \operatorname{div}(\widetilde{H}_\ell)$). By (i), the total pair with $\{\sigma = 0\}$ is lc near the fiber, and stripping the auxiliary boundary $\{\sigma = 0\}$ leaves the total pair $\big(M \times \mathbb{C}_\sigma, \sum \operatorname{div}(\widetilde{H}_\ell)\big)$ lc on an open neighborhood of $\{(\sigma, p, z) = (0, 0, 0)\} \times \mathbb{P}^{n-1}$. For each point $(0, 0, [v_0])$ of the fiber and any small $\sigma_0 \neq 0$, the scaling map $(p, z, v, \sigma) \mapsto (\sigma p, z, v, \sigma)$ is biholomorphic **as a germ** at $(0, 0, [v_0], \sigma_0)$ (mapping a suitable shrinking open neighborhood onto an open product neighborhood) and $\sigma^{-1}$ is a unit; hence as a germ at $(0, 0, [v_0], \sigma_0)$, the total pair is **isomorphic to the product germ** of the original fixed pair $\big(M, \sum \operatorname{div}(H_\ell)\big)$ at $(0, 0, [v_0])$ with a smooth $1$-dimensional germ $\Delta_{\sigma_0}$. Since the product of a non-lc germ with a smooth germ remains non-lc (a log resolution of the factor times $\Delta_{\sigma_0}$ is a log resolution of the product with identical discrepancies), choosing a finite subcover of the compact projective fiber $\mathbb{P}^{n-1}$ yields a common small nonzero $\sigma_0$ certifying that the original fixed pair $\big(M, \sum \operatorname{div}(H_\ell)\big)$ is lc at every point of $\{p = 0, z = 0\} \times \mathbb{P}^{n-1}$ (and hence on an open neighborhood of the entire fiber). (We do **not** invoke the false general statement that lc of a total space implies lc of an arbitrary special fiber.)

---

## 4. Unified Double-Slice for $h = 1$ and Both Non-Hyperelliptic Quadric Strata

For $h = 1$, only $I = J_0$ with $k = 2$ and $\rho \le 1$ remains. Choose a basis $(s, y)$ of $H^0(A)$ and set $s_z = s + z y$. Multiplication by any nonzero $s_z$ is injective on $W_0$ of constant rank $m$, so $\operatorname{Ann}(s_z W_0) \subset H^1(\mathcal{O}_C)$ forms a holomorphic vector bundle of rank $4 - m$ over the $z$-line.

**Claim.** *There exists $T_0 \in \operatorname{Ann}(s W_0)$ such that $T_0(y W_0) \neq 0$.*

*Proof.* Otherwise $y W_0 \subset s W_0$ inside $H^0(K_C)$. Then multiplication by the nonconstant rational function $f := y/s \in \mathbb{C}(C)$ preserves the finite-dimensional nonzero space $W_0$. Applying its characteristic polynomial over $\mathbb{C}$ to any nonzero element of $W_0$ yields a nonzero constant-coefficient polynomial relation for $f$ in the function field $\mathbb{C}(C)$, forcing $f$ to be constant, a contradiction. $\square$

Extend $T_0$ to a nowhere-vanishing holomorphic section $T(z) \in \operatorname{Ann}(s_z W_0)$ near $z = 0$. Using the linear isomorphism between $p$-derivatives of $t(p, z, 0)$ and $\operatorname{Ann}(s_z W_0)$, complete $T(z)$ to a holomorphic frame of $p$-coordinates varying holomorphically in $z$, with $\lambda$ the coordinate along $T(z)$. Setting the remaining $4 - m - 1$ coordinates of $p$ to $0$, the identity $t(0, z, 0) = 0$ gives $t(\lambda, z, 0) = \lambda T(z) + O(\lambda^2)$. Since $\alpha v = s \cdot j(v)$ and $s = s_z - z y$ while $T(z) \in \operatorname{Ann}(s_z W_0)$, we obtain
$$
\frac{V(t(\lambda, z, 0)) v}{\lambda}\bigg|_{\lambda = 0} = T(z)(s \cdot j(v)) = -z\, T(z)(y \cdot j(v)) = -z\, L_z(v), \tag{4}
$$
where $L_z(v) := T(z)(y \cdot j(v))$ is a holomorphic family of linear forms on $H^0(B)$ with $L_0 \neq 0$.

For every small $z$, $L_z$ is a nonzero linear form on $H^0(B)$. On any projective affine chart $v_i = 1$ of $\mathbb{P}^{n-1}$, at any zero of $L_z$, at least one off-pivot partial derivative of $L_z$ must be nonzero (otherwise the pivot coefficient would also vanish, contradicting $L_z \neq 0$). Hence on $\{\lambda = 0\} \times \mathbb{P}^{n-1}$, the divisor $\operatorname{div}(z \cdot L_z(v))$ is everywhere either smooth or an SNC union of two transverse smooth divisors $\{z = 0\}$ and $\{L_z(v) = 0\}$ (with transverse local coordinates $(z, L_z)$ at their intersection). Notice that $-z L_z(v)$ does **not** vanish identically on $\{\lambda = 0\}$ (vanishing along $\{z = 0\}$ is codimension $1$ inside $\{\lambda = 0\}$, not a factor of $\lambda$). Thus $\{\lambda = 0\}$ is not a component of $\operatorname{div}((V(t)v)/\lambda)$ and appears with coefficient $1$ in $\operatorname{div}(V(t)v) = \{\lambda = 0\} + \operatorname{div}((V(t)v)/\lambda)$. Applying Section 3(i) along $\{\lambda = 0\}$ (retaining $\{\lambda = 0\}$ as a coefficient-$1$ boundary component) and then releasing the remaining auxiliary $p$-coordinates one by one (none of which lies in the support of the remaining divisor because the final restriction $-z L_z(v) \not\equiv 0$) shows that $(T, D_1|_T)$ is lc along the entire fiber $\{p = 0, z = 0\} \times \mathbb{P}^{n-1}$, and simultaneously confirms that the first-order normal part of $F_1$ does not vanish identically along $S$. Therefore (3) holds with gain $n - h = 4 - d \ge 1$ ($n - h = 1$ for $d = 3$, and $n - h = 2$ for $d = 2$), **without requiring a nonzero Hessian or $cA_1$ splitting**.

**Closure of all non-hyperelliptic genus-$4$ curves (both $Q$ and $Q_0$).** When $C$ is non-hyperelliptic, $|K_C|$ separates all length-$2$ subschemes (including non-reduced ones).
- For $d = 2, h = 1$: either $k = 1$ (already $n > m$, giving Hessian rank $\ge 2$), or $\deg(K_C/B) = 1$, so the base divisor of $J_0 = \alpha H^0(B)$ is a single point $P$ which cannot contain $D$ of degree $2$; hence $J_0 \not\subset I$.
- For $d = 3, h = 1$: the difficult case $I = J_0$ forces both $A$ and $K_C(-D)$ to be base-point-free $g^1_3$'s (a base point would yield a $g^1_2$, contradicting non-hyperellipticity). The base divisor of $I = sW_0$ is $D$, so $J_0 = I$ yields $P \le D$, $D = P + q$ (allowing $q \in \operatorname{Supp} P$ with multiplicity), and $B = K_C(-D)(q)$. On a smooth canonical quadric $Q$, the two complementary rulings $A$ and $K_C/A$ give a Petri multiplication map whose image is the $4$-dimensional space of Segre bilinear forms with kernel $0$. On a singular canonical quadric cone $Q_0$, $A \cong K_C/A$, the multiplication map has $1$-dimensional skew kernel $\bigwedge^2 H^0(A)$ and $3$-dimensional image $\operatorname{Sym}^2 H^0(A) \subset H^0(K_C)$, leaving one independent canonical section outside this $3$-dimensional image. In **both** cases—even on double rulings or with $\rho = 0$—the double-slice (4) holds unconditionally and gives (3) with $n - h = 1$.
- For $h = 2$: Serre duality gives $h^0(K_C/B) = h = 2$ with $\deg(K_C/B) = d - 1 \le 2$, which is impossible on a non-hyperelliptic curve. Combined with Section 6, this settles all non-hyperelliptic genus-$4$ curves ($Q$ and $Q_0$).

---

## 5. Hyperelliptic Codimension-Two ($h = 2$) Window: Both $k = 2$ and $k = 1$

Suppose $h = 2$ (meaning $X$ has codimension $2$ in $W$; note this window covers both $r = 2$ and $r = 3$, and should not be conflated with the Brill--Noether locus $B_3(E) \subset J$). By Serre duality, $h^0(K_C/B) = h = 2$ with $\deg(K_C/B) = 6 - (7 - d) = d - 1 \le 2$, forcing $d = 3$, $C$ hyperelliptic with hyperelliptic pencil $H = g^1_2$, $K_C/B = H$, $K_C = 3H$, $B = 2H$, and $n = 4 - 3 + 2 = 3$. Since $d = 3$, Clifford's theorem allows **both** $k = 1$ and $k = 2$ (with $m = k$).

For $j \le 4$, the double cover $\phi_* \mathcal{O}_C \cong \mathcal{O}_{\mathbb{P}^1} \oplus \mathcal{O}_{\mathbb{P}^1}(-5)$ identifies $H^0(jH)$ with binary forms of degree $j$ (no anti-invariant sections). Fix a single constant basis $\{1, x\}$ of $H^0(H)$ once and for all for the fixed point $x = (L, [s])$ (chosen so $\infty$ avoids the relevant roots below). This fixes the **two original algebraic row equations** $F_1, F_2$ on $W$ across the entire projective fiber $\mathbb{P}^2$. Applying the holomorphic scaling product deformation Section 3(ii) along $p = 0$ to $(D_1|_T, D_2|_T)$ yields at $\sigma = 0$ the fixed pair of linear-in-$p$ row equations
$$
H_1 := T_z(b) = 0, \qquad H_2 := T_z(x b) = 0, \tag{5}
$$
where $T_z \in \operatorname{Ann}(s_z H^0(K_C/A))$ (with no $z$-coordinate when $k = 1$) parametrizes the $p$-space, and $b = B_0 + B_1 x + B_2 x^2$ represents $[b] \in \mathbb{P}^2$. We prove that the divisor sum $\operatorname{div}(H_1) + \operatorname{div}(H_2)$ (never replacing the codimension-$2$ ideal by a principal ideal) is lc along the entire fiber $\{T_z = 0\} \times \mathbb{P}^2$.

### Subcase 5.1: $k = 2$ ($m = 2$, $\dim p = 2$, $\rho \in \{1, 2\}$)

A base-point-free $g^1_3$ on a hyperelliptic genus-$4$ curve would combine with $H$ to give a morphism $C \to \mathbb{P}^1 \times \mathbb{P}^1$ whose degree divides $\gcd(2, 3) = 1$, hence birational onto a curve of bidegree $(2, 3)$ and arithmetic genus $(2-1)(3-1) = 2 < 4$, impossible. Thus $A = H(q_0)$ for a base point $q_0 \in C$, and $K_C/A = H(\iota q_0)$. Consequently, $s_z H^0(K_C/A)$ consists of all binary cubics divisible by $l_0 l_z$, where $l_0$ cuts out $q_0 + \iota q_0$ and $l_z$ cuts out the moving $H$-fiber of $s_z$ (at a Weierstrass point $q_0 = \iota q_0$ only the multiplicity upstairs changes).

Fix affine coordinates with $\infty$ avoiding the roots of $l_0$ and $l_0$ at $x = 0$, so $l_0 = x$ and $l_z \propto x - \zeta$, where $\zeta$ is the local Möbius coordinate on the pencil line $\mathbb{P}^1$ (unramified in $z$, coinciding with the collision parameter at $\zeta = 0$). For **all** $\zeta$ (including the dual-number collision $\zeta = 0$), the quotient $R_\zeta = \mathbb{C}[x]/(x(x - \zeta))$ has basis $\{1, x\}$, so $T_z$ is parametrized by the two free analytic coordinates $u := T_z(1)$, $v := T_z(x)$, with
$$
T_z(x^2) = \zeta v, \qquad T_z(x^3) = \zeta^2 v,
$$
with **no division by $\zeta$**. Setting $a := B_0$ and $c := B_1 + \zeta B_2$, the two fixed equations (5) are identically
$$
H_1 = u a + v c, \qquad H_2 = v(a + \zeta c). \tag{6}
$$
We check that $\operatorname{div}(H_1) + \operatorname{div}(H_2) = \operatorname{div}(ua + vc) + \{v = 0\} + \operatorname{div}(a + \zeta c)$ is lc at every point of the fiber $\{u = v = 0\} \times \mathbb{P}^2$ across all three projective charts $[B_0 : B_1 : B_2] \in \mathbb{P}^2$:
1. First, $H_1|_{v=0} = ua \not\equiv 0$ and $(a + \zeta c)$ is independent of $v$, so $\{v = 0\}$ appears with exact coefficient $1$ in $\operatorname{div}(H_1) + \operatorname{div}(H_2)$. Stripping this single copy of $\{v = 0\}$ and restricting the remaining two factors to $\{v = 0\}$ gives the boundary $\Delta_1 := \{u = 0\} + \{a = 0\} + \operatorname{div}(a + \zeta c)$.
2. **Chart $B_0 = 1$**: here $a = 1$ is a unit; $\Delta_1 = \{u = 0\} + \operatorname{div}(1 + \zeta B_1 + \zeta^2 B_2)$. At $\zeta = 0$ the second factor is $1$ (unit); wherever $1 + \zeta B_1 + \zeta^2 B_2 = 0$, necessarily $\zeta \neq 0$, so $\partial/\partial B_1 = \zeta \neq 0$, giving a smooth divisor transverse to $\{u = 0\}$ (SNC).
3. **Charts $B_1 = 1$ and $B_2 = 1$**: at points with $a \neq 0$, $\{a = 0\}$ is a unit and $\{a + \zeta c = 0\}$ is smooth in $[B]$ and independent of $u$ (SNC). At points with $a = 0$ (without fixing $\zeta$ in advance!), $\{a = 0\}$ appears with coefficient $1$ in $\Delta_1$ and is not a component of $\{u = 0\} + \operatorname{div}(a + \zeta c)$ because $(a + \zeta c)|_{a=0} = \zeta c \not\equiv 0$. Applying Section 3(i) along $\{a = 0\}$ strips this single copy of $\{a = 0\}$ and leaves the restricted boundary $\{u = 0\} + \{\zeta = 0\} + \{c = 0\}$:
   - On $B_1 = 1$, $a = B_0$ and $c = 1 + \zeta B_2$: at $\zeta = 0$, $c = 1$ is a unit (so $\{u = 0\} + \{\zeta = 0\}$ is SNC); wherever $c = 0$, necessarily $\zeta \neq 0$ and $\partial c / \partial B_2 = \zeta \neq 0$ (independent of $u$ and disjoint from $\{\zeta = 0\}$, hence SNC).
   - On $B_2 = 1$, $a = B_0$ and $c = B_1 + \zeta$: the coordinate map $(u, \zeta, B_1) \mapsto (u, \zeta, c)$ has Jacobian determinant $1$, so $\{u = 0\} + \{\zeta = 0\} + \{c = 0\}$ is SNC everywhere, including the deepest collision point $u = v = a = c = \zeta = 0$.

Two applications of Section 3(i) recover $\{a = 0\}$ and $\{v = 0\}$ with exact coefficient $1$, showing $\operatorname{div}(H_1) + \operatorname{div}(H_2)$ is lc along the entire fiber $\{u = v = 0\} \times \mathbb{P}^2$. Since neither $H_1$ nor $H_2$ vanishes identically, each original row's first-order normal part does not vanish identically along $S$. By Section 3(ii) and (3), we obtain $A_W(v) - 2 v(I_X) \ge (3 - 2)t_v = t_v$ on an algebraic neighborhood of $x$.

### Subcase 5.2: $k = 1$ ($m = 1$, $\dim p = 3$, $\rho \in \{0, 1\}$)

Here $z$ is absent, $\dim W_0 = 1$, and $s W_0 = \mathbb{C} \cdot f$ for a nonzero binary cubic $f$. Fix a single constant basis $\{1, x\}$ of $H^0(H)$ so $\infty$ avoids the zeros of $f$, making $f$ monic of degree $3$. This fixes the two original row equations $H_1 = T(b)$ and $H_2 = T(xb)$ globally on $\mathbb{P}^2$, where $T \in \operatorname{Hom}_{\mathbb{C}}(R, \mathbb{C})$ on $R = \mathbb{C}[x]/(f)$ has three free analytic coordinates $(T(1), T(x), T(x^2))$.

Fix any projective direction $[b_0] \in \mathbb{P}^2$ (since $\deg b_0 \le 2 < 3$, $b_0 \neq 0$ in $R$).
- **Generic directions ($b_0, x b_0$ linearly independent in $R$)**: some $2 \times 2$ minor of $(H_1, H_2)$ with respect to $(T(1), T(x), T(x^2))$ is nonzero at $[b_0]$, so $\operatorname{div}(H_1) + \operatorname{div}(H_2)$ is SNC at $\{T = 0\} \times \{[b_0]\}$. Note that every point on the line $\{B_2 = 0\}$ (degree $\le 1$) satisfies $\deg(x b_0) \le 2 < 3$, so $b_0$ and $x b_0$ are automatically linearly independent in $R$; thus **no eigen-direction lies on $\{B_2 = 0\}$**.
- **Eigen-directions ($x b_0 \equiv \xi b_0 \pmod{f}$ for some $\xi \in \mathbb{C}$)**: then $(x - \xi)b_0$ is a nonzero cubic multiple of $f$, so $\xi$ is a root of $f$ and $b_0 \propto f/(x - \xi)$, which lies in the monic quadratic chart $B_2 = 1$. To analyze a neighborhood of $\{T = 0\} \times \{[b_0]\}$ **for the original fixed pair** $(H_1, H_2)$, introduce the local shifted coordinate $x' := x - \xi$ (with $f(x) = x'(x'^2 + d x' + e)$ allowing all four root configurations: three distinct roots $e \neq 0, d^2 \neq 4e$; double root at $\xi$ with $e = 0, d \neq 0$; double root away from $\xi$ with $d^2 = 4e \neq 0$; triple root $d = e = 0$). Writing $b(x) = x'^2 + (d + c)x' + (e + a)$ centered at $(a, c) = (0, 0)$ and setting $U := T(1)$, $V := T(x')$, $W' := T(x'^2)$, the original first row is the **smooth** hypersurface $H_1 = T(b) = W' + (d + c)V + (e + a)U = 0$ (unit derivative in $W'$). Crucially, shifting $x \mapsto x' = x - \xi$ changes $H_2 = T(xb)$ to $T(x' b) = H_2 - \xi H_1$; while $\operatorname{div}(T(x' b)) \neq \operatorname{div}(H_2)$ in the ambient space, **their restrictions to the smooth hypersurface $\{H_1 = 0\}$ are identical**:
$$
H_2\big|_{H_1 = 0} = T(x' b)\big|_{H_1 = 0} = \big(T(x' b) - c\,T(b)\big)\big|_{H_1 = 0}.
$$
Using $x'^3 \equiv -d x'^2 - e x' \pmod{f}$, we have $x' b(x') - c\,b(x') \equiv (a - dc - c^2)x' - c(e + a) \pmod{f}$, so setting $A := a - dc - c^2$,
$$
H_2\big|_{H_1 = 0} = A\,(V - c\,U) - c(e + dc + c^2)U. \tag{7}
$$
Observe that $(A, c, V, U, H_1)$ has Jacobian determinant $1$ with respect to $(a, c, V, U, W')$, so $(A, c, V, U)$ are smooth coordinates on $\{H_1 = 0\}$. Restricting the right-hand side of (7) to the auxiliary smooth hypersurface $\{U = 0\} \subset \{H_1 = 0\}$ yields simply $A \cdot V$, which is SNC uniformly across all four root types (including the triple-root case $d = e = 0$, where $c(e + dc + c^2) = c^3$ multiplies $U$ and does not affect the $U = 0$ slice!). Since $A V \not\equiv 0$, $\{U = 0\}$ is not a component of $\operatorname{div}(H_2|_{H_1=0})$ and $\{H_1 = 0\}$ is not a component of $\operatorname{div}(H_2)$. Applying Section 3(i) inside $\{H_1 = 0\}$ along $\{U = 0\}$ (and then dropping the auxiliary boundary $\{U = 0\}$ by effectivity) proves that $\big(\{H_1 = 0\}, \operatorname{div}(H_2|_{H_1=0})\big)$ is lc near $\{T = 0\} \times \{[b_0]\}$. Applying Section 3(i) once more along the smooth hypersurface $\{H_1 = 0\}$ proves that the **original fixed pair** $\operatorname{div}(H_1) + \operatorname{div}(H_2)$ is lc near $\{T = 0\} \times \{[b_0]\}$.

Covering the entire fiber $\{T = 0\} \times \mathbb{P}^2$ by these open neighborhoods for the single fixed pair $(H_1, H_2)$, Section 3(ii) and (3) yield $A_W(v) - 2 v(I_X) \ge (3 - 2)t_v = t_v$ on an algebraic neighborhood of $x$, for all permissible $\rho \in \{0, 1\}$.

**Remark on minimal exponent vs. log canonical threshold.** By [CDMO, Corollary 1.7, `arXiv:2208.03277v3`, p. 5], for a pure-codimension-$c$ LCI closed subscheme $X$ of a smooth irreducible variety $W$, $X$ has rational singularities if and only if its minimal exponent with respect to this embedding satisfies $\widetilde{\alpha}(X) > c$; and by [CDMO, Remark 4.5, equation (34), p. 16], $\operatorname{lct}(W, X) = \min(\widetilde{\alpha}(X), c)$. Thus, once Sections 6--7 prove that $F_E$ has rational singularities, for the codimension-$2$ embedding $X \subset W$ at any $h = 2$ point we deduce $\widetilde{\alpha}(X) > 2$ and $\operatorname{lct}(W, X) = 2$ (without claiming $\operatorname{lct} = 2$ for arbitrary normal codimension-$2$ LCIs—for example, $(w, x^4 + y^4 + z^4) \subset \mathbb{A}^4$ has weight vector $(4, 1, 1, 1)$ giving $\operatorname{lct} \le 7/4 < 2$—and without claiming $\operatorname{lct} > 2$).

---

## 6. Controlling Arbitrary-Dimensional Centers in Degree $d = 3$

**Proposition 6.1.** *For a fixed stable rank-$2$ bundle $E$ of degree $7$ on a smooth genus-$4$ curve $C$, there are only finitely many saturated line subbundles $N \subset E$ of degree $3$ (counted as subbundles inside $E$).*

*Proof.* If no saturated degree-$3$ subbundle exists, the claim is trivial. Otherwise fix one, $A_* \subset E$, with quotient $B_* = E / A_*$ of degree $4$ and extension class $e_* \in H^1(A_* \otimes B_*^{-1})$; stability of $E$ gives $e_* \neq 0$. Any other saturated degree-$3$ subbundle $N \subset E$ ($N \neq A_*$) projects nontrivially to $B_*$ (a zero projection would place $N \subset A_*$ of the same degree, forcing $N = A_*$), so its image in $B_*$ has cokernel of length $1$ and equals $B_*(-w)$ for a unique $w \in C$; hence $N \cong B_*(-w)$. Lifting $B_*(-w) \to B_*$ to $E$ forces $e_*$ to lie in $\ker\big(H^1(A_* B_*^{-1}) \to H^1(A_* B_*^{-1}(w))\big)$. Setting $M := K_C B_* A_*^{-1}$, Serre duality identifies this kernel with the image of the dual of evaluation $\operatorname{ev}_w : H^0(M) \to M|_w$ (which has dimension $1$ if $w$ is not a base point of $|M|$, and dimension $0$ if $w$ is a base point). Since $e_* \neq 0$, $w$ cannot be a base point of $|M|$ (e.g., if $B_* A_*^{-1} \cong \mathcal{O}_C(w)$ then $M = K_C(w)$ has $w$ as a base point and $\operatorname{ev}_w = 0$, excluding such $w$). Moreover $\deg M = 6 + 4 - 3 = 7$, so Riemann--Roch gives $h^0(M) \ge 4$; removing the fixed base divisor of $|M|$ yields a base-point-free complete linear system inducing a nonconstant morphism $C \to \mathbb{P}^N$ (a constant image would make all sections proportional), so the fiber over $[e_*]$ is finite. Thus only finitely many isomorphism classes of $N$ occur.

Now fix one isomorphism class $N$ occurring as a saturated degree-$3$ subbundle $N \subset E$ with quotient $Q = E/N$ of degree $4$. Consider
$$
0 \longrightarrow \mathcal{O}_C \longrightarrow E \otimes N^{-1} \longrightarrow Q \otimes N^{-1} \longrightarrow 0,
$$
where $\deg(Q \otimes N^{-1}) = 1$. If $h^0(Q \otimes N^{-1}) = 0$, then $h^0(E \otimes N^{-1}) = 1$ immediately. Otherwise, since $g = 4 > 0$, $Q \otimes N^{-1} \cong \mathcal{O}_C(w)$ for a unique $w \in C$ with $h^0(\mathcal{O}_C(w)) = 1$. From $0 \to \mathcal{O}_C(-w) \to \mathcal{O}_C \to \mathbb{C}_w \to 0$, the evaluation map $H^0(\mathcal{O}_C) \xrightarrow{\sim} \mathbb{C}_w$ is an isomorphism, so $H^1(\mathcal{O}_C(-w)) \xrightarrow{\sim} H^1(\mathcal{O}_C)$ is an isomorphism. Since $E$ is stable, the extension class $e_N \in H^1(\mathcal{O}_C(-w))$ is nonzero, so the connecting map sends the canonical section $s_w$ to a nonzero class in $H^1(\mathcal{O}_C)$. Hence $\dim \operatorname{Hom}(N, E) = h^0(E \otimes N^{-1}) = 1$, and each isomorphism class embeds uniquely as a subbundle of $E$. $\square$

For each of the finitely many saturated degree-$3$ subbundles $N \subset E$, the universal effective divisor of degree $3$ induces a proper morphism $\operatorname{Sym}^3 C \to F_E$, $D' \mapsto (\mathcal{O}_C(D') \otimes N^{-1}, [\text{canonical section of } N \otimes \mathcal{O}_C(D') \otimes N^{-1}])$, whose image $S_N \subset F_E$ is closed. Over any local test ring near a point $x \in S_N$, the condition that a section projects to $0$ in the quotient $E/N$ coincides locally with $S = \{b = 0\} \subset W$.

Let $v$ be any algebraic divisorial valuation on $X = F_E$ with closed irreducible center $Z \subset X$, and suppose the generic point of $Z$ lies in any difficult $d = 3$ stratum. Since the saturation of a nonzero section is unique in the function field, every point of this dense stratum lies in $\bigcup_N S_N$. Because there are finitely many closed subsets $S_N$ and $Z$ is irreducible, $Z$ must be contained in a single $S_N$. Choosing a general closed point $x \in Z$ (lying in that dense stratum, so the saturated subbundle at $x$ is $N \otimes L$) and taking the algebraic open neighborhood $U$ of $x$ from Section 3 (via Sections 4--5), we have $Z \cap U$ closed in $X \cap U$ and set-theoretically contained in $S_N \cap U = S \cap U$. Inequality (3) and [EM2, Theorem 8.1] therefore yield $A_X(v) \ge \operatorname{mld}(Z \cap U; X \cap U) \ge n - h = 1$. This controls **every** valuation center in $d = 3$ regardless of its dimension.

---

## 7. The $d = 2$ Crossing Window and Complete Exhaustion

The sole remaining difficult window with $d < 3$ is $(d, h, k, \rho, r) = (2, 1, 2, 1, 3)$ on a hyperelliptic curve (the **$d = 2$ crossing window**; note it has $r = 3$, so its image in $J$ lies in the finite locus $B_3(E)$). Here $d = 2, h = 1, I = J_0$ forces $A = H$, $\deg P = 1$; since canonical sections are pullbacks of binary cubics, $H^0(K_C(-p))$ vanishes along the entire conjugate fiber $p + \iota p$ (including the ramified divisor $2p$ when $p$ is Weierstrass), so $D = p + q$ with $q = \iota p$ and $B = K_C(-p) = 2H(q)$. Here $m = 3$, and $r = 1 + 3 - \rho \le 3$ excludes $\rho = 0$, while $\rho \ge 2$ has Hessian rank $\ge 2$, leaving only $\rho = 1, r = 3$.

Let $v = \operatorname{ord}_{P_X}$ be an intrinsic divisorial valuation on $X$ with closed irreducible center $Z \subset X$, realized by a prime divisor $P_X$ on a smooth log resolution $\mu : Y \to X$, and suppose the generic point of $Z$ lies in this $d = 2$ crossing window. Since $r = 3$, the image of this dense stratum in $J$ lies in the finite set $B_3(E)$; by irreducibility of $Z$, $L \in B_3(E)$ is fixed along the stratum, hence $G = E \otimes L$, $B = \det(G) \otimes H^{-1}$, $q$, and $D = p + q$ are all fixed (a single point has no nontrivial linear equivalence on a curve of positive genus). Thus this dense stratum lies in the image of the linear embedding
$$
\mathbb{P}\operatorname{Hom}(H, G) \hookrightarrow \mathbb{P}H^0(G), \qquad [i] \longmapsto [i(s_D)]
$$
(injective on nonzero homomorphisms by evaluation in the function field).

**Lemma 7.1.** *At any point of the $d = 2$ crossing window ($\rho = 1, r = 3$), we have $h^0(G \otimes H^{-1}) \le 2$.*

*Proof.* Consider $0 \to \mathcal{O}_C \to G \otimes H^{-1} \to H(q) \to 0$. For $j \in \{1, 2\}$, $H$ is base-point-free, so evaluation at $q$ on $H^0((3 - j)H)$ is nonzero (for both Weierstrass and ordinary points $q$), giving $h^0((3 - j)H(-q)) = h^0((3 - j)H) - 1$; by Riemann--Roch and Serre duality, this cancels the degree $+1$ shift and shows the natural inclusion $H^0(jH) \to H^0(jH(q))$ is an isomorphism. If $h^0(G \otimes H^{-1}) \ge 3$, then both sections of $H^0(H(q)) = H^0(H)$ lift to $G \otimes H^{-1}$, meaning the extension class $e \in \operatorname{Ext}^1(2H(q), H) = H^1(H^{-1}(-q))$ annihilates the image of $H^0(H) \otimes H^0(3H) \to H^0(4H(q))$. By grading of binary polynomials, this image equals precisely the $5$-dimensional natural image $H^0(4H) \subset H^0(4H(q))$. Yet the connecting homomorphism $\delta_e : H^0(2H(q)) \to H^1(H)$ is dual to pairing $e$ with $H^0(2H(q)) \otimes H^0(2H) = H^0(2H) \otimes H^0(2H)$, whose image in $H^0(4H(q))$ is **also** precisely $H^0(4H)$. Hence $\delta_e = 0$, contradicting $\rho = 1$. $\square$

By Lemma 7.1, $\dim \mathbb{P}\operatorname{Hom}(H, G) \le 1$, so the center $Z$ has **dimension at most $1$**. At every closed point $x \in Z$ lying in the dense $d = 2$ crossing stratum, Section 4 and inequality (3) apply with $n - h = 4 - 2 = 2$, giving via [EM2, Theorem 8.1]
$$
\operatorname{mld}(x; X) = \operatorname{mld}(x; U, I_X) \ge 2.
$$
If $\dim Z = 0$, this immediately gives $A_X(P_X) \ge 2 \ge 1$.

If $\dim Z = 1$ (a curve center, which need not lie inside any single fixed-embedding locus $S$), let $a := \operatorname{ord}_{P_X}(K_{Y/X})$, so $A_X(P_X) = a + 1$. By generic smoothness in characteristic $0$, replacing $Y$ if needed so $P_X$ is smooth and removing the critical values of $P_X \to Z$, for a general closed point $x \in Z$ (lying in the dense $d = 2$ crossing stratum), an irreducible component $F_0$ of the fiber $(P_X)_x$ has pure dimension $2$ and hence **codimension $2$** in the smooth fourfold $Y$. Any other prime divisor $E' \neq P_X$ in the discrepancy support of $\mu : Y \to X$ meets $P_X$ in dimension at most $2$, so over a general $x \in Z$ the fiber $(P_X \cap E')_x$ has dimension at most $1$ (or is empty); hence the generic point of $F_0$ is a smooth point of $P_X$ lying on no other exceptional component of $\mu$. Blowing up $Y$ along $\overline{F_0}$ (locally smooth of codimension $2$ at the generic point of $F_0$) extracts a prime divisor $Q$ centered precisely at the closed point $x \in X$ with $\operatorname{ord}_Q(K_{Y'/Y}) = 1$ and $\operatorname{ord}_Q(\sigma^* P_X) = 1$, hence
$$
\operatorname{ord}_Q(K_{Y'/X}) = a + 1 \implies A_X(Q) = (a + 1) + 1 = a + 2 = A_X(P_X) + 1.
$$
Therefore
$$
2 \le \operatorname{mld}(x; X) \le A_X(Q) = A_X(P_X) + 1 \implies A_X(P_X) \ge 1.
$$
Notice that the strengthened lower bound $n - h = 2$ is crucial here: a bound of $1$ would only yield $A_X(P_X) \ge 0$, which does not establish canonical singularities.

**Complete numerical exhaustion and constructible stratification.** Every point $x = (L, [s]) \in F_E$ satisfies $0 \le d \le 3$, $1 \le k \le 1 + \lfloor d/2 \rfloor$ (Clifford), $h = h^0(K_C/B)$ with $\deg(K_C/B) = d - 1$ (giving $h = 0$ for $d = 0$, $h \le 1$ for $d \in \{1, 2\}$, $h \le 2$ for $d = 3$), $m = k + 3 - d$, $n = 4 - d + h$, $0 \le \rho \le \min(m, n)$, and $0 \le r = h + m - \rho \le 3$ ([Deb]). Exactly $36$ arithmetic tuples $(d, h, k, \rho, r)$ satisfy these necessary inequalities:
- $h = 0$: smooth ($X = W$).
- $h = 1, k = 1$: $n = 5 - d > 4 - d = m = \dim I$, so $J_0 \not\subset I$ and Hessian rank $\ge 2$.
- $h = 1, \rho \ge 2$: Hessian rank $\ge 2$ (whether $J_0 \not\subset I$ or $J_0 = I$).
- $r \le 1$ with $h > 0$: forces $h = 1$ and $m = \rho$; if $I = J_0$ then $k = 2, m \ge 2$, hence $\rho = m \ge 2$.
- $d = 1, h = 1$: $|K_C|$ is base-point-free, so $J_0 = H^0(K_C) \not\subset I$.
- The **remaining seven arithmetic windows** (listed as numerical possibilities, without asserting that every tuple is realized by a stable bundle) are:
  1. $(d, h, k) = (2, 1, 2)$ with $(\rho, r) = (1, 3)$: $d = 2$ crossing window (Sections 4 and 7, gain $n - h = 2$);
  2. $(d, h, k) = (3, 1, 2)$ with $(\rho, r) \in \{(0, 3), (1, 2)\}$: $h = 1, d = 3$ on $Q, Q_0$, and hyperelliptic (Sections 4 and 6, gain $n - h = 1$);
  3. $(d, h, k) = (3, 2, 1)$ with $(\rho, r) \in \{(0, 3), (1, 2)\}$: hyperelliptic $h = 2, k = 1$ (Sections 5.2 and 6, gain $n - h = 1$);
  4. $(d, h, k) = (3, 2, 2)$ with $(\rho, r) \in \{(1, 3), (2, 2)\}$: hyperelliptic $h = 2, k = 2$ (Sections 5.1 and 6, gain $n - h = 1$).

Parametrizing saturated line subbundles of bounded degree $d \le 3$ via the locally closed locus in the relative Quot scheme together with twisted sections, upper semicontinuity of ranks (and the Grassmannian diagonal condition $I = J_0$ on constant-rank strata) yields a finite partition of $F_E$ into constructible subsets. For any divisorial valuation $P_X$ over $F_E$, irreducibility of its closed center $Z$ guarantees that a unique stratum contains a dense Zariski open subset of $Z$. If that stratum belongs to the smooth or Hessian-rank-$\ge 2$ cases, then $Z$ meets the open locus of rational singularities of $F_E$ (where normal Gorenstein rational $\iff$ canonical, i.e., $A_X \ge 1$), so $A_X(P_X) \ge 1$. Otherwise, the dense stratum of $Z$ lies in one of the seven windows above, and Sections 4--7 prove $A_X(P_X) \ge 1$. Thus every prime divisor over $F_E$ has $A_X(P_X) \ge 1$, meaning $F_E$ has canonical singularities. Since $F_E$ is a normal Gorenstein LCI, Elkik's theorem (equivalently, duality plus Grauert--Riemenschneider vanishing) concludes that $F_E$ has rational singularities. $\blacksquare$

---

## References

- [BK] A. Braverman and D. Kazhdan, *Automorphic functions on moduli spaces of bundles on curves over local fields: a survey*, ICM 2022, Conjecture 3.6(3), `arXiv:2112.08139v2`, p. 9.
- [CDMO] Q. Chen, B. Dirks, M. Mustață, and S. Olano, *V-filtrations and minimal exponents for locally complete intersection singularities*, *J. Reine Angew. Math.* (Crelle), Corollary 1.7 (p. 5) and Remark 4.5, equation (34) (p. 16), `arXiv:2208.03277v3`.
- [Deb] O. Debarre, *On a conjecture of Kazhdan and Polishchuk*, `arXiv:2411.02069v1` (Theorem 2, Proposition 4, Lemmas 6--8).
- [EM1] L. Ein and M. Mustață, *Inversion of adjunction for local complete intersection varieties*, *Amer. J. Math.* 126 (2004), `arXiv:math/0301164`.
- [EM2] L. Ein and M. Mustață, *Jet schemes and singularities*, Proc. Sympos. Pure Math. 80 (2009), Section 8, Theorem 8.1, `arXiv:math/0612862`.
- [Fuj] O. Fujino, *Log canonical inversion of adjunction*, Theorem 1.1, `arXiv:2308.03498`.
- [Kaw] M. Kawakita, *Inversion of adjunction on log canonicity*, *Invent. Math.* 167 (2007), `arXiv:math/0511254`.
- [KP] D. Kazhdan and A. Polishchuk, *Schwartz $\kappa$-densities on the moduli stack of rank 2 bundles near stable bundles* (v3, 2025-02-27), `arXiv:2408.10551v3` (Theorems 4.20, 4.34; Lemma 4.17(i)).

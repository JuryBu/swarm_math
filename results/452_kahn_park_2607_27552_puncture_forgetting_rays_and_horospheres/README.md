# An Exceptional Cusp for Puncture Forgetting: Almost-Minimizing Rays and Projected Horospheres (Kahn–Park `arXiv:2607.27552v2`, Question 1)

## Abstract

Forgetting one marked point on a finite-type oriented surface $S^* = S \setminus \{x\}$ (with $\chi(S) < 0$) yields two natural projections of a Teichmüller geodesic ray: into the Teichmüller space $T(S)$ of the filled surface, and into its universal curve $C = T(S^*) / P$ modulo the point-pushing group $P = \operatorname{Push}(\pi_1(S, x))$. We resolve Question 1 of Kahn and Park (`arXiv:2607.27552v2`) completely for every admissible surface, every nonzero measured foliation $F$, every basepoint $X \in T(S^*)$, and every positive horosphere level $r > 0$. The base projection has bounded additive displacement defect if and only if the forgotten foliation $\Phi F$ is nonzero, whereas in the universal curve $C$ there is one additional exceptional regime: a weighted *pre-peripheral* simple closed curve $F = w\alpha$ surrounding $x$ and one old puncture. Precisely the same two regimes characterize non-density of the projected extremal-length horosphere $p(S_h(F, r))$ in $C$ at every $r > 0$. The proof separates the whole-fiber infimum of extremal length from the infimum over its discrete $P$-orbit, uses a Dehn twist about a colliding puncture pair to remove the sole uncontrolled twist coordinate, and applies a point-pushing multitwist to upgrade convergence to zero into an entire positive ray inside the unprojectivized orbit closure. We also isolate a self-contained argument for the zero-complexity base $S = S_{0,3}$ and record the exact correction to the horospherical limit set equality in Theorem 2 of [KP].

## 1. Setting and Main Theorem

Let $S = S_{g, n}$ be an oriented finite-type surface with negative Euler characteristic $\chi(S) = 2 - 2g - n < 0$. Write $S^* = S \setminus \{x\}$, $T^* = T(S^*)$, $T = T(S)$, $P = \operatorname{Push}(\pi_1(S, x))$, and $C = T^* / P$. Let $p : T^* \to C$, $\pi : T^* \to T$, and $p_2 : C \to T$ satisfy $\pi = p_2 \circ p$. Both $T$ and $T^*$ carry the Teichmüller metric and $C$ carries the quotient length metric. We identify measured foliations up to Whitehead equivalence with compactly supported measured geodesic laminations, including the zero measure. All orbit closures below are taken in the **unprojectivized** space $\mathcal{MF}(S^*)$.

Choose $X \in T^*$, $F \ne 0$, and $r > 0$. Let $X_t$ be the unit-speed Teichmüller ray from $X$ contracting the leaves of $F$: using the finite-type punctured Hubbard–Masur theorem for integrable holomorphic quadratic differentials with at most simple poles at the punctures (original closed-surface theorem in [HM]; finite-puncture extension in [GM]), the horizontal coordinate of the differential with horizontal foliation $F$ is scaled by $e^{-t}$ and its vertical coordinate by $e^t$. Hence $d(X, X_t) = t$ and
$$
\operatorname{Ext}_{X_t}(F) = e^{-2t}\operatorname{Ext}_X(F).
$$
Set $S_h(F, r) = \{Y \in T^* : \operatorname{Ext}_Y(F) = r\}$. By [KP, Theorem 1], the forgotten foliation $\Phi F \in \mathcal{MF}(S)$ is characterized by taking, for each essential simple closed curve downstairs, the infimum of its upstairs lifts' intersection numbers with $F$. Call an essential simple closed curve $\alpha$ of $S^*$ **pre-peripheral** if it becomes peripheral after filling $x$; equivalently, $\alpha$ bounds a disk containing $x$ and exactly one old puncture of $S$.

**Theorem (Complete Classification for Question 1 of [KP]).** *Let $S = S_{g, n}$ satisfy $\chi(S) < 0$, and let $X \in T^*$, $F \in \mathcal{MF}(S^*) \setminus \{0\}$, and $r > 0$. Number the four predicates of Question 1 of [KP] as:*
1. $\Phi F \ne 0$;
2. $\inf_{t \ge 0}\bigl(d(\pi X, \pi X_t) - t\bigr) > -\infty$;
3. $\inf_{t \ge 0}\bigl(d(p X, p X_t) - t\bigr) > -\infty$;
4. $\overline{p(S_h(F, r))} \ne C$.

*Then the exact logical classification is*
$$
(1) \Longleftrightarrow (2), \qquad
(3) \Longleftrightarrow (4) \Longleftrightarrow \bigl[\,(1) \text{ or } F = w\alpha \text{ with } w > 0 \text{ and } \alpha \text{ pre-peripheral}\,\bigr].
$$
*Across all admissible surfaces, the realizable truth vectors are precisely $(0,0,0,0)$, $(0,0,1,1)$, and $(1,1,1,1)$ (giving exactly $12$ valid implications out of $16$ and refuting all four arrows $(3) \Rightarrow (1)$, $(3) \Rightarrow (2)$, $(4) \Rightarrow (1)$, $(4) \Rightarrow (2)$ whenever $n > 0$). The classification holds for each individual ray and is independent of $X$ and $r > 0$. When $n = 0$ (closed base $g \ge 2$), no pre-peripheral curves exist and all four predicates are equivalent; when $S = S_{0,3}$ (thrice-punctured sphere base), $T$ is a point, predicates $(1)$ and $(2)$ are always false, every essential simple closed curve on $S^* = S_{0,4}$ is pre-peripheral (yielding $(0,0,1,1)$), and every non-pre-peripheral nonzero foliation yields $(0,0,0,0)$.*

### Priority & Relation to Prior Work

Several components of this picture appear in prior literature and are explicitly distinguished from the new classification proved below:
- **Kahn and Park [KP]** already established $(1) \Rightarrow (2) \Rightarrow (3)$ (via Theorem 1(4) and contraction of $p_2$), characterized non-generic non-exceptional directions in Theorem 9.1, and established density/orbit results for point-pushing pseudo-Anosov invariant foliations in Theorem 9.2 (which include pillowcase $(0,0,0,0)$ directions).
- **Farb and Masur [FMa, Theorem 1.4]** classify eventually distance-minimizing (EDM) and almost distance-minimizing (ADM) rays in full moduli space $\mathcal{M}(S^*)$, providing an independent verification of predicate $(3)$ for single-cylinder pre-peripheral directions (though without characterizing $\Phi F$ or projected horospheres in $C$).
- **Miyachi and Ohshika [MO, §3, Proposition 3.7]** relate small horospherical limit sets of subgroups to quotient displacement defects for minimal uniquely ergodic directions on closed surfaces ($g \ge 2$), whereas **Su and Tan [ST]** study extremal-length horospheres and Busemann functions for indecomposable directions.

The new contributions here are: (a) the unconditional converse $(2) \Rightarrow (1)$ for arbitrary (possibly decomposable or non-uniquely ergodic) foliations, (b) the thin-end recentering Fiber Lemma isolating weighted pre-peripheral curves as the unique gap between whole-fiber and $P$-orbit infima, (c) the Multitwist Lemma upgrading $0 \in \overline{PF}$ to density of $p(S_h(F, r))$ at *every* fixed level $r > 0$, (d) the self-contained treatment of the $S = S_{0,3}$ boundary case, and (e) the exact correction to the horospherical limit set equality in [KP, Theorem 2].

## 2. From Small Extremal Length to Arbitrarily Large Displacement Defect

Write $E_Y(K) = \operatorname{Ext}_Y(K)$. Rescaling $F$ so that $E_X(F) = 1$ leaves the ray unchanged and rescales all horosphere levels by the square of the factor; all statements hold for every $r > 0$. Let $H$ be the transverse foliation of the unit-area quadratic differential at $X$, decompose $F = \sum_j F_j$ into its indecomposable measured components (counting separate ergodic measures on minimal components), and set $a_j = i(F_j, H) > 0$, so $\sum_j a_j = 1$ and $a_* = \min_j a_j > 0$. We claim that for every *fixed* $Y \in T^*$,
$$
\lim_{t \to \infty} \exp\bigl(2[d(Y, X_t) - t]\bigr) = \max_{E_Y(K) = 1} \sum_j \frac{i(F_j, K)^2}{a_j} \le \frac{E_Y(F)}{a_*}. \tag{1}
$$
Since $\chi(S) < 0$, the upstairs surface $S^*$ always has complexity $3g - 3 + (n + 1) \ge 1$ (including $S^* = S_{0,4}$), so Walsh's ray limit [W, Theorem 1.1] applies (rotating the differential by a right angle to match our horizontal-contraction convention) and yields pointwise convergence of $e^{-2t} E_{X_t}(K)$ to $\sum_j i(F_j, K)^2 / a_j$ for each $K$. By quasiconformal distortion, $t \mapsto e^{-2t} E_{X_t}(K)$ is nonincreasing; the limit is continuous, and the slice $\{E_Y(K) = 1\}$ is compact by compactness of $\mathcal{PMF}(S^*)$ and degree-$2$ homogeneity of $E_Y$. Dini's theorem along integer times followed by monotone squeezing on $[n, n+1]$ gives uniform convergence on $\{E_Y(K) = 1\}$, so Kerckhoff's distance formula [K] gives the equality in (1). Nonnegativity of all $i(F_j, K)$, $\sum_j i(F_j, K) = i(F, K)$, and $i(F, K)^2 \le E_Y(F) E_Y(K)$ [GM] yield the upper bound in (1). No unique ergodicity, uniformity in $Y$, or exchange of limits with noncompact fiber infima is needed.

### Whole-Fiber Extremal Length Identity (Including the Zero-Complexity Base $S = S_{0,3}$)

For $B = \pi X$, we use the whole-fiber identity
$$
E_B(\Phi F) = \inf_{\pi Y = B} E_Y(F). \tag{2}
$$
- **Positive-complexity base ($3g - 3 + n \ge 1$)**: Identity (2) is [KP, Theorem 1(3) / Theorem 6.1].
- **Zero-complexity base ($S = S_{0,3}$, $S^* = S_{0,4}$)**: Although [KP, `main.tex` line 917] momentarily remarks that $\chi(S) < 0$ excludes $S^* = S_{0,4}$ (and [KP, Theorem 1(5)] fails when $S = S_{0,3}$), identity (2) holds directly and independently on $S = S_{0,3}$: here $T(S_{0,3})$ is a single point $B$, there are no essential simple closed curves on $S_{0,3}$ so $\Phi F = 0$ and $E_B(\Phi F) = 0$, while the entire Teichmüller space $T(S_{0,4})$ is the single fiber $\pi^{-1}(B)$. Along the contracting ray $X_t \in \pi^{-1}(B)$ we have $E_{X_t}(F) = e^{-2t} E_X(F) \to 0$, so $\inf_{\pi Y = B} E_Y(F) = 0 = E_B(\Phi F)$ immediately without invoking any external base-complexity hypothesis.

Now if $\Phi F = 0$, then (2) supplies fixed points $Y \in \pi^{-1}(B)$ with $E_Y(F)$ arbitrarily small. Since $d(\pi X, \pi X_t) \le d(Y, X_t)$, taking $\limsup_{t \to \infty}$ in (1) drives $d(\pi X, \pi X_t) - t$ arbitrarily negative, so $(2) \Rightarrow (1)$. Conversely, if $\Phi F \ne 0$ (which forces $3g - 3 + n \ge 1$), [KP, Theorem 1(4)] gives
$$
t - \frac{1}{2}\log\frac{E_X(F)}{E_{\pi X}(\Phi F)} \le d(\pi X, \pi X_t) \le t, \tag{3}
$$
proving $(1) \Longleftrightarrow (2)$. Metric contraction of $p_2$ gives $(2) \Rightarrow (3)$.

Next, set $m = \inf_{g \in P} E_{gX}(F) = \inf_{g \in P} E_X(gF)$. Because $P$ acts by isometries on $T^*$ with $d(pX, pX_t) = \inf_{g \in P} d(gX, X_t)$, we obtain the **orbit test**:
$$
(3) \quad\Longleftrightarrow\quad m > 0 \quad\Longleftrightarrow\quad 0 \notin \overline{PF}. \tag{4}
$$
Indeed, if $m = 0$, applying (1) at fixed $Y = gX$ with $E_{gX}(F)$ arbitrarily small forces $\inf_{t \ge 0}(d(pX, pX_t) - t) = -\infty$. If $m > 0$, Kerckhoff's formula gives for every $g \in P$:
$$
d(gX, X_t) \ge \frac{1}{2}\log\frac{E_{gX}(F)}{E_{X_t}(F)} \ge t + \frac{1}{2}\log\frac{m}{E_X(F)},
$$
giving a uniform additive lower bound across all $g \in P$ and all $t \ge 0$. The last equivalence in (4) follows from compactness of the unit extremal-length slice and homogeneity.

## 3. Recentring the Thin End of One Fiber

**Fiber Lemma.** *Suppose $E_B(\Phi F) = 0$. If $F$ has no closed-leaf component supported on a pre-peripheral curve, then $0 \in \overline{PF}$.*

*Proof.* By (2), take $Y_j \in \pi^{-1}(B)$ with $E_{Y_j}(F) \to 0$. Fix a marked conformal surface $R$ representing $B$. The images $p(Y_j)$ correspond to points $z_j \in R$, and the lifts of each pointed surface $(R, z_j)$ form a single $P$-orbit. Pass to a subsequence converging in the compactification of $R$ by its finitely many punctures.

- **Interior limit $z_j \to z \in R$**: Choose lifts $W_j$ via a local section of $T^* \to C$ near $(B, z)$. The $W_j$ remain in a compact subset of $T^*$. Writing $Y_j = g_j W_j$ ($g_j \in P$) and $L_j = g_j^{-1} F$, bounded distance from a fixed basepoint plus $E_{W_j}(L_j) \to 0$ yields $L_j \to 0$. This covers every sequence when $S$ is closed ($n = 0$).
- **Puncture collision $z_j \to y$ (an old puncture)**: Fix an embedded coordinate disk $D$ about $y$ meeting no other old puncture; shrinking $D$ once puts all sufficiently large $z_j$ inside $D$. Choose a reference location of $x$ inside $D$ and markings of $(R, z_j)$ equal to the identity outside $D$ (obtained by isotopies supported inside $D$ avoiding $y$). This defines lifts $W_j$ with $Y_j = g_j W_j$, $L_j = g_j^{-1} F$, and $E_{W_j}(L_j) \to 0$. Let $\alpha$ be the pre-peripheral class of $\partial D$ in the reference marking.

For each *fixed* essential test curve $\delta$ disjoint from $\alpha$ (including $\alpha$ itself), $E_{W_j}(\delta)$ remains bounded: represent $\delta$ as the core of a fixed conformally embedded annulus in the exterior $R \setminus D$ (using a one-sided exterior collar for $\alpha$), whose positive modulus bounds $E_{W_j}(\delta)$ above independently of $j$. By $i(L_j, \delta)^2 \le E_{W_j}(L_j) E_{W_j}(\delta)$ [GM], we get $i(L_j, \delta) \to 0$, and in particular $u_j = i(L_j, \alpha) \to 0$.

Choose Dehn–Thurston coordinates [P, Theorem 2] for a pants decomposition containing $\alpha$. On the coordinate pair $(u, v)$ at $\alpha$, a positive Dehn twist $D_\alpha$ sends $(u, v) \mapsto (u, v + u)$, and at $u = 0$ the coordinate $|v|$ is the weight of the closed leaf on $\alpha$ (with $\pm v$ identified). Since filling $x$ makes $\alpha$ peripheral, $D_\alpha \in P$. When $u_j > 0$, choose $k_j \in \mathbb{Z}$ with $|v_j + k_j u_j| \le u_j / 2$; when $u_j = 0$, set $k_j = 0$ (then $v_j = 0$ because $L_j \in PF$ has no pre-peripheral closed component). Setting $L'_j = D_\alpha^{k_j} L_j \in PF$, both coordinates of $L'_j$ at $\alpha$ tend to zero while all intersections with exterior test curves remain unchanged and still tend to zero.

Let $N$ be the homogeneous norm summing all $u + |v|$ in the pants chart (whose unit slice is compact). If $L'_j \not\to 0$, pass to a subsequence with $N(L'_j) \ge \epsilon > 0$ and $L'_j / N(L'_j) \to L$ with $N(L) = 1$. Then $i(L, \alpha) = 0$ and $i(L, \delta) = 0$ for every essential curve in the exterior of $\alpha$. On a pair of pants (including the interior twice-punctured disk), compactly supported measured laminations consist solely of boundary weights (no weight at a puncture), and on any positive-complexity complementary piece every nonzero non-boundary lamination meets some interior essential curve. Hence $L$ must be supported on $\alpha$ alone; yet its absolute twist coordinate at $\alpha$ vanishes by normalization, forcing $L = 0$, a contradiction. Thus $L'_j \to 0$, proving $0 \in \overline{PF}$. $\square$

**Remaining pre-peripheral case.** Suppose $F = w\alpha + F'$ with $w > 0$, $\alpha$ pre-peripheral, and $F'$ supported in the exterior of $\alpha$ with no $\alpha$-component. Filling $x$ replaces the interior twice-punctured disk by a once-punctured disk, identifying the exterior with $S$ and carrying $F'$ to a downstairs lamination $L \in \mathcal{MF}(S)$ (which is nonzero iff $F' \ne 0$; note that when $S = S_{0,3}$, the exterior is a pair of pants so $F' = 0$ automatically). For any lift $\gamma$ of a downstairs curve $\zeta$, forgetting $x$ only enlarges the homotopy class, so $i(F', \gamma) \ge i(L, \zeta)$. Thus $F' \ne 0$ implies $\Phi F \ne 0$, whereas $F' = 0$ implies $\Phi(w\alpha) = 0$ because every downstairs curve has an exterior lift disjoint from $\alpha$ (compare [KP, §5.2 and Theorem 9.1]). Finally, when $F = w\alpha$, every element of $PF$ has fixed positive weight $w$ on an integral simple closed curve, which stays uniformly bounded away from $0$ in Dehn–Thurston coordinates; hence $0 \notin \overline{P(w\alpha)}$. Combined with (2) and (4), this completely proves the characterization of predicate $(3)$.

## 4. An Entire Ray in an Orbit Closure, and Density Downstairs

**Multitwist Lemma.** *If $0 \in \overline{PF}$, then $\overline{PF}$ contains the entire ray $\{sA : s > 0\}$ for some nonzero measured multicurve $A$.*

*Proof.* Take $F_j \in PF$ with $F_j \to 0$. Normalize by a continuous homogeneous norm $N$ with compact unit slice and pass to a subsequence $F_j / N(F_j) \to L \ne 0$. We first exhibit a multitwist $U = \prod_i D_{\alpha_i}^{e_i} \in P$ about disjoint essential curves with all $e_i \ne 0$ and $i(L, \alpha_i) > 0$ for some $i$. If $n > 0$, start with a single Dehn twist $D_\beta \in P$ about a pre-peripheral curve $\beta$; if $n = 0$ ($g \ge 2$), pushing $x$ around a based nonseparating simple loop yields opposite Dehn twists $D_{\beta_1} D_{\beta_2}^{-1} \in P$ about the two boundary curves of its punctured collar [FM, §4.2, Fact 4.7]. Since $P$ is normal in the pure mapping class group $\operatorname{PMod}(S^*)$, we may conjugate this starter by any pure pseudo-Anosov $f \in \operatorname{PMod}(S^*)$ (a positive power of any pseudo-Anosov is pure; this works on $S_{0,4}$ as well). Forward and backward projective iterates of a starter curve converge to the two distinct, filling, uniquely ergodic invariant foliations of $f$. If $L$ had zero intersection with every such iterate, it would have zero intersection with both invariant foliations, impossible. Thus some conjugate $U = \prod_i D_{\alpha_i}^{e_i} \in P$ meets $L$.

Extend $\{\alpha_i\}$ to a pants decomposition and let $(u_{ij}, v_{ij})$ be the coordinates of $F_j$ at $\alpha_i$; all coordinates of $F_j$ tend to zero. Set $h_j = \sum_i |e_i| u_{ij}$. Eventually $h_j > 0$ and $h_j \to 0$; pass to a subsequence so that $|e_i| u_{ij} / h_j \to c_i$ with $\sum_i c_i = 1$. For any target $s > 0$, set $k_j = \lfloor s / h_j \rfloor$, so $k_j h_j \to s$. Under $U^{k_j}$, only the twist coordinates at $\alpha_i$ change, becoming $v_{ij} + k_j e_i u_{ij} \to \pm s c_i$, while all intersection coordinates and all other pants coordinates tend to zero. Because opposite twist signs are identified at zero intersection [P, Theorem 2], $U^{k_j} F_j \to s A$ where $A = \sum_i c_i \alpha_i \ne 0$. $\square$

**Proof of $(3) \Longleftrightarrow (4)$.** Suppose $0 \in \overline{PF}$ and fix any $Y \in T^*$ and $r > 0$. By the Multitwist Lemma, pick $s > 0$ with $E_Y(sA) = r$. Continuity of $E_Y$ gives $L_j = g_j F \in PF$ with $E_Y(L_j) \to r$. Moving from $Y$ along the complete Teichmüller geodesic contracting $L_j$ for signed time $\frac{1}{2}\log(E_Y(L_j)/r) \to 0$ yields $Y_j \in g_j S_h(F, r)$ with $d(Y, Y_j) \to 0$. Thus $P \cdot S_h(F, r)$ is dense in $T^*$ and $p(S_h(F, r))$ is dense in $C$.

Conversely:
- If $\Phi F \ne 0$, identity (2) implies that $p(S_h(F, r))$ misses the nonempty open set $p_2^{-1}\{Z \in T : E_Z(\Phi F) > r\}$ (which is nonempty by travelling backwards along the ray contracting $\Phi F$).
- If $F = w\alpha$ is a weighted pre-peripheral curve, any translate $S_h(w g\alpha, r)$ intersecting a closed metric ball $\overline{B}(Y, b) \subset T^*$ satisfies $w^2 E_Y(g\alpha) \le e^{2b} r$; by compactness and discreteness of integral simple curves in $\mathcal{MF}(S^*)$, only finitely many distinct curves $g\alpha$ meet this bound. Each level set $S_h(w g\alpha, r)$ is closed with empty interior (extremal length scales strictly monotonically along the contracting ray). Hence the $P$-invariant union $\bigcup_{g \in P} S_h(w g\alpha, r)$ is locally finite, closed, and nowhere dense in $T^*$, so its projection $p(S_h(F, r))$ misses a nonempty open subset of $C$.

This completes the proof of $(3) \Longleftrightarrow (4)$ and of the main theorem. $\square$

## 5. Explicit Realizing Witnesses and Correction to [KP, Theorem 2]

1. **Separating $(0, 0, 1, 1)$ and $(1, 1, 1, 1)$ witnesses on $S = S_{1, 1}$**: On a once-punctured square torus of area $1$ with old puncture $y = (-1/8, 0)$ and forgotten point $x = (1/8, 0)$, let $\alpha$ be the pre-peripheral boundary of a small disk enclosing $x$ and $y$ with unit weight $F = \alpha$. Then $\Phi F = 0$ gives $(0, 0, *, *)$, while every push translate $g\alpha$ surrounds two lifted punctures whose horizontal separation is $|k + 1/4| \ge 1/4$ ($k \in \mathbb{Z}$), forcing flat length $\ge 1/2$ and $E_X(g\alpha) \ge 1/4$ (whereas the disjoint round annulus $1/6 < |z| < 1/3$ gives $E_X(\alpha) \le 2\pi / \log 2 < 16$), yielding the explicit bound $d_C(pX, pX_t) \ge t - \log 8$ for all $t \ge 0$ and truth vector $(0, 0, 1, 1)$. On the same surface, a nonseparating curve disjoint from the disk has algebraic intersection $\pm 1$ with a downstairs dual curve, giving $(1, 1, 1, 1)$.
2. **Explicit $(0, 0, 0, 0)$ control on the pillowcase $S^* = S_{0,4} \to S = S_{0,3}$**: The hyperbolic matrix
$$
\begin{pmatrix} 1 & 2 \\ 0 & 1 \end{pmatrix}
\begin{pmatrix} 1 & 0 \\ 2 & 1 \end{pmatrix}
= \begin{pmatrix} 5 & 2 \\ 2 & 1 \end{pmatrix}
$$
has determinant $1$, reduces to $I \pmod 2$, and commutes with $z \mapsto -z$, so it descends to a pure mapping class of $S_{0,4}$ (hence an element of $P$ since $\operatorname{PMod}(S_{0,3})$ is trivial). Its eigenvalues are $3 \pm 2\sqrt{2}$, so its contracting eigenfoliation $F$ satisfies $0 \in \overline{PF}$ and truth vector $(0, 0, 0, 0)$.
3. **Exact correction to [KP, v2, Theorem 2]**: Equation (2) of [KP] defines the small horospherical limit set $\Lambda_P^{\mathrm{hor}}$ by the **orbit** infimum $\inf_{g \in P} E_{gX}(F) = 0$, and [KP, Theorem 2] asserts $\Lambda_P^{\mathrm{hor}} = \{[F] : \Phi F = 0\}$ under $\chi(S) < 0$. The pre-peripheral torus example above satisfies $\Phi F = 0$ yet $\inf_{g \in P} E_{gX}(F) \ge 1/4 > 0$, because in the proof of [KP, Theorem 2], Proposition 5.16 assumes an $x$-generic minimal foliation and cannot cover weighted pre-peripheral curves. The Fiber Lemma yields the exact corrected set equality:
$$
\Lambda_P^{\mathrm{hor}} = \{\,[F] : \Phi F = 0 \text{ and } F \text{ is not a weighted pre-peripheral simple closed curve}\,\}.
$$
(Note that this does not affect the forward inclusion of [KP, Theorem 2] or the whole-fiber equality [KP, Theorem 1(3)]; moreover, for $S = S_{0,3}$, the complement of $\Lambda_P^{\mathrm{hor}}$ consists of rational-slope pre-peripheral curves rather than minimal filling foliations.)

## 6. Independent Exact Finite Verification

`verify_kahn_park_2607_27552_rays_horospheres.py` (pure Python 3.9+ standard library, zero floats, exact `fractions.Fraction` arithmetic) verifies the pillowcase $\Gamma(2)$ hyperbolic matrix algebra and $\mathbb{Q}(\sqrt{2})$ eigenfoliations, rectangular torus extremal-length Gram identities, Walsh upper/lower weighted-sum bounds, integer Dehn–Thurston recentering and opposite-sign multitwist ray convergence bounds, and the exact $12/16$ implication preorder generated by $\{0000, 0011, 1111\}$, killing **30/30** physical on-disk semantic mutants identically in `-B -S` and `-B -S -O` modes. Finite checks illustrate and sanity-check the algebraic inequalities; the infinite-dimensional Teichmüller theorems are established by the analytic proofs in Sections 2–4.

## References

- [KP] Jeremy Kahn and Insung Park, *Puncture-Forgetting Maps for Measured Foliations and Applications in Teichmüller Space and Complex Dynamics*, arXiv:2607.27552v2 [math.GT], 2026, 71 pp., doi:10.48550/arXiv.2607.27552.
- [W] Cormac Walsh, *The asymptotic geometry of the Teichmüller metric*, Geometriae Dedicata **200** (2019), no. 1, 115–152, doi:10.1007/s10711-018-0364-z (preprint arXiv:1210.5565, Theorem 1.1).
- [K] Steven P. Kerckhoff, *The asymptotic geometry of Teichmüller space*, Topology **19** (1980), no. 1, 23–41, doi:10.1016/0040-9383(80)90029-4.
- [GM] Frederick P. Gardiner and Howard Masur, *Extremal length geometry of Teichmüller space*, Complex Variables, Theory and Application **16** (1991), no. 2–3, 209–237, doi:10.1080/17476939108814480.
- [HM] John H. Hubbard and Howard Masur, *Quadratic differentials and foliations*, Acta Mathematica **142** (1979), 221–274, doi:10.1007/BF02395062.
- [P] Robert C. Penner, *Probing mapping class groups using arcs*, in B. Farb (ed.), *Problems on Mapping Class Groups and Related Topics*, Proc. Sympos. Pure Math. **74**, Amer. Math. Soc., 2006, 97–114, doi:10.1090/pspum/074/2264535 (preprint arXiv:math/0505595, Theorem 2).
- [FM] Benson Farb and Dan Margalit, *A Primer on Mapping Class Groups*, Princeton Mathematical Series **49**, Princeton University Press, 2012, §4.2 (Fact 4.7) and Chapter 14, doi:10.1515/9781400839049.
- [FMa] Benson Farb and Howard Masur, *Teichmüller geometry of moduli space, I: Distance minimizing rays and the Deligne–Mumford compactification*, Journal of Differential Geometry **85** (2010), no. 2, 187–227, doi:10.4310/jdg/1287580964 (preprint arXiv:0803.0141, Theorem 1.4).
- [MO] Hideki Miyachi and Ken'ichi Ohshika, *Horospherical limit sets and Teichmüller rays*, arXiv:2608.13354v1 [math.GT], 2026 (§3, Proposition 3.7).
- [ST] Weixu Su and Dong Tan, *Horospheres in Teichmüller space*, Annales de l'Institut Fourier, doi:10.5802/aif.3556.

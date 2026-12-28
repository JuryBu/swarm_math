# A removable endpoint for the critical radial polyharmonic equation in real dimension

## Abstract

For every real dimension parameter $d = \alpha + 1 > 2m$ and every integer $m \ge 1$, every finite-energy weak solution $u \in \mathcal{D}_\infty^{m,2}(\alpha)$ of the critical radial polyharmonic equation $(-\Delta_\alpha)^m u = |u|^{q-2}u$ (without any sign restriction or a priori boundedness assumption at the origin) admits an even $C^{2m}$ extension across $r = 0$, with all odd derivatives up to order $2m - 1$ vanishing at zero. On the logarithmic line, a two-stage contraction argument via the strictly positive Green kernel first yields exponential decay strictly below the smallest indicial rate $a = d/2 - m$, and one further convolution achieves the exact endpoint rate $e^{-a|t|}$ without logarithmic loss. A regular radial right inverse $B$ of $L = \partial_r^2 + (d-1)r^{-1}\partial_r$ then removes all negative Euler indicial powers and iteratively upgrades even continuity to even $C^{2m}$ regularity without requiring smoothness of the nonlinearity $|u|^{p-1}u$. This unconditionally resolves Conjecture 1 of de Oliveira and Silva (`arXiv:2505.09035v2`) and removes the endpoint hypothesis from their Theorem 1.4, identifying all nonzero real extremizers and the sharp constant for every $m \ge 1$ and real $d > 2m$. Finally, we prove that the equal-weight inhomogeneous space $X_\infty^{m,2}(\alpha,\dots,\alpha)$ shares the same infimum for the homogeneous quotient yet attains it if and only if $d > 4m$.

## 1. The problem, function space, and main result

Put $d = \alpha + 1 > 2m$, $a = d/2 - m > 0$, $q = 2d / (d - 2m) = d/a$, $p = q - 1 > 1$, and
$$
L = \Delta_\alpha = \partial_r^2 + \frac{d - 1}{r}\partial_r,
\qquad
P = \prod_{j=-m}^{m-1}(d + 2j),
\qquad
d\mu = r^{d-1}\,dr.
$$
The homogeneous energy $E(u)$ is $\int_0^\infty |L^{m/2} u|^2\,d\mu$ for even $m$ and $\int_0^\infty |(L^{(m-1)/2} u)'|^2\,d\mu$ for odd $m$. Following de Oliveira and Silva [1, 2], let $D_{0,\infty}(\alpha, m)$ denote the class of functions on $(0, \infty)$ admitting a compatible chain of locally absolutely continuous weak derivatives through order $m - 1$ (so the fundamental theorem of calculus holds between consecutive derivatives; cf. the concise wording in [2, §1]), with $u^{(m)} \in L^2(d\mu)$ and right traces $\lim_{r\to\infty} u^{(j)}(r) = 0$ for $0 \le j \le m - 1$, and let $\mathcal{D} = \mathcal{D}_\infty^{m,2}(\alpha)$ be its completion in the norm $\|u^{(m)}\|_{L^2(d\mu)}$. (Equivalently, by [2, Lemma 2.2], smooth restrictions on $[0, \infty)$ with compact support are dense in $\mathcal{D}$; cutting off near the origin on $r < 2\delta$ incurs a highest-derivative $L^2(d\mu)$ error squared of $O(\delta^{d-2m}) \to 0$ as $\delta \to 0$, so $\mathcal{D}$ coincides identically with the completion of $C_c^\infty(0, \infty)$ without imposing any a priori boundary condition at $r = 0$.) A weak solution $u \in \mathcal{D}$ satisfies the polarized energy identity $E(u, \phi) = \int_0^\infty |u|^{q-2} u \phi\,d\mu$ for all $\phi \in \mathcal{D}$.

**Theorem.** For every integer $m \ge 1$ and every real $d > 2m$:
1. Every weak solution $u \in \mathcal{D}$ of $(-L)^m u = |u|^{q-2} u$ extends evenly across $r = 0$ as a $C^{2m}$ function on $\mathbb{R}$ (in particular, $u(0)$ is finite and $u^{(2j+1)}(0) = 0$ for $0 \le j \le m - 1$).
2. The sharp homogeneous Sobolev constant is attained and equals
$$
S := \inf_{0 \neq u \in \mathcal{D}} \frac{E(u)}{\|u\|_{L^q(d\mu)}^2}
= P \left(\frac{\Gamma(d/2)^2}{2\Gamma(d)}\right)^{2m/d}.
$$
3. The nonzero real extremizers in $\mathcal{D}$ are precisely the bubbles $c\bigl(\varepsilon / (\varepsilon^2 + r^2)\bigr)^a$ with $\varepsilon > 0$ and $c \in \mathbb{R}\setminus\{0\}$. For positive extremizers normalized to solve $(-L)^m w = w^{q-1}$ with unit coefficient, $c = P^{a/(2m)}$.

**Context and attribution.** Existence of a minimizer in $\mathcal{D}$ was proved in de Oliveira--Silva [1, Theorem 1.2] (taking $\theta = \alpha$), with weighted-space equivalence and energy comparison in [1, Corollary 2.5 and Proposition 2.15]; non-existence of nodal minimizers (indeed, a quantitative energy gap $\ge 2^{2m/d} S$ for sign-changing weak solutions independent of endpoint assumptions) is [2, Lemma 2.8]; and classification of positive solutions satisfying the endpoint derivatives (1.23) is [2, Theorem 1.2], giving the conditional sharp constant in [2, Theorem 1.4]. Conjecture 1 in [2] asks for the endpoint derivatives up to order $2m - 1$ for minimizers already assumed bounded at zero. Related prior techniques include Pearson [5, §§3.1--3.2, Theorem 3.4] (ultraspherical convolution existence in continuous dimension $2\lambda + 1$ with repeated shifts) and König [6, Propositions 2.1--2.2] (the same logarithmic factorization and positive convolution kernel for positive punctured solutions in integer dimensions $n > 2k$), as well as Huang--Li [4] (classification in real effective dimension assuming $C^{2m}$ regularity on the closed half-space). None of these establishes removability at $r = 0$ for arbitrary (possibly sign-changing) finite-energy weak solutions in real dimension $d > 2m$; our new contribution is proving part (1) directly from the energy space $\mathcal{D}$ and thereby removing the endpoint hypothesis unconditionally.

## 2. Exact equivalence on the logarithmic line

Introduce $t = \log r$, $D = \partial_t$, $v(t) = e^{at} u(e^t)$, and $v_j(t) = e^{(a+j)t} u^{(j)}(e^t)$ for $0 \le j \le m$. Then $v_0 = v$, $2(a+m) = d$ gives $\|v_m\|_{L^2(dt)} = \|u^{(m)}\|_{L^2(d\mu)}$, and $D[e^{-(a+j)t} v_j] = e^{-(a+j)t} v_{j+1}$, i.e. $v_{j+1} = (D - a - j) v_j$. Integrating from $t$ to $+\infty$ and using the vanishing right trace $u^{(j)}(+\infty) = 0$ (which requires no a priori vanishing of $v_j(+\infty)$) yields
$$
v_j(t) = -\int_t^\infty e^{-(a+j)(s-t)} v_{j+1}(s)\,ds.
$$
By Cauchy--Schwarz the integral converges whenever $v_{j+1} \in L^2(\mathbb{R})$, and Young's inequality with the integrable one-sided kernel (having $L^1$ norm $(a+j)^{-1}$) gives by downward induction $v_j \in L^2(\mathbb{R})$ for all $0 \le j \le m$. Since each $v_j$ is a monic constant-coefficient differential polynomial of degree $j$ in $v$, we obtain $v \in H^m(\mathbb{R})$ with $\|v\|_{H^m(\mathbb{R})} \asymp \|v_m\|_{L^2(dt)}$. Annular test functions $C_c^\infty(0, \infty)$ map onto $C_c^\infty(\mathbb{R})$, so the completed space $\mathcal{D}$ maps isomorphically onto $H^m(\mathbb{R})$, and $aq = d$ yields the isometry $\int_0^\infty |u|^q\,d\mu = \int_{\mathbb{R}} |v|^q\,dt$.

For any real $b$, direct computation gives $L(r^{-b} h(t)) = r^{-b-2}(D - b)(D + d - 2 - b) h$. Setting $b_j = a + 2j$ ($0 \le j \le m - 1$), we have $d - 2 - b_j = b_{m-1-j}$, so the iterated operator factors as
$$
(-L)^m u = r^{-a-2m} A v, \qquad A = \prod_{j=0}^{m-1} (-D^2 + b_j^2).
$$
On annular tests $C_c^\infty(0, \infty)$, integration by parts gives $E(u) = \langle v, A v \rangle$ (for even $m=2k$, $\int L^k u L^k \phi\,d\mu = \int u L^{2k}\phi\,d\mu$; for odd $m=2k+1$, the outer first derivative introduces the compensating minus sign). Because $E(u)$ is the squared $L^2(dt)$ norm of a constant-coefficient degree-$m$ operator acting on $v$, the identity extends by density to all $v \in H^m(\mathbb{R})$, and Plancherel's theorem with $b_j > 0$ shows $E(u) \asymp \|v\|_{H^m(\mathbb{R})}^2$. Since $ap = a + 2m$ and $|v|^{p-1}v \in L^{q'}(\mathbb{R})$ acts continuously on $H^m(\mathbb{R})$ by Hölder's inequality, the weak equation on $\mathcal{D}$ is strictly equivalent to
$$
A v = |v|^{p-1} v =: F \qquad \text{in } H^{-m}(\mathbb{R})
$$
(no integration by parts at $r = 0$ is performed prior to proving removability).

## 3. Two-stage exponential decay at the exact indicial rate

Since $v \in H^m(\mathbb{R}) \hookrightarrow H^1(\mathbb{R}) \hookrightarrow C_0(\mathbb{R}) \cap L^\infty(\mathbb{R})$, we have $F \in L^2(\mathbb{R}) \cap L^\infty(\mathbb{R})$. Let $k_b(t) = (2b)^{-1} e^{-b|t|} > 0$ be the fundamental solution of $-D^2 + b^2$, and set $K = k_{b_0} * \cdots * k_{b_{m-1}}$ (cf. [6, Proposition 2.2]). By the Fourier transform, $v = K * F$ pointwise and $v \in H^{2m}(\mathbb{R})$; since $F$ is continuous, $v \in C^{2m}(\mathbb{R})$ is a classical solution on $\mathbb{R}$. Because the smallest shift $b_0 = a$ is simple and every remaining factor has $b_j = a + 2j \ge a + 2 > a$, the convolution $H$ of the fast kernels ($j \ge 1$) satisfies $\int_{\mathbb{R}} e^{a|s|} H(s)\,ds < \infty$, and therefore $K = k_a * H$ is strictly positive and satisfies
$$
0 < K(t) \le C e^{-a|t|} \qquad (t \in \mathbb{R}).
$$

**Stage 1 (sub-critical weighted contraction).** Because $p = (d + 2m)/(d - 2m) > 1$, we can pick $\eta$ strictly inside $(a/p, a)$. Define $Y_\eta = \{h : \|h\|_{Y_\eta} := \operatorname{ess\,sup}_{t\in\mathbb{R}} e^{\eta|t|} |h(t)| < \infty\}$ and $Y_0 = L^\infty(\mathbb{R})$. Convolution with $K$ has norm at most $M_\sigma := \int_{\mathbb{R}} K(s) e^{\sigma|s|}\,ds < \infty$ on $Y_\sigma$ for $\sigma \in \{0, \eta\}$, with $M_0 \le M_\eta$. Writing $V = |v|^{p-1} = V_i + V_o$ with $V_i = \mathbf{1}_{[-R, R]} V$ and $V_o = \mathbf{1}_{\mathbb{R}\setminus[-R,R]} V$, since $v(t) \to 0$ as $|t| \to \infty$ we may choose $R$ large enough that $\|V_o\|_\infty M_\eta < 1$. Then the **linear** operator $T h = K * (V_o h)$ is a strict contraction on both $Y_\eta$ and $Y_0$. Because $V_i v$ is bounded and compactly supported, $g = K * (V_i v)$ satisfies $|g(t)| \le C_R e^{-a|t|}$ and thus belongs to $Y_\eta \hookrightarrow Y_0$. The Neumann series $h_* = \sum_{k=0}^\infty T^k g$ converges in $Y_\eta$ and solves $h_* = g + T h_*$ in $Y_\eta \subset Y_0$. Since $v \in Y_0$ satisfies the exact same linear equation $v = g + T v$ and $I - T$ is invertible on $Y_0$, uniqueness yields $v = h_* \in Y_\eta$, i.e. $|v(t)| \le C_\eta e^{-\eta|t|}$ without assuming any prior weighted bound on $v$.

**Stage 2 (exact indicial rate without logarithmic loss).** Now $|F(s)| = |v(s)|^p \le C_\eta^p e^{-p\eta|s|}$ with $p\eta - a > 0$ strictly. Substituting back into $v = K * F$ gives
$$
|v(t)| \le C e^{-a|t|} \int_{\mathbb{R}} e^{a|s|} |F(s)|\,ds \le \frac{2 C C_\eta^p}{p\eta - a} e^{-a|t|}.
$$
Returning to $r = e^t$, $u(r) = r^{-a} v(\log r)$ is **bounded near $r = 0$** and satisfies $u(r) = O(r^{-2a}) = O(r^{-(d-2m)})$ as $r \to \infty$. (Stage 1 alone would leave a possible $r^{-(a-\eta)}$ blow-up at $r = 0$.)

## 4. Singularity removal and even $C^{2m}$ regularity

For any bounded continuous function $h$ on $(0, R)$, define the regular radial right inverse
$$
B h(r) = \int_0^r s \int_0^1 \tau^{d-1} h(s\tau)\,d\tau\,ds.
$$
On $(0, R)$, $(B h)'(r) = r^{1-d} \int_0^r x^{d-1} h(x)\,dx$ satisfies $(r^{d-1}(B h)')' = r^{d-1} h$, hence $L(B h) = h$, and $|B h(r)| \le r^2 \|h\|_\infty / (2d)$. Setting $f = |u|^{p-1} u$ (bounded and continuous on $(0, R)$), the difference $w = u - (-1)^m B^m f$ is bounded and solves the homogeneous Euler equation $L^m w = 0$ classically on $(0, R)$.

Testing $L^m(r^s) = \prod_{j=0}^{m-1} (s - 2j)(s + d - 2 - 2j) r^{s-2m}$, the $2m$ indicial roots are the nonnegative arithmetic progression $\{0, 2, \dots, 2m - 2\}$ and the strictly negative progression $\{2 - d, 4 - d, \dots, 2m - d\}$ (since $d > 2m$, the largest negative root $2m - d$ is strictly negative, so all $2m$ roots are pairwise distinct even when $d$ is an even integer). Hence the $2m$ pure powers form a complete basis of solutions of $L^m w = 0$ on $(0, R)$ with no logarithmic modes. Boundedness of $w$ near $0$ eliminates every negative power starting from the most negative, leaving an even polynomial $w(r) = H(r^2)$ of degree at most $m - 1$ in $r^2$. Since $B^m f(r) = O(r^{2m})$, $u(0) = H(0)$ exists and is finite, so $f = |u|^{p-1} u$ extends to an even continuous function on $(-R, R)$.

We claim that $B$ maps even $C^k(-R, R)$ functions into even $C^{k+2}(-R, R)$ functions for every integer $k \ge 0$. Indeed, for even $h \in C^k(-R, R)$, differentiating $B h$ gives $(B h)'(r) = r \int_0^1 \tau^{d-1} h(r\tau)\,d\tau$ (odd, vanishing at $0$) and
$$
(B h)''(r) = h(r) - (d - 1)\int_0^1 \tau^{d-1} h(r\tau)\,d\tau,
$$
which holds at $r = 0$ as well since $(B h)'(r)/r \to h(0)/d = h(0) - (d-1)h(0)/d$, and on $(-R, 0)$ by parity. Differentiating the right-hand side $k$ times under the integral sign introduces only bounded factors $\tau^k$, proving $B h \in C^{k+2}_{\text{even}}(-R, R)$. Iterating $m$ times starting from $f \in C^0_{\text{even}}(-R, R)$ (without ever differentiating the possibly non-smooth nonlinearity $|u|^{p-1}u$ when $1 < p < 2$) yields $B^m f \in C^{2m}_{\text{even}}(-R, R)$, and therefore **$u = H(r^2) + (-1)^m B^m f \in C^{2m}_{\text{even}}(-R, R)$**. In particular, all odd derivatives $u^{(2j+1)}(0) = 0$ for $0 \le j \le m - 1$. This proves part (1) for every finite-energy weak solution, without using any minimizing property.

## 5. Attainment, equality cases, and sharp constant

Attainment of $S$ is already established in [1, Theorem 1.2] (and follows directly on the logarithmic line from $H^1(\mathbb{R})$ non-vanishing $1 \le \|v_n\|_\infty^{q-2}\|v_n\|_2^2$, translation invariance, Hilbert energy splitting, and the Brézis--Lieb lemma [3], giving $1 \ge s^{2/q} + (1-s)^{2/q}$ with $0 < 2/q < 1$, hence $s = 1$).

Any nonzero extremizer $v \in H^m(\mathbb{R})$ satisfies $A v = \kappa |v|^{p-1} v$ ($\kappa > 0$), normalized to $\kappa = 1$ by scalar scaling. That extremizers cannot change sign is already proved with a quantitative nodal gap $\ge 2^{2m/d} S$ in [2, Lemma 2.8]. Independently, a short dual-energy argument works for all $m \ge 1$: setting $g = |v|^{q-2} v \in L^2 \cap L^{q'}$, testing $A^{-1} h$ gives $\langle h, A^{-1} h\rangle \le S^{-1}\|h\|_{q'}^2$ with equality at $h = g$; if $g_+, g_-$ were both non-null, replacing $g$ by $|g|$ preserves $\|g\|_{q'}$ while strictly increasing the quadratic form by $4\langle g_+, K * g_-\rangle > 0$ by strict positivity of $K$. Thus $g$ has constant sign, and after multiplying by $-1$ if needed, $v = K * g > 0$ everywhere on $\mathbb{R}$.

To verify strict positivity **at the origin** $u(0) > 0$ (required by the normalization in [2, Theorem 1.2]; cf. also [2, Remark 2.5]): restricting the fast-kernel convolution $H$ (for $m \ge 2$) to a compact interval of positive mass gives the matching lower bound $K(t) \ge c_1 e^{-a|t|}$ (immediate for $m=1$), and integrating the nonzero nonnegative function $g$ over a compact interval of positive mass gives $v(t) = (K * g)(t) \ge c_2 e^{-a|t|}$ for $t \le 0$. Since $u(0) = \lim_{t\to -\infty} e^{-at} v(t)$ exists by Section 4, we obtain $u(0) \ge c_2 > 0$.

Thus $u \in \mathcal{D} \cap C^{2m}_{\text{even}}[0, \infty)$ is strictly positive with $u(0) > 0$ and satisfies all endpoint hypotheses of [2, Theorem 1.2]. Applying [2, Theorem 1.2] (for real $d > 2m$) yields $u(r) = P^{a/(2m)} B_\varepsilon(r)$ where $B_\varepsilon(r) = (\varepsilon / (\varepsilon^2 + r^2))^a$. Conversely, direct computation (or sending $B_1$ to $2^{-a}\operatorname{sech}^a t$ on the line, where each factor $-D^2 + b_j^2$ produces a Pochhammer shift with $2^{2m}(a)_{2m} = P$) confirms $(-L)^m B_\varepsilon = P B_\varepsilon^p$, so $w_\varepsilon = P^{1/(p-1)} B_\varepsilon = P^{a/(2m)} B_\varepsilon$ solves $(-L)^m w_\varepsilon = w_\varepsilon^p$. With $y = (r/\varepsilon)^2$, $\int_0^\infty B_\varepsilon^q\,d\mu = \frac{1}{2}\mathrm{B}(d/2, d/2) = \Gamma(d/2)^2 / (2\Gamma(d))$, yielding $S = P[\Gamma(d/2)^2 / (2\Gamma(d))]^{2m/d}$ and completing parts (2) and (3).

## 6. Spectral gap check and the equal-weight inhomogeneous threshold

**Second-variation spectral check (independent local verification).** Under $x = \tanh t$, $\omega = \operatorname{sech} t$, $(-D^2 + b^2)(\omega^b h(x)) = \omega^{b+2} T_b h(x)$ with $T_b h = -(1-x^2) h'' + 2(b+1) x h' + b(b+1) h$. Composing $b = a, a+2, \dots, a+2m-2$ yields a symmetric degree-preserving polynomial operator on $L^2\bigl((-1,1), (1-x^2)^{d/2-1} dx\bigr)$ (with closed form domain $\{h : \omega^a h(\tanh t) \in H^m(\mathbb{R})\}$), diagonalized by the complete orthogonal Gegenbauer polynomials of parameter $(d-1)/2$ with eigenvalues $\lambda_k = \prod_{j=0}^{2m-1}(k + a + j)$. After removing the mass constraint ($k=0$) and dilation zero mode ($\lambda_1 = p\lambda_0$), the shifted second-variation gap is strictly positive: $\lambda_2 - p\lambda_0 = 2m\lambda_1 / (a + 1) > 0$.

**Comparison with the weighted spaces $X_\infty^{m,2}(\beta_0, \dots, \beta_m)$.** In [2, §2], $X_\infty^{m,2}(\beta_0, \dots, \beta_m)$ is the closure of the finite-norm locally AC right-zero-trace class in $(\sum_{j=0}^m \int_0^\infty |u^{(j)}|^2 r^{\beta_j}\,dr)^{1/2}$. For the scaling-matched weights $\beta_j = d - 1 - 2(m - j)$, each summand equals $\|v_j\|_{L^2(dt)}^2$, so $X_\infty = \mathcal{D}$ (already noted in [1, Corollary 2.5]). By contrast, for the **equal-weight** inhomogeneous space $\beta_0 = \cdots = \beta_m = d - 1$, $X_\infty^{m,2}(d-1,\dots,d-1) \subset \mathcal{D}$ contains the dense annular core $C_c^\infty(0, \infty)$, so the infimum of the *same homogeneous quotient* $E(u)/\|u\|_{L^q(d\mu)}^2$ remains $S$, yet attainment holds **if and only if $d > 4m$**: any minimizer must also minimize in $\mathcal{D}$ and therefore be a bubble $c B_\varepsilon$, whose $j$-th derivative decays at infinity with nonzero leading coefficient proportional to $(-1)^j(d-2m)_j r^{-(d-2m+j)}$. Hence $u^{(j)} \in L^2(r^{\beta_j} dr)$ (for $\beta_j > -1$) holds iff $\beta_j < 2(d - 2m + j) - 1$ for every $0 \le j \le m$; in the equal-weight case $\beta_0 = d - 1$ is sharpest, requiring $d > 4m$ (with logarithmic divergence at $d = 4m$).

## References

1. J. F. de Oliveira and J. N. Silva, *On a Sobolev-type inequality and its minimizers*, Anal. Appl. **22** (2024), 1417--1446, DOI `10.1142/S0219530524500210`, arXiv:2307.10483 (Theorem 1.2, Corollary 2.5, Proposition 2.15).
2. J. F. de Oliveira and J. Silva, *Minimizers and best constants for a weighted critical Sobolev inequality involving the polyharmonic operator*, arXiv:2505.09035v2 (9 February 2026), DOI `10.1142/S0219530526500478` (Theorems 1.1, 1.2, 1.4, Conjecture 1, Lemmas 2.2, 2.6, 2.8, Remark 2.5).
3. H. Brézis and E. Lieb, *A relation between pointwise convergence of functions and convergence of functionals*, Proc. Amer. Math. Soc. **88** (1983), 486--490, DOI `10.1090/S0002-9939-1983-0699419-3`.
4. G. Huang and C. Li, *A Liouville theorem for high order degenerate elliptic equations*, J. Differential Equations **258** (2015), 1229--1251, arXiv:1407.7978.
5. M. Pearson, *Extremals for a class of convolution operators*, Houston J. Math. **25** (1999), 43--54, §§3.1--3.2, Theorem 3.4.
6. T. König, *Periodic solutions to higher-order Yamabe equations*, arXiv:2612.02331v2 (8 December 2026), Propositions 2.1--2.2.

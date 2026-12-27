# Asymptotic Counterexamples to the Marcus-Spielman-Srivastava Mixed Characteristic Polynomial Conjecture for All Non-Reciprocal Trace Bounds (Xu-Xu arXiv:2612.40299v1, Remark 1)

## Target Problem, Exact Citation & Scope Boundaries

**Zhiqiang Xu and Zili Xu**, *Counterexamples to a Conjecture of Marcus, Spielman, and Srivastava on Mixed Characteristic Polynomials*, `arXiv:2612.40299v1` [math.FA], submitted 24 December 2026, pp. 1–7, Section 1 (Eqs. (1)–(4), Theorem 1, Remark 1) and Sections 2–3 (Eqs. (5)–(16)):
Let $A_1, \dots, A_m \in \mathbb{C}^{d \times d}$ be Hermitian positive semidefinite matrices satisfying $\sum_{i=1}^m A_i = I_d$ and $\operatorname{tr}(A_i) \le \varepsilon$ for a fixed parameter $\varepsilon > 0$. The mixed characteristic polynomial is
$$\mu[A_1, \dots, A_m](x) := \left.\prod_{i=1}^m \left(1 - \partial_{z_i}\right)\det\!\left(x I_d + \sum_{i=1}^m z_i A_i\right)\right|_{z_1 = \dots = z_m = 0}.$$
Marcus, Spielman, and Srivastava (*Ann. of Math.* **182** (2015), 327–350, Theorem 5.1 & Section 7.2) proved $\operatorname{maxroot}\mu[A_1, \dots, A_m] \le (1 + \sqrt{\varepsilon})^2$ and conjectured that the scalar-matrix family $P_{d, \varepsilon}$ (consisting of $N = \lfloor d/\varepsilon \rfloor$ copies of $\frac{\varepsilon}{d} I_d$ and one residual copy of $(1 - N\frac{\varepsilon}{d}) I_d$) maximizes $\operatorname{maxroot}\mu$ over all valid collections:
$$\operatorname{maxroot}\mu[A_1, \dots, A_m] \le \operatorname{maxroot}\mu[P_{d, \varepsilon}]. \tag{3}$$
Xu and Xu (Theorem 1) disproved (3) for every $\varepsilon \in \{2/(2k+1) : k \in \mathbb{N}\}$ in all sufficiently large odd dimensions $d$, and asked in **Remark 1** whether (3) holds in every dimension for $\varepsilon \notin \{2/(2k+1) : k \in \mathbb{N}\}$.

*(Exact scope, attribution, and independent blind audit #64 repairs:*
1. ***Scope Limitation to Non-Reciprocal Trace Bounds ($\varepsilon \in (0, \infty) \setminus \{1/m : m \in \mathbb{Z}_{\ge 1}\}$)**: We answer Remark 1 in the negative for **every** non-reciprocal positive real $\varepsilon \in (0, \infty) \setminus \{1/m : m \in \mathbb{Z}_{\ge 1}\}$:*
   - ***Theorem 1A (Rational $\varepsilon = p/q$ with $\gcd(p, q) = 1, p \ge 2$)**: In **every** nonzero residue class $d \equiv r_0 \pmod p$ ($1 \le r_0 \le p - 1$), for all sufficiently large $d$ in that class, there exists an explicit block-diagonal family $\mathcal{A}$ with the **exact same trace multiset** as $P_{d, \varepsilon}$ violating (3), with exact scaled root gap*
     $$\lim_{\substack{d \to \infty \\ d \equiv r_0 \pmod p}} \frac{d}{\varepsilon}\bigl(\operatorname{maxroot}\mu[\mathcal{A}] - \operatorname{maxroot}\mu[P_{d, \varepsilon}]\bigr) = \frac{\theta(1 - \theta)\sqrt{\varepsilon}(1 + \sqrt{\varepsilon})}{1 + (1 - \theta)\sqrt{\varepsilon}} > 0, \qquad \theta := \left\{\frac{r_0}{\varepsilon}\right\} \in (0, 1).$$
   - ***Theorem 1B (Every Irrational $\varepsilon > 0$)**: Taking upper-side continued-fraction convergents $M_j / n_j > 1/\varepsilon$ with $0 < M_j - n_j/\varepsilon < 1/n_j$, for all sufficiently large $j$ in the infinite dimension subsequence $d_j = n_j + 1$, the block-diagonal family $\mathcal{A}_{d_j}$ (all traces $\le \varepsilon$, not required to share the exact trace multiset of $P_{d_j, \varepsilon}$) strictly violates (3) with exact scaled root gap*
     $$\lim_{j \to \infty} \frac{d_j}{\varepsilon}\bigl(\operatorname{maxroot}\mu[\mathcal{A}_{d_j}] - \operatorname{maxroot}\mu[P_{d_j, \varepsilon}]\bigr) = \frac{\theta_0(1 - \theta_0)\sqrt{\varepsilon}(1 + \sqrt{\varepsilon})}{1 + (1 - \theta_0)\sqrt{\varepsilon}} > 0, \qquad \theta_0 := \left\{\frac{1}{\varepsilon}\right\} \in (0, 1).$$
   - ***Corollary 1C (Comparison with the Uniform Family $U_{d, \varepsilon}$)**: Along the same sequences (where $N + 1 = \lceil d/\varepsilon \rceil$), replacing $P_{d, \varepsilon}$ by $N + 1$ copies of $\frac{1}{N + 1} I_d$ yields the strictly larger scaled gap $(1 - \theta)\sqrt{\varepsilon}(1 + \sqrt{\varepsilon})$ (with $\theta = \theta_0$ for irrational $\varepsilon$).*
   - ***Explicitly Undecided Cases**: This proof does **not** decide the divisible residue class $d \equiv 0 \pmod p$ for rational $\varepsilon = p/q$, nor does it decide any reciprocal parameter $\varepsilon = 1/m$ ($m \in \mathbb{Z}_{\ge 1}$), where $d/\varepsilon \in \mathbb{Z}$ for every dimension $d$.*
2. ***Exact Attribution of Method vs. Contribution**: The associated Laguerre ODE, the first/second reciprocal-gap moment identities ($U, V$ in Xu–Xu pp. 5–6, denoted $S_1, S_2$ below), and uniform fractional-step root-shift estimates (Xu–Xu p. 3 Eq. (7b)) already appear in Xu–Xu `arXiv:2612.40299v1`. Our contribution extends the block-diagonal mechanism beyond $\varepsilon = 2/(2k+1)$ to all nonzero rational residue classes (with arbitrary bottom-block dimension $r_0$, strict univariate barrier separation, and exact $\varepsilon > 1$ zero-root accounting) and to every irrational $\varepsilon > 0$ via upper-side Diophantine approximation preserving the trace constraint.*
3. ***Key Analytical Repairs (Audit #64)**: (i) Strict bottom-block separation $\operatorname{maxroot}\mu[P_{r_0, \varepsilon}] < (1 + \sqrt{\varepsilon})^2$ is proved unconditionally via a self-contained **univariate logarithmic-derivative barrier iteration** (not by misapplying MSS Theorem 5.1's non-strict $\le$ bound); (ii) the Laguerre ODE coefficient recurrence uses the exact $y^j$ index $(j+1)(j+B)c_{j+1} + (d-j)c_j = 0$; (iii) the asymptotic largest-root limit $z(d, N) / (\sqrt{d} + \sqrt{N})^2 \to 1$ is proved for **all** aspect ratios including $\varepsilon = 1$ ($\alpha = 0$) via an elementary **Jacobi-matrix sine-vector Rayleigh quotient** (avoiding any reliance on Krasikov, *J. Comput. Appl. Math.* **193** (2006), 168–182, Thm 5(i), whose hypothesis requires $\alpha > 50$).)*

## Complete Proof

### 1. Monic Associated Laguerre Polynomials, ODE, and Exact Moments

For integers $d \ge 1, N \ge 1$, define the monic polynomial
$$p_{d, N}(x) := (1 - D)^N x^d = \sum_{k=0}^{\min(d, N)} (-1)^k \binom{N}{k} \frac{d!}{(d - k)!} x^{d - k}, \qquad D := \frac{d}{dx}.$$
Write $n := \min(d, N)$, $\alpha := |d - N| \ge 0$, and $B := N - d + 1$.

**Lemma 1 (Symmetry, ODE, and All-Aspect-Ratio Extreme Root Limit).**
1. *(Zero Roots & Symmetry)* $p_{d, N}(x) = x^{d - n} q_{n, \alpha}(x)$, where $q_{n, \alpha}$ is the monic generalized Laguerre polynomial $(-1)^n n! L_n^{(\alpha)}(x)$ satisfying the symmetric three-term Jacobi recurrence $q_{0, \alpha} = 1$, $q_{1, \alpha}(x) = x - (\alpha + 1)$, and
   $$q_{j+1, \alpha}(x) = (x - (2j + \alpha + 1)) q_{j, \alpha}(x) - j(j + \alpha) q_{j-1, \alpha}(x) \qquad (j \ge 1).$$
   In particular, $p_{d, N}$ and $p_{N, d}$ share the exact same $n$ simple positive roots (with $d - N$ additional zero roots when $N < d$), and $p_{d, N}$ satisfies the second-order ODE
   $$x p_{d, N}''(x) + (B - x) p_{d, N}'(x) + d \, p_{d, N}(x) = 0.$$
2. *(Exact Root Limit for All Aspect Ratios $\varepsilon > 0$)* Let $z(d, N) := \operatorname{maxroot} p_{d, N}$. Then
   $$\bigl(\sqrt{n} + \sqrt{n + \alpha}\bigr)^2 - O(n^{1/3}) \le z(d, N) \le \bigl(\sqrt{n} + \sqrt{n + \alpha}\bigr)^2 - 1$$
   whenever $n \asymp n + \alpha$. In particular, if $d, N \to \infty$ with $d/N \to \varepsilon > 0$ (including $\varepsilon = 1$), then
   $$\lim \frac{z(d, N)}{d} = \left(1 + \frac{1}{\sqrt{\varepsilon}}\right)^2, \qquad \lim \frac{z(d, N)}{N} = \bigl(1 + \sqrt{\varepsilon}\bigr)^2.$$

*Proof.*
- *(1)* Writing $p_{d, N}(x) = \sum_{j=0}^d c_j x^j$ with $c_j = (-1)^{d-j} \binom{N}{d-j} \frac{d!}{j!}$ (and $c_j = 0$ for $j < d - n$ or $j > d$), the coefficient of $x^j$ ($0 \le j \le d$) in $x p'' + (B - x) p' + d p$ is
  $$(j + 1)(j + B) c_{j+1} + (d - j) c_j.$$
  Substituting $c_{j+1} / c_j = -(d - j) / [(j + 1)(N - d + j + 1)] = -(d - j) / [(j + 1)(j + B)]$ (for $d - n \le j < d$, and directly verifying boundary terms $j = d - n - 1$ and $j = d$) vanishes identically for all $0 \le j \le d$. The Jacobi tridiagonal representation $J_{n, \alpha}$ has diagonal $a_j = 2j + \alpha + 1$ ($0 \le j \le n - 1$) and symmetric off-diagonals $b_j = \sqrt{j(j + \alpha)}$ ($1 \le j \le n - 1$; $b_0 = b_n = 0$), which matches the standard monic Laguerre recurrence and depends only on $(n, \alpha)$, giving symmetry $p_{d, N} / x^{d - n} = p_{N, d} / x^{N - n}$.
- *(2)* **Upper bound (Gershgorin)**: Every row $0 \le j \le n - 1$ of $J_{n, \alpha}$ has $a_j \le 2n + \alpha - 1$ and at most two real off-diagonal entries, each $\le \sqrt{n(n + \alpha)}$ (the last row $j = n - 1$ has only $b_{n-1}$, and $n = 1$ has no off-diagonal entry). Thus every real row sum is at most $(2n + \alpha - 1) + 2\sqrt{n(n + \alpha)} = (\sqrt{n} + \sqrt{n + \alpha})^2 - 1$.
  **Lower bound (Jacobi sine-vector Rayleigh quotient, valid for all $\alpha \ge 0$)**: Set $\ell := \lfloor n^{1/3} \rfloor$ (for $n \ge 8$) and place the vector $v_r = \sin(\pi r / (\ell + 1))$ ($1 \le r \le \ell$) on the last $\ell$ rows $j \in \{n - \ell, \dots, n - 1\}$ of $J_{n, \alpha}$ (zeros elsewhere). On this block, $a_j \ge 2(n - \ell) + \alpha + 1$ and $b_j \ge \sqrt{(n - \ell)(n + \alpha - \ell)}$. Since $\sum_{r=1}^{\ell - 1} 2 v_r v_{r+1} / \sum_{r=1}^\ell v_r^2 = 2\cos(\pi / (\ell + 1)) = 2 - O(\ell^{-2})$, the Rayleigh quotient yields
  $$z(d, N) \ge \frac{v^{\mathsf{T}} J_{n, \alpha} v}{v^{\mathsf{T}} v} \ge 2(n - \ell) + \alpha + 1 + 2\sqrt{(n - \ell)(n + \alpha - \ell)} \cos\!\left(\frac{\pi}{\ell + 1}\right) = \bigl(\sqrt{n} + \sqrt{n + \alpha}\bigr)^2 - O(n^{1/3}).$$
  Dividing by $d$ or $N$ gives the stated limits for every $\varepsilon > 0$. $\square$

### 2. Reciprocal-Gap Moments and Uniform Fractional Root-Shift Enclosure

Let $z_1 = z(d, N) > z_2 \ge \dots \ge z_d \ge 0$ be all $d$ roots of $p_{d, N}$ (including all $d - N$ zero roots when $N < d$), and define
$$S_1(d, N) := \sum_{j=2}^d \frac{1}{z_1 - z_j}, \qquad S_2(d, N) := \sum_{j=2}^d \frac{1}{(z_1 - z_j)^2}.$$
*(As noted in Xu–Xu `2612.40299v1` pp. 3–6, Eqs. (7b), (13), (14), the algebraic moment formulas and uniform fractional shift below are direct adaptations of Xu–Xu's Laguerre-ODE framework extended to arbitrary $N < d$ with explicit finite-dimensional denominators.)*

**Lemma 2 (Moments and Fractional Step Enclosure).**
1. For every $d \ge 2, N \ge 1$,
   $$S_1(d, N) = \frac{1}{2}\left(1 - \frac{N - d + 1}{z_1}\right) \in (0, 1), \qquad S_2(d, N) = \frac{1}{3}\left(\frac{d - 1 + 2 S_1(d, N)}{z_1} - S_1(d, N)^2\right) > 0.$$
   When $d, N \to \infty$ with $d / N \to \varepsilon > 0$ (set $u := \sqrt{\varepsilon}$), $S_1(d, N) \to \frac{u}{1 + u}$ and $S_2(d, N) \to 0$.
2. For any $s \in (0, 1]$, let $y_s := \operatorname{maxroot}((1 - s D) p_{d, N})$ and $h_s := y_s - z_1 > 0$. Setting $H_s := \frac{s}{1 - s S_1}$, we have $1 - s S_1 > 0$ and the two-sided enclosure
   $$\frac{s}{1 - s S_1 + s H_s S_2} \le h_s < H_s = \frac{s}{1 - s S_1}.$$
   In particular, along any sequence with $d / N \to \varepsilon$ and $s = s(d) \to \theta \in (0, 1]$ (including moving fractional steps $s(d) = \theta_0 - \delta_j$),
   $$\lim h_{s(d)} = J(\theta) := \frac{\theta(1 + u)}{1 + (1 - \theta) u}, \qquad u := \sqrt{\varepsilon}.$$
   For integer step $s = 1$, $z(d, N + 1) - z(d, N) \to 1 + u$, and by symmetry $z(d + 1, N) - z(d, N) \to 1 + 1/u$.

*Proof.* Write $p_{d, N}(x) = (x - z_1) R(x)$ with $R(z_1) \neq 0$. Evaluating derivatives at $z_1$ gives $p''(z_1)/p'(z_1) = 2 S_1$ and $p'''(z_1)/p'(z_1) = 3(S_1^2 - S_2)$. Substituting $x = z_1$ into the ODE $x p'' + (B - x) p' + d p = 0$ gives $2 z_1 S_1 = z_1 - B$; differentiating the ODE once and evaluating at $z_1$ gives $3 z_1(S_1^2 - S_2) + 2(B + 1 - z_1) S_1 + d - 1 = 0$, whence $3 S_2 = (d - 1 + 2 S_1)/z_1 - S_1^2$. Since $z_1 \ge \max(d, N)$ (sum of roots is $d N$, distributed over $n$ positive roots), $B \ge 0 \implies S_1 \le 1/2$, while $B < 0 \implies d - N - 1 < d \le z_1 \implies S_1 < 1$. Because $S_1 \to \frac{1}{2}(1 - (1/\varepsilon - 1)/(1 + 1/u)^2) = \frac{u}{1 + u}$ and $(d - 1)/z_1 \to u^2/(1 + u)^2$, we obtain $S_2 \to 0$.
For $s \in (0, 1]$, $(1 - s D) p_{d, N}$ is real-rooted with a unique root $y_s = z_1 + h_s > z_1$ satisfying
$$\frac{1}{s} = \frac{p'_{d, N}(z_1 + h_s)}{p_{d, N}(z_1 + h_s)} = \frac{1}{h_s} + \sum_{j=2}^d \frac{1}{z_1 - z_j + h_s}.$$
Since $0 < S_1 - \sum_{j=2}^d (z_1 - z_j + h_s)^{-1} = h_s \sum_{j=2}^d [(z_1 - z_j)(z_1 - z_j + h_s)]^{-1} < h_s S_2$, we immediately obtain $1/h_s > 1/s - S_1 \implies h_s < H_s = s/(1 - s S_1)$ and then $1/h_s < 1/s - S_1 + H_s S_2 \implies h_s \ge s/(1 - s S_1 + s H_s S_2)$. Since $1 - s(d) S_1 \to 1 - \theta u/(1 + u) = [1 + (1 - \theta) u]/(1 + u) > 0$, $H_{s(d)}$ stays bounded and $s H_s S_2 \to 0$, squeezing $h_{s(d)} \to J(\theta)$. $\square$

### 3. Strict Univariate Barrier Bound for the Bottom Block

**Lemma 3 (Strict Bottom-Block Separation via Logarithmic-Derivative Barrier).**
Let $r \ge 1$ be an integer, $\varepsilon > 0$ such that $r / \varepsilon \notin \mathbb{Z}$, and let $P_{r, \varepsilon}$ be the scalar family of $k := \lfloor r / \varepsilon \rfloor$ copies of $\frac{\varepsilon}{r} I_r$ and one nonzero residual copy of $\theta \frac{\varepsilon}{r} I_r$ (where $\theta := \{r / \varepsilon\} \in (0, 1)$). Then
$$\operatorname{maxroot}\mu[P_{r, \varepsilon}] < \bigl(1 + \sqrt{\varepsilon}\bigr)^2.$$

*Proof.* Write the scalar weights as $c_1, \dots, c_{k+1}$ with $c_1 = \dots = c_k = c := \varepsilon / r$ and $c_{k+1} = \theta c \in (0, c)$, so $\sum_{i=1}^{k+1} c_i = 1$. Then $\mu[P_{r, \varepsilon}](x) = \prod_{i=1}^{k+1} (1 - c_i D) x^r$.
For any monic real-rooted polynomial $f$ and any $b > \operatorname{maxroot}(f)$, denote its logarithmic derivative by $\Phi_f(x) := f'(x) / f(x) = \sum_{\lambda} (x - \lambda)^{-1}$. Suppose $\Phi_f(b) \le \varphi$ for some $\varphi > 0$, and let $a > 0$ satisfy $a \varphi < 1$. Set $h := a / (1 - a \varphi) > 0$ and $w := b + h$. For all $x \ge w$, $0 < \Phi_f(x) < \Phi_f(b) \le \varphi$, hence $1 - a \Phi_f(x) > 0$, so $g := (1 - a D) f$ is real-rooted (by monotonicity of $\Phi_f$ between roots, reducing any multiplicity by $1$) with $\operatorname{maxroot}(g) < w$. Moreover, using
$$-\Phi_f'(w) = \sum_\lambda \frac{1}{(w - \lambda)^2} < \sum_\lambda \frac{1}{(b - \lambda)(w - \lambda)} = \frac{\Phi_f(b) - \Phi_f(w)}{h}$$
and $a / (1 - a \Phi_f(w)) < a / (1 - a \varphi) = h$, we compute
$$\Phi_g(w) = \Phi_f(w) - \frac{a \Phi_f'(w)}{1 - a \Phi_f(w)} < \Phi_f(w) + \bigl(\Phi_f(b) - \Phi_f(w)\bigr) = \Phi_f(b) \le \varphi.$$
Thus the invariant $\Phi(w) \le \varphi$ is preserved under every operator $(1 - a D)$, with strict root separation $\operatorname{maxroot}(g) < w$.
Start from $f_0(x) = x^r$ at $b_0 := r / \varphi > 0$ (where $\Phi_{f_0}(b_0) = r / b_0 = \varphi$) and choose $\varphi := r / (\varepsilon + \sqrt{\varepsilon}) > 0$. Then $c \varphi = \frac{\sqrt{\varepsilon}}{1 + \sqrt{\varepsilon}} < 1$ and $1 - c \varphi = \frac{1}{1 + \sqrt{\varepsilon}}$. Iterating over $i = 1, \dots, k + 1$ gives
$$\operatorname{maxroot}\mu[P_{r, \varepsilon}] < \frac{r}{\varphi} + \sum_{i=1}^{k+1} \frac{c_i}{1 - c_i \varphi} < \frac{r}{\varphi} + \frac{\sum_{i=1}^{k+1} c_i}{1 - c \varphi} = (\varepsilon + \sqrt{\varepsilon}) + (1 + \sqrt{\varepsilon}) = \bigl(1 + \sqrt{\varepsilon}\bigr)^2,$$
where the second inequality is also strict because $0 < c_{k+1} = \theta c < c$. (This covers $k = 0$ cleanly as well, where $\mu[P_{r, \varepsilon}](x) = x^r - r x^{r-1}$ has largest root $r < \varepsilon < (1 + \sqrt{\varepsilon})^2$.) $\square$

### 4. Proofs of Theorems 1A, 1B, and Corollary 1C

Note that if a collection of Hermitian PSD matrices splits into two block-diagonal subcollections acting on **disjoint** coordinate blocks $\mathbb{C}^{d - r} \oplus \mathbb{C}^r$ (so the two subcollections depend on disjoint sets of variables $z_i$), then the mixed characteristic polynomial factors exactly as the product of the two block mixed characteristic polynomials.

**Proof of Theorem 1A (Rational $\varepsilon = p/q$, $p \ge 2$, $d \equiv r_0 \pmod p$).**
Fix $r_0 \in \{1, \dots, p - 1\}$, write $r_0 / \varepsilon = k + \theta$ ($k \in \mathbb{Z}_{\ge 0}, \theta \in (0, 1)$), and let $d = t p + r_0$ ($t \to \infty$). Then $M := (d - r_0) / \varepsilon = t q \in \mathbb{Z}_{\ge 1}$, $N := \lfloor d / \varepsilon \rfloor = M + k$, and $\{d / \varepsilon\} = \theta$.
Define $\mathcal{A} := \mathcal{A}_{\mathrm{top}} \oplus \mathcal{A}_{\mathrm{bot}}$ on $\mathbb{C}^{d - r_0} \oplus \mathbb{C}^{r_0}$ where:
- $\mathcal{A}_{\mathrm{top}}$ consists of $M$ copies of $\frac{1}{M} I_{d - r_0} \oplus 0_{r_0}$ (each of trace $(d - r_0)/M = \varepsilon$);
- $\mathcal{A}_{\mathrm{bot}}$ consists of $k$ copies of $0_{d - r_0} \oplus \frac{\varepsilon}{r_0} I_{r_0}$ (each of trace $\varepsilon$) and one copy of $0_{d - r_0} \oplus \frac{\theta \varepsilon}{r_0} I_{r_0}$ (trace $\theta \varepsilon$).
Thus $\mathcal{A}$ sums to $I_d$ and has the **exact same trace multiset** as $P_{d, \varepsilon}$ ($N$ traces equal to $\varepsilon$ and one trace equal to $\theta \varepsilon$).
By disjoint-variable factorization, $\mu[\mathcal{A}] = \mu[\mathcal{A}_{\mathrm{top}}] \cdot \mu[P_{r_0, \varepsilon}]$, where $\operatorname{maxroot}\mu[\mathcal{A}_{\mathrm{top}}] = \frac{\varepsilon}{d - r_0} z(d - r_0, M) \to (1 + \sqrt{\varepsilon})^2$ by Lemma 1(2). By Lemma 3, $\operatorname{maxroot}\mu[P_{r_0, \varepsilon}] \le (1 + \sqrt{\varepsilon})^2 - 2\eta$ for a fixed $\eta > 0$ independent of $t$. Hence for all sufficiently large $t$, $\operatorname{maxroot}\mu[\mathcal{A}] = \operatorname{maxroot}\mu[\mathcal{A}_{\mathrm{top}}] = \frac{\varepsilon}{d - r_0} z(d - r_0, M)$, whereas $\operatorname{maxroot}\mu[P_{d, \varepsilon}] = \frac{\varepsilon}{d} y_\theta(d, N)$.
Multiplying their difference by $d / \varepsilon$ gives
$$\frac{d}{\varepsilon}\bigl(\operatorname{maxroot}\mu[\mathcal{A}] - \operatorname{maxroot}\mu[P_{d, \varepsilon}]\bigr) = \frac{r_0}{d - r_0} z(d - r_0, M) - \bigl(z(d, M) - z(d - r_0, M)\bigr) - \bigl(z(d, M + k) - z(d, M)\bigr) - h_\theta(d, N).$$
By Lemmas 1(2) and 2, as $t \to \infty$ (with fixed $r_0, k, \theta$ and $u = \sqrt{\varepsilon}$), this converges to
$$r_0\left(1 + \frac{1}{u}\right)^2 - r_0\left(1 + \frac{1}{u}\right) - k(1 + u) - J(\theta) = \frac{r_0}{u^2}(1 + u) - k(1 + u) - J(\theta) = \theta(1 + u) - J(\theta) = \frac{\theta(1 - \theta) u(1 + u)}{1 + (1 - \theta) u} > 0,$$
using $r_0 / u^2 = r_0 / \varepsilon = k + \theta$. Hence $\operatorname{maxroot}\mu[\mathcal{A}] > \operatorname{maxroot}\mu[P_{d, \varepsilon}]$ for all sufficiently large $d \equiv r_0 \pmod p$. $\square$

**Proof of Theorem 1B (Every Irrational $\varepsilon > 0$).**
Since $1/\varepsilon \notin \mathbb{Q}$, its continued-fraction expansion yields infinitely many upper-side convergents $M_j / n_j > 1/\varepsilon$ with $0 < \delta_j := M_j - n_j / \varepsilon < 1 / n_j$. Write $1/\varepsilon = k + \theta_0$ ($k \in \mathbb{Z}_{\ge 0}, \theta_0 \in (0, 1)$). For all sufficiently large $j$, $\delta_j < \theta_0$; set $d_j := n_j + 1$. Then
$$\frac{d_j}{\varepsilon} = M_j + k + (\theta_0 - \delta_j), \qquad N_j := \left\lfloor \frac{d_j}{\varepsilon} \right\rfloor = M_j + k, \qquad s_j := \left\{\frac{d_j}{\varepsilon}\right\} = \theta_0 - \delta_j \to \theta_0.$$
Define $\mathcal{A}_{d_j} := \mathcal{A}_{\mathrm{top}} \oplus \mathcal{A}_{\mathrm{bot}}$ on $\mathbb{C}^{n_j} \oplus \mathbb{C}^1$:
- $\mathcal{A}_{\mathrm{top}}$ consists of $M_j$ copies of $\frac{1}{M_j} I_{n_j} \oplus 0_1$, each of trace $n_j / M_j < \varepsilon$;
- $\mathcal{A}_{\mathrm{bot}}$ consists of $k$ copies of $0_{n_j} \oplus \varepsilon I_1$ (each of trace $\varepsilon$) and one copy of $0_{n_j} \oplus (1 - k\varepsilon) I_1$ (trace $\theta_0 \varepsilon < \varepsilon$; when $k = 0$, this single matrix has trace $1 < \varepsilon$ and bottom root $1$).
By Lemma 3 ($r = 1$), $\operatorname{maxroot}\mu[\mathcal{A}_{\mathrm{bot}}] < (1 + \sqrt{\varepsilon})^2$ strictly, so for all large $j$, $\operatorname{maxroot}\mu[\mathcal{A}_{d_j}] = \frac{1}{M_j} z(n_j, M_j)$. Note the exact scaling factor
$$\frac{d_j}{\varepsilon M_j} - 1 = \frac{n_j + 1 - \varepsilon M_j}{\varepsilon M_j} = \frac{1 - \varepsilon \delta_j}{n_j + \varepsilon \delta_j} = \frac{1}{n_j} + O(n_j^{-2}),$$
so $\left(\frac{d_j}{\varepsilon M_j} - 1\right) z(n_j, M_j) \to (1 + 1/u)^2$. Therefore
$$\frac{d_j}{\varepsilon}\bigl(\operatorname{maxroot}\mu[\mathcal{A}_{d_j}] - \operatorname{maxroot}\mu[P_{d_j, \varepsilon}]\bigr) = \left(\frac{d_j}{\varepsilon M_j} - 1\right) z(n_j, M_j) - \bigl(z(d_j, M_j) - z(n_j, M_j)\bigr) - \bigl(z(d_j, M_j + k) - z(d_j, M_j)\bigr) - h_{s_j}(d_j, N_j)$$
converges by Lemmas 1(2) and 2 (moving step $s_j \to \theta_0$) to
$$\left(1 + \frac{1}{u}\right)^2 - \left(1 + \frac{1}{u}\right) - k(1 + u) - J(\theta_0) = \theta_0(1 + u) - J(\theta_0) = \frac{\theta_0(1 - \theta_0) u(1 + u)}{1 + (1 - \theta_0) u} > 0.$$
Hence $\mathcal{A}_{d_j}$ strictly violates (3) for all sufficiently large $j$. $\square$

**Proof of Corollary 1C (Uniform Family $U_{d, \varepsilon}$).**
Along either sequence above, $d/\varepsilon = N + s$ with $s \to \theta \in (0, 1)$, so $N + 1 = \lceil d/\varepsilon \rceil$ and $\operatorname{maxroot}\mu[U_{d, \varepsilon}] = \frac{1}{N + 1} z(d, N + 1)$. Since $\frac{d}{\varepsilon(N + 1)} = 1 - \frac{1 - s}{N + 1}$, we have
$$\frac{d}{\varepsilon}\bigl(\operatorname{maxroot}\mu[P_{d, \varepsilon}] - \operatorname{maxroot}\mu[U_{d, \varepsilon}]\bigr) = \frac{1 - s}{N + 1} z(d, N + 1) - \bigl(z(d, N + 1) - z(d, N)\bigr) + h_s(d, N) \to (1 - \theta)(1 + u)^2 - (1 + u) + J(\theta).$$
Adding the limit $\theta(1 + u) - J(\theta)$ from Theorems 1A/1B gives the exact scaled gap $\frac{d}{\varepsilon}(\operatorname{maxroot}\mu[\mathcal{A}] - \operatorname{maxroot}\mu[U_{d, \varepsilon}]) \to (1 - \theta) u(1 + u) > 0$. $\square$

## Independent Zero-Float Exact Certificates

`verify_xu_xu_2612_40299_mss_non_reciprocal.py` certifies with exact integer, rational, and real-quadratic-field $\mathbb{Z}[\sqrt{2}]$ interval arithmetic (zero floats, pure standard library):
1. **ODE, Jacobi Symmetry & Second-Moment Quotient Identity**: Exhaustive exact polynomial verification across all $132$ pairs $(d, N) \in [1, 11] \times [1, 12]$;
2. **Exact Explicit-Root Moment & Two-Sided Shift Enclosure**: $18$ families with exact rational roots (including repeated zero roots for $N < d$) across $72$ fractional shifts $s \in \{1/7, 1/2, 4/5, 1\}$;
3. **Strict Finite-Dimensional Counterexample Certificates (Rational & Exact $\sqrt{2}$)**: For each witness below, every Taylor coefficient of $\mu[P_{d, \varepsilon}](X + t)$ and of $\mu[\mathcal{A}_{\mathrm{bot}}](X + t)$ is certified strictly positive (so neither has any root in $[X, \infty)$), while $\mu[\mathcal{A}_{\mathrm{top}}](X) < 0$ (so the monic top block has a root strictly above $X$):
   - $\varepsilon = 3/4$: $d = 152, r_0 = 2, M = 200, N = 202$, separator $X = 3328729/1000000$ (153 Taylor coefficients);
   - $\varepsilon = 5/4$: $d = 82, r_0 = 2, M = 64, N = 65$, separator $X = 414/100$ (83 Taylor coefficients);
   - $\varepsilon = 5$: $d = 64, r_0 = 4, M = 12, N = 12$, separator $X = 907/100$ (65 Taylor coefficients);
   - **Exact irrational $\varepsilon = \sqrt{2}$** (via $\mathbb{Z}[\sqrt{2}]$ with exact dyadic bracket $D = 2^{512}, L = \lfloor\sqrt{2 D^2}\rfloor$, not a rational approximation!): $d = 42, r_0 = 1, M = N = 29$ (Pell convergent $2 \cdot 29^2 - 41^2 = 1$), separator $X = 421/100$ (43 Taylor coefficients);
4. **Algebraic Limit Cancellation & Source-Level Mutation Suite**: Exact rational checks of Theorems 1A/1B/1C cancellation identities plus $8$ true-source physical mutations killed in both `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

1. **Exact Source Metadata Correction**: The target preprint by Zhiqiang Xu and Zili Xu (`arXiv:2612.40299v1`, submitted `2026-12-24T04:34:54Z`; mirrored on aiXiv as `aiXiv:2612.10271`) has the exact title *Counterexamples to a Conjecture of Marcus, Spielman, and Srivastava on Mixed Characteristic Polynomials* and primary arXiv category `[math.FA]`.
2. **Independent Pre-Commit Partial Overlaps on Zenodo**: Two independent preprints addressing Xu–Xu Remark 1 appeared on Zenodo hours before commit `37bec97511e15f470d288d1fa41565671645a03d` (`2026-12-25T13:16:23Z`):
   - **Henry Chan Jung**, *On the Marcus–Spielman–Srivastava Mixed-Characteristic Conjecture: A Proof in Dimension 2 and Exact Counterexamples Beyond Xu–Xu*, Zenodo `10.5281/zenodo.25622441` (v1.0.0, `2026-12-25T06:40:52Z`, $\Delta = -23{,}731\text{ s}$; concept `10.5281/zenodo.25622440`), establishes the conjecture in dimension $d = 2$ and certifies finite-dimensional counterexamples at $12$ rational pairs ($d \ge 15$) and $4$ individual irrational trace bounds via rational interval monotonicity—including the specific finite-dimensional point $(d, \varepsilon) = (42, \sqrt{2})$ ($N = 29$). In revisions v1.0.1 (`10.5281/zenodo.25634577`, `2026-12-25T15:49:22Z`) and v1.0.2 (`10.5281/zenodo.25646776`, `2026-12-26T04:19:51Z`), Jung formally retracted the asymptotic gap formula of v1.0.0 and left the general asymptotic resolution of Xu–Xu Remark 1 open as Open Question (1).
   - **Scott Schubr**, *Where the scalar-family conjecture of Marcus, Spielman and Srivastava fails: every large dimension for trace bounds above one*, Zenodo `10.5281/zenodo.25624250` (v1, `2026-12-25T08:03:22Z`, $\Delta = -18{,}781\text{ s}$; concept `10.5281/zenodo.25624249`), independently proves the $d = 2$ case and rigorously establishes asymptotic failure for every rational $\varepsilon > 1$ along the single residue class $(d - 1)/\varepsilon \in \mathbb{Z}$ ($r_0 = 1$) using Krasikov (*J. Comput. Appl. Math.* **193**(1) (2006), 168–182, DOI `10.1016/j.cam.2005.05.029`).
3. **Distinct Contribution of the Present Directory**: Priority for finite-dimensional rational/irrational witnesses (including $(d, \varepsilon) = (42, \sqrt{2})$) and for the asymptotic rational $\varepsilon > 1, r_0 = 1$ subfamily belongs to Jung and Schubr respectively. The distinct, unpreempted contributions here are: (a) the complete asymptotic disproof across *every* nonzero residue class $d \equiv r_0 \pmod p$ ($1 \le r_0 \le p - 1$) for all non-reciprocal rationals $\varepsilon = p/q$ (including $0 < \varepsilon < 1$ outside $2/(2k+1)$) via the strict univariate logarithmic-derivative barrier (Lemma 3); (b) the asymptotic disproof in infinitely many dimensions for *every* irrational $\varepsilon > 0$ via upper-side continued-fraction convergents (Theorem 1B); and (c) an elementary Krasikov-free Jacobi sine-vector Rayleigh-quotient proof valid across all aspect ratios including $\varepsilon = 1$ ($\alpha = 0$).

# Sharp Generalized Bogomolov–Gieseker Envelopes on Exceptional-Support Tilt-Semistable Objects, Staggered $B$-Field Positive Lifts, and Universal Codimension-$3$ Vanishing for Multi-Point Blowups of $\mathbb{P}^n$

## Abstract

We investigate the $\gamma$-generalized Bogomolov–Gieseker (BG) inequality in the sense of Bayer–Macrì (ICM 2022, Vol. 3, EMS Press, pp. 2172–2195, `doi:10.4171/ICM2022/80`; `arXiv:2201.03654v1`, §§4.1–4.2, Definition 4.5 and Conjecture 4.7) on smooth complex projective polarized varieties $(X, H)$ of arbitrary dimension $n \ge 3$. To separate original theorems cleanly from consequences of existing general machinery, we organize our contributions into two distinct layers:

**I. Core Original Results (Multi-Point Blowups $X = \mathrm{Bl}_{p_1, \dots, p_k}\mathbb{P}^n_{\mathbb{C}}$, $n \ge 3$, $k \ge 1$).**
Let $H := a h - \sum_{i=1}^k E_i$ ($a > k$, volume $V := H^n = a^n - k$), let $B \in \mathrm{NS}(X)_{\mathbb{Q}}$ have $B_0 := H^{n-1}B$ and $B|_{E_i} = b_i L$ ($L := c_1(\mathcal{O}_{E_i}(1))$), and let $\Gamma \in \mathrm{CH}^2_{\mathrm{num}}(X)_{\mathbb{Q}}$ satisfy $H^{n-2}\Gamma = 0$ with $g_i := H^{n-3}\Gamma e_i$. Under the phase integrality condition $B_0 + V(\frac{1}{2} - b_i) \in \mathbb{Z}$ for all $1 \le i \le k$:

1. **Exact pointwise third-order BG envelope on the entire exceptional-support tilt-semistable class (Theorem 3.2)**: At every $(\beta, t) \in \mathbb{R} \times \mathbb{R}_{>0}$ (with ICM coordinate $A = \beta^2/2 + t$), the third-order BG quadratic form $Q_{\beta^2/2 + t, \beta}(v^\gamma(F)) \ge 0$ holds for **every** ambient tilt-semistable object $F \in \mathrm{Coh}^\gamma_{H, \beta}(X)$ whose cohomological set-theoretic support lies in $\bigcup_{i=1}^k E_i$ (covering arbitrary possibly non-reduced thick supports via global scheme-theoretic reduction $I_{E_i}M = 0$, arbitrary generic ranks via Koseki's counterexample restriction lemma, and lower-dimensional supports) **if and only if**
   $$t \;\ge\; L_{B, g}(\beta) \;:=\; \max_{1 \le i \le k} \left(\frac{1}{8} - \frac{d_*(\beta + b_i)^2}{2} - 3 g_i\right), \qquad d_*(y) := \operatorname{dist}\!\left(y,\, \mathbb{Z} + \tfrac{1}{2}\right),$$
   with equality at every $(\beta, L_{B, g}(\beta))$ (whenever $L_{B, g}(\beta) > 0$) attained by an actual ambient tilt-semistable exceptional line-bundle pushforward.
2. **Exact $\Gamma$-restoration cone, all-dimension untwisted counterexamples, and staggered-$B$ everywhere-positive lift (Corollaries 4.1–4.3)**:
   - For fixed $B$ as above, the critical parabola $t > 0$ holds everywhere on the exceptional-support class if and only if $H^{n-3}\Gamma e_i \ge 1/24$ for all $i$; every rational tuple $(g_1, \dots, g_k) \in \mathbb{Q}^k$ is realized by the explicit $H$-orthogonal class $\Gamma(g) = \frac{\sum g_i}{a^{n-2}} h^2 + \sum_{i=1}^k g_i e_i^2$.
   - For the untwisted parameters $B = \Gamma = \gamma_3 = 0$ with $a > k$ and $a \equiv k \pmod 2$, the critical parabola fails for the full category in every dimension $n \ge 3$ and every $k \ge 1$ ($Q_{3/16, 1/2}(v(T_{i,0})) = -1/16 < 0$).
   - For $k \ge 2$, $a = 3k$, and the staggered non-parallel rational $B$-field $B = \frac{\sum b_i}{a^{n-1}}h - \sum_{i=1}^k b_i e_i$ with $b_i = (i-1)/k$ and fixed $\Gamma = 0$, **every** full-category candidate bound $f \colon \mathbb{R} \to \mathbb{R}$ making Definition 4.5 hold for $A > f(\beta)$ satisfies the strictly positive everywhere lift
     $$\inf_{\beta \in \mathbb{R}} \!\left(f(\beta) - \frac{\beta^2}{2}\right) \;\ge\; \frac{1 - k^{-2}}{8} \;>\; 0$$
     (e.g., $3/32$ for $k = 2$), which is sharp on the exceptional-support class. (This lower bound applies strictly for fixed $\Gamma = 0$ and the stated non-parallel $B$; allowing $\Gamma$ to vary with $g_i = 1/24$ restores $t > 0$ on the exceptional-support class.)

**II. Consequences of Existing General Theory (with Self-Contained Proofs) and General Structural Identities.**

3. **All-half-plane stability of $T_{i, m} := i_{i*}\mathcal{O}_{E_i}(m)$ (Proposition 2.1)**: Once central-ray semistability at $\beta = S := m + \frac{1}{2} - b_i$ is established via the integer imaginary-part lattice, stability across the entire upper half-plane $(\beta, t) \in \mathbb{R} \times \mathbb{R}_{>0}$ follows in one step from the semicircular propagation lemma of Li–Liu–Perry–Zhao (`arXiv:2610.18595v1`, Lemma 2.8) and $\mathcal{O}_X(mH)$-twisting. We also supply a self-contained direct all-integer wall-elimination proof without rank truncation, resting on the all-dimensional tilt foundation of Liu–Mao (`arXiv:2605.13808v1`, §7.1, Theorems 9.8–9.9) and Li–Liu–Perry–Zhao (`arXiv:2610.18595v1`, §2.2, Proposition 2.7(a,b)), together with the explicit coordinate dictionary between ICM and fixed-divisor $(B, \alpha, \beta)$ conventions.
4. **General smooth projective $n$-folds ($n \ge 3$; Propositions 5.1–5.3 and Remark 5.4)**: We establish exact linear variation under orthogonal $(\Gamma, \gamma_3)$ ($\Delta^\gamma = \Delta$ and $Q^\gamma_{A, \beta} - Q_{A, \beta} = 3(d - \beta r)(G - \rho\tau)$ with no $\Gamma\gamma_3$ cross-term), parallel $H$-shift covariance, and common-slope $Q/d$ additivity with discriminant-variance monotonicity. Combining the structure-sheaf stability already recorded in Bayer–Macrì (ICM 2022, Remark 4.8) with a self-contained verification at $\beta = \pm 1/V$, we deduce the full-category necessary pairing condition $H^{n-3}\gamma_3 = 0$ for $B = 0$ or $B \in \mathbb{Q}H$ (regardless of $H$-orthogonal $\Gamma$; this constrains only the numerical pairing $H^{n-3}\gamma_3$, not the full class $\gamma_3$ when $n \ge 4$). Finally, we delimit the $4$-component truncated kernel negativity condition $1 < K < 3s$ ($s > 1/3$) and explain why vanishing of skyscraper sheaves in the first four components obstructs direct higher-dimensional Bridgeland stability when $n \ge 4$.

**Strict Scope and Verification Split.** We do not prove general Conjecture 4.7, do not claim full-category sufficiency for positive-rank objects or torsion sheaves transverse to exceptional divisors, and do not claim that an absence of matches in public literature searches proves absolute priority. All finite exact rational, Chow/HRR, multivariate polynomial, and staggered-mesh identities are independently certified by the offline standard-library verifier [`verify_bayer_macri_conj47_exceptional_bg.py`](verify_bayer_macri_conj47_exceptional_bg.py), whereas tilt stability, wall-chamber finiteness, Koseki's restriction theorem, and sheaf-cohomological arguments rest strictly on the algebraic-geometric proofs below.

---

## 1. Setup, Hierarchy of Results, Blowup Geometry, and All-Dimensional Tilt Dictionary

### 1.1 Target Problem and Explicit Separation of Contributions

Let $(X, H)$ be a smooth connected complex projective polarized variety of dimension $n \ge 3$ with $H$ an integral ample divisor. Following Bayer–Macrì ([BM22], §§4.1–4.2, eq. (4.1) and Definition 4.5), fix a rational $B$-field $B \in \mathrm{NS}(X)_{\mathbb{Q}}$, a codimension-$2$ numerical class $\Gamma \in \mathrm{CH}^2_{\mathrm{num}}(X)_{\mathbb{Q}}$ satisfying the $H$-orthogonality condition $H^{n-2}\Gamma = 0$, and a codimension-$3$ class $\gamma_3 \in \mathrm{CH}^3_{\mathrm{num}}(X)_{\mathbb{Q}}$. Setting $\gamma = e^{-B}(1, 0, -\Gamma, \gamma_3, \dots)$ and $v_j(F) := H^{n-j}(e^{-B}\operatorname{ch}(F))_j$, the truncated $\gamma$-twisted Chern vector $v^\gamma(F) = (r, d, p, z^\gamma)$ has first three components $(r, d, p) := (v_0, v_1, v_2)$ independent of $(\Gamma, \gamma_3)$, while
$$z^\gamma := v_3^\gamma(F) = v_3(F) - H^{n-3}\Gamma\big(\operatorname{ch}_1(F) - \operatorname{rk}(F) B\big) + \operatorname{rk}(F)\, H^{n-3}\gamma_3. \tag{1.1}$$
Parametrizing the upper parabolic domain $A > \beta^2/2$ in ICM coordinates by $A := \beta^2/2 + t$ ($t > 0$), the third-order BG quadratic form and Bogomolov discriminant are
$$Q_{A, \beta}(r, d, p, z) := A(d^2 - 2 r p) + \beta(3 r z - d p) + (2 p^2 - 3 d z), \qquad \Delta := d^2 - 2 r p. \tag{1.2}$$
When $\operatorname{rk}(F) = 0$, $\gamma_3$ does not enter $v_3^\gamma(F)$. Definition 4.5 of [BM22] requires $Q_{A, \beta}(v^\gamma(F)) \ge 0$ for all tilt-semistable objects $F \in \mathrm{Coh}^\gamma_{H, \beta}(X)$ at $(A, \beta)$, and Conjecture 4.7 asks for the existence of a class $\gamma$ and an upper semicontinuous function $f \colon \mathbb{R} \to \mathbb{R}$ such that this holds for all $A > \max(\beta^2/2, f(\beta))$. Note that [BM22, Theorem 4.6] establishes in dimension $3$ that the BG inequality at a point implies existence of a Bridgeland stability condition (not the converse), and equation (4.2) of [BM22] is the discriminant inequality rather than the double-tilt central charge.

The following table separates our results by originality and logical scope:

| Layer | Result | Scope & Hypotheses | Role in Paper |
|---|---|---|---|
| **I (Core Original)** | **Theorem 3.2** (§3) | $X = \mathrm{Bl}_{p_1, \dots, p_k}\mathbb{P}^n$ ($n \ge 3, k \ge 1$), $H = a h - \sum E_i$ ($a > k$), $B_0 + V(\frac{1}{2} - b_i) \in \mathbb{Z}$ | Exact pointwise necessary & sufficient BG envelope $t \ge L_{B,g}(\beta)$ on **all** ambient tilt-semistable objects with set-theoretic support in $\bigcup E_i$ (thick support, arbitrary rank, attained at every point) |
| **I (Core Original)** | **Corollaries 4.1–4.3** (§4) | Same blowup family; fixed $B$ or untwisted or staggered $b_i = (i-1)/k$ ($k \ge 2, a = 3k, \Gamma = 0$) | Exact $\Gamma$-restoration cone $g_i \ge 1/24$ with explicit $\Gamma(g)$; all-dimension untwisted counterexamples; full-category everywhere-positive lift $\inf_\beta(f(\beta) - \beta^2/2) \ge (1 - k^{-2})/8 > 0$ for fixed $\Gamma = 0$ |
| **II (Existing Machinery + Direct Proof)** | **Proposition 2.1** (§2) | Same blowup family under $B_0 + V(\frac{1}{2} - b_i) \in \mathbb{Z}$ | All-half-plane semistability of $T_{i, m}$: 1-step corollary of central-ray lattice + [LLPZ26, Lemma 2.8] (with self-contained rank-untruncated all-integer proof & non-integrality radius $D \le \frac{1}{4V^2 R^2}$ for $R \neq 0$) |
| **II (Existing Machinery + Verification)** | **Proposition 5.3** (§5) | Any smooth connected complex projective $(X, H)$ ($n \ge 3$), $B = 0$ or $B \in \mathbb{Q}H$, any $H$-orthogonal $\Gamma$ | Full-category necessary vanishing of the numerical pairing $H^{n-3}\gamma_3 = 0$ (applying structure-sheaf stability from [BM22, Remark 4.8] with self-contained proof; does not assert $\gamma_3 = 0$ when $n \ge 4$) |
| **II (Structural & Boundary)** | **Propositions 5.1–5.2, Remark 5.4** (§5) | Any smooth connected complex projective $(X, H)$ ($n \ge 3$) | Exact orthogonal linear variation, parallel $H$-shift covariance, common-slope $Q/d$ additivity & $\Delta$-variance monotonicity, and $4$-component kernel boundary $1 < K < 3s$ with $n \ge 4$ skyscraper obstruction |
| **Open Core** | Full Conjecture 4.7 | Positive-rank objects, transverse torsion sheaves, arbitrary polarizations, full-category $\Gamma_*$ | Explicitly **not** claimed or resolved here |

---

### 1.2 Blowup Intersection Ring and Dimension-Free HRR Calibration

Let $X = \mathrm{Bl}_{p_1, \dots, p_k} \mathbb{P}^n_{\mathbb{C}}$ be the blowup of $\mathbb{P}^n_{\mathbb{C}}$ at $k \ge 1$ distinct points ($n \ge 3$), with hyperplane pullback $h$ and exceptional divisors $E_i \cong \mathbb{P}^{n-1}$ of classes $e_i := [E_i]$ and regular closed immersions $i_i \colon E_i \hookrightarrow X$. Set $L := c_1(\mathcal{O}_{\mathbb{P}^{n-1}}(1))$, so $e_i|_{E_i} = -L$ and $\mathcal{N}_{E_i/X} \cong \mathcal{O}_{E_i}(-1)$.

**Lemma 1.1 (Very ample polarization, Chow ring, and exact Euler characteristic).**
1. *For every integer $a > k$, the divisor $H := a h - \sum_{i=1}^k E_i$ is very ample (in particular, ample) on $X$, with no general-position assumption on $\{p_1, \dots, p_k\}$.*
2. *The integral Chow ring $A^*(X)$ is generated by $h, e_1, \dots, e_k$ with exact complete relations*
   $$h e_i = 0, \qquad e_i e_j = 0 \; (i \neq j), \qquad e_i^n = (-1)^{n-1} h^n, \qquad h^{n+1} = 0, \qquad \int_X h^n = 1.$$
   *In particular, $V := H^n = a^n - k$, and for all $1 \le j \le n$ and $1 \le i \le k$, $H^{n-j} e_i^j = (-1)^{j-1}$ (specifically $H^{n-1} e_i = 1$, $H^{n-2} e_i^2 = -1$, and $H^{n-3} e_i^3 = 1$).*
3. *For all integers $d, m_1, \dots, m_k \in \mathbb{Z}$ (using falling-factorial generalized binomial coefficients $\binom{x}{n} = \frac{1}{n!}\prod_{\ell=0}^{n-1}(x - \ell)$),*
   $$\chi\!\left(\mathcal{O}_X\!\left(d h - \sum_{i=1}^k m_i e_i\right)\right) = \binom{d + n}{n} - \sum_{i=1}^k \binom{m_i + n - 1}{n}.$$

*Proof.*
For (1), each linear system $|h - e_i|$ defines the linear projection $\pi_i \colon \mathbb{P}^n \dashrightarrow \mathbb{P}^{n-1}$ from $p_i$. Each center $p_i$ admits a Zariski open neighborhood $U_i := \mathbb{P}^n \setminus \{p_j : j \neq i\}$ excluding all other centers $p_j$ ($j \neq i$). On $U_i$, only the $i$-th projection $\pi_i$ has a base point (at $p_i$, where the closure of its graph is the blowup of $U_i$ at $p_i$), while all other projections $\pi_j$ ($j \neq i$) are morphisms; on every overlap $U_i \cap U_j$ ($i \neq j$), all projections are morphisms (and away from $\{p_1, \dots, p_k\}$ the graph is isomorphic to $\mathbb{P}^n \setminus \{p_1, \dots, p_k\}$). Hence these local closed-embedding blowup models glue globally into a closed immersion $X \hookrightarrow \mathbb{P}^n \times (\mathbb{P}^{n-1})^k$. Writing $H = (a - k) h + \sum_{i=1}^k (h - e_i)$ exhibits $H$ as the restriction along this closed immersion of the very ample line bundle of strictly positive multidegree $(a - k, 1, \dots, 1)$ on $\mathbb{P}^n \times (\mathbb{P}^{n-1})^k$; therefore $H$ is very ample (hence ample).

For (2), $h|_{E_i} = 0$, distinct exceptional divisors are disjoint, and $e_i|_{E_i} = -L$ yields $\int_X e_i^n = \int_{E_i} (-L)^{n-1} = (-1)^{n-1}$. By the standard blowup formula for Chow groups at smooth points, in each codimension $1 \le j < n$ the free $\mathbb{Z}$-basis of $A^j(X)$ consists of $h^j$ and $i_{i*} L^{j-1} = (-1)^{j-1} e_i^j$ ($1 \le i \le k$), while $A^n(X) = \mathbb{Z} h^n$. The stated relations reduce every monomial uniquely to this free basis, confirming completeness. Since $H|_{E_i} = L$, we obtain $\int_X H^{n-j} e_i^j = \int_{E_i} L^{n-j} (-L)^{j-1} = (-1)^{j-1}$ for every $1 \le j \le n$ (and $H^n = a^n h^n + (-1)^n \sum_{i=1}^k e_i^n = a^n - k$).

For (3), when all $m_i = 0$, $R\pi_*\mathcal{O}_X = \mathcal{O}_{\mathbb{P}^n}$ and the projection formula give $\chi(\mathcal{O}_X(d h)) = \binom{d + n}{n}$. Increasing $m_i \mapsto m_i + 1$ sits in the short exact sequence
$$0 \longrightarrow \mathcal{O}_X(D - E_i) \longrightarrow \mathcal{O}_X(D) \longrightarrow \mathcal{O}_{E_i}(m_i) \longrightarrow 0$$
(as $\mathcal{O}_X(-m_i E_i)|_{E_i} \cong \mathcal{O}_{E_i}(m_i)$), whose quotient has Euler characteristic $\binom{m_i + n - 1}{n - 1}$. Signed Pascal telescoping determines all positive and negative integer values uniquely. Independently, setting $T(x) := x/(1 - e^{-x})$, restricting away from the centers and along the normal sequence $0 \to T_{E_i} \to T_X|_{E_i} \to \mathcal{O}_{E_i}(-1) \to 0$ shows that for $0 < j < n$, $\operatorname{td}_j(X)$ has $h^j$-coefficient $[x^j] T(x)^{n+1}$ and $e_i^j$-coefficient $(-1)^j [x^j]\big(T(x)^n \frac{x}{e^x - 1}\big)$, while the top-degree class is fixed globally by $\int_X \operatorname{td}_n(X) = \chi(\mathcal{O}_X) = 1$ (not by summing indistinguishable top classes). Integrating $\operatorname{ch}(\mathcal{O}_X(D))\operatorname{td}(X)$ via Hirzebruch–Riemann–Roch reproduces (3). $\square$

---

### 1.3 All-Dimensional Tilt Foundation and Exact ICM–LLPZ Coordinate Dictionary

Classic foundational results on tilt stability — namely Bayer–Macrì–Toda ([BMT14], Thm. 7.3.1, Cor. 7.3.2), Bayer–Macrì–Stellari ([BMS16], Thm. 3.5), and Macrì–Schmidt ([MS17], §§6, 9) — are stated in dimension $3$ (or surfaces for §§6), while Koseki ([Kos20], Thm. 2.2, §3) treats $n \ge 2$ along parallel slices $\beta H$, and Bayer–Macrì ([BM22], §4.2) assumes nonzero rank for convenience when detailing walls. Because our theorems operate in **arbitrary dimension $n \ge 3$**, with **non-parallel real/rational $B$-fields**, and on **rank-$0$ classes**, we explicitly invoke two all-dimensional foundations:

1. **Liu–Mao ([LM26], §7.1, Theorems 9.8–9.9, Lemma 9.12)**: On any smooth complex projective $n$-fold ($n \ge 2$), the classical Bogomolov inequality combined with the Hodge index theorem yields the standard BG function $x^2/2$ (expanding the classical discriminant plus a nonnegative primitive divisor term), and $H$-orthogonality of $\Gamma$ leaves $v_{\le 2}$ unchanged. **Theorem 9.9(b)** explicitly describes the wall-and-chamber structure for **rank-$0$ classes** ($v_0 = 0, v_1 \neq 0$) as nested parallel walls, and **Lemma 9.12** establishes large-volume tilt stability for positive-rank torsion-free slope-stable sheaves.
2. **Li–Liu–Perry–Zhao ([LLPZ26], §2.2, Proposition 2.7(a,b) and Lemma 2.8)**: On any smooth complex projective $n$-fold ($n \ge 3$) with ample polarization $H$ and **any fixed real divisor class** $B \in \mathrm{NS}(X)_{\mathbb{R}}$, in characteristic zero (where the positive-characteristic correction $\varepsilon = 0$), the weak stability conditions parametrized by $(\alpha, \beta) \in \mathbb{R}_{>0} \times \mathbb{R}$ vary continuously, satisfy the tilt discriminant inequality $\Delta \ge 0$ for all tilt-semistable objects, have **locally finite actual walls** (**Proposition 2.7(a,b)**), and propagate tilt semistability along semicircles (**Lemma 2.8**).

**Exact Coordinate Dictionary (ICM vs. LLPZ).** To translate directly between [LLPZ26, §2.2] and the ICM coordinates of [BM22, §4.1]:
- Take the fixed real class of [LLPZ26, §2.2] to be the **divisor class $B \in \mathrm{NS}(X)_{\mathbb{R}}$ itself** (not the scalar pairing $B_0 = H^{n-1}B$).
- At parameter $\beta \in \mathbb{R}$, the effective twisted Chern character in [LLPZ26] is $\operatorname{ch}^{B + \beta H}(E) = e^{-\beta H} e^{-B}\operatorname{ch}(E)$, whose first three $H$-pairings are
  $$v_0^{(B+\beta H)} = r, \qquad v_1^{(B+\beta H)} = d - \beta r, \qquad v_2^{(B+\beta H)} = p - \beta d + \tfrac{1}{2}\beta^2 r.$$
- Height parameters correspond via $\alpha^2 = 2t > 0$, i.e., $A = \frac{1}{2}\beta^2 + t = \frac{1}{2}(\beta^2 + \alpha^2)$.
- The [LLPZ26] tilt slope $\nu^{\mathrm{LLPZ}}_{\alpha, \beta}(E) := \frac{v_2^{(B+\beta H)} - \frac{\alpha^2}{2} r}{v_1^{(B+\beta H)}}$ differs from the ICM tilt slope $\nu_{A, \beta}(E) := \frac{p - A r}{d - \beta r}$ by the exact shift $-\beta$:
  $$\nu^{\mathrm{LLPZ}}_{\alpha, \beta}(E) = \frac{(p - \beta d + \frac{1}{2}\beta^2 r) - t r}{d - \beta r} = \frac{p - (\frac{1}{2}\beta^2 + t) r}{d - \beta r} - \beta = \nu_{A, \beta}(E) - \beta, \tag{1.3}$$
  so both conventions define identical tilt hearts, identical semistable objects, and identical actual walls at every $(\beta, t) \in \mathbb{R} \times \mathbb{R}_{>0}$.
- The Bogomolov discriminant is invariant under parallel translation $B \mapsto B + \beta H$:
  $$\Delta\big(e^{-(B+\beta H)}\operatorname{ch}(E)\big) = (d - \beta r)^2 - 2 r\big(p - \beta d + \tfrac{1}{2}\beta^2 r\big) = d^2 - 2 r p = \Delta\big(e^{-B}\operatorname{ch}(E)\big) \ge 0. \tag{1.4}$$

We emphasize that this input uses only second-order tilt stability (not the third-order BMT conjecture) and requires neither Picard rank $1$, nef tangent bundle, nor pre-existing full Bridgeland stability conditions.

---

## 2. All-Half-Plane Tilt Semistability of Exceptional Line Bundles

**Proposition 2.1 (All-half-plane semistability of $T_{i, m}$).**
*In the blowup setting of Section 1.2, fix an index $i \in \{1, \dots, k\}$ and assume the phase integrality condition $B_0 + V(\frac{1}{2} - b_i) \in \mathbb{Z}$. Then for every integer $m \in \mathbb{Z}$, the pushforward $T_{i, m} := i_{i*}\mathcal{O}_{E_i}(m)$ is ambient tilt-semistable in $\mathrm{Coh}^\gamma_{H, \beta}(X)$ at **every** $(\beta, t) \in \mathbb{R} \times \mathbb{R}_{>0}$.*

*(Classification note: Once central-ray semistability is proved in Step 1, all-half-plane stability follows in one step from existing semicircular propagation [LLPZ26, Lemma 2.8] as shown in Step 2A; Step 2B supplies a self-contained direct all-integer proof without rank truncation and records the non-integrality radius bound.)*

*Proof.* From the divisor exact sequence $0 \to \mathcal{O}_X(-(m+1)E_i) \to \mathcal{O}_X(-m E_i) \to T_{i, m} \to 0$, the untwisted Chern character is $e^{-m e_i} - e^{-(m+1)e_i} = e_i - (m + \frac{1}{2}) e_i^2 + \frac{(m+1)^3 - m^3}{6} e_i^3 + \cdots$. Using $H^{n-1} e_i = 1$, $H^{n-2} e_i^2 = -1$, and $H^{n-2} B e_i = \int_{E_i} L^{n-2} (b_i L) = b_i$, twisting by $e^{-B}$ yields $(r, d, p)(T_{i, m}) = (0, 1, S)$, where
$$S := m + \frac{1}{2} - b_i.$$

**Step 1 (Semistability along the central vertical ray $\beta = S$, $t > 0$).**
At $\beta = S$, the imaginary part of the weak central charge of any object $E \in \mathrm{Coh}^\gamma_{H, S}(X)$ is
$$\operatorname{Im} Z_{A, S}(E) = v_1(E) - S v_0(E) = H^{n-1}\operatorname{ch}_1(E) - \operatorname{rk}(E)\cdot \big(B_0 + V S\big).$$
Since $B_0 + V S = B_0 + V(\frac{1}{2} - b_i) + m V \in \mathbb{Z}$ and both $H^{n-1}\operatorname{ch}_1(E)$ and $\operatorname{rk}(E)$ are integers, every object in $\mathrm{Coh}^\gamma_{H, S}(X)$ has **nonnegative integer** imaginary part, and $\operatorname{Im} Z_{A, S}(T_{i, m}) = 1$.

Let $0 \to K \to T_{i, m} \to Q \to 0$ be a short exact sequence in $\mathrm{Coh}^\gamma_{H, S}(X)$ with $K \neq 0$.
- *Case $\operatorname{Im} Z_{A, S}(K) = 0$:* From the long exact sequence in $\mathrm{Coh}(X)$, since $T_{i, m}$ is a sheaf ($\mathcal{H}^{-1}(T_{i, m}) = 0$), we obtain $\mathcal{H}^{-1}(K) = 0$, so $K \in \mathcal{T}_S$ is a coherent sheaf. Any positive-rank HN factor of a sheaf in $\mathcal{T}_S$ has slope strictly greater than $S$ (hence strictly positive imaginary part), and any codimension-$1$ torsion part has strictly positive $H^{n-1}\operatorname{ch}_1$. Thus $\operatorname{Im} Z_{A, S}(K) = 0$ forces $\operatorname{codim}\operatorname{Supp}(K) \ge 2$. Since $T_{i, m}$ is pure of codimension $1$, $\operatorname{Hom}(K, T_{i, m}) = 0$, contradiction.
- *Case $\operatorname{Im} Z_{A, S}(K) > 0$:* Since $\operatorname{Im} Z_{A, S}(K) + \operatorname{Im} Z_{A, S}(Q) = 1$ with both summands nonnegative integers, necessarily $\operatorname{Im} Z_{A, S}(Q) = 0$. Under the weak-stability convention $\nu_{A, S}(Q) = +\infty$, $K$ cannot destabilize $T_{i, m}$.

Hence $T_{i, m}$ is tilt-semistable at $(\beta, t) = (S, t)$ for all $t > 0$.

**Step 2A (One-step propagation via existing semicircular machinery).**
Given any target point $(\beta, t) \in \mathbb{R} \times \mathbb{R}_{>0}$, pass to the [LLPZ26, §2.2] coordinates of Section 1.3 with $\alpha := \sqrt{2t} > 0$, and define $\alpha_0 := \sqrt{\alpha^2 + (\beta - S)^2} > 0$ (corresponding to $t_0 := t + \frac{1}{2}(\beta - S)^2 > 0$). By Step 1, $T_{i, m}$ is tilt-semistable at $(\alpha_0, S)$, and by (1.3) its [LLPZ26] tilt slope there is $\nu^{\mathrm{LLPZ}}_{\alpha_0, S}(T_{i, m}) = S - S = 0$. Applying [LLPZ26, Lemma 2.8] propagates tilt semistability along the semicircle $\alpha_0^2 = \alpha^2 + (\beta - S)^2$ directly to the target point $(\alpha, \beta)$. (Notice also that for different integers $m$, tensoring by $\mathcal{O}_X(mH)$ restricts on $E_i$ to $\mathcal{O}_{E_i}(m)$ and shifts $\beta$ by $m$.)

**Step 2B (Self-contained direct all-integer wall elimination without rank truncation).**
For completeness — and to exhibit the exact arithmetic role of the phase integrality condition — we also give a direct proof. By the all-dimensional locally finite wall-and-chamber structure of [LM26, Theorems 9.8–9.9] (specifically **Theorem 9.9(b)** for rank-$0$ classes with $v_0 = 0, v_1 \neq 0$) and [LLPZ26, Proposition 2.7(a,b)], if $T_{i, m}$ were unstable at some $(\beta_1, t_1)$, moving along a compact horizontal segment from $(S, t_1)$ to $(\beta_1, t_1)$ in the half-plane $t > 0$ would cross an actual wall at some $(\beta, t)$ ($t > 0$) with a destabilizing short exact sequence $0 \to F_1 \to T_{i, m} \to F_2 \to 0$ in $\mathrm{Coh}^\gamma_{H, \beta}(X)$ where $F_1, F_2$ are tilt-semistable of the same finite slope as $T_{i, m}$.

First, a factor with zero imaginary part cannot participate in a parameter-dependent finite-slope wall: if $d - \beta r = 0$ and the real part vanishes ($p - A r = 0$), then $\Delta = d^2 - 2 r p = (\beta^2 - 2A) r^2 = -2 t r^2 \ge 0$ forces $r = d = p = 0$ (while $d - \beta r = 0, p - A r \neq 0$ has slope $+\infty \neq S$). Hence both $F_1$ and $F_2$ have strictly positive imaginary parts summing to $1$.

Write $(r, d, p)$ for the first three components of $v(F_1)$, with $r = V R$ ($R \in \mathbb{Z}$) and $d = H^{n-1}\operatorname{ch}_1(F_1) - B_0 R$. Equality of finite tilt slopes $\frac{p - A r}{d - \beta r} = S$ gives
$$p = S d + (A - S \beta) r.$$
Set $x := d - S r$ and $D := (\beta - S)^2 + 2t > (\beta - S)^2$ (note that $D = \alpha^2 + (\beta - S)^2 = \alpha_0^2$ is the squared radius of the semicircle in Step 2A). Using $A = \beta^2/2 + t$, direct expansion gives the discriminants of $F_1$ and $F_2$ (which has rank $-r$):
$$\Delta(F_1) = d^2 - 2 r \big(S d + (\tfrac{1}{2}\beta^2 + t - S \beta) r\big) = x^2 - D r^2, \qquad \Delta(F_2) = (1 - d)^2 - 2(-r)(S - p) = (1 - x)^2 - D r^2.$$
By the all-dimensional tilt discriminant inequality ([LLPZ26, Prop. 2.7(a)] and [LM26, Thm. 9.8], translated via (1.4)), $\Delta(F_1) \ge 0$ and $\Delta(F_2) \ge 0$, so $|x| \ge \sqrt{D}\,|r|$ and $|1 - x| \ge \sqrt{D}\,|r|$. Positivity of both imaginary parts reads
$$0 < d - \beta r = x + (S - \beta) r < 1.$$
If $r \neq 0$, then since $\sqrt{D} > |S - \beta|$:
- $x \le 0$ implies $x \le -\sqrt{D}\,|r| < -|S - \beta|\,|r| \le -(S - \beta) r$, contradicting $x + (S - \beta) r > 0$;
- $1 - x \le 0$ implies $x - 1 \ge \sqrt{D}\,|r| > |S - \beta|\,|r| \ge -(S - \beta) r$, contradicting $x + (S - \beta) r < 1$.

If $r = 0$, the imaginary-part inequalities directly read $0 < x < 1$. Thus in **both** cases $r \neq 0$ and $r = 0$, we are forced into $0 < x < 1$. Yet
$$x = d - S r = H^{n-1}\operatorname{ch}_1(F_1) - \big(B_0 + V S\big) R \in \mathbb{Z},$$
contradiction!

*Remark on removing phase integrality.* Without the hypothesis $B_0 + V(\frac{1}{2} - b_i) \in \mathbb{Z}$, the inequalities $|x| \ge \sqrt{D}\,|r|$ and $|1 - x| \ge \sqrt{D}\,|r|$ with $0 < x < 1$ imply $2\sqrt{D}\,|r| \le 1$. For any destabilizing factor of **nonzero rank $R \neq 0$** (so $r = V R \neq 0$), this yields the explicit wall-radius bound $D \le \frac{1}{4 V^2 R^2}$ (matching classical rank-$0$ radius bounds, and indeed for odd $V$ the half-integer $x = 1/2$ with $R = 1$ retains a strictly positive admissible radius $D = 1/(4 V^2)$). The case $R = 0$ is handled separately as a wall-free parallel rank-$0$ class ($p = S d$ imposes no $(\beta, t)$-dependent semicircle wall). $\square$

---

## 3. Projective Second-Order Bound, Thick-Support Reduction, and the Exact Pointwise BG Envelope

**Lemma 3.1 (Uniform second-order bound on $\mathbb{P}^\ell$, $\ell \ge 2$, via Koseki's restriction lemma).**
*Let $G$ be a slope-semistable torsion-free sheaf on $\mathbb{P}^\ell_{\mathbb{C}}$ ($\ell \ge 2$) with $\operatorname{ch}_0(G) = R > 0$, $\operatorname{ch}_1(G) = c L$, and $\operatorname{ch}_2(G) = z L^2$ (with $L = c_1(\mathcal{O}_{\mathbb{P}^\ell}(1))$). Set $\mu := c/R$ and $u := \mu - \lfloor \mu \rfloor \in [0, 1)$. Then*
$$\delta(G) := \frac{\mu^2}{2} - \frac{z}{R} \;\ge\; \frac{u(1 - u)}{2}.$$

*(Note: This is not claimed to be the sharp Le Potier curve on $\mathbb{P}^\ell$, only a uniform dimension-independent quadratic bound strong enough to yield sharp third-order BG control on exceptional divisors.)*

*Proof.* Tensoring by $\mathcal{O}_{\mathbb{P}^\ell}(-\lfloor \mu \rfloor)$ leaves $\delta(G)$ invariant and reduces to $0 \le \mu < 1$. For $\mu = 0$, the classical Bogomolov inequality gives $\delta(G) \ge 0$. Assume $0 < \mu < 1$; the desired bound is equivalent to $z/R \le F(\mu)$, where $F(u) := u^2 - \frac{1}{2} u$.

*Base case $\ell = 2$:* Since $G(-1)$ is slope-semistable of slope $\mu - 1 \in (-1, 0)$, slope vanishing yields $H^0(\mathbb{P}^2, G(-1)) = 0$, and Serre duality yields $H^2(\mathbb{P}^2, G(-1)) \cong \operatorname{Hom}(G(-1), \mathcal{O}_{\mathbb{P}^2}(-3))^\vee = 0$ (as $\mu - 1 > -3$). Therefore $\chi(G(-1)) \le 0$. By Hirzebruch–Riemann–Roch on $\mathbb{P}^2$,
$$\frac{\chi(G(-1))}{R} = \frac{z}{R} + \frac{\mu}{2} \le 0 \implies \frac{z}{R} \le -\frac{\mu}{2} < \mu^2 - \frac{\mu}{2} = F(\mu).$$

*Inductive step $\ell \ge 3$:* We verify all hypotheses of Koseki's counterexample restriction lemma ([Kos20], Definition 3.2, Lemmas 3.1 and 3.3, on the smooth projective variety $\mathbb{P}^\ell_{\mathbb{C}}$ in characteristic zero with hyperplane normalization $L^\ell = 1$ and cutting degree $d = 1$):
1. *Endpoint values and convexity:* $F(0) = 0$, $F(1) = \frac{1}{2}$, and $F''(u) = 2 > 0$, so for every $u \in (0, 1)$ the graph of $F$ lies strictly below both chords joining $(u, F(u))$ to $(0, 0)$ and $(1, \frac{1}{2})$.
2. *Lower and upper sandwich bounds on $[0, 1]$:* Koseki's lower comparison bound $u^2 - \frac{d}{2} u = u^2 - \frac{1}{2} u = F(u)$ holds with **exact equality** throughout $[0, 1]$, and the upper Bogomolov comparison bound $F(u) \le \frac{1}{2} u^2$ holds since $\frac{1}{2} u^2 - F(u) = \frac{1}{2} u(1 - u) \ge 0$.

Now suppose for contradiction that some slope-semistable torsion-free sheaf on $\mathbb{P}^\ell$ with $0 < \mu < 1$ violates $z/R \le F(\mu)$. Taking a saturated Jordan–Hölder filtration into torsion-free slope-stable factors of the same slope $\mu$, weighted additivity of $z/R$ produces a torsion-free slope-stable counterexample $G_0$ with $\mu(G_0) = \mu \in (0, 1)$ and $z(G_0)/R(G_0) > F(\mu)$. Because $\beta = 0 < \mu(G_0)$, the positive-rank torsion-free slope-stable branch of the large-volume limit theorem (**Liu–Mao [LM26, Lemma 9.12]**) shows that $G_0$ is tilt-stable at $\beta = 0$ for sufficiently large volume $w \gg 0$ (no a priori reflexivity of $G_0$ is required).

Applying [Kos20, Lemma 3.3] — which selects a minimal-discriminant violating object among all admissible counterexamples — produces a **replacement reflexive counterexample sheaf $G_1$** on $\mathbb{P}^\ell$ (whose Chern vector need not equal that of $G_0$) with $\mu_1 := \mu(G_1) \in (0, 1)$ (endpoints are excluded because $F$ coincides with the classical Bogomolov bound $\frac{1}{2} u^2$ at $u \in \{0, 1\}$) and $\xi_1 := z(G_1)/R(G_1) > F(\mu_1)$, such that $G_1$ and $G_1(-H_{\mathrm{lin}})[1]$ are both tilt-stable of the same slope at Koseki's vertical parameter $\alpha_0 = \xi_1 - \mu_1^2 + \frac{1}{2}\mu_1 > 0$. By [Kos20, Lemma 3.1], for a general smooth hyperplane $H_{\mathrm{lin}} \cong \mathbb{P}^{\ell - 1}$ (whose local defining equation is a non-zerodivisor on the torsion-free sheaf $G_1$, so $\mathcal{T}or_1^{\mathcal{O}_{\mathbb{P}^\ell}}(G_1, \mathcal{O}_{H_{\mathrm{lin}}}) = 0$), the restriction $G_1|_{H_{\mathrm{lin}}}$ is a torsion-free slope-semistable sheaf on $\mathbb{P}^{\ell - 1}$ having the **same** numerical triple $(R, c, z)$ **as $G_1$** (via pullback of $L$). Thus $G_1|_{H_{\mathrm{lin}}}$ still strictly violates $z/R \le F(\mu)$ on $\mathbb{P}^{\ell - 1}$, contradicting the inductive hypothesis. $\square$

---

**Theorem 3.2 (Core Original Result — Exact pointwise third-order BG envelope on all exceptional-support objects).**
*In the setting of Section 1.2 ($X = \mathrm{Bl}_{p_1, \dots, p_k}\mathbb{P}^n_{\mathbb{C}}$, $n \ge 3$, $k \ge 1$, $H = a h - \sum_{i=1}^k E_i$, $a > k$), assume $B_0 + V(\frac{1}{2} - b_i) \in \mathbb{Z}$ for every $1 \le i \le k$. Define*
$$d_*(y) := \operatorname{dist}\!\left(y,\, \mathbb{Z} + \tfrac{1}{2}\right), \qquad L_{B, g}(\beta) := \max_{1 \le i \le k} \left(\frac{1}{8} - \frac{d_*(\beta + b_i)^2}{2} - 3 g_i\right).$$
*Then at every $(\beta, t) \in \mathbb{R} \times \mathbb{R}_{>0}$, the following two statements are equivalent:*
1. *$Q_{\beta^2/2 + t, \beta}\big(v^\gamma(F)\big) \ge 0$ for **every** ambient tilt-semistable object $F \in \mathrm{Coh}^\gamma_{H, \beta}(X)$ whose cohomological set-theoretic support $\bigcup_j \operatorname{Supp}(\mathcal{H}^j(F))$ is contained in $\bigcup_{i=1}^k E_i$;*
2. *$t \ge L_{B, g}(\beta)$.*

*Proof.*
**(2) $\implies$ (1).**

*(a) Reduction to pure codimension-$1$ sheaves supported on single components $E_i$.*
Let $F \in \mathrm{Coh}^\gamma_{H, \beta}(X)$ be tilt-semistable with $\operatorname{Supp}(\mathcal{H}^*(F)) \subseteq \bigcup_{i=1}^k E_i$. Because $\mathcal{H}^{-1}(F)$ is torsion-free and cannot be supported on a proper closed subset, $\mathcal{H}^{-1}(F) = 0$; hence $F$ is a coherent torsion sheaf. By Noetherianity and quasicompactness, $F$ is annihilated by $I^N = \prod_{i=1}^k I_{E_i}^N$ for some $N \ge 1$. Since the ideals $I_{E_1}^N, \dots, I_{E_k}^N$ are pairwise comaximal, the Chinese Remainder Theorem gives a canonical direct sum decomposition $F = \bigoplus_{i=1}^k F_i$ with $\operatorname{Supp}(F_i) \subseteq E_i$.

If $v_1(F) = 0$, then $F$ has no codimension-$1$ support, so $v_0(F) = v_1(F) = 0$ and $Q_{A, \beta}(v^\gamma(F)) = 2 v_2(F)^2 \ge 0$ (no claim of reduced support is needed when $v_1(F) = 0$). Assume henceforth that $v_1(F) > 0$, so $F$ has finite tilt slope $\nu(F) = v_2(F)/v_1(F)$. Any nonzero subsheaf $T \subset F$ of codimension $\ge 2$ sits in a short exact sequence $0 \to T \to F \to F/T \to 0$ of torsion sheaves, which remains exact in $\mathrm{Coh}^\gamma_{H, \beta}(X)$ and gives $\nu(T) = +\infty > \nu(F)$, contradicting tilt semistability of $F$. Thus $F$ is pure of codimension $1$, and every nonzero direct summand $F_i$ is pure of codimension $1$, ambient tilt-semistable, and shares the **same** finite tilt slope $\nu(F_i) = \nu(F)$ (otherwise a direct summand or its complementary projection would destabilize $F$).

*(b) Global thick-support reduction to reduced scheme-theoretic support $I_{E_i} M = 0$.*
Fix a nonzero summand $M := F_i$ (pure of codimension $1$ with set-theoretic support contained in $E_i$), and on the full subcategory of coherent sheaves set-theoretically supported on $E_i$ with $v_1 > 0$, define the slope $\eta(N) := v_2(N)/v_1(N)$ (in $e^{-B}$ coordinates). Because every short exact sequence of torsion sheaves is exact in $\mathrm{Coh}^\gamma_{H, \beta}(X)$, ambient tilt semistability of $M$ implies $\eta$-semistability of $M$ among sheaves supported on $E_i$.

Since $M$ is pure of codimension $1$ with $\operatorname{Supp}(M) \subseteq E_i$, its codimension-$1$ cycle class is $\operatorname{ch}_1(M) = R e_i$, where the positive integer $R > 0$ is initially the **length** of the finite-length module $M_{\eta_{E_i}}$ over the ambient discrete valuation ring $\mathcal{O}_{X, \eta_{E_i}}$ at the generic point $\eta_{E_i}$ of $E_i$ (at this stage $M$ is not yet known to be annihilated by $I_{E_i}$, so $R$ is not yet a rank on $E_i$). Tensoring by $\mathcal{O}_X(-E_i)$ is an exact autoequivalence of the subcategory of sheaves supported on $E_i$ (we do not require it to preserve the ambient tilt heart); for every pure codimension-$1$ sheaf $N$ supported on $E_i$ of generic length $R_N > 0$, multiplying $\operatorname{ch}(N)$ by $e^{-e_i} = 1 - e_i + \cdots$ shifts $(v_1, v_2)$ by
$$v_1(N(-E_i)) = v_1(N) = R_N, \qquad v_2(N(-E_i)) = v_2(N) - H^{n-2} e_i \cdot (R_N e_i) = v_2(N) + R_N$$
(using $H^{n-2} e_i^2 = -1$ and $H^{n-1} e_i = 1$), so $\eta(N(-E_i)) = \eta(N) + 1$ uniformly. Consequently $M(-E_i)$ is again $\eta$-semistable of slope $\eta(M) + 1$.

Consider the canonical multiplication morphism $\varphi \colon M(-E_i) \to M$ defined by the tautological section of $\mathcal{O}_X(E_i)$, and set $N := \operatorname{im}(\varphi) \subseteq M$. If $N \neq 0$, then purity of $M$ forces $v_1(N) > 0$. As a quotient of the $\eta$-semistable sheaf $M(-E_i)$ (if $\ker(\varphi) = 0$ then $\eta(N) = \eta(M(-E_i))$; otherwise $\ker(\varphi)$ is also pure of positive $v_1$ and weighted additivity yields the same bound), we have $\eta(N) \ge \eta(M(-E_i)) = \eta(M) + 1$; as a nonzero subsheaf of the $\eta$-semistable sheaf $M$, we have $\eta(N) \le \eta(M)$ — contradiction! Therefore $\varphi = 0$ identically, i.e., $I_{E_i} M = 0$ globally (not merely at the generic point). By the equivalence of sheaves annihilated by $I_{E_i}$ with coherent sheaves on the reduced divisor $E_i$, there exists a coherent sheaf $G$ on $E_i \cong \mathbb{P}^{n-1}$ such that $M = i_{i*} G$. Moreover $G$ is torsion-free on $E_i$ (any nonzero torsion subsheaf of $G$ would push forward to a nonzero subsheaf of $M$ of codimension $\ge 2$), and **now** the generic length $R$ coincides with the rank $\operatorname{rk}(G) > 0$ of $G$ on $E_i$.

*(Conceptual precedent note: The reduction from set-theoretic to reduced scheme-theoretic support driven by a negative normal bundle has an earlier conceptual precedent on local $\mathbb{P}^2$ with normal bundle $\mathcal{O}_{\mathbb{P}^2}(-3)$ in Bayer–Macrì [BM09, Lemma 3.1] and Bousseau [Bou19, Introduction]; here the same mechanism operates inside the ambient first-tilt heart on smooth multi-point blowups with $\mathcal{N}_{E_i/X} = \mathcal{O}_{E_i}(-1)$.)*

*(c) GRR normal form ($\star$), Lemma 3.1, and normalized $Q/d$ additivity.*
Let $(R, c, z)$ be the first three Chern character coefficients of $G$ on $E_i \cong \mathbb{P}^{n-1}$ in powers of $L$, with $\mu := c/R$. By Grothendieck–Riemann–Roch for the regular divisor embedding $i_i \colon E_i \hookrightarrow X$ with normal bundle $\mathcal{N}_{E_i/X} = \mathcal{O}_{E_i}(-1)$,
$$\operatorname{ch}(i_{i*} G) = i_{i*}\!\left(\frac{\operatorname{ch}(G)}{\operatorname{td}(\mathcal{O}_{E_i}(-1))}\right) = i_{i*}\!\left(\operatorname{ch}(G)\cdot \frac{e^L - 1}{L}\right) = i_{i*}\!\left(\operatorname{ch}(G)\big(1 + \tfrac{1}{2}L + \tfrac{1}{6}L^2 + \cdots\big)\right).$$
Multiplying by $e^{-B}|_{E_i} = e^{-b_i L}$, applying the $H$-pairings ($H^{n-1} e_i = 1$, $H^{n-2} i_{i*} L = -H^{n-2} e_i^2 = 1$, $H^{n-3} i_{i*} L^2 = H^{n-3} e_i^3 = 1$), and adding the $\Gamma$-correction $-H^{n-3}\Gamma \operatorname{ch}_1(i_{i*} G) = -R\, H^{n-3}\Gamma e_i = -R g_i$ gives $v^\gamma(i_{i*} G) = (0, d, p, z^\gamma)$ with
$$d = R, \qquad p = c + \left(\tfrac{1}{2} - b_i\right) R, \qquad z^\gamma = z + \left(\tfrac{1}{2} - b_i\right) c + \left(\tfrac{1}{6} - \tfrac{b_i}{2} + \tfrac{b_i^2}{2} - g_i\right) R.$$
In particular, $\eta(i_{i*} G) = \mu(G) + \frac{1}{2} - b_i$, so any slope-destabilizing subsheaf of $G$ pushes forward to an $\eta$-destabilizing subsheaf of $M$; thus $G$ is slope-semistable on $\mathbb{P}^{n-1}$. Writing $M_i := \mu + \frac{1}{2} - b_i$, we have $\frac{1}{2}M_i^2 - \frac{z^\gamma}{R} = \delta(G) - \frac{1}{24} + g_i$, and substituting $(0, d, p, z^\gamma)$ into $Q_{\beta^2/2 + t, \beta} = (\beta^2/2 + t) d^2 - \beta d p + 2 p^2 - 3 d z^\gamma$ yields the exact polynomial identity
$$R^{-2}\, Q_{\beta^2/2 + t, \beta}\big(v^\gamma(i_{i*} G)\big) = t + \frac{1}{2}\left(\beta + b_i - \mu - \tfrac{1}{2}\right)^2 + 3\delta(G) - \frac{1}{8} + 3 g_i. \tag{$\star$}$$
Write $\mu = j + u$ with $j \in \mathbb{Z}$ and $u \in [0, 1)$, and set $y := \beta + b_i - j - \frac{1}{2} \in \mathbb{R}$. For **every** real $y$ (not merely $y \in [0, 1]$), the squared distance from $\beta + b_i$ to $\mathbb{Z} + \frac{1}{2}$ is at most both $y^2$ and $(y - 1)^2$, hence at most their convex combination:
$$d_*(\beta + b_i)^2 \;\le\; \min\big(y^2, (y - 1)^2\big) \;\le\; (1 - u) y^2 + u(y - 1)^2 = (y - u)^2 + u(1 - u).$$
Combined with Lemma 3.1 ($3\delta(G) \ge \frac{3}{2} u(1 - u) \ge \frac{1}{2} u(1 - u)$), identity ($\star$) gives
$$R^{-2}\, Q_{\beta^2/2 + t, \beta}\big(v^\gamma(i_{i*} G)\big) \;\ge\; t + \frac{d_*(\beta + b_i)^2}{2} - \frac{1}{8} + 3 g_i \;\ge\; t - L_{B, g}(\beta) \;\ge\; 0.$$
Finally, for the direct sum $F = \bigoplus_{i} F_i$ of rank-$0$ summands sharing the same finite tilt slope $\eta = v_2(F_i)/v_1(F_i)$, substituting $v_2 = \eta v_1$ gives
$$\frac{Q_{A, \beta}(0, v_1, \eta v_1, v_3^\gamma)}{v_1} = (A - \beta \eta + 2\eta^2)\, v_1 - 3 v_3^\gamma,$$
which is linear in $(v_1, v_3^\gamma)$ and therefore additive over the direct summands. Note carefully that the **normalized** quantity $Q_{A, \beta}(v^\gamma(F))/v_1(F)$ — not $Q_{A, \beta}(v^\gamma(F))$ itself — is additive:
$$\frac{Q_{A, \beta}(v^\gamma(F))}{v_1(F)} = \sum_{F_i \neq 0} \frac{Q_{A, \beta}(v^\gamma(F_i))}{v_1(F_i)} \;\ge\; 0.$$
Multiplying by $v_1(F) = \sum_{F_i \neq 0} v_1(F_i) > 0$ yields $Q_{A, \beta}(v^\gamma(F)) \ge 0$.

**(1) $\implies$ (2).**
Pick an index $i \in \{1, \dots, k\}$ attaining the maximum in $L_{B, g}(\beta)$ and an integer $m \in \mathbb{Z}$ attaining $|\beta + b_i - m - \frac{1}{2}| = d_*(\beta + b_i)$ (any tie-breaking choice works). By Proposition 2.1, $T_{i, m} = i_{i*}\mathcal{O}_{E_i}(m)$ is an actual ambient tilt-semistable object at $(\beta, t)$ with $R = 1$ and $\delta(\mathcal{O}_{E_i}(m)) = 0$. Identity ($\star$) evaluates to
$$Q_{\beta^2/2 + t, \beta}\big(v^\gamma(T_{i, m})\big) = t - L_{B, g}(\beta),$$
which is nonnegative if and only if $t \ge L_{B, g}(\beta)$ (including when $L_{B, g}(\beta) \le 0$, where $t > 0$ automatically satisfies both (1) and (2)). $\square$

---

## 4. Three Sharp Corollaries: Exact $\Gamma$-Cone, All-Dimension Untwisted Counterexamples, and Staggered-$B$ Everywhere-Positive Lift

**Corollary 4.1 (Exact $\Gamma$-restoration cone on the exceptional-support class).**
*Under the hypotheses of Theorem 3.2 with fixed $B$, the critical parabola $t > 0$ holds for all exceptional-support ambient tilt-semistable objects at every $\beta \in \mathbb{R}$ if and only if*
$$g_i := H^{n-3}\Gamma e_i \;\ge\; \frac{1}{24} \qquad (\forall\, 1 \le i \le k).$$
*More generally, the sharpest nonnegative constant lift $c_{\min} := \inf \{c \ge 0 : c \ge L_{B, g}(\beta)\ \forall \beta \in \mathbb{R}\}$ equals $\max\!\big(0,\, \frac{1}{8} - 3\min_{1 \le i \le k} g_i\big)$. Every rational tuple $(g_1, \dots, g_k) \in \mathbb{Q}^k$ is realized by the explicit $H$-orthogonal codimension-$2$ class*
$$\Gamma(g) := \frac{\sum_{i=1}^k g_i}{a^{n-2}}\, h^2 + \sum_{i=1}^k g_i\, e_i^2.$$

*Proof.* Since $\min_{\beta \in \mathbb{R}} d_*(\beta + b_i) = 0$ (attained at $\beta = \frac{1}{2} - b_i$), we have $\sup_{\beta \in \mathbb{R}} L_{B, g}(\beta) = \frac{1}{8} - 3\min_i g_i$, which is $\le 0$ if and only if $g_i \ge 1/24$ for all $i$. By Lemma 1.1(2), $H^{n-2}\Gamma(g) = \frac{\sum g_i}{a^{n-2}} a^{n-2} + \sum g_i (-1) = 0$ and $H^{n-3}\Gamma(g) e_i = g_i H^{n-3} e_i^3 = g_i$. Setting $g_i = 1/24$ for all $i$ yields the componentwise minimal class $\Gamma_*$ (for instance, on $\mathrm{Bl}_p\mathbb{P}^4$ with $a = 3, V = 80$, $\Gamma_* = \frac{1}{216}h^2 + \frac{1}{24}e_1^2$ and $v(T_{1, 0}) = (0, 1, \frac{1}{2}, \frac{1}{6})$). Any choice of $\gamma_3$ leaves this rank-$0$ class unaffected. We emphasize that this cone is necessary and sufficient for the exceptional-support class and is not claimed sufficient for positive-rank objects. $\square$

**Corollary 4.2 (All-dimension untwisted counterexamples).**
*Set $B = \Gamma = \gamma_3 = 0$, and choose any integers $n \ge 3$, $k \ge 1$, and $a > k$ with $a \equiv k \pmod 2$ (so $V = a^n - k$ is even and $V/2 \in \mathbb{Z}$). Then $L_{0, 0}(\beta) = \frac{1}{2}\{\beta\}(1 - \{\beta\})$, and at $(\beta, t) = (\frac{1}{2}, \frac{1}{16})$ (i.e., $A = \frac{3}{16}$) every $T_{i, 0}$ is ambient tilt-semistable with $Q_{3/16, 1/2}(v(T_{i, 0})) = -\frac{1}{16} < 0$. Consequently, the untwisted critical parabola fails for the full category in every dimension $n \ge 3$, every blowup count $k \ge 1$, and infinitely many polarizations $a$. (This refutes the fixed untwisted parabola $A > \beta^2/2$, not Conjecture 4.7 where $\gamma$ and $f$ are free to vary.)* $\square$

**Corollary 4.3 (Staggered non-parallel rational $B$-field forcing an everywhere-positive full-category lift for fixed $\Gamma = 0$).**
*Fix $n \ge 3$ and $k \ge 2$. Set $a := 3k$, $b_i := (i - 1)/k$ ($1 \le i \le k$), and*
$$B := \frac{\sum_{i=1}^k b_i}{a^{n-1}}\, h - \sum_{i=1}^k b_i\, e_i, \qquad \gamma := e^{-B} \;\; (\Gamma = 0).$$
*Then $B$ is genuinely non-parallel to $H$, $B_0 = H^{n-1} B = 0$, $B|_{E_i} = b_i L$, and the phase integrality condition $B_0 + V(\frac{1}{2} - b_i) \in \mathbb{Z}$ holds for every $1 \le i \le k$. Moreover,*
$$\inf_{\beta \in \mathbb{R}} L_{B, 0}(\beta) = \frac{1 - k^{-2}}{8} \;>\; 0, \qquad \sup_{\beta \in \mathbb{R}} L_{B, 0}(\beta) = \frac{1}{8}.$$
*Consequently, for this fixed $\gamma = e^{-B}$ ($\Gamma = 0$), **every** candidate function $f \colon \mathbb{R} \to \mathbb{R}$ making Definition 4.5 hold on the full category for all $A > \max(\beta^2/2, f(\beta))$ must satisfy $f(\beta) \ge \beta^2/2 + L_{B, 0}(\beta)$ pointwise, and hence the everywhere-positive lift*
$$\inf_{\beta \in \mathbb{R}}\!\left(f(\beta) - \frac{\beta^2}{2}\right) \;\ge\; \frac{1 - k^{-2}}{8} \;>\; 0$$
*(e.g., $3/32$ for $k = 2$, whereas the synchronized $B = 0$ envelope vanishes at all $\beta \in \mathbb{Z}$).*

*Proof.* Because $h|_{E_i} = 0$ and $e_i|_{E_i} = -L$, we have $B|_{E_i} = b_i L$, which varies with $i$ whereas $H|_{E_i} = L$ is constant; hence $B \notin \mathbb{R} H$. By Lemma 1.1(2), $B_0 = H^{n-1} B = a^{n-1}\frac{\sum b_i}{a^{n-1}} - \sum b_i = 0$. The volume $V = (3k)^n - k = k\big(3^n k^{n-1} - 1\big)$ is divisible by $k$, and is also even for every $k \ge 1$ (if $k$ is even then $k$ is even; if $k$ is odd then $3^n k^{n-1} - 1$ is even). Thus $V/2 \in \mathbb{Z}$ and $V b_i = (i - 1)(V/k) \in \mathbb{Z}$, giving $B_0 + V(\frac{1}{2} - b_i) \in \mathbb{Z}$ for every $i$ (without needing $2k \mid V$).

Modulo $1$, the $k$ centers $\frac{1}{2} - b_i \pmod 1$ form a uniform mesh of spacing $1/k$ on $\mathbb{R}/\mathbb{Z}$. Each consecutive arc of length $1/k$ is covered from its endpoints with maximum nearest-node distance $\max_{\beta \in \mathbb{R}} \min_{1 \le i \le k} d_*(\beta + b_i) = \frac{1}{2k}$, attained at every arc midpoint. Substituting into $L_{B, 0}(\beta) = \frac{1}{8} - \frac{1}{2}\big(\min_i d_*(\beta + b_i)\big)^2$ yields $\inf_\beta L_{B, 0}(\beta) = \frac{1}{8} - \frac{1}{8 k^2} = \frac{1 - k^{-2}}{8}$ and $\sup_\beta L_{B, 0}(\beta) = \frac{1}{8}$.

Finally, if a full-category bound $f$ violated $f(\beta_0) \ge \beta_0^2/2 + L_{B, 0}(\beta_0)$ at some $\beta_0$, then since $L_{B, 0}(\beta_0) > 0$, choosing $A \in \big(\max(\beta_0^2/2, f(\beta_0)),\, \beta_0^2/2 + L_{B, 0}(\beta_0)\big)$ would yield $t = A - \beta_0^2/2 \in (0, L_{B, 0}(\beta_0))$, at which Theorem 3.2 produces an actual ambient tilt-semistable object $T_{i, m}$ with $Q_{A, \beta_0}(v^\gamma(T_{i, m})) < 0$, contradiction. *(Scope note: This is a necessary lower bound for the full category with fixed $\Gamma = 0$, sharp on the exceptional-support class; it is not claimed optimal on the full category, and allowing $\Gamma$ to vary with $g_i = 1/24$ restores $t > 0$ on the exceptional-support class.)* $\square$

---

## 5. General Smooth Projective $n$-Folds ($n \ge 3$): Orthogonal Variation, Wall Additivity, Universal Pairing Vanishing, and Kernel Boundaries

Throughout this section, let $(X, H)$ be an arbitrary smooth connected complex projective polarized variety of dimension $n \ge 3$ with $H$ integral ample.

**Proposition 5.1 (Exact linear variation under orthogonal $(\Gamma, \gamma_3)$ and parallel $H$-shift covariance).**
1. *For fixed $B \in \mathrm{NS}(X)_{\mathbb{Q}}$, any $H$-orthogonal $\Gamma$ ($H^{n-2}\Gamma = 0$), and any $\gamma_3$, write $v = (r, d, p, z)$ for the $(\Gamma = 0, \gamma_3 = 0)$ truncated vector, $\rho := \operatorname{rk}(F)$, $G := H^{n-3}\Gamma(\operatorname{ch}_1(F) - \rho B)$, and $\tau := H^{n-3}\gamma_3$. Then*
   $$\Delta^\gamma = \Delta, \qquad Q^\gamma_{A, \beta} - Q_{A, \beta} = 3(d - \beta r)(G - \rho\tau).$$
   *In particular, $(\Gamma, \gamma_3)$ leaves the first-tilt heart, tilt slopes, and actual tilting walls completely unchanged, and no $\Gamma\gamma_3$ cross-term enters the third-order truncation in any dimension $n \ge 3$.*
2. *Under a parallel shift $B \mapsto B + u H$ ($u \in \mathbb{R}$, keeping $\Gamma, \gamma_3$ fixed), the transformation $v_j^{(u)} := \sum_{\ell=0}^j \frac{(-u)^\ell}{\ell!} v_{j-\ell}$ sends $(D, M, N) := (d^2 - 2rp,\, 3rz - dp,\, 2p^2 - 3dz)$ to $(D,\, M + u D,\, N + u M + \frac{1}{2} u^2 D)$, whence*
   $$Q_{A, \beta}(v) = Q_{A - \beta u + u^2/2,\, \beta - u}\big(v^{(u)}\big)$$
   *identically (leaving $t = A - \beta^2/2$ invariant; if $f$ is an upper semicontinuous bound for $B$, then $f'(x) := f(x + u) - u x - u^2/2$ is the covariant upper semicontinuous bound for $B + u H$).*

*Proof.* By (1.1), $(\Gamma, \gamma_3)$ alters only $z \mapsto z - G + \rho\tau$, whose coefficient in $Q_{A, \beta}$ is $-3(d - \beta r)$, proving (1). Substituting $v^{(u)}$ into $(D, M, N)$ and evaluating $Q = A D + \beta M + N$ cancels all $u$-dependent terms identically, proving (2). $\square$

**Proposition 5.2 (Common-slope $Q/d$ additivity and discriminant-variance monotonicity).**
*Shifting to $\beta = 0$ with $t = A > 0$, let $w_i = (r_i, d_i, p_i, z_i)$ ($1 \le i \le s$) satisfy $d_i > 0$ and share a common finite tilt slope $\nu$, i.e., $p_i = t r_i + \nu d_i$. Set $v := \sum_{i=1}^s w_i = (r, d, p, z)$. For arbitrary $z_i$ (hence under any orthogonal $(\Gamma, \gamma_3)$ correction),*
$$\frac{Q_{t, 0}(v)}{d} = \sum_{i=1}^s \frac{Q_{t, 0}(w_i)}{d_i}, \qquad \frac{\Delta(v)}{d} - \sum_{i=1}^s \frac{\Delta(w_i)}{d_i} = 2t\left(\sum_{i=1}^s \frac{r_i^2}{d_i} - \frac{r^2}{d}\right) = 2t \sum_{i=1}^s d_i \left(\frac{r_i}{d_i} - \frac{r}{d}\right)^2 \ge 0,$$
*with equality in the variance identity if and only if all ratios $r_i / d_i$ coincide.*

*Proof.* Substituting $p = t r + \nu d$ gives $Q_{t, 0}/d = (t + 2\nu^2) d + 2 t \nu r - 3 z$ (linear in $(r, d, z)$, hence additive) and $\Delta/d = d - 2\nu r - 2 t r^2/d$, whose difference simplifies to the stated nonnegative variance sum (strictly requiring $t > 0$). $\square$

**Proposition 5.3 (Full-category necessary vanishing of the numerical pairing $H^{n-3}\gamma_3 = 0$).**
*Let $(X, H)$ be any smooth connected complex projective polarized variety of dimension $n \ge 3$ with $H$ integral ample, and assume $B = 0$ (or $B \in \mathbb{Q} H$). If there exists a finite real-valued function $f \colon \mathbb{R} \to \mathbb{R}$ such that Definition 4.5 of [BM22] holds for all $A > \max(\beta^2/2, f(\beta))$, then necessarily*
$$H^{n-3} \gamma_3 = 0,$$
*regardless of the choice of $H$-orthogonal codimension-$2$ class $\Gamma$.*

*(Attribution and scope note: Tilt semistability of $\mathcal{O}_X$ and $\mathcal{O}_X[1]$ is already recorded in Bayer–Macrì [BM22, Remark 4.8]; the proof below is included as a self-contained verification rather than a new structure-sheaf stability theorem. Moreover, the conclusion constrains only the numerical pairing $H^{n-3}\gamma_3 = 0$ — in dimension $n \ge 4$, it does not force vanishing of the full codimension-$3$ numerical class $\gamma_3$ — and no claim is made for arbitrary non-parallel $B$.)*

*Proof.* By Proposition 5.1(2), any parallel rational shift $B \in \mathbb{Q} H$ reduces to $B = 0$. Set $V := H^n \in \mathbb{Z}_{>0}$ and $\tau := H^{n-3}\gamma_3$. Since $\mu(\mathcal{O}_X) = 0$, under the standard tilt convention ($\mathcal{T}_\beta$ has HN slopes $> \beta$, $\mathcal{F}_\beta$ has HN slopes $\le \beta$), we have $\mathcal{O}_X \in \mathrm{Coh}^0_{H, -1/V}(X)$ and $\mathcal{O}_X[1] \in \mathrm{Coh}^0_{H, +1/V}(X)$.

At $\beta = \mp 1/V$, every object $E$ in the respective heart has imaginary part $H^{n-1}\operatorname{ch}_1(E) \pm \operatorname{rk}(E) \in \mathbb{Z}_{\ge 0}$, and both $\mathcal{O}_X$ (at $-1/V$) and $\mathcal{O}_X[1]$ (at $+1/V$) have imaginary part equal to $1$.
- *For $\mathcal{O}_X$ at $\beta = -1/V$:* Any nonzero subobject $C \hookrightarrow \mathcal{O}_X$ in the heart with $\operatorname{Im} Z(C) = 0$ has $\mathcal{H}^{-1}(C) = 0$ (since $\mathcal{O}_X$ is a sheaf), so $C \in \mathcal{T}_{-1/V}$ is a coherent sheaf of imaginary part $0$, forcing $\operatorname{codim}\operatorname{Supp}(C) \ge 2$, which admits no nonzero morphism to the torsion-free sheaf $\mathcal{O}_X$.
- *For $\mathcal{O}_X[1]$ at $\beta = +1/V$:* Any subobject $C \hookrightarrow \mathcal{O}_X[1]$ with $\operatorname{Im} Z(C) = 0$ fits into the canonical heart triangle $\mathcal{H}^{-1}(C)[1] \to C \to \mathcal{H}^0(C)$, in which both pieces have nonnegative — hence zero — imaginary part. If $F := \mathcal{H}^{-1}(C) \neq 0$, then $F \in \mathcal{F}_{+1/V}$ has all HN slopes $\le 1/V$ while its average slope equals $1/V$, forcing $F$ to be slope-semistable of slope $+1/V > 0$, whence $\operatorname{Hom}(F[1], \mathcal{O}_X[1]) = \operatorname{Hom}(F, \mathcal{O}_X) = 0$. Meanwhile, $T := \mathcal{H}^0(C) \in \mathcal{T}_{+1/V}$ has support of codimension $\ge 2$. Because $X$ is smooth, every local ring $\mathcal{O}_{X, x}$ is regular and hence Cohen–Macaulay, so the grade of the finite module $T_x$ equals the infimum of depths of $\mathcal{O}_{X, y}$ over $y \in \operatorname{Supp}(T_x)$ and is therefore $\ge 2$ (requiring no Cohen–Macaulay assumption on $T$ itself). Hence $\mathcal{E}xt^j_X(T, \mathcal{O}_X) = 0$ for $j = 0, 1$, and the local-to-global spectral sequence yields $\operatorname{Hom}(T, \mathcal{O}_X[1]) = \operatorname{Ext}^1_X(T, \mathcal{O}_X) = 0$. By the triangle $\operatorname{Hom}$-sequence, $\operatorname{Hom}(C, \mathcal{O}_X[1]) = 0$.

In both cases, any nonzero proper subobject must have positive integer imaginary part $\le 1$, hence equal to $1$, leaving a quotient of imaginary part $0$ and slope $+\infty$. Thus $\mathcal{O}_X$ (at $\beta = -1/V$) and $\mathcal{O}_X[1]$ (at $\beta = +1/V$) are tilt-semistable for **all** $t > 0$ (matching [BM22, Remark 4.8]).

Now $\operatorname{ch}(\mathcal{O}_X) = (1, 0, 0, 0)$ and $B = 0$ give $v^\gamma(\mathcal{O}_X) = (V, 0, 0, \tau)$ (the $\Gamma$-term vanishes identically), while $v^\gamma(\mathcal{O}_X[1]) = (-V, 0, 0, -\tau)$ leaves $Q$ unchanged. Because $f(-1/V)$ and $f(+1/V)$ are finite, choosing $A_- > \max(\frac{1}{2V^2}, f(-1/V))$ and $A_+ > \max(\frac{1}{2V^2}, f(+1/V))$ individually yields
$$Q_{A_-, -1/V}\big(v^\gamma(\mathcal{O}_X)\big) = -3\tau \;\ge\; 0, \qquad Q_{A_+, +1/V}\big(v^\gamma(\mathcal{O}_X[1])\big) = +3\tau \;\ge\; 0,$$
forcing $\tau = H^{n-3}\gamma_3 = 0$. $\square$

**Remark 5.4 (Truncated $4$-component support kernel threshold and higher-dimensional skyscraper obstruction).**
In shifted coordinates $\beta = 0$ with $t > 0$, consider the truncated central charge $Z(r, d, p, z) = (-z + s t d) + i(p - t r)$ on $\mathbb{R}^4$. On $\ker Z = \{p = t r,\; z = s t d\}$, the quadratic form $Q_{K t, 0}$ restricts to the exact diagonal form
$$Q_{K t, 0}(r, d, t r, s t d) = -2(K - 1) t^2 r^2 - (3 s - K) t d^2,$$
which is strictly negative definite on $\ker Z \setminus \{0\}$ if and only if $1 < K < 3 s$ (nonempty iff $s > 1/3$, independent of $\Gamma$), with explicit zero axes at $K = 1$ ($r$-axis) and $K = 3 s$ ($d$-axis). For actual first-tilt semistable objects satisfying $Q_{t, 0} \ge 0$ and $\Delta \ge 0$, $Q_{K t, 0} = Q_{t, 0} + (K - 1) t \Delta \ge 0$ holds for all $K \ge 1$. However:
1. Negative definiteness on $\ker Z$ is only a kernel condition, not a self-contained proof of double-tilt HN existence or the full support property (in dimension $3$, sufficiency relies on [BM22, Theorem 4.6]).
2. In dimension $n \ge 4$, skyscraper sheaves $\mathcal{O}_x$ have **all four** truncated components $(v_0, v_1, v_2, v_3^\gamma) = (0, 0, 0, 0)$ (under every twist or shift), so $Z(\mathcal{O}_x) = 0$. Whenever $\mathcal{O}_x$ or a shift lies in a double-tilt heart, this truncated $Z$ cannot define a Bridgeland stability function. Thus the $3$-dimensional threshold $s > 1/3$ does not by itself yield an exact Bridgeland stability domain in dimension $n \ge 4$ (recent higher-dimensional existence constructions use different methods not restricted to this $4$-component truncation).

---

## 6. Primary-Source Literature Comparison and Verification Architecture

### 6.1 Delimited Primary-Source Comparison

To document exact attribution and avoid overclaiming, the table below compares our results against the primary literature (checked against publicly available versions as of December 2026; **absence of a match in public literature searches does not constitute a proof of absolute priority**):

| Primary Source | Scope & Established Results | Precise Relationship to This Paper |
|---|---|---|
| **Bayer–Macrì** [BM22], §§4.1–4.2, Def. 4.5, Thm. 4.6, Conj. 4.7, Rem. 4.8 | Formulates $\gamma$-generalized BG for all $n \ge 3$ ($H^{n-2}\Gamma = 0$); proves 3D implication BG $\Rightarrow$ Bridgeland stability (not converse); Remark 4.8 records structure-sheaf stability | Target problem; §4.2 assumes nonzero rank for wall exposition (not invoked for our rank-$0$ walls); Remark 4.8 directly supplies the stability input to Proposition 5.3 |
| **Bayer–Macrì–Toda** [BMT14], Thm. 7.3.1, Cor. 7.3.2, Prop. 7.4.1; **Bayer–Macrì–Stellari** [BMS16], Thm. 3.5; **Macrì–Schmidt** [MS17], [MS20] | Foundational 3D double-tilting, discriminant inequality, and wall-chamber theory (and surface/3D exposition) | Printed theorems are 3-dimensional (or surface) and are **not** extrapolated verbatim to $n \ge 4$ or non-parallel $B$ here |
| **Liu–Mao** [LM26], §7.1, Thms. 9.8–9.9, Lemma 9.12 | All-dimensional tilt stability with BG function ($x^2/2$ via classical BG + Hodge index on smooth complex varieties); **Thm. 9.9(b)** explicitly treats rank-$0$ walls ($v_0 = 0, v_1 \neq 0$); **Lemma 9.12** proves large-volume tilt stability for positive-rank torsion-free slope-stable sheaves | Directly invoked as our all-dimensional rank-$0$ wall foundation (§1.3, Prop. 2.1) and large-volume input in Lemma 3.1 |
| **Li–Liu–Perry–Zhao** [LLPZ26], Thm. 1.1, Cor. 1.2, Thm. 1.3, §2.2 Prop. 2.7(a,b), Lemma 2.8 | **§2.2 Prop. 2.7(a,b) & Lemma 2.8**: smooth projective $n \ge 3$, arbitrary real $B$, $\varepsilon = 0$ in char. $0$, continuous weak stability, $\Delta \ge 0$, locally finite actual walls, semicircular propagation. **Thm. 1.1 / Cor. 1.2**: char. $0$, all $n \ge 3$ & real $B$ BMT inequality with $+6 C d \sqrt{\bar{\Delta}}$ (Frobenius is a proof method, not a field restriction) and positive-pairing curve class $C H^{n-1}$ | §2.2 Prop. 2.7 & Lemma 2.8 directly provide our all-dimensional fixed-non-parallel-$B$ foundation and 1-step wall propagation (Prop. 2.1). Conversely, Thm. 1.1 / Cor. 1.2 carry a $+6 C d^2$ error for rank-$0$ objects ($\Delta = d^2$) and a positive-pairing curve class, distinct from an $H$-orthogonal ICM class $\Gamma$ and our exact sharp envelope |
| **Schmidt** [Sch16], Thm. 3.1; **Martinez–Schmidt** (App. Das) [MS19], Lemmas 2.3, 3.1, Thm. 1.1, §4 | 3D counterexamples on $\mathrm{Bl}_p\mathbb{P}^3$ ($H = 2h - E, V = 7$) and contractions to points via $\mathcal{O}_D$, with rank-$0$ radius bounds; §4 uses pullback nef polarization and modified heart | We do **not** claim the 3D $\mathcal{O}_E$ counterexample as new; we extend to the entire ambient tilt-semistable exceptional-support class (thick support, arbitrary rank), all $n \ge 3, k \ge 1$, exact pointwise iff envelope, $\Gamma$-cones, and staggered-$B$ everywhere-positive lifts |
| **Bayer–Macrì** [BM09], Lemma 3.1; **Bousseau** [Bou19], Intro. | On local $\mathbb{P}^2$ with normal bundle $\mathcal{O}(-3)$, reduction of semistable objects from set-theoretic to reduced scheme-theoretic support | Explicitly credited as the conceptual precedent for negative-normal scheme-theoretic reduction; operates on local derived categories with $\mathcal{O}(-3)$ rather than ambient first-tilt hearts on $\mathcal{O}(-1)$ blowups |
| **Koseki** [Kos20], Thm. 2.2, Def. 3.2, Lemmas 3.1 & 3.3, Cor. 4.4 | All-dimensional parallel-slice tilt discriminant and minimal-discriminant counterexample restriction lemma | Directly applied (with full quantifiers and exact lower sandwich equality) in Lemma 3.1 |
| **Piyaratne** [Piy17], §8 Thm. 8.2; **C. Li** [Li19a], [Li19b], Thm. 1.2 = 2.8 | Full-category modified BG on 1-point 3D blowup ($H = -K_X/2, V = 7$), Picard-rank-$1$ Fano 3-folds, and smooth quintic 3-fold (whose ICM envelope shares the shape $\frac{1}{2}\{\beta\}(1 - \{\beta\})$) | Different polarizations/varieties/object classes; identical piecewise-quadratic shape in the synchronized $B = 0$ case does not imply equivalence of geometry or optimality |
| **Cheng–Feyzbakhsh** [CF26], Thm. 1.2, Cor. 1.3; **C. Li** [Li26a], [Li26b] | Existence of Bridgeland stability conditions on smooth complex projective varieties ([Li26a], [Li26b]); **Cheng–Feyzbakhsh** additionally establish 3D double-tilting identification at large rational parameters and a weak BMT inequality involving the inverse normal Todd class at zero tilt slope | Explicitly recognized beyond mere existence; however, [CF26] operates at zero tilt slope with a distinct normalization and neither [Li26a] nor [CF26] yields the full-half-plane third-order ICM quadratic form $Q$ or our sharp pointwise envelope |
| **Feyzbakhsh–Koseki–Liu–Rekuski** [FKLR25], **Xu** [Xu25], **Feyzbakhsh–Thomas** [FT21], **Mizuno–Yoshida** [MY26], **Nuer–Tajakka–Tirabassi** [NTT26] | Brill–Noether reduction on CY 3-folds, stronger 2nd-order bounds on the quintic, DT rank-reduction, and projectivity of Bridgeland / Brauer-twisted moduli spaces | Adjacent developments targeting different problems/inputs rather than sharp exceptional-support ICM envelopes |

### 6.2 Separation of Analytical Proofs and Finite Exact Verification

The accompanying standalone script [`verify_bayer_macri_conj47_exceptional_bg.py`](verify_bayer_macri_conj47_exceptional_bg.py) (pure Python 3.9+ standard library, zero floating-point arithmetic, zero `ast.Div`, zero bare `assert`) provides an independent exact algebraic and rational certificate for:
1. All blowup Chow pairings, dual-path Todd classes (Stirling formula vs. formal power-series inversion), direct ring-integral HRR vs. generalized binomial Euler characteristics and signed Pascal telescoping, and Koszul vs. GRR pushforward calibration across dimensions $n = 3, \dots, 9$;
2. Coefficient-by-coefficient verification in a true sparse rational multivariate polynomial ring of every algebraic identity in the paper: the $Q_{A, \beta}$ twisted-coordinate identity, the ICM–LLPZ coordinate dictionary (1.3)–(1.4), parallel $H$-shift covariance, orthogonal $(\Gamma, \gamma_3)$ linear variation, rank-$0$ wall discriminant splitting and circle radius, three-factor GRR pushforward expansion, normal form ($\star$), thick-support slope shift, convex blend identity, Koseki's $F(u)$ sandwich bounds, common-slope $Q/d$ additivity and $\Delta$-variance identity, structure-sheaf linear evaluation, and $4$-component truncated kernel diagonalization;
3. Wall admissibility boundaries, the odd-$V$ non-integrality parity sentinel ($V = 3, R = 1, D = 1/36$), the concrete $4$-fold calibration $\mathrm{Bl}_p\mathbb{P}^4$ ($a = 3, V = 80$, $\Gamma_* = \frac{1}{216} h^2 + \frac{1}{24} e_1^2$), the staggered non-parallel $B$-field covering radius $1/(2k)$ and direct raw-$Q$ vs. $L_{B, g}(\beta)$ comparison for $k = 1, \dots, 12$, structure-sheaf signs $\pm 3\tau$, and kernel strict-negativity axes;
4. An optional `--mutate` mode executing `60/60` physical single-site semantic mutations (written to isolated temporary `.py` files and executed in fresh subprocesses with `PYTHONUTF8=0`), confirming every mutant fails cleanly at its expected mathematical assertion label.

Conversely, all infinite-dimensional categorical and algebraic-geometric inputs — local finiteness of actual walls, all-dimensional $\Delta \ge 0$, semicircular propagation, large-volume tilt stability, Koseki's minimal-discriminant restriction theorem, global ideal annihilation $I_{E_i} M = 0$, and Cohen–Macaulay grade vanishing — rest strictly on the proofs and primary citations in Sections 1–5 above.

---

## Primary Bibliography

- **[BM09]** A. Bayer and E. Macrì, *The space of stability conditions on the local projective plane*, *Duke Math. J.* **160** (2011), no. 2, 263–322, `arXiv:0912.0043` (Lemma 3.1).
- **[BM22]** A. Bayer and E. Macrì, *The unreasonable effectiveness of wall-crossing in algebraic geometry*, *Proc. ICM 2022*, Vol. 3, EMS Press, pp. 2172–2195, `doi:10.4171/ICM2022/139`, `arXiv:2201.03654v1` (§§4.1–4.2, eq. (4.1)–(4.6), Definition 4.5, Theorem 4.6, Conjecture 4.7, Remark 4.8).
- **[BMS16]** A. Bayer, E. Macrì, and P. Stellari, `arXiv:1410.1585` (Theorem 3.5, Corollary 3.10, §4, Appendix B).
- **[BMT14]** A. Bayer, E. Macrì, and Y. Toda, *Bridgeland stability conditions on threefolds I: Bogomolov–Gieseker type inequalities*, *J. Algebraic Geom.* **23** (2014), 117–163, `doi:10.1090/S1056-3911-2013-00617-7`, `arXiv:1103.5010` (Conjecture 1.3.1, §7, Theorem 7.3.1, Corollary 7.3.2, Proposition 7.4.1).
- **[Bou19]** P. Bousseau, `arXiv:1909.02985` (Introduction; local $\mathbb{P}^2$ stability conditions and reduced support).
- **[CF26]** Cheng and Feyzbakhsh, `arXiv:2607.04788` (Theorem 1.2, Corollary 1.3; 3D double-tilting identification and weak BMT inequality with inverse normal Todd class).
- **[FKLR25]** Feyzbakhsh, Koseki, Liu, and Rekuski, `arXiv:2509.24990v3` (Theorems 1.1 = 3.4, 1.3, 1.4).
- **[FT21]** S. Feyzbakhsh and R. P. Thomas, *Rank $r$ DT theory from rank $1$*, *J. Amer. Math. Soc.* **36** (2023), 795–826, `arXiv:2108.02828`.
- **[Kos20]** N. Koseki, `arXiv:2008.09799v2` (Theorem 2.2, §3, Definition 3.2, Lemmas 3.1 & 3.3, Corollary 4.4, §5).
- **[Li19a]** C. Li, `arXiv:1510.04089` (Picard-rank-$1$ Fano threefolds).
- **[Li19b]** C. Li, *On stability conditions for the quintic threefold*, *Invent. Math.* **218** (2019), 301–340, `doi:10.1007/s00222-019-00888-z`, `arXiv:1810.03434` (Theorem 1.2 = 2.8).
- **[Li26a]** C. Li, `arXiv:2601.22994` (Theorem 1.1; existence of Bridgeland stability conditions on smooth complex projective varieties).
- **[Li26b]** Chunyi Li, Zhiyu Liu, Ziqi Liu, Emanuele Macrì, Alexander Perry, Paolo Stellari, and Xiaolei Zhao, *Stability conditions and moduli spaces on projective families*, `arXiv:2607.28411v1` (2026) (label retained for cross-reference continuity).
- **[LLPZ26]** Li, Liu, Perry, and Zhao, `arXiv:2610.18595v1` (Theorem 1.1, Corollary 1.2, Theorem 1.3, §2.2 Proposition 2.7(a,b), Lemma 2.8).
- **[LM26]** Liu and Mao, `arXiv:2605.13808v1` (§7.1, Theorems 9.8–9.9, Lemma 9.12).
- **[MS17]** E. Macrì and B. Schmidt, *Lectures on Bridgeland stability*, *Lect. Notes Unione Mat. Ital.* **21** (2017), 139–211, `arXiv:1607.01262` (§3, Theorems 6.10 & 6.13, §9).
- **[MS19]** C. Martinez and B. Schmidt (with an appendix by O. Das), *On stability conditions on threefolds*, *Math. Z.* **292** (2019), 1495–1510, `doi:10.1007/s00209-018-2149-3`, `arXiv:1708.08567` (Theorem 1.1, Lemmas 2.3 & 3.1, §3.1, §4).
- **[MS20]** E. Macrì and B. Schmidt, *Derived categories and the genus of space curves*, *Pure Appl. Math. Q.* **17** (2021), 671–702, `arXiv:2002.01242`.
- **[MY26]** Mizuno and Yoshida, `arXiv:2612.36353v1` (Theorem A = 3.3; projectivity of good moduli spaces).
- **[NTT26]** Nuer, Tajakka, and Tirabassi, `arXiv:2612.35369v1` (Introduction, Theorem 3.1; twisted projectivity criteria).
- **[Piy17]** D. Piyaratne, `arXiv:1705.04011` (Theorems 1.3 & 1.4 = 8.2, §8; modified BG on $\mathrm{Bl}_p\mathbb{P}^3$ with $H = -K_X/2$).
- **[Sch16]** B. Schmidt, *Counterexample to the generalized Bogomolov–Gieseker inequality for threefolds*, *Int. Math. Res. Not. IMRN* **2017**, no. 8, 2562–2566, `arXiv:1602.05055` (Theorem 3.1).
- **[Rek26]** Nick Rekuski, *An asymptotic $\Gamma$-BMT inequality*, `arXiv:2610.31399v1` (22 Oct 2026) (asymptotic $\Gamma$-BMT advances on smooth polarized threefolds following [CF26]; distinct from the exact exceptional-support BG envelope and staggered $B$-field lifting on multi-point blowups $\mathrm{Bl}_{p_1,\dots,p_k}\mathbb{P}^n$ ($n \ge 3$) proved here).
- **[Xu25]** Chunkai Xu, *Stronger Bogomolov–Gieseker type inequalities for the quintic threefold*, `arXiv:2511.21288v2` (Theorems 1.2–1.4).

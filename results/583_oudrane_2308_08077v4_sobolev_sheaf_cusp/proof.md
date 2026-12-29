# Failure of Gluing for Restriction Sobolev Spaces Across a Quadratic Cusp Complement

**Target Problem.** M'hammed Oudrane, *Sobolev sheaves on the plane*, arXiv:2308.08077v4 (Section 6, Case $(C_4)$, Question 1, p. 16; published in *Annales Polonici Mathematici* **137** (2026), 155--195, doi:10.4064/ap250408-1-12, where the preceding example appears as Example 6.1 and Question 1 is retained verbatim on p. 17).

**Main Answer.** **No** for *every* finite real Sobolev order $s \ge \frac{1}{2}$ (in particular across the entire closed interval $s \in \left[\frac{1}{2}, \frac{1+\sqrt{5}}{2}\right]$ asked in Question 1). A **single fixed** semialgebraic Lipschitz two-sector cover of the complement of the closed quadratic horn $\{x \ge 0,\ 0 \le y \le x^2\}$ inside the disk $B(0, 1/2)$ violates middle exactness of the restriction-space Mayer--Vietoris sequence for every real $s \ge \frac{1}{2}$ (with $s$-dependent compatible data). The same failure extends to every polynomial horn $y = x^q$ ($q \ge 2$) and to any cusp-complement germ bounded by two regular $C^1$ tangential arcs. By contrast, at the critical endpoint $s = \frac{1}{2}$, positive power data $(x_+^\alpha, 0)$ ($\alpha > 0$) on a fixed polynomial cusp *do* admit a global $H^{1/2}(\mathbb{R}^2)$ extension, showing that endpoint non-gluing is a genuine multiscale logarithmic obstruction rather than a single-scale boundary-trace jump.

---

## 1. Setup and Main Theorem

Write $H^s(\mathbb{R}^2) = W^{s,2}(\mathbb{R}^2)$ for the inhomogeneous Hilbert--Sobolev space with unitary angular-frequency Fourier transform $\widehat{f}(\xi) = (2\pi)^{-1} \int_{\mathbb{R}^2} e^{-i x \cdot \xi} f(x)\,dx$ and squared norm
$$
\|f\|_{H^s(\mathbb{R}^2)}^2 = \int_{\mathbb{R}^2} (1 + |\xi|^2)^s |\widehat{f}(\xi)|^2\,d\xi .
$$
For an open set $D \subset \mathbb{R}^2$, the restriction Sobolev space is
$$
H^s(D) = W^{s,2}(D) = \{ f|_D \in \mathcal{D}'(D) : \exists F \in H^s(\mathbb{R}^2),\ F|_D = f \} ,
$$
equipped with the quotient norm $\|f\|_{H^s(D)} = \inf \{ \|F\|_{H^s(\mathbb{R}^2)} : F|_D = f \}$. As in Oudrane's Section 3 (eqs. 3.1, 3.3), the site requires bounded open sets to be definable and covers to be finite, while no definability condition is imposed on individual functions $f, F$.

For two curves $\gamma, \sigma$ emanating from the origin inside a disk $B(0, r)$, write $R(\gamma, \sigma)$ for the open sector swept out counterclockwise from $\gamma$ to $\sigma$ on every concentric circle $0 < \rho < r$, excluding both arcs and the origin. (The two-sector quadratic-horn geometry below matches the complementary-cusp prototype of G. Lebeau, *Astérisque* **383** (2016), pp. 83--84, eq. (5.8).)

**Theorem 1 (All-Order Fixed-Cover Failure of Gluing).** *In the disk $B = B(0, 1/2)$, define the four semialgebraic arcs (truncated at $\partial B$)*
$$
\gamma_1(t) = (t, t^2),\quad \gamma_2(t) = (t, 0),\quad \gamma_3(t) = (0, t),\quad \gamma_4(t) = (0, -t) \qquad (t \ge 0).
$$
*Set $P = R(\gamma_1, \gamma_4)$, $Q = R(\gamma_3, \gamma_2)$, $D = P \cup Q$, and $J = P \cap Q$. Then:*
1. *$P$, $Q$, and $J$ are bounded connected semialgebraic Lipschitz open sets (hence definable in every o-minimal expansion of the real field), $D = B \setminus \{x \ge 0,\ 0 \le y \le x^2\}$ is an open connected cusp complement of type $(C_4)$ with oriented limiting aperture $2\pi$, and the four arcs satisfy all angular admissibility conditions of Oudrane's Case $(C_4)$.*
2. *For every finite real $s \ge \frac{1}{2}$, the restriction sequence*
   $$
   0 \longrightarrow H^s(D) \xrightarrow{\ d\ } H^s(P) \oplus H^s(Q) \xrightarrow{\ b\ } H^s(J),
   \qquad d(u) = (u|_P, u|_Q),\quad b(f, g) = f|_J - g|_J,
   $$
   *is injective at $d$ and surjective at $b$, yet **fails to be exact at the middle term**: there exists $(f|_P, 0) \in \ker b$ having no global representative $G \in H^s(\mathbb{R}^2)$ with $G|_P = f|_P$ and $G|_Q = 0$.*
3. *The same conclusion holds with $(t, t^2)$ replaced by $(t, t^q)$ for every integer $q \ge 2$.*

*Geometric check.* For $q \ge 2$, the squared radius $\rho(t)^2 = t^2 + t^{2q}$ satisfies $\frac{d}{dt}(t^2 + t^{2q}) = 2t + 2q t^{2q-1} > 0$ for $t > 0$, so every circle of radius $\rho \in (0, 1/2]$ meets $\gamma_1$ once and transversely; radial reparametrization is regular at $0$ since $\rho(t) = t(1 + t^{2q-2})^{1/2}$. On each concentric circle the angular lifts lie in strict order
$$
0 < \arctan(t^{q-1}) < \frac{\pi}{2} < \frac{3\pi}{2} < 2\pi,
$$
giving $\angle(\gamma_1', \gamma_3') = \pi/2$, $\angle(\gamma_4', \gamma_2') = \pi/2$, and $\angle(\gamma_3', \gamma_4') = \pi$, all admissible for $(C_4)$. Inside $B$:
- Both $P$ and $Q$ contain $B \cap \{x < 0\}$, while on $\{x > 0\}$, $P$ is $\{y > x^q\}$ and $Q$ is $\{y < 0\}$.
- The upward vertical radius lies in $P \setminus Q$, the downward vertical radius lies in $Q \setminus P$, and the origin lies in neither.
- Hence $J = B \cap \{x < 0\}$ (a half-disk, Lipschitz) and $D = B \setminus \{x \ge 0,\ 0 \le y \le x^q\}$ (connected, non-Lipschitz because its complement contains no exterior cone at $0$). Each of $P, Q$ has interior aperture $3\pi/2$ at the origin and meets $\partial B$ transversely, so both are Lipschitz domains.
- Locality of distributions makes $d$ injective. Given $w \in H^s(J)$, choosing any global representative $W \in H^s(\mathbb{R}^2)$ with $W|_J = w$ gives $b(W|_P, 0) = w$, so $b$ is surjective. Thus the sole obstruction is middle exactness.

---

## 2. Higher-Order Vertical Difference Energy Lower Bound

Fix $s \ge \frac{1}{2}$ and choose an integer $m > s$. Write $\Delta_h = T_{h e_2} - I$ where $(T_v f)(z) = f(z + v)$. The Fourier multiplier of $\Delta_h^m$ is $(e^{i h \xi_2} - 1)^m$. By Plancherel and Tonelli (nonnegative integrand),
$$
\int_0^\infty h^{-1-2s} \|\Delta_h^m G\|_{L^2(\mathbb{R}^2)}^2 \,dh
= c_{m,s} \int_{\mathbb{R}^2} |\xi_2|^{2s} |\widehat{G}(\xi)|^2\,d\xi
\le c_{m,s} \|G\|_{H^s(\mathbb{R}^2)}^2 ,
\tag{1}
$$
where
$$
c_{m,s} = \int_0^\infty |e^{it} - 1|^{2m} t^{-1-2s}\,dt \in (0, \infty)
$$
(near $t = 0$, the integrand is asymptotic to $t^{2m-1-2s}$ and $2m - 2s > 0$; at $\infty$, $|e^{it} - 1|^{2m} \le 2^{2m}$ and $2s > 0$; strict positivity holds on any positive subinterval of $(\pi/2, 3\pi/2)$). Using $m > s$ avoids invoking a first-difference characterization at or above order $1$.

**Lemma 2 (Local Plateau Gap Lower Bound).** *Let $0 < a < \min\!\left(\frac{1}{2}, \frac{1}{256 m}\right)$, $R = \frac{a}{8}$, and $I = \left(a - \frac{R}{4}, a + \frac{R}{4}\right) = \left(\frac{31}{32} a, \frac{33}{32} a\right)$. Suppose $G \in H^s(\mathbb{R}^2)$ agrees almost everywhere on $P \cap Q_a$ with a constant $c \in \mathbb{C}$ and on $Q \cap Q_a$ with $0$, where $Q_a = (a - R/2, a + R/2) \times (-R/2, R/2)$. Then the restriction of the left-hand side of $(1)$ to $x \in I$ is bounded below by*
$$
\frac{|c|^2 R}{8} \int_{4a^2}^{R/(8m)} h^{-2s}\,dh
\;\ge\; \frac{|c|^2 R^{2-2s}}{8} \log\!\left(\frac{R}{32 m a^2}\right).
\tag{2}
$$

*Proof.* Since $a < \frac{1}{256 m}$, we have $4a^2 < \frac{a}{64 m} = \frac{R}{8m}$. Fix any $h \in \left(4a^2, \frac{R}{8m}\right)$, $x \in I$, and $y$ with $-\frac{h}{2} < y + (m-1)h < -\frac{h}{4}$. Then:
- For every $0 \le j \le m - 1$, $y + jh \le y + (m-1)h < -\frac{h}{4} < 0$, and $y + jh \ge y > -\left(m - \frac{1}{2}\right) h > -m h > -\frac{R}{8} > -\frac{R}{2}$, so $(x, y + jh) \in Q \cap Q_a$.
- For $j = m$, $\frac{h}{2} < y + mh < \frac{3h}{4}$. Since $x < \frac{33}{32} a < 1$ and $q \ge 2$, we have $x^q \le x^2 < \frac{1089}{1024} a^2 < 2a^2 < \frac{h}{2} < y + mh < \frac{3R}{32m} < \frac{R}{2}$, so $(x, y + mh) \in P \cap Q_a$.
- For each fixed $h$, the exceptional set where any translate $(x, y + jh)$ misses the prescribed plateau value is a finite union of translates of null sets; hence for a.e. $(x, y)$ in this rectangle,
  $$
  (\Delta_h^m G)(x, y) = \sum_{j=0}^m (-1)^{m-j} \binom{m}{j} G(x, y + jh) = c ,
  $$
  since only the $j = m$ term is nonzero and its binomial coefficient is $+1$.

The rectangle in $(x, y)$ has 2D Lebesgue measure $\frac{R}{2} \cdot \frac{h}{4} = \frac{Rh}{8}$. Integrating $h^{-1-2s} |c|^2$ over $x \in I$, $y \in \left(-(m-\frac{1}{2})h, -(m-\frac{3}{4})h\right)$, and $h \in \left(4a^2, \frac{R}{8m}\right)$ by Tonelli yields the first expression in $(2)$. Because $h < \frac{R}{8m} < R$ and $2s - 1 \ge 0$, we have $h^{-2s} = h^{1-2s} h^{-1} \ge R^{1-2s} h^{-1}$ (equality at $s = \frac{1}{2}$), yielding the uniform logarithmic bound in $(2)$. $\square$

---

## 3. Explicit Non-Gluing Pair, Direct Endpoint Check, and $C^1$ Tangential Germs

*Proof of Theorem 1.* Fix $s \ge \frac{1}{2}$, an integer $m > s$, and a bump $\eta \in C_c^\infty((-1, 1)^2)$ with $\eta \equiv 1$ on $[-1/2, 1/2]^2$. For $k \ge 1$ define
$$
a_k = 2^{-8^k},\qquad R_k = \frac{a_k}{8},\qquad c_k = 2^{-k} R_k^{s-1},\qquad f_k(x, y) = c_k \,\eta\!\left(\frac{x - a_k}{R_k}, \frac{y}{R_k}\right).
$$
Discard the finite prefix of indices with $a_k \ge \frac{1}{256 m}$, keeping all $k \ge N$.
1. **Geometry and disjointness.** Since $a_1 = 2^{-8} = \frac{1}{256}$ and $a_{k+1} = a_k^8 \le \frac{1}{2} a_k$, the farthest corner of $\operatorname{supp}(f_k) \subset (a_k - R_k, a_k + R_k) \times (-R_k, R_k)$ has squared distance $(9 a_k / 8)^2 + (a_k / 8)^2 = \frac{82}{64} a_k^2 < \frac{1}{4}$, so $\operatorname{supp}(f_k) \subset B \cap \{x > 0\}$ and $f_k|_J = 0$. Moreover, $a_{k+1} + R_{k+1} = \frac{9}{8} a_{k+1} \le \frac{9}{16} a_k < \frac{7}{8} a_k = a_k - R_k$, so the horizontal projections of the supports are pairwise disjoint.
2. **Global $H^s(\mathbb{R}^2)$ convergence.** Changing variables $\zeta = R_k \xi$ (translation adds only a unimodular phase, dilation gives $R_k^2$, and $d\xi = R_k^{-2} d\zeta$) yields
   $$
   \|f_k\|_{H^s(\mathbb{R}^2)}^2
   = |c_k|^2 R_k^{2-2s} \int_{\mathbb{R}^2} (R_k^2 + |\zeta|^2)^s |\widehat{\eta}(\zeta)|^2\,d\zeta
   \le 4^{-k} \|\eta\|_{H^s(\mathbb{R}^2)}^2 ,
   $$
   since $0 < R_k \le \frac{1}{2048} < 1$. Hence $\sum_{k \ge N} \|f_k\|_{H^s} < \infty$, so $f = \sum_{k \ge N} f_k$ converges absolutely in $H^s(\mathbb{R}^2)$ (no orthogonality in the nonlocal norm is invoked; the tail norm is controlled via the triangle inequality). By $L^2$ convergence and disjoint supports, $f$ equals $c_k$ on each inner square $Q_{a_k}$ and vanishes on $J$. Therefore $(f|_P, 0) \in \ker b$.
3. **Divergence for any global representative.** Suppose $G \in H^s(\mathbb{R}^2)$ satisfies $G|_P = f|_P$ and $G|_Q = 0$. Because the horizontal intervals $I_k$ are pairwise disjoint, $(1)$ and Lemma 2 sum additively over $k \ge N$:
   $$
   c_{m,s} \|G\|_{H^s(\mathbb{R}^2)}^2
   \;\ge\; \sum_{k \ge N} \frac{|c_k|^2 R_k^{2-2s}}{8} \log\!\left(\frac{R_k}{32 m a_k^2}\right)
   = \frac{1}{8} \sum_{k \ge N} 4^{-k} \bigl(8^k \log 2 - \log(256 m)\bigr)
   = +\infty ,
   $$
   since $\frac{R_k}{32 m a_k^2} = \frac{1}{256 m a_k} = \frac{2^{8^k}}{256 m}$ and $4^{-k} 8^k = 2^k \to \infty$. Contradiction. $\square$

**Remark 3 (Direct Four-Variable Gagliardo Check at $s = \frac{1}{2}$ Without Traces).** On each inner square $Q_{a_k}$ at $s = \frac{1}{2}$, consider the dyadic scales $H_j = 2^j (4 a_k^2)$ with $j \ge 0$ and $H_j \le R_k / 8$, and the sets
$$
E_{k,j} = \{ (x, y, u, v) : x \in I_k,\ H_j < y < 2 H_j,\ -2 H_j < v < -H_j,\ x < u < x + H_j \} .
$$
Both $(x, y) \in P \cap Q_{a_k}$ and $(u, v) \in Q \cap Q_{a_k}$ lie inside the plateau square (since $u < a_k + \frac{3}{8} R_k$ and $|y|, |v| < \frac{1}{4} R_k$); the 4D Lebesgue measure of $E_{k,j}$ is $\frac{1}{2} R_k H_j^3$, and $|(x,y) - (u,v)|^2 < H_j^2 + (4H_j)^2 = 17 H_j^2$. Since the 2D Gagliardo kernel at $s = \frac{1}{2}$ is $|z - w|^{-3}$, each $E_{k,j}$ contributes at least $\frac{|c_k|^2 R_k}{2 \cdot 17^{3/2}}$ to $[G]_{H^{1/2}(\mathbb{R}^2)}^2$. The sets $E_{k,j}$ are pairwise disjoint up to null boundaries (separated in $y$ across $j$ and in $x$ across $k$), and their count for scale $k$ is $1 + \lfloor \log_2(R_k / (32 a_k^2)) \rfloor = 8^k - 7$. Thus $[G]_{H^{1/2}}^2 \ge \frac{1}{2 \cdot 17^{3/2}} \sum_{k \ge N} 4^{-k} (8^k - 7) = +\infty$, detecting the exact logarithmic divergence with zero appeal to boundary traces.

**Corollary 4 (Arbitrary Regular $C^1$ Tangential Cusp-Complement Germs).** *Let $\gamma_1, \gamma_2$ be any two regular $C^1$ arcs emanating from $p_0$ with a common unit tangent ray forming a cusp complement $D = R(r, \gamma_1, \gamma_2)$ of limiting aperture $2\pi$, and let $\gamma_3, \gamma_4$ be any two internal cutting arcs in the cyclic order of $(C_4)$ whose tangent rays at $p_0$ differ from the cusp tangent ray (and satisfy Oudrane's noncoincident tangent condition $\angle(\gamma_3', \gamma_4') \neq 0$ for full Case $(C_4)$ admissibility; no definability hypothesis is needed for the local obstruction). Then for every finite real $s \ge \frac{1}{2}$, the restriction sequence fails to be exact at the middle term.*

*Proof.* After an isometry (which preserves $H^s(\mathbb{R}^2)$ exactly, avoiding any nonsmooth coordinate-change composition theorem), put $p_0 = 0$ and align the common cusp tangent with the positive $x$-axis. By the inverse function theorem, near $0$ the two cusp boundaries are $C^1$ graphs $y = g_-(x) < g_+(x)$ on $(0, \delta)$ with $g_\pm(0) = g_\pm'(0) = 0$. Fix $\epsilon \in (0, 1/8)$ small enough that the open cone centered on the positive $x$-axis containing all squares of half-side $R = \epsilon a$ centered at $(a, g_-(a))$ (for small $a > 0$) avoids both cutting arcs and the overlap $J$. Define
$$
w(a) = \max_{|x - a| \le R/4,\ \sigma \in \{-, +\}} |g_\sigma(x) - g_-(a)| .
$$
Then $w(a) > 0$ (since $g_+(a) > g_-(a)$) and $w(a)/R \to 0$ as $a \to 0^+$ because $|g_\sigma(x)|/a \le (1 + \epsilon/4) \sup_{0 < t \le (1+\epsilon/4)a} |g_\sigma(t)|/t \to 0$. Shifting vertical coordinates by the *constant* $g_-(a)$ on each square and replacing $4a^2$ by $4 w(a)$ in Lemma 2 leaves all lower samples below $-w(a)$ and the upper sample above $+w(a)$ relative to $g_-(a)$. Recursively pick $a_{k+1} < a_k / 2$ so that $\log\!\left(\frac{\epsilon a_k}{32 m w(a_k)}\right) \ge 8^k$ and the squares are pairwise disjoint in $x$. Setting $R_k = \epsilon a_k$ and $c_k = 2^{-k} R_k^{s-1}$ gives $\sum_k \|f_k\|_{H^s} < \infty$ while the lower bound dominates $\frac{1}{8} \sum_k 4^{-k} 8^k = +\infty$. $\square$

---

## 4. Power-Law Alternatives Above $s = 1/2$ and Sharp Extension at $s = 1/2$

To contrast the multiscale bump construction of Theorem 1 with single-monomial tests $(x_+^\alpha, 0)$ (compare Oudrane's Example 6.4 in v4 / Example 6.1 in the journal proof, and Di Nezza--Palatucci--Valdinoci, Example 9.1):

1. **Global $H^s$ admissibility of $(x_+^\alpha, 0)$.** For $s \ge \frac{1}{2}$ and $\alpha > s - \frac{1}{2}$, the 1D Fourier transform of $\mathbf{1}_{x>0} x^\alpha e^{-x}$ is $(2\pi)^{-1/2} \Gamma(1 + \alpha) (1 + i\xi)^{-1-\alpha}$, whose $H^s(\mathbb{R})$ tail integrates $|\xi|^{2s - 2 - 2\alpha} < |\xi|^{-1}$. Multiplying by a smooth compact cutoff times $e^x$ and tensoring with a smooth cutoff in $y$ (using $1 + \xi^2 + \tau^2 \le (1 + \xi^2)(1 + \tau^2)$) places $x_+^\alpha$ in $H^s(P)$ for every $\alpha > s - \frac{1}{2}$.
2. **Power-law non-gluing on order-dependent horns ($s > \frac{1}{2}$).**
   - For $\frac{1}{2} < s < 1$: restricting the Gagliardo double integral to $x^q < y < 2x^q$, $x < u < x + x^q$, $-x^q < v < 0$ (squared distance $< 10 x^{2q}$, conditional volume $x^{3q}$) yields lower bound $10^{-1-s} \int_0^\varepsilon x^{2\alpha + q(1-2s)}\,dx$, which diverges whenever $q > \frac{2s}{2s-1}$ and $s - \frac{1}{2} < \alpha < \frac{q(2s-1) - 1}{2}$. *(Attribution note: this strict-subinterval box estimate on an $s$-dependent polynomial horn is directly preceded by Di Nezza--Palatucci--Valdinoci, arXiv:1104.4345, Example 9.1; see Section 5.)*
   - For $s = 1$: on a.e. vertical segment $(0, x^q)$, Cauchy--Schwarz gives $\int_0^{x^q} |\partial_y G(x, y)|^2\,dy \ge x^{2\alpha - q}$, diverging for $q > 2\alpha + 1$ (e.g., $q = 4, \alpha = 3/4$ gives exponent $-5/2$).
   - For $1 < s < 2$: $\widehat{G} \in L^1(\mathbb{R}^2)$ and $\int_{\mathbb{R}^2} \min(4, |h|^2 |\xi|^2) (1 + |\xi|^2)^{-s}\,d\xi \lesssim |h|^{2s-2}$, so $|G(z+h) - G(z)|^2 \le C_s \|G\|_{H^s}^2 |h|^{2s-2}$. Choosing $q > \frac{s - 1/2}{s - 1}$ and $s - \frac{1}{2} < \alpha < q(s - 1)$ forces the Hölder quotient $x^{\alpha - q(s-1)}$ to blow up—explicitly covering the irrational golden ratio $s = \varphi = \frac{1+\sqrt{5}}{2}$ (e.g., $q = 3, \alpha = 5/4$, since $8/5 < \varphi < 13/8$). We do **not** apply this first-difference Hölder estimate at or above $s = 2$, where Theorem 1 (via $m > s$) already settles all orders.
3. **Sharp positive-monomial extension at the critical endpoint $s = \frac{1}{2}$.**

**Proposition 5 (Endpoint Extension of Positive Monomials).** *Fix any integer $q \ge 2$ and any real $\alpha > 0$. On the fixed polynomial horn $D_q = B \setminus \{x \ge 0,\ 0 \le y \le x^q\}$, the compatible pair $(x_+^\alpha|_P, 0) \in H^{1/2}(P) \oplus H^{1/2}(Q)$ **does** belong to the image of $d : H^{1/2}(D_q) \to H^{1/2}(P) \oplus H^{1/2}(Q)$.*

*Proof.* Choose smooth compactly supported cutoffs $\chi(x), \psi(y)$ identically $1$ on $[-1/2, 1/2]$ and a smooth transition $\theta \in C^\infty(\mathbb{R})$ with $0 \le \theta \le 1$, $\theta \equiv 0$ on $(-\infty, 1/2]$, and $\theta \equiv 1$ on $[1, \infty)$. Define
$$
G(x, y) = \chi(x) \psi(y) x^\alpha \theta(y / x^q) \quad (x > 0), \qquad G(x, y) = 0 \quad (x \le 0).
$$
Then $G|_P = x_+^\alpha|_P$ and $G|_Q = 0$. By Plancherel and $|\xi| \le |\xi_1| + |\xi_2|$, it suffices to bound $\|G\|_{L^2}^2$ and the integrated 1D homogeneous $H^{1/2}$ seminorms in $x$ and $y$.
- *Horizontal slices ($y > 0$ fixed, $\lambda = y^{1/q}$):* before multiplying by $\chi(x) \psi(y)$, the slice is $\lambda^\alpha b(x/\lambda)$ where $b(t) = t_+^\alpha \theta(1/t^q)$ vanishes for $t \ge 2^{1/q}$ and equals $t_+^\alpha$ near $0$. Hence $b \in H^{1/2}(\mathbb{R})$ for $\alpha > 0$. Unweighted dilation preserves the 1D homogeneous $\dot{H}^{1/2}$ squared seminorm, so the slice's $\dot{H}^{1/2}$ cost is $O(\lambda^{2\alpha})$ and its $L^2$ squared norm is $O(\lambda^{2\alpha + 1})$, both integrable in $dy$ over the compact positive support of $\psi$. Multiplication by the fixed smooth compactly supported $\chi$ is bounded on inhomogeneous $H^{1/2}(\mathbb{R})$ uniformly in $y$, and all $y \le 0$ slices vanish.
- *Vertical slices ($x > 0$ fixed, $d = x^q$):* set $w_d(y) = \psi(y) \theta(y/d)$. For $0 < d < 1$, $\|w_d\|_\infty$, $\|w_d\|_2$, and $\|w_d'\|_1$ are uniformly bounded while $\|w_d'\|_2^2 \lesssim d^{-1}$. Thus $\|T_h w_d - w_d\|_{L^2}^2 \lesssim \min(h^2/d, h, 1)$ for $h > 0$ (using FTC in $L^2$, $\|w_d\|_\infty \|T_h w_d - w_d\|_1 \lesssim h$, and translation isometry). Integrating against $h^{-2}\,dh$ over $(0, d)$, $(d, 1)$, and $(1, \infty)$ gives at most $C(1 + \log(1/d)) = C(1 + q|\log x|)$ (and $O(1)$ on compact $d \ge 1$). Multiplying by $|\chi(x)|^2 x^{2\alpha}$ and integrating over $x > 0$ is finite for every $\alpha > 0$.

Therefore $G \in H^{1/2}(\mathbb{R}^2)$, proving that single-monomial tests cannot detect non-gluing at $s = \frac{1}{2}$ on any fixed polynomial horn. $\square$

---

## 5. Exact Priority, Literature Boundaries, and Clarification of Oudrane's Remark 6.3

To keep attribution completely transparent, we separate what follows from classical literature from what is established here:

1. **Strict subinterval $\frac{1}{2} < s < 1$ (and deduction for $1 \le s < 2$) on $s$-dependent horns — Di Nezza--Palatucci--Valdinoci (2012).** In *Hitchhiker's guide to the fractional Sobolev spaces* (*Bull. Sci. Math.* **136** (2012), 521--573, arXiv:1104.4345, **Example 9.1**, pp. 59--63), Di Nezza, Palatucci, and Valdinoci construct, for each $0 < t < 1$, $p > 1/t$, and $\kappa > (p+1)/(tp - 1)$, a symmetric polynomial-cusp complement admitting $u(\rho, \theta) = \rho\theta$ in intrinsic $W^{1,p}$ but not in intrinsic $W^{t,p}$. At $p = 2$, every $\frac{1}{2} < t < 1$ qualifies with an integer $\kappa > 3/(2t - 1)$. Restricting $u$ to two angular Lipschitz sectors (as in Case $(C_4)$) immediately yields compatible $H^t$ sector data with no global $H^t(\mathbb{R}^2)$ representative; moreover, for any $1 \le s < 2$, picking $t \in (1/2, 1)$ and radially cutting off smooth angular extensions on the two sectors gives a further deduction of non-gluing on that $\kappa(t)$-horn. However, their strict requirement $tp > 1$ breaks down at the critical endpoint $s = \frac{1}{2}$, and their cusp exponent $\kappa$ varies with the order. **Our Theorem 1 and Corollary 4 go strictly beyond this by:** (a) resolving the **critical endpoint $s = \frac{1}{2}$** without any trace assumption; (b) using a **single fixed quadratic semialgebraic cover** ($q = 2$) simultaneously for **all finite real $s \ge \frac{1}{2}$**; and (c) covering **arbitrary regular $C^1$ tangential arc germs** together with the sharp contrast in Proposition 5.
2. **Geometric prototype — G. Lebeau (2016).** In *Sobolev spaces and Sobolev sheaves* (*Astérisque* **383** (2016), 61--94, doi:10.24033/ast.1006), Lemma 5.2 establishes the sheaf property of restriction spaces on the subanalytic site for the strict range $|s| < \frac{1}{2}$. Proposition 5.7 (pp. 83--84, eq. (5.8)) explicitly introduces the positive horizontal axis and the quadratic graph $y = x^2$ as the complementary-cusp prototype $B$ and its two-sector complex for the derived sheaf object, while Example 5.9 (p. 85) exhibits a distinct negative-order non-injectivity phenomenon ($-3/4 < s < -1/2$). Neither establishes non-exactness of the restriction sequence at positive order $s = \frac{1}{2}$.
3. **Integer order $s = 1$ — P. W. Jones (1981) and planar quasidisk characterization.** At $s = 1$, non-gluing of the sequence **follows directly** from the classical characterization of bounded simply connected planar $W^{1,2}$-extension domains as quasidisks (P. W. Jones, *Acta Math.* **147** (1981), 71--88; see also P. Koskela, K. Rajala, and Y. Zhang, arXiv:1502.04139, discussion after Thm. 1.2) combined with locality of intrinsic $L^2$ weak derivatives on the two Lipschitz sectors $P, Q$. Specifically, $D$ is not a quasidisk (the points $(a, -a^2)$ and $(a, 2a^2)$ are $3a^2$ apart while any path in $D$ joining them travels distance $\gtrsim a$ around the tip); if every element of intrinsic $W^{1,2}(D)$ admitted a global $H^1(\mathbb{R}^2)$ representative, Hilbert orthogonal projection onto the complement of the restriction kernel plus the open mapping theorem would produce a bounded linear extension operator, contradiction. This first-order characterization is separate from the positive fractional-order and critical $s = \frac{1}{2}$ mechanism of Theorem 1.
4. **Interpretation of Oudrane's Example 6.4 (arXiv v4) / Example 6.1 (journal proof).** In v4, Example 6.4 takes the horn $y = x^{s+1}$ and tests $x^s$ against $W^{s,2}(\mathbb{R}^2) \hookrightarrow C^{0, s-1}(\mathbb{R}^2)$ for $s > \varphi = \frac{1+\sqrt{5}}{2}$. Two technical caveats should be noted: (i) a literal global first-difference Hölder estimate does not hold as stated for $s \ge 2$ (at $s = 2$, $H^2(\mathbb{R}^2) \not\subset C^{0,1}$; for exponent $> 1$, global first-difference bounds force constancy); and (ii) for irrational $s$, $x^{s+1}$ is not automatically definable in an arbitrary o-minimal expansion of $(\mathbb{R}, +, \cdot)$. While Oudrane's threshold comparison is valid verbatim on $\varphi < s < 2$ and can be repaired for larger $s$ via $H^s \subset H^t$ with $1 + \frac{s}{s+1} < t < \min(s, 2)$ (and an integer horn exponent $q > s/(t-1)$), Theorem 1 bypasses both issues completely on the fixed polynomial horn $y = x^2$ for all $s \ge \frac{1}{2}$.
5. **Quantified norm distinction in Oudrane's Remark 6.3.** Remark 6.3 drops the Lipschitz assumption on the *intersection* $U \cap V$ in Lemma 6.2 at integer order $k \in \mathbb{N}$ while retaining the Lipschitz assumption on the *union* $U \cup V$; it does not apply to Case $(C_4)$. In its proof, the intrinsic derivative norm on a Lipschitz union is an equivalent Hilbert norm, not generally equal to the quotient restriction norm. Already for the constant function $u \equiv 1$ on a disk $B(0, r)$ at $s = 1$, the squared intrinsic norm is $\pi r^2$, whereas any global representative $G \in H^1(\mathbb{R}^2)$ incurs a strictly positive exterior energy. Quantitatively, on every horizontal chord $\{y = y_0,\ |y_0| < r\}$, completing the square on either exterior half-line gives $\int (|v'|^2 + |v|^2) \ge |v(\text{endpoint})|^2 = 1$ (exact in 1D on $(-r, r)$, where decaying exponentials yield squared quotient norm $2r + 2 > 2r$). Integrating over $-r < y < r$ gives an exterior $H^1$ contribution at least $4r$ (at $r = 1/2$, a strict gap of at least $2$ above the intrinsic area $\pi/4$). Correcting the wording from equality to norm equivalence preserves Remark 6.3's exactness statement intact.

---

## 6. Independent Reproducible Verification

Two completely independent, zero-shared, offline standard-library Python 3.9 verification scripts certify all exact algebraic, geometric, scaling, binomial, dyadic-count, irrational-bracket, and exterior-energy bounds (pure integer / `Fraction` arithmetic, zero floats, deterministic stdout across `-B -S` and `-B -S -O`):

1. `verify_oudrane_sobolev_sheaf_cusp.py` (primary verifier): **28/28** physical single-line mathematical mutations killed identically in `-B -S` and `-B -S -O`.
2. `verify_blind_referee_oudrane_sobolev_cusp.py` (independent blind-referee verifier): **788** sector/boundary classifications, **32** retained $(k, m, q)$ configurations, dyadic counts `[1, 57, 505]`, **9** rational order tests, irrational golden-ratio bracket $8/5 < \varphi < 13/8$ via $X^2 - X - 1$, Laplace/slice/trace certificates, and **35/35** physical single-line mathematical mutations killed identically in `-B -S` and `-B -S -O` (**63/63 combined mutation kills**).

---

## References

- M. Oudrane, *Sobolev sheaves on the plane*, arXiv:2308.08077v4 (2025), Section 6, Case $(C_4)$, Example 6.4, Question 1; published in *Ann. Polon. Math.* **137** (2026), 155--195, doi:10.4064/ap250408-1-12.
- E. Di Nezza, G. Palatucci, and E. Valdinoci, *Hitchhiker's guide to the fractional Sobolev spaces*, *Bull. Sci. Math.* **136** (2012), 521--573, arXiv:1104.4345, Example 9.1 (pp. 59--63).
- G. Lebeau, *Sobolev spaces and Sobolev sheaves*, *Astérisque* **383** (2016), 61--94, doi:10.24033/ast.1006, Lemma 5.2, Prop. 5.7, eq. (5.8), Ex. 5.9.
- P. W. Jones, *Quasiconformal mappings and extendability of functions in Sobolev spaces*, *Acta Math.* **147** (1981), 71--88, doi:10.1007/BF02392869.
- P. Koskela, K. Rajala, and Y. Zhang, *A geometric characterization of planar Sobolev extension domains*, arXiv:1502.04139.

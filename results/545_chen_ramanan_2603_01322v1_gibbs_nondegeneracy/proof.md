# A Missing Colour Under Uniform Marking of Random Regular Graphs (Conjecture 2.28)

## Abstract

On a uniformly random cubic graph, mark vertices independently and uniformly with three colours. Assign edges inside a designated pair of colours potential $0$, edges leaving that pair potential $-100$, and edges in the remaining colour potential $10$. At the strictly interior atypical upper-tail threshold $c = 0$, the unique global minimizer of the edge large-deviation rate function on the entire upper half-space is the degenerate product uniform law on the two designated colours, yielding i.i.d. uniform two-colour marks on the infinite cubic tree. We record an explicit sign discrepancy in Chen, Lee, Ramanan, and Yasodharan [1, arXiv:2603.01322v1] between the literal outward upper-tail event $\{e \ge c + \delta\}$ in (2.15) / Definition 2.17(2) and the inward-tolerance event $\{e \ge c - \delta\}$ in (3.10) / Proposition 3.7, and prove that the open-set condition of Conjecture 2.28 fails under *both* conventions (using a strictly supercritical diagonal-mixture witness **outside** the fixed open neighbourhood $\mathcal{O} = \{e - c < s^2\}$ for the literal outward event, and establishing fixed-small-$\delta$ unique minimizers and inner weak convergence to point masses $\delta_{\rho_\delta^*}$ under both outward and inward conventions). A second counterexample lifts the binary degree-five model of [1, Example 4.7] (which rescales to the uniform three-colour model of [1, Example 4.6]) to three uniform colours; since [1, Appendix E.2.2] contains an arithmetic error in Eq. (E.6) (giving ratio $4096/3125 \ne 1$ at $(4/5, 4/25)$ and misidentifying the critical slope as $1/5$ rather than $w^* > 1/5$), we give a self-contained continuum proof of global optimality on the entire degree-five half-space together with a corrected proof of $w^* > 1/5$. Finally, we prove that for any positive prior, boundary local minimizers on interior slices can occur only at exceptional levels $c \in \kappa h(\mathcal{X}^2)$ and never in degree $\kappa = 2$, showing that $\kappa = 3$ and $|\mathcal{X}| = 3$ are simultaneously minimal.

## 1. Setting and Upper-Tail Conventions

We work in the setting of Chen, Lee, Ramanan, and Yasodharan [1, arXiv:2603.01322v1]: uniformly random simple $\kappa$-regular graphs on $n$ vertices (along admissible $n$) equipped with i.i.d. vertex marks from a finite alphabet $\mathcal{X}$ with strictly positive prior $\nu$, and a real symmetric edge potential $h : \mathcal{X}^2 \to \mathbb{R}$. For a symmetric oriented edge law $\pi$ with marginal $p$ (each undirected edge contributing both orientations), the normalized empirical energy is $e(\pi) = \kappa \langle h, \pi \rangle$, and the contracted edge rate function in [1, (3.3)] is
\[
 J_\nu(\pi) = D(p \Vert \nu) + \frac{\kappa}{2} D(\pi \Vert p \otimes p)
 = (\kappa - 1) H(p) - \frac{\kappa}{2} H(\pi) - \sum_{x \in \mathcal{X}} p(x) \log \nu(x),
\]
with natural logarithms and $0 \log 0 = 0$. By [1, Proposition 3.3 and (3.5)/(3.9)], any symmetric edge law $\pi$ minimizing $J_\nu$ extends uniquely to an optimal translation-invariant Markov tree measure on the $\kappa$-regular tree whose parent-to-child transition kernel on positive rows ($p(x) > 0$) is $\pi(x, y) / p(x)$ with conditionally independent children (note that in general this optimal Markov extension need not arise from the original strictly positive finite-$\beta$ specification on all of $\mathcal{X}$, e.g. when a support omits diagonal pairs; in both counterexamples below the limit law is i.i.d. uniform on its two-colour support $A$).

Conjecture 2.28 of [1, p. 18] asserts that for any finite set $\mathcal{X}$, any symmetric potential $h$, and $\nu = \mathsf{Unif}(\mathcal{X})$, for every atypical interior level $c \in (\kappa h_{\min}, \kappa h_{\max})$ the empirical neighborhood measure $U_n$ conditioned on $\mathcal{E}_n(h, c)$ lies asymptotically in the set $\mathcal{G}_{\mathrm{nondeg}}(c)$ of [1, (2.24)] (finite-$\beta$ TISGMs with full support on $\mathcal{X}$ and energy $c$; note that [1, Theorem 2.24] excludes $\operatorname{Range}(\kappa h)$, whereas Conjecture 2.28 omits this exclusion).

We record an explicit sign discrepancy between two parts of [1]:
- **Literal outward tolerance ([1, (2.15) and Definition 2.17(2), p. 15]):** For an upper-tail atypical level $c > \kappa \langle h, \nu \otimes \nu \rangle$, [1, (2.15)] sets $c_\delta = c + \delta$, i.e., $E_\delta^+ = \{e \ge c + \delta\}$, and Definition 2.17(2) requires that for every open set $\mathcal{O}$ containing $\mathcal{G}_{\mathrm{nondeg}}(c)$,
  \[
   \lim_{\delta \downarrow 0} \limsup_{n \to \infty} \frac{1}{n} \log \mathbb{P}\bigl(U_n \notin \mathcal{O} \mid E_\delta^+\bigr) < 0. \tag{1}
  \]
- **Inward tolerance ([1, (3.10) and Proposition 3.7, pp. 20–21]):** For the same upper-tail regime, [1, (3.10)] instead defines the conditioning event as $E_\delta^- = \{e \ge c - \delta\}$.

Below we establish the failure of Conjecture 2.28 rigorously under **both** $E_\delta^+$ and $E_\delta^-$, and establish the strong iterated weak limit of conditional laws to point masses in [1, Definition 2.17(1)] under both conventions.

## 2. Exact Quotient Lifting via Data Processing

Let $f : \mathcal{X} \to \mathcal{Y}$ be a surjection, set $\mu = f_* \nu$, and suppose $h(x, x') = \bar{h}(f(x), f(x'))$ depends only on block images. Write $Q = (f, f)_* \pi$ and $u = f_* p$. By the chain rule for relative entropy,
\[
 D(p \Vert \nu) - D(u \Vert \mu) = \sum_{u(i) > 0} u(i) D\bigl(p(\cdot \mid i) \Vert \nu(\cdot \mid i)\bigr) \ge 0,
\]
\[
 D(\pi \Vert p \otimes p) - D(Q \Vert u \otimes u) = \sum_{Q(i,j) > 0} Q(i,j) D\bigl(\pi(\cdot, \cdot \mid i, j) \Vert p(\cdot \mid i) \otimes p(\cdot \mid j)\bigr) \ge 0,
\]
since zero-marginal blocks carry no incident edge mass and zero-mass block pairs force all fine entries in that block to vanish identically (leaving no free zero-block parameters). Thus $J_\nu(\pi) \ge J_\mu(Q)$, with equality at a prescribed $Q$ attained **uniquely** by
\[
 \pi^\circ(x, x') = Q(f(x), f(x'))\, \nu(x \mid f(x))\, \nu(x' \mid f(x')). \tag{2}
\]
Because the energy $\kappa \langle h, \pi \rangle = \kappa \langle \bar{h}, Q \rangle$ is invariant under $f$, the set of global minimizers of $J_\nu$ on any energy slice or half-space consists precisely of the unique lifts (2) of the coarse minimizers of $J_\mu$, and a fine colour is absent precisely when its coarse block has zero mass. In particular, every rational strictly positive prior $\mu$ arises as $f_* \mathsf{Unif}(\mathcal{X})$ by choosing fibre sizes proportional to the masses of $\mu$.

## 3. Minimal Three-Colour Cubic Counterexample ($\kappa = 3, |\mathcal{X}| = 3$)

Set $\mathcal{X} = \{0, 1, 2\}$ with $\nu = \mathsf{Unif}(\mathcal{X})$, partition into $A = \{0, 1\}$ and $B = \{2\}$ (coarse prior $\mu = (2/3, 1/3)$), and fix $\kappa = 3$ with block potential and threshold
\[
 \bar{h} = \begin{pmatrix} 0 & -100 \\ -100 & 10 \end{pmatrix}, \qquad c = 0.
\]
The typical energy is $3(0 \cdot \frac{4}{9} - 200 \cdot \frac{2}{9} + 10 \cdot \frac{1}{9}) = -130$, and the full range over symmetric edge laws is $[-300, 30]$, so $c = 0$ is a strictly interior atypical upper-tail level. Parameterize symmetric coarse laws by $s = u(B) \in [0, 1]$ and $t = Q(A, B) = Q(B, A) \ge 0$, so $Q = (1 - s - t, t, t, s - t)$ with $t \le \min(s, 1 - s)$. The per-edge mean energy is $10 s - 210 t$, so the upper half-space $\kappa \langle \bar{h}, Q \rangle \ge 0$ is precisely $t \le s / 21$, and the equality slice is $t = s / 21$ ($0 \le s \le 21/22$).

**Theorem 1.** *On the entire upper half-space $\{e(\pi) \ge 0\}$ (and in particular on the equality slice $\{e(\pi) = 0\}$), the unique global minimizer of $J_\nu$ is the degenerate two-colour product law $\pi^\circ = \mathsf{Unif}(A^2)$ of cost $J_0 = \log(3/2)$. Consequently, the open-set condition of [1, Conjecture 2.28] fails under both the literal outward event $E_\delta^+ = \{e \ge \delta\}$ of [1, (2.15)] and the inward event $E_\delta^- = \{e \ge -\delta\}$ of [1, (3.10)], and under either convention the conditional law of $U_n$ converges weakly as $n \to \infty$ (for every sufficiently small fixed $\delta > 0$) to a point mass $\delta_{\rho_\delta^*}$ which converges weakly as $\delta \downarrow 0$ to the point mass at the i.i.d. uniform law on $A$ over the infinite cubic tree.*

*Proof.* **Step 1 (Global continuum gap on $\{e \ge 0\}$).** Let $H_2$ denote binary entropy and $J_0 = J_\mu(\delta_{AA}) = \log(3/2)$. Direct algebra gives
\[
 J_\mu(Q) - J_0 = 2 H_2(s) - \frac{3}{2} H(Q) - (1-s)\log\frac{2}{3} - s\log\frac{1}{3} - \log\frac{3}{2}
 = 2 H_2(s) - \frac{3}{2} H(Q) + s \log 2.
\]
For any feasible $Q$ with $s > 0$ and $t \le s/21$, set $w = t/s \in [0, 1/21]$, $a = 1 + w \in [1, 22/21]$, and $v = (w, w, 1 - w)/a$. Since the total mass outside $AA$ is $a s \le 1$, the grouping identity yields $H(Q) = H_2(a s) + a s H(v)$. Expressing $s = \frac{1}{a}(a s) + (1 - \frac{1}{a})\cdot 0$ and using concavity of $H_2$ with $H_2(0) = 0$ gives $H_2(a s) \le a H_2(s)$ (including at $a s = 1$, where $H_2(1) = 0$). Therefore
\[
 J_\mu(Q) - J_0 \ge \left(2 - \frac{3 a}{2}\right) H_2(s) + s\left(\log 2 - \frac{3}{2} C(w)\right), \qquad C(w) := a H(v). \tag{3}
\]
The first coefficient satisfies $2 - 3a/2 \ge 2 - (3/2)(22/21) = 3/7 > 0$. Expanding
\[
 C(w) = (1 + w)\log(1 + w) - (1 - w)\log(1 - w) - 2 w \log w
\]
gives $C'(w) = \log\bigl((1 - w^2)/w^2\bigr) > 0$ on $(0, 1/21]$ with $C(0) = 0$ by continuity. Hence the linear coefficient is bounded below by its value $L = \log 2 - \frac{3}{2} C(1/21)$ at $w = 1/21$, where $v = (1, 1, 20)/22$ and
\[
 7 L = 7 \log 2 + 10 \log 20 - 11 \log 22 = \log\!\left(\frac{2^7 \cdot 20^{10}}{22^{11}}\right) > 0,
\]
since $2^7 \cdot 20^{10} = 1{,}310{,}720{,}000{,}000{,}000 > 584{,}318{,}301{,}411{,}328 = 22^{11}$. Thus $J_\mu(Q) > J_0$ for every $s > 0$ in $\{e \ge 0\}$, leaving $\delta_{AA}$ as the unique coarse minimizer and $\pi^\circ = \mathsf{Unif}(A^2)$ as the unique fine minimizer by Section 2.

**Step 2 (Open-set refutation under both $E_\delta^+$ and $E_\delta^-$).** On the space of probability measures $\rho$ on rooted marked graphs, define $s(\rho) := \rho(X_o = 2)$ and define $e(\rho)$ as the expectation under $\rho$ of the bounded continuous local function $\mathbf{1}_{\{\deg(o) = \kappa\}} \sum_{v \sim o} h(X_o, X_v)$. Both $s$ and $e$ are continuous in the weak topology on the entire space of rooted-graph laws, and $e(U_n) = \kappa \langle h, \pi_n \rangle$ identically on $\kappa$-regular graphs (where $\pi_n$ is the empirical oriented edge law).
- *Under the literal outward event $E_\delta^+ = \{e(U_n) \ge c + \delta\}$ ([1, (2.15)]):* Note that the "no colour $2$" event has exact energy $c = 0$ and is therefore disjoint from $E_\delta^+$ for every $\delta > 0$, giving conditional probability $0$ for the naive open set $\{s > 0\}$. Instead, consider the $\delta$-independent open neighbourhood
  \[
   \mathcal{O} := \bigl\{\rho : e(\rho) - c < s(\rho)^2\bigr\}.
  \]
  Every measure in $\mathcal{G}_{\mathrm{nondeg}}(c)$ has $e(\rho) = c$ and $s(\rho) > 0$ (by [1, Remarks 2.21–2.22, 2.26 and (2.22)–(2.24)]), so $\mathcal{G}_{\mathrm{nondeg}}(c) \subseteq \mathcal{O}$ (without assuming $\mathcal{G}_{\mathrm{nondeg}}(c)$ is closed or separated from $\delta_{AA}$). For $0 < \delta < \min(D/2, D^2/2)$ with $D = 30$ (or $D = 15$ in Section 5), set $\varepsilon = 2\delta / D$ and form the diagonal mixture $Q_\varepsilon = (1 - \varepsilon)\delta_{AA} + \varepsilon \delta_{BB}$, lifted via (2) to $\pi_\varepsilon^\circ$. Then $e(\pi_\varepsilon^\circ) = c + 2\delta > c + \delta$ and $e(\pi_\varepsilon^\circ) - c = 2\delta > (2\delta/D)^2 = s(\pi_\varepsilon^\circ)^2$, placing $\pi_\varepsilon^\circ$ strictly **outside** $\mathcal{O}$. These two strict inequalities define a relatively open neighbourhood $V_\delta \ni \pi_\varepsilon^\circ$ in the simplex of symmetric edge laws whose random preimage satisfies $\{\pi_n \in V_\delta\} \subseteq E_\delta^+ \cap \{U_n \notin \mathcal{O}\}$. By the open-set edge-LDP lower bound on $V_\delta$ and the closed-set edge-LDP upper bound on $\{e \ge c\} \supseteq E_\delta^+$ (contraction of [1, Theorem 3.4] via [1, (3.21)]),
  \[
   \liminf_{n \to \infty} \frac{1}{n} \log \mathbb{P}\bigl(U_n \notin \mathcal{O} \mid E_\delta^+\bigr)
   \ge -J_\nu(\pi_\varepsilon^\circ) + \inf_{e \ge c} J_\nu = -J_\mu(Q_\varepsilon) + J_0,
  \]
  where $J_\mu(Q_\varepsilon) - J_0 = (\frac{\kappa}{2} - 1) H_2(\varepsilon) + \varepsilon \log 2 \to 0$ as $\delta \downarrow 0$. Since conditional probabilities are $\le 1$, the double limit in (1) equals $0$ rather than strictly negative.
- *Under the inward event $E_\delta^- = \{e(U_n) \ge c - \delta\}$ ([1, (3.10)]):* Take the fixed open set $\mathcal{O}_0 := \{\rho : s(\rho) > 0\} \supseteq \mathcal{G}_{\mathrm{nondeg}}(c)$. The event of no colour $2$ has exact probability $(2/3)^n$ and lies inside $E_\delta^- \cap \{U_n \notin \mathcal{O}_0\}$. By compactness, continuity, and Step 1, $\min_{e \ge c - \delta} J_\nu \uparrow J_0 = \log(3/2)$ as $\delta \downarrow 0$, so the closed-set LDP upper bound gives $\lim_{\delta \downarrow 0} \limsup_n n^{-1} \log \mathbb{P}(E_\delta^-) \le -\log(3/2)$, again forcing the double limit for $\mathcal{O}_0^c$ to equal $0$.

**Step 3 (Unique fixed-$\delta$ minimizers and inner weak limits under both $E_\delta^+$ and $E_\delta^-$).** Set $u = \delta / D > 0$, $w_0 = 1/21$ ($D = 30$, $\kappa = 3$; the identical estimates hold for Section 5 with $\kappa = 5$, $D = 15$, $w_0 = 1/7$), $a_0 = 1 + w_0$, $b_0 = 1 - w_0$, and $\eta = 1/64$.
- *Outward event $E_\delta^+$ (the literal convention of [1, Definition 2.17(1)]):* The shifted half-space $e \ge c + \delta$ reads $s \ge u$ and $t \le w_0(s - u)$. Since the candidate $(u, 0)$ has rate tending to $J_0$, compactness and Step 1 force every minimizer on $e \ge c + \delta$ to have $s = o(1)$ uniformly as $\delta \downarrow 0$. For small $s$, $w_0(s - u) < s(1 - s)$, while $\partial_t J_\mu = \frac{\kappa}{2}\log\!\bigl(\frac{t^2}{(1 - s - t)(s - t)}\bigr) < 0$ for $t < s(1 - s)$, so every minimizer lies on $t = w_0(s - u)$. Writing $R_u(s) := J_\mu(s, w_0(s - u))$, $A_u = 1 - a_0 s + w_0 u$, and $B_u = b_0 s + w_0 u$, differentiation gives
  \[
   R_u'(s) = (\kappa - 1)\log\frac{1 - s}{s} + \frac{\kappa}{2}\bigl(-a_0 \log A_u + 2 w_0 \log t + b_0 \log B_u\bigr) + \log 2,
  \]
  \[
   R_u''(s) = -\frac{\kappa - 1}{s(1 - s)} + \frac{\kappa}{2}\left(\frac{a_0^2}{A_u} + \frac{2 w_0}{s - u} + \frac{b_0^2}{B_u}\right).
  \]
  For $(1 + \eta) u \le s$ with $s$ small, $t/s \in [w_0 \eta/(1+\eta), w_0]$, $B_u/s \in [b_0, 1]$, and $A_u \to 1$ uniformly, so $R_u'(s) = \bigl(\kappa - 1 - \frac{\kappa}{2} a_0\bigr)\log(1/s) + O_\eta(1) > 0$ (leading coefficient $3/7 > 0$ for $\kappa = 3$, and $8/7 > 0$ for $\kappa = 5$). On $(u, (1 + \eta)u]$ with $s < 1/2$, we have $R_u''(s) \ge \frac{\kappa w_0}{s - u} - \frac{\kappa - 1}{s(1 - s)} > 0$ because $\kappa w_0 / \eta > 2(\kappa - 1)$ in both models ($\frac{64}{7} > 4$ and $\frac{320}{7} > 8$), while $R_u'(u^+) = -\infty$. Hence for every sufficiently small fixed $\delta > 0$, $R_u$ has a unique global minimizer $s_\delta^* \in (u, (1 + \eta)u)$.
- *Inward event $E_\delta^-$ ([1, (3.10)]):* The shifted constraint is $t \le w_0(s + u)$, and compactness again confines all minimizers to small $s$. Let $s_0$ be the small root of $s(1 - s) = w_0(s + u)$ and put $v := w_0 u / b_0$; then $s_0 - v = s_0^2 / b_0$ and $s_0 / v \to 1$. On $0 \le s \le s_0$, the unconstrained optimal $t = s(1 - s)$ is feasible and gives the product rate $D((1-s, s) \Vert \mu)$, which is strictly decreasing on $[0, 1/3]$. For $s > s_0$ (small), optimality sets $t = w_0(s + u)$ with $B_u^- = b_0(s - v)$ and initial slope $\log(2s_0/(1 - s_0)) < 0$ at $s_0$ (since $\partial_t J_\mu = 0$ on the product curve). On $(s_0, (1 + \eta)v]$, the $B_u^-$ term alone contributes curvature $\frac{\kappa b_0}{2(s - v)} > \frac{\kappa - 1}{s(1 - s)}$ because $\kappa b_0 / (2\eta) > 2(\kappa - 1)$ in both models ($\frac{3 \cdot 20 \cdot 64}{42} = \frac{640}{7} > 4$ and $\frac{5 \cdot 6 \cdot 64}{14} = \frac{960}{7} > 8$), giving strict convexity. For small $s \ge (1 + \eta)v$, both $B_u^-/s \ge b_0\eta/(1 + \eta)$ and $t/s$ are bounded away from $0$ and $\infty$, so the derivative is again $\bigl(\kappa - 1 - \frac{\kappa}{2} a_0\bigr)\log(1/s) + O_\eta(1) > 0$. Thus $E_\delta^-$ likewise admits a unique small-$\delta$ global minimizer $s_\delta^- \in (s_0, (1 + \eta)v)$.
- *Inner and outer weak limits:* In either case, Section 2 and [1, (3.21), Theorem 3.6, and (3.13)] yield a unique fine edge minimizer $\pi_\delta^*$ and a unique minimizing tree measure $\rho_\delta^*$. Because $\pi_\delta^*$ is approximated from the strict half-space by mixing an arbitrarily small weight of $\delta_{BB}$ lifted via (2), the good LDP for $U_n$ ([1, Theorem 3.6]) gives both the correct exponential denominator lower bound and strictly larger infimum rate on any closed set excluding $\rho_\delta^*$. Therefore the conditional law of $U_n$ converges weakly as $n \to \infty$ to the point mass $\delta_{\rho_\delta^*}$. Since $s_\delta^* \to 0$ as $\delta \downarrow 0$, stationarity bounds the $\rho_\delta^*$-probability that any fixed radius-$r$ ball around the root contains colour $2$ by $|B_r| s_\delta^* \to 0$, while fine labels inside $A$ are i.i.d. uniform conditional on the coarse tree; hence $\delta_{\rho_\delta^*} \Rightarrow \delta_{\mathsf{Unif}(A)^{\otimes \mathbb{T}_\kappa}}$. $\square$

## 4. Boundary Mechanism, Exceptional Levels, and Minimality of $\kappa = 3, |\mathcal{X}| = 3$

Independently splitting an occupied colour $x$ ($p(x) > 0$) into $x$ and a previously unused colour $x_*$ ($p(x_*) = 0$) with weights $(1 - d, d)$ adds $p(x) H_2(d)$ to marginal entropy and $2 p(x) H_2(d)$ to joint entropy (preserving mutual information), so the exact rate increment is
\[
 \Delta J_\nu = -p(x) H_2(d) + p(x) d \log\frac{\nu(x)}{\nu(x_*)}.
\]
For the cubic counterexample at $\pi^\circ$, unconstrained cloning of fraction $d$ of colour $0$ into $2$ produces $s = d/2$ and $t = s(1 - s)$ with per-edge energy $-200 s + 210 s^2$; restoring the energy constraint forces $Q(B, B) = 20 s / 21$ (rather than $s^2$) and flips the rate expansion along the feasible ray to $J_\mu(Q) - J_0 = \frac{3}{7} s \log(1/s) + O(s) > 0$.

**Proposition (Exceptional Levels and Degree Two).** *For any finite alphabet $\mathcal{X}$, symmetric potential $h$, and strictly positive prior $\nu$: (i) if a local minimizer $\pi$ of $J_\nu$ on an interior energy slice $\{e = c\}$ has a zero edge coordinate, then every edge with $\pi(x, y) > 0$ has potential $h(x, y) = c / \kappa$; in particular, whenever $c \notin \kappa h(\mathcal{X}^2)$, every minimizer is strictly interior; (ii) for $\kappa = 2$, every minimizer on every interior slice $c \in (2 h_{\min}, 2 h_{\max})$ is strictly interior.*

*Proof.* (i) Suppose $\pi$ has two positive symmetric edge orbits $F_1, F_2$ with distinct potentials $h_1 \ne h_2$, and let $m_i$ be the uniform probability measure on orbit $F_i$ (mass $1/2$ on each orientation if $F_i$ is off-diagonal). Shifting mass $-\Delta (m_1 - m_2)/(h_1 - h_2)$ preserves total mass and symmetry while altering per-edge energy by $-\Delta$, touching only strictly positive edge coordinates and positive vertex marginals where the entropy terms are smooth ($O(\Delta)$ rate cost). If some vertex $x_*$ is missing ($p(x_*) = 0$), perform the independent cloning move above from an occupied state $x$ with weight $d > 0$: its energy error $\Delta = O(d)$ is cancelled exactly by the transfer between $F_1, F_2$ at $O(d)$ rate cost, which is strictly dominated by the negative $-p(x) d \log(1/d)$ cloning term. If all vertices have positive mass but some edge orbit $F_0$ is missing, mix weight $d$ of $m_{F_0}$ into $\pi$ and cancel the $O(d)$ energy error via $F_1, F_2$: joint entropy gains $d \log(1/d) + O(d)$ while all marginal terms vary by $O(d)$, again contradicting local minimality.

(ii) By [1, Lemma 4.10] (or mixing a small uniform product into a convex combination of $h_{\min}$ and $h_{\max}$ orbit laws), an interior energy slice admits a strictly positive symmetric feasible law $\xi$. Along $(1 - \varepsilon)\pi + \varepsilon \xi$, [1, Lemma 4.9] yields the leading $\varepsilon \log(1/\varepsilon)$ coefficient
\[
 (\kappa - 1)(t + b_*) - \frac{\kappa}{2}(2 t + b_* + g) = -t + \left(\frac{\kappa}{2} - 1\right) b_* - \frac{\kappa}{2} g,
\]
where $t$ is the $\xi$-mass from occupied to missing vertices in one orientation, $b_*$ is the $\xi$-mass on pairs of missing vertices, and $g$ is the $\xi$-mass on missing ordered edges between occupied vertices. At any boundary point $\pi$, either a vertex is missing ($t > 0$) or all vertices are occupied and an edge is missing ($g > 0$). When $\kappa = 2$, the coefficient reduces to $-t - g < 0$, ruling out boundary minimizers. $\square$

Combined with [1, Theorem 2.27 and Proposition 5.3] ($|\mathcal{X}| = 2$ with uniform prior has strictly positive global minimizers on every interior slice), $\kappa = 3$ and $|\mathcal{X}| = 3$ are simultaneously minimal for uniform-prior counterexamples (within the model convention $\kappa \ge 2$). Moreover, for our cubic model, $c = 0$ is the unique atypical interior level in $\kappa h(\mathcal{X}^2) = \{-300, 0, 30\}$.

At any exceptional level $c \in \kappa h(\mathcal{X}^2)$, global minimizers are captured by comparing stationary candidates across symmetric nonempty edge supports $F$: for $F = \mathcal{X}^2$, solve $\pi_{xy} = C e^{\lambda h_{xy}} (p_x p_y)^{(\kappa-1)/\kappa} (\nu_x \nu_y)^{1/\kappa}$ subject to normalization, marginal consistency $p_x = \sum_y \pi_{xy}$, and energy $\kappa\langle h, \pi\rangle = c$; for proper $F$, part (i) restricts to $F \subseteq \{h = c/\kappa\}$ where the energy constraint is redundant, yielding the same stationarity equation on $F$ with $\lambda = 0$ ($\pi_{xy} = 0$ off $F$). Every global minimizer lies in the relative interior of some retained face and satisfies these Lagrange equations.

## 5. Second Route: Degree-Five Lift of [1, Examples 4.6–4.7] and Correction of Appendix E.2.2

In [1, Example 4.7 and Appendix E.2.2, pp. 25, 44–46], the authors consider the binary degree-five model ($\kappa = 5$) with nonuniform prior $\mu = (2/3, 1/3)$ on $\{A, B\}$, potentials $(h_{AA}, h_{AB}, h_{BB}) = (4, -5, 7)$, and upper-tail threshold $c = 20$ (typical energy $5/3$, full range $[-25, 35]$, upper half-space $t \le s/7$). Splitting $A = \{0, 1\}$ into two equal copies via Section 2 lifts $\mu$ to $\nu = \mathsf{Unif}(\{0, 1, 2\})$, and the affine rescaling $h \mapsto (h - 1)/6$ maps $(4, -5, 7)$ to $(1/2, -1, 1)$ and threshold $c = 20$ to $(20 - 5)/6 = 5/2$ (matching [1, Example 4.6] at $q = 3, \kappa = 5$, where only local minimality of the degenerate law was stated).

However, the global-optimality proof in [1, Appendix E.2.2] cannot be cited as written because its analysis of the critical slope $w = 1/5$ contains an arithmetic error (which does not invalidate the conclusion of [1, Example 4.7], proved independently below):
- **Erratum to [1, Appendix E.2.2, Eq. (E.6)] and proof that $w^* > 1/5$.** Equation (E.6) asserts that $(s, t) = (4/5, 4/25)$ ties the rate $J_0 = \log(3/2)$ of $\delta_{AA}$. Because $t = s(1 - s)$ there, the coarse law is a product measure ($D(Q \Vert u \otimes u) = 0$), so
  \[
   \exp\!\Bigl(5\bigl(J_\mu(4/5, 4/25) - J_0\bigr)\Bigr) = \left(\frac{8}{5}\right)^4 \left(\frac{1}{5}\right) = \frac{4096}{3125} > 1.
  \]
  Write $G(s) := J_\mu(s, s/5) - J_0$ on $[0, 4/5]$. Direct differentiation gives
  \[
   e^{G'(s)} = \frac{32(1 - s)^4}{s (5 - 6s)^3}, \qquad
   G''(s) = \frac{9s - 5}{s(1 - s)(5 - 6s)} \qquad (0 < s < 5/6).
  \]
  At $s = 4/5$, the true derivative is $\log 8 \ne 0$ (whereas the printed first-derivative formula on [1, p. 46], with constant $-3\log 2$, evaluates to $\log(1/32)$, also nonzero; its second derivative formula is unaffected). On $[0, 5/9]$, $G$ is concave with $G(0) = 0$ and $G(5/9) > 0$, so by concavity $G(s) \ge (9s/5) G(5/9) > 0$ for all $s \in (0, 5/9]$ (note that $G(s) \to 0$ as $s \downarrow 0$—e.g. $G(10^{-6}) \approx 1.345 \times 10^{-5}$—so there is no uniform positive constant lower bound on $(0, 4/5]$). On $[5/9, 4/5]$, $G$ is strictly convex and attains a unique minimum in $(731/1000, 732/1000)$, where exact rational interval bounds yield $10^9 G'(0.731) \in (-9{,}816{,}823, -9{,}816{,}822)$, $10^9 G'(0.732) \in (3{,}378{,}664, 3{,}378{,}665)$, and $10^9 G(0.731) \in (2{,}003{,}841, 2{,}003{,}842)$, forcing $\min_{[5/9, 4/5]} G \ge G(0.731) + 10^{-3} G'(0.731) > 0.00199 > 0$. Combining $\partial_t J_\mu \le 0$ for $t \le s/5$ ($s \le 4/5$) with the marginal KL bound for $s \ge 4/5$ proves $J_\mu(Q) > J_0$ for every feasible $Q \ne \delta_{AA}$ with $t \le s/5$.
  
  To deduce the *strict* inequality $w^* > 1/5$ for the infimum [1, (E.5)], we must also rule out sequences $(w_j, s_j)$ with $w_j \downarrow 1/5$ and $s_j \downarrow 0$. For any $w \in [0, 1/4]$ and $0 < s \le 1/16$, the grouping bound (3) with $\kappa = 5$ has entropy coefficient $4 - \frac{5}{2}(1 + w) \ge \frac{7}{8} > 0$, and $H_2(s) \ge s \log(1/s) \ge s \log 16$ gives
  \[
   \frac{J_\mu(Q) - J_0}{s} \ge \frac{7}{8} \log 16 + \log 2 - \frac{5}{2} C(1/4) > 0.149566877 > 0.
  \]
  Hence any feasible $(w_j, s_j)$ with $w_j \in (1/5, 1/4]$ and $J_\mu \le J_0$ must satisfy $s_j \ge 1/16$. If $w_j \downarrow 1/5$, compactness yields a limit $(1/5, s_\infty)$ with $s_\infty \ge 1/16$ and $J_\mu \le J_0$, contradicting strict positivity on $\{t \le s/5, s > 0\}$. (The set in [1, (E.5)] is nonempty since the prior product law at $s = 1/3, w = 2/3$ has $J_\mu = 0 < J_0$.) Thus $w^* > 1/5$ strictly.

We now prove global optimality on the degree-five half-space $\{t \le s/7\}$ completely independently of $w^*$:

**Proposition (Global Optimality for $\kappa = 5$).** *For $\kappa = 5$, $\mu = (2/3, 1/3)$, and $\{t \le s/7\}$, one has $J_\mu(Q) > J_0 = \log(3/2)$ for every feasible $Q \ne \delta_{AA}$.*

*Proof.* Here $J_\mu(Q) - J_0 = 4 H_2(s) - \frac{5}{2} H(Q) + s \log 2$.
1. *Small $s \in (0, 1/2]$:* Using $H(Q) = H_2((1+w)s) + s C(w) \le (1+w) H_2(s) + s C(w)$ ($0 \le w \le 1/7$) and $H_2(s) \ge 2 s \log 2$ on $[0, 1/2]$, we obtain
   \[
    J_\mu(Q) - J_0 \ge \left(4 - \frac{5(1+w)}{2}\right) H_2(s) + s\left(\log 2 - \frac{5}{2} C(w)\right)
    \ge s\left[\frac{23}{7} \log 2 - \frac{5}{2} C(1/7)\right] > 0,
   \]
   since $C$ is increasing on $[0, 1/7]$ and $14 \cdot [\frac{23}{7}\log 2 - \frac{5}{2}C(1/7)] = \log(2^{46} \cdot 6^{30} / 8^{40}) = \log(6^{30} / 2^{74}) > 0$ ($6^{30} = 221{,}073{,}919{,}720{,}733{,}357{,}899{,}776 > 18{,}889{,}465{,}931{,}478{,}580{,}854{,}784 = 2^{74}$).
2. *Intermediate $s \in [1/2, 4/5]$:* Here $t \le s/7 < s(1 - s)$, so $\partial_t J_\mu < 0$ reduces the minimum to the ray $t = s/7$, where $J_\mu(s, s/7) - J_0 = 4 H_2(s) + s \log 2 - \frac{5}{2}[H_2(8s/7) + s C(1/7)]$. On $[1/2, 4/5]$, both $H_2(s)$ and $H_2(8s/7)$ are strictly decreasing (since $8s/7 \ge 4/7 > 1/2$). Covering $[1/2, 4/5]$ by $30$ closed subintervals $[l, r] = [j/100, (j+1)/100]$ ($j = 50, \dots, 79$), monotonicity gives on each subinterval
   \[
    J_\mu(s, s/7) - J_0 \ge B_j := 4 H_2(r) + l \log 2 - \frac{5}{2}\bigl[H_2(8 l / 7) + r C(1/7)\bigr] > 0.070875 > 0,
   \]
   verified in exact rational interval arithmetic across all $30$ boxes (with the minimum attained on box $[0.79, 0.80]$, where $10^6 B_{79} \in (70{,}875, 70{,}876)$).
3. *Large $s \in [4/5, 1]$:* By nonnegativity of mutual information, $J_\mu(Q) - J_0 \ge D((1-s, s) \Vert (2/3, 1/3)) - \log(3/2)$, which is increasing for $s \ge 1/3$ and already equals $\frac{1}{5}\log(4096/3125) > 0$ at $s = 4/5$.

Combined with Section 2 and Steps 2–3 of Section 3 (which apply verbatim with $\kappa = 5, D = 15, w_0 = 1/7$), this yields a second completely self-contained uniform-prior counterexample to [1, Conjecture 2.28]. $\square$

## Reference

- [1] I.-H. Chen, I. Lee, K. Ramanan, and S. Yasodharan, *Gibbs conditioning, atypical consensus and splitting Gibbs measures on random regular graphs*, [arXiv:2603.01322v1](https://arxiv.org/abs/2603.01322v1) (2026), Definition 2.17, Remarks 2.21–2.22, 2.26, Theorem 2.24, Theorem 2.27, Conjecture 2.28, Proposition 3.3, Theorem 3.4, Theorem 3.6, Proposition 3.7, Examples 4.6–4.7, Lemmas 4.9–4.10, Proposition 5.3, and Appendix E.2.2.

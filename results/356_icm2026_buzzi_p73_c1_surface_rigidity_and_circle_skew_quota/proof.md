# Pure $C^1$ Surface Critical-Entropy Rigidity and Quantitative Circle-Fiber Atomic Quotas for Buzzi's ICM 2026 Problem 7.3

## 1. Problem Formulation, Exact Definitions, and the $r > 1$ Exclusion

### 1.1 Primary Sources and Exact Problem Statement

Let $M$ be a compact boundaryless Riemannian manifold of dimension $d = \dim M \ge 2$ (Buzzi, ICM 2026, §1.1). The target problem appears in Jérôme Buzzi, Proceedings of the International Congress of Mathematicians (ICM 2026), Vol. 5, SIAM, pp. 59–78 (`doi:10.1137/25M1807071`, §7.1, **Problem 7.3**) and its preprint `arXiv:2606.30939v1` (§7.1, Problem 7.3).

**Problem 7.3 (Buzzi, ICM 2026).** *Does there exist a compact boundaryless Riemannian manifold $M$ ($\dim M \ge 2$), a real number $r \ge 1$, and a $C^r$ diffeomorphism $f : M \to M$ which is strongly positively recurrent (SPR), satisfies*
$$h_{\mathrm{top}}(f) = \frac{\lambda(f)}{r},$$
*and admits infinitely many ergodic measures of maximal entropy (MMEs)?*

A direct comparison of `arXiv:2606.30939v1` and the published SIAM Vol. 5 text confirms three crucial textual facts:

1. **Both SPR and infinitely many ergodic MMEs are required.** Neither version asks for a non-SPR diffeomorphism; the published text writes $\lambda(f)/r$ on the right-hand side where `arXiv:2606.30939v1` writes $\lambda/r$.
2. **Dimension scope.** The paragraph immediately preceding Problem 7.3 discusses surface results, while the problem sentence itself does not explicitly restrict $d$ to $2$. We therefore treat both arbitrary $d \ge 2$ and the closed-surface case $d = 2$ explicitly.
3. **Literal single-step definition of $\lambda(f)$.** Immediately following Theorem 3.6 (§3.2), both versions define $\lambda(f)$ as *"the logarithm of the Lipschitz constant"*, namely
   $$L := \mathrm{Lip}(f) = \sup_{x \in M} \|Df_x\|, \qquad \lambda(f) := \log L,$$
   computed with respect to the fixed Riemannian length distance (understood componentwise if $M$ is disconnected). This single-step, metric-dependent quantity must be distinguished from the asymptotic growth rates
   $$R_+(f) := \lim_{n \to \infty} \frac{1}{n}\log \|Df^n\|_\infty, \qquad R_-(f) := R_+(f^{-1}), \qquad \min(R_+, R_-), \qquad \max(R_+, R_-).$$
   By submultiplicativity, $R_+(f) \le \log \mathrm{Lip}(f)$, with strict inequality in general.

### 1.2 Standard Hyperbolic Blocks and Global SPR

We recall the exact definitions from Buzzi (ICM 2026, §2.2 Definition 2.1 and §2.6 Definition 2.10):

- **Standard hyperbolic blocks.** For $\chi > 0$, $0 < \varepsilon < \chi$, and $C > 0$, the *standard hyperbolic block* $\Lambda(\chi, \varepsilon, C) \subset M$ consists of all points $x \in M$ admitting a **full** tangent-space splitting $T_x M = E_x \oplus F_x$ such that for all $k \in \mathbb{Z}$ and all $n \ge 0$ (with derivative basepoint $f^k x$),
  $$\|Df^n|_{Df^k E_x}\| \le C e^{\varepsilon |k| - n\chi}, \qquad \|Df^{-n}|_{Df^k F_x}\| \le C e^{\varepsilon |k| - n\chi}.$$
  Since $Df$ is continuous, each $\Lambda(\chi, \varepsilon, C)$ is compact (and monotonic in $\varepsilon$ and $C$). At Oseledets regular points in $\Lambda(\chi, \varepsilon, C)$, $E_x$ and $F_x$ coincide with the negative and positive Lyapunov subspaces. In particular, no zero Lyapunov exponent can hide in a center complement.
- **Global SPR.** A diffeomorphism $f : M \to M$ is *strongly positively recurrent (SPR)* on $M$ if there exists $\chi_0 > 0$ such that for every $\varepsilon > 0$ there exist constants $h_0 < h_{\mathrm{top}}(f)$, $C_0 > 0$, and $m_0 > 0$ such that every $f$-invariant ergodic Borel probability measure $\mu$ on $M$ with $h_\mu(f) > h_0$ satisfies
  $$\mu\bigl(\Lambda(\chi_0, \varepsilon, C_0)\bigr) \ge m_0.$$
  Crucially, $\chi_0$ is global and $(h_0, C_0, m_0)$ depend only on $\varepsilon$, **not** on $\mu$. Consequently, every ergodic measure $\mu$ with $h_\mu(f) > h_0$ gives positive mass to $\Lambda(\chi_0, \varepsilon, C_0)$ and therefore has all Lyapunov exponents bounded away from zero by $|\chi_i(\mu)| \ge \chi_0$. Note, however, that global SPR imposes **no** hyperbolicity constraint on low-entropy or zero-entropy invariant measures.

### 1.3 Theorem A: Immediate Exclusion of Every Real $1 < r < \infty$ under Global SPR

**Theorem A.** *Let $M$ be a compact boundaryless Riemannian manifold ($\dim M \ge 2$) and let $1 < r < \infty$ be any real number. No globally SPR $C^r$ diffeomorphism $f : M \to M$ admits infinitely many ergodic MMEs. In fact, even without assuming $h_{\mathrm{top}}(f) = \lambda(f)/r$, every such $f$ possesses a nonempty finite set of ergodic MMEs.*

*Proof.* Under the standard regularity convention, for $1 < r < 2$ the differential $Df$ is $(r-1)$-Hölder continuous, while for $r \ge 2$ the differential $Df$ is $C^1$ and hence locally Lipschitz on a finite atlas of compact charts, so $Df$ is $\alpha$-Hölder for every $\alpha \in (0, 1]$. Thus $f \in \mathrm{Diff}^{1+}(M)$ for every real $r > 1$. By Buzzi–Crovisier–Sarig (`arXiv:2501.07455v1`, §11.2, Theorem 11.6(3)) and Buzzi (ICM 2026, §5.1, Theorem 5.1), every globally SPR diffeomorphism $f \in \mathrm{Diff}^{1+}(M)$ on a compact manifold $M$ admits a nonempty finite set of ergodic MMEs (requiring no surface restriction, transitivity, fixed index, or entropy threshold). $\square$

**Remark 1.1 (Reduction to the pure $C^1$ endpoint and literature boundaries without SPR).**
1. Theorem A shows that viewing a $C^\infty$ map as a $C^1$ map cannot bypass finiteness; any positive answer to Problem 7.3 must satisfy $r = 1$ with $Df$ failing to be $\alpha$-Hölder for every $\alpha > 0$. Non-compact manifolds are addressed separately in Buzzi's Problem 7.11.
2. *Without* SPR on surfaces for $r > 1$, the existence of infinitely many **global** ergodic MMEs at critical entropy is **not** a settled classical theorem in the cited literature:
   - Buzzi–Crovisier–Sarig (*Ann. of Math.* **195** (2022), no. 2; `arXiv:1811.02240`, Main Theorem Revisited (1), §1.8(a),(c)) prove finiteness of global ergodic MMEs on $C^r$ surfaces under $h_{\mathrm{top}}(f) > \min(R_+, R_-)/r$ and explicitly state infinitely many global ergodic MMEs near threshold as Conjecture 1 (noting that measures maximizing entropy inside distinct homoclinic classes need not attain global $h_{\mathrm{top}}$). Observe also that if a $C^r$ surface diffeomorphism ($r > 1$) attained the literal single-step equality $h_{\mathrm{top}}(f) = (\log L)/r$ with infinitely many global ergodic MMEs, then necessarily
     $$r h_{\mathrm{top}}(f) \le \min(R_+, R_-) \le R_+ \le \log L = r h_{\mathrm{top}}(f),$$
     forcing equality throughout.
   - Burguet (*Ann. Henri Poincaré* **25** (2024), 1485–1510, `doi:10.1007/s00023-023-01308-y`, `arXiv:2202.07266`, Corollary 1 and the discussion on p. 3) establishes existence of MMEs and weak-limit/exponent estimates on $C^r$ surfaces ($r > 1$) under $h_{\mathrm{top}} > R_+/r$ (which combined with Buzzi Theorem 3.7 yields SPR in the $C^{1+}$ surface setting) and explicitly notes that infinitely many ergodic MMEs at $h_{\mathrm{top}} = R_+/r$ was open. (See also Buzzi–Crovisier–Sarig `arXiv:2103.02400` on continuity of Lyapunov exponents.)
   - Buzzi (`arXiv:1205.4096`, §1.4 and Appendix A, Theorem A.1) constructs smooth $C^r$ disk diffeomorphisms with *no* MME, while its Appendix A example with countably many MMEs is a bi-Lipschitz surface *homeomorphism*, not $C^1$. Buzzi (1997) treats smooth interval maps, Newhouse (*Ann. of Math.* **129** (1989), `doi:10.2307/1971492`) addresses entropy continuity/existence, and Misiurewicz (1973) constructs smooth diffeomorphisms without MME.
   - Burguet–Liao–Tong (`arXiv:2611.34165v1`, §§1.2–1.3, §7.2) constructs a smooth $4$-torus critical example for the second exterior power growth rate $\lambda_{\mathrm{sec}}$ whose MMEs have transverse exponents $\pm \kappa_n \to 0$, violating any uniform SPR gap $\chi_0 > 0$.

---

## 2. Theorem B: Pure $C^1$ Closed-Surface Critical-Entropy Rigidity and Transverse Neutral-Measure Necessity

Throughout Section 2, let $M$ be a closed (compact, boundaryless) Riemannian surface ($\dim M = 2$) and let $f \in \mathrm{Diff}^1(M)$ satisfy
$$L := \mathrm{Lip}(f) = \sup_{x \in M} \|Df_x\| > 1, \qquad h_{\mathrm{top}}(f) = \log L > 0.$$
**Neither SPR nor Hölder continuity of $Df$ is assumed.** Assume that the set $\mathcal{M}_{\mathrm{erg}}^{\max}(f)$ of global ergodic MMEs is nonempty, and define the compact $f$-invariant set
$$K := \overline{\bigcup_{\mu \in \mathcal{M}_{\mathrm{erg}}^{\max}(f)} \operatorname{supp}(\mu)} \subset M.$$

### 2.1 Statement of Theorem B and Corollaries

**Theorem B.** *Under the hypotheses above:*
1. *(Calibrated orthogonal dominated splitting)* *There exists a continuous $Df$-invariant orthogonal line-bundle splitting $T_K M = F \oplus E$ such that:*
   - *$\|Df_x|_{F_x}\| = L$ for every $x \in K$;*
   - *letting $b(x) := \|Df_x|_{E_x}\| = |\det Df_x|/L \in (0, L]$, $E = F^\perp$ is strictly dominated by $F$: there exist an integer $N \ge 1$ and $q \in (0, 1)$ such that*
     $$\sup_{x \in K} \prod_{j=0}^{N-1} \frac{b(f^j x)}{L} \le q.$$
2. *(Transverse Lyapunov ceiling and finiteness dichotomy)* *Define*
   $$\beta := \max_{\nu \in \mathcal{M}(f|_K)} \int_K \log b \, d\nu.$$
   *Then $\beta \le 0$. If $\beta < 0$, then $K$ is uniformly hyperbolic and $f$ admits only **finitely many** global ergodic MMEs.*
3. *(Necessity of a zero-entropy transverse neutral ergodic measure)* *Consequently, if $f$ admits **infinitely many** global ergodic MMEs, then necessarily $\beta = 0$, attained by an ergodic invariant probability measure $\nu \in \mathcal{M}_{\mathrm{erg}}(f|_K)$ with Lyapunov exponents $(\log L, 0)$ and metric entropy $h_\nu(f) = 0$. Moreover, $\nu$ is neither an MME nor a weak-* limit of any sequence of global ergodic MMEs.*

**Attribution Note.** Once Steps 1–2 below establish that the ambient Riemannian norm is an extremal norm for the continuous linear cocycle $Df|_K$ with $M_1 = K$ and $M_2 = \emptyset$, the existence of the dominated splitting and single-step calibration along $F$ (Part 1) follows directly from **Bochi–Garibaldi (*J. Éc. polytech. Math.* **6** (2019), `doi:10.5802/jep.109`, §6.1–6.4, Eq. (6.3), Theorem 6.5)** (we also supply a self-contained elementary surface proof). The new content of Theorem B lies in deriving the Bochi–Garibaldi premises from maximal-entropy saturation on a $C^1$ surface, proving the transverse ceiling $\beta \le 0$, embedding $K$ into a locally maximal hyperbolic set via da Luz when $\beta < 0$ to obtain finite global MMEs, and deducing the transverse neutral-measure necessity and the corollaries below.

**Corollary B.1 (Exclusion of area-preserving $C^1$ surfaces).** *If $f \in \mathrm{Diff}^1(M)$ preserves a smooth positive area density $\rho\,d\mathrm{vol}$ on a closed surface $M$ and satisfies $h_{\mathrm{top}}(f) = \log \mathrm{Lip}(f) > 0$, then $f$ admits at most finitely many global ergodic MMEs.*

*Proof.* Since $f_*(\rho\,d\mathrm{vol}) = \rho\,d\mathrm{vol}$, we have $|\det Df(x)| = \rho(x)/\rho(f(x))$ for every $x \in M$, so $\log |\det Df| = \log \rho - \log(\rho \circ f)$ is a continuous coboundary. Hence $\int_K \log |\det Df|\,d\nu = 0$ and $\int_K \log b\,d\nu = \int_K (\log|\det Df| - \log L)\,d\nu = -\log L$ for every $\nu \in \mathcal{M}(f|_K)$. Thus $\beta = -\log L < 0$, and Theorem B(2) applies. $\square$

**Corollary B.2 (Sub-Lipschitz Jacobian criterion).** *If $\sup_{x \in K} |\det Df_x| < L$ (equivalently $\sup_K b < 1$), then $\beta < 0$ and $f$ admits only finitely many global ergodic MMEs. More generally, uniform contraction of $E$ on $K$ is equivalent to $\beta < 0$.*

### 2.2 Auxiliary $C^1$ Lemma: All-Negative Exponents Force an Attracting Periodic Orbit

We rely on **Qu (*J. Appl. Anal. Comput.* **11** (2021), no. 3, pp. 1602–1605, Theorem 1.1)**, which states that on a compact Riemannian manifold $M$, any ergodic invariant probability measure $\eta$ of a $C^1$ diffeomorphism $S \in \mathrm{Diff}^1(M)$ whose Lyapunov exponents are all strictly negative is supported on an attracting periodic orbit (with no $C^{1+\alpha}$ hypothesis). For complete self-containment, we record a short direct proof that uses only uniform continuity of $DS^N$ and Poincaré recurrence (no mixed-sign Pesin manifolds).

**Lemma 2.1 (Qu, 2021, Theorem 1.1).** *Let $S \in \mathrm{Diff}^1(M)$ on a compact Riemannian manifold $M$, and let $\eta$ be an ergodic $S$-invariant probability measure whose largest Lyapunov exponent satisfies $\chi_{\max}(S, \eta) < 0$. Then $\eta$ is supported on an attracting periodic orbit of $S$ (whose basin of attraction is an open neighborhood of the orbit).*

*Proof.* By the subadditive ergodic theorem and bounded convergence applied to $n^{-1}\log\|DS^n\| \to \chi_{\max}(S, \eta) < 0$ $\eta$-a.e. (since $\log\|DS^n\|/n \le \log\|DS\|_\infty$), there exists $N \ge 1$ such that $\int_M \log\|DS^N\|\,d\eta < 0$. Set $G := S^N \in \mathrm{Diff}^1(M)$. Note that $G$ need not be $\eta$-ergodic; however, by Birkhoff's ergodic theorem, the $G$-invariant function $\psi(x) := \lim_{n \to \infty} n^{-1} \sum_{j=0}^{n-1} \log\|DG_{G^j x}\|$ satisfies $\int \psi\,d\eta = \int \log\|DG\|\,d\eta < 0$, so the set $Z := \{x \in M : \psi(x) < 0\}$ satisfies $\eta(Z) > 0$.

For each $z \in Z$, choose $c = c(z) > 0$ such that $\psi(z) < -2c$, so there exists $C = C(z) \ge 1$ with
$$\prod_{j=0}^{n-1} \|DG_{G^j z}\| \le C e^{-2cn} \qquad \text{for all } n \ge 0.$$
Because $\log\|DG\|$ is uniformly continuous on compact $M$, choose $\rho = \rho(c) > 0$ (below the injectivity radius of $M$) such that whenever $d_M(u, v) < \rho$, we have $\|DG_u\| \le e^c \|DG_v\|$. Take any $y \in B(z, \rho/C)$ and join $z$ to $y$ by a minimizing geodesic $\gamma_0$ of length $d_M(z, y) < \rho/C$. We claim inductively that the image curve $\gamma_n := G^n(\gamma_0)$ has length
$$\operatorname{len}(\gamma_n) \le C e^{-cn}\,d_M(z, y) < \rho \qquad \text{for all } n \ge 0.$$
This holds for $n = 0$ since $C \ge 1$. Assuming it for $0 \le k < n$, every point $u \in \gamma_k$ satisfies $d_M(u, G^k z) \le \operatorname{len}(\gamma_k) < \rho$, hence $\|DG_u\| \le e^c \|DG_{G^k z}\|$, which gives
$$\operatorname{len}(\gamma_n) \le \left(\prod_{k=0}^{n-1} e^c \|DG_{G^k z}\|\right) d_M(z, y) \le C e^{-cn}\,d_M(z, y) < \rho,$$
closing the induction. Thus $d_M(G^n y, G^n z) \to 0$ as $n \to \infty$ for every $y \in B(z, \rho/C)$.

Now consider the $G \times G$-invariant product probability measure $\eta \otimes \eta$ on $M \times M$. By Poincaré recurrence, the set $R$ of $(G \times G)$-recurrent pairs has $(\eta \otimes \eta)(R) = 1$. If $(z, y) \in R$ satisfies $y \in B(z, \rho/C)$, then $d_M(G^n y, G^n z) \to 0$, which contradicts recurrence to an open neighborhood of $(z, y)$ disjoint from the diagonal unless $y = z$. By Fubini's theorem, for $\eta$-a.e. $z \in Z$, we have $\eta(B(z, \rho(c(z))/C(z)) \setminus \{z\}) = 0$. On the other hand, $\eta(\operatorname{supp}(\eta)) = 1$, so $\eta$-a.e. $z \in Z$ lies in $\operatorname{supp}(\eta)$, meaning $\eta(B(z, \rho(c(z))/C(z))) > 0$. Therefore $\eta(\{z\}) > 0$ for such a point $z$.

Because $\eta$ is $S$-invariant and $S$-ergodic, the positive atom $\eta(\{z\}) > 0$ forces $z$ to be periodic of some period $p \ge 1$, with $\eta$ uniformly distributed on the periodic orbit $\mathcal{O} = \{z, Sz, \dots, S^{p-1}z\}$. Since $\chi_{\max}(S, \eta) < 0$, the spectral radius of $DS^p_z$ is strictly less than $1$. Choosing an adapted norm near $z$ (or a sufficiently high iterate $S^{kp}$), $S^{kp}$ is a strict contraction on a small open neighborhood of $z$, so the basin of attraction of $\mathcal{O}$ under $S$ is an open neighborhood of $\mathcal{O}$. $\square$

### 2.3 Proof of Theorem B

We execute the proof in five steps.

#### Step 1: Full-orbit single-step calibration on $K$

Let $\mu \in \mathcal{M}_{\mathrm{erg}}^{\max}(f)$ be any ergodic MME, so $h_\mu(f) = \log L > 0$. Let $\chi_1(\mu) \ge \chi_2(\mu)$ denote the Lyapunov exponents of $\mu$ for $f$. By Ruelle's inequality (*An inequality for the entropy of differentiable maps*, main theorem) applied to $f$ and to $f^{-1}$ on the $2$-dimensional manifold $M$:
- Since $h_\mu(f) > 0$, $f$ has at least one positive exponent, and since $h_\mu(f^{-1}) = h_\mu(f) > 0$, $f^{-1}$ has at least one positive exponent (equivalently, $f$ has at least one negative exponent).
- Because $\dim M = 2$, $\chi_1(\mu) > 0 > \chi_2(\mu)$, and Ruelle's inequality gives
  $$\log L = h_\mu(f) \le \chi_1(\mu) \le \log \sup_{x \in M} \|Df_x\| = \log L, \qquad \log L = h_\mu(f^{-1}) \le -\chi_2(\mu).$$
Thus $\chi_1(\mu) = \log L$ and $\chi_2(\mu) \le -\log L$.

Let $\pi : \mathbb{P}TM \to M$ be the projective tangent bundle (a compact metric space) and $Pf : \mathbb{P}TM \to \mathbb{P}TM$ the projectivized derivative homeomorphism. The continuous bounded function
$$\ell(x, [v]) := \log \frac{\|Df_x v\|}{\|v\|} \le \log L$$
is well-defined on $\mathbb{P}TM$. Let $E^u_x$ be the $1$-dimensional unstable Oseledets subspace, defined and $Df$-equivariant on a $\mu$-full-measure $f$-invariant set. Pushing $\mu$ forward along the measurable map $x \mapsto (x, [E^u_x])$ produces a $Pf$-invariant Borel probability measure $m_\mu$ on $\mathbb{P}TM$ with $\pi_* m_\mu = \mu$. By Birkhoff's ergodic theorem (or bounded convergence),
$$\int_{\mathbb{P}TM} \ell \, dm_\mu = \chi_1(\mu) = \log L, \qquad \text{hence } \int_{\mathbb{P}TM} (\log L - \ell)\,dm_\mu = 0.$$
Since $\log L - \ell \ge 0$ is continuous on $\mathbb{P}TM$, it vanishes identically on $\operatorname{supp}(m_\mu)$: if $\ell(p) < \log L$ at some $p \in \operatorname{supp}(m_\mu)$, then an open neighborhood of $p$ would have strictly positive $m_\mu$-measure and strictly positive deficit $\log L - \ell$, contradiction. Because $m_\mu$ is $Pf$-invariant and $Pf$ is a homeomorphism, $Pf^{\pm 1}(\operatorname{supp}(m_\mu)) = \operatorname{supp}(m_\mu)$.

Define the compact $Pf$-invariant set
$$C := \overline{\bigcup_{\mu \in \mathcal{M}_{\mathrm{erg}}^{\max}(f)} \operatorname{supp}(m_\mu)} \subset \mathbb{P}TM.$$
By continuity of $\ell$, $\ell \equiv \log L$ everywhere on $C$. Since $\pi$ is continuous and $\mathbb{P}TM$ is compact, $\pi(C)$ is compact and contains $\bigcup_\mu \pi(\operatorname{supp}(m_\mu)) = \bigcup_\mu \operatorname{supp}(\mu)$ (since $\pi_* m_\mu = \mu$), hence $\pi(C) = K$. Because $Pf^{\pm 1}(C) = C$, every $x \in K$ admits at least one *full-orbit calibrated line* $[v] \in C \cap \mathbb{P}T_x M$ satisfying
$$\|Df_{f^k x}(Df^k v)\| = L \|Df^k v\| \qquad \text{for every } k \in \mathbb{Z}.$$

#### Step 2: Exclusion of repelling periodic orbits and $L$-conformal full orbits

We claim that $K$ contains no repelling periodic orbit of $f$ (i.e., no attracting periodic orbit of $f^{-1}$). Indeed, let $\mathcal{O}$ be any repelling periodic orbit of $f$, and let $U$ be its open basin of attraction under $f^{-1}$. No point in $U \setminus \mathcal{O}$ is $f^{-1}$-recurrent, while $\mathcal{O}$ is finite (hence carries zero metric entropy). Therefore every ergodic MME $\mu$ (having $h_\mu(f) = \log L > 0$) satisfies $\mu(\mathcal{O}) = 0$ and $\mu(U \setminus \mathcal{O}) = 0$ by Poincaré recurrence, so $\mu(U) = 0$. Since $U$ is open, $\operatorname{supp}(\mu) \subset M \setminus U$ for every $\mu \in \mathcal{M}_{\mathrm{erg}}^{\max}(f)$, and taking the closure gives $K \subset M \setminus U$.

Consequently, $K$ contains **no** full orbit $\{f^k x : k \in \mathbb{Z}\}$ along which $Df_{f^k x}$ is an $L$-scaled isometry ($Df_{f^k x}^* Df_{f^k x} = L^2 I$) for every $k \in \mathbb{Z}$. Otherwise, the orbit closure $\overline{\mathcal{O}(x)} \subset K$ is a nonempty compact $f$-invariant set on which $Df^* Df \equiv L^2 I$ everywhere. By Krylov–Bogolyubov and ergodic decomposition, $\overline{\mathcal{O}(x)}$ carries an $f$-invariant ergodic probability measure $\eta$. For $S = f^{-1}$, $\|DS_y w\| = L^{-1}\|w\|$ for all $y \in \overline{\mathcal{O}(x)}$ and $w \in T_y M$, so both Lyapunov exponents of $(f^{-1}, \eta)$ equal $-\log L < 0$. By Lemma 2.1 (Qu 2021, Theorem 1.1), $\eta$ is supported on an attracting periodic orbit of $f^{-1}$, i.e., a repelling periodic orbit of $f$ contained in $\overline{\mathcal{O}(x)} \subset K$, contradicting $K \subset M \setminus U$.

#### Step 3: Unique calibrated line, orthogonal invariant complement, and dominated splitting

*Approach 1 (Reduction to Bochi–Garibaldi, JÉP 2019, Theorem 6.5).* Consider the continuous linear cocycle $\Phi := Df|_K$ over the compact topological dynamical system $(K, f|_K)$, with maximal top Lyapunov exponent $m := \log L$. By Step 1, $\|Df_x\| \le e^m$ for all $x \in K$ and every ergodic MME attains top exponent $m$, so the ambient Riemannian norm is already an *extremal norm* in the sense of Bochi–Garibaldi (*J. Éc. polytech. Math.* **6** (2019), `doi:10.5802/jep.109`, §6.1–6.4; note that fiber bunching is **not** assumed in §6). The closed extremal set $M_1 \subset K$ contains $\operatorname{supp}(\mu)$ for every ergodic MME $\mu$, so $M_1 = K$. We claim $M_2 = \emptyset$: if $M_2 \neq \emptyset$, then by Eq. (6.3) of Bochi–Garibaldi there exists an $f$-invariant probability measure on $K$ whose top two average Lyapunov exponents both equal $m$; since every ergodic component has both exponents $\le m$, a typical ergodic component $\eta$ has both Lyapunov exponents equal to $m = \log L > 0$. Applying Lemma 2.1 (Qu Theorem 1.1) to $(f^{-1}, \eta)$ gives a repelling periodic orbit in $K$, contradicting Step 2. Applying Bochi–Garibaldi Theorem 6.5 with $p = 1$ and $Y = K$ immediately gives a dominated splitting $T_K M = F \oplus E$ with single-step calibration $\|Df_x|_{F_x}\| = L$ on $K$.

*Approach 2 (Self-contained elementary surface proof).* Suppose a point $x \in K$ possessed two distinct full-orbit calibrated lines $[v_1] \neq [v_2]$ in $C \cap \mathbb{P}T_x M$. Since $Df^k_x$ is invertible for every $k \in \mathbb{Z}$, $Df^k_x v_1$ and $Df^k_x v_2$ remain linearly independent at every iterate $k \in \mathbb{Z}$, and both realize the maximum singular value $L$ of $Df_{f^k x}$, hence both lie in the $L^2$-eigenspace of $Df_{f^k x}^* Df_{f^k x}$. In dimension $2$, this forces $Df_{f^k x}^* Df_{f^k x} = L^2 I$ for every $k \in \mathbb{Z}$, contradicting Step 2.

Therefore the compact projection $\pi|_C : C \to K$ is a continuous bijection from a compact space to a Hausdorff space, hence a homeomorphism. Its inverse defines a unique continuous $Df$-invariant line subbundle $F \subset T_K M$ with $\|Df_x|_{F_x}\| = L$ for all $x \in K$.

Let $E := F^\perp \subset T_K M$ be the continuous orthogonal complement. For any $x \in K$, $v \in F_x \setminus \{0\}$, and $u \in E_x$, since $v$ is an $L^2$-eigenvector of the symmetric operator $Df_x^* Df_x$,
$$\langle Df_x u, Df_x v \rangle = \langle u, Df_x^* Df_x v \rangle = L^2 \langle u, v \rangle = 0.$$
Because $Df_x$ is invertible and $\dim M = 2$, $Df_x(E_x) = E_{f x}$, so $E$ is $Df$-invariant. Moreover, because $Df_x$ maps the orthonormal basis $(e_F, e_E)$ to orthogonal vectors of lengths $L$ and $b(x) := \|Df_x|_{E_x}\|$, we have
$$|\det Df_x| = L \cdot b(x), \qquad b(x) = \frac{|\det Df_x|}{L} \in (0, L],$$
which is continuous and strictly positive on $K$.

Set $a(x) := b(x)/L \in (0, 1]$. We claim there exist $N \ge 1$ and $q \in (0, 1)$ such that
$$\sup_{x \in K} \prod_{j=0}^{N-1} a(f^j x) \le q.$$
Suppose to the contrary that this supremum equals $1$ for every $N \ge 1$. Since $K$ is compact and $a \le 1$ is continuous, for each $m \ge 1$ there exists $y_m \in K$ such that $\prod_{j=-m}^{m} a(f^j y_m) = 1$, forcing $a(f^j y_m) = 1$ for all $|j| \le m$. Extracting a convergent subsequence $y_{m_\ell} \to y_* \in K$ gives $a(f^k y_*) = 1$ for every $k \in \mathbb{Z}$, i.e., $b(f^k y_*) = L$ for every $k \in \mathbb{Z}$. Since both singular values of $Df_{f^k y_*}$ then equal $L$, $Df_{f^k y_*}^* Df_{f^k y_*} = L^2 I$ along the full orbit of $y_* \in K$, contradicting Step 2. Thus such $N \ge 1$ and $q \in (0, 1)$ exist. For every $n \ge 0$ and $x \in K$, dropping at most $N - 1$ factors $\le 1$ gives
$$\frac{\|Df^n|_{E_x}\|}{\|Df^n|_{F_x}\|} = \prod_{j=0}^{n-1} \frac{b(f^j x)}{L} \le q^{\lfloor n/N \rfloor},$$
establishing the dominated splitting $T_K M = F \oplus E$.

#### Step 4: Transverse exponent ceiling $\beta \le 0$ and uniform hyperbolicity when $\beta < 0$

Let $\nu \in \mathcal{M}_{\mathrm{erg}}(f|_K)$ be any ergodic invariant probability measure supported on $K$. Since $T_K M = F \oplus E$ is a continuous $Df$-invariant orthogonal splitting into $1$-dimensional subbundles, the two Lyapunov exponents of $(f, \nu)$ are
$$\chi_F(\nu) = \log L > 0, \qquad \chi_E(\nu) = \int_K \log b \, d\nu.$$
If $\int_K \log b \, d\nu > 0$, then both Lyapunov exponents of $(f, \nu)$ are strictly positive, so both Lyapunov exponents of $(f^{-1}, \nu)$ are strictly negative. By Lemma 2.1 (Qu Theorem 1.1), $\nu$ would be supported on a repelling periodic orbit of $f$ in $K$, contradicting Step 2. Hence $\int_K \log b\,d\nu \le 0$ for every ergodic $\nu \in \mathcal{M}_{\mathrm{erg}}(f|_K)$, and by ergodic decomposition for every $\nu \in \mathcal{M}(f|_K)$. Because $\mathcal{M}(f|_K)$ is weak-* compact and $\log b$ is continuous on $K$, the maximum $\beta := \max_{\nu \in \mathcal{M}(f|_K)} \int_K \log b\,d\nu \le 0$ is attained at an extreme point, i.e., by an ergodic measure $\nu_* \in \mathcal{M}_{\mathrm{erg}}(f|_K)$.

Now assume $\beta < 0$, and pick $c \in (\beta, 0)$. We claim there exists $n_0 \ge 1$ such that
$$\sup_{x \in K} \frac{1}{n} \sum_{j=0}^{n-1} \log b(f^j x) \le c \qquad \text{for all } n \ge n_0.$$
Otherwise, there exist $n_k \to \infty$ and $x_k \in K$ with $n_k^{-1} \sum_{j=0}^{n_k-1} \log b(f^j x_k) > c$. Any weak-* accumulation point $\tilde{\nu}$ of the empirical measures $\frac{1}{n_k}\sum_{j=0}^{n_k-1} \delta_{f^j x_k}$ is an $f$-invariant probability measure supported on $K$ satisfying $\int_K \log b\,d\tilde{\nu} \ge c > \beta$, contradicting the definition of $\beta$. Consequently, $\|Df^n|_{E_x}\| = \exp(\sum_{j=0}^{n-1} \log b(f^j x)) \le e^{cn}$ for all $n \ge n_0$ and $x \in K$, while $\|Df^n|_{F_x}\| = L^n$ with $L > 1$. Thus $K$ is a compact uniformly hyperbolic invariant set for $f$.

#### Step 5: Surface local-product embedding (da Luz) and finite global MME count (Bowen / Parry uniqueness)

An arbitrary compact hyperbolic invariant set need not be a basic set. However, on $K$ the restricted non-wandering set satisfies $\Omega(f|_K) = K$: for any $x \in K$ and any relative open neighborhood $V \subset K$ of $x$, by definition of $K$ there exists an ergodic MME $\mu$ such that $V \cap \operatorname{supp}(\mu) \neq \emptyset$, hence $\mu(V) > 0$. By Poincaré recurrence, $\mu$-a.e. point of $V$ returns to $V$, so $V$ contains a non-wandering point of $f|_K$. Since $\Omega(f|_K)$ is closed in $K$, $\Omega(f|_K) = K$.

Because $M$ is a closed **surface**, $f \in \mathrm{Diff}^1(M)$, and $K$ is a compact uniformly hyperbolic invariant set with $\Omega(f|_K) = K$, we invoke **Adriana da Luz** (`arXiv:1305.3567`, Theorem C p. 3 and Theorem 6.10 p. 18; published in *Discrete Contin. Dyn. Syst.* (2017), `doi:10.3934/dcds.2017166`): for any neighborhood of $K$, there exists a compact uniformly hyperbolic invariant set $H \supset K$ with **local product structure** (equivalently, $H$ is locally maximal; pure $C^1$ regularity suffices for the local stable/unstable manifold theory of uniformly hyperbolic sets, and neither zero-dimensionality nor isolation of $K$ is required by Theorem C / Theorem 6.10).

By Smale's spectral decomposition for compact uniformly hyperbolic sets with local product structure (no global Axiom A assumption on $M$ is needed), the non-wandering set of $f|_H$ decomposes into finitely many pairwise disjoint compact topologically transitive basic sets:
$$\Omega(f|_H) = \bigsqcup_{j=1}^{m} \Lambda_j.$$
Each basic set $\Lambda_j$ is locally maximal and uniformly hyperbolic, and admits a cyclic spectral decomposition $\Lambda_j = \bigsqcup_{k=0}^{p_j - 1} \Lambda_{j,k}$ ($f(\Lambda_{j,k}) = \Lambda_{j, k+1 \bmod p_j}$) such that $f^{p_j}|_{\Lambda_{j,0}}$ is topologically mixing. By Bowen's Markov partition construction for locally maximal uniformly hyperbolic sets, $f^{p_j}|_{\Lambda_{j,0}}$ is a finite-to-one continuous factor of a topologically mixing subshift of finite type $\Sigma_j$ (no Hölder derivative assumption is needed; for the zero potential $\phi \equiv 0$, every constant potential is trivially Hölder). Since finite-to-one factor maps have zero fiber topological entropy, any ergodic MME of $f^{p_j}|_{\Lambda_{j,0}}$ lifts to an ergodic MME of $\Sigma_j$, which is unique (the Parry measure). Averaging the $p_j$ cyclic pushforwards of this unique measure yields that each basic set $\Lambda_j$ admits a **unique** ergodic MME $\nu_j$ (see Bowen, *Trans. Amer. Math. Soc.* **154** (1971), 377–397, `doi:10.1090/S0002-9947-1971-0282372-0`; Bowen, *Lecture Notes in Math.* **470**, Springer, 1975, `doi:10.1007/BFb0081279`; and Climenhaga–Pesin–Zelerowicz, §4, Theorem 4.7(2) for the zero-potential case on transitive locally maximal hyperbolic sets).

Now let $\mu \in \mathcal{M}_{\mathrm{erg}}^{\max}(f)$ be any global ergodic MME. Then $\operatorname{supp}(\mu) \subset K \subset H$. By Poincaré recurrence, $\operatorname{supp}(\mu) \subset \Omega(f|_H)$; by ergodicity of $\mu$ and disjointness of the compact invariant sets $\Lambda_1, \dots, \Lambda_m$, there exists a unique index $j \in \{1, \dots, m\}$ with $\operatorname{supp}(\mu) \subset \Lambda_j$. Hence
$$h_{\mathrm{top}}(f) = h_\mu(f) \le h_{\mathrm{top}}(f|_{\Lambda_j}) \le h_{\mathrm{top}}(f|_H) \le h_{\mathrm{top}}(f),$$
forcing $h_\mu(f) = h_{\mathrm{top}}(f|_{\Lambda_j})$. Therefore $\mu$ is an ergodic MME of $f|_{\Lambda_j}$, so $\mu = \nu_j$. Consequently $|\mathcal{M}_{\mathrm{erg}}^{\max}(f)| \le m < \infty$.

Finally, if $|\mathcal{M}_{\mathrm{erg}}^{\max}(f)| = \infty$, Step 5 forces $\beta = 0$. Let $\nu \in \mathcal{M}_{\mathrm{erg}}(f|_K)$ be an ergodic measure attaining $\int_K \log b\,d\nu = 0$. Its Lyapunov exponents for $f$ are $(\log L, 0)$, hence its Lyapunov exponents for $f^{-1}$ are $(-\log L, 0)$ (no positive exponent). By Ruelle's inequality for $f^{-1}$, $h_\nu(f) = h_\nu(f^{-1}) \le 0$, so $h_\nu(f) = 0$. In contrast, every ergodic MME $\mu$ satisfies $\int_K \log b\,d\mu = \chi_2(\mu) \le -\log L < 0$ by Step 1; by continuity of $\log b$ on $K$, every weak-* limit $\tilde{\mu}$ of global ergodic MMEs still satisfies $\int_K \log b\,d\tilde{\mu} \le -\log L < 0$, so $\nu$ cannot be a weak-* limit of global MMEs. $\square$

**Remark 2.2 (Non-accumulation at an identity fixed point and scope boundaries).**
1. If $p \in M$ is a fixed point with $Df_p = I$, then $\|Df_p\| = 1 < L$, whereas $\|Df_x\| = L$ everywhere on $K$; thus $p \notin K$. (Even without assuming $h_{\mathrm{top}} = \log L$, a family of horseshoes shrinking into a point $p$ with $Df_p = I$ has $h_\mu \le 2 \log^+ \sup_{\text{horseshoe}} \|Df\| \to 0$ by Ruelle's inequality, though general $K$ need not shrink to a single point.)
2. Because global SPR only constrains ergodic measures with entropy $h_\mu > h_0$, the existence of the zero-entropy transverse neutral measure $\nu$ in Theorem B(3) does **not** by itself contradict SPR.
3. Step 1 depends strictly on the literal single-step equality $h_{\mathrm{top}}(f) = \log \mathrm{Lip}(f)$ and does not automatically carry over to the asymptotic threshold $h_{\mathrm{top}}(f) = R_+(f)$ or to dimensions $d \ge 3$ (where Ruelle's inequality bounds entropy by the sum of all positive Lyapunov exponents).

---

## 3. Theorem C: Quantitative Atomic Quota for Unoriented $C^1$ Circle Skew Products

### 3.1 Setting and Statement of Theorem C

Let $(X, d_X)$ be a compact metric space, let $T : X \to X$ be a homeomorphism, and let $S^1 := \mathbb{R}/\mathbb{Z}$ carry the standard unit-circumference metric $d_{S^1}(t, u) = \min_{k \in \mathbb{Z}} |t - u - k| \in [0, 1/2]$. Consider a $C^1$-fibered circle skew product
$$F : X \times S^1 \to X \times S^1, \qquad F(x, t) = \bigl(Tx,\, g_x(t)\bigr),$$
where $x \mapsto g_x \in \mathrm{Diff}^1(S^1)$ is continuous in the $C^1$ topology. We make **no** assumption of invariant-graph continuity and **no** assumption that $g_x$ preserves orientation: the orientation sign $s_x := \operatorname{sgn}(g_x'(t)) \in \{-1, +1\}$ is constant in $t \in S^1$ for each $x \in X$ and continuous in $x$, but may take both values $+1$ and $-1$ on different components of $X$.

Fix a $T$-invariant ergodic Borel probability measure $\mu$ on $X$. Define the continuous bounded fiber derivative potential $\varphi : X \times S^1 \to \mathbb{R}$, its maximal fiber oscillation $D$, and its fiber modulus of continuity $\omega(\delta)$ by
$$\varphi(x, t) := \log |g_x'(t)|, \qquad D := \sup_{x \in X} \left(\max_{t \in S^1} \varphi(x, t) - \min_{t \in S^1} \varphi(x, t)\right),$$
$$\omega(\delta) := \sup_{\substack{x \in X \\ d_{S^1}(t, u) \le \delta}} |\varphi(x, t) - \varphi(x, u)| \qquad (\delta > 0).$$
Since $X \times S^1$ is compact and $\varphi$ is continuous, $\|\varphi\|_\infty < \infty$, $0 \le D < \infty$, and $\lim_{\delta \downarrow 0} \omega(\delta) = 0$.

For a threshold $\chi > 0$, let $\mathcal{L}_\chi(\mu)$ denote the family of all $F$-invariant ergodic Borel probability measures $\eta$ on $X \times S^1$ with projection $\pi_* \eta = \mu$ whose fiber Lyapunov exponent satisfies
$$|\chi_{\mathrm{fib}}(\eta)| := \left|\int_{X \times S^1} \varphi \, d\eta\right| \ge \chi.$$

**Theorem C.** *Fix $\chi > 0$.*
1. *(Degenerate $D = 0$ boundary)* *If $D = 0$, then $|g_x'(t)| \equiv 1$ everywhere on $X \times S^1$, so $\varphi \equiv 0$ and $\mathcal{L}_\chi(\mu) = \emptyset$.*
2. *(Uniform fiberwise atomicity and disjointness)* *Every $\eta \in \mathcal{L}_\chi(\mu)$ is fiberwise uniformly atomic with an integer degree $d(\eta) \in \mathbb{Z}_{\ge 1}$: for $\mu$-a.e. $x \in X$, the conditional measure $\eta_x$ of $\eta$ on $\{x\} \times S^1$ is the uniform probability measure on a finite set $A_\eta(x) \subset S^1$ of cardinality $d(\eta)$. Distinct lifts $\eta_1 \neq \eta_2$ in $\mathcal{L}_\chi(\mu)$ satisfy $A_{\eta_1}(x) \cap A_{\eta_2}(x) = \emptyset$ for $\mu$-a.e. $x \in X$.*
3. *(Modulus-of-continuity atomic quota)* *Assume $D > 0$. Then for every $\delta \in (0, 1/2)$ with $\omega(\delta) \le \chi/2$, the collection $\mathcal{L}_\chi(\mu)$ is finite and satisfies*
   $$\sum_{\eta \in \mathcal{L}_\chi(\mu)} d(\eta) \le \frac{2D}{\delta \chi}.$$
   *More sharply, for every $\delta \in (0, 1/2)$ with $\omega(\delta) < \chi$, whenever $\mathcal{L}_\chi(\mu) \neq \emptyset$ we automatically have $D \ge \chi > \omega(\delta)$ and*
   $$\sum_{\eta \in \mathcal{L}_\chi(\mu)} d(\eta) \le \frac{D - \omega(\delta)}{\delta\bigl(\chi - \omega(\delta)\bigr)}.$$

### 3.2 Three-Layer Proof Architecture and Prior-Art Attribution

To maintain transparent attribution, we separate the proof of Theorem C into three distinct layers:
- **Layer 1 (Atomicity of nonzero-exponent lifts)**: Preceded by Ruelle–Wilkinson (*Absolutely singular dynamical foliations*, Theorem II, under stronger regularity/integrability) and proved in the $C^1$ equicontinuous setting by **Qu (*J. Appl. Anal. Comput.* **11** (2021), no. 3, pp. 1602–1603, Theorem 1.2)**; we also give a self-contained direct proof via random contracting short arcs and relative self-coupling, together with the explicit construction of a common $T$-invariant full-measure base set for arbitrary finite batches.
- **Layer 2 (Unoriented two-sided neighbor-arc extension and $L^1$-free truncated coboundary)**: Uses a flag extension $S(x, t, \sigma) = (Tx, g_x(t), s_x \sigma)$ and $1$-Lipschitz truncations $\max(\log l, -n)$ to prove $\int \log(l'/l)\,d\gamma_i = 0$ without assuming $\log l \in L^1$.
- **Layer 3 (Joint circle-packing atomic quota)**: Pools all atoms across an arbitrary finite subcollection of $\mathcal{L}_\chi(\mu)$ on every fiber so that their oriented neighbor arcs jointly tile $S^1$, deriving the uniform quantitative bound $\sum d_i \le 2D/(\delta\chi)$ without assuming countability of $\mathcal{L}_\chi(\mu)$ a priori.

#### Proof of Theorem C

**Part 1 ($D = 0$ boundary).** If $D = 0$, then for each $x \in X$ the continuous positive function $|g_x'(t)|$ is independent of $t \in S^1$. Since $g_x$ is a circle diffeomorphism of degree $\pm 1$, $\int_{S^1} |g_x'(t)|\,dt = 1$, forcing $|g_x'(t)| \equiv 1$ for all $(x, t)$. Thus $\varphi \equiv 0$, so $|\int \varphi\,d\eta| = 0 < \chi$ for every lift $\eta$, and $\mathcal{L}_\chi(\mu) = \emptyset$. Assume $D > 0$ henceforth.

**Part 2 (Layer 1: Atomicity, uniform weights, disjointness, and common full-measure base set).** Let $\eta \in \mathcal{L}_\chi(\mu)$. By compactness of $X$ and $C^1$ continuity of $x \mapsto g_x$, the families $\{g_x\}_{x \in X}$ and $\{|g_x'|\}_{x \in X}$ are equicontinuous on $S^1$ with $\inf_{X \times S^1} |g_x'| > 0$, and the same holds for the inverse family $\{g_{T^{-1}x}^{-1}\}_{x \in X}$ (since $(g_{T^{-1}x}^{-1})'(u) = 1/g_{T^{-1}x}'(g_{T^{-1}x}^{-1}(u))$). By **Qu (2021, Theorem 1.2)** applied to $F$ when $\chi_{\mathrm{fib}}(\eta) < 0$ and to $F^{-1}$ when $\chi_{\mathrm{fib}}(\eta) > 0$, the Rokhlin disintegration $\{\eta_x\}_{x \in X}$ (defined and equivariant $(g_x)_* \eta_x = \eta_{Tx}$ on a $T$-invariant $\mu$-full-measure Borel set) is supported on a constant finite number of points on $\mu$-a.e. fiber.

*Self-contained direct proof of Layer 1.* Replacing $F$ by $F^{-1}$ if $\chi_{\mathrm{fib}}(\eta) > 0$, assume without loss of generality that $\chi_{\mathrm{fib}}(\eta) = -a < 0$. Choose $c \in (0, a/2)$ and, by uniform continuity of $\varphi$, pick $\rho \in (0, 1/4)$ such that $\omega(\rho) < c$. By Birkhoff's ergodic theorem, for $\eta$-a.e. $(x, t)$, $n^{-1}\sum_{j=0}^{n-1} \varphi(F^j(x, t)) \to -a < -2c$, so there exists $C = C(x, t) \ge 1$ such that
$$\prod_{j=0}^{n-1} |g_{T^j x}'(t_j)| \le C e^{-2cn} \qquad \text{for all } n \ge 0, \qquad (T^j x, t_j) := F^j(x, t).$$
For any $u \in S^1$ with $d_{S^1}(u, t) < \rho/C$, let $J_0$ be the shortest closed arc joining $t$ and $u$, of length $|J_0| = d_{S^1}(u, t) < \rho/C$. Inductively, if $J_k := g_x^{(k)}(J_0)$ has length $|J_k| < \rho$ for $0 \le k < n$, then every point $w \in J_k$ satisfies $d_{S^1}(w, t_k) \le |J_k| < \rho$, hence $|g_{T^k x}'(w)| \le e^c |g_{T^k x}'(t_k)|$. Integrating along $J_k$ yields
$$|J_n| \le \left(\prod_{k=0}^{n-1} e^c |g_{T^k x}'(t_k)|\right) |J_0| \le C e^{-cn}\,|J_0| < \rho,$$
closing the induction and proving $d_{S^1}(g_x^{(n)}(u), g_x^{(n)}(t)) \le C e^{-cn} d_{S^1}(u, t) \to 0$ as $n \to \infty$.

Now form the relative self-coupling $\widehat{\eta} := \int_X (\eta_x \otimes \eta_x)\,d\mu(x)$ on the fibered product $X \times S^1 \times S^1$. By equivariance $(g_x)_* \eta_x = \eta_{Tx}$, $\widehat{\eta}$ is invariant under $\widehat{F}(x, t, u) := (Tx, g_x(t), g_x(u))$. By Poincaré recurrence, $\widehat{\eta}$-a.e. triple $(x, t, u)$ is $\widehat{F}$-recurrent; if $u \neq t$, recurrence to an open neighborhood separated from the fiber diagonal $\{t = u\}$ forbids $d_{S^1}(g_x^{(n)}(u), g_x^{(n)}(t)) \to 0$. By Fubini's theorem, for $\eta$-a.e. $(x, t)$, we have $\eta_x(B_{S^1}(t, \rho/C(x, t)) \setminus \{t\}) = 0$. Since $\eta$-a.e. $(x, t)$ satisfies $t \in \operatorname{supp}(\eta_x)$, we obtain $\eta_x(\{t\}) > 0$ for $\eta$-a.e. $(x, t)$.

Because $(g_x)_* \eta_x = \eta_{Tx}$ and $g_x$ is bijective, the measurable function $(x, t) \mapsto \eta_x(\{t\})$ is $F$-invariant on a full-measure set. By ergodicity of $\eta$, it equals a positive constant $w > 0$ $\eta$-a.e. Since $\eta_x(S^1) = 1$ and $\eta_x$ assigns weight $w$ to $\eta_x$-a.e. point, $d(\eta) := 1/w$ must be a positive integer, and for $\mu$-a.e. $x \in X$, $\eta_x$ is the uniform probability measure on a finite set $A_\eta(x) \subset S^1$ of size $d(\eta)$.

For any two lifts $\eta_1, \eta_2 \in \mathcal{L}_\chi(\mu)$, the set of shared atoms $E_{12} := \{(x, t) : t \in A_{\eta_1}(x) \cap A_{\eta_2}(x)\}$ is measurable and $F$-invariant (up to $\mu$-null fibers). If $\mu(\pi(E_{12})) > 0$, then both $\eta_1(E_{12}) > 0$ and $\eta_2(E_{12}) > 0$; ergodicity of $\eta_1$ and $\eta_2$ forces $\eta_1(E_{12}) = \eta_2(E_{12}) = 1$, hence $A_{\eta_1}(x) = A_{\eta_2}(x)$ for $\mu$-a.e. $x$, and uniform atomic weights force $\eta_{1,x} = \eta_{2,x}$ for $\mu$-a.e. $x$, so $\eta_1 = \eta_2$. Thus distinct lifts have $\mu$-a.e. disjoint atomic fibers.

Now fix an **arbitrary finite subcollection** $\{\eta_1, \dots, \eta_k\} \subset \mathcal{L}_\chi(\mu)$ of distinct lifts, with atomic degrees $d_i := d(\eta_i)$. By intersecting the full-measure equivariant disintegration sets of $\eta_1, \dots, \eta_k$, intersecting with the complement of the $\mu$-null sets $\{x : A_{\eta_i}(x) \cap A_{\eta_j}(x) \neq \emptyset\}$ ($1 \le i < j \le k$), and intersecting across all integer iterates $T^m$ ($m \in \mathbb{Z}$), we obtain a **single $T$-invariant Borel set $X_0 \subset X$ with $\mu(X_0) = 1$** such that for every $x \in X_0$:
1. each $\eta_{i,x}$ is uniformly supported on $A_i(x) := A_{\eta_i}(x)$ of exact cardinality $d_i$;
2. $A_1(x), \dots, A_k(x)$ are pairwise disjoint;
3. $g_x(A_i(x)) = A_i(Tx)$ for every $i \in \{1, \dots, k\}$.

**Part 3 (Layer 2: Unoriented two-sided neighbor arcs and $L^1$-free truncated coboundary).** For each $x \in X_0$, let
$$\mathcal{A}(x) := \bigsqcup_{i=1}^{k} A_i(x) \subset S^1, \qquad M := |\mathcal{A}(x)| = \sum_{i=1}^{k} d_i \ge 1.$$
By choosing a fixed cut point on $S^1$ to identify $S^1$ with $[0, 1)$, the finite sets $A_i(x)$ and $\mathcal{A}(x)$ admit measurable cyclic orderings on $X_0$. For each $x \in X_0$, $t \in \mathcal{A}(x)$, and side flag $\sigma \in \{-1, +1\}$, define $I(x, t, \sigma) \subset S^1$ to be the oriented open arc starting at $t$ and proceeding in direction $\sigma$ up to the **next** point of $\mathcal{A}(x)$, with arc length $l(x, t, \sigma) \in (0, 1]$. Specifically:
- if $M \ge 2$, $I(x, t, \sigma)$ is the unique open connected component of $S^1 \setminus \mathcal{A}(x)$ having $t$ as its initial endpoint in direction $\sigma$, and $l(x, t, \sigma) \in (0, 1)$;
- if $M = 1$ (so $\mathcal{A}(x) = \{t\}$ is a singleton), $I(x, t, \sigma) := S^1 \setminus \{t\}$ wraps once around the entire circle in direction $\sigma$, and $l(x, t, \sigma) = 1$.

Consider the orientation-tracking flag extension on $X_0 \times S^1 \times \{-1, +1\}$:
$$S(x, t, \sigma) := \bigl(Tx,\; g_x(t),\; s_x \sigma\bigr), \qquad s_x := \operatorname{sgn}(g_x') \in \{-1, +1\}.$$
For each $i \in \{1, \dots, k\}$, define the probability measure $\gamma_i := \eta_i \otimes \frac{1}{2}(\delta_{-1} + \delta_{+1})$. Since $s_x \in \{-1, +1\}$ depends only on $x$ and multiplication by $\pm 1$ preserves the uniform distribution on $\{-1, +1\}$, each $\gamma_i$ is $S$-invariant.

Because $g_x$ is a circle diffeomorphism mapping $\mathcal{A}(x)$ bijectively onto $\mathcal{A}(Tx)$ while preserving cyclic orientation when $s_x = +1$ and reversing it when $s_x = -1$, $g_x$ maps the oriented arc $I(x, t, \sigma)$ diffeomorphically onto the oriented neighbor arc $I(S(x, t, \sigma))$ (including the singleton case $M = 1$, where $g_x(S^1 \setminus \{t\}) = S^1 \setminus \{g_x(t)\}$). Lifting $g_x$ to a diffeomorphism of $\mathbb{R}$, the image arc length $l'(x, t, \sigma) := l(S(x, t, \sigma))$ obeys the exact integral formula
$$l'(x, t, \sigma) = \int_{I(x, t, \sigma)} |g_x'(u)|\,du$$
(when $M = 1$, $\int_{S^1} |g_x'(u)|\,du = |\deg(g_x)| = 1 = l'$).

Define on the full-measure domain $\{(x, t, \sigma) : x \in X_0,\, t \in \mathcal{A}(x),\, \sigma = \pm 1\}$ the measurable functions
$$a := \log l \in (-\infty, 0], \qquad b := a \circ S, \qquad c := b - a = \log\frac{l'}{l}.$$
Because $l'/l = |I(x, t, \sigma)|^{-1}\int_{I(x, t, \sigma)} |g_x'(u)|\,du$ lies between $\min_{S^1} |g_x'|$ and $\max_{S^1} |g_x'|$, we have the uniform bound
$$|c(x, t, \sigma)| \le \|\varphi\|_\infty < \infty$$
everywhere, **without requiring $a = \log l \in L^1(\gamma_i)$**. For each integer $n \ge 1$, introduce the bounded truncation
$$a_n := \max(a, -n) \in [-n, 0] \subset L^\infty(\gamma_i).$$
Since $\gamma_i$ is $S$-invariant and $a_n \in L^1(\gamma_i)$,
$$\int (a_n \circ S - a_n)\,d\gamma_i = 0 \qquad \text{for every } n \ge 1.$$
Because $u \mapsto \max(u, -n)$ is $1$-Lipschitz on $\mathbb{R}$, we have the uniform integrable domination
$$|a_n \circ S - a_n| = |\max(b, -n) - \max(a, -n)| \le |b - a| = |c| \le \|\varphi\|_\infty,$$
and since $a(x, t, \sigma), b(x, t, \sigma) > -\infty$ pointwise on the domain, $a_n \circ S - a_n \to b - a = c$ pointwise as $n \to \infty$. By the dominated convergence theorem,
$$\int \log\frac{l'}{l}\,d\gamma_i = \int c\,d\gamma_i = \lim_{n \to \infty} \int (a_n \circ S - a_n)\,d\gamma_i = 0 \qquad (i = 1, \dots, k).$$

**Part 4 (Layer 3: Joint circle-packing modulus-of-continuity quota).** Fix any $\delta \in (0, 1/2)$ with $\omega(\delta) < \chi$. For every $(x, t, \sigma)$ in our full-measure domain, the average $l'/l$ of the continuous positive function $|g_x'|$ over $I(x, t, \sigma)$ lies between $\min_{\overline{I(x, t, \sigma)}} |g_x'|$ and $\max_{\overline{I(x, t, \sigma)}} |g_x'|$, so
$$\min_{u \in \overline{I(x, t, \sigma)}} \varphi(x, u) \le \log\frac{l'(x, t, \sigma)}{l(x, t, \sigma)} \le \max_{u \in \overline{I(x, t, \sigma)}} \varphi(x, u)$$
(no measurable selection of a mean-value point is needed). Consequently:
- If $l(x, t, \sigma) \le \delta$, then every $u \in \overline{I(x, t, \sigma)}$ satisfies $d_{S^1}(t, u) \le l(x, t, \sigma) \le \delta$, hence
  $$\left|\varphi(x, t) - \log\frac{l'(x, t, \sigma)}{l(x, t, \sigma)}\right| \le \omega(\delta).$$
- For arbitrary $l(x, t, \sigma) \in (0, 1]$ (in particular whenever $l > \delta$, including the singleton case $l = 1$),
  $$\left|\varphi(x, t) - \log\frac{l'(x, t, \sigma)}{l(x, t, \sigma)}\right| \le D.$$

Let $p_i := \gamma_i(\{l > \delta\}) \in [0, 1]$. Using $\int \varphi\,d\gamma_i = \int \varphi\,d\eta_i$ and $\int \log(l'/l)\,d\gamma_i = 0$, we obtain
$$\chi \le \left|\int \varphi\,d\eta_i\right| = \left|\int \left(\varphi - \log\frac{l'}{l}\right)\,d\gamma_i\right| \le (1 - p_i)\,\omega(\delta) + D\,p_i.$$
In particular, since $\omega(\delta) < \chi$ and $p_i \le 1$, necessarily $D \ge \chi > \omega(\delta)$ and
$$p_i \ge \frac{\chi - \omega(\delta)}{D - \omega(\delta)}.$$
Moreover, if $\omega(\delta) \le \chi/2$, dropping $-\omega(\delta) p_i \le 0$ directly gives $\chi \le \chi/2 + D p_i$, hence $p_i \ge \chi/(2D)$. By Markov's inequality,
$$\int l\,d\gamma_i \ge \delta\,p_i \ge \frac{\delta(\chi - \omega(\delta))}{D - \omega(\delta)} \qquad \left(\text{and } \int l\,d\gamma_i \ge \frac{\delta \chi}{2D} \text{ when } \omega(\delta) \le \frac{\chi}{2}\right).$$

On the other hand, for every $x \in X_0$ and each fixed side $\sigma \in \{-1, +1\}$, the oriented neighbor arcs $\{I(x, t, \sigma) : t \in \mathcal{A}(x)\}$ are pairwise disjoint open arcs tiling $S^1 \setminus \mathcal{A}(x)$, so their lengths sum identically to $1$ (also when $M = 1$, where the single arc has length $1$). Averaging over $\sigma \in \{-1, +1\}$ still yields $1$:
$$\frac{1}{2}\sum_{\sigma \in \{-1, +1\}} \sum_{i=1}^{k} \sum_{t \in A_i(x)} l(x, t, \sigma) = 1 \qquad \text{for every } x \in X_0.$$
Because $\eta_{i,x}(\{t\}) = 1/d_i$ for every $t \in A_i(x)$, multiplying by $d_i/d_i$ and integrating over $x \in X_0$ with respect to $\mu$ yields the exact circle-packing identity
$$1 = \int_{X_0} \sum_{i=1}^{k} d_i \left(\frac{1}{2}\sum_{\sigma \in \{-1, +1\}} \frac{1}{d_i}\sum_{t \in A_i(x)} l(x, t, \sigma)\right) d\mu(x) = \sum_{i=1}^{k} d_i \int l\,d\gamma_i.$$
Combining this identity with the lower bound on $\int l\,d\gamma_i$ gives, for **every** finite subcollection $\{\eta_1, \dots, \eta_k\} \subset \mathcal{L}_\chi(\mu)$,
$$\sum_{i=1}^{k} d_i \le \frac{D - \omega(\delta)}{\delta\bigl(\chi - \omega(\delta)\bigr)} \qquad \left(\text{and } \sum_{i=1}^{k} d_i \le \frac{2D}{\delta \chi} \text{ whenever } \omega(\delta) \le \frac{\chi}{2}\right).$$
Since each $d_i \ge 1$ and the right-hand side is independent of the finite subcollection, $\mathcal{L}_\chi(\mu)$ itself must be finite (without assuming countability beforehand) and satisfy both inequalities. $\square$

### 3.3 Corollary C.1: Zero Relative Fiber Entropy and Exclusion of Globally SPR $C^1$ Circle Skew Products

**Lemma 3.1 (Zero circle-fiber topological entropy with orientation reversals).** *For every $x \in X$, the fiber topological entropy vanishes: $h_{\mathrm{top}}(F, \{x\} \times S^1) = 0$.*

*Proof.* Fix $x \in X$, $n \ge 1$, and $\varepsilon \in (0, 1/2)$. For each $j \ge 0$, write $g_x^{(j)} := g_{T^{j-1}x} \circ \cdots \circ g_x \in \mathrm{Diff}^1(S^1)$ (with $g_x^{(0)} = \mathrm{id}_{S^1}$). Let $E \subset S^1$ be an $(n, \varepsilon)$-separated set in the fiber $\{x\} \times S^1$, meaning that for all distinct $t, u \in E$ there exists $j \in \{0, \dots, n-1\}$ with $d_{S^1}(g_x^{(j)}(t), g_x^{(j)}(u)) \ge \varepsilon$. Set $m := |E|$. If $m \le 1$, then $m \le \max(1, n\lfloor 1/\varepsilon \rfloor)$ trivially.

Assume $m \ge 2$, and list $E = \{t_0, t_1, \dots, t_{m-1}\}$ in cyclic counter-clockwise order around $S^1$. The points of $E$ partition $S^1 \setminus E$ into $m$ pairwise disjoint open counter-clockwise arcs $J_r = (t_r, t_{r+1 \bmod m})$ ($0 \le r < m$). (When $m = 2$, $J_0$ and $J_1$ are the two complementary open arcs sharing endpoints $\{t_0, t_1\}$, and remain pairwise disjoint.) For each $r \in \{0, \dots, m-1\}$, because $t_r \neq t_{r+1 \bmod m}$ are $(n, \varepsilon)$-separated, choose a witness time $j_r \in \{0, \dots, n-1\}$ such that
$$d_{S^1}\bigl(g_x^{(j_r)}(t_r),\, g_x^{(j_r)}(t_{r+1 \bmod m})\bigr) \ge \varepsilon.$$
Since $g_x^{(j_r)}$ is a homeomorphism of $S^1$ (whether orientation-preserving or orientation-reversing), the image $g_x^{(j_r)}(J_r)$ is an open arc in $S^1$ connecting $g_x^{(j_r)}(t_r)$ to $g_x^{(j_r)}(t_{r+1 \bmod m})$; its arc length is at least the shortest circle distance between its endpoints, so $|g_x^{(j_r)}(J_r)| \ge \varepsilon$.

For each fixed time $j \in \{0, \dots, n-1\}$, the arcs $\{J_r : j_r = j\}$ are pairwise disjoint open subsets of $S^1$, so their homeomorphic images $\{g_x^{(j)}(J_r) : j_r = j\}$ are also pairwise disjoint open arcs in $S^1$. Hence
$$\varepsilon \cdot |\{r : j_r = j\}| \le \sum_{r : j_r = j} |g_x^{(j)}(J_r)| \le 1, \qquad \text{so } |\{r : j_r = j\}| \le \lfloor 1/\varepsilon \rfloor.$$
Summing over $j = 0, \dots, n-1$ gives $m \le n \lfloor 1/\varepsilon \rfloor$. Thus the maximal cardinality $s_n(F, \varepsilon, \{x\} \times S^1)$ of an $(n, \varepsilon)$-separated set in $\{x\} \times S^1$ satisfies $s_n(F, \varepsilon, \{x\} \times S^1) \le \max(1, n\lfloor 1/\varepsilon \rfloor)$, which grows linearly in $n$, yielding $h_{\mathrm{top}}(F, \{x\} \times S^1) = 0$. $\square$

**Corollary C.1 (Exclusion of globally SPR $C^1$ circle skew products over finite-MME bases).** *Let $F : M \times S^1 \to M \times S^1$, $F(x, t) = (Tx, g_x(t))$, be a $C^1$ diffeomorphism (where $M$ is a compact boundaryless manifold and $T \in \mathrm{Diff}^1(M)$). If $F$ is globally SPR with exponent gap $\chi_0 > 0$, then:*
1. *$h_{\mathrm{top}}(F) = h_{\mathrm{top}}(T)$, and every ergodic MME $\eta$ of $F$ projects to an ergodic MME $\mu = \pi_* \eta$ of $T$;*
2. *for each ergodic MME $\mu$ of $T$, the number (and total atomic degree) of ergodic MMEs of $F$ projecting to $\mu$ is bounded by $2D/(\delta \chi_0)$ (for any $\delta \in (0, 1/2)$ with $\omega(\delta) \le \chi_0/2$, and is $0$ if $D = 0$);*
3. *in particular, whenever $T$ admits only finitely many ergodic MMEs (for instance, when $T$ is a hyperbolic toral automorphism), $F$ admits only finitely many ergodic MMEs and cannot realize Problem 7.3 — regardless of partial hyperbolicity, accessibility, or continuity of invariant graphs.*

*Proof.* By the Ledrappier–Walters relative variational principle (*J. London Math. Soc.* (2) **16** (1977), no. 3, starting p. 568, `doi:10.1112/jlms/s2-16.3.568`, zero-potential version) and Lemma 3.1, for every $\mu \in \mathcal{M}(T)$,
$$\sup_{\pi_* \eta = \mu} h_\eta(F) = h_\mu(T) + \int_M h_{\mathrm{top}}(F, \{x\} \times S^1)\,d\mu(x) = h_\mu(T).$$
Since $\pi : M \times S^1 \to M$ is a factor map, $h_\eta(F) \ge h_{\pi_* \eta}(T)$ for every $\eta \in \mathcal{M}(F)$. Hence $h_\eta(F) = h_{\pi_* \eta}(T)$ for every $\eta \in \mathcal{M}(F)$. Because every $\mu \in \mathcal{M}(T)$ admits at least one $F$-invariant lift (by compactness of $M \times S^1$), the variational principle yields $h_{\mathrm{top}}(F) = h_{\mathrm{top}}(T)$, and every ergodic MME $\eta$ of $F$ projects to an ergodic MME $\mu = \pi_* \eta$ of $T$.

Since $F$ is globally SPR with gap $\chi_0 > 0$, every ergodic MME $\eta$ of $F$ gives positive mass to $\Lambda(\chi_0, \varepsilon, C_0)$, so every Lyapunov exponent of $\eta$ satisfies $|\chi_i(\eta)| \ge \chi_0$. Because the vertical circle tangent subbundle $\ker(D\pi)$ is $DF$-invariant and $1$-dimensional, the fiber Lyapunov exponent $\chi_{\mathrm{fib}}(\eta) = \int \varphi\,d\eta$ is one of the Lyapunov exponents of $(F, \eta)$; thus $|\chi_{\mathrm{fib}}(\eta)| \ge \chi_0$, i.e., $\eta \in \mathcal{L}_{\chi_0}(\mu)$. Applying Theorem C to each ergodic MME $\mu$ of $T$ yields (2) and (3). $\square$

**Remark 3.2 (Relation to adjacent skew-product literature and pure $C^1$ obstructions).**
1. *Adjacent quantitative and random skew-product results*: Kleptsyn–Volk (`arXiv:1110.2117`, §8, Prop. 8.6 / Cor. 8.7) bound attracting graphs for specific interval Markov step skew products via periodic-word fiber fixed points; Malicet (`arXiv:1412.8618`, Theorems A/B) proves finiteness of ergodic stationary measures for i.i.d. random walks on $\mathrm{Homeo}(S^1)$; Anagnostopoulou–Jäger (`arXiv:1105.5094`, §2, Theorems 2.1–2.2) treat monotone convex forced interval maps (at most two graphs); Kleptsyn–Nalsky and Gorodetski–Ilyashenko–Kleptsyn–Nalsky study random synchronization and zero-exponent existence; Buzzi (ICM 2026 §6.2, Theorem 6.4), `arXiv:2610.34209v1`, and Costa–Poletti (`arXiv:2610.20946v1`) address accessible / partially hyperbolic / mixing-Anosov-base $C^{1+}$ skew products. Theorem C requires none of these base or partial-hyperbolicity hypotheses and gives an explicit modulus-of-continuity bound $\sum d_i \le 2D/(\delta\chi)$ across all unoriented $C^1$ circle fibers (optimality of the factor $2$ is not claimed).
2. *Why pure $C^1$ remains delicate outside circle fibers*: Theorem C uses the global cyclic order of $S^1$ and does not automatically extend to higher-dimensional fibers or non-fibered $3$-manifolds. Conversely, Bonatti–Crovisier–Shinohara (`arXiv:1306.6391`) show that pure $C^1$ hyperbolic ergodic measures need not carry standard Pesin invariant manifolds, while the symbolic codings of Ben Ovadia (*J. Mod. Dyn.* (2018), `doi:10.3934/jmd.2018013`) and BCS (`arXiv:2501.07455v1`, §11.2) require $C^{1+\alpha}$. Likewise, Bowen's positive-measure horseshoe (*Invent. Math.* **29** (1975), 203–204, `doi:10.1007/BF01389849`) remains a single horseshoe with a unique MME.

---

## 4. Proposition D: Exact Smooth $d \ge 3$ Benchmark Without SPR for Every Real $r \ge 1$

To show that the global SPR hypothesis in Problem 7.3 is indispensable (and cannot be discarded as a typo), we construct an explicit family of $C^\infty$ diffeomorphisms in every dimension $d \ge 3$ realizing the exact critical equality $h_{\mathrm{top}}(F_r) = (\log \mathrm{Lip}(F_r))/r$ — and indeed matching all three growth rates $\log \mathrm{Lip}(F_r) = R_+(F_r) = R_-(F_r) = r h_{\mathrm{top}}(F_r)$ — with uncountably many mutually singular ergodic MMEs, for **every** real number $r \ge 1$. (This builds on the neutral product template noted in Buzzi ICM 2026 Remark 3.2(ii), replacing the non-unimodular matrix printed in `arXiv:2606.30939v1` by the unimodular cat automorphism and adding a smooth circle flow whose exact bidirectional Lipschitz rate tunes $r$ continuously.)

**Proposition D.** *For every integer $d \ge 3$ and every real number $r \ge 1$, there exists a $C^\infty$ diffeomorphism $F_r : \mathbb{T}^d \to \mathbb{T}^d$ (with respect to the flat Euclidean metric) such that:*
1. *$\|DF_r^n\|_\infty = \|DF_r^{-n}\|_\infty = a^{rn}$ for all $n \ge 1$, where $a = (3 + \sqrt{5})/2$, hence $\log \mathrm{Lip}(F_r) = R_+(F_r) = R_-(F_r) = r \log a$;*
2. *$h_{\mathrm{top}}(F_r) = \log a = \lambda(F_r)/r$;*
3. *$F_r$ admits an uncountable continuum $\{\mu_y : y \in [5/16, 7/16]\}$ of pairwise singular global ergodic MMEs;*
4. *every $\mu_y$ ($y \in [5/16, 7/16]$) assigns mass $0$ to every standard hyperbolic block $\Lambda(\chi, \varepsilon, C)$ ($\chi, \varepsilon, C > 0$); hence $F_r$ is **not** globally SPR.*

*Proof.* We construct $F_r$ on flat $\mathbb{T}^3 = \mathbb{T}^2 \times (\mathbb{R}/\mathbb{Z})$; for $d > 3$, replace $F_r$ by $F_r \times \mathrm{id}_{\mathbb{T}^{d-3}}$, which preserves $C^\infty$ smoothness, all derivative norms $\|DF_r^{\pm n}\|_\infty \ge a^n > 1$, topological entropy, uncountably many ergodic MMEs, and failure of SPR.

**Step 1 (Unimodular hyperbolic base).** Let
$$A := \begin{pmatrix} 2 & 1 \\ 1 & 1 \end{pmatrix} \in \mathrm{SL}(2, \mathbb{Z}), \qquad A^{-1} = \begin{pmatrix} 1 & -1 \\ -1 & 2 \end{pmatrix}.$$
Since $A$ is real symmetric positive definite with characteristic polynomial $X^2 - 3X + 1$, its eigenvalues are $a = (3 + \sqrt{5})/2 \in (13/5, 21/8)$ and $a^{-1} = (3 - \sqrt{5})/2$ with orthogonal eigenvectors $(1, a - 2)^\top$ and $(2 - a, 1)^\top$. Therefore $\|A^n\| = \|A^{-n}\| = a^n$ for all $n \ge 1$ in the flat metric on $\mathbb{T}^2$, and by the classical toral automorphism entropy formula, $h_{\mathrm{top}}(A) = h_{\mathrm{Haar}}(A) = \log a$, with Haar measure uniquely maximizing entropy. (Note that $A$ itself is globally SPR on $\mathbb{T}^2$ with $\chi_0 = \log 2$, $C_0 = 1$, $m_0 = 1$, whereas $A \times \mathrm{id}_{S^1}$ has empty standard hyperbolic blocks everywhere on $\mathbb{T}^3$.)

**Step 2 (Explicit $8$-segment circle profile and $C^\infty$ mollification).** Define the continuous, odd, $1$-periodic piecewise-linear function $u : \mathbb{R}/\mathbb{Z} \to \mathbb{R}$ by prescribing $w(z) := 16\,u(z/16)$ across $[-8, 8]$ on eight contiguous intervals:

| Interval in $z = 16x$ | $[-8,-4]$ | $[-4,-3]$ | $[-3,-1]$ | $[-1,0]$ | $[0,1]$ | $[1,3]$ | $[3,4]$ | $[4,8]$ |
|---|---|---|---|---|---|---|---|---|
| $w(z) = 16\,u(z/16)$ | $0$ | $z + 4$ | $-z - 2$ | $z$ | $z$ | $2 - z$ | $z - 4$ | $0$ |
| Slope $u'(x)$ | $0$ | $+1$ | $-1$ | $+1$ | $+1$ | $-1$ | $+1$ | $0$ |

The two central pieces $[-1, 0]$ and $[0, 1]$ are collinear with slope $+1$, and $u$ vanishes identically on $[-1/2, -1/4] \cup [1/4, 1/2]$ (so there is no kink at the periodic seam $x = \pm 1/2$). The true slope kinks lie at $x \in \{\pm 1/16, \pm 3/16, \pm 1/4\}$, and $u$ is globally $1$-Lipschitz ($|u'| \le 1$ a.e.).

Set $s := 1/64$, and let $\kappa_s : \mathbb{R} \to [0, \infty)$ be the even, normalized $C^\infty$ bump kernel
$$\kappa_s(v) := \begin{cases} c \exp\!\bigl(-1/(1 - (v/s)^2)\bigr), & |v| < s, \\ 0, & |v| \ge s, \end{cases} \qquad \int_{-s}^{s} \kappa_s(v)\,dv = 1.$$
Define the $C^\infty$ circle vector field $V := u * \kappa_s \in C^\infty(\mathbb{R}/\mathbb{Z})$ by periodic convolution, and let $\{g_t\}_{t \in \mathbb{R}} \subset \mathrm{Diff}^\infty(S^1)$ be its smooth flow ($g_t^n = g_{nt}$, $g_t^{-1} = g_{-t}$).

Because $\kappa_s \ge 0$ has integral $1$ and $u$ is $1$-Lipschitz, differentiation under the convolution integral gives $|V'(x)| \le 1$ for every $x \in \mathbb{R}/\mathbb{Z}$. Moreover, because $\kappa_s$ is even (first moment $\int v \kappa_s(v)\,dv = 0$) and supported in $(-1/64, 1/64)$, $V$ agrees identically with $u$ on every point whose distance to the kink set $\{\pm 1/16, \pm 3/16, \pm 1/4\}$ exceeds $1/64$. Inspecting the three safety windows:
- Around $x = 0$: the window $[-1/64, 1/64] \subset [-1/16, 1/16]$ has $u(y) = y$, so $V(y) = y$ near $0$, giving $V(0) = 0$ and $V'(0) = +1$.
- Around $x = 1/8$: the window $[7/64, 9/64] \subset [1/16, 3/16]$ has $u(y) = 1/8 - y$, so $V(y) = 1/8 - y$ near $1/8$, giving $V(1/8) = 0$ and $V'(1/8) = -1$.
- Around $J := [5/16, 7/16]$: the widened window $[19/64, 29/64] \subset [1/4, 1/2]$ has $u \equiv 0$, so $V \equiv 0$ on a neighborhood of $J$, giving $g_t(y) = y$ and $g_t'(y) = 1$ for every $y \in J$ and every $t \in \mathbb{R}$.

**Step 3 (Exact bidirectional flow derivative bounds).** By the variational ODE $\frac{d}{dt} g_t'(y) = V'(g_t(y))\,g_t'(y)$ with $g_0'(y) = 1$, for every real $t \ge 0$ and every $y \in S^1$,
$$g_t'(y) = \exp\!\left(\int_0^t V'(g_\tau(y))\,d\tau\right) \in [e^{-t}, e^t].$$
Since $0$ and $1/8$ are fixed points of the flow with $V'(0) = +1$ and $V'(1/8) = -1$, we have exact attainment $g_t'(0) = e^t$ and $g_t'(1/8) = e^{-t}$. Since $g_{-t}'(g_t(y)) = 1/g_t'(y)$, we obtain for every real $t \ge 0$ and every integer $n \ge 1$:
$$\|Dg_t^n\|_\infty = \|Dg_{nt}\|_\infty = e^{nt}, \qquad \|Dg_t^{-n}\|_\infty = \|Dg_{-nt}\|_\infty = e^{nt}.$$

**Step 4 (Verification of Properties 1–4).** Given any real $r \ge 1$, set $t := r \log a \ge \log a > 0$ and $F_r := A \times g_t \in \mathrm{Diff}^\infty(\mathbb{T}^3)$. Since $DF_r^{\pm n}(x, y) = \mathrm{diag}(A^{\pm n}, g_{\pm nt}'(y))$ in the product Euclidean metric,
$$\|DF_r^n\|_\infty = \|DF_r^{-n}\|_\infty = \max(a^n, e^{nt}) = e^{nt} = a^{rn} \qquad (n \ge 1),$$
proving (1). Because circle homeomorphisms have zero topological entropy, product additivity gives $h_{\mathrm{top}}(F_r) = h_{\mathrm{top}}(A) + h_{\mathrm{top}}(g_t) = \log a = \lambda(F_r)/r$, proving (2). For each $y \in J = [5/16, 7/16]$, $g_t(y) = y$, so $\mu_y := \mathrm{Haar}_{\mathbb{T}^2} \times \delta_y$ is an $F_r$-invariant ergodic probability measure with $h_{\mu_y}(F_r) = h_{\mathrm{Haar}}(A) = \log a = h_{\mathrm{top}}(F_r)$, giving uncountably many pairwise singular global ergodic MMEs and proving (3).

Finally, fix any $y \in J$ and any $\chi, \varepsilon, C > 0$. At any point $p = (x, y) \in \mathbb{T}^2 \times \{y\}$, the vertical unit vector $e_3 = (0, 0, 1)^\top$ satisfies $DF_r^k(p) e_3 = e_3$ for all $k \in \mathbb{Z}$. If $p \in \Lambda(\chi, \varepsilon, C)$ admitted a splitting $T_p \mathbb{T}^3 = E_p \oplus F_p$, then for any vector $v = (v_1, v_2, v_3)^\top \in E_p$,
$$|v_3| \le \|DF_r^n(p) v\| \le C e^{-n\chi}\|v\| \xrightarrow{n \to \infty} 0 \implies v_3 = 0,$$
and similarly for any $w = (w_1, w_2, w_3)^\top \in F_p$,
$$|w_3| \le \|DF_r^{-n}(p) w\| \le C e^{-n\chi}\|w\| \xrightarrow{n \to \infty} 0 \implies w_3 = 0.$$
Thus $E_p \oplus F_p \subset \mathbb{R}^2 \times \{0\} \subsetneq \mathbb{R}^3$, contradiction. Hence $(\mathbb{T}^2 \times \{y\}) \cap \Lambda(\chi, \varepsilon, C) = \emptyset$, so $\mu_y(\Lambda(\chi, \varepsilon, C)) = 0$ for every $\chi, \varepsilon, C > 0$. This directly refutes global SPR (we do not claim $\Lambda(\chi, \varepsilon, C)$ is globally empty away from $J$ when $t > 0$, only that it has zero mass under every $\mu_y$). $\square$

---

## 5. Summary of Verified Status and Open Frontiers

| Regime | Status Established Here | Mechanism / Limitation |
|---|---|---|
| Any $d \ge 2$, real $1 < r < \infty$, global SPR | **Excluded (Theorem A)** | $f \in \mathrm{Diff}^{1+}$; finite MMEs by BCS Thm. 11.6(3) / Buzzi Thm. 5.1 (no critical equality needed) |
| $r = 1$, closed surface, literal $h_{\mathrm{top}} = \log \mathrm{Lip}(f)$, area-preserving or $\sup_K |\det Df| < L$ | **Excluded (Theorem B & Corollaries B.1–B.2)** | Calibration & domination (Bochi–Garibaldi Thm. 6.5 + Qu Thm. 1.1) + da Luz + Parry uniqueness force $\beta = 0$ neutral measure |
| $r = 1$, global SPR $C^1$ circle skew product over any finite-MME base (unoriented, arbitrary compact base) | **Excluded (Theorem C & Corollary C.1)** | Quantitative atomic quota $\sum d_i \le 2D/(\delta\chi)$ + zero fiber entropy + Ledrappier–Walters |
| $d \ge 3$, no SPR, every real $r \ge 1$ | **Realized in $C^\infty$ (Proposition D)** | $F_r = A \times g_{r\log a}$ via $8$-segment smoothed flow; refutes SPR directly |
| $r = 1$, general non-area-preserving closed surface | **Open** | Transverse neutral zero-entropy measure $\nu$ on $K$ is necessary (Theorem B) but does not alone refute SPR |
| $r = 1$, general non-circle-fibered $d \ge 3$ | **Open** | Circle cyclic-order quota does not extend directly to higher-dimensional fibers or non-fibered dynamics |

---

## 6. Exact Accessory Computational Verification

The companion script `verify_buzzi_p73.py` (Python 3.9+ standard library only, exact integer and `Fraction` arithmetic, zero floats, pure 7-bit ASCII, pure LF) provides independent algebraic and combinatorial cross-checks for the finite components of the proofs above (and explicitly does **not** claim to formalize the analytic theorems of Qu, da Luz, or Ledrappier–Walters, nor to construct a positive SPR solution at $r = 1$):

1. **Quadratic ring $\mathbb{Q}[a]$ and base cat system (`basic`)**: verifies $A A^{-1} = I$, $\det A = 1$, symmetry, exact orthogonal eigenvectors in $\mathbb{Q}[a]$, rational root bracket $13/5 < a < 21/8$, strict unstable cone invariance, base 2D SPR block constant, neutral center obstruction for $A \times \mathrm{id}$, and bidirectional flow-exponent synchronization on rational $r \ge 1$.
2. **Smooth circle profile geometry (`circle`)**: enumerates all $8$ affine segments on $[-1/2, 1/2]$, exact slope vector $(0, 1, -1, 1, 1, -1, 1, 0)$, odd symmetry, periodic seam flatness, and complete affine containment of the radius-$1/64$ mollifier windows around $0$, $1/8$, and $[5/16, 7/16]$.
3. **Base renewal and Artin–Mazur zeta cross-checks (`loops`)**: verifies the base first-return renewal identity $B(z) = 2z + z^2/(1-z)$ at $z = a^{-1}$, matrix traces, torus fixed-point counts $|\mathrm{Fix}(A^n)| = \mathrm{tr}(A^n) - 2$, and the rational zeta series $\zeta_A(z) = (1-z)^2/(1 - 3z + z^2)$ to order $64$.
4. **Calibrated orthogonal frame products and deficit rigidity (`saturation`)**: checks all $340$ words of lengths $1$–$4$ under rational Pythagorean frame rotations ($R^\top R = I$), certifying exact calibration, determinant factorization, conformal characterization, domination window, and nonnegative deficit support rigidity.
5. **Truncation, unoriented multi-degree neighbor arcs, quota algebra, and separated charging (`truncation_and_gaps`)**: verifies $1$-Lipschitzness and eventual exactness of $\max(x, -k)$ and finite-cycle coboundaries; a $16$-state orientation-reversing $2$-fiber, $3$-lift (degrees $2, 1, 1$) neighbor-arc model with exact telescoping coboundary products and weighted circle packing; the rational quota bounds $2D/(\delta\chi)$ and $(D - \omega)/(\delta(\chi - \omega))$; and orientation-reversing fiber $(n, \varepsilon)$-separated arc charging (including $m = 2$).
6. **Physical source-mutation verification**: generates $24$ independent single-point physical source mutations in a temporary directory and runs each in isolated subprocesses under both `-B -S` and `-B -S -O`, confirming `24 of 24` rejections at their exact designated `CHECK:<tag>` gates in both modes.

---

## References

1. J. Buzzi, Proceedings of the ICM 2026, Vol. 5, SIAM, pp. 59–78, `doi:10.1137/25M1807071`; `arXiv:2606.30939v1` (§1.1, §§2.2, 2.6, 3.2–3.3, 5.1, 6.2, 7.1).
2. J. Buzzi, S. Crovisier, and O. Sarig, *Measures of maximal entropy for surface diffeomorphisms*, Ann. of Math. (2) **195** (2022), no. 2, 421–508, `doi:10.4007/annals.2022.195.2.2`; `arXiv:1811.02240` (Main Theorem Revisited (1), §1.8(a),(c), Conjecture 1).
3. J. Buzzi, S. Crovisier, and O. Sarig, *Continuity properties of Lyapunov exponents for surface diffeomorphisms*, Invent. Math. **230** (2022), 767–849, `doi:10.1007/s00222-022-01132-x`, `arXiv:2103.02400v1`.
4. J. Buzzi, S. Crovisier, and O. Sarig, `arXiv:2501.07455v1`, §11.2, Theorem 11.6.
5. D. Burguet, Ann. Henri Poincaré **25** (2024), 1485–1510, `doi:10.1007/s00023-023-01308-y`; `arXiv:2202.07266`, Corollary 1, p. 3.
6. D. Burguet, G. Liao, and Y. Tong, *Entropic continuity of Lyapunov exponents in arbitrary dimension*, `arXiv:2611.34165v1`, §§1.2–1.3, §7.2.
7. J. Buzzi, `arXiv:1205.4096`, §1.4 and Appendix A, Theorem A.1.
8. J. Bochi and E. Garibaldi, *Extremal norms for fiber-bunched cocycles*, J. Éc. polytech. Math. **6** (2019), `doi:10.5802/jep.109`, §6.1–6.4, Eq. (6.3), Theorem 6.5.
9. C. Qu, *Some systems with $C^1$ regularity and only negative Lyapunov exponents*, J. Appl. Anal. Comput. **11** (2021), no. 3, 1600–1609, `doi:10.11948/20200327` (Theorems 1.1 and 1.2, pp. 1602–1605).
10. A. da Luz, *Hyperbolic sets that are not contained in a locally maximal one*, Discrete Contin. Dyn. Syst. **37** (2017), no. 9, 4923–4941, `doi:10.3934/dcds.2017166`; `arXiv:1305.3567`, Theorem C (p. 3) and Theorem 6.10 (p. 18).
11. R. Bowen, *Periodic points and measures for Axiom A diffeomorphisms*, Trans. Amer. Math. Soc. **154** (1971), 377–397, `doi:10.1090/S0002-9947-1971-0282372-0`.
12. R. Bowen, *Equilibrium States and the Ergodic Theory of Anosov Diffeomorphisms*, Lecture Notes in Math. **470**, Springer, 1975, `doi:10.1007/BFb0081279`.
13. R. Bowen, *A horseshoe with positive measure*, Invent. Math. **29** (1975), 203–204, `doi:10.1007/BF01389849`.
14. V. Climenhaga, Y. Pesin, and A. Zelerowicz, *Equilibrium measures for some partially hyperbolic systems*, J. Mod. Dyn. **16** (2020), 155–205, `doi:10.3934/jmd.2020006`, `arXiv:1810.08663v6` (§4, Theorem 4.7(2); see also Bull. Amer. Math. Soc. (N.S.) **56** (2019), no. 4, 569–610, `doi:10.1090/bull/1659`).
15. D. Ruelle, *An inequality for the entropy of differentiable maps*, Bol. Soc. Brasil. Mat. **9** (1978), no. 1, 83–87, `doi:10.1007/BF02584795` (main theorem).
16. D. Ruelle and A. Wilkinson, *Absolutely singular dynamical foliations*, Comm. Math. Phys. **219** (2001), no. 3, 481–487, `doi:10.1007/s002200100420` (Theorem II).
17. F. Ledrappier and P. Walters, J. London Math. Soc. (2) **16** (1977), no. 3, starting p. 568, `doi:10.1112/jlms/s2-16.3.568`.
18. V. Kleptsyn and D. Volk, `arXiv:1110.2117`, §8, Prop. 8.6 / Cor. 8.7.
19. D. Malicet, *Random walks on $\mathrm{Homeo}(S^1)$*, `arXiv:1412.8618`, Theorems A and B.
20. V. Anagnostopoulou and T. Jäger, `arXiv:1105.5094`, §2, Theorems 2.1–2.2.
21. C. Bonatti, S. Crovisier, and K. Shinohara, `arXiv:1306.6391`.
22. S. Ben Ovadia, J. Mod. Dyn. (2018), `doi:10.3934/jmd.2018013`.
23. S. Newhouse, *Continuity properties of entropy*, Ann. of Math. **129** (1989), no. 1, `doi:10.2307/1971492`.

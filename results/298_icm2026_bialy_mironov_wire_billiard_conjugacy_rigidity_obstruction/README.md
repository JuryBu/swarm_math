# Classification of Global Impact-Preserving Conformal Symplectic Conjugacies and Sharp Second-Order Non-Planar Obstruction for 4D Wire Billiards (ICM 2026 Bialy-Mironov `arXiv:2510.03790v2`, §9.7(2))

## Target Problem & Exact Scope

**Bialy and Mironov (ICM 2026 survey, `arXiv:2510.03790v2`, pp. 15, 18, §9.7(2))**:
Asks whether an ellipse $E \subset \mathbb{R}^2 \subset \mathbb{R}^4$ can be deformed in $\mathbb{R}^4$ so that the wire billiard (whose canonical chord symplectic 2-form is $\omega_\gamma = (\partial_1 \partial_2 D_\gamma)\,ds \wedge dt$ with $D_\gamma(s, t) = |\gamma(t) - \gamma(s)|$, Bialy-Mironov-Tabachnikov `1905.13617v1` Lemma 2.1) remains integrable.

*(Exact scope & boundary: We completely classify all global impact-preserving conformal symplectic conjugacies between $C^2$ regularly embedded closed curves $\gamma, \eta$ (Theorem A1): if $|\partial_1 \partial_2 (D_\eta - c D_\gamma)| \le \delta$ for $c > 0$, then $\sup_{s,t} |D_\eta(s,t) - c D_\gamma(s,t)| \le \delta L^2 / 4$, so $\delta = 0$ holds **if and only if** $\eta$ is a Euclidean similarity image of $\gamma$ (and $c \le 0$ has no $\delta = 0$ solution by the same diagonal jump bound). We also prove an invariant 4-point Gram certificate (Theorem A2) and demonstrate on an explicit non-planar ellipse bending $\eta_\varepsilon(s) = (2\cos s, \sin s, \frac{\varepsilon}{2}\sin s(\sin s - 1), 0)$ that both chord-length and canonical-area errors are sharp $O(\varepsilon^2)$ (Corollary A3). General non-conjugate integrable deformations—which do not preserve $\omega_\gamma$ via impact relabeling—remain open.)*

## Complete Proof

1. **Quantitative chord rigidity & Euclidean similarity classification (Theorem A1)**:
   Absorb any $C^2$ impact relabeling $\varphi$ (orientation-preserving or reversing, since $\varphi'(s)\varphi'(t) > 0$ preserves $\omega$) into $\eta$. Set $W = D_\eta - c D_\gamma$ ($c > 0$) and fix $s$. For $x \in (0, L)$, $g(x) := \partial_1 W(s, s + x)$ has one-sided limits $a = -( |\eta'(s)| - c|\gamma'(s)| )$ as $x \to 0^+$ and $-a$ as $x \to L^-$. Because $|g'| \le \delta$,
   $$g(x) \le \min(a + \delta x, -a + \delta(L - x)) \le \frac{\delta L}{2}$$
   (and symmetrically $-g \le \delta L / 2$). Integrating from the diagonal $W(t, t) = 0$ along the shorter arc of length $\le L/2$ yields $\sup |W| \le \delta L^2 / 4$. (If $c \le 0$, the jump $|g(L^-) - g(0^+)| = 2(|\eta'(s)| + |c||\gamma'(s)|) > 0$ forces $\delta > 0$, immediately ruling out $\delta = 0$.) When $\delta = 0$, polarization from a basepoint $o$ gives identical Gram inner products $\langle \eta(s) - \eta(o), \eta(t) - \eta(o) \rangle = \langle c\gamma(s) - c\gamma(o), c\gamma(t) - c\gamma(o) \rangle$, defining a linear isometry between the affine hulls and forcing $\eta$ to be a Euclidean similarity of $\gamma$.
2. **Invariant 4-point Gram certificate (Theorem A2)**:
   For four points $y_0, \dots, y_3$ with Gram matrix $G_{ij} = \langle y_i - y_0, y_j - y_0 \rangle$ ($1 \le i, j \le 3$) and any four planar points $x_0, \dots, x_3$ (arbitrary positions, scale, or matching), setting $d := \max_{i,j} ||y_i - y_j|^2 - |x_i - x_j|^2|$ gives $|G_{ij} - H_{ij}| \le 3d/2$ by polarization. Choosing a unit kernel vector $v$ of the planar Gram matrix $H$ yields $\lambda_{\min}(G) \le v^\top G v \le \frac{3d}{2}(\sum |v_i|)^2 \le \frac{9d}{2}$, whence
   $$d \ge \frac{2\lambda_{\min}(G)}{9} \ge \frac{2\det G}{9(\operatorname{tr} G)^2}.$$
3. **Sharp $O(\varepsilon^2)$ bending obstruction (Corollary A3)**:
   For $\eta_\varepsilon(s) = (2\cos s, \sin s, \frac{\varepsilon}{2}\sin s(\sin s - 1), 0)$ sampled at $s = 0, \pi/2, \pi, 3\pi/2$, the Gram matrix has $\det G = 16\varepsilon^2$ and $\operatorname{tr} G = 26 + \varepsilon^2$, forcing squared-chord error $\ge 32\varepsilon^2 / [9(26 + \varepsilon^2)^2]$ against ANY planar relabeling and scale, while the exact squared-chord difference at fixed scale is $\varepsilon^2 |\zeta(s) - \zeta(t)|^2 = O(\varepsilon^2)$ and the formal power-series expansion of $\partial_s \partial_t K_2(s, s+h) = N(s, s+h)/(8 A^{5/2})$ has $N[0..5] = 0$ (no diagonal singularity) and $N(0, 3\pi/2) = 32 \ne 0$. $\square$

## Independent Zero-Float Verification

`verify_icm2026_wire_billiard_rigidity.py` verifies the exact rational 4-point Gram determinant $16\varepsilon^2$, trace $26 + \varepsilon^2$, and A2 lower bound across 5 rational $\varepsilon$ values (and confirms affine perturbations yield $\det G = 0$), computes the exact $\mathbb{Q}[h]/(h^7)$ formal power series of the second-order symplectic kernel numerator $N(s, s+h)$ across rational Pythagorean angles certifying $N[0..5] = 0$ and non-diagonal $N(0, 3\pi/2) = 32$, checks the $c \le 0$ jump barrier, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

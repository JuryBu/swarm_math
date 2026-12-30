# Sharp Gradient Łojasiewicz Inequality for All Degenerate Spherical 2D H-System Bubbles

## Problem Source
- **Paper**: A. Guerra, X. Lamy, and K. Zemas, *On the existence of degenerate solutions of the two-dimensional H-system*, *Comptes Rendus. Mathématique* **363** (2025), 271--281, DOI: `10.5802/crmath.731`, `arXiv:2409.18068v1`.
- **Target**: **Open Question immediately following Corollary 6** (VoR p. 274; `arXiv:2409.18068v1`, p. 3, `degeneratebubblesv4.tex:374`), asking to prove optimal Łojasiewicz inequalities for degenerate finite-energy spherical bubbles of the 2D constant mean curvature $H$-system $\Delta u = 2 u_x \wedge u_y$.
- **Attribution Context**: As noted in `manuscript.md`, K. Zemas's 29 September 2024 Athens conference abstract [3] publicly announced ongoing joint work with Guerra and Lamy targeting optimal Łojasiewicz-type stability estimates near any single bubble, without stating a numerical exponent, norm, distance power, or proof; the 2025 published article [1] retains the problem as open. This repository entry supplies an explicit sharp theorem, the localized one-pole mixed third variation, and a complete independent proof.

## Main Results
1. **Universal Sharp Gradient & Distance Exponents (Theorem)**:
   - At *every* degenerate finite-energy spherical $H$-bubble $\omega$ (of arbitrary ramification orders), there exist local constants $C, \epsilon > 0$ such that for all $u \in X = H^1(S^2; \mathbb{R}^3)/\mathbb{R}^3$ with $\|u - \omega\|_X < \epsilon$,
     $$|E(u) - E(\omega)|^{2/3} \le C \|E'(u)\|_{X^*}, \qquad \operatorname{dist}_X(u, M)^2 \le C \|E'(u)\|_{X^*},$$
     where $M$ is the local manifold of same-degree rational-map bubbles modulo translations.
   - Both powers $2/3$ and $2$ are optimal (no quartic-leading case occurs for the full local gradient inequality); at nondegenerate bubbles the optimal powers are $1/2$ and $1$.
2. **Localized One-Pole Mixed Third Variation & Full-Moduli Lyapunov--Schmidt Reduction**:
   - At any branch point $p = p_j$ of local ramification order $r_j \ge 1$, the meromorphic vector field $H = a/(z-p)$ pushes forward to a genuine rational-map tangent $T_{p,a} = d\omega(V) \in T_\omega M$, whose mixed third variation with any two normal Jacobi fields $f\omega, g\omega$ collapses to the exact point evaluation
     $$C_3(T_{p,a}, f\omega, g\omega) = 8\pi \operatorname{Re}\big(a f_z(p) g_z(p)\big).$$
   - Combined with $-r_j f_z(p_j) = R(p_j)/D'(p_j)$, these evaluations uniformly separate the extra normal kernel $Z$ in the moduli dual ($\|D_s A(0)[v,v]\| \ge c\|v\|^2$), yielding $\|v\|^2 \le C\|DF\|$ and $|F| \le C\|DF\|^{3/2}$ uniformly in small shape moduli $s$ without requiring Hessian positivity.
3. **Explicit Degree-Three Witness & Two-Scale Comparison**:
   - On the degenerate degree-three bubble $\phi = z^2 + 2/z$ of [1, Corollary 6], global rational Weierstrass primitives $J_0, J_1, J_2$ produce the closed real rational Jacobi field $f(z)$, explicit deformation $\phi_s$, saturating line $b = T + f\omega$ with exact cubic energy coefficient $-4\pi/9$, a zero-cubic constant-energy line ruling out positive-deficit distance lower bounds, and a two-scale curve $(1+tf)\omega_{t^2}$ showing why quartic decay on a frozen-moduli slice does not govern the full gradient inequality.

## Contents & Independent Verification
- `manuscript.md`: Complete short paper incorporating all independent referee refinements (explicitly citing and contextualizing Zemas's 29 Sept. 2024 Athens conference abstract [3], supplying full *IMRN* 2019 bibliographic metadata and arXiv lemma labeling for Kalvin--Kokotov [2], crediting [1, Corollary 6] for $\phi = z^2 + 2/z$, citing Frank [4] and Frank--Peteranderl [5], and presenting the three explicit rational Weierstrass primitives $J_0, J_1, J_2$).
- `verify_hsystem_lojasiewicz.py`: Primary offline pure Python 3.9+ standard-library verifier checking the $9$-fiber exact polynomial $H$-system family equations, Schrödinger PDE and quadratic differential numerators, real small-circle flux, mixed third integral $-8\pi/9$, affine cubic and two-scale quartic coefficients $-4\pi/9$, pullback residue matrix ranks $m=1\dots 7$, nondegenerate control, and `30/30` physical single-line mathematical mutations (`--mutate`).
- `independent_verify_hsystem_lojasiewicz.py`: Zero-shared-code independent verifier written from scratch from `manuscript.md` using exact Gaussian rational $\mathbb{Q}(i)$ polynomial algebra, verifying all three rational Weierstrass primitive derivatives $J_j' = \phi^j h/\phi'$, exact pointwise agreement between $X \cdot \omega$ and the closed rational $f(z)$ plus $X_z \cdot \omega = 0$ and $X_z \cdot \omega_z = h(z)$ across $12$ Gaussian points, conjugation oddness, infinity-chart regularity, branch jet $f_z(1) = -i/3$, arbitrary-ramification flux decay ($r = 1\dots 8$), Lyapunov--Schmidt exponent algebra, and `22/22` independent physical single-line mathematical mutations (`--mutate`).

```bash
python -B -S verify_hsystem_lojasiewicz.py
python -B -S -O verify_hsystem_lojasiewicz.py
python -B -S verify_hsystem_lojasiewicz.py --mutate
python -B -S independent_verify_hsystem_lojasiewicz.py
python -B -S -O independent_verify_hsystem_lojasiewicz.py
python -B -S independent_verify_hsystem_lojasiewicz.py --mutate
```

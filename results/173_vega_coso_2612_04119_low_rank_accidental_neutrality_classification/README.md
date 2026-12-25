# Complete Low-Rank Classification for Accidental Neutrality in Square Skeletons (`arXiv:2612.04119v2`, Remark 6.17) and a Signed-Spectral Counterexample

## Target Problem & Exact Scope

In **J. A. Vega Coso**, *Spectral duality structures: skeletons, axioms and the category of skeletons* (`arXiv:2612.04119v2`, 23 Dec 2026, `SDS_fusion.tex` lines 230, 271-295, 643-661, 1096, 1145-1158), Remark 6.17 and Section 11 leave open the genericity classification of baseline distribution uniqueness in the square low-rank regime **$N = m \ge 3$, $\operatorname{rank} A \le m - 2$** (whereas prior work of Ma-Zhang v4 covers only full rank and corank 1). Under the paper's stated hypotheses ($A \in \mathbb{R}_{>0}^{m \times m}$, $r = \operatorname{rank} A$, interior baseline $\pi \in \Delta$, $\beta > 0$, perturbation space $\mathcal{D} = \{D \in \mathbb{R}^{m \times m} : D\pi = 0\}$, $B = \beta A + D$, linearly independent nonnegative spectral functions satisfying (H1) and non-simultaneous vanishing), we prove:

1. **Generic Upper Bound $r$ (Across All Finite Real Levels in $\overline{\Delta}$)**: Under (H1) and $B > 0$, insensitive distributions $x \in \overline{\Delta}$ satisfy $(D - tA)x = 0$ with $t = c^{-1} - 1 - \beta > -\beta$ (so $0 < c < 1$, and distinct levels yield distinct distributions). The pencil polynomial $p_D(t) = \det(D - tA)$ has degree at most $r$ with $p_D(0) = 0$. On the dense Zariski-open full-measure subset of $\mathcal{D}$ where the degree-$r$ leading coefficient and discriminant of $p_D$ are nonzero, every root $t_0$ is simple, forcing $\operatorname{adj}(D - t_0 A) \ne 0$ via Jacobi's derivative identity and hence $\dim \ker(D - t_0 A) = 1$; thus at most $r$ insensitive distributions exist in $\overline{\Delta}$.
2. **Complete Dichotomy & Full Realizability of Every Count $k \in \{1, \dots, r\}$ on Open Sets Arbitrarily Close to $0$**:
   - **Rank $r = 1$ ($m \ge 3$)**: Uniqueness of $\pi$ is **generic** (on the dense full-measure open set where the linear coefficient of $p_D$ is nonzero, $t = 0$ is the unique finite root and $\pi$ is the unique insensitive distribution in $\overline{\Delta}$).
   - **Ranks $2 \le r \le m - 2$ ($m \ge 4$)**: For **every** fixed $A > 0, \pi \in \Delta, \beta > 0$ and **every** integer $k \in \{1, \dots, r\}$, choose $v_1, \dots, v_{r-1}$ in the zero-sum hyperplane $H = \{v : \mathbf{1}^T v = 0\}$ projecting to a basis of $\operatorname{im} A / \mathbb{R} A\pi$. Setting $x_0 = \pi$, $x_i = \pi + \delta v_i > 0$ ($1 \le i \le k - 1$, small $\delta > 0$), $x_i = v_i$ ($k \le i \le r - 1$, mixed signs), and completing with bases $y_j$ of $\ker A$ and $w_j$ of a complement of $\operatorname{im} A$, the operator $D_0 x_i = i A x_i$, $D_0 y_j = w_j$ yields simple real roots $0, 1, \dots, r - 1$ with exact kernel lines $\mathbb{R} x_i$. Scaling to $\varepsilon D_0$ and perturbing in a small open ball preserves $B > 0$, all $r$ simple real roots, strict positivity of $k$ kernel lines, and mixed signs of the remaining $r - k$ lines. Thus uniqueness of $\pi$ is generic **if and only if $r = 1$**, and neither generic nor exceptional for $2 \le r \le m - 2$.
3. **Sharp Scope Boundary — Counterexample for Fixed Signed Spectral Functions**: Weakening nonnegative spectral functions to an arbitrary fixed signed tuple $h(\gamma)$ satisfying (H1) and (H2) at $D = 0$ fails to preserve relative open feasible sets: for $m = 4, r = 2$, $A = \mathbf{1}\mathbf{1}^T + E_{11}$, uniform $\pi$, $w = (0, 1, -1, 0)^T$, and $h(\gamma) = w + \gamma \mathbf{1} + \gamma^2 e_1 + \gamma^3 e_4$, taking $\gamma \downarrow 0$ forces $w^T D \ge 0$ entrywise alongside $D\pi = 0$, trapping all feasible perturbations inside the proper subspace $w^T D = 0$ with empty interior.

---

## Independent Verification

Run in standard-library Python 3.9+ (exact integer verification of all 6 witnesses across $(m,r) \in \{(3,1),(4,2),(5,3)\}$ and all $k \in \{1,\dots,r\}$, pencil determinant polynomial identities across $>m$ integer points, strict positivity of $B$, exact kernel-line sign tests, and the signed-spectral subspace counterexample; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 10/10 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_vega_coso_2612_04119_low_rank.py
python -B -S -O verify_vega_coso_2612_04119_low_rank.py
```

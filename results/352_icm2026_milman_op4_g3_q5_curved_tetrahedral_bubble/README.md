# A Curved, Strictly Stable Gaussian Five-Partition in Dimension Three (On Milman ICM 2026, `arXiv:2510.07078v2`, §9(4))

## Main Theorem

Let $w(x) = \exp(-|x|^2/2)$ on $\mathbb{R}^3$ (all measures omit the common factor $(2\pi)^{-3/2}$), and set
$$
 \alpha = \arccos(-1/3), \qquad \kappa = \frac{\pi}{\alpha} \in \left(\frac{3}{2}, 2\right).
$$
For every sufficiently small positive face-centre radius $x_0$ (parametrized smoothly by the central pressure parameter $\rho > 0$ via $x_0 = (1 - \sqrt{3/8})\rho + u_1(e_i)\rho^3 + O(\rho^5)$, central pressure $2/\rho$), there exists a stationary, regular $T_d$-symmetric partition of Gaussian three-space $(\mathbb{R}^3, w\,dx)$ into one bounded curved chamber and four connected unbounded chambers, with **no Euclidean product factor**.

Let $M(f)$ denote the squared interface $L^2(w)$ norm and $Q^0$ the second variation at fixed volumes (the Hessian of weighted perimeter minus the pressure-volume functional) on the full admissible space of piecewise weighted $H^1$ compatible normal speeds that preserve all five first chamber volume variations and are orthogonal to the three infinitesimal rotations—with **no imposed tetrahedral symmetry**. Then the spectral bottom $\lambda_\rho = \inf Q^0 / M$ satisfies, for constants $C, C' > 0$ independent of $\rho$,
$$
 \kappa - 1 - C\rho^2(1 + |\log\rho|) \;\le\; \lambda_\rho \;\le\; \kappa - 1 + C'\rho^{2\kappa}.
 \tag{1}
$$
In particular, $Q^0 \ge M/4$ for all sufficiently small $\rho > 0$.

- **Explicit finite-geometry lower bound (7)**: Given validated geometric enclosures $(d, d_B, c, r_{\min}, H, J_\theta, T, A_{\mathrm{cap}}, \eta, L_0, L_1, S, B_*)$ at a branch element with $d < 3/8$ and $c > 0$,
  $$
   \lambda_\rho \;\ge\; \frac{\kappa - (\kappa + B_*)\eta}{1 + S + (\kappa + B_*)\eta} - 1.
   \tag{7}
  $$
- **Isotypic subspaces**: The volume-constraint representation is $A_1 \oplus T_2$ and rotations span $T_1$. The lower bound in (1), and likewise (7), holds on every constrained isotypic subspace ($A_1, A_2, E, T_1, T_2$). The upper bound in (1) is for the infimum on the entire constrained space, as witnessed by the endpoint trial mode; no upper bound for every isotypic subspace is asserted (indeed, on the $A_1$ subspace the wall reflection forces $b_{ij} = 0$ and $z = 0$, so $\lambda_{\rho, A_1} \ge c/(\rho^2 \|J\|_\infty) - 1 \to +\infty$).
- **First perturbation series**: With $V_K = |K| = \frac{4}{3}\int_D s\,dA$ and $J_K = \int_K |y|^2\,dy$, the central Gaussian volume and excess weighted perimeter relative to the limiting four-cone $P_{\mathrm{cone}}$ satisfy
  $$
   V_0(\rho) = V_K \rho^3 + B_5 \rho^5 + O(\rho^7), \qquad
   P_\gamma(\rho) - P_{\mathrm{cone}} = 3 V_K \rho^2 + \frac{5}{2} B_5 \rho^4 + O(\rho^6),
  $$
  where $B_5 = -2\int_D s^2\,dA - \frac{1}{2}J_K < 0$.

This supplies a nonflat strictly stable example for the $(n, q) = (3, 5)$ instance of **E. Milman**, *ICM 2026* (`arXiv:2510.07078v2`, §9(4)), demonstrating that flatness is not necessary once $q = n + 2$.

## Two Independent Proofs

Both stability proofs share the fixed-domain support-function construction (Sections 1–2, using Valtorta's convex spherical Neumann bound and Melenk–Rojik $H^4$ half-sector corner regularity on the $S_3$-symmetric cap domain), the exact Ricci-subtracted translation elimination at the core (Section 3, giving $E := Q^0 + M \ge D_{\mathrm{out}} + c\sum_i \|\tilde{u}_i\|_{H^1(D_i)}^2$), the radial sliver/cap mass estimate $M_{\mathrm{in}} \le C\rho^2(1 + |\log\rho|)(M + E)$, and the oriented 1-form angular link spectrum on $K_4$ (Section 4). They diverge completely at the stability-limiting step:

1. **Compactness proof (Section 5)**: Assumes a sequence $\rho_j \downarrow 0$ with $M = 1$ and $E \le 5/4$, controls inner mass near the core and Gaussian outer tails via $\int r^2 g^2 w \le 4\int(g^2 + |\nabla g|^2)w$, applies Rellich compactness on bounded annuli, passes volume and rotational constraints to the full-cone limit, and reaches a contradiction with the full-cone spectral floor $\kappa > 3/2$. This establishes $Q^0/M \ge 1/4$ for small $\rho$ without a quantitative rate.
2. **Direct finite-hole variational proof (Section 6)**: Cuts outside the perturbed core at $r = \epsilon = L\rho$ with **no boundary condition imposed on the actual speeds**, decomposes the exterior angular form, controls the omitted zero- and unit-frequency moments on the original field, applies a truncated radial Poincaré inequality (5) and a reflected two-power Euler ground-state representation $h = r^{a_0} + \epsilon^{2a_0} r^{-a_0}$ satisfying $h'(\epsilon) = 0$ (6), separates the $k = 1$ rotation block ($d_1 \ge 3m - 6\epsilon^2 d_1 - C\epsilon^4(M + d_1)$), and combines this with an explicit smooth-approximable Dirichlet endpoint trial mode at $k = \kappa$ (using the unsigned incidence kernel of $K_4$) to prove both sides of (1) as well as the explicit posterior certificate (7).

## Prior Work & Scope

- **Relation to Milman–Neeman and Milman (ICM 2026)**: The flatness theorem for stable regular Gaussian partitions in [Milman–Neeman, *Ann. of Math.* 195 (2022), 89–206](https://annals.math.princeton.edu/2022/195-1/p02) assumes $q \le n + 1$; here $(n, q) = (3, 5)$ satisfies $q = n + 2$. The Euclidean tetrahedral seed is classical (compare Milman, `arXiv:2510.07078v2`, Fig. 6.1 right, and distinguish the flat Gaussian partition in Fig. 6.4). Second-variation formulas follow [Milman–Xu, `arXiv:2504.11185v1`](https://arxiv.org/html/2504.11185v1#S2.SS6).
- **Classical planar-face obstruction (Section 8)**: Attributed to **Reinelt–Kraynik**, [*J. Fluid Mech.* 311 (1996), 327–343, p. 328](https://doi.org/10.1017/S0022112096002613) (no straight-edged polygon has the tetrahedral angle at every vertex), with Gauss–Bonnet background in **Avron–Levine**, [*Phys. Rev. Lett.* 69 (1992), 208–211](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.69.208). Section 8 records the passage to locally finite embedded regular Plateau partitions and is not claimed as an independent original theorem.
- **Methodological precedents**:
  - Compatible Jacobi fields, vertex conditions, and self-adjoint link spectra on equiangular spherical networks: **Colombo–Edelen–Spolaor**, [`arXiv:1709.09957`](https://arxiv.org/abs/1709.09957) (§2.3 Def. 2.7, §6.2 Thm. 6.5, (6.29)).
  - First-order derivative/adjoint graph decompositions and combinatorial spectra of equilateral metric graphs: **Fulling–Kuchment–Wilson**, [`arXiv:0708.3456`](https://arxiv.org/abs/0708.3456), and **Pankrashkin**, [`arXiv:math-ph/0512090`](https://arxiv.org/abs/math-ph/0512090).
  - Ground-state representations: **Frank–Seiringer**, [*J. Funct. Anal.* 255 (2008), 3407–3430](https://arxiv.org/abs/0803.0503).
  - Quantitative Neumann eigenvalue perturbations and splitting in perforated domains: **Felli–Liverani–Ognibene**, [`arXiv:2311.05999`](https://arxiv.org/abs/2311.05999) and [`arXiv:2601.13129`](https://arxiv.org/abs/2601.13129) (distinct from the present setting, where the artificial cut enforces no Neumann boundary condition on actual variations and the excised core remains globally coupled by volume and rotation constraints).
  - Convex spherical Neumann bound and corner $H^4$ regularity: **Valtorta** ([`arXiv:1102.0539`](https://arxiv.org/abs/1102.0539), Thm. 1.2) and **Melenk–Rojik** ([*Appl. Math.* 69 (2024), p. 659, Cor. 1.3(ii), (1.15)](https://repositum.tuwien.at/bitstream/20.500.12708/204214/1/Rojik-2024-Applications%20of%20Mathematics-vor.pdf#page=7)).
- **Honest scope and formalization boundaries**:
  - This work rules out flatness as a necessary condition in Milman §9(4) for $(n, q) = (3, 5)$; it does **not** claim a classification of stable Gaussian partitions, a global or nonlinear minimizing property, an explicit certified numerical radius $x_*$, or absolute priority.
  - `MilmanG3Q5Core.lean` (Lean 4.34.1, pure `Init`, 0 Mathlib, 0 `sorry`, 0 custom axioms) formalizes 15 finite algebraic, combinatorial, and spectral-coefficient identities in scaled integer coordinates. It does **not** formalize real $\arccos$, Sobolev spaces, elliptic regularity, or infinite-dimensional PDE/variational inequalities; in particular, `MilmanG3Q5.artificialNeumann` is the post-substitution arithmetic identity `a * (1 - 1) = 0`, not a formalization of differentiation or boundary traces.
  - `verify_milman_g3_q5_upgraded.py` checks finite exact rational algebra and 32 physical source mutations, not infinite-dimensional functional analysis.

## Files & Artifact Verification Commands

| File | Description |
|---|---|
| [`proof.md`](proof.md) | Complete analytic proof, explicit finite-hole certificate (7), isotypic scope, classical obstruction attribution, and references |
| [`MilmanG3Q5Core.lean`](MilmanG3Q5Core.lean) | Pure-`Init` Lean 4.34.1 formalization of 15 finite algebraic/combinatorial/coefficient cores (0 Mathlib, 0 `sorry`, 0 custom axioms) |
| [`verify_milman_g3_q5_upgraded.py`](verify_milman_g3_q5_upgraded.py) | Standalone Python 3.9+ zero-float exact rational verifier with 32 physical source-mutation tests |

### Verification Commands

```sh
# 1. Exact rational verification + 32 physical source-mutation kills (both modes)
PYTHONUTF8=0 python -B -S verify_milman_g3_q5_upgraded.py
PYTHONUTF8=0 python -B -S -O verify_milman_g3_q5_upgraded.py

# 2. Pure-Init Lean 4.34.1 check with warnings as errors and axiom audit
lean -DwarningAsError=true MilmanG3Q5Core.lean
```

**Verified outputs (Windows x86-64, CPython 3.9.13 with `PYTHONUTF8=0`, Lean 4.34.1 commit `5045d0056413266e57c625dcd7c365b10e377c52`)**:
- Both Python modes (`-B -S` and `-B -S -O`) exit `0` with empty stderr and identical 531-byte UTF-8/LF stdout (SHA-256 `22df2ebbb4fd5636374fd971ff315c7b9556f8dd0e0c2d16bee054389d5be1e0`), killing `32/32` physical source mutants.
- Both `lean MilmanG3Q5Core.lean` and `lean -DwarningAsError=true MilmanG3Q5Core.lean` exit `0` with empty stderr and identical 1,069-byte stdout (SHA-256 `2bfec28d5f4b27f190da759e5b8cb431768feee04eca08ea6fa8d49c65540eaa`), confirming zero warnings, zero `sorry`, zero Mathlib, and zero custom axioms across all 15 theorems.

## Priority & Attribution Note

- **External Priority Audit (verified 2026-12-27 UTC)**: Across all 14 surveyed preprint, DOI, and AI-math registries, no prior or competing construction of a non-product curved strictly stable Gaussian five-partition in $(\mathbb{R}^3, e^{-|x|^2/2}\,dx)$ ($q = n + 2 = 5$, addressing E. Milman, *Multi-Bubble Isoperimetric Problems*, *Proc. ICM 2026*, Vol. 4, pp. 678–697, `arXiv:2510.07078v2`, §9(4)) was found prior to or after commit `2ede5c064cba` (`2026-12-25T19:20:22Z`). Within this repository, this 3D non-cylindrical $T_d$-symmetric result complements `Dir 338`. Recent external multi-bubble works (`arXiv:2612.10723`, `arXiv:2612.11573`, `arXiv:2612.38858`; `10.5281/zenodo.24997458`; `10.5281/zenodo.23272806`) address distinct ambient spaces or chamber regimes.
- **Corrected Core Citations**: In `proof.md`, `arXiv:2504.11185v1` is by **E. Milman and B. Xu** (*Standard bubbles (and other Möbius-flat partitions) on model spaces are stable*), *Ann. of Math.* **195** (2022), 89–206 by **E. Milman and J. Neeman** is titled *The Gaussian Double-Bubble and Multi-Bubble Conjectures* (DOI `10.4007/annals.2022.195.1.2`), `arXiv:2311.05999` by **V. Felli, L. Liverani, and R. Ognibene** is published as *Quantitative spectral stability for the Neumann Laplacian in domains with small holes*, *J. Funct. Anal.* **288** (2025), 110817 (DOI `10.1016/j.jfa.2024.110817`), and **J. M. Melenk and C. Rojik**, *Appl. Math.* **69** (2024), 653–693 is titled *A note on the shift theorem for the Laplacian in polygonal domains* (DOI `10.21136/AM.2024.0049-24`).

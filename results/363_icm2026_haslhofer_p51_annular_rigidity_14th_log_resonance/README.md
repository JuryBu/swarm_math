# Cylindrical-End Self-Shrinkers for Haslhofer's ICM 2026 Problem 5.1: All-Dimensional One-Sided Annular Comparison, 14th-Order Forced Logarithmic Resonance, and 4th-Order Tilted-Cylinder Obstruction

## Target Problem, Main Results Overview, Attribution, and Scope

- **Target Problem**: **R. Haslhofer**, ICM 2026 Invited Lecture (*Proceedings of the ICM 2026*, SIAM, **Volume 4: Invited Lectures (Sections 5–8)**, pp. 160–178, `doi:10.1137/25M1803383`; `arXiv:2510.01355`, p. 15, §5.1, **Problem 5.1**), originating in **T. Ilmanen**, *Lectures on Mean Curvature Flow and Related Equations*, **printed p. 37 (PDF p. 39)** (`https://math.jhu.edu/~js/Math745/ilmanen.mcflow.pdf#page=39`). Problem 5.1 asks whether every complete, smoothly embedded self-shrinker $\Sigma^2 \subset \mathbb{R}^3$ with an asymptotically cylindrical spatial end must be the round cylinder $\mathbb{S}^1(\sqrt{2}) \times \mathbb{R}$ (distinct from the backward-time tangent-flow uniqueness Conjecture 5.2).
- **Overview of the Four Rigorous Results**:

| Result | Regime & Hypotheses | Core Theorem / Exact Formula |
|---|---|---|
| **Theorem 1** (`proof.md`, §3) | All dimensions $d, k \ge 1$; positive radial graph $(Y, \sqrt{2d}\,q(Y,\omega)\omega)$ over $a \le |Y| \le b$ ($a^2 \ge 2k$) with $h = \pm(q-1) \ge 0$ | Quantitative annular bound $h(Y, \omega) \ge (\min_{|Y'|=a} h)\frac{b^2 - |Y|^2}{b^2 - a^2}$. Letting $b \to \infty$, any connected one-sided cylindrical end with $\liminf h = 0$ is cylindrical, forcing global cylindrical rigidity of complete embedded shrinkers containing it—with **no global one-sidedness** and **no a priori decay rate**. |
| **Theorems 2 & 3** (`proof.md`, §4) | 3D cylinder $\mathbb{S}^1(\sqrt{2}) \times \mathbb{R}$, inverse coordinate $x = 1/y$, $\ell = \log y$; leading $U_2 = a\cos 2\theta$, free $U_7 = B_+ z^3 + B_- z^{-3}$; real ends in $C^{14}([0, \varepsilon)_x; C^2(S^1))$ | Full recursive formal jet classification through $x^{14}$ (complete nonzero even table $U_2, U_4, U_6, U_8, U_{10}, U_{12}$). No logarithm through $x^{13}$; first forced quartic log $+x^{14}\ell\,\mathcal{R}(a)\cos 4\theta$ with $\mathcal{R}(a) = 760320\,a^2 + \frac{268529292}{3575}\,a^4 - \frac{124416}{46475}\,a^6$ (invariant under arbitrary $B_+, B_-$), unique positive root $a_* \in (167, 168)$. Forces $a = 0$ and $q - 1 = O(y^{-7})$ for every $C^{14}_x(C^2_\theta)$-compactifiable end with $0 \le a < 167$. |
| **Theorem 4** (`proof.md`, §5) | Whole 3D cylinder, formal polynomial–trigonometric radial-graph deformation jets | Exact tilted-axis cylinder radial graph has 2nd-order term $W_2 - \frac{1}{4}\rho^2 h_2$ (correcting naive kernel-orthogonal reconstruction $W_2$). After untwisting the first-order tilt, the 4th-order neck-pinch Hermite projection is $8(\alpha + \rho^2/4)^2 = 0$, uniquely fixing $\alpha = -\rho^2/4$ and yielding all-order formal rotational rigidity. |
| **Propositions 1–3** (`proof.md`, §6) | 3D linear axial ODE ($m \ge 2$, $p = m^2 - 2$), weighted $L^2(\mathbb{R})$, rotational Killing fields | Exact real-axis connection formula $f_p(y) - (-1)^p f_p(-y) = \frac{(-\partial_y)^{p-1}(\sqrt{\pi}e^{y^2/4})}{(p-1)!}$ (explicitly related to parabolic cylinder functions **NIST DLMF 12.5.1**), positive weighted Carleman commutator $\|e^\phi H e^{-\phi} v\|_2^2 \ge \tau\|v'\|_2^2 + \frac{\tau(\tau^2-1)}{16}\|yv\|_2^2$ ($\tau > 1$), and zero rotational Killing flux along polynomial-growth ends. |

- **Delimited Prior-Art Attribution**:
  1. *Global one-sided rigidity and local radius identities*: **Cavalcante–Espinar** (*BLMS* **48** (2016), 242–250, published Thms. 1.2 & 1.3 — both interior and exterior global one-sided results); **Impera–Pigola–Rimoldi** (`arXiv:1803.02332`, §2, Thm. A and Eqs. (4)–(7), providing the local drift-Laplacian identities $\mathcal{L}|Z| = (d - |\nu_{\mathrm{ang}}|^2)/|Z| - |Z|/2$ and $\mathcal{L}|Y|^2 = 2(k - |\nu_Y|^2) - |Y|^2$, which interface directly with our finite-annulus barrier $\phi = (b'^2 - r^2)/(b'^2 - a^2)$ at an angular minimum while Theorem 1 adds the explicit lower bound with an uncontrolled inner boundary $|Y| = a$); **Hieu–Duyen** (`arXiv:2012.04509`, §3.3); and **Colding–Minicozzi** strong Frankel theorem (*Compositio Math.* **161** (2025), 947–958; `arXiv:2306.08078`, Cor. 0.5, Thms. 0.7 & 2.29 — whose global and large-ball versions require control inside the central ball and on its boundary).
  2. *Cylindrical linear indicial modes, infinite-order uniqueness, and finite-order local ends*: **Lu Wang** (*Crelle* **715** (2016), 207–230, **Thm. 1.1**, **Thm. 1.3**, and **§4.1, Eq. (4.1) & Lemma 4.1**, directly credited for linear variable separation and slow algebraic modes $z^{2(1-\mu_j)}$; also *JAMS* **27** (2014), 613–638 and `arXiv:1610.04904`, Thm. 1.1). Our contribution in Theorems 2–3 is the nonlinear 14th-order logarithmic resonance $\mathcal{R}(a)$, its invariance under $U_7$, and the $C^{14}$-compactified consequence.
  3. *Whole-cylinder Jacobi kernel, Gaussian Hermite moments $8, 64$, and second-order obstruction*: **Jonathan J. Zhu** (`arXiv:2011.01633`, **§§4 & 6, Props. 4.3 & 4.8**), directly credited for the general second-order projection obstruction, rotational gauge slice, and isolation theory. Our Theorem 4 contributes the exact fixed-axis radial-graph offset $-\frac{1}{4}\rho^2 h_2$ and the resulting fourth-order tilt-coupled projection $8(\alpha + \rho^2/4)^2 = 0$.
  4. *Adjacent global and recent literature* (`proof.md`, §7): Colding–Minicozzi (*Ann. Math.* 2012, 2015), Colding–Ilmanen–Minicozzi (`1304.6356`), Guang–Zhu (`1603.09435`), Brendle (`1411.4640`), Bernstein–Wang (`1504.01996`), Chodosh–Choi–Schulze (`2302.08409`, *Crelle* 2025), Sun–Wang (`1811.05387`), Choi–Haslhofer–Hershkovits (`1810.08467`, *Invent. Math.* 2022), Bamler–Kleiner (`2312.02106v3`), Du–Zhu (*Adv. Math.* 2025), Silva Neto (`2610.25831`), Liu (`2611.02303`), and Goel (`hexagonmath.org/2612.03106v2`, targeting Conjecture 5.2).
- **Honest Scope Boundaries**:
  - These four theorems resolve key one-sided annular, $C^{14}$-compactified, and formal-deformation regimes; they do **not** constitute a full unconditional proof of Haslhofer Problem 5.1 for arbitrary non-one-sided, non-compactified cylindrical ends, nor do they construct a mixed-end counterexample.
  - Theorem 3 does not prove that every cylindrical end admits a $C^{14}_x(C^2_\theta)$-compactification, does not assert convergence of the formal series or realizability of the root $a_* \in (167, 168)$, and does not exclude higher modes when $a = 0$.
  - **Verification split**: [`verify_haslhofer_p51_cylinder_rigidity.py`](verify_haslhofer_p51_cylinder_rigidity.py) certifies all finite exact rational/polynomial identities, dual-PDE jet recursions through $x^{14}$ with independent symbolic $(a, B_+, B_-)$, complete even tables $U_2 \dots U_{12}$, tilted-cylinder jets and Hermite projections, connection identities ($1 \le p \le 22$), and Carleman commutators; analytical PDE ingredients (strong minimum principle, analytic continuation, geodesic completeness, $C^{14}$ Taylor remainder and ODE induction, $L^2$ integration by parts, and divergence theorem) rest on the proofs in [`proof.md`](proof.md).

## Files & Reproducible Verification

| File | Description |
|---|---|
| [`proof.md`](proof.md) | Complete self-contained research paper (Abstract, Sections 1–8, dual PDE derivations, full proofs of Theorems 1–4 and Propositions 1–3, complete even Fourier table for $j = 2, 4, 6, 8, 10, 12$, prior-art matrix, and 27-entry primary bibliography) |
| [`verify_haslhofer_p51_cylinder_rigidity.py`](verify_haslhofer_p51_cylinder_rigidity.py) | Standalone offline Python 3.9+ stdlib-only exact rational verifier (pure 7-bit ASCII, pure LF, $\le 115$ cols, no shebang, zero floats, zero bare `assert`, zero `ast.Div`, zero `Path.write_text`) with dual PDE engines, `--tables` full even jet printer, and `--mutate` killing `41/41` physical single-edit source mutants |

### Verification Commands

```sh
PYTHONUTF8=0 python -B -S verify_haslhofer_p51_cylinder_rigidity.py
PYTHONUTF8=0 python -B -S -O verify_haslhofer_p51_cylinder_rigidity.py
PYTHONUTF8=0 python -B -S verify_haslhofer_p51_cylinder_rigidity.py --tables
PYTHONUTF8=0 python -B -S -O verify_haslhofer_p51_cylinder_rigidity.py --tables
PYTHONUTF8=0 python -B -S verify_haslhofer_p51_cylinder_rigidity.py --mutate
PYTHONUTF8=0 python -B -S -O verify_haslhofer_p51_cylinder_rigidity.py --mutate
```

### Verified Execution Record

Tested on Windows x86-64 under **CPython 3.9.13** (`PYTHONUTF8=0`), comparing `-B -S` and `-B -S -O` byte-for-byte:

- **Script file**: `verify_haslhofer_p51_cylinder_rigidity.py` — `24,692` bytes (`628` lines, max width `111 <= 115`), SHA-256 `19abebf87b7498de3bc183dc1601ecfbed9a60cac18b5e1995b74e85b0e86da7`.
- All six runs exited with code `0`, `0` bytes on `stderr`, and byte-identical ASCII/LF `stdout` between `-B -S` and `-B -S -O`:

| Command Mode | `stdout` Bytes | Shared Dual-Mode `stdout` SHA-256 |
|---|---:|---|
| Default (no flags) | `346` | `20fc4a47b6deb4f4e063f450868f710dbaa965acaef36698c6081461d26436ff` |
| `--tables` (complete $U_2 \dots U_{12}$) | `1,129` | `a1fd1f003229e871f9a164cbaa5e5754a7e1c4d297a73a2e911c73164270467a` |
| `--mutate` (`41/41` physical source mutants killed) | `395` | `9a3b0f1865fde1b8f9b77d01786a562bc95ff88e2b9bce9492953f23afcb978a` |

Exact `--mutate` `stdout` (identical in `-B -S` and `-B -S -O`, trailing LF):

```text
EL=metric; all-dim signed critical eq, inverse, barrier: OK
Full formal jets x^1..x^14; independent B+,B-; residual: R(a) cos(4 theta)
R(a)=760320 a^2 + 268529292/3575 a^4 - 124416/46475 a^6; 167<a*<168
Complete even tables U2..U12 verified; tilt offset=-rho^2/4; Hermite=8(alpha+rho^2/4)^2
Real connection (1<=p<=22) and Carleman commutator: OK
Physical semantic source mutations: 41/41 killed
```

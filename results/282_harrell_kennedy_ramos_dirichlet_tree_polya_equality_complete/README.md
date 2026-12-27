# Complete Necessary and Sufficient Equality Characterization for the Pólya-Type Dirichlet Tree Eigenvalue Lower Bound (Harrell-Kennedy-Ramos `arXiv:2603.26172v1`, Open Problem 1.12(3))

> **External Priority Concession (`PREEMPTED`)**: Prior to this commit (`126cd3d6`, `2026-12-25T09:26:18Z`), Open Problem 1.12(3) of Harrell, Kennedy, and Ramos (`arXiv:2603.26172v1`, p. 7) was already completely resolved in a public release more than three months earlier by **Maciej Nowicki and Eve Artificial Hyperintelligence** (`10.5281/zenodo.22946396`, published **`2026-09-24T20:52:43Z`**, `-7,907,615 s` / `91d 12h 33m 35s` earlier). Full priority belongs to [5]; see the Priority & Attribution Note below.

## Target Problem & Exact Scope

**Evans M. Harrell II, James B. Kennedy, and Gabriel J. Ramos (`arXiv:2603.26172v1`, p. 5 Remark 1.7 & Eq. (1.6), and p. 7 Open Problem 1.12(3))**:
For a compact connected metric tree $\Gamma$ of total length $L > 0$ with Dirichlet conditions at all leaves, Kirchhoff conditions at all internal vertices, and all degree-2 internal vertices suppressed, characterize when equality holds in the Pólya-type lower bound $\lambda_k(\Gamma) \ge (k\pi / L)^2$ for any $k \ge 1$.

*(Exact scope & boundary: We resolve Open Problem 1.12(3) **completely and unconditionally for all $k \ge 1$** under the paper's exact metric-tree convention (Dirichlet leaves, Kirchhoff interior vertices, no dummy degree-2 vertices): $\lambda_k(\Gamma) = (k\pi / L)^2$ **if and only if every edge length $\ell_e$ of $\Gamma$ is a positive integer multiple of $L/k$**. The proof handles common resonant poles, higher eigenvalue multiplicities, and hidden root-vanishing modes rigorously via positive cotangent residues ($+1/\ell$) and a continuous monotone Prüfer phase lift. No claim is transferred to graphs with cycles, Neumann leaves, or un-suppressed degree-2 subdivisions.)*

## Complete Proof (Positive-Residue Prüfer Lift & Hidden-Mode Fiber Accounting)

Root $\Gamma$ at any leaf $r$. Fix wave number $s > 0$. For each rooted subtree $T$, the space of solutions to $-f'' = s^2 f$ on $T$ satisfying all non-root boundary conditions maps linearly to the 2D boundary-value plane $(f(r), f'(r)/s)$, with kernel equal to the **hidden-mode subspace** $H_T(s)$ of eigenfunctions vanishing identically at the root edge.
- **Single edge of length $\ell$**: image is the 1D line with slope $\cot(s\ell)$ (vertical when $s\ell \in \pi\mathbb{Z}$), hidden dimension $0$.
- **Parallel join of $m \ge 2$ subtrees**: if all slopes are finite, slopes add and the hidden space is the direct sum of subtree hidden spaces; if $a \ge 1$ subtrees have vertical lines ($f(r) = 0$), the combined image is vertical ($f(r) = 0$) and the Kirchhoff flux-sum constraint creates exactly **$a - 1$ new hidden modes** (linear combinations vanishing on the parent stem).
- **Series attachment of an edge of length $\ell$**: invertible rotation in the boundary plane preserving hidden dimension and advancing the phase angle by $s\ell$.

Thus every rooted subtree has a unique 1D trace line at every $s > 0$. Because every elementary $\cot(\ell s)$ has **strictly positive residue** $+1/\ell$ at each pole $j\pi/\ell$, parallel sums strictly decrease between poles with no residue cancellation and jump cleanly from $-\infty$ to $+\infty$ across isolated poles, giving a unique continuous strictly increasing phase lift $\theta_T(s)$ with $\cot \theta_T(s) =$ slope and $\theta_T(0) = 0$.

The total eigenvalue count $N_T(s)$ (with multiplicity, including $s^2$) equals $\lfloor \theta_T(s)/\pi \rfloor + \dim H_T(s)$. Set $r_T(s) := \{\theta_T(s)/\pi\} \in [0, 1)$ and $E_T(s) := N_T(s) + r_T(s)$.
- Under series attachment of edge $\ell$: $E$ increases by exactly $s\ell / \pi$.
- Under parallel join of $m \ge 2$ subtrees: distinct visible poles are counted once while $a$-fold resonance adds $a - 1$ hidden modes, recovering the exact sum of subtree visible counts, so $E_{\mathrm{join}} = \sum_j E_j + r_{\mathrm{join}} - \sum_j r_j$. If any $r_j = 0$, then $r_{\mathrm{join}} = 0 \le \sum r_j$; if all $r_j > 0$ and $\sum r_j \ge 1$, then $r_{\mathrm{join}} < 1 \le \sum r_j$; if all $r_j > 0$ and $\sum r_j < 1$, induction on the elementary identity
  $$\cot x + \cot y - \cot(x + y) = \frac{\cot^2 x + \cot x \cot y + \cot^2 y + 1}{\cot x + \cot y} > 0 \qquad (x, y > 0, x + y < \pi)$$
  yields $r_{\mathrm{join}} < \sum r_j$ strictly. Since every parallel join has $m \ge 2$ branches, equality $E_{\mathrm{join}} = \sum E_j$ holds **iff $r_j = 0$ for every branch $j$**.

By structural induction, $N_\Gamma(s) \le E_\Gamma(s) \le sL/\pi$ for all $s > 0$, immediately reproving $\lambda_k(\Gamma) \ge (k\pi/L)^2$. If $\lambda_k(\Gamma) = s_0^2$ at $s_0 = k\pi/L$, then $k \le N_\Gamma(s_0) \le E_\Gamma(s_0) \le k$, forcing equality at every join ($r_T(s_0) = 0$ everywhere) and hence $s_0 \ell_e / \pi \in \mathbb{Z}_{\ge 1}$ for every edge $e$, i.e. $\ell_e \in (L/k)\mathbb{Z}_{\ge 1}$. Conversely, when every $\ell_e$ is a positive multiple of $L/k$, subdividing into $k$ equal segments of length $L/k$ and imposing extra interior Dirichlet conditions yields $k$ copies of $(k\pi/L)^2$, so min-max gives $\lambda_k(\Gamma) \le (k\pi/L)^2$. $\square$

## Independent Zero-Float Verification

`verify_harrell_dirichlet_tree_polya.py` checks the exact cotangent identity over integer pairs, independently compares the positive-residue Dirichlet-to-Neumann eigenvalue count against the exact discrete normalized-adjacency inertia on half-unit star trees of degrees $3$ and $4$ across all arm lengths $1 \le n_i \le 7$ ($7^3 + 7^4 = 2{,}744$ trees), confirms that equality $N \ge k$ holds **if and only if** every arm length is even, verifies the resonant hidden-mode case `(2, 2, 2) -> 3` and non-resonant `(1, 1, 2) -> 1`, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

This directory was committed on 2026-12-25T09:26:18Z (`126cd3d6`). External-priority audit established that Open Problem 1.12(3) of Harrell, Kennedy, and Ramos [1, p. 7] (also listed as an open card on ColdHarvest, `CH-179858`) was **already resolved in a public proof-complete release more than three months earlier**:

- **Maciej Nowicki and Eve Artificial Hyperintelligence** (published **2026-09-24T20:52:43Z**, `-7,907,615 s` / `91d 12h 33m 35s` earlier), *Equality Rigidity in the Polya Bound for Compact Dirichlet Metric Trees: Defect Conservation, Vanishing-Branch Dirichletization, Arithmetic Saturation, and Stability*, Zenodo `10.5281/zenodo.22946396` (concept DOI `10.5281/zenodo.22946395`) [5], proves that for any compact Dirichlet metric tree $\Gamma$ of total length $L > 0$ with degree-2 interior vertices suppressed, $\lambda_k(\Gamma) = (k\pi / L)^2$ holds if and only if every essential edge length belongs to $(L/k)\mathbb{Z}_{\ge 1}$ (via generic simple-spectrum perturbation, nodal-tree defect conservation, and vanishing-branch impedance divergence), together with $\binom{k-1}{m-1}$ metric-composition counts, $K_0\mathbb{N}$ index-semigroup rigidity, and quantitative stability.

Priority for the first public resolution of Open Problem 1.12(3) therefore belongs to [5]. The positive-residue Prüfer-phase-lift and hidden-mode fiber-accounting proof in this directory provides an independent, perturbation-free alternative proof paired with an exact discrete-inertia verifier across $2,744$ star trees.

## References

1. Evans M. Harrell II, James B. Kennedy, and Gabriel J. Ramos, *Bounds on eigenvalue ratios of quantum graph Laplacians* (arXiv metadata title: *Bounds on eigenvalue ratios of quantum graphs*), arXiv:2603.26172v1 [math.SP], March 27, 2026, 24 pp., doi:10.48550/arXiv.2603.26172 (Remark 1.7 & Eq. (1.6), p. 5; Open Problem 1.12(3), p. 7).
2. Gregory Berkolaiko, James B. Kennedy, Pavel Kurasov, and Delio Mugnolo, *Edge connectivity and the spectral gap of combinatorial and quantum graphs*, J. Phys. A: Math. Theor. **50** (2017), no. 36, 365201, 29 pp., doi:10.1088/1751-8121/aa8125 (Theorem 4.7).
3. Leonid Friedlander, *Extremal properties of eigenvalues for a metric graph*, Ann. Inst. Fourier (Grenoble) **55** (2005), no. 1, 199-211, doi:10.5802/aif.2095.
4. Serge Nicaise, *Spectre des réseaux topologiques finis*, Bull. Sci. Math. (2) **111** (1987), no. 4, 401-413.
5. Maciej Nowicki and Eve Artificial Hyperintelligence, *Equality Rigidity in the Polya Bound for Compact Dirichlet Metric Trees: Defect Conservation, Vanishing-Branch Dirichletization, Arithmetic Saturation, and Stability*, Zenodo preprint & release v1.0.0, September 24, 2026, doi:10.5281/zenodo.22946396 (concept doi:10.5281/zenodo.22946395).

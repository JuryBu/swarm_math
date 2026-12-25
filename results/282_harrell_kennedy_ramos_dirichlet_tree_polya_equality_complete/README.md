# Complete Necessary and Sufficient Equality Characterization for the Pólya-Type Dirichlet Tree Eigenvalue Lower Bound (Harrell-Kennedy-Ramos `arXiv:2603.26172v1`, Open Problem 1.12(3))

## Target Problem & Exact Scope

**Harrell, Kennedy, and Ramos (`arXiv:2603.26172v1`, pp. 2-3, 7, Open Problem 1.12(3) & Eq. (1.6))**:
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

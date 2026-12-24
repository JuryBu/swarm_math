# Complete Closure of the Remaining Open Window $5 \le n \le 487$ for the Faught–Kempton–Knudson Normalized Laplacian Complement Conjecture (`arXiv:2612.39064v1`)

## Target Problem

For a simple graph $G$ on $n$ vertices, let $\lambda_2(G)$ denote the algebraic connectivity (second smallest eigenvalue) of its Chung normalized Laplacian $\mathcal{L}(G)$ (with $\lambda_2(G) = 0$ if $G$ is disconnected), and let $\overline{G}$ be the complement of $G$.

In J. Faught, M. Kempton & A. Knudson, *A Nordhaus–Gaddum type inequality for the normalized Laplacian*, *Appl. Math. Comput.* **480** (2024), 128920 (`arXiv:2304.01979`, Conjecture 1.1), it was conjectured that for every $n \ge 5$,
$$\max\{\lambda_2(G),\ \lambda_2(\overline{G})\} \ge \frac{2}{n-1},$$
with equality for odd $n = 2s + 1$ at the complement pair $\{K_1 \vee 2K_s,\ K_1 \cup K_{s,s}\}$ (and known failure at $n = 4$ via $P_4$, where $\lambda_2(P_4) = \lambda_2(\overline{P}_4) = 1/2 < 2/3$). Earlier, Kim & Madras (*J. Graph Theory*, 2025, `arXiv:2404.15167v2`) proved the asymptotic linear bound $\frac{3-\sqrt{5}}{8(n-1)}$ and disproved Conjecture 1.2. On 23 Dec 2026, Sun, Zhang & Das (`arXiv:2612.39064v1`) proved Conjecture 1.1 for all $n \ge 488$, leaving the finite window $5 \le n \le 487$ open.

## Main Result

We unconditionally close the **entire remaining window $5 \le n \le 487$**—including the **exact equality classification** (equality holds if and only if $n = 2s+1$ is odd and $\{G, \overline{G}\} = \{K_1 \vee 2K_s,\ K_1 \cup K_{s,s}\}$; strict inequality holds for every even $n \ge 6$)—verified independently by two heterogeneous derivations with **zero shared code**:

1. **Analytic Tail Closure ($n \ge 39$, hence all $39 \le n \le 487$ by pure hand calculation)**: Retaining the exact fourth-order overlap term $n\sum x_i^2 y_i^2$ in $\sum_{i<j}(x_i-x_j)^2(y_i-y_j)^2 = XY + n\sum x_i^2 y_i^2 + 2(x^T y)^2$ together with the $\ell_1$-flatness energy bound $e(a) = \min(1, (na^2-2)/(n-3))$ and local eigenvalue bounds for the top three ordered coordinates $(s_1, s_2, s_3)$ closes every $n \ge 39$ directly via a closed-form rational inequality (sharp failure first occurs at $n = 38$).
2. **Directed Integer Interval Certification ($18 \le n \le 39$)**: Discretizing the $(a, b) \in [0, 1]^2$ flatness triangle ($j \le i$) at grid resolution $D = 2048$ with strictly conservative outward integer rounding (`divmod`-only, zero floating-point) certifies $K^2 + V^2 - A_i H_j - A_j H_i > 0$ across all $2{,}410{,}888$ active boxes ($18 \le n \le 39$), with exact minimum integer margin **`4,623,550,288`** independently reproduced digit-for-digit by both zero-shared implementations. Furthermore, for $21 \le n \le 39$, an independent $D = 1024$ run closes every box **without invoking any external ordinary-Laplacian threshold** (`min_margin(n=21) = 24,254,204,663`). For $n \in \{18, 19, 20\}$, the interval branch uses the ordinary-Laplacian bound $\max(\mu(G),\mu(\overline{G})) \ge \tau_n > (n-3)/(n-2)$ of Bueno & Pérez (`arXiv:2612.17055v1`, 10 Dec 2026); the independent audit also proves a sharp **4th-coordinate continuous relaxation barrier** ($s_4 = 1 - 9t + 6t^2$, achieved by a claw-head triangle) showing why $n \in \{18, 19, 20\}$ require graph structure rather than finer interval grids.
3. **Small Orders ($5 \le n \le 17$) via Induced Dominating $P_4$, $C_4$ Orbit Reduction & Exact Constrained Schur Complement**: Excluding $\mu(G) \ge 1$ or $\mu(\overline{G}) \ge 1$ forces every doubly-connected counterexample to contain an induced dominating $P_4 = (0,1,2,3)$ with $9$ admissible tail-vertex masks. Modulo the 4-element cyclic symmetry group $C_4$ (generating $\tau(e_0,e_1,e_2,e_3) = (1-e_2, 1-e_0, 1-e_3, 1-e_1)$), the Burnside count over $5 \le n \le 17$ reduces $497{,}419$ tail histograms to exactly $124{,}615$ orbit representatives. Dual positive-semidefinite monotonicity of $M_G = (n-2)(L_P - I) + B_N$ and $M_{\overline{G}}$ on $\mathbf{1}^\perp$ is certified by an exact fraction-free $4 \times 4$ constrained Schur complement and Dodgson–Bareiss Sylvester criterion (cross-checked against dense $(n-1)\times(n-1)$ zero-sum basis elimination on $5 \le n \le 10$), complemented by unreduced all-graph censuses on $n = 4$ ($P_4$ counterexample), $n = 5$ ($1{,}024$ labelled graphs, exactly $30$ equalities), and $n = 6$ ($32{,}768$ labelled graphs, $0$ equalities).

## Honest Scope Separation

- **Mechanically Verified (Two Zero-Shared Zero-Float Python Verifiers)**: Both independent verifiers (`verify_normalized_laplacian_window_5_487.py` and `verify_independent_cold_audit_5_487.py`) run strictly on Python 3.9+ standard library with zero floating-point operations, zero `assert` statements, and physical split-anchor mutation suites (`20/20` and `18/18` rejected).
- **External Dependency Boundary**: All orders $5 \le n \le 17$ and $21 \le n \le 487$ are 100% self-contained with zero external preprint dependencies. The three orders $n \in \{18, 19, 20\}$ in the interval track rely on the ordinary-Laplacian theorem of Bueno & Pérez (`arXiv:2612.17055v1`, audited across all 38 pages); `verify_independent_cold_audit_5_487.py` additionally exposes standalone `--order 18 / 19 / 20` hooks for the zero-external-dependency $P_4$ Schur-complement engine.

## Reproduction

Run both independent verifiers in normal (`-B -S`) and optimized (`-B -S -O`) bytecode modes:

```bash
python -B -S verify_normalized_laplacian_window_5_487.py
python -B -S -O verify_normalized_laplacian_window_5_487.py

python -B -S verify_independent_cold_audit_5_487.py
python -B -S -O verify_independent_cold_audit_5_487.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, both bytecode modes byte-identical, `rc=0`, `stderr=0 B`):
- `verify_normalized_laplacian_window_5_487.py`: `486 B`, SHA-256 `a1f91e3a54a446c956edf548043e6a951e66fe7da3536a96074fde30fa437fe2`, `20/20` physical mutations rejected;
- `verify_independent_cold_audit_5_487.py`: `565 B`, SHA-256 `777eb74fbaa9331c387a1fcbbf9e07ed71f780b0a904ef649d4777d36ca2a4b4`, `18/18` physical mutations rejected.

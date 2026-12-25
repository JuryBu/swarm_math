# Strict Separation of Unbalanced vs. All Balanced Bridge Graphs for Maximum Normalized Algebraic Connectivity (`arXiv:2612.39064v1`, Problem 7.2)

## Target Problem & Exact Scope

In **Shaowei Sun, Ziao Zhang, and Kinkar Chandra Das** (`arXiv:2612.39064v1`), Problem 7.2 asks for the extremal graphs minimizing $\max\{\lambda_2(G), \lambda_2(\overline{G})\}$ and $\lambda_2(G) + \lambda_2(\overline{G})$ over graphs $G$ with both $G$ and $\overline{G}$ connected, where $\lambda_2$ denotes the normalized Laplacian algebraic connectivity, and specifically whether extremal graphs must come from the balanced bridge family $\mathcal{H}_n$ joining a clique $K_k$ to a balanced complete bipartite block $K_{b,b}$ via a path of $\ell$ internal vertices.

We strictly refute the uniqueness question for the **maximum objective** $\max\{\lambda_2(G), \lambda_2(\overline{G})\}$ across an infinite sequence of even orders (without claiming to determine the global minimizer or the sum objective):

- **Explicit Unbalanced Family**: For every integer $r \ge 100$, set $s = 6r - 1$, $D = 16r^2 - 4r + 1$, $T = 2rD$, $n = 2sT$, and $m = n - s = 2b_1 + 1$. Let $H^\natural$ attach a clique $K_{4r}$ via a path of $2r - 1$ internal vertices to the smaller side of the unbalanced complete bipartite graph $K_{b_1, b_1+1}$. Both $H^\natural$ and $\overline{H^\natural}$ are connected, and $H^\natural \notin \mathcal{H}_n$.
- **Upper Bound on $H^\natural$**: Explicit test vectors yield $\max\{\lambda_2(H^\natural), \lambda_2(\overline{H^\natural})\} < U := (2s + 1/4)/n$.
- **Four-Zone Rational Separation Against Every Balanced Bridge Graph**: For any same-order balanced bridge graph $H(k, \ell, b) \in \mathcal{H}_n$ ($h = k + \ell = n - 2b$ is even, hence $h \ne s$):
  1. **Zone 1 ($h \le s - 1, \ell \le 3r$)** and **Zone 2 ($h \le s - 1, \ell > 3r$)**: Direct variational energy-variance bounds on $H$ give $Q/E \le A < T - r^2$, hence $\lambda_2(H) \ge 1/A > U$.
  2. **Zone 3 ($h \ge s + 1, b \ge n/4$)** and **Zone 4 ($h \ge s + 1, 2 \le b < n/4$)**: Restoring the $\ell + 1$ bridge edges in $\overline{H}$ produces an ideal graph $J$ whose antisymmetric bipartite eigenvector $v$ isolates edge-deletion loss to $O(1/b)$, yielding $\lambda_2(\overline{H}) \ge \min\{(h - 1/b)/(h + b - 1), 1 - 4e\} > U$ (covering all $b \ge 2$ without any asymptotic assumption on $b$).

## Verification

Run `python -B -S verify_sun_zhang_das_2612_39064_bridge_separation.py` and `python -B -S -O verify_sun_zhang_das_2612_39064_bridge_separation.py` (standard library only, zero floating-point arithmetic, 8 physical source-level mutations verified and rejected).

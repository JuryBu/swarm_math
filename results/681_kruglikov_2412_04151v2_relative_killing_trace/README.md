# The Determinant Connection and Curvature Trace of the Relative Killing Equation

## Problem Source
- **Paper**: Boris Kruglikov, *Rational first integrals and relative Killing tensors*, *Journal of Geometry and Physics* **225** (2026), 105819, DOI: `10.1016/j.geomphys.2026.105819`, `arXiv:2412.04151v2`.
- **Target**: **Remark 4** (p. 3 in arXiv v2; p. 4 in the published Elsevier version) — conjecturing that flatness of the canonical holonomic prolongation connection $D_g^L$ of the relative Killing tensor equation $\nabla_{(i}K_{j_1\dots j_d)} = L_{(i}K_{j_1\dots j_d)}$ implies closedness of the cofactor $1$-form ($dL = 0$) in arbitrary tensor degree $d \ge 1$ and arbitrary dimension $m \ge 2$.

## Main Results
For any smooth real pseudo-Riemannian manifold $(M^m, g)$ of dimension $m \ge 2$ and arbitrary metric signature, any tensor degree $d \ge 1$, and any smooth cofactor $1$-form $L$, let $D^L$ be the canonical holonomic prolongation connection of rank
$$
N = \frac{(m+d-1)!(m+d)!}{(m-1)!\,m!\,d!\,(d+1)!}.
$$
1. **Exact Determinant Connection & Curvature Trace (Main Theorem)**: The determinant line bundle of the formal prolongation bundle identifies canonically with the determinant of the ordinary Killing symbol bundle tensored with $H^{\otimes N}$ (where $H = M \times \mathbb{R}$ carries $d - L$). Under this identification its determinant connection is induced by the flat Levi-Civita determinant connection on the symbol and by $d - L$ on each line factor, yielding the unconditional identity
   $$
   \operatorname{tr} F(D^L) = -N\, dL.
   $$
2. **Two Independent Proofs**:
   - **Twisted covariant jet splitting**: Forming covariant Taylor jets $q_k = (\mathbb{D}^k K)(z^k; v^d)/k!$ with $\mathbb{D} = \nabla \otimes (d-L)$, torsion-freeness forces every derivative-commutation remainder (including at closure $k=d$) to have order at most $k-1$ in $K$, so every diagonal block is strictly $(\nabla_a^{G_k} - L_a)w_k$ unpolluted by $dL$ or $\delta dL$, while pseudo-orthonormal coordinate reflections force every $\mathfrak{so}(g)$ generator to be traceless on every natural symbol module $G_k$.
   - **Raw coordinate jet recursion + pointwise gauge covariance**: The explicit coordinate recursion shows the diagonal difference between $D^L$ and $D^0$ at a point $x$ depends only on the value $L(x)$ (not its derivatives); matching $df(x)=L(x)$ via the triangular $e^f$-gauge intertwiner of determinant $e^{Nf}$ independently recovers $-N\,L(x)$.
3. **Complete Resolution of Remark 4 (Corollary)**: Since $N > 0$, flatness of $D^L$ forces $dL = 0$ in all dimensions $m \ge 2$, all degrees $d \ge 1$, and all metric signatures; locally on contractible neighborhoods, $D^L$ is flat if and only if $dL = 0$ and $g$ has constant sectional curvature.

## Contents & Independent Verification
- `manuscript.md`: Complete, self-contained proof (all referee refinements incorporated, including exact low-degree attribution for $d=1,2$ and Section 2.1, Proposition 2.3 citation for [3]).
- `verify_relative_killing_trace.py`: Primary offline pure Python 3.9+ stdlib verifier (exact rational construction of full prolongation connection and curvature matrices across all 8 pairs $m \in \{2,3\}, d \in \{1,2,3,4\}$ on a non-flat curved metric with non-closed $\delta dL \neq 0$ cofactor + `24/24` single-line mathematical mutations via `--mutate`).
- `independent_verify_relative_killing_trace.py`: Zero-shared-code independent verifier written from scratch directly from `manuscript.md` (5 indefinite off-diagonal variable-curvature Lorentzian models $(m,d) \in \{(2,1),(2,2),(3,1),(2,3),(3,2)\}$ with non-closed $\delta dL \neq 0$ cofactors, full $A_a/\partial A/F_{ab}$ matrices, covariant diagonal block check, full gauge intertwiner $A'G+\partial G=GA$, and $\mathfrak{so}(1,1)$ reflection tracelessness + `27/27` single-line physical mutations via `--mutate`).

```bash
python -B -S verify_relative_killing_trace.py
python -B -S -O verify_relative_killing_trace.py
python -B -S verify_relative_killing_trace.py --mutate
python -B -S independent_verify_relative_killing_trace.py
python -B -S -O independent_verify_relative_killing_trace.py
python -B -S independent_verify_relative_killing_trace.py --mutate
```

# Exact Full-Active-Face First-Order Rigidity $8|t| + 16\max(|\alpha|, |\beta|, |\gamma|)$ and Strict Local Isolation of the Tetrahedral Frame (Nechita-Laurent `arXiv:2612.36545v1`, Remark 5.6)

## Target Problem & Exact Scope

**Nechita and Laurent (`arXiv:2612.36545v1`, pp. 17-18, Theorem 5.3 & Remark 5.6)**:
Analyze local rigidity and uniqueness of the optimal six-qubit tetrahedral tight-frame configuration $U^\star$ attaining $\max_{\varepsilon \in \{\pm 1\}^6} \varepsilon^\top U^\star \varepsilon = 10$ on the 4-dimensional local manifold of unit-norm tight frames ($U^2 = 2U$, $\mathrm{diag}(U) = \mathbf{1}$).

*(Exact scope & boundary: We determine the **exact full-active-face first-order directional derivative** across all $24$ active sign vectors $\varepsilon \in \{\pm 1\}^6$ satisfying $\varepsilon^\top U^\star \varepsilon = 10$: $\max_{\varepsilon \in V(F_{U^\star})} \varepsilon^\top \Delta \varepsilon = 8|t| + 16\max(|\alpha|, |\beta|, |\gamma|)$, proving strict local isolation of $U^\star$ (correcting sub-sampled 6-face sharp-direction claims where $(1,0,1,0)$ and $(-1,0,0,1)$ actually give $24$, not $8$). We also give a short proof of uniqueness within the equirotated coordinate-plane family ($10 + 2\sin 2\theta > 10$ for $0 < \theta \le \pi/4$) and exclude double orthonormal bases, bipyramids, pentagonal pyramids, and icosahedral ETFs. Global uniqueness over all six-tuples remains open.)*

## Complete Proof

Take the tetrahedral frame $v_1, \dots, v_6$ formed by $(1, \pm 1, 0)/\sqrt{2}$, $(1, 0, \pm 1)/\sqrt{2}$, $(0, 1, \pm 1)/\sqrt{2}$ with Gram matrix $U^\star$. Using the orthogonal image/kernel basis vectors $c_1, c_2, c_3, k_1, k_2, k_3$ of squared norm $4$, differentiating $U^2 = 2U$ kills the diagonal blocks and leaves $\Delta = \sum_{i,j} M_{ij}(c_i k_j^\top + k_j c_i^\top)$. The six zero-diagonal constraints $\Delta_{rr} = 0$ have independent rank $5$ (trace vanishes automatically), giving by the implicit function theorem a smooth 4-dimensional chart around $U^\star$ parameterized by
$$M = \begin{pmatrix} t & \alpha & \beta \\ -\alpha & -t & \gamma \\ \beta & -\gamma & t \end{pmatrix}.$$

Exhaustively checking all $2^6 = 64$ sign vectors $\varepsilon \in \{\pm 1\}^6$ shows that **exactly 24** satisfy $\varepsilon^\top U^\star \varepsilon = 10$ (equivalently $\|c^\top \varepsilon\|^2 = 20$). Evaluating $2 (c^\top \varepsilon)^\top M (k^\top \varepsilon)$ over all 24 active sign vectors yields **12 distinct linear functionals** (each occurring twice):
$$\pm 8 t \pm 16 \xi \qquad (\xi \in \{\alpha, \beta, \gamma\}, \text{ both signs independent}).$$
Hence the exact first-order directional maximum is
$$\max_{\varepsilon \in V(F_{U^\star})} \varepsilon^\top \Delta \varepsilon = 8|t| + 16\max(|\alpha|, |\beta|, |\gamma|) \ge 8\|(t, \alpha, \beta, \gamma)\|_\infty,$$
with nonzero equality with $8\|\cdot\|_\infty$ solely along the $t$-axis. By compactness of the unit tangent sphere, $U^\star$ is strictly locally isolated. In the equirotated coordinate-plane family rotating all three orthogonal pairs by a common angle $\theta \in (0, \pi/4]$, an appropriate sign choice sums to $\sqrt{2}((2,1,0)\cos\theta + (0,1,2)\sin\theta)$ of squared norm $10 + 2\sin(2\theta) > 10$, proving uniqueness within that family. $\square$

## Independent Zero-Float Verification

`verify_nechita_laurent_tetrahedral_rigidity.py` enumerates all 64 sign vectors, certifies the exact multiset of 24 active linear functionals ($\pm 8t \pm 16\xi$, multiplicity 2 each), checks the exact closed-form support formula $8|t| + 16\max(|\alpha|, |\beta|, |\gamma|)$ across all $5^4 = 625$ integer tangent probes, certifies the equirotation witness pair $(10, 0, \pm 2)$ giving $10 + 2\sin(2\theta)$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

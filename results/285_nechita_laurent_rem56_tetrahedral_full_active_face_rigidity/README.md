# Exact Full-Active-Face First-Order Rigidity $8|t| + 16\max(|\alpha|, |\beta|, |\gamma|)$ and Strict Local Isolation of the Tetrahedral Frame (Nechita-Laurent `arXiv:2612.36545v1`, Remark 5.6)

## Target Problem & Exact Scope

**Ion Nechita and Monique Laurent (`arXiv:2612.36545v1`, pp. 17–19, Theorem 5.3, Proposition 5.4 & Remark 5.6)**:
Analyze the local directional support functional of the optimal six-qubit tetrahedral tight-frame configuration $U^\star$ attaining $\max_{\varepsilon \in \{\pm 1\}^6} \varepsilon^\top U^\star \varepsilon = 10$ on the 4-dimensional local manifold of unit-norm rank-3 tight frames ($U^2 = 2U$, $\mathrm{diag}(U) = \mathbf{1}$).

*(Exact scope & boundary: We derive the **exact closed-form full-active-face first-order directional derivative** across all $24$ active sign vectors $\varepsilon \in \{\pm 1\}^6$ satisfying $\varepsilon^\top U^\star \varepsilon = 10$ on the 4-dimensional tight-frame tangent chart $M(t, \alpha, \beta, \gamma)$: $\max_{\varepsilon \in V(F_{U^\star})} \varepsilon^\top \Delta \varepsilon = 8|t| + 16\max(|\alpha|, |\beta|, |\gamma|)$, yielding an elementary first-order proof of strict local isolation on $\{U^2 = 2U, \mathrm{diag}(U) = \mathbf{1}\}$ together with uniqueness within the equirotated coordinate-plane family ($10 + 2\sin 2\theta > 10$ for $0 < \theta \le \pi/4$). For unconditional global uniqueness over all six-tuples, see the prior work of Maley [2] noted below.)*

## Complete Proof

Take the tetrahedral frame $v_1, \dots, v_6$ formed by $(1, \pm 1, 0)/\sqrt{2}$, $(1, 0, \pm 1)/\sqrt{2}$, $(0, 1, \pm 1)/\sqrt{2}$ with Gram matrix $U^\star$. Using the orthogonal image/kernel basis vectors $c_1, c_2, c_3, k_1, k_2, k_3$ of squared norm $4$, differentiating $U^2 = 2U$ kills the diagonal blocks and leaves $\Delta = \sum_{i,j} M_{ij}(c_i k_j^\top + k_j c_i^\top)$. The six zero-diagonal constraints $\Delta_{rr} = 0$ have independent rank $5$ (trace vanishes automatically), giving by the implicit function theorem a smooth 4-dimensional chart around $U^\star$ parameterized by
$$M = \begin{pmatrix} t & \alpha & \beta \\ -\alpha & -t & \gamma \\ \beta & -\gamma & t \end{pmatrix}.$$

Exhaustively checking all $2^6 = 64$ sign vectors $\varepsilon \in \{\pm 1\}^6$ shows that **exactly 24** satisfy $\varepsilon^\top U^\star \varepsilon = 10$ (equivalently $\|c^\top \varepsilon\|^2 = 20$). Evaluating $2 (c^\top \varepsilon)^\top M (k^\top \varepsilon)$ over all 24 active sign vectors yields **12 distinct linear functionals** (each occurring twice):
$$\pm 8 t \pm 16 \xi \qquad (\xi \in \{\alpha, \beta, \gamma\}, \text{ both signs independent}).$$
Hence the exact first-order directional maximum is
$$\max_{\varepsilon \in V(F_{U^\star})} \varepsilon^\top \Delta \varepsilon = 8|t| + 16\max(|\alpha|, |\beta|, |\gamma|) \ge 8\|(t, \alpha, \beta, \gamma)\|_\infty,$$
with nonzero equality with $8\|\cdot\|_\infty$ solely along the $t$-axis. By compactness of the unit tangent sphere, $U^\star$ is strictly locally isolated. In the equirotated coordinate-plane family rotating all three orthogonal pairs by a common angle $\theta \in (0, \pi/4]$, an appropriate sign choice sums to $\sqrt{2}((2,1,0)\cos\theta + (0,1,2)\sin\theta)$ of squared norm $10 + 2\sin(2\theta) > 10$, proving uniqueness within that family. $\square$

## Priority & Attribution Note (`PARTIAL_OVERLAP`)

- **Prior external resolution of global six-setting uniqueness (`-147,745 s`)**: Prior to this directory's anchor commit (`2026-12-25T09:26:18Z`), **Amos Jay Maley** [2] (`10.5281/zenodo.25574377`, `v1` `25574378` on `2026-12-23T16:23:53Z`, `v2` `25576216` on `2026-12-23T17:22:29Z`) proved unconditional global uniqueness of the tetrahedral six-setting configuration up to orthogonal transformations and relabeling (Theorem 6.1), global quantitative stability $\rho(Y) \le 36\delta$ (Lemma 6.3), and linear independence of the $12$ active antipodal sign-pair gradients (Lemma 6.4). Priority for both local and global uniqueness/stability in Remark 5.6 belongs to Maley [2]. The distinct contribution retained here is the explicit 4-parameter piecewise-linear directional support identity $8|t| + 16\max(|\alpha|, |\beta|, |\gamma|)$ in the intrinsic Gram tight-frame tangent chart $M(t,\alpha,\beta,\gamma)$ and the equirotated coordinate-plane formula $10 + 2\sin(2\theta)$.
- **Inline erratum & subsequent developments**: Removed an earlier unattributed parenthetical referencing `(1,0,1,0)` and `(-1,0,0,1)` (absent from `arXiv:2612.36545v1`). Post-commit developments include Ion Nechita's Lean 4 repository [5] (`2026-12-26T08:26:58Z`, $+82{,}840\text{ s}$) and Lluis Eriksson's AIRR working paper [6] (`2026-12-27T15:21:24Z`, $+194{,}106\text{ s}$).

## Independent Zero-Float Verification

`verify_nechita_laurent_tetrahedral_rigidity.py` enumerates all 64 sign vectors, certifies the exact multiset of 24 active linear functionals ($\pm 8t \pm 16\xi$, multiplicity 2 each), checks the exact closed-form support formula $8|t| + 16\max(|\alpha|, |\beta|, |\gamma|)$ across all $5^4 = 625$ integer tangent probes, certifies the equirotation witness pair $(10, 0, \pm 2)$ giving $10 + 2\sin(2\theta)$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

## References

1. I. Nechita and M. Laurent, *Most incompatible dichotomic qubit measurements: four and six settings via the cut polytope and the elliptope*, `arXiv:2612.36545v1` [`quant-ph`, `math-ph`, `math.OC`] (22 Dec 2026), 22 pp.
2. A. J. Maley, *Extremal Binary Qubit Measurements: Rigidity, Thresholds, and Cut Certificates*, Zenodo concept DOI `10.5281/zenodo.25574377` (`v1` `10.5281/zenodo.25574378`, 23 Dec 2026; `v2` `10.5281/zenodo.25576216`, 23 Dec 2026), 91 pp.
3. J. Bavaresco, M. T. Quintino, L. Guerini, T. O. Maciel, D. Cavalcanti, and M. T. Cunha, *Most incompatible measurements for robust steering tests*, *Phys. Rev. A* **96** (2017), 022110, DOI `10.1103/PhysRevA.96.022110`.
4. M. M. Deza and M. Laurent, *Geometry of Cuts and Metrics*, Algorithms and Combinatorics, Vol. 15, Springer, Berlin, 1997, DOI `10.1007/978-3-642-04295-9`.
5. I. Nechita, *Maximally incompatible dichotomic qubit measurements (Lean 4 formalization)*, GitHub `inechita/maximally-incompatible-dichotomic-qubit-measurements`, commit `e199bf0aa60b` (26 Dec 2026).
6. L. Eriksson, *Rigidity and stability of the six most incompatible binary qubit measurements*, AIRR working paper `ARR-2026-7RAF0253FQ8TPR4V` v1 (27 Dec 2026).

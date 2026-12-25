# Order-6 Circulant Boundary Uniqueness and Exact Algebraic Exit Derivative for Standardized Laplacians (`arXiv:2612.39068v1`)

## Target Problem & Exact Scope

In **Chebotarev and Manjunath** (`arXiv:2612.39068v1`), standardized Laplacians $L$ of order $n = 6$ (row sums $0$, off-diagonal entries in $[-1/6, 0]$) are studied relative to the convex polygon $S_6$ (with rescaled $R = 6L$, $6S_6$ is the convex hull of $\sum_{j=1}^m (1 - \zeta^j)$ and conjugates where $\zeta = (1 - \sqrt{-3})/2$). We establish two exact algebraic results with precise scope boundaries:

1. **Uniqueness Within the 5-Parameter Circulant Cube**: Among all shift-invariant matrices $R = \sum_{j=1}^5 a_j (I - Q^j)$ with $0 \le a_j \le 1$, evaluating the support functional $H(z) = \sqrt{3}\,\Im z - \Re z$ across all Fourier modes yields step contributions $(1, 0, -2, -3, -2)$. Thus $H(z_k) = 1$ at $z_* = 1 + \frac{2}{3}\sqrt{-3}$ is attained by **exactly two** circulant solutions (interchanged by reversing cyclic orientation), uniquely fixing the free weight at $1/3$. (This classifies the circulant cube and does not replace a classification of all non-circulant realizations, for which the paper already exhibits a two-parameter family.)
2. **Exact First-Order Exterior Exit Derivative in the 6-Chord Non-Circulant Model**: For $R = I - Q + \operatorname{diag}(w)(I - Q^2)$ at the boundary point $w = (23, 18, 8, 3, 8, 18)/36$ (corresponding to $h = 13/36, \eta = 5/36$ in the paper's family), we give explicit exact right and left eigenvectors $u, v \in \mathbb{Z}[\sqrt{-3}]^6$, prove simplicity via a nonvanishing $5 \times 5$ minor modulo $7$ ($\sqrt{-3} \mapsto 2$, determinant $\equiv 5 \pmod 7$) together with $v^T u \ne 0$, and compute the exact perturbation derivative with respect to the 0-indexed chord $w_3$:
   $$z_3' = \frac{v_3 (u_3 - u_5)}{v^T u} = \frac{78 + 24\sqrt{-3}}{217}, \qquad H'(z_*) = -\frac{6}{217} < 0.$$
   Decreasing $w_3$ strictly pushes $z/6$ outside $S_6$ while remaining in the valid parameter box.

## Verification

Run `python -B -S verify_chebotarev_manjunath_2612_39068_order6.py` and `python -B -S -O verify_chebotarev_manjunath_2612_39068_order6.py` (standard library only, exact $\mathbb{Z}[\sqrt{-3}]$ arithmetic, 10 physical source-level mutations verified and rejected).

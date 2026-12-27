# Order-6 Circulant Boundary Uniqueness and Exact Algebraic Exit Derivative for Standardized Laplacians (`arXiv:2612.39068v1`)

## Target Problem & Exact Scope

In **Pavel Chebotarev and Hariprasad Manjunath** (*The eigenvalue region of standardized Laplacians of order five and its boundary realizations*, `arXiv:2612.39068v1`, submitted 23 Dec 2026; Section 11, *Further questions*, printed p. 26 / PDF p. 26), standardized Laplacians $L$ of order $n = 6$ (row sums $0$, off-diagonal entries in $[-1/6, 0]$) are studied at the threshold point $z_*/6 = (1 + \frac{2}{3}\sqrt{-3})/6$ on the boundary of the 2005 polygon $S_6$ (with rescaled $R = 6L$, $6S_6$ is the convex hull of $\sum_{j=1}^m (1 - \zeta^j)$ and conjugates where $\zeta = (1 - \sqrt{-3})/2$). We establish two exact algebraic results with precise scope boundaries:

1. **Uniqueness Within the 5-Parameter Circulant Cube**: Among all shift-invariant matrices $R = \sum_{j=1}^5 a_j (I - Q^j)$ with $0 \le a_j \le 1$, evaluating the support functional $H(z) = \sqrt{3}\,\Im z - \Re z$ across all Fourier modes yields step contributions $(1, 0, -2, -3, -2)$. Thus $H(z_k) = 1$ at $z_* = 1 + \frac{2}{3}\sqrt{-3}$ is attained by **exactly two** circulant solutions (interchanged by reversing cyclic orientation), uniquely fixing the free weight at $1/3$. (This classifies the circulant cube and does not replace a classification of all non-circulant realizations, for which the paper already exhibits a two-parameter family.)
2. **Exact First-Order Exterior Exit Derivative in the 6-Chord Non-Circulant Model**: For $R = I - Q + \operatorname{diag}(w)(I - Q^2)$ at the boundary point $w = (23, 18, 8, 3, 8, 18)/36$ (corresponding to $h = 13/36, \eta = 5/36$ in the paper's family), we give explicit exact right and left eigenvectors $u, v \in \mathbb{Z}[\sqrt{-3}]^6$, prove simplicity via a nonvanishing $5 \times 5$ minor modulo $7$ ($\sqrt{-3} \mapsto 2$, determinant $\equiv 5 \pmod 7$) together with $v^T u \ne 0$, and compute the exact perturbation derivative with respect to the 0-indexed chord $w_3$:
   $$z_3' = \frac{v_3 (u_3 - u_5)}{v^T u} = \frac{78 + 24\sqrt{-3}}{217}, \qquad H'(z_*) = -\frac{6}{217} < 0.$$
   Decreasing $w_3$ strictly pushes $z/6$ outside $S_6$ while remaining in the valid parameter box.

## Verification

Run `python -B -S verify_chebotarev_manjunath_2612_39068_order6.py` and `python -B -S -O verify_chebotarev_manjunath_2612_39068_order6.py` (standard library only, exact $\mathbb{Z}[\sqrt{-3}]$ arithmetic, 10 physical source-level mutations verified and rejected).

## Priority & Attribution Note

- **Primary source verification**: Grounded in **Pavel Chebotarev and Hariprasad Manjunath**, `arXiv:2612.39068v1` (`2026-12-23T13:16:20Z`; `lambda5F.tex`, Section 11, `L1266--1279`, printed p. 26 / PDF p. 26). Source lines `L1380--1385` (printed p. 30) disclose use of OpenAI Codex and ChatGPT in developing proofs, verification programs, and manuscript drafting for the order-five study.
- **External priority status**: Timestamped in commit `11016dff767f994f28d1526af30ccd70d1456f1d` (`2026-12-25T02:43:35Z`, `T_ours = 1798166615`) with zero pre-commit external collisions. An independent computer-assisted preprint classifying general $6 \times 6$ realizations at $z_*/6$ (Aditya Reddy Pullagurla, Zenodo `10.5281/zenodo.25679590`, created `2026-12-27T07:57:16Z`, `+191,621 s` after `T_ours`) appeared subsequently and does not derive the exact $\mathbb{Z}[\sqrt{-3}]$ exterior exit derivative $H'(z_*) = -6/217$ across $\partial S_6$.

## References

1. Pavel Chebotarev and Hariprasad Manjunath, *The eigenvalue region of standardized Laplacians of order five and its boundary realizations*, `arXiv:2612.39068v1` [math.CO] (2026), Section 11 (printed p. 26 / PDF p. 26). https://arxiv.org/abs/2612.39068v1
2. Pavel Chebotarev, *Computational supplement to "The eigenvalue region of standardized Laplacians of order five and its boundary realizations"*, Zenodo (2026), DOI: `10.5281/zenodo.25429620`.
3. Rafig Agaev and Pavel Chebotarev, *On the spectra of nonsymmetric Laplacian matrices*, Linear Algebra and its Applications **399** (2005), 157--168, DOI: `10.1016/j.laa.2004.09.003`.
4. Pavel Chebotarev, *Digraph Laplacian spectra: The 2005 polygon conjecture fails for all orders above four*, `arXiv:2610.14100v4` [math.CO] (2026). https://arxiv.org/abs/2610.14100v4
5. Pavel Chebotarev, *How the eigenvalue region of standardized Laplacians leaves the 2005 polygon*, `arXiv:2611.02249v1` [math.CO] (2026). https://arxiv.org/abs/2611.02249v1
6. N. A. Dmitriev and E. B. Dynkin, *Characteristic roots of stochastic matrices*, American Mathematical Society Translations: Series 2 **140** (1988), 57--77, DOI: `10.1090/trans2/140/04`.
7. F. I. Karpelevich, *On the characteristic roots of matrices with nonnegative elements*, American Mathematical Society Translations: Series 2 **140** (1988), 79--100, DOI: `10.1090/trans2/140/05`.

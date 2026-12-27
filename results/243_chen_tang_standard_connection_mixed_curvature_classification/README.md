# Exact Classification of Constant Mixed Curvature on Standard-Connection Multi-Factor Torus Bundles and Metric-Scaling Counterexample (Chen-Tang `arXiv:2612.39269v1`, §6 Eq. (6.1))

## Target Problem & Exact Scope

**Shuwen Chen and Kai Tang (`arXiv:2612.39269v1`, p. 2 Conjecture B, p. 7 Eq. (2.1), pp. 50–52 §6 Eq. (6.1))**:

Conjecture B (originating from Weiguo Chen–Kai Tang 2026, Conjecture 1.3, and Kai Tang 2026, Conjecture 1.3) concerns Hermitian manifolds with constant **nonzero** $k$th-mixed curvature $\mathcal{C}^{(k)}_{\alpha, \beta}$; here we treat the classical $k = 2$ mixed curvature $\mathcal{C}^{(2)}_{\alpha, \beta} = \mathcal{C}_{\alpha, \beta} = \alpha \operatorname{Ric}^{(2)} + \beta H$. On pp. 50–52, Shuwen Chen and Kai Tang evaluate the Chern curvature of an elliptic bundle with the specific standard connection metric $g = \pi^* h + \theta \otimes \bar\theta$.

*(Exact scope & boundary: We separate the geometric bundle data from the metric hypothesis explicitly: (1) Under the **explicit standard connection metric** $g = \pi^*(\bigoplus_i h_i) + \sum_\mu \theta_\mu \otimes \bar\theta_\mu$ (orthogonal constant-curvature base factors $h_i$ of complex dimension $m_i$ and constant orthonormal vertical fiber inner product with local connection $dt_\mu + \sum_i \lambda_{\mu i} \partial \phi_i$), we compute the **full Chern curvature tensor** retaining all horizontal cross-terms $R_{a\bar b j\bar k} = R^B_{a\bar b j\bar k} - \delta_{bj}\delta_{ak}\sum_\mu \ell_{j,\mu}\overline{\ell_{k,\mu}}$ and all off-diagonal vertical terms $R_{a\bar b\mu\bar\nu} = \delta_{ab}\overline{\ell_{a,\mu}}\ell_{a,\nu}$, and prove that constant nonzero mixed curvature occurs **if and only if** the fiber has rank $1$, there are exactly $2$ base factors with equal dimensions $m_1 = m_2 = m$, opposite coupling vectors $\lambda_2 = -\lambda_1 \ne 0$, base curvature $c_i = 2\|\lambda_i\|^2$, and ratio $\beta = m\alpha$ (giving $c = 2m\alpha\|\lambda_1\|^2 \ne 0$). (2) Conversely, we exhibit a sharp metric-scaling counterexample $g_t = h + t\theta\bar\theta$ ($t = 2, \alpha = \beta = 1$) proving that connection structure equations alone—without fixing the fiber metric normalization—do **not** force constant mixed curvature. This does not resolve general Hermitian manifolds or Conjecture B in arbitrary even dimensions.)*

## Main Theorems

1. **Full Multi-Fiber Chern Contraction**: Under $g = \pi^*(\bigoplus_i h_i) + \sum_\mu \theta_\mu \otimes \bar\theta_\mu$ with Kähler normal coordinates on the base, setting $x_i = \|X_i\|^2$, $V = X_{\mathrm{vert}}$, $b = \|V\|^2$, full tensor contraction yields
   $$H(X) = \sum_i c_i x_i^2 - \Bigl\|\sum_i x_i \lambda_i\Bigr\|^2 + \sum_i x_i |\langle V, \lambda_i \rangle|^2, \qquad \operatorname{Ric}^{(2)}(X) = \sum_i \Bigl(\frac{m_i + 1}{2} c_i - \|\lambda_i\|^2\Bigr) x_i + \sum_i m_i |\langle V, \lambda_i \rangle|^2.$$
2. **Exact Classification**: For $(\alpha, \beta) \ne (0, 0)$ and nonzero constant $c$, $\alpha \operatorname{Ric}^{(2)}(X) (\|X\|^2) + \beta H(X) = c (\|X\|^2)^2$ holds identically for all tangent vectors $X$ **if and only if** the fiber rank is $1$, there are exactly two base factors with $m_1 = m_2 = m$, $\lambda_2 = -\lambda_1 \ne 0$, $c_1 = c_2 = 2\|\lambda_1\|^2$, $\beta = m\alpha$, and $c = 2m\alpha\|\lambda_1\|^2$.
3. **Metric-Scaling Negative Control**: On the $m = 1$ elliptic bundle with identical connection $\theta$ and base metric $h$, rescaling the fiber metric to $g_t = h + t\theta\bar\theta$ ($t = 2, \alpha = \beta = 1$) yields mixed curvature $0$ along a unit first-base horizontal direction and $4$ along a unit vertical direction, proving non-constancy whenever the fiber metric normalization is dropped.

## Independent Zero-Float Verification

`verify_chen_tang_mixed_curvature_standard_metric.py` verifies with exact Gaussian-integer complex tensor arithmetic across all $4^4 = 256$ non-real non-collinear horizontal/vertical vector tuples that full index-by-index Chern tensor contraction equals the quadratic norm formula (catching conjugation flips), verifies exact constancy $2m n^2$ at $t = 1, \beta = m\alpha$ and strict non-constancy at $t = 2$ for $m = 1 \dots 5$, verifies the Gram rank-1 opposite-vector rigidity, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_chen_tang_mixed_curvature_standard_metric.py
python -B -S -O verify_chen_tang_mixed_curvature_standard_metric.py
```

## References

1. Shuwen Chen and Kai Tang, *Kähler rigidity for constant $k$th-mixed curvature*, `arXiv:2612.39269v1` (2026), Conjecture B (p. 2), Eq. (2.1) (p. 7), and Section 6, Eq. (6.1) (pp. 50–52).
2. Weiguo Chen and Kai Tang, *Constant $k$th-mixed curvature*, Differential Geometry and its Applications **104** (2026), 102411, DOI: `10.1016/j.difgeo.2026.102411` (Conjecture 1.3).
3. Kai Tang, *On mixed curvature for Hermitian manifolds*, Pacific Journal of Mathematics **344** (2026), no. 1, 201–218, DOI: `10.2140/pjm.2026.344.201` (Conjecture 1.3).
4. Jianchun Chu, Man-Chun Lee, and Luen-Fai Tam, *Kähler manifolds and mixed curvature*, Transactions of the American Mathematical Society **375** (2022), no. 11, 7925–7944, DOI: `10.1090/tran/8735`.

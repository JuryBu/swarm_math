# Explicit Linear-in-Conductance Scalar Spectral Gap Lower Bound via Sorted-Cut Compression and Properly Quantified Tree-Path Bounds for KMS-Symmetric Quantum Markov Semigroups (Wan-Wu `arXiv:2609.21368v1`)

## Target Problem & Exact Scope

**Jincheng Wan and Jinsong Wu (`arXiv:2609.21368v1`, Eq. (3) on p. 3, Eq. (9) on p. 5, Theorem 3.6 & Eq. (13) on p. 7, and Theorem 4.3 on p. 12)**:

For a primitive KMS-symmetric quantum Markov semigroup on $M_n(\mathbb{C})$ ($n \ge 2$) with full-rank stationary state $D$ having extreme eigenvalues $s_- \le s_+$, Wan and Wu establish a quantum Cheeger inequality whose classical quadratic loss scales as $h_\rho^2$ (Theorem 3.6 and the diagonal block of Theorem 4.3).

*(Exact scope & boundary: We establish (1) a framework-independent, dimension-dependent **linear-in-conductance** scalar spectral gap lower bound via sorted-cut compression, (2) spanning-tree bottleneck bounds quantified as the maximum over all spanning trees $\max_T B_T$, and (3) an exact uniform-$P_3$ sharpening ($101\times$ at $\eta = 1/100$), paired with **Wan and Wu's Theorem 4.3 (p. 12)** control on $K_2$ where the true total gap is $\gamma(\sqrt{s_1} - \sqrt{s_2})^2/2$ (vanishing on the uniform state where $K_2$ is non-primitive) while the diagonal gap is $\gamma$. No dimension-free universal linear replacement of Cheeger is claimed.)*

## Main Theorems

1. **Framework-Independent Linear-in-Conductance Scalar Lower Bound**: For every primitive KMS-symmetric QMS on $M_n(\mathbb{C})$ ($n \ge 2$),
   $$\lambda_{\mathrm{KMS}} \ge \frac{s_-\, h_\rho}{(n - 1)(1 - s_-) s_+},$$
   which can be combined with the quadratic quantum Cheeger bound and framework tree bounds by taking their maximum, and substituted directly into Wan-Wu Eq. (13) for mixing time and quantum diameter bounds.
2. **Properly Quantified Framework Spanning-Tree Bound**: On each eigenframe graph $(V, w(\mathcal{F}), y)$ with $w_{jk} = s_- \sum_l (\|F_j W_l F_k\|_{\mathrm{HS}}^2 + \|F_k W_l F_j\|_{\mathrm{HS}}^2)$,
   $$\lambda_A(\mathcal{F}) \ge \max_{T} B_T \ge \frac{4}{n - 1} \max_{T} \min_{e \in T} w_e, \qquad B_T := \frac{1}{\operatorname{diam}(T)} \min_{e \in T} \frac{w_e}{y(S_e)(1 - y(S_e))}.$$
3. **Exact $P_3$ Graph-Type QMS Improvement (with Wan–Wu Theorem 4.3 $K_2$ Control)**: As established in Wan and Wu (`arXiv:2609.21368v1`, Theorem 4.3, p. 12), for $K_2$ the diagonal gap is $\gamma$ whereas the total gap is $\gamma(\sqrt{s_1} - \sqrt{s_2})^2/2$. On uniform $P_3$ with edge rates $(\eta, 1)$ ($0 < \eta \le 1$), the diagonal Cheeger lower bound is $\eta^2/[6(1 + \eta)]$, the tree-cut bound is $\eta/4$, and the true total gap equals the coherence gap $\eta/6$ (an exact $101\times$ improvement over the quadratic bound at $\eta = 1/100$, and $11\times$ at $\eta = 1/10$).

## Proof Summary (Sorted-Cut Compression)

For any reversible weighted graph with weights $w_{jk}$ and probability vector $y$, sort vertices so $f_1 \le \dots \le f_n$ and set $b_k = f_{k+1} - f_k \ge 0$, $S_k = \{1, \dots, k\}$, $m_k = y(S_k)$. By Cauchy-Schwarz along each interval and $\min(m_k, 1 - m_k) \ge \min_i y_i \ge s_-$,
$$\operatorname{Var}_y(f) = \sum_{i < j} y_i y_j \Bigl(\sum_{i \le k < j} b_k\Bigr)^2 \le (n - 1)\sum_k m_k(1 - m_k)b_k^2 \le \frac{(n - 1)(1 - s_-)}{h_A} \sum_k Q(\partial S_k) b_k^2 \le \frac{(n - 1)(1 - s_-)}{h_A} \mathcal{E}_A(f),$$
where the final step uses $\sum_{i \le k < j} b_k^2 \le (\sum_{i \le k < j} b_k)^2$ for nonnegative $b_k$. Combining $\lambda_{\mathrm{KMS}} \ge \inf_{\mathcal{F}} \lambda_A(\mathcal{F})$ with Wan-Wu Eq. (9) ($h_A \ge (s_-/s_+)h_\rho$) yields the scalar lower bound.

## Independent Zero-Float Verification

`verify_wan_wu_kms_sorted_cut.py` verifies with pure rational arithmetic across all `189` 4-vertex weighted graph and test-function pairs that $(n - 1)(1 - \min y_i)\mathcal{E} \ge h_A \operatorname{Var}_y(f)$, verifies shift-invariance of Dirichlet energy, verifies the exact $P_3$ bounds at $\eta = 1/100$ (`1/60600` vs `1/600`, ratio `101`) and $\eta = 1/10$ (`1/660` vs `1/60`, ratio `11`), verifies the $K_2$ non-primitive coherence control, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_wan_wu_kms_sorted_cut.py
python -B -S -O verify_wan_wu_kms_sorted_cut.py
```

## Priority & Attribution Note

- **Attribution to Wan–Wu Theorem 4.3 & classical Markov chain inequalities**: In `arXiv:2609.21368v1`, **Theorem 4.3 (p. 12)** already proves the exact $K_2$ total gap $\lambda_{\mathrm{KMS}} = \frac{\gamma}{2}(\sqrt{s_1} - \sqrt{s_2})^2$ (with diagonal gap $\varphi_{\mathcal{G}} = \gamma$ and vanishing at $s_1 = s_2$) and the $n \ge 3$ bound whose off-diagonal coherence block is linear in $h_{\rho,\mathcal{G}}$. Main Theorems 1–2 here combine Wan–Wu Eq. (9) with classical reversible Markov chain canonical-path / sorted-cut Poincaré lower bounds (**Diaconis and Stroock 1991**; **Lawler and Sokal 1988**) to eliminate quadratic $h_\rho^2$ loss on general QMS (Theorem 3.6) and diagonal blocks. Note that `arXiv:2609.21368v1` (p. 2, Acknowledgement) discloses author communications with ChatGPT Pro 5.6 and 6. Verified `0/15` external collisions (including all 6 forward citations in OpenAlex `W7213903686`) at commit `5abefb2a` (`2026-12-25T07:57:53Z`).

## References

1. Jincheng Wan and Jinsong Wu, *Quantum Cheeger Inequalities for KMS-Symmetric Quantum Markov Semigroups*, `arXiv:2609.21368v1` (2026), Eq. (3) (p. 3), Eq. (9) (p. 5), Theorem 3.6 & Eq. (13) (p. 7), and Theorem 4.3 (p. 12).
2. Persi Diaconis and Daniel Stroock, *Geometric Bounds for Eigenvalues of Markov Chains*, The Annals of Applied Probability **1** (1991), no. 1, 36–61, DOI: `10.1214/aoap/1177005980`.
3. Gregory F. Lawler and Alan D. Sokal, *Bounds on the $L^2$ Spectrum for Markov Chains and Markov Processes: A Generalization of Cheeger's Inequality*, Transactions of the American Mathematical Society **309** (1988), no. 2, 557–580, DOI: `10.1090/S0002-9947-1988-0930072-6`.
4. Kristan Temme, Michael J. Kastoryano, Mary Beth Ruskai, Michael M. Wolf, and Frank Verstraete, *The $\chi^2$-divergence and mixing times of quantum Markov processes*, Journal of Mathematical Physics **51** (2010), no. 12, 122201, DOI: `10.1063/1.3511335`.
5. Eric A. Carlen and Jan Maas, *Gradient flow and entropy inequalities for quantum Markov semigroups with detailed balance*, Journal of Functional Analysis **273** (2017), no. 5, 1810–1869, DOI: `10.1016/j.jfa.2017.05.003`.

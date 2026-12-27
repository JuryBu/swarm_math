# Elementary Rational Window Improvement $L \le \tfrac{5239}{2840}(2g - 1)$ and Dual-Bucket Continuous Energy Transfer for $\Delta$-Separated $B_2[g]$ Sumsets (Nathanson `arXiv:2608.07416v5`, §5.1)

## Target Problem & Exact Scope

**Melvyn B. Nathanson (`arXiv:2608.07416v5`, pp. 7, 9, Theorem 3 & §5.1)**:

For integers $g, \Delta \ge 1$, let $F_{2, \Delta}[g](n)$ be the maximum cardinality of a subset $A \subseteq [1, n] \cap \mathbb{Z}$ whose pairwise unordered sums each have at most $g$ representations and whose distinct pairwise sums are separated by at least $\Delta$. Study upper bounds on the normalized upper limit $L := \limsup_{n \to \infty} F_{2, \Delta}[g](n)^2 \Delta / n$.

*(Exact scope & boundary: We establish (1) a completely elementary, computer-free finite-window inequality with window fraction $M = \lfloor 3J / 10 \rfloor$ yielding the strict rational improvement $L \le \tfrac{5239}{2840}(2g - 1)$ over the $M = \lfloor J / 3 \rfloor$ bound $\tfrac{24}{13}(2g - 1)$ (since $5239 \cdot 13 = 68107 < 68160 = 24 \cdot 2840$), and (2) a **dual-bucket weak-limit transfer theorem** showing that because $\Delta$-separation keeps at most one distinct difference per $\Delta$-bucket and at most one distinct sum per $\Delta$-bucket, both the $L^2$ auto-convolution energy bound and the $L^\infty$ sum-density bound transfer intact to every $\Delta > 1$ (and even $\Delta = \Delta_n$ with $n / \Delta_n \to \infty$), giving $L \le (2g - 1)/\kappa_0$ via White (`10.4153/S0008439523000565`) and $L \le 4g / C_{\mathrm{mix}}(g)$ via Costa (`10.6084/m9.figshare.33549037`). We explicitly credit White, Costa, and Nathanson Thm. 3 ($g = 1$ gives $L \le 1$) as prior art and make no claim for $h \ge 3$ or existence of the limit.)*

## Main Theorems

1. **Elementary Finite-Window Bound ($M = \lfloor 3J/10 \rfloor$)**: Let $J = \lfloor (n - 1)/\Delta \rfloor \ge 6$, $1 \le M < J$, $D_j$ be the number of ordered pairs $(a, b) \in A^2$ with $a - b \in [j\Delta, (j + 1)\Delta)$, and $w_j = \max(M - j, 0)$. Because distinct differences are separated by at least $\Delta$, each bucket holds at most one difference value, giving $S = \sum D_j = k(k - 1)/2$ and $2 \sum D_j^2 \le (2g - 1)k^2 - k$. Setting $V = \sum w_j^2 - (\sum w_j)^2 / J$ and $c = M^2(J - M - 1)/(4 J (J + M + 1))$, centered Cauchy-Schwarz over all shifted windows of length $M\Delta$ gives either $k \le M/(2c)$ or
   $$\left(1 + \frac{4 J c^2}{V}\right) k^2 - \left(2 + \frac{4 J c M}{V}\right) k < 2(2g - 1) J.$$
   - Taking $M = \lfloor J/3 \rfloor$ gives $c/J \to 1/72$, $V/J^3 \to 1/108$, quadratic coefficient $\to 13/12$, hence $L \le \tfrac{24}{13}(2g - 1)$.
   - Taking $M = \lfloor 3J/10 \rfloor$ gives $c/J \to 63/5200$, $V/J^3 \to 279/40000$, quadratic coefficient $\to 5680/5239$, hence the strictly sharper elementary bound
     $$L \le \frac{5239}{2840}(2g - 1) < \frac{24}{13}(2g - 1).$$
2. **Dual-Bucket Weak-Limit Transfer for All $\Delta > 1$**: Along a subsequence achieving $L > 0$, smear each nonzero difference and each ordered sum uniformly across its $\Delta/n$-wide bucket. Weak convergence of $\mu_n = k^{-1} \sum_{a \in A} \delta_{a/n} \Rightarrow \mu$ on $[0, 1]$ simultaneously preserves $\|\mu * \tilde{\mu}\|_2^2 \le (2g - 1)/L$ and $\|\mu * \mu\|_\infty \le 2g/L$. Convolving $\mu$ with a smooth compactly supported kernel of width $\delta \downarrow 0$ and applying Plancherel ($\|f_\delta * \tilde{f}_\delta\|_2 = \|f_\delta * f_\delta\|_2$) transfers both White's $\kappa_0$ energy bound and Costa's mixed $L^\infty/L^2$ constant to every $\Delta > 1$.

## Independent Zero-Float Verification

`verify_nathanson_separated_sumsets.py` verifies exact asymptotic rational constants for both $M/J = 1/3$ ($13/12, 24/13$) and $M/J = 3/10$ ($5680/5239, 5239/2840 < 24/13$), verifies the exact finite-window quadratic inequality and energy identity $E = k^2 + 2 \sum D_j^2 \le 2 g k^2 - k$ across structured and random-free separated $B_2[g]$ sets including large-interval sets ($n = 31, 61, 91$) beyond the small-$k$ branch (noting that the witness `{1, 4, 13, 28, 49, 76}`, named `sidon` in code, realizes $g = 2$ since $1 + 76 = 28 + 49 = 77$, i.e., a $\Delta = 3$-separated $B_{2,3}[2]$ set), verifies exact rational inequality $24 \kappa_0 > 13$ with $\kappa_0 = 574636066 / 10^9$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_nathanson_separated_sumsets.py
python -B -S -O verify_nathanson_separated_sumsets.py
```

## References

1. Melvyn B. Nathanson, *Sidon sets with $\Delta$-separated sumsets in additive number theory*, arXiv:2608.07416v5 [math.NT], 18 December 2026, 11 pp. (Theorem 3 on p. 7; Section 5.1 open problems on p. 9). https://arxiv.org/abs/2608.07416
2. Ethan Patrick White, *An optimal autoconvolution inequality*, Canadian Mathematical Bulletin **67** (2024), no. 1, 108-121 (published online 5 July 2023). https://doi.org/10.4153/S0008439523000565
3. Simone Costa, *Improved Bounds for Generalized Sidon Sets*, Figshare preprint, 10 September 2026. https://doi.org/10.6084/m9.figshare.33549037.v1

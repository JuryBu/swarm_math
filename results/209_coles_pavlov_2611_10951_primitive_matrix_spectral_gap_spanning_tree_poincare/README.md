# Sharp Spectral-Gap and Mixing-Time Bounds for Primitive Matrices via Exact Doob Cancellation and Spanning-Tree Poincare Inequality (`arXiv:2611.10951v1`)

## Target Problem & Independent Audit Scope

**Solly Coles & Ronnie Pavlov (`arXiv:2611.10951v1`, 7 Nov 2026)** (*Spectral gaps and mixing rates of primitive matrices*):

Let $A \in \mathbb{R}_{\ge 0}^{n \times n}$ ($n \ge 2$) be a primitive nonnegative matrix normalized to $\max_{i,j} A_{ij} = 1$, with smallest positive entry $a > 0$, Perron root $\lambda > 0$, $b := a/\lambda \in (0, 1)$, irreducibility distance $k$ (the least positive integer with $A + \dots + A^k > 0$), and $t$ the least positive integer such that $A^t (A^T)^t$ is irreducible. Denote the spectral gap by $g(A) := 1 - \eta(A)$ where $\eta(A)$ is the second largest eigenvalue modulus of $A/\lambda$. Coles and Pavlov established:
- Theorem 1.3: $g(A) > \frac{1}{4 n^2 t} b^{8k+4t}$;
- Corollary 1.4: $g(A) > \frac{1}{4 n^3} b^{12n}$;
- Corollary 4.2: $g(A) > \frac{1}{8 k^3} b^{18k}$;
- Theorem 5.1 (Markov chain case, $p = a/\lambda$): $t_{\mathrm{mix}}(1/4) \le 2 n^3 p^{-12n} \log(4 n p^{-2n})$ and $4 k^3 p^{-18k} \log(4 k p^{-3k})$.

## Main Theorem (Eliminating the Cheeger Square Loss & Exact Right-Eigenvector Cancellation)

For every primitive matrix $A \in \mathbb{R}_{\ge 0}^{n \times n}$ ($n \ge 2$) as above, writing $k' := \min(k, n - 1)$:
1. **General $(n, k, t)$ spectral-gap bound**:
   $$g(A) \ge \frac{2 b^{3k' + 2t}}{n(n-1)t} \ge \frac{2 b^{3k + 2t}}{n(n-1)t}.$$
2. **Dimension-only bound**:
   $$g(A) \ge \frac{2 b^{5n - 5}}{n(n-1)^2} \ge \frac{2 b^{5n - 2}}{n(n-1)^2}.$$
3. **Distance-only bound**:
   $$g(A) > \frac{b^{9k}}{k^3}.$$
4. **Discrete total-variation mixing time for primitive Markov chains ($p = a/\lambda$, worst-case start, threshold $1/4$)**:
   $$t_{\mathrm{mix}}(1/4) \le t \left\lceil \frac{n(n-1)}{4} p^{-(3k' + 2t)} \log(4 n p^{-2k'}) \right\rceil,$$
   which yields $t_{\mathrm{mix}}(1/4) \le (n-1) + \frac{n(n-1)^2}{4} p^{-(5n-2)} \log(4 n p^{-2n})$ and $t_{\mathrm{mix}}(1/4) \le 2k + \frac{k^3}{2} p^{-9k} \log(4 k p^{-3k})$.

## Self-Contained Proof Outline

1. **Exact Doob $h$-transform edge-flow cancellation**: Normalize positive left/right Perron vectors $\ell, r$ with $\sum_z \ell_z r_z = 1$, set $P_{ij} = A_{ij} r_j / (\lambda r_i)$, $\pi_i = \ell_i r_i$, and $M = P^t (P^*)^t$ (self-adjoint and positive semidefinite in $L^2(\pi)$). Any two distinct states $i \ne j$ are joined by a simple positive path of length $d \le k' = \min(k, n-1)$ (and $i=j$ gives ratio $1$), hence $r_i/r_j \ge b^{k'}$ and $\ell_i/\ell_j \ge b^{k'}$. For any $M_{xy} > 0$, choosing a common $t$-step target $z$ and a maximizer $i^* \in \arg\max \pi_i$ ($\pi_{i^*} \ge 1/n$), the factors $r_x, r_y$ cancel identically:
   $$\pi_x M_{xy} \ge \frac{(A^t)_{xz} (A^t)_{yz}}{\lambda^{2t}} \frac{\ell_x \ell_y r_z}{\ell_z} \ge b^{2t} \frac{\ell_x}{\ell_z} \frac{\ell_y}{\ell_{i^*}} \frac{r_z}{r_{i^*}} \pi_{i^*} \ge \frac{b^{3k'+2t}}{n}.$$
2. **Spanning-tree Poincare inequality with sharp unordered-pair factor $4$**: Pick any spanning tree $T$ of the connected support of $M$ (diameter $\le n-1$). Counting every unordered pair $\{x, y\}$ once along its unique tree path $\gamma_{xy}$ of length $\le n-1$, deleting any tree edge $e$ disconnects $T$ into $S_e \sqcup S_e^c$ with cross-weight $\pi(S_e)\pi(S_e^c) \le 1/4$:
   $$\operatorname{Var}_\pi(f) = \sum_{x < y} \pi_x \pi_y |f_x - f_y|^2 \le \frac{n-1}{4} \sum_{e \in E(T)} |\Delta_e f|^2, \qquad \mathcal{E}_M(f) = \sum_{x < y} \pi_x M_{xy} |f_x - f_y|^2.$$
   Therefore $1 - \lambda_2(M) \ge \frac{4}{n-1} \min_{M_{xy}>0} \pi_x M_{xy} \ge \frac{4 b^{3k'+2t}}{n(n-1)} =: D$. (Exact equality $1 - \lambda_2(M) = 4c = 3/4$ is attained on the 2-state chain $P = \frac{1}{4}\binom{3\ 1}{1\ 3}$.)
3. **Deduction of the four bounds**: Since $\|P^t\|_{L^2_0(\pi)} = \sqrt{\lambda_2(M)}$, we have $\eta^{2t} \le 1 - D$, so $g = 1 - \eta \ge 1 - (1 - D)^{1/(2t)} \ge D/(2t)$, giving (1). Using $t \le n-1$ and $k' \le n-1$ (or $k \le n$) gives (2). Using $t \le 2k$ and $n(n-1) < n^2 \le k^2 b^{-2k}$ (from the Perron root $k$ of $(A/\lambda)+\dots+(A/\lambda)^k$) gives (3). Finally $4 \|\nu P^{jt} - \pi\|_{\mathrm{TV}}^2 \le \chi^2(\nu\|\pi)(1-D)^j \le n p^{-2k'} \exp(-Dj)$ gives the discrete ceiling bound (4).

## Independent Exact Verification

`verify_coles_pavlov_2611_10951_spectral_gap.py` verifies with pure Python standard library (`fractions.Fraction`, zero floats):
- Exact attainment of the factor-4 spanning-tree constant on the 2-state chain $P = \frac{1}{4}\binom{3\ 1}{1\ 3}$;
- Exact Dirichlet energy, variance, and Poincare gap on a 3-state symmetric chain and a 3-state non-reversible chain;
- Exact Doob $h$-transform cancellation and edge-flow lower bound (tested numerically on the Markov-chain specialization $P$, while the general non-stochastic cancellation $P_{ij} = A_{ij} r_j / (\lambda r_i)$ is established algebraically in Step 1 above);
- Improvement ratios ($1{,}250{,}000\times$ on a 2-state chain, $196{,}608\times$ on a 3-state non-reversible chain) and 8 physical source-level mutations in both `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_coles_pavlov_2611_10951_spectral_gap.py
python -B -S -O verify_coles_pavlov_2611_10951_spectral_gap.py
```

## Priority & Attribution Note

This directory was committed to the public repository at `fce76fca` on `2026-12-25T06:18:05Z` (throughout, $\log$ denotes the natural logarithm $\ln$, matching Theorem 5.1 of Coles and Pavlov; in `verify_coles_pavlov_2611_10951_spectral_gap.py`, the numerical test instances evaluate the reversible/non-reversible Markov-chain specialization $P$ directly). An external-priority audit as of 2026-12-27 UTC identified a near-simultaneous subsequent working paper by **Lluis Eriksson**, *Sharp Chainable-Index Diameter Bound and Exponentially Improved Spectral Gaps and Mixing Times for Primitive Matrices and Markov Chains*, AIRR [`ARR-2026-2WPHFVTR4N8FRTNS`](https://airr.science/papers/ARR-2026-2WPHFVTR4N8FRTNS/) (v1, 21 pp.; first public AIRR repository deposit recorded `2026-12-25T06:55:26Z`, `+2,241 s` / 37 minutes 21 seconds after this commit, with internal automated review timestamps at `2026-12-25T06:53:07Z` and `06:54:45Z`, and an unverified typeset manuscript date string "December 19, 2026" on page 1). Eriksson independently eliminates the Cheeger square loss via canonical-path / star-bridge spanning-tree Poincare inequalities on Fill's multiplicative reversibilization and additionally establishes the sharp diameter bound $t(A) \le D(A)$ via a binary de Bruijn homomorphism, obtaining strictly smaller exponents ($2D + t \le 3n - 3$ and $3D$).

## References

- Solly Coles and Ronnie Pavlov, *Spectral gaps and mixing rates of primitive matrices*, `arXiv:2611.10951v1` (`2026-11-07`), Theorem 1.3 (p. 3), Corollary 1.4 (p. 3), Lemma 4.1 (p. 5), Corollary 4.2 (p. 6), and Theorem 5.1 (p. 6).
- Yu. A. Alpin, A. E. Guterman, and E. R. Shafeev, *An upper bound for the chainable index*, *Journal of Mathematical Sciences* **272** (2023), no. 4, 487--495, doi:10.1007/s10958-023-06443-1 (Theorem 3.5, establishing $t \le n - 1$).
- James Allen Fill, *Eigenvalue bounds on convergence to stationarity for nonreversible Markov chains, with an application to the exclusion process*, *The Annals of Applied Probability* **1** (1991), no. 1, 62--87, doi:10.1214/aoap/1177005981.
- Lluis Eriksson, *Sharp Chainable-Index Diameter Bound and Exponentially Improved Spectral Gaps and Mixing Times for Primitive Matrices and Markov Chains*, AIRR working paper `ARR-2026-2WPHFVTR4N8FRTNS` v1 (deposit recorded `2026-12-25T06:55:26Z`, 21 pp.) -- independent subsequent work proving $t(A) \le D(A)$ and stronger star-bridge Poincare spectral-gap bounds.

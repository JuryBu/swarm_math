# Integral-Free Exact Rational Tree Expectation Formula, Unique Minimum Standard Variance of Odd Cycles, and $\dim \ge n - 2$ Maximum Variance Characterization for Probabilistic Metric Dimension (Geneson-Lu-Worley `arXiv:2612.35538v1`)

## Target Problem & Exact Scope

**Jesse Geneson, Haojun Lu, and Kyle Worley (`arXiv:2612.35538v1`, pp. 8, 16, 17, 30, Theorem 4.14, Question 8.5 & Question 8.6)**:

Study the random stopping time $M(G)$ (number of uniform random vertex draws needed to obtain a resolving set of a connected graph $G$).

*(Exact scope & boundary: We explicitly exclude prior results already established in `arXiv:2612.35538v1`—specifically Cor. 3.6 for the individual variances of $P_n, C_n, K_n$, Cor. 4.17 for balanced spiders/stars, and Thm. 4.14 for the tree product integral—and isolate three genuinely proved new structural theorems: (1) an **integral-free finite rational closed sum** for $\mathbb{E}[M(T)]$ on every non-path tree $T$ with arbitrary branch lengths together with exact characterization of equality $\mathbb{E}[M(T)] = n(H_\ell - 1)$ as stars only; (2) **global uniqueness of odd cycles $C_n$ ($n \ge 5$ odd) as the unique minimum-variance connected graph** for standard probabilistic metric dimension; and (3) exact characterization of maximum standard variance among all connected graphs with $\dim(G) \ge n - 2$ as precisely $K_n$ and $K_{1, n-1}$. Even orders $n \ge 4$, $\dim \le n - 3$, and the other two variance variants are left open.)*

## Main Theorems

1. **Integral-Free Rational Tree Expectation & Star Equality**: Let $T$ be a non-path tree of order $n$ with exterior major vertices $v$ carrying terminal branches of lengths $b_{v, 1}, \dots, b_{v, d_v}$. Setting $h(\emptyset) = 1$ and $h(S) = (-1)^{|S| - 1}(|S| - 1)$ for $|S| \ge 2$ (and $h(S) = 0$ for $|S| = 1$),
   $$\mathbb{E}[M(T)] = -n \sum_{(S_v) \ne (\emptyset)} \frac{\prod_v h(S_v)}{\sum_v \sum_{i \in S_v} b_{v, i}}.$$
   Moreover, $\mathbb{E}[M(T)] \le n(H_\ell - 1)$ (where $\ell$ is the leaf count), with equality among non-path trees **if and only if** $T$ is a star $K_{1, n-1}$.
2. **Unique Minimum Standard Variance for Odd Orders ($n \ge 5$)**: Letting $p_k$ be the non-resolving probability of a uniform $k$-subset, $u_k = n/(n - k)$, and $v_k = nk/(n - k)^2$, the nested coupon-collector decomposition gives
   $$\mathrm{Var}(M(G)) = \sum_{k=0}^{n-1} v_k p_k + \sum_{k=0}^{n-1} u_k^2 p_k(1 - p_k) + 2 \sum_{0 \le j < k < n} u_j u_k p_k(1 - p_j).$$
   For every non-path connected graph, $p_0 = p_1 = 1$, hence $\mathrm{Var}(M(G)) \ge v_1 = n/(n - 1)^2$ with equality iff **every** 2-subset resolves $G$. A vertex of degree $\ge 4$ leaves $\ge 3$ neighbors sharing at most $2$ distance codes from itself and one neighbor; a vertex of degree $3$ forces its $3$ neighbors to induce a $1$-regular graph on $3$ vertices, impossible by the handshaking lemma. Hence equality forces $G = C_n$, and on $C_n$ every 2-subset resolves iff $n$ is odd. Comparing with $\mathrm{Var}(M(P_n)) = 3(n - 2)/(n - 1)^2 > n/(n - 1)^2$ for $n \ge 5$ proves $C_n$ is the **unique** minimizer among all connected graphs on odd $n \ge 5$ (at $n = 3$, $P_3$ and $C_3$ tie).
3. **Maximum Standard Variance for $\dim(G) \ge n - 2$**: Omitting $\{i, j\}$ leaves the remaining $n - 2$ vertices non-resolving iff $i, j$ are twins. If $r$ is the number of cross-twin-class pairs, $\mathrm{Var}(M(G)) - \mathrm{Var}(M(K_n)) = r(n - 1 - r)/(n - 1)^2$ when $p_{n-2}$ is nonzero only on twins; one twin class forces $K_n$, and multiple classes force $r \ge n - 1$ with equality uniquely at class sizes $(n - 1, 1)$, i.e., the star $K_{1, n-1}$.

## Independent Zero-Float Verification

`verify_geneson_prob_metric_dim.py` builds exact all-pairs graph distances and checks both the second-moment formula and the nonnegative nested variance decomposition across all subsets of $P_n, C_n$ ($n = 5, 6, 7$), cross-checks the integral-free finite rational tree sum against exact full-subset enumeration on both the balanced spider ($35/12$) and an asymmetric two-major-vertex tree (order $8$, branch clusters $(1, 2)$ and $(1, 2)$—correcting an earlier prose typo `(1, 1)`, which forms a 7-vertex tree with $\mathbb{E}[M] = 133/30$), verifies exact star/clique variance equality at $n = 6$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_geneson_prob_metric_dim.py
python -B -S -O verify_geneson_prob_metric_dim.py
```

## Priority & Attribution Note

Theorem 1 directly addresses the closed-form and sharp-bound aspects of Question 8.5 (p. 30) alongside Theorem 4.14 (p. 16), while Theorems 2–3 address Question 8.6 (p. 30) using the classical Chartrand–Eroh–Johnson–Oellermann classification of graphs with $\dim(G) = n - 2$. Prior to this commit (`bb75fca8`, `2026-12-25T08:36:11Z`), only open tracker cards `isitsolved.com` `posed-7000`–`posed-7004` (`status: open`) existed. Post-baseline related items (`2026-12-27`, >39 hours later) include Zixuan He (`WRS-P012932`, pooled-branch-length bounds on Q8.5) and `nahatav/nontheorems` (`problems/arxiv-2612.35538-pdim.md`, computational check of Q8.6 for $n \le 10$).

## References

- Jesse Geneson, Haojun Lu, and Kyle Worley, *Probabilistic metric dimension of graphs*, `arXiv:2612.35538v1` (`2026-12-20`, `math.CO`), Corollary 3.6 (p. 8), Theorem 4.14 (p. 16), Corollary 4.17 (p. 17), Question 8.5 (p. 30), and Question 8.6 (p. 30).
- Gary Chartrand, Linda Eroh, Mark A. Johnson, and Ortrud R. Oellermann, *Resolvability in graphs and the metric dimension of a graph*, *Discrete Applied Mathematics* **105** (2000), no. 1–3, 99–113, doi:10.1016/S0166-218X(00)00198-0.
- *IsItSolved* open problem records `posed-7000`–`posed-7004` for `arXiv:2612.35538v1` (`status: open`).
- Post-baseline related work (`2026-12-27`): Zixuan He, *Sharp resolving times for trees with pooled branch lengths*, World Research State `WRS-P012932`; `nahatav/nontheorems`, `problems/arxiv-2612.35538-pdim.md` (commit `84af260b`).

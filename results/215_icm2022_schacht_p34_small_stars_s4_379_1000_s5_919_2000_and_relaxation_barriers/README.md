# Improved Vertex-Set Uniform Turan Density Upper Bounds for Small Stars $S_4$ ($\le 379/1000$) and $S_5$ ($\le 919/2000$) and Relaxation Stop-Line Barriers (ICM 2022 Mathias Schacht Problem 3.4)

## Target Problem & Exact Scope

**Mathias Schacht (ICM 2022, *Proc. ICM 2022*, Vol. 6, pp. 4646–4658, DOI `10.4171/ICM2022/193`, Problem 3.4 on p. 4650 / chapter PDF p. 5)** & **Hao Lin and Wenling Zhou (`arXiv:2510.12576v2`, Conjecture 5.1)**:

For the 3-uniform $k$-leaf star $S_k$, let $\pi_{\therefore}(S_k)$ denote its vertex-triple uniform Turan density. Prior published literature bounds for the two smallest cases $k = 4, 5$ (Balogh-Clemen-Lidicky `arXiv:2108.10406v3` Table 1; Lamaison-Wu `arXiv:2409.03699`; Lin-Zhou `arXiv:2510.12576v2`) stood at
$$\frac{1}{3} \le \pi_{\therefore}(S_4) \le \frac{4}{9}, \qquad \frac{7}{16} \le \pi_{\therefore}(S_5) \le \frac{9}{16}.$$
Exact values of $\pi_{\therefore}(S_4)$ and $\pi_{\therefore}(S_5)$ remain open; this result strictly tightens both upper bounds and establishes explicit relaxation stop-line barriers.

## Main Theorem (Computer-Assisted Exact Rational Proof)

1. **New Unconditional Upper Bounds**:
   $$\frac{1}{3} \le \pi_{\therefore}(S_4) \le \frac{379}{1000} = 0.379, \qquad \frac{7}{16} \le \pi_{\therefore}(S_5) \le \frac{919}{2000} = 0.4595.$$
   These close **58.9%** of the published gap $[1/3, 4/9]$ for $S_4$ (remaining width $137/3000$) and **82.4%** of the published gap $[7/16, 9/16]$ for $S_5$ (remaining width $11/500$).
2. **Ultra-Compact Exact Rational Certificates**: Across the three root regimes (low/low, mixed, high/high with thresholds $T = 7/8$ for $n = 3$ and $T = 91/100$ for $n = 4$, truncation level $K = n + 2$), all six unit-hypercube trees have exact volume $1$ and $0$ unresolved boxes:
   - $S_4$ ($n = 3$, $U = 379/1000$): **7,987 leaves** total (`2,267 + 4,973 + 747`, max depth `30`).
   - $S_5$ ($n = 4$, $U = 919/2000$): **4,349 leaves** total (`1,198 + 1,912 + 1,239`, max depth `40`).
3. **Explicit Relaxation Stop-Line Barriers (Not True Hypergraph Lower Bounds)**:
   Within the degree-law relaxation $\mathcal{R}^+$ enforcing all rooted truncated reciprocal budgets $\mathbb{E}[\min(K, (1-x)^{-1})] \le n - 1 + (1 - H)K$ for **all** real $K \ge 0$, all average-degree bounds, capacity bounds $C_n$, and Euler KKT stationarity, explicit 6-type symmetric laws achieve pseudo-densities
   $$\lambda_{\mathcal{R}^+}(S_4) \ge \frac{43{,}279}{120{,}000} \approx 0.36066, \qquad \lambda_{\mathcal{R}^+}(S_5) \ge \frac{142{,}739}{320{,}000} \approx 0.44606.$$
   Hence no further multiplier tuning inside $\mathcal{R}^+$ alone can reach $1/3$ or $7/16$; additionally, an explicit triangle-free bipartite two-layer host saturates $W_2(v_0) = bc$ for all $0 < b, c < 1$.

## Key Proof Mechanisms

1. **Rooted Truncated Reciprocal Budget Lemma**: For any root $v^2$ with cross-layer neighborhood $N = \{u : (u, v) \in P_{13}\}$ of mass $s = \sum_{u \in N} p_u$, $N$ is $T_n$-free; normalizing $p$ on $N$ cancels $s$ cleanly and yields $\int_N (1 - x)^{-1}\,dp \le n - 1$, hence $\mathbb{E}[\min(K, (1 - x)^{-1})] \le n - 1 + (1 - s)K$ on the same probability space $p$.
2. **Four-Band Product Chord Envelope**: On the middle excess branch $u = bc$, partitioning $[w, \min(m, \tau^2)]$ into four closed bands and certifying affine chord bounds $E_0 \ge (1 + \beta)u_i - 2\tau\sqrt{u_i}$ purely by sign-checked integer squaring transfers local stationarity $bc > 3U - C_n(x, s) - C_n(y, t)$ pointwise.
3. **Intersection Tangents & Endpoint-Interpolated Planes**: Applying $C_n(x, s) \le xs + [h_1^2 - 2h_1(x + s - 1)]/n$ ($h_1 \ge 0$) together with valid convex-combination tangent lower bounds on $(2 - y - s)^{-1}$ (interpolated along $x$) and $(2 - x - t)^{-1}$ (interpolated along $y$) preserves coordinatewise convexity so all 16 box corners are certified by both a common-denominator integer kernel and an independent direct `Fraction` kernel.

## Independent Zero-Float Verification

`verify_schacht_p34_s4_s5_bounds.py` (`27,415 B`, pure Python 3.9+ standard library, zero floats) regenerates and independently replays all six trees, certifies both 6-type relaxation laws across all real $K \ge 0$, rejects 4 false targets and 2 false roots, and kills **36 physical source-level semantic mutations** in both `-B -S` and `-B -S -O` modes. Verified byte-identically (`904 B` stdout, SHA-256 `646f4891c4432863cd7251be74b78f7014cb10cd1c264d284338428d9a9be2e0`, `0 B` stderr) across Linux CPython 3.9 and native Windows CPython 3.9.

```sh
python -B -S verify_schacht_p34_s4_s5_bounds.py
python -B -S -O verify_schacht_p34_s4_s5_bounds.py
```

## Bibliographic & Post-Baseline Concurrent Work Note

- **Baseline Bounds Attribution**: In Balogh–Clemen–Lidický (`arXiv:2108.10406v3`, Table 1), the 3-uniform stars $S_4, S_5$ are denoted $J_4, J_5$, and the uniform Turán density intervals $[1/3, 4/9]$ and $[7/16, 9/16]$ originate from Reiher–Rödl–Schacht (*J. Eur. Math. Soc.* **20**(5), 2018, DOI `10.4171/JEMS/784`).
- **Post-Baseline Concurrent Work**: Independently, `45.84 h` (`+165,011 s`) **after** commit `36d625e5` (`2026-12-25T07:18:12Z`), HexagonMath published `hexagon:2612.09054v1` (`2026-12-27T05:08:23Z`, *Uniform Turan densities of stars*), claiming $\pi_{\therefore}(S_k) = (k^2 - 5k + 7)/(k - 1)^2$ for all $k \ge 3$ (the certified degree-law relaxation stop-line barriers $\lambda_{\mathcal{R}^+}(S_4) \ge 43{,}279/120{,}000$ and $\lambda_{\mathcal{R}^+}(S_5) \ge 142{,}739/320{,}000$ remain standalone structural obstructions for $\mathcal{R}^+$).

## References

1. Mathias Schacht, *Restricted problems in extremal combinatorics*, in *Proceedings of the International Congress of Mathematicians 2022*, Vol. 6, EMS Press, Berlin, 2023, pp. 4646–4658, DOI: `10.4171/ICM2022/193` (Problem 3.4, p. 4650).
2. Christian Reiher, Vojtěch Rödl, and Mathias Schacht, *On a Turán problem in weakly quasi-random $3$-uniform hypergraphs*, Journal of the European Mathematical Society **20** (2018), no. 5, 1139–1159, DOI: `10.4171/JEMS/784`.
3. József Balogh, Felix Christian Clemen, and Bernard Lidický, *Hypergraph Turán Problems in $\ell_2$-Norm*, `arXiv:2108.10406v3` (2025), Table 1.
4. Ander Lamaison and Zhuo Wu, *The uniform Turán density of large stars*, `arXiv:2409.03699v1` (2024).
5. Hao Lin and Wenling Zhou, *Turán density of stars in uniformly dense hypergraphs*, `arXiv:2510.12576v2` (2026), Conjecture 5.1.

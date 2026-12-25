# Exact Majority-High-Weight Characterization and Two-Direction Counterexamples for Perfect Matchings in Two-Type Chung-Lu Random Graphs (De Silva-Gao `arXiv:2603.13737v1`, Problem 2)

## Target Problem & Exact Scope

**De Silva and Pu Gao (`arXiv:2603.13737v1`, pp. 7-8, Def. 1.4 & Problem 2)**:

Problem 2 asks to characterize Chung-Lu weight sequences for which the "ideal zero statement" holds—namely, whenever the spectral/type graph $H_\alpha$ at some threshold $\alpha = o(1)$ (retaining type-pair edges with $\max(n_i, n_j) p_{ij} \ge \alpha \log n$) lacks a perfect matching, the random graph $G(n, \mathbf{w})$ has $\mathbb{P}(\mathrm{PM}) \to 0$.

*(Exact scope & boundary: For even $n$ and two nonempty weight classes $d_1 > d_2 \ge 0$ with $p_{ij} = \min(1, d_i d_j / (n_1 d_1 + n_2 d_2))$ and exact expected degrees $\mu_i = (n_i - 1) p_{ii} + n_j p_{ij}$, we prove the **exact subsequence-quantified necessary and sufficient criterion** for $\mathbb{P}(\mathrm{PM}) \to 0$ on the bad scale $x = n_1 p_{12} = o(\log n)$ in the majority-high-weight regime $n_1 \ge n_2$ (citing Bollobás-Frieze for the classical Erdős-Rényi critical matching window and noting original sufficient conditions $D_1, D_2$ as prior art). We also construct **two independent counterexample families** where the ideal zero statement fails while $G(n, \mathbf{w})$ a.a.s. has a perfect matching: (A) a majority-high-weight family extending to every fixed $k \ge 3$ by lower-coupling, and (B) a majority-low-weight family $N = n_2 > h = n_1 = n^{1-o(1)}$ with a complete Tutte-Berge cut probability proof. A complete characterization of $n_2 > n_1$ or arbitrary $k \ge 3$ remains open.)*

## Main Results

1. **Exact Criterion for $n_1 \ge n_2$ on the Bad Scale $x = n_1 p_{12} = o(\log n)$**:
   The probability $\mathbb{P}(G(n, \mathbf{w}) \text{ has a PM}) \to 0$ **if and only if** every subsequence admits a further subsequence along which at least one of the following holds:
   $$d_2 = 0, \qquad x - \log n_2 \to -\infty, \qquad \text{or} \qquad \mu_1 - \log n_1 \to -\infty.$$
   *Proof sketch*: Necessity of failure uses second-moment isolated-vertex counts in class $2$ (for $x - \log n_2 \to -\infty$) or class $1$ (for $\mu_1 - \log n_1 \to -\infty$). Conversely, if all three conditions remain bounded away from $-\infty$ along a subsequence (with $d_2 \ge 1$), then $n_2 = n^{o(1)}$; greedily matching all $n_2$ low-weight vertices to distinct high-weight neighbors succeeds with probability bounded below by a positive constant, leaving an even number $N = n_1 - n_2$ of high-weight vertices inducing an independent $G(N, p_{11})$ with $N p_{11} - \log N \ge -C - o(1)$, which has positive matching probability by Bollobás-Frieze.
2. **Counterexample Family A (Majority High Weight & Fixed $k \ge 3$)**: Take $n_2 = \lfloor \log n \rfloor$, $n_1 = n - n_2$, $d_1 = \lceil 20 \log n \rceil$, $d_2 = \lceil 5 \log\log n \rceil$. Then $x \sim 5 \log\log n = o(\log n)$ (so $H_\alpha$ isolates low vertices for suitable $\alpha = o(1)$), yet greedy low-to-high matching fails with probability $\le n_2 e^{-(n_1 - n_2) p_{12}} = o(1)$ and the remaining $G(N, p_{11})$ has $N p_{11} \sim 20 \log n$, giving a.a.s. a perfect matching. Splitting class $1$ into $k - 1$ equal classes with weights $d_1 + j$ and coupling from below by the minimum cross and internal probabilities extends this failure to every fixed $k \ge 3$.
3. **Counterexample Family B (Majority Low Weight with Complete Tutte-Berge Cut Proof)**: For $N = n_2 > h = n_1 = n^{1 - o(1)}$, set $c = 24 \log(N/h) + 48$, $d_2 = \lceil \log^2 n \rceil$, $d_1 = \lfloor (N d_2 / h)(d_2 / c - 1) \rfloor$. Then $N p_{22} \sim c = o(\log n)$ (so $H_\alpha$ has no low-low edges and no PM), while any Tutte-Berge witness $S$ of size $s \le (N - h - 2)/2$ leaving $\ge s + h + 2$ odd components in $G[V_2]$ induces a balanced cut $(A, B)$ with $a \ge (s + h)/2$, $b \ge N/4$, and zero edges between $A$ and $B$. The union bound over $(s, a)$ has exponent margin $c/4 - 3 \log(2e N/h) = 3 \log(N/h) + 12 - 3 \log(2e) > 6$, giving total failure probability $\le (N + 1)^2 e^{-3h} = o(1)$. Choosing $(N - h)/2$ low-low edges leaves a balanced bipartite graph with $h p_{12} \sim \log^2 n$, which a.a.s. satisfies Hall's condition.

## Independent Zero-Float Verification

`verify_de_silva_gao_prob2_matching.py` checks exact rational edge-probability separation on the finite twin-block instance $(n_1, n_2) = (1000, 1002), (d_1, d_2) = (1000, 40)$, runs an exact finite-state spectral-matching transition test verifying the exact threshold boundary at level $1$ vs. $1001/1000$, verifies the integer exponential Tutte-Berge margin $e^{c/4} > e^6 (2e N/h)^3$ via exact rational power bounds (zero floats), and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_de_silva_gao_prob2_matching.py
python -B -S -O verify_de_silva_gao_prob2_matching.py
```

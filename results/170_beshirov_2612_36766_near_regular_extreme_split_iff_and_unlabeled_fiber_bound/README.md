# Near-Regular Tournament Extreme-Split Matching Criterion and Unlabeled Non-Universal Fiber Bound (`arXiv:2612.36766v1`)

## Target Problem & Exact Scope

In Section 5 of **Beshirov, Damnjanovic, Randelovic, Shaw, and Tang** (`arXiv:2612.36766v1`, `main.tex` lines 383-405 and 577-587), Problems 5.1 and 5.2 investigate universal decomposability of even-order near-regular tournaments (2k vertices, k vertices of out-degree k in P and k vertices of out-degree k-1 in N) into k edge-disjoint directed trails of prescribed lengths, and the unlabeled proportion $\rho(2k)$ of universally decomposable tournaments (the paper already constructs non-decomposable examples for every even $n \ge 16$). We establish:

1. **Exact Matching Equivalence for the Extreme Partition $(1, \dots, 1, m - k + 1)$**: A $2k$-vertex near-regular tournament admits a decomposition into $k - 1$ single-arc trails and one trail of length $m - k + 1$ **if and only if** the directed bipartite graph of arcs from $P$ to $N$ contains a matching of size at least $k - 1$. Necessity follows because the $k$ trail endpoints must realize exactly $+1$ at each vertex of $P$ and $-1$ at each vertex of $N$. For sufficiency, deleting a matching $M$ of size $k - 1$ leaves unique unmatched $u \in P, w \in N$; inserting a distinctly indexed virtual arc $e^* = w \to u$ balances every vertex and yields a weakly connected Eulerian digraph (even when the arc $w \to u$ already existed in the tournament, distinct arc indices preserve the original arc inside the long trail after cutting $e^*$).
2. **Exact Hall Deficit Threshold ($2k \in \{6, 8, 10, 12, 14\}$ Always Succeed; $2k = 16$ Minimal Failure)**: Any Hall-violating subset $A \subseteq P$ of size $a$ with $|N^+(A) \cap N| = b$ satisfies $2b \ge a + 1$ and $b \ge 2a - k + 1$. Thus deficit $a - b \ge 2$ forces $5 \le a \le k - 3$, which is impossible for $k \le 7$ and first feasible at $k = 8$ ($a = 5, b = 3$, order $16$). This resolves the extreme partition completely for orders $6$ through $14$ (without claiming all other partitions at orders $12, 14$). We also give an explicit Landau-free 16-vertex seed tournament realizing the $(5, 3)$ obstruction.
3. **Unlabeled Non-Universality Finite-Order Lower Bound $\Theta(k^8 2^{-32k})$**: Gluing any $2h$-vertex near-regular tournament $Q$ ($h = k - 8 \ge 1$) to the 16-vertex seed via sign-preserving arcs preserves the $(5, 3)$ Hall obstruction and depends only on the isomorphism class of $Q$. Because erasing the 16 seed vertices from an output representative determines the isomorphism class of $Q$ up to at most $\binom{k}{8}^2$ choices of the seed vertex subset (no $(8!)^2$ permutation factor is needed, nor is injectivity claimed), the unlabeled non-UD proportion satisfies
   $$1 - \rho(2k) \ge R_k := \frac{U(2k - 16)}{\binom{k}{8}^2 U(2k)} > 0.$$
   Via the exact bijection between unlabeled $2k$-vertex near-regular tournaments and rooted $(2k+1)$-vertex regular tournaments, combined with the expected automorphism size $1 + o(1)$ of uniform labeled regular tournaments (Gao-McKay-Wang) and McKay's regular-tournament enumeration, $U(N - 1) \sim R^L(N)/(N - 1)!$ gives exact asymptotics $R_k = \Theta(k^8 2^{-32k}) > 0$ (strictly bounding $\rho(2k) < 1$ at every finite $k \ge 8$ without claiming a constant positive asymptotic density).

---

## Independent Verification

Run in standard-library Python 3.9+ (exact Hall integer feasibility, explicit 16-vertex seed and 22-vertex extension, exhaustive indexed-Eulerian parallel-arc trail checks, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 8/8 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_beshirov_2612_36766_tournaments.py
python -B -S -O verify_beshirov_2612_36766_tournaments.py
```

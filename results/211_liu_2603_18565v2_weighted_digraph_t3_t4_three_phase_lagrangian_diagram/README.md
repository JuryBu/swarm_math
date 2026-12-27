# Complete Low-Weight Phase Diagrams for $T_3$-Free and $T_4$-Free Weighted Digraphs (`arXiv:2603.18565v2`)

## Target Problem & Exact Scope

**Jianxi Liu (`arXiv:2603.18565v2`, 2026-03-31, *The typical structure of oriented graphs and digraphs with forbidden blow-up of transitive tournaments*)** and companion four-author preprint **Meili Liang, Yue Guan, Ruiling Zheng, and Jianxi Liu (`arXiv:2605.18458v2`, 2026-05-23, same title)**:

For a digraph $G$ on $n$ vertices without loops or parallel arcs in the same direction, let $f_1(G)$ and $f_2(G)$ denote the numbers of unordered vertex pairs spanning $1$ and $2$ arcs, respectively, and set $e_a(G) := f_1(G) + a f_2(G)$ for $a \in [1, 2]$. Let $T_{r+1}$ denote the transitive tournament on $r+1$ vertices and $\pi_a(T_{r+1}) := \lim_{n \to \infty} \mathrm{ex}_a(n, T_{r+1}) / \binom{n}{2}$. Both preprints settled $3/2 < a \le 2$ and asked to extend the parameter range to all $a \ge 1$.

> **Attribution & Scope Errata**: An earlier version of this README misattributed `arXiv:2603.18565v2` to "Hong Liu" with title "*Weighted Turan problems for digraphs*"; the sole author is **Jianxi Liu** and the true title is *The typical structure of oriented graphs and digraphs with forbidden blow-up of transitive tournaments* (later expanded by Liang–Guan–Zheng–Liu in `arXiv:2605.18458v2`). Furthermore, `verify_liu_2603_18565v2_weighted_digraph.py` enumerates all 31 $T_4$-free semicomplete cores (`1, 2, 7, 11, 8, 1, 1`) and explicitly checks the active/critical cores ($Q_7$, center double-joined to $\vec{C}_3$, $P_3 \cup 2K_1$, bidirected $K_3$), while exact rational KKT interior maximization over all nonempty support subsets of all 31 cores independently confirms zero excess across $a \in [1, 2]$.

## Main Theorem

1. **Arbitrary-order core reduction**: Affine vertex-pair elimination reduces any $n$-vertex $T_{r+1}$-free digraph to a semicomplete $T_{r+1}$-free induced core without decreasing the Lagrangian $L_a$. Every $T_3$-free semicomplete core has $\le 3$ vertices; every $T_4$-free semicomplete core has $\le 7$ vertices, with exact isomorphism counts for $m = 1 \dots 7$ equal to **`1, 2, 7, 11, 8, 1, 1`** (31 cores total).
2. **Complete $T_3$ phase diagram on $[1, 2]$**: $\pi_a(T_3) = \max(2/3, a/2)$, transition at $a = 4/3$.
3. **Complete $T_4$ three-phase diagram on $[1, 2]$**: With $\alpha := \frac{6 + 2\sqrt{2}}{7}$ (the larger root of $7 a^2 - 12 a + 4 = 0$),
   $$\pi_a(T_4) = \begin{cases} 6/7, & 1 \le a \le \alpha \quad (\text{Paley } Q_7), \\ \dfrac{3a^2}{2(3a - 1)}, & \alpha \le a \le 4/3 \quad (\text{center double-joined to } \vec{C}_3), \\ 2a/3, & 4/3 \le a \le 2 \quad (\text{bidirected } K_3). \end{cases}$$
   For the critical 5-vertex double-arc core $B = P_3 \cup 2K_1$ ($b = a - 1 \in [0, 1/3]$), positive-definite $H = I - b A_B$ yields exact maximum $U(b) = \frac{4 + 4b - 2b^2}{5 + 4b - 4b^2}$, bounded by $U(1/4) = 39/46 < 6/7$ on $[0, 1/4]$ and dominated by $S(1+b) - U(b) = \frac{(1-b)(2b+1)(6b^2+3b-1)}{2(3b+2)(5+4b-4b^2)} \ge 0$ on $[1/4, 1/3]$.
4. **General $r \ge 2$ strict low-weight lower bound**: Replacing two parts of the bidirected $r$-partite Turan blow-up by an equal-weight $\vec{C}_3$ strictly increases density by $\frac{4}{r^2}(\frac{2}{3} - \frac{a}{2}) > 0$ for all $1 \le a < 4/3$.

## Independent Exact Verification

`verify_liu_2603_18565v2_weighted_digraph.py` exhaustively enumerates and classifies all 31 $T_4$-free semicomplete cores (`1, 2, 7, 11, 8, 1, 1`), verifies the exact rational identities for $S(a)$, $U(b)$, $S(1+b)-U(b)$, $4/(6-a) \le 6/7$, Paley $Q_7$, and 8 physical source-level mutations in both `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_liu_2603_18565v2_weighted_digraph.py
python -B -S -O verify_liu_2603_18565v2_weighted_digraph.py
```

## References

1. Jianxi Liu, *The typical structure of oriented graphs and digraphs with forbidden blow-up of transitive tournaments*, `arXiv:2603.18565v2` (2026-03-31).
2. Meili Liang, Yue Guan, Ruiling Zheng, and Jianxi Liu, *The typical structure of oriented graphs and digraphs with forbidden blow-up of transitive tournaments*, `arXiv:2605.18458v2` (2026-05-23).

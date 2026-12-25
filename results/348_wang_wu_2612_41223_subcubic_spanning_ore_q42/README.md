# Affirmative Resolution of Question 4.2 in Wang and Wu (`arXiv:2612.41223v1`): Subcubic Spanning Trees with Prescribed Odd-Degree Vertices under Ore's Condition

## Target Problem
- **Source**: Tao Wang and Baoyindureng Wu, *Subcubic spanning trees with a prescribed set of odd-degree vertices*, `arXiv:2612.41223v1 [math.CO]` (submitted 24 December 2026, 13 pages; Section 4.2, Question 4.2 on p. 12, `Spanning_trees.tex` lines 673-685).
- **Question 4.2**: Let $G$ be a simple graph of order $n \ge 2$ satisfying Ore's nonadjacent condition $d_G(x) + d_G(y) \ge n + 1$ for all distinct nonadjacent vertices $x, y$. Must $G$ contain, for every nonempty even subset $S \subseteq V(G)$, a spanning tree $T$ with $d_T(v) \in \{1, 3\}$ for $v \in S$ and $d_T(v) = 2$ for $v \in V(G) \setminus S$?

## Main Results
1. **Unconditional Affirmative Resolution (Theorem 2.1)**: Yes, for all $n \ge 2$ and every nonempty even $S \subseteq V(G)$, constructible in $O(n^4)$ time.
2. **Double-Leaf-Branch Surgery Lemma (Lemma 4.1 & Theorem 2.2)**: Whenever a nonspanning admissible tree $T$ has an omitted edge $e(R_T) > 0$, Ore's nonadjacent condition alone forces the existence of two omitted vertices $x_1, x_2 \in R_T$ and an admissible tree $T'$ on $V(T) \cup \{x_1, x_2\}$ with edge-symmetric difference $\mathcal{D}(T, T') \le 8$—never applying Ore's condition to an adjacent pair and eliminating all Type-(ii) edge-reduction steps (giving an $O(n^3)$ extension phase from an initial admissible tree $T_0$). When $e(R_T) = 0$, the independent-$R_T$ $\mathcal{D} \le 14$ extension of Wang-Wu Section 3.3 / Proposition 3.4 applies directly under Ore's condition.
3. **Sharp Minimum-Order Counterexample to Prespecified-Edge Extension (Proposition 5.1)**: On $G = K_6 - \{02, 13\}$ with $S = V$ and $T = \{01\}$, no admissible tree exists on $V(T) \cup \{2, 3\}$ (for any $\mathcal{D}$), while $\{4, 5\}$ extends with $\mathcal{D} = 2$; $n = 6$ is proved analytically to be the sharp minimum order.
4. **All-Order Threshold Sharpness (Proposition 2.3)**: Known extremal families ($K_2 \vee (K_1 \sqcup K_{n-3})$ for all $n \ge 4$ and $K_{m,m}$ as in Wang-Wu Prop. 4.1 for even $n \ge 4$) certify sharpness of $n + 1$.

## Files
- `proof.md`: Complete proof with exact primary-source cross-references (Lemma 3.1 pp. 7-8, Eq. `(9)` p. 8, Lemma 3.2 pp. 8-9, Prop. 3.4, Prop. 4.1, Q4.2 p. 12), Double-Leaf-Branch Surgery proof, analytic $n = 6$ minimality proof, and prior-art attribution.
- `verify_wang_wu_q42.py`: Self-contained pure Python 3.9+ stdlib-only exact verifier (zero floats, zero bare `assert`, pure 7-bit ASCII, pure LF, `<=115` cols, zero `/`, `\`, `**`). Exhaustively checks all `33,866` labeled graphs on $2 \le n \le 6$ (`435` Ore graphs, `12,987` pairs $(G, S)$, `53,766` nonspanning admissible trees, `65,346` fixed-edge trials with `3,240` failures all at $n = 6$), `7` positive surgery cases, `1,600` exhaustive surgery sweeps, an explicit $\mathcal{D} = 14$ independent-branch witness, `19` built-in negative controls, and `10/10` true-source physical mutants under both normal and `-O` modes.

## Verification
```sh
python -B -S verify_wang_wu_q42.py
python -B -S -O verify_wang_wu_q42.py
```
Both runs exit `0` with identical byte-for-byte stdout and `10/10` physical mutants killed.

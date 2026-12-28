# Questions 6.2 & 6.3 of Kiani–Saeedi Madani–Zhu (`arXiv:2601.01120v1`): Connectivity Thresholds, Exact Join Formula, and Top-Degree Non-Cut Classification for Generalized Binomial Edge Ideals

## Result Summary

This directory contains a complete structural resolution of **Questions 6.2 and 6.3**, an exact finite signed-incidence criterion for **Questions 6.1 and 6.4**, and a sharp top-degree structural classification for the Castelnuovo–Mumford regularity $r_m(G) = \operatorname{reg}(S/J_{K_m,G})$ of $m$-row generalized binomial edge ideals posed in Dariush Kiani, Sara Saeedi Madani, and Guangjun Zhu, *Castelnuovo-Mumford regularity of generalized binomial edge ideals of graphs* (`arXiv:2601.01120v1`, §6; *Bull. Malays. Math. Sci. Soc.* **49** (2026), Article 117, DOI `10.1007/s40840-026-02109-2`):

- **Column-Folding Reduction (Lemma 1):** Using the squarefree column-graded generic initial ideal of Conca–De Negri–Welker (`arXiv:2512.22012`, Thm. 5.1; extended to finite fields $k$ via the flat extension $k(t)$), squarefree degeneration of Conca–Varbaro (`arXiv:1805.11923`, Thm. 1.3), and simplicial contiguity folding each occupied column to its least-weight representative, $r_m(G)$ over any field $k$ equals $\max(\{0\} \cup \{q+1 : \widetilde{H}_q(D(U,a); k) \neq 0\})$, where $D(U,a)$ consists of faces whose induced components each have total weight $\le m - 1$.
- **Minimum Regularity & Arbitrary-Graph Classification (Theorem 2 & Corollary 3 — Question 6.2):** For connected $G$ on $n \ge m \ge 2$ vertices over any field $k$,
  $$
  r_m(G) = m - 1 \quad\Longleftrightarrow\quad G \text{ has no disconnected induced } m\text{-set} \quad\Longleftrightarrow\quad \kappa(G) \ge n - m + 1.
  $$
  For arbitrary finite graphs (isolates included), $r_m(G) = m - 1$ if and only if $\sum_C (\min\{m, |C|\} - 1) = m - 1$ and no component contains a disconnected induced $m$-set.
- **Exact Join Formula & Relative Splitting (Theorem 5 — Question 6.3, plus Proposition 4 for Questions 6.1 & 6.4):** For disjoint nonempty $A, B$ with $2 \le m < |V(A)| + |V(B)|$ over any field $k$, relative chains $C_*(D, T; k)$ split by side, yielding
  $$
  r_m(A * B) = \max\{m - 1 + d,\ r_m(A),\ r_m(B)\},
  $$
  where $d = 1$ iff either whole factor contains a disconnected induced $m$-set. In particular, $r_m(A * B) = m - 1$ iff neither factor contains a disconnected induced $m$-set (Question 6.3), and a bottom-up cotree recursion evaluates $r_m(G)$ structurally for all cographs. At level $m$ (Questions 6.1 and 6.4), Proposition 4 gives an exact finite signed-incidence rank decision $E_m(G; k)$ over any specified field $k$ (a characteristic-dependent finite counting criterion, not a characteristic-independent forbidden-graph list).
- **Top-Degree Non-Cut Classification (Theorem 6):** For every connected graph $G$ on $n \ge 2$ vertices over any field $k$, $r_m(G) = n - 1$ if and only if $G$ has at most $m$ non-cut vertices.

**Attribution:** The squarefree generic initial ideal is due to Conca–De Negri–Welker (`arXiv:2512.22012`, Thm. 5.1); regularity invariance under squarefree degeneration is due to Conca–Varbaro (`arXiv:1805.11923`, Thm. 1.3); primary decomposition is due to Rauh (`arXiv:1210.7960`, Thm. 7); the join Hilbert-series consequence recovers Kushwaha (`arXiv:2609.12730v2`, Thm. 3.7); the $m=2$ join formula is due to Saeedi Madani–Kiani (`arXiv:1706.09002`, Thm. 2.1); the star/complete-multipartite threshold is due to Shen–Zhu (`arXiv:2312.11807`, Lem. 3.8/Thm. 3.9); the $n \le m$ endpoint is due to Kumar (*J. Algebra* 546 (2020), Thm. 3.7); and the classical $m=2$ non-path upper bound is due to Kiani–Saeedi Madani (`arXiv:1504.01403`). The contribution here is the column-folding reduction to weighted component-capacity complexes, the general-$m$ connectivity and arbitrary-graph threshold classifications (Theorem 2, Corollary 3), the arbitrary-factor general-$m$ exact join decision (Theorem 5), the signed-incidence relative criterion (Proposition 4), and the general-$m$ non-cut top-degree classification (Theorem 6).

## Contents

- [`proof.md`](proof.md): Self-contained proofs of Lemma 1, Theorem 2, Corollary 3, Proposition 4, Theorem 5 (with the primary-decomposition short exact sequence and cograph recursion), and Theorem 6.
- [`verify_kiani_gen_bin_edge_reg.py`](verify_kiani_gen_bin_edge_reg.py): Primary zero-dependency pure Python 3.9 exact verifier (all `75` graphs of orders `1..4` across `m=2,3,4` and `Q, F2, F3` = `675` graph/row/field checks, `72` named join cases, `18` independent column-first lex initial ideal Hochster checks + direct binomial quotient dimension checks, top-degree non-cut checks, and `22/22` single-line physical mathematical mutation kills via `--mutations`).
- [`verify_blind_referee_kiani_gen_bin_edge.py`](verify_blind_referee_kiani_gen_bin_edge.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (`976` full unfolded CDNW vs. folded restriction homology comparisons over `Q, F2, F3, F5`, ordinary row-major lex Buchberger + Hochster verification across named graphs, `150` labeled graph/row cases through order `4`, `m=4` and Hilbert-series controls, $\mathbb{RP}^2$ mod-2 torsion engine control, and `37/37` single-line physical mathematical mutation kills).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_kiani_gen_bin_edge_reg.py
python -B -S -O verify_kiani_gen_bin_edge_reg.py
python -B -S verify_kiani_gen_bin_edge_reg.py --mutations
python -B -S -O verify_kiani_gen_bin_edge_reg.py --mutations

python -B -S verify_blind_referee_kiani_gen_bin_edge.py
python -B -S -O verify_blind_referee_kiani_gen_bin_edge.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_kiani_gen_bin_edge_reg.py` | `aa73aabee79e818beb9576b3c246701403d510e7243802bc1b1d70a11d4c4fa1` | `617d73a9f74a17d7` (`--mutations`: `a030aa1bb516fbf9`) | `22/22` |
| `verify_blind_referee_kiani_gen_bin_edge.py` | `fa34bb67bbe2be6eebd19e919e939a7575f0094bc35eeaa24179bd197f1cca0e` | `01ed5848ee728ef9` | `37/37` |

Total single-line physical mutations killed across both independent verifiers: **`59/59`**.

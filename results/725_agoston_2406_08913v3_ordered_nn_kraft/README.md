# Ágoston–Dumitrescu–Sagdeev–Singh–Zeng Problem 1: Closest-Pair Dyadic Mass Inequality for Ordered Nearest-Neighbor Graphs

## Problem Statement

Péter Ágoston, Adrian Dumitrescu, Arsenii Sagdeev, Karamjeet Singh, and Ji Zeng (*Maximizing the maximum degree in ordered nearest neighbor graphs*, *Computational Geometry: Theory and Applications* **132** (2026), 102229, DOI `10.1016/j.comgeo.2025.102229`, `arXiv:2406.08913v3`, **Problem 1**) study finite metric spaces $S$ in general position (no three distinct points form an isosceles triangle), where in any ordering $\pi$ each point after the first directs an edge to its nearest predecessor. Writing $d_S(v) = \max_\pi \deg^-_\pi(v)$ for the largest indegree attainable by $v$ over all $n!$ orderings, the authors established the sharp worst-case lower bound $\lceil\log_2 n\rceil$ on the real line (Theorem 1), $(\log_2 n)/(4d)$ in $\mathbb{R}^d$ (Theorem 2), and $\Omega(\sqrt{\log n/\log\log n})$ in arbitrary finite metric spaces (Theorem 3). In Section 5, after verifying through $n = 5$ that $\sum_{v\in S} 2^{-d_S(v)} \le 1$, they posed **Problem 1**: *Can there exist a finite metric space in general position with $\sum_{v \in S} 2^{-d_S(v)} > 1$?*

## Main Results

- **Complete negative resolution (`manuscript.md`)**: For every nonempty finite metric space $S$ in general position (and in fact any finite symmetric weight table with strict incident comparisons, without needing the triangle inequality),
  \[
  K(S) = \sum_{v \in S} 2^{-d_S(v)} \le 1.
  \]
- **Closest-pair deletion-averaging proof**: Let $(a, b)$ be a globally closest pair in $S$. Appending any point $x$ at the end of an ordering of $S \setminus \{x\}$ preserves all earlier edges, yielding $d_S(v) \ge d_{S\setminus\{x\}}(v)$ for all $v \ne x$; moreover, appending $b$ at the end of an optimal ordering of $S \setminus \{b\}$ for $a$ uniquely directs an edge from $b$ to $a$, forcing $d_S(a) \ge 1 + d_{S\setminus\{b\}}(a)$ and symmetrically $d_S(b) \ge 1 + d_{S\setminus\{a\}}(b)$. Averaging the two restricted masses immediately gives
  \[
  K(S) \le \frac{K(S \setminus \{a\}) + K(S \setminus \{b\})}{2},
  \]
  and induction from the singleton base case ($K = 1$) proves $K(S) \le 1$.
- **Sharp universal extremal corollary**: Combining $n 2^{-\max_v d_S(v)} \le K(S) \le 1$ with the line construction of Ágoston et al. (Theorem 1 & Section 2) pins down the worst-case guarantee $\min_{|S|=n} \max_{v \in S} d_S(v) = \lceil\log_2 n\rceil$ sharply across **all** finite metric spaces in general position (and all Euclidean dimensions $\mathbb{R}^d$).

## Verification

Two independent zero-shared-code Python 3.9+ standard-library verifiers check exhaustive 4- and 5-point censuses, all 1,158 4-point weak orders (allowing equal distances on disjoint pairs), ternary-digit equality witnesses, non-metric triangle-violating controls, last-arrival subset DP vs. literal permutation oracles, closest-pair averaging, and physical single-line mutant rejection:

```bash
python -B -S verify_ordered_nn_kraft.py
python -B -S -O verify_ordered_nn_kraft.py
python -B -S verify_ordered_nn_kraft.py --mutate
python -B -S independent_verify_ordered_nn_kraft.py
python -B -S -O independent_verify_ordered_nn_kraft.py
python -B -S independent_verify_ordered_nn_kraft.py --mutate
```

## Files

- `manuscript.md`: Complete, self-contained proof resolving Problem 1 negatively and establishing the sharp $\lceil\log_2 n\rceil$ extremal corollary.
- `verify_ordered_nn_kraft.py`: Primary verifier checking exhaustive $4$-point ($6!=720$ orders) and $5$-point ($7,425$ feasible shortest-side assignments) censuses, 880 exact instances across 5 metric families ($n=4..14$), maximum-clique star replay, and 25/25 physical mutants killed.
- `independent_verify_ordered_nn_kraft.py`: Independent zero-shared-code verifier using exact subset last-arrival dynamic programming (no clique recursion), exhausting all 1,158 labeled 4-point weak edge orders (including multiple tied disjoint closest pairs), verifying ternary-digit $\{0,1\}$ equality constructions ($n=1,2,4,8,16$), non-metric triangle-violating spaces, exact `Fraction` mass averaging on every global minimum pair, and 24/24 physical mutants killed.

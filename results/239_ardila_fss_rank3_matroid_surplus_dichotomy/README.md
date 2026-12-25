# Sharp Zero-or-$(m - 2)$ Dichotomy for the Rank-3 Matroid Line-Surplus Invariant $e_3$ (Ardila `arXiv:2111.08726v1` & Fink-Shaw-Speyer `arXiv:2411.19521v2`, Thm. 1.6 / §11)

## Target Problem & Exact Scope

**Federico Ardila (`arXiv:2111.08726v1`, ICM 2022 background)** and **Alex Fink, Kristin Shaw, and David E. Speyer (`arXiv:2411.19521v2`, Theorem 1.6 & §10–11)**:

For a simple connected rank-3 matroid $M$ on ground set $E$ and a fixed line (rank-2 flat) $F$ of size $k = |F|$ with exterior complement $S = E \setminus F$ of size $m = |S| \ge 2$, the $\omega$-invariant satisfies the exact rank-3 path-counting formula $\omega(M) = \binom{k + m - 4}{2} - \sum_L \binom{|L| - 2}{2}$ (independent of the retracted IMRN version of Thm. 1.5). Define the line surplus
$$e_3(M, F) := \omega(M) - (k - 3)(m - 2).$$

*(Exact scope & boundary: We establish an unconditional sharp dichotomy for every simple connected rank-3 matroid and every fixed line $F$: either $e_3(M, F) = 0$ (characterized precisely for $m \ge 3$ as parallel connections of two lines $P(U_{2,k}, U_{2,m+1})$ meeting at a point, or $m = 2$) or $e_3(M, F) \ge m - 2$, and the bound $m - 2$ is attained whenever $S$ is collinear and disjoint from $F$. The proof eliminates the invalid spanning-tree jump and operates strictly within rank 3; no rank-4 reduction or resolution of Ardila's general conjecture is claimed.)*

## Main Theorem

Let $M$ be a simple connected rank-3 matroid, let $F$ be a line of size $k = |F|$, and let $S = E \setminus F$ have size $m = |S| \ge 2$. Partition the exterior point pairs in $S$ by their spanning lines $L \ne F$, writing $B_L = L \cap S$ and $s_L = |B_L| \ge 2$. Then:

1. **Exact Decomposition**:
   $$e_3(M, F) = \sum_{s_L \ge 2} (s_L - 1) - (m - 1) + \sum_{\substack{s_L \ge 2 \\ L \cap F = \emptyset}} (s_L - 2).$$
2. **Sharp Dichotomy ($0$ or $\ge m - 2$)**: Either $e_3(M, F) = 0$ or
   $$e_3(M, F) \ge m - 2,$$
   with equality achieved by any two disjoint lines of sizes $k$ and $m$ (plus all connecting 2-point lines). When $e_3(M, F) = 0$ and $m \ge 3$, $S$ must be collinear on a single line intersecting $F$, i.e., $M \cong P(U_{2,k}, U_{2,m+1})$.

## Proof Summary

Every line $L \ne F$ meets $F$ in at most one point, so $|L| - 2$ equals $s_L - 1$ if $L \cap F \ne \emptyset$ and $s_L - 2$ if $L \cap F = \emptyset$. Using $\sum \binom{s_L}{2} = \binom{m}{2}$ and expanding $\binom{k + m - 4}{2} - \binom{k - 2}{2} - (k - 3)(m - 2) = \binom{m - 1}{2}$ yields the exact decomposition with $W := \sum (s_L - 1)$.

- If $S$ is collinear on one line $L_0$, then $W = m - 1$, so $e_3 = 0$ if $m = 2$ or $L_0 \cap F \ne \emptyset$, and $e_3 = m - 2$ if $L_0 \cap F = \emptyset$.
- If $S$ is non-collinear, pick a maximum block $D = B_{L^*}$ of size $h = |D|$ with $2 \le h \le m - 1$. Every other block meeting $D$ intersects $D$ in a single point, so its $s_L - 1$ counts at least the pairs it spans between $D$ and $S \setminus D$. Summing over all such blocks covers every pair in $D \times (S \setminus D)$ exactly once, contributing at least $h(m - h)$, while $D$ itself contributes $h - 1$. Hence
  $$e_3 \ge W - (m - 1) \ge h(m - h) + (h - 1) - (m - 1) = (h - 1)(m - h) = (m - 2) + (h - 2)(m - h - 1) \ge m - 2.$$

## Independent Zero-Float Verification

`verify_fss_rank3_surplus_dichotomy.py` independently verifies the exact identity and sharp values across the projective planes $\mathrm{PG}(2, 2)$ (Fano, $e_3 = 3$) and $\mathrm{PG}(2, 3)$ ($e_3 = 16$), exhaustively checks all disjoint and intersecting two-line configurations for $(h, m) \in \{3 \dots 6\}^2$ (verifying $e_3 = 0$ vs $e_3 = m - 2$), checks the $m = 2$ boundary case, verifies $(h - 1)(m - h) \ge m - 2$ for all $2 \le h \le m - 1 \le 30$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_fss_rank3_surplus_dichotomy.py
python -B -S -O verify_fss_rank3_surplus_dichotomy.py
```

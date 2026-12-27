# Sharp Zero-or-$(m - 2)$ Dichotomy for the Rank-3 Matroid Line-Surplus Invariant $e_3$ (Ardila `arXiv:2111.08726v1` & Fink-Shaw-Speyer `arXiv:2411.19521v2`, Thm. 1.6 / §11)

## Target Problem & Exact Scope

**Federico Ardila-Mantilla (*Proc. Int. Congr. Math. 2022*, Vol. 6, pp. 4510–4541, `doi:10.4171/icm2022/144`; `arXiv:2111.08726v1`)** and **Alex Fink, Kris Shaw, and David E. Speyer (`arXiv:2411.19521v2`, Theorem 1.6 & Section 11, Proposition 11.1; superseding the retracted *IMRN* version `doi:10.1093/imrn/rnaf329`, retraction notice `doi:10.1093/imrn/rnag125`)**:

For a simple connected rank-3 matroid $M$ on ground set $E$ and a fixed line (rank-2 flat) $F$ of size $k = |F|$ with exterior complement $S = E \setminus F$ of size $m = |S| \ge 2$, the $\omega$-invariant satisfies the exact rank-3 path-counting formula $\omega(M) = \binom{k + m - 4}{2} - \sum_L \binom{|L| - 2}{2}$ (independent of the retracted IMRN version of Thm. 1.5). Define the line surplus
$$e_3(M, F) := \omega(M) - (k - 3)(m - 2).$$

*(Exact scope & boundary: We establish an unconditional sharp dichotomy for every simple connected rank-3 matroid and every fixed line $F$: either $e_3(M, F) = 0$ (characterized precisely for $m \ge 3$ as parallel connections of two lines $P(U_{2,k}, U_{2,m+1})$ meeting at a point, or $m = 2$) or $e_3(M, F) \ge m - 2$, and the bound $m - 2$ is attained whenever $S$ is collinear and disjoint from $F$. The proof eliminates the invalid spanning-tree jump and operates strictly within rank 3; no rank-4 reduction or resolution of Ardila's general conjecture is claimed.)*

## Main Theorem

Let $M$ be a simple connected rank-3 matroid, let $F$ be a line of size $k = |F|$, and let $S = E \setminus F$ have size $m = |S| \ge 2$. Partition the exterior point pairs in $S$ by their spanning lines $L \ne F$, writing $B_L = L \cap S$ and $s_L = |B_L| \ge 2$. Then:

1. **Exact Decomposition**:
   $$e_3(M, F) = \sum_{s_L \ge 2} (s_L - 1) - (m - 1) + \sum_{\substack{s_L \ge 2 \\ L \cap F = \emptyset}} (s_L - 2).$$
2. **Sharp Dichotomy ($0$ or $\ge m - 2$)**: Either $e_3(M, F) = 0$ or
   $$e_3(M, F) \ge m - 2,$$
   with equality achieved by any two disjoint lines of sizes $k$ and $m$ (plus all connecting 2-point lines). When $e_3(M, F) = 0$ and $m \ge 3$, connectedness of $M$ forces $k = |F| \ge 3$ and $S$ must be collinear on a single line intersecting $F$, i.e., $M \cong P(U_{2,k}, U_{2,m+1})$ (for $k = 2$ and $m \ge 3$, $P(U_{2,2}, U_{2,m+1}) \cong U_{1,1} \oplus U_{2,m+1}$ contains a coloop and is disconnected, so every simple connected rank-3 matroid with $k = 2$ and $m \ge 3$ satisfies $e_3(M, F) \ge m - 2 \ge 1$).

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

## Priority & Attribution Note

- **Repository Priority Anchor**: First committed in this repository (`5abefb2a125124a51fb710bccff3f985fd9e044e`) on `2026-12-25T07:57:53Z` (Unix `1798185473`).
- **Prior-Art & Scope Boundary**: The rank-3 path-counting formula $\omega(M) = \binom{|E|-4}{2} - \sum_i \binom{|L_i|-2}{2}$ and rank-3 nonnegativity $\omega(M) \ge 0$ are due to Alex Fink, Kris Shaw, and David E. Speyer (`arXiv:2411.19521v2`, Proposition 11.1 & Corollary 11.2; general-rank nonnegativity of $\omega(M)$ is treated via different methods in Berget–Fink `arXiv:2412.11759v2`, Eur–Fink–Larson `arXiv:2510.05207v2`, and Gupta `doi:10.5281/zenodo.25133032`). None of these works defines or bounds the fixed-line rank-3 surplus $e_3(M, F) = \omega(M) - (k - 3)(m - 2)$ or establishes its sharp $0$-or-$\ge m - 2$ dichotomy proved here.

## References

1. Federico Ardila-Mantilla, *The geometry of geometries: matroid theory, old and new*, in *Proceedings of the International Congress of Mathematicians 2022*, Vol. 6, EMS Press, Berlin, 2023, pp. 4510–4541, `doi:10.4171/icm2022/144` (`arXiv:2111.08726v1` [math.CO]).
2. Alex Fink, Kris Shaw, and David E. Speyer, *The omega invariant of a matroid*, `arXiv:2411.19521v2` [math.CO] (revised March 25, 2026), Theorem 1.6 (p. 3), Section 10, and Section 11, Proposition 11.1 & Corollary 11.2 (revising *Int. Math. Res. Not. IMRN* **2025** (2025), no. 21, `rnaf329`, `doi:10.1093/imrn/rnaf329`, retracted in *IMRN* **2026** (2026), no. 12, `rnag125`, `doi:10.1093/imrn/rnag125`).

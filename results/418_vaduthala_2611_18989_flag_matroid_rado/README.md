# Vaduthala (arXiv:2611.18989v1) Conjecture 3.18: Positive Reweighting of Rado Presentations of Flag Matroid Ranks

## Source Problem

N. Vaduthala, *Rank Functions of Flag Matroids with Applications to Order-Neutral Submodular Valuations*, [arXiv:2611.18989v1](https://arxiv.org/abs/2611.18989v1) (13 November 2026), Definition 3.16, Proposition 3.17, and Conjecture 3.18:

- Let $M_1, \ldots, M_k$ be a flag of matroids on a common finite ground set $E$ (with $M_i$ a quotient of $M_{i+1}$ for $1 \le i < k$).
- **Conjecture 3.18**: Is it true that a positive linear combination $\sum_{i=1}^k a_i r_{M_i}$ ($a_i > 0$) is a Rado valuation for **some** positive vector $(a_1,\ldots,a_k)$ if and only if $\sum_{i=1}^k b_i r_{M_i}$ is a Rado valuation for **every** positive vector $(b_1,\ldots,b_k)$?

## Main Results

- **Theorem 1 (Affirmative Resolution & Explicit Same-Graph Positive Reweighting)**: Proves Conjecture 3.18 in full generality (allowing repeated constituents, rank-zero constituents, and loops). Given any Rado presentation $(G, Q, c)$ of $\sum_{i=1}^k a_i r_{M_i}$ with all $a_i > 0$, define the suffix prices $t_j = \sum_{i=j+1}^k a_i$ and strict superlevel edge sets $D_j = \{d \in D : c(d) > t_j\}$ ($1 \le j \le k$). Then:
  1. For each $j$, the subsets matchable in $D_j$ are precisely the independent sets of $M_j$.
  2. For every bundle $S \subseteq E$, an optimal admissible matching $J$ for the original presentation simultaneously attains all layer ranks: $|J \cap D_j| = r_{M_j}(S)$ for all $1 \le j \le k$, and every edge of $J$ already lies at one of the suffix levels.
  3. Reweighting the **same** bipartite graph $G$ and **same** right matroid $Q$ by
     $$c_b(d) = \sum_{j=1}^k b_j \mathbf{1}_{\{c(d) > t_j\}}$$
     presents $\sum_{j=1}^k b_j r_{M_j}$ for every positive vector $(b_1, \ldots, b_k) \in \mathbb{R}_{>0}^k$.
- **Key Mechanism (Lemma 3 — Left-Slack Saturation & Corollary 4 — Support Recognition)**: Using the matching-polytope integrality lemma (Garg-Husić-Végh, arXiv:2009.14793, Theorem 2.6 and (6); self-contained tight-chain proof included as Lemma 2), averaging optimal matchings on $C - e$ ($e \in C$) gives uniform left slack $1/m$, so matroid augmentation against any matching covering $C$ creates a strictly better fractional point — ruling out covering any circuit under uniform price shifts $v^{[t_j]}$.
- **Corollary 5 (Coefficient-Free Finite Representability Certificate)**: Characterizes representable flags purely combinatorially via nested edge sets $D_1 \subseteq \cdots \subseteq D_k$ with simultaneous rank attainment, with an explicit finite size bound of at most $n 2^{n-1}$ edges, at most $n 2^{n-1}$ right vertices, and right rank at most $n = |E|$ (plus an explicit 2-item counterexample proving that simultaneous attainment cannot be dropped in favor of layerwise matchability).

## Files and Verification

- `paper_vaduthala_2611_18989_flag_matroid_rado.md`: Complete, self-contained English proof incorporating the independent blind referee's sole revision (`P2-1`: explicit prior-art attribution to Garg-Husić-Végh [2, Theorem 2.6 and (6)] for Lemma 2).
- `verify_vaduthala_2611_18989_flag_matroid_rado.py`: Zero-float, stdlib-only Python 3.9 exact rational verification script checking uniform-price identities, strict superlevel rank recovery, simultaneous exact-level witnesses, reweighting across rational/integer positive weights, exhaustive 4x2 and 3x3 weight tables, the unsaturated near-miss counterexample, and repeated constituents; passes both `python -B -S` and `python -B -S -O` with byte-identical stdout and `25/25` physical source mutants killed.

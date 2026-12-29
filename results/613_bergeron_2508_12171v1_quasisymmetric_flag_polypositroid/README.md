# Noncrossing Flag Matroids Are Forest Moment Polytopes

## Overview

This directory contains a complete affirmative proof of both branches of **Conjecture 7.7** of N. Bergeron, L. Gagnon, P. Nadeau, H. Spink, and V. Tewari, *The quasisymmetric flag variety: a toric complex on noncrossing partitions* (*Forum of Mathematics, Pi* **14** (2026), e18, `doi:10.1017/fmp.2026.10034`, `arXiv:2508.12171v1`), for all ranks `n >= 1` and all regular dominant weights, without assuming complex representability.

## Main Results

Let `NC_n` denote the set of backward noncrossing permutations (each block of a noncrossing set partition of `[n]` read as a cycle in decreasing cyclic order), and fix a regular dominant weight `lambda_1 > ... > lambda_n`.

1. **Full flag-matroid converse (Theorem):** Every nonempty regular full flag matroid polytope `P` whose vertices are labeled by elements of `NC_n` (requiring only root-parallel edges `e_a - e_b`, with no representability assumption) equals the torus-orbit moment polytope `P(X(hat F); lambda)` of a bicolored nested forest `hat F` in the quasisymmetric flag variety `QFl_n`. In particular, `P` is an alcoved combinatorial cube.
2. **Polypositroid branch:** Every polypositroid whose vertices lie in the regular `NC_n`-orbit is automatically a regular full flag matroid polytope and hence equals `P(X(hat F); lambda)` for some bicolored nested forest `hat F`.
3. **Cut-test characterization (Section 5):** A nonempty subset of the regular `NC_n`-orbit spans a root-edge polytope if and only if at every selected vertex `v` and every coordinate cut `D`, any improvement of `f_D` over `v` is witnessed by a selected transposition partner of `v`.

## Proof Architecture

- **Threshold-rank cut lemma (Section 2):** If `p_w` minimizes a coordinate cut `f_D(z) = sum_{a in D} z_a` on a regular root-edge polytope `P`, then descending along strictly decreasing root edges to the minimizing face and walking within it proves simultaneously for every vertex `p_v` and every rank `1 <= k <= n` that `|U_k(v) cap D| >= |U_k(w) cap D|`, where `U_k(u) = u([k])` marks the `k` largest coordinates of `p_u`.
- **Single-vertex chart reconstruction and Hall non-cancellation (Section 3):** Let `p_w` be the unique maximizer of `sum_a a z_a` on `P`, and let `J subseteq E_w` be its incident downward noncrossing transposition pairs. Because spreads of a planar binary forest have no directed path of length two, every forward-closed neighborhood `N = C cup J(C)` (`C subseteq [k]`) yields a cut `f_{w(N)}` minimized at `p_w`. The cut lemma directly gives Hall's marriage inequality `|w^(-1) U_k(v) cap N| >= |C|` for every vertex `p_v` and rank `k`. In the generic chart matrix `H` supported on `J`, distinct perfect matchings carry distinct indeterminate monomials and never cancel; choosing a simultaneous complex specialization off the product of all target minors places the realizing flag in `QFl_n`, and diagonal one-parameter subgroups witness `V(P) subseteq V(Q)`.
- **Block-total dimension matching and cube-degree saturation (Section 4):** The undirected connected components `D_1, ..., D_b` of `J` impose `b` disjoint block-sum equations throughout the forest orbit polytope `Q`, forcing `dim Q <= n - b = dim P` and hence `dim P = dim Q = d`. Every vertex of `P` has at least `d` incident root edges, each of which is an ambient Kreweras cover and hence an actual edge of the combinatorial `d`-cube `Q`; connectivity of the `d`-cube forces `V(P) = V(Q)` and `P = Q`.

## Contents

- `manuscript.md`: Self-contained mathematical paper incorporating all independent referee revisions.
- `verify_qfl_polypositroid.py`: Primary offline pure-stdlib Python 3.9+ verifier (exact census of all `13 / 67 / 381` abstract noncrossing flag matroids and forest cubes in ranks `n = 3, 4, 5` via the cut-test criterion, Hall and Plucker minor verification, and 30 physical single-line mathematical mutation checks).
- `audit_verify_qfl_polypositroid.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier (all 193 backward noncrossing permutations in ranks 3-6, independent tree-subproduct vs. abstract-cut vertex-set equality for all `13 / 67 / 381` polytopes, braid-chamber normal-fan verification on all `31` and `16,383` subsets in ranks 3-4, `8,865` target minors checked by signed Leibniz matchings and `2^(2^j)` Laplace determinants, explicit rank-4 numerical-cone trap, and 33 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_qfl_polypositroid.py
python -B -S -O verify_qfl_polypositroid.py
python -B -S verify_qfl_polypositroid.py --mutate
python -B -S -O verify_qfl_polypositroid.py --mutate

python -B -S audit_verify_qfl_polypositroid.py
python -B -S -O audit_verify_qfl_polypositroid.py
python -B -S audit_verify_qfl_polypositroid.py --mutate
python -B -S -O audit_verify_qfl_polypositroid.py --mutate
```

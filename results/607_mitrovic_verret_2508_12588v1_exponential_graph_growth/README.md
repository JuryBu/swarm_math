# A Block-Kernel Criterion for Exponential Local Graph Growth

## Overview

This directory contains a complete resolution of Conjecture 1.3 of D. Mitrovic and G. Verret, *On transitive permutation groups with exponential graph growth* (`arXiv:2508.12588v1`), together with a quantitative subexponential upper bound in the converse direction.

## Main Results

Let `L` be a finite transitive permutation group of degree `D`. Consider finite, simple, connected, locally `L` graph-group pairs `(Gamma, G)` of order `n = |V(Gamma)|`.

1. **Exact characterization of exponential local graph growth (Theorem, both directions):** There exist locally `L` pairs of unbounded order `n` with vertex stabilizers satisfying `|G_v| >= c^n` for a fixed constant `c > 1` if and only if `L` admits a proper block `B` whose block-system kernel `N` has nontrivial pointwise stabilizer `N_{(B)} != 1`.
2. **Uniform subexponential upper bound in the absence of a witnessing block:** Whenever no proper block `B` has `N_{(B)} != 1`, every locally `L` pair satisfies
   `log |G| = O_D(n^{2/3} log^2(2n))`.
3. **New separating local examples & cubic linear nullity:** Includes an infinite odd-prime family (`p >= 5`, degree `3p`) satisfying `N_{(B)} != 1` while having no nonidentity element supported inside any proper block (separating Conjecture 1.3 from Mitrovic-Verret Theorem 1.2), and shows that the `b = 3` cover lemma yields connected cubic locally `S_3` graphs whose adjacency nullities grow linearly over every field (including characteristic `2`).

## Proof Architecture

- **Bounded-puncture symmetric regular covers of `K_{b,b}`:** For `b = 2`, cyclic covers of `C_4` have `M = 1`. For `b >= 3`, `pi_1(K_{b,b})` has free rank `d = (b-1)^2` while every vertex deletion has fundamental-group rank `h = (b-1)(b-2) < d`. Using Golod's theorem (Ershov Theorem 3.3, with infinite pro-`p` completion giving arbitrarily large finite quotients) and intersecting over the finite outer action of `Aut(K_{b,b})` yields symmetric regular covers whose connected components over every deleted vertex `X - z` have uniformly bounded sheet count `<= M` (plus an effective finite-presentation pro-2 variant for `b >= 3`).
- **Fiber inflation and independent puncture switches:** Inflating vertices into independent `k`-sets and placing a nontrivial `u in N_{(B)}` independently on each connected component above the deleted fixed color yields a locally `L` vertex-transitive group with at least `s_i / M` disjointly supported switches fixing a negative vertex, giving `|G_v| >= o(u)^{|VZ|/(2bkM)}`.
- **Converse via adjacent-orbit propagation, prime support, and Maroti's primitive bound:** Without a witnessing block, restriction to two adjacent orbits of any normal subgroup `U` is faithful (`|U| <= (a!)^2`). Prime factors `> D` of `|G|` divide `n`, so any faithful degree-`q` quotient has order `<= n exp(C_D q)`. Choosing a saturated invariant partition chain straddling `n^{2/3}` and applying Maroti's primitive group order theorem (handling alternating factors via an odd prime `p > D`) yields `log |G| = O_D(n^{2/3} log^2(2n))`.

## Contents

- `manuscript.md`: Self-contained mathematical paper incorporating all independent referee revisions.
- `verify_exp_graph_growth.py`: Primary offline pure-stdlib Python 3.9+ verifier (exact finite covers, 6T4/7/8 192-vertex inflated switches, odd-prime families, weighted Golod-Shafarevich relator inequalities, and 32 physical mathematical controls).
- `audit_verify_exp_graph_growth.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier (exact bipartite puncture ranks, explicit homology covers & symmetry lifts, coset-stabilizer 6T4/7/8 switches, Legendre/partition-straddle/Maroti arithmetic, and 37 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_exp_graph_growth.py
python -B -S -O verify_exp_graph_growth.py

python -B -S audit_verify_exp_graph_growth.py
python -B -S -O audit_verify_exp_graph_growth.py
python -B -S audit_verify_exp_graph_growth.py --mutate
python -B -S -O audit_verify_exp_graph_growth.py --mutate
```

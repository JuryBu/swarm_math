# Lifting Graded Dimension-Group Maps for Higher-Rank Graph Algebras

## Overview

This directory resolves the core open questions in R. Hazrat, P. Mukherjee, D. Pask, and S. K. Sardar, *Higher-rank graphs and the graded K-theory of Kumjian-Pask algebras* (*Annals of K-Theory* **11** (2026), no. 3, 419-488; `doi:10.2140/akt.2026.11.419`; `arXiv:2507.19879v3`), namely **Question 6.1** (fullness of graded `K_0^{gr}` lifting), the converse necessity of **bridging matrices** (Definition 6.5 / Theorem 6.12), and **Problem 7.3** (Bergman realizability, also raised in Bilich-Hazrat-Nam `arXiv:2512.09241`, Question 2.8).

## Main Results

- **Theorem 3.1 (Nonfullness Over Every Field and Every Rank `k >= 2`):** For the two-graph pair of `[1, Example 6.7]`, there is no unital `Z^2`-graded ring homomorphism `KP_F(Lambda) -> KP_F(Omega)` over any field `F` (not merely failure of 16 combinatorial flips, and without assuming `F`-linearity or star-preservation). Passing to two-letter monochromatic blocks folds one corner of the even subalgebra onto the rank-one Leavitt algebra `L_4`, where the degree-zero core commutant of any homogeneous Leavitt family lies in a single finite matrix stage `C_{l-1}` (Lemma 2.1), forbidding a second commuting Leavitt family. Adding `k - 2` singleton loop directions extends nonfullness to every rank `k >= 2`.
- **Theorem 4.1 (Graded Isomorphism With No Shifted Bridge):** Using the Klein-four Brauer relation on two 7-element `F_2^2`-sets, we construct two one-vertex three-graphs whose Kumjian-Pask algebras are graded isomorphic over `Q` via an explicit rational equivariant matrix `C`, inducing the identity on `K_0^{gr} = Z[1/7]`. Any shifted bridging-matrix representative has odd state count `7^j`; raising the commuting deterministic flips to an odd power yields a finite 2-group with odd common fixed-point count `s`, forcing the integer contradiction `3s = s`. Hence bridging matrices are not necessary in general even up to arbitrary shifts.
- **Proposition 5.1 (Finite-Stage Matrix Feasibility):** Gives an exact unbounded-depth matrix feasibility criterion for lifting a pointed positive module map.
- **Proposition 6.1 & Corollary 6.2 (Ordinary Global Dimension & Bergman Realizability):** For every nonempty finite-vertex row-finite source-free `k`-graph, a degree-`D*1` cycle yields a rank-`k` isotropy group `H <= Z^k` in the infinite-path groupoid; the exact left-module stalk functor (via inversion from Steinberg's right-module stalk) preserves projectives and sends the unit-space function module to the trivial `F[H]`-module, giving `l.gl.dim KP_F(Lambda) >= k` (extending the tensor-power case in Ara-Cortinas `[6, Example 5.2]`). Consequently, among positive ranks, unital field-based Bergman realizability occurs if and only if `k = 1`.

## Contents

- `manuscript.md`: Self-contained mathematical paper (passed independent zero-code blind referee audit with `0 P0 / 0 P1 / 3 P2`, all 3 P2 comments fully integrated).
- `verify_kumjian_pask_k0.py`: Primary offline pure-stdlib Python 3.9+ verifier (recomputing Example 6.7/6.8 flips, 32 block squares, 2,048 normal forms, rank-3 rational intertwiner `C, C^{-1}`, 859 commuting odd-order permutation pairs, 124 Koszul cells, plus 37 physical single-line mathematical mutation checks).
- `audit_verify_kumjian_pask_k0.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier built during blind review (independent square/flip tables, fold bijection checks, explicit matrix-level commutant compression on `M_{16}`/`M_{64}`, independent `4C`/`2C^{-1}` checks, 859 odd-state commuting pairs, symbolic Koszul homology `Tor_k` in ranks 1-4, plus 35 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_kumjian_pask_k0.py
python -B -S -O verify_kumjian_pask_k0.py
python -B -S verify_kumjian_pask_k0.py --mutate
python -B -S -O verify_kumjian_pask_k0.py --mutate

python -B -S audit_verify_kumjian_pask_k0.py
python -B -S -O audit_verify_kumjian_pask_k0.py
python -B -S audit_verify_kumjian_pask_k0.py --mutate
python -B -S -O audit_verify_kumjian_pask_k0.py --mutate
```

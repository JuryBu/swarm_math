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

- `manuscript.md`: Mathematical paper resolving Conjecture 1.3 (relative to the explicitly cited theorems of Mitrovic-Verret, Ershov/Golod, and Maroti).
- `verify_exp_graph_growth.py`: Primary offline pure-stdlib Python 3.9+ verifier (exact finite covers, 192-vertex inflated switch check for the degree-six action `ternary(2)` of order 12, odd-prime families, weighted Golod-Shafarevich relator inequalities, and 32 physical single-line controls under `--mutate`, covering both computational steps and certificate assertions).
- `audit_verify_exp_graph_growth.py`: Second offline pure-stdlib Python 3.9+ verifier sharing no code with the primary script (exact bipartite puncture ranks, explicit homology covers & symmetry lifts, 192-vertex inflated coset-stabilizer switch checks across all three degree-six actions `6T4`, `6T7`, and `6T8`, Legendre/partition-straddle/Maroti arithmetic spot-checks, and 37 physical single-line mutation checks under `--mutate`).

## Reproduction

```bash
python -B -S verify_exp_graph_growth.py
python -B -S -O verify_exp_graph_growth.py
python -B -S verify_exp_graph_growth.py --mutate
python -B -S -O verify_exp_graph_growth.py --mutate

python -B -S audit_verify_exp_graph_growth.py
python -B -S -O audit_verify_exp_graph_growth.py
python -B -S audit_verify_exp_graph_growth.py --mutate
python -B -S -O audit_verify_exp_graph_growth.py --mutate
```

## Native Windows Lean 4.34.1 Machine Verification (`PARTIAL_LEAN4_CORE`)

- **Scope Boundary (strictly `PARTIAL_LEAN4_CORE`, not end-to-end `FULL`)**: [`Dir607Lean4.tar.gz`](Dir607Lean4.tar.gz) (`19,794 B`, SHA-256 `02988e0854ee678ba797dedcb78c93eebc9b3f43bd07ae8c2002240121818dd2`, `17` files in `tree_sha256`, ZERO Mathlib, pure `Init`) formally certifies **53 independent core theorems** (mirrored by 53 direct `Challenge` aliases for `106` indexed `#print axioms` declarations in `Challenge.lean`; the wrappers do not double coverage) supporting specific discrete lemmas in our resolution of Mitrovic–Verret **Conjecture 1.3** (with Definition 1.1 of exponential local graph growth, `arXiv:2508.12588v1`). **Certified inside Lean**: cyclic connectedness and exact puncture classes for the $b = 2$ square-cover family, explicit finite 96-/192-vertex and degree-six local/switch assertions, disjoint cubic kernel vectors in the finite instance, the universal integer Golod–Shafarevich weight inequality (`gs_weighted_ineq_universal_all_b`), conditional propagation on an abstract `OrbitFrame` (`connected_two_orbit_faithfulness`), and integer divisor-chain / Legendre / exponent bounds for the converse. **Outside the Lean kernel** (proved analytically in `manuscript.md` using cited external theorems): general $b \ge 3$ pro-$p$/pro-2 symmetric regular cover existence and outer-automorphism kernel intersections, arbitrary-$L$ fiber inflation and local realization, group-theoretic invariant partition-chain embeddings, Maróti's primitive group theorem, and the final uniform subexponential group-order bound. Note also that prior public formalization `google-deepmind/formal-papers-2025` (`arXiv:2508.12588`) formalizes the original paper's Theorem 1.2 and only states the equivalence conditionally on an assumed hypothesis `hConj`; it is neither an unconditional proof nor part of this archive.
- **Archive Configuration & Author-Submitted Windows `Lean 4.34.1` Receipt (`LEAN4_NATIVE_PASS`)**: The archive's `lakefile.toml` configures `moreLeanArgs = ["-j1", "-DautoImplicit=false", "-DwarningAsError=true", "-Dwarn.sorry=true"]` (exact TOML order) with `lean-toolchain` pinned to `leanprover/lean4:v4.34.1` and zero dependencies. The author-submitted Windows receipt `verify_receipt_Dir607Lean4.json` (`25,353 B`, SHA-256 `96067434b0bbf607b6aaa7cc628a830678580eaa3370fb46daa30ebb10cda324`) records 17-file `tree_sha256` `9514ca43531e9f77fd9b04397f93b648ff6ed113019e9372d08f4f3a00a0380c`, `errors=[]`, `warnings=[]`, `code_hits=[]`, `raw_comment_hits_count=0`, total elapsed `32.953s`, and peak commit `559.9 MB`: `lake --wfail build Dir607Core Challenge` (`rc=0`, `21.844s`, `18 jobs`; `stderr_tail` contains benign Lake manifest/toolchain `info:` lines), `lake --wfail build Challenge` (`rc=0`, `0.156s`, empty `stderr_tail`), `lake env leanchecker -v Dir607Core` (`rc=0`, `9.579s`, empty `stderr_tail`), `lake env leanchecker -v Challenge` (`rc=0`, `1.343s`, empty `stderr_tail`). All `106/106` indexed declarations (`53` core theorems plus `53` `Challenge` aliases) use strictly standard axioms with **zero `Classical.choice`** (`8` `[]`, `2` `[Quot.sound]`, `42` `[propext]`, `54` `[Quot.sound, propext]`).

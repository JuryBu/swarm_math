# Complete Resolution of Mira-Albanes (arXiv:2612.29742v1) Remark 6.7 on Orbit-Invariant Skew-Symmetric Matching Matrices & Non-Canonical Spectral-Block Realizations (Pure-Init Lean 4.34.1)

> **External Priority & Partial-Overlap Scope Disclosure**: Prior to commit `3cff1aa36c39` (`2026-12-23T19:58:18Z`), `Caleshu/math-conjectures` (`ResearchNotes/AverageMatchingRealRooted.md`, commit `f92e1685ca49`, `2026-12-21T20:47:46Z`, `-169,832 s` earlier) proved Conjecture 6.6 (real-rootedness) and in Section 3 already observed the `K_2` strict-equivariance endpoint-swap obstruction (the `n = 2` base case of Theorem 1) and the non-canonical contained-support matching-edge `2 x 2` block realization (Theorem 3, `block_skew_realization`). By contrast, our **all-even-cycle `C_{2m}` (`m >= 2`) orbit-magnitude-invariant disproof** (Theorem 2, `even_cycle_orbit_invariant_disproof` and 3-adic `Derivation.cube`), our **general all-edges-flippable theorem and 4-vertex Paw single-flippable-edge counterexample** (`Paw.refute_single_flip_global`), and our **24-module pure-`Init` Lean 4.34.1 formalization** are net-new at `2026-12-23T19:58:18Z`, preceding Constantin Mihai-Valentin's independent repository `mihai14feb/mira-albanes-remark-6-7` (commits `fffd8aa39cb0` at `2026-12-24T00:46:18Z`, `+17,280 s`, and `4059a9aeac14` at `2026-12-24T02:33:12Z`, `+23,694 s`, which independently adds a 1,646-vertex non-canonical exact-support counterexample) as well as later internal companion `Dir 268` (`+134,142 s`).

- **Target Problem**: Jhon Jader Mira-Albanes, *On matching polynomials and matching matrices of graphs*, `arXiv:2612.29742v1` (17 December 2026), Section 6, Remark 6.7 (whether canonical automorphism-equivariant or orbit-magnitude-invariant skew-symmetric weighted matrices can recover the label-averaged matching-polynomial determinant on even cycles and edge-flippable graphs, and what holds when canonicity is dropped).
- **Classification**: Open Problem (Complete Unconditional Disproof of Canonical Equivariant & Even-Cycle Orbit-Magnitude-Invariant Determinantal Realizations Across All `C_{2m}` (`m >= 2`) + Certified Single-Flippable-Edge Counterexample on the 4-Vertex Paw Graph + Complete Forward Spectral-Block Realization -- Independent Clean-Room Audit + End-to-End Pure-Init Lean 4.34.1 Machine Verification).
- **Formal Verification**: Self-contained pure-Init Lean 4.34.1 archive (`packages: []`, 24 math modules including aggregate entrypoint, 736 module-owned constants, `forbidden = 0`, using at most `propext` and `Quot.sound`, ZERO `Classical.choice`, ZERO `sorry`, ZERO `._unsafe_rec`, 24/24 `leanchecker` kernel replay, 49/49 physical Lean source mutations rejected at their intended declarations, 2/2 private-axiom canaries rejected, external read-only consumer passed, false global contract negative control `rc = 1`, native Windows bare CP936 verified `55.30s rc=0 stderr=""`, sentinel `MIRA_ALBANES_REM67_VERIFIED`).

## Main Theorems Certified in Pure-Init Lean 4.34.1

All public theorems are proved directly from full `(2m)!`-permutation Leibniz determinants (`Full.determinant`) and full `(2m)!`-labelling averages (`fullAverage`) without invoking external analytic Proposition 6.8 or any black-box axiom:

1. **All-Edges-Flippable Equivariance Impossibility (`all_flippable_quadratic_impossible`) & Paw Counterexample (`Paw.refute_single_flip_global`)**:
   - Whenever every edge of a simple graph admits an edge-reversing graph automorphism (covering `K_2` and every cycle `C_n`, `n >= 2`), any strictly equivariant skew-symmetric matrix supported on `G` must vanish identically, failing to match the quadratic coefficient `rawQuadratic`.
   - Conversely, relaxing the hypothesis to a *single* flippable edge is false: the 4-vertex paw graph admits an explicit non-zero equivariant skew-symmetric matrix matching the quadratic coefficient (formalized and certified in `Paw.refute_single_flip_global`).
2. **Even-Cycle Orbit-Magnitude-Invariant Disproof (`even_cycle_orbit_invariant_disproof`)**:
   - For every even cycle `C_{2m}` (`m >= 2`), even requiring only that edge-weight magnitudes be constant along automorphism orbits forces every forward weight to be `+-1` and the full `(2m)!`-permutation determinant to equal `2 - 2 * prod(eps) in {0, 4}`.
   - Over all `(2m)!` vertex labellings, the determinant equals `4` for odd cyclic-descent count and `0` for even cyclic-descent count; explicit witnesses (identity = 1 descent, swap(1,2) = 2 descents) prove the full average lies strictly between `0` and `4` (`strict_convex_average`), refuting exact matching unconditionally.
   - An independent 3-adic derivation obstruction (`Derivation.cube`, `D^3 = D mod 3` for `D = (1 - y^2) d_y`) is also formalized alongside the pure combinatorial average disproof.
3. **Non-Canonical Spectral-Block Realization (`block_skew_realization`)**:
   - Dropping canonicity, placing explicit block roots on any matching edges realizes the exact factored determinant pencil `w_1^(n - 2r) * prod (w_1^2 + r_j^2 * u * v)` in full Leibniz expansion.

## Included Files

- `MiraAlbanesRem67_Lean4.tar.gz` (37,032 B, SHA-256 `26463cdaf6c3496ae76d1b15afdd736121e7b4227449a7e66a37c0f29ece53bb`) -- Self-contained pure-Init Lean 4.34.1 verification archive (`tar -xzf MiraAlbanesRem67_Lean4.tar.gz` then `python -B -S tools/Accept.py`).
- `verify_mira_albanes_rem67_lean4.py` (8,412 B, SHA-256 `36cd16e6d56e91b843d7c6d6f17ed126536a77f59bc9e6694a9c048e3cf72511`) -- Zero-float deterministic Python 3.9+ standalone verifier matching the archive's `tools/Verify.py` (paw automorphisms, `C_4`/`C_6` exact signs, odd derivatives `n = 1..101`, 9 production kernels with `18/18` `CheckError`-killed source mutations; `python -B -S verify_mira_albanes_rem67_lean4.py`).
- `verify_mira_albanes_rem67_cold_audit.py` (14,068 B, SHA-256 `8f246f9ba3a85cb0dd6c7ac48298cd48f739d3ecca7e463d51ef44459e78d0ec`) -- Independent clean-room Python 3.9+ audit verifier covering all `33,867` simple graphs on `n <= 6`, `Q_3`, and algebraic checks (`python -B -S verify_mira_albanes_rem67_cold_audit.py`).

## Native Windows Verification Receipt

- `python -B -S tools/Accept.py` (`PYTHONUTF8=0`, `LEAN_NUM_THREADS=1`, Lean `v4.34.1`, Windows Python 3.9): `55.30s rc=0 stderr=""`, stdout `242 B` (SHA-256 `90d82e48516405d4`), `PRE/POST SHA256SUMS 32/32 bad=0`, `24/24` `leanchecker` kernel replay, `736` owned constants (`forbidden=0`), `2/2` private-axiom canaries, `49/49` physical Lean mutations rejected, external read-only consumer passed, false global contract `rc=1`, sentinel `MIRA_ALBANES_REM67_VERIFIED`.
- `verify_mira_albanes_rem67_lean4.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `237 B` stdout (SHA-256 `96684e635b40d826`), `rc=0`, `stderr=""`.
- `verify_mira_albanes_rem67_cold_audit.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `623 B` stdout (SHA-256 `f0737f8d5ab846b5`), `rc=0`, `stderr=""`.

## References

1. Jhon Jader Mira-Albanes, *On matching polynomials and matching matrices of graphs*, arXiv:2612.29742v1 [math.CO], 17 December 2026. https://arxiv.org/abs/2612.29742
2. `Caleshu/math-conjectures`, *Real-rootedness of the average of acyclic-orientation matching determinants*, `ResearchNotes/AverageMatchingRealRooted.md` (commit `f92e1685ca49`, 21 December 2026, 20:47:46 UTC). https://github.com/Caleshu/math-conjectures
3. Constantin Mihai-Valentin, *mira-albanes-remark-6-7*, public GitHub repository (commits `fffd8aa39cb0` and `4059a9aeac14`, 24 December 2026, `+17,280 s` / `+23,694 s` post-commit). https://github.com/mihai14feb/mira-albanes-remark-6-7
4. Ole J. Heilmann and Elliott H. Lieb, *Theory of monomer-dimer systems*, Communications in Mathematical Physics 25(3) (1972), 190-232. https://doi.org/10.1007/BF01877590
5. Christopher D. Godsil and Ivan Gutman, *On the theory of the matching polynomial*, Journal of Graph Theory 5(2) (1981), 137-144. https://doi.org/10.1002/jgt.3190050203
6. Michael Cavers, Sebastian M. Cioaba, Shaun Fallat, David A. Gregory, Willem H. Haemers, Stephen J. Kirkland, Judith J. McDonald, and Michael Tsatsomeros, *Skew-adjacency matrices of graphs*, Linear Algebra and its Applications 436(12) (2012), 4512-4529. https://doi.org/10.1016/j.laa.2012.01.019

# Complete Resolution of Mira-Albanes (arXiv:2612.29742v1) Remark 6.7 on Orbit-Invariant Skew-Symmetric Matching Matrices & Non-Canonical Spectral-Block Realizations (Pure-Init Lean 4.34.1)

- **Target Problem**: J. Mira-Albanes, `arXiv:2612.29742v1` (December 2026), Remark 6.7 (whether canonical automorphism-equivariant or orbit-magnitude-invariant skew-symmetric weighted matrices can recover the matching-polynomial determinant on even cycles and edge-flippable graphs, and what holds when canonicity is dropped).
- **Classification**: Open Problem (Complete Unconditional Disproof of Canonical Equivariant & Even-Cycle Orbit-Magnitude-Invariant Determinantal Realizations Across All `C_{2m}` (`m >= 2`) + Certified Single-Flippable-Edge Counterexample on the 4-Vertex Paw Graph + Complete Forward Spectral-Block Realization — Independent Clean-Room Audit + End-to-End Pure-Init Lean 4.34.1 Machine Verification).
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

- `MiraAlbanesRem67_Lean4.tar.gz` (37,032 B, SHA-256 `26463cdaf6c3496ae76d1b15afdd736121e7b4227449a7e66a37c0f29ece53bb`) — Self-contained pure-Init Lean 4.34.1 verification archive (`tar -xzf MiraAlbanesRem67_Lean4.tar.gz` then `python -B -S tools/Accept.py`).
- `verify_mira_albanes_rem67_lean4.py` (8,412 B, SHA-256 `36cd16e6d56e91b843d7c6d6f17ed126536a77f59bc9e6694a9c048e3cf72511`) — Zero-float deterministic Python 3.9+ standalone verifier matching the archive's `tools/Verify.py` (paw automorphisms, `C_4`/`C_6` exact signs, odd derivatives `n = 1..101`, 9 production kernels with `18/18` `CheckError`-killed source mutations; `python -B -S verify_mira_albanes_rem67_lean4.py`).
- `verify_mira_albanes_rem67_cold_audit.py` (14,068 B, SHA-256 `8f246f9ba3a85cb0dd6c7ac48298cd48f739d3ecca7e463d51ef44459e78d0ec`) — Independent clean-room Python 3.9+ audit verifier covering all `33,867` simple graphs on `n <= 6`, `Q_3`, and algebraic checks (`python -B -S verify_mira_albanes_rem67_cold_audit.py`).

## Native Windows Verification Receipt

- `python -B -S tools/Accept.py` (`PYTHONUTF8=0`, `LEAN_NUM_THREADS=1`, Lean `v4.34.1`, Windows Python 3.9): `55.30s rc=0 stderr=""`, stdout `242 B` (SHA-256 `90d82e48516405d4`), `PRE/POST SHA256SUMS 32/32 bad=0`, `24/24` `leanchecker` kernel replay, `736` owned constants (`forbidden=0`), `2/2` private-axiom canaries, `49/49` physical Lean mutations rejected, external read-only consumer passed, false global contract `rc=1`, sentinel `MIRA_ALBANES_REM67_VERIFIED`.
- `verify_mira_albanes_rem67_lean4.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `237 B` stdout (SHA-256 `96684e635b40d826`), `rc=0`, `stderr=""`.
- `verify_mira_albanes_rem67_cold_audit.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `623 B` stdout (SHA-256 `f0737f8d5ab846b5`), `rc=0`, `stderr=""`.

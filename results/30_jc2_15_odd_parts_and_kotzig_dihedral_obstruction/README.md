# JC2 Two-Parameter Fifteen Odd-Part Mod-16 Clock & Kotzig P1F Dihedral Symmetry Exclusion and Local Exchange Barriers

- **Target Problems**: Two-Dimensional Jacobian Conjecture (GGV Zero-Low-Block Slice B = 0, Fifteen Odd Parts `m * 2^e` & Dyadic `r = 1` Slit); Kotzig Perfect 1-Factorization (P1F) Conjecture (Dihedral Symmetry Exclusion on `K_66, K_70` & Local Exchange Drop Barriers)
- **Audit Classification**: PARTIAL_OVERLAP (prior external Kotzig P1F `4 | 2n` symmetry-obstruction Lean 4 suite `whyself/kotzig-pof-theory-and-solvers` v1.0.0..v2.1.0 at -149,914..-39,864 s and community `2n <= 86` constructions `Nickel-Angel/Kotzig-K66` at -105,255 s and `LiRunGuo/k76-p1f` at -64,563 s; our `2n == 2 mod 4` `K_66/K_70` dihedral rotation `>= 3` exclusion, `1802/2346` local exchange barriers, and 15-odd-part JC2 clock are net-new)
- **Formal Verification**: Independent zero-float zero-Div deterministic Python 3.9+ verifiers
- **Initial Commit Timestamp (UTC)**: 2026-12-22T10:26:15Z (1797935175)

## Summary

1. **Two-Dimensional Jacobian Conjecture (GGV Zero-Low-Block Slice B = 0)**: Establishes the sparse mod-16 full clock across **fifteen explicit odd parts** `q = m * 2^e` for `e >= 4` -- namely **`m in {3, 5, 7, 9, 11, 13, 15, 17, 21, 23, 27, 29, 33, 39, 45}`** (with `m in {3, 9, 13}` closed for all `e >= 2`, `q = 13 * 2^e` closed on the critical line `d = 2q` for all `e >= 2`, and the dyadic `r = 1` shallow slit closed for `q = 2^e`, complementing `results/26_*` `r > 1`; note that at `q = 22` the script records `bound 4234/branch, NOT a unit certificate`, later closed in `results/40_*` at `+14,709 s`).
2. **Kotzig Perfect 1-Factorization Structural Obstructions (`K_66` and `K_70`)**:
   - **Corrected External Priority Attribution (`2n <= 86`)**: Complete P1F constructions for all even orders `2n <= 86` were resolved externally prior to this commit -- specifically `whyself/kotzig-pof-theory-and-solvers` (Hanyuan Wang, v1.0.0 `2026-12-20T16:47:41Z`, `delta_sec = -149,914 s`, Zenodo DOI `10.5281/zenodo.25457703`; `4 | 2n` reflection parity `max_grp <= 2` commit `a035724d` at `-90,198 s`; v2.1.0 `3164c0e4` at `-39,864 s`, which provides 4,500 lines of zero-Mathlib Lean 4.37.1 structure/obstruction theory while explicitly disclaiming complete P1Fs for `K_76, K_88, K_96, K_100`), community solver constructions for `K_66, K_70, K_78` credited by `whyself` (including `Nickel-Angel/Kotzig-K66`, commit `4359b969b4`, `2026-12-21T05:12:00Z`, `delta_sec = -105,255 s`, certifying a `K_66` P1F in Lean 4.36.0 with `Aut = Q_32 x C_2`, `@zhengzangw`, and `@LiRunGuo`), and `LiRunGuo/k76-p1f` (commit `59ff5ae8fc`, `2026-12-21T16:30:12Z`, `delta_sec = -64,563 s`, certifying a cyclic `Aut = Z_75` P1F of `K_76`).
   - **Distinct Structural Obstructions Archived Here (`2n == 2 mod 4`)**: Makes NO construction claim for `2n <= 86` and proves strictly that no dihedral group of rotation order `>= 3` can act as an automorphism group of a P1F on `K_66` (admissible odd prime rotation profiles `{3, 5, 13}`, since `11^2 > 66` eliminates `p = 11` at `f = 0`) or `K_70` (admissible odd primes `{3, 5, 7, 17, 23}`), consistent with `Nickel-Angel/Kotzig-K66` having `Aut = Q_32 x C_2`, and certifies exact local exchange drop barriers (`>= 19` Hamiltonian pairs lost under any 2-color Kempe rearrangement; `>= 37` pairs lost under any two-star rewiring) around an embedded `1802 / 2346` `K_70` breakpoint (plus a `1705 / 2346` three-color non-Kempe witness).

## Primary & Secondary References

- O.-H. Keller, *Monatsh. Math. Phys.* 47:299-306 (1939), DOI: `10.1007/BF01695502`; J. A. Guccione, J. J. Guccione, and C. Valqui, *J. Algebra* 471:13-74 (2017), DOI: `10.1016/j.jalgebra.2016.08.039`, `arXiv:1401.1784`.
- A. Kotzig, "Hamilton graphs and Hamilton circuits," in *Theory of Graphs and its Applications (Proc. Sympos. Smolenice, 1963)*, Nakl. CSAV, Prague (1964), pp. 63-82.
- M. J. Gill and I. M. Wanless, "Perfect 1-factorisations of K_16," *Bull. Aust. Math. Soc.* 101(2):177-185 (2019/2020), DOI: `10.1017/s0004972719000856`.
- Y. Cheng and A. Sgueglia, "The perfect 1-factorisation conjecture holds asymptotically," `arXiv:2607.09459v1` (2026-07-10).
- H. Wang, `whyself/kotzig-pof-theory-and-solvers` v1.0.0..v2.1.0 (`10.5281/zenodo.25457703`); `Nickel-Angel/Kotzig-K66` (`4359b969b4`); `LiRunGuo/k76-p1f` (`59ff5ae8fc`).

## Scope and Honest Boundaries

Both scripts run deterministically with zero floating-point arithmetic and zero `ast.Div` (no standalone multi-topic clean-room file is duplicated inside `Dir 30`; further Kotzig Walecki/lift extensions follow in Dirs 44 and 46). The full 2D Jacobian Conjecture (after the July 2026 3D+ disproof) and the full Kotzig P1F Conjecture (smallest open even orders `K_88, K_96, K_100`) remain open.

## Verification Artifacts

- `verify_jc2_15_odd_parts_sparse_mod16.py` (21,349 B, SHA-256 `42ae8228ca8d70e3...`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_jc2_15_odd_parts_sparse_mod16.py`)
- `verify_kotzig_dihedral_exclusion_and_local_barriers.py` (15,452 B, SHA-256 `69d3a521842353a5...`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_kotzig_dihedral_exclusion_and_local_barriers.py`)

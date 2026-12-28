# Vizing Independence (Delta = 3 Tight Layer n >= 13q + 28) and Complex 3x3 Matrix Multiplication Border Rank (OpenProblemsInNLA AC-03) Smirnov-20 Degeneration Obstructions

- **Target Problem**: Vizing Independence Number Conjecture (Delta = 3, h = 3, Tight Layer n = 13q + 26); OpenProblemsInNLA AC-03 (Border Rank of the 3x3 Matrix Product)
- **Classification**: INTERNAL_OVERLAP (Incremental Vizing Layer Building on Dirs 15 and 20 and Superseded +11,425 s Later by Dir 36 n >= 13q + 32; AC-03 Builds on Dir 16 Context with Zero External Collision on Smirnov-20 Deletion Rigidity)
- **Formal Verification**: Zero-float deterministic Python 3.9+ exact integer/rational verifiers and clean-room audit (no Lean/Coq proof in this directory)
- **Initial Timestamp**: 2026-12-22T08:56:10Z (commit `16078415585a6ade289256fe34bf40f18bd2f205`)

## Summary

1. **Vizing Independence Number Conjecture (Delta = 3, Tight Layer n = 13q + 26)**: Eliminates the tight equality stratum `n = 13q + 26` (`h = 3, c = 0, u = 1`) across all orders via sleeve-parity and majority-color kernel reductions relative to the Brinkmann-Choudum-Grunewald-Steffen (2000) `7/13` baseline and Chen-Shan (2026) small-order 3-critical characterization, pushing hypothetical connected Delta = 3 edge-critical counterexamples with `alpha(G) > n/2` to `n >= 13q + 28` (`13 |I| <= 7n - 14`; odd `n >= 41`, even `n >= 54`).
2. **OpenProblemsInNLA AC-03 (Smirnov 20-Term Border-Rank Degeneration Rigidity)**: Relative to Smirnov's (2013, Table 6) 20-term Laurent border-rank decomposition of `<3, 3, 3>` (and acknowledging Conner-Harper-Landsberg 2023 for border rank `>= 17`, Jensen Kohlmeyer / `JenW1N` 2026-11-19 / 2026-12-12 on `Conjectures.io Math30Catalog.source18` for border rank `>= 18`, and Lovitz-Petrov's 2023 splitting theorem used in Theorem C), establishes exact DVR/Laurent structural obstructions (Theorems A-E): proves common dead-hyperplane saturation and `O(t^5)` / Segre `O(t^4)` rigidity across all `20` nineteen-ray deletions of Smirnov's 20-term scheme (Theorems A-B), and proves in Theorem E that an isolated two-branch shared-center simple-pole block with all three first-order differences nonzero cannot lift past `O(t^2)` error.
3. **Clean-Room Independent Audit**: Both components pass `verify_vizing_ac03_cleanroom_audit.py` with `0` critical/major defects and `28/28` live destructive source-mutation controls.

## Scope and Honest Boundaries

1. **Intra-Repository Vizing Progression (`INTERNAL_OVERLAP`)**: This directory sits inside an incremental intra-repo chain: `15_regular_ngon_nr01_quadratic_white_vizing` (2026-12-22T00:58:50Z, eliminating `n = 13q + 16`) -> `20_vizing_h3_and_tutte_3flow_shore13` (2026-12-22T04:39:33Z, isolating `3K_2` at `h = 3`) -> **this directory (`n >= 13q + 28`)** -> superseded `+11,425 s` later by `36_vizing_delta3_n_ge_13q32` (2026-12-22T12:06:35Z, `n >= 13q + 32`) and complemented by `41_vizing_delta3_n_ge_13q30_and_a_c_b2_closure` (2026-12-22T14:31:24Z, archiving the `n >= 13q + 30` five-census foundation plus Class A/C/B(`r = 2`) eliminations on `n = 13q + 32`).
2. **External AC-03 Context**: Sibling `16_independent_compact_reproof_3x3_border_rank18` documents the non-priority Lean 4 reproof of `JenW1N`'s `Conjectures.io source18` lower bound `>= 18` (note: `conjectures.io` is an external platform distinct from `ajt60gaibb/OpenProblemsInNLA`, whose `AC-03` entry records Conner-Harper-Landsberg's published `>= 17` bound). Related external work by Peiwei Wu and Qian Peng (2026-12-10, Zenodo `10.5281/zenodo.25036141`) studies rational-normal-curve general-position exclusions and odd-field symmetry obstructions for `<3, 3, 3>`, without analyzing Smirnov-20 ray deletions. Theorem E excludes higher-order lifting of a specific isolated low-order simple-pole collision block and does **not** prove complex `3x3` border rank `>= 19`.
3. **Minor CLI String Note**: Line 565 of `verify_ac03_border_rank19_structure.py` prints `verify_ac03_border_rank19.py` in its usage string; invoke `verify_ac03_border_rank19_structure.py`. Full Vizing Independence and exact determination of complex `3x3` border rank in `{18, 19, 20}` remain open.

## Verification Artifacts

- `verify_vizing_h3_n_ge_13q28.py` (`18,647` B, SHA-256 `aaf23d15ca20b44c4e62e103dd3fda91c842b6bcc779c525911669dee55da0c3`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_vizing_h3_n_ge_13q28.py`)
- `verify_ac03_border_rank19_structure.py` (`22,999` B, SHA-256 `9d8a23b44f5e02094acd05a2db9675b6c90397934e045a241dcfc436c947d992`) -- Zero-float deterministic Python 3.9+ exact rational verifier (`python3 -B -S verify_ac03_border_rank19_structure.py`)
- `verify_vizing_ac03_cleanroom_audit.py` (`78,407` B, SHA-256 `dfdb0a34f78e2de5ea7aad435c07e27f7e7af01c53afda44637ef9208cdfda36`) -- Zero-float deterministic Python 3.9+ clean-room verifier (`python3 -B -S verify_vizing_ac03_cleanroom_audit.py`)

## References

1. Vadim G. Vizing, *Some unsolved problems in graph theory*, Russian Mathematical Surveys 23(6) (1968), 125-141. https://doi.org/10.1070/rm1968v023n06abeh001252
2. Gunnar Brinkmann, Sheshayya A. Choudum, Stefan Grunewald, and Eckhard Steffen, *Bounds for the Independence Number of Critical Graphs*, Bulletin of the London Mathematical Society 32(2) (2000), 137-140. https://doi.org/10.1112/s0024609399006645
3. Lili Chen and Songling Shan, *A characterization of edge-chromatic 3-critical graphs*, arXiv:2606.27131v2 [math.CO] (v1 2026-06-25; v2 2026-10-30). https://arxiv.org/abs/2606.27131v2
4. Alexey V. Smirnov, *The bilinear complexity and practical algorithms for matrix multiplication*, Computational Mathematics and Mathematical Physics 53(12) (2013), 1781-1795 (Russian original: Zh. Vychisl. Mat. Mat. Fiz. 53(12), 1970-1984, Table 6 on pp. 1982-1983). https://doi.org/10.1134/s0965542513120129
5. Austin Conner, Alicia Harper, and Joseph M. Landsberg, *New lower bounds for matrix multiplication and the 3x3 determinant*, Forum of Mathematics, Pi 11:e17 (2023), arXiv:1911.07981. https://doi.org/10.1017/fmp.2023.14
6. Benjamin Lovitz and Fedor Petrov, *A generalization of Kruskal's theorem on tensor decomposition*, Forum of Mathematics, Sigma 11:e27 (2023), arXiv:2103.15633. https://doi.org/10.1017/fms.2023.20
7. OpenProblemsInNLA (`ajt60gaibb/OpenProblemsInNLA`), *AC-03 -- Border rank of the 3x3 matrix product* (last checked 2026-11-27). https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/main/arithmetic-and-complexity/AC-03/README.md
8. Peiwei Wu and Qian Peng, *General-Position Lower Bounds, Mixed-Cut Exclusions, and Odd-Field Symmetry Obstructions for 3x3 Matrix Multiplication*, Zenodo preprint (2026-12-10). https://doi.org/10.5281/zenodo.25036141

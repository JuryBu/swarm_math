# Erdos-Selfridge Problem #889: Conditional A(7,7,7) Parent Contraction 41,704 -> 39,264 (`--all-large`) and Common-3 Branch Height Bound Below 2^19

- **Target Problem**: Erdos-Selfridge Problem #889 (Conditional `A(7,7,7)` Smooth-Base Residual Parent Contraction and Common-3 Height Bound)
- **Classification**: Conditional Frontier Advance (Clean-Room Audited via Sibling Dir 40)
- **External Priority Status**: INTERNAL_OVERLAP (Zero external preemption of `A(7,7,7)` `41,704 -> 39,264`; upstream `47,328 -> 41,704` narrative archived out-of-order `+4,934 s` later in sibling `Dir 45`)
- **Initial Commit Timestamp**: 2026-12-22T14:31:24Z (commit `6fb70c3d31e50c17682e6a8d61a5e01f502e992c`)

## Summary

Starting from the embedded `47,328`-row `A(7,7,7)` table of directory 35 filtered to the `41,704` surviving `k in {4, 5}` parent cells, establishes four exact factor-column obstructions removing `112 + 312 + 1,864 + 152 = 2,440` parents (`41,704 -> 39,264`, digest `68281d12011c6e2c...` under `--all-large`), and compresses the `5,628`-row `common-3` subset (`all(x % 3 == 1 for x in r[:3])`, `5,628 - 24 = 5,604` surviving small cuts) to height bound `(3*(1381463 + 14) + 7) // 8 = 518,054 < 2^19 = 524,288`. Companion clean-room audit is archived in `results/40_jc2_all_even_endpoints_and_all_integer_double_line_closure/verify_jc2_vizing_erdos889_cleanroom_audit.py`.

## Chronology, CLI Flags, and Honest Boundaries

- **Required `--all-large` Flag for `39,264` Replay**: Default invocation without CLI flags verifies the `518,054 < 2^19` `common-3` height bound and the two small cuts (`d = 800` removing `112` and `d = 6750` removing `312`, printing `portable-only remaining upper bound 41280 common3 5604`). Pass `--all-large` to execute `large_check` across the two large cuts (`d = 122880` removing `1,864` and `d = 174960` removing `152`) and certify the full `41,704 - 2,440 = 39,264` contraction.
- **Intra-Repo Lineage & Conditional Scope**: Although sibling `results/45_*` (`+4,934 s`) was committed later to document the `47,328 -> 41,704` transition, `verify_erdos889_39264_parents_and_common3_2p19.py` is self-contained because it embeds all `47,328` rows and filters `k in {4, 5}` directly at line 27640 (subsequent `common-3` zeroing `39,264 -> 34,028` and `-> 34,010` follow in `results/48_*` and `results/49_*`). All results remain conditional on the inherited `A(7,7,7)` 40-start smooth-base framework of directories 32, 35, and 37; the global Erdos-Selfridge #889 conjecture remains open.

## Verification Artifacts

- `verify_erdos889_39264_parents_and_common3_2p19.py` (4,699,396 B, SHA-256 `0305aca155a66ff2...`) -- Zero-float Python 3.9+ verifier (`python -B -S verify_erdos889_39264_parents_and_common3_2p19.py --all-large`)

## References

1. P. Erdos and J. L. Selfridge, "Some problems on the prime factors of consecutive integers," *Illinois Journal of Mathematics* 11 (1967), 428-430, DOI: `10.1215/ijm/1256054564`.
2. P. Erdos and J. L. Selfridge, "Some problems on the prime factors of consecutive integers II," in *Proc. Washington State Univ. Conf. Number Theory (Pullman, Wash., 1971)*, Dept. Math., Washington State Univ., 1971, pp. 13-21 (ErdosProblems.com #889, OEIS `A401013`, `A401014`).
3. R. B. Eggleton and J. L. Selfridge, "Consecutive integers with no large prime factors," *Journal of the Australian Mathematical Society (Series A)* 22 (1976), no. 1, 1-11, DOI: `10.1017/s1446788700013318`.
4. P. Erdos, "Problems and results on consecutive integers and prime factors of binomial coefficients," *Rocky Mountain Journal of Mathematics* 15 (1985), no. 2, 353-364, DOI: `10.1216/rmj-1985-15-2-353`.
5. H. Chen (`10.5281/zenodo.22980220`, 2026-09-26), `lefttosolve2/open-math-agents#117868` & `#290994` (2026-11-29 / 2026-12-14), Y. Yu (`10.5281/zenodo.24702076`, 2026-12-01; `10.5281/zenodo.24739113`, 2026-12-02), C. M. Hong (`10.5281/zenodo.25475970` / `hexagon:2612.05319v1`, 2026-12-21), and postdated V. Zhu (`vzhu08/math-results`, `IIS-C-7163`, `2026-12-27T11:35:34Z`) & A. Henriksson (`10.5281/zenodo.25685753`, `2026-12-27T11:53:03Z`).

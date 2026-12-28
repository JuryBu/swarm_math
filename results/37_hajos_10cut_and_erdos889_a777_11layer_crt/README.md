# Hajos Cycle Decomposition (All-Order Odd-Clique 10-Cut Closure and Euler Skeleton Blowup) and Erdos-Selfridge Problem #889 (A(7,7,7) 11-Layer Conditional CRT and Bang-Zsigmondy 4-Vote Bridge)

- **Target Problems**: Hajos Cycle Decomposition Conjecture (All-Order Odd-Clique 10-Cut Joins and Even-Clique Multi-Skeletons); Erdos-Selfridge Problem #889 (A(7,7,7) 11-Layer Conditional CRT Certificate)
- **Classification**: Partial Frontier Advances (Conditional on Intra-Repo Dir 32/35 Framework for #889; Clean-Room Audited)
- **External Priority Status**: PARTIAL_OVERLAP (No external preemption of Hajos 10-cut or A(7,7,7) 11-layer CRT; prior analytic/interval and special-case partial results on Erdos #889 cited below)
- **Initial Commit Timestamp**: 2026-12-22T12:20:45Z (commit `c2854af697fff48b6428ff01bce566eb9bb8706a`)

## Summary

1. **Hajos Cycle Decomposition Conjecture (10-Cut Odd-Clique Joins and Even-Clique Skeletons)**: Closes all odd-clique 10-cut linear-forest joins across all 49 ordered forest pairs (`177,811,200` labeled interface maps) and all accommodating odd clique orders via fold-free Walecki `{0..6}` window libraries, pigeonhole margin `|L_3| + |R_2| = 540 + 626 = 1,166 > 945 = 9!!`, and explicit `(3,3)` common-matching witnesses across all `420 + 108 + 108 = 636` physical bad interfaces (saving at least one cycle). Establishes Theorem B (even-clique Euler multi-skeleton blowup saving `t - 2` cycles below the even-order Hajos budget when outer half-edges occupy distinct endpoints) together with one-shore and subdivided-star caps.
2. **Erdos-Selfridge Problem #889 (Conditional A(7,7,7) 11-Layer CRT and Odd-l Bang-Zsigmondy Bridge)**: Certifies the conditional 11-layer Chinese Remainder Theorem table modulo `840 * prod_{q in Q} q` (`Q = {2,3,5,7,11,13,17,19,23,29,31}`) across all `47,328` surviving `A(7,7,7)` parent cells inherited from directory 35 (exact unsigned sum `10,265,558,234,935,821,805,652,288,256,854,240`), proves an unconditional odd-exponent `l >= 5` Bang-Zsigmondy 4-vote bridge via `Phi_4(Y)`, `Phi_12(Y)`, and primitive prime divisors of `Y^(4l) - 1` and `Y^(12l) - 1`, and certifies the 150-prime short-column slab (`1,088` pairs, `709` low roots below `2^134`).

## Scope, Intra-Repo Lineage, and Hygiene Notes

- **Conditional Scope**: The Erdos #889 11-layer CRT certificate is conditional on the inherited 40-start residue framework (`log_2(w) < 2^100`) from `results/32_erdos889_three_branch_closure_and_a777_supports` and the `47,328`-parent table from `results/35_jc2_all_q_2mod4_and_erdos889_47328_parents` (`-850 s`), and feeds `results/42_*`, `results/45_*`, `results/48_*`, and `results/49_*`. The Hajos 10-cut result extends `results/28_jc2_general_m2e_and_hajos_8cut` (`-6,870 s`) and feeds `results/38_*` (12-cut) and `results/46_*` (14-cut). Both general conjectures remain open.
- **Companion Audit & Runtime**: `verify_hajos10cut_erdos889_a777_cleanroom_audit.py` also audits a companion Kotzig P1F target referencing Yangyang Cheng and Amedeo Sgueglia (`arXiv:2607.09459v1`, Proposition 2.1); full 47,328-parent replay requires ~5.5 minutes and ~2.5 GiB RAM. `engine_hajos_10cut_bags.py` runs in pure stdlib by default (optional `numpy`/`numba` and `pysat` branches are unused on the stdlib path), and `verify_hajos_odd_clique_10cut_and_euler_skeleton.py` uses `Path /` at line 11 (`0` floating-point operations).
- **External Context**: Prior partial results on Erdos #889 address distinct regimes (`v_1(n) = 1` finiteness in `lefttosolve2/open-math-agents#117868` and `KitaKen1/erdos-889-capital-v1-finite`, effective exceptional-set finiteness in Haoyu Chen `10.5281/zenodo.22980220`, interval/Poisson prime estimates in Yi Yu `10.5281/zenodo.24702076` and `10.5281/zenodo.24739113`, and shifted block maxima in C. M. Hong `10.5281/zenodo.25475970` / `hexagon:2612.05319v1`). Postdated partial results include `lean4human/L4H-20261222-162535-D47F-HajosBoundForCycleDecompositionsOfEulerianGraphs` (`+14,719 s`) and Vincent Zhu `vzhu08/math-results` (`IIS-C-7163`, `+429,289 s`).

## Verification Artifacts

- `verify_hajos_odd_clique_10cut_and_euler_skeleton.py` (20,176 B, SHA-256 `d17326f3c8ab3394...`) -- Zero-float Python 3.9+ verifier (`python -B -S verify_hajos_odd_clique_10cut_and_euler_skeleton.py`)
- `engine_hajos_10cut_bags.py` (14,679 B, SHA-256 `6cb04b99bbe8b32e...`) -- Companion 10-cut matching engine (`python -B -S engine_hajos_10cut_bags.py --smoke`)
- `verify_erdos889_a777_11layer_crt_and_zsigmondy.py` (288,522 B, SHA-256 `e243fdb2798b7525...`) -- Zero-float Python 3.9+ CRT & Zsigmondy verifier (`python -B -S verify_erdos889_a777_11layer_crt_and_zsigmondy.py`)
- `verify_hajos10cut_erdos889_a777_cleanroom_audit.py` (74,807 B, SHA-256 `f0fde424377f1de7...`) -- Clean-room independent audit (`python -B -S verify_hajos10cut_erdos889_a777_cleanroom_audit.py`)

## References

1. L. Lovasz, "On covering of graphs," in *Theory of Graphs (Proc. Colloq., Tihany, 1966)*, Academic Press, New York, 1968, pp. 231-236 (attributing the Eulerian cycle decomposition conjecture `<= floor((n-1)/2)` to G. Hajos).
2. E. Lucas, *Recreations Mathematiques*, Vol. II, Gauthier-Villars, Paris, 1892 (Walecki's Hamilton-cycle decomposition of odd complete graphs).
3. N. Dean and M. Kouider, "Gallai's conjecture for disconnected graphs," *Discrete Mathematics* 213 (2000), 43-54, DOI: `10.1016/s0012-365x(99)00167-3`.
4. G. Fan and B. Xu, "Hajos' conjecture and projective graphs," *Discrete Mathematics* 252 (2002), 75-88, DOI: `10.1016/s0012-365x(01)00290-4`.
5. P. Erdos and J. L. Selfridge, "Some problems on the prime factors of consecutive integers," *Illinois Journal of Mathematics* 11 (1967), 428-430, DOI: `10.1215/ijm/1256054564` (see also *Proc. Washington State Univ. Conf. Number Theory*, 1971, pp. 13-21; ErdosProblems.com #889, OEIS `A401013`, `A401014`).
6. A. S. Bang, "Taltheoretiske Undersogelser," *Tidsskrift for Mathematik* (5) 4 (1886), 70-80; K. Zsigmondy, "Zur Theorie der Potenzreste," *Monatshefte fur Mathematik und Physik* 3 (1892), 265-284, DOI: `10.1007/bf01692444`.
7. Y. Cheng and A. Sgueglia, "The perfect 1-factorisation conjecture holds asymptotically," `arXiv:2607.09459v1` (2026-07-10), Proposition 2.1.
8. H. Chen (`10.5281/zenodo.22980220`, 2026-09-26), Y. Yu (`10.5281/zenodo.24702076`, 2026-12-01; `10.5281/zenodo.24739113`, 2026-12-02), and C. M. Hong (`10.5281/zenodo.25475970` / `hexagon:2612.05319v1`, 2026-12-21) -- prior external partial results on Erdos #889.

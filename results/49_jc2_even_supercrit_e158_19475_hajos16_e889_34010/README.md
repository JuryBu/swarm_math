# Quadruple Verified Advances: JC2 All-Even Supercritical Closure, Erdos #158 < 1.9475, Hajos 16-Cut Closure, and Erdos #889 Frozen Reduction (34,010, T < 2^90)

- **Target Problem**: 2D Jacobian Conjecture (d = 2q + 1); Erdos #158; Hajos Cycle Decomposition (16-Cut); Erdos #889
- **Classification**: Open Problem Advances (Four Independent Results + Quadruple Clean-Room Audit with 0 Critical/Major Defects)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) JC2 Supercritical d = 2q + 1: Unconditionally closes ALL even q >= 2 at arbitrary depth via negative-slope two-cell non-divisibility, pushes all odd q >= 3 to r > 2, lowers linear/quadratic low-block 2-adic bans to min v_2(b_i) >= 1, and proves characteristic-zero dual-root full column rank for q = 15, 16, 17 (10,020 / 21,872 / 32,111 cols); (2) Erdos #158 (B_2[2]): Breaks the single-radius relaxation barrier via same-angle dual-Laplace near-equality stability to prove unconditional liminf A(X)/sqrt(X) < sqrt(560/(47*pi)) = 1.94746718 (plus exact 47-element L = 883 witness and 16-core L = 730 exact prefix census over 7.669 billion states); (3) Hajos 16-Cut: Exact 36-row monochromatic DP table (2,611,379,070 bad simple interfaces), Walecki m = 2v zero-wrap stabilization closing all 123/123 nontrivial pairs across 18 libraries (16-core verified in 66.80s), all-672/672 (and h = 4 39,744/39,744) genuine cross-wire reflection folding, and +1 odd-excess block-merge theorem; (4) Erdos #889: First net reduction on the frozen 34,028 parent table by closing 18 full parents (3,808 infinite sublattices) to 34,010 cells and lowering the height box to T < 1.227e27 < 2^90 (independently replicated across all 9,190,904 primes p <= 341,718,750 in 46.35s C++17 inside the clean-room audit).

## Scope and Honest Boundaries

All four components passed independent clean-room verification with 0 critical/major defects. Erdos #889 reductions apply inside the 40-consecutive-start frozen 4-center model (threshold p > max(0, d - 10)); all four parent open conjectures remain open.

### Scope Clarifications and Prior-Work Attribution

- **JC2 Oriented Quadratic-Cover Branch**: Component (1) applies to the Valqui-Guccione-Guccione oriented quadratic-cover specialization `[P, Q]_{x,s} = s*x^4 - b*x^2 - 1` (`Q = s*(x - U)^2 + C(s)`, `(mu_0, mu_1, mu_2, mu_3) = (-1, 0, -b, 0)`), extending low-degree exclusions of Valqui, Guccione, and Guccione (2017) (`q in {2, 3}`); see also Christopher Albert (`https://github.com/itpplasma/jc2`, commits through 2026-12-12) and sibling directory 366.
- **Erdos #158 Constant Rounding, Prior Framework, and Same-Commit Supersession**: Exact Machin interval arithmetic gives `sqrt(560 / (47 * pi)) = 1.94746718358... < 1.94746719 < 1.9475`. This bound is immediately superseded in the same commit (`bb1775ea`, 2026-12-22) by directory 50 (`liminf A(X)/sqrt(X) < 1.93136525`). The finite prefix/band framework builds on problem context from Erdos, Sarkozy, and Sos (1994), Cilleruelo, Ruzsa, and Vinuesa (2010), and informal notes by Cinna Davis (`https://github.com/1337isnot1337/solved-conjectures/tree/main/results/erdos-158-two-representations`, 2026-12-12 / Lean update 2026-12-22); see also empirical greedy computations by Zeraoulia Rafik (`10.5281/zenodo.18452184`, 2026-02-01).
- **Hajos 16-Cut Structured Join Model**: Component (3) operates on the odd-clique forest-deletion join model rather than arbitrary simple Eulerian graphs; compare the general weighted multigraph routed even-cut splicing criterion in `https://github.com/1337isnot1337/solved-conjectures/tree/main/results/hajos-cycle-decomposition` (2026-12-14).
- **Erdos #889 Subsequent Work**: Component (4) reduces the frozen 40-start 4-center table from 34,028 to 34,010 cells; see subsequent independent work on `v_1(n) <= 1` by Vincent Zhu (`https://github.com/vzhu08/math-results/tree/main/results/erdos-889`, 2026-12-27).

## Verification Artifacts

- `parents_34028_frozen.txt` (616,510 B, SHA-256 `388af8b2471533b6...`) -- Exact machine-checked certificate / input data file
- `verify_jc2_all_even_supercritical_and_q15_17.py` (15,451 B, SHA-256 `fc577a965a06cd3c...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_all_even_supercritical_and_q15_17.py`)
- `verify_erdos158_dual_laplace_19475_and_L883.py` (21,880 B, SHA-256 `a7d609c261e3a773...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos158_dual_laplace_19475_and_L883.py`)
- `verify_hajos_16cut_36row_and_reflection_folding.py` (38,936 B, SHA-256 `9e8fdccad5ee4495...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_hajos_16cut_36row_and_reflection_folding.py`)
- `verify_erdos889_frozen_34010_and_height_lt_2p90.py` (17,321 B, SHA-256 `2e81fe1f5c58181a...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos889_frozen_34010_and_height_lt_2p90.py`)
- `verify_quadruple_jc2_e158_hajos16_e889_cleanroom_audit.py` (61,214 B, SHA-256 `0e9438cb30749bd0...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_quadruple_jc2_e158_hajos16_e889_cleanroom_audit.py`)

## References

1. Hyman Bass, Edwin H. Connell, and David Wright, *The Jacobian conjecture: Reduction of degree and formal expansion of the inverse*, Bulletin of the American Mathematical Society 7(2) (1982), 287-330. DOI: `10.1090/s0273-0979-1982-15032-7`
2. Christian Valqui, Jorge A. Guccione, and Juan J. Guccione, *On the shape of possible counterexamples to the Jacobian Conjecture*, Journal of Algebra 471 (2017), 13-74. DOI: `10.1016/j.jalgebra.2016.08.039`
3. Jorge A. Guccione, Juan J. Guccione, Rodrigo Horruitiner, and Christian Valqui, *Some algorithms related to the Jacobian Conjecture*, Pro Mathematica 33(66) (2026), 58-110. DOI: `10.18800/promathematica.202501.003`
4. P. Erdos, A. Sarkozy, and T. Sos, *On Sum Sets of Sidon Sets, I*, Journal of Number Theory 47(3) (1994), 329-347. DOI: `10.1006/jnth.1994.1040`
5. Javier Cilleruelo, Imre Z. Ruzsa, and Carlos Vinuesa, *Generalized Sidon sets*, Advances in Mathematics 225(5) (2010), 2786-2807. DOI: `10.1016/j.aim.2010.05.010`
6. Gang Yu, *An upper bound for B_2[g] sets*, Journal of Number Theory 122(1) (2007), 211-220. DOI: `10.1016/j.jnt.2006.04.008`
7. Genghua Fan and Baogang Xu, *Hajos' conjecture and projective graphs*, Discrete Mathematics 252(1-3) (2002), 91-101. DOI: `10.1016/s0012-365x(01)00290-4`
8. Nathaniel Dean and Mekkia Kouider, *Gallai's conjecture for disconnected graphs*, Discrete Mathematics 213(1-3) (2000), 43-54. DOI: `10.1016/s0012-365x(99)00167-3`
9. P. Erdos and J. L. Selfridge, *Some problems on the prime factors of consecutive integers*, Illinois Journal of Mathematics 11(3) (1967), 428-430. DOI: `10.1215/ijm/1256054564`

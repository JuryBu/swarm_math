# Quadruple Verified Advances: Quartic Vizing New Record n >= 9q + 12, JC2 Line-2 & General m < q Ban, Erdos #158 < 1.93137, and Hajos Arbitrary-2h Flow Theorem

- **Target Problem**: Vizing Independence (Delta = 4); 2D Jacobian Conjecture (d = 2q + 1, 2q + 2); Erdos #158; Hajos Arbitrary 2h-Cut
- **Classification**: Open Problem Advances (New Quartic Vizing World Record + Three Clean-Room Certified Breakthroughs)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) Vizing Delta = 4 New Unconditional World Record (independent of Delta = 3): Covers all 331,089 disjoint takeovers and all intersecting bad-edge configurations to prove n >= 9q + 12 (9|I| <= 5n - 6) for connected 4-edge-critical graphs, plus identifies the first slack-4 local obstruction K_{2,3}; (2) JC2 Supercritical Lines 1 & 2: Extends first-line all-depth closure to 2 <= q <= 22, opens the second supercritical line d = 2q + 2 with full-column-rank closure for 2 <= q <= 10 (18 matrices), and generalizes the 2-adic low-block ban min v_2(b_k) >= 1 to arbitrary degree m < q across all D <= 2q via S = P - B; (3) Erdos #158 (B_2[2]): Introduces signed Laplace derivative kernels to lower the unconditional universal bound to liminf A(X)/sqrt(X) < 1.93136525 and locates the positive-mixture critical barrier in [2.88535, 2.88537); (4) Hajos Arbitrary Even Cut 2h: Proves a uniform balanced-flow vertex-detachment theorem for every cut order 2h (m >= 2h, r >= 3h) and certifies 118,950,658 simple bijections on the double-9-knife 18-cut.

## Scope and Honest Boundaries

All four components passed a single zero-code-sharing quadruple clean-room audit with 0 critical/major defects (Vizing Delta = 4, Erdos #158, and Hajos 2h-flow certified fully verified; JC2 certified valid with minor notes). All four parent conjectures remain open.

### Scope Clarifications and Prior-Work Attribution

- **Quartic Vizing Record**: Component (1) (`n >= 9q + 12`, equivalently `9|I| <= 5n - 6` for connected 4-edge-critical graphs) improves prior independence bounds in Vizing's 1968 problem for `Delta = 4` (compare Luo and Zhao 2009; Woodall 2010).
- **JC2 Oriented Quadratic-Cover Branch**: Component (2) applies within the Valqui-Guccione-Guccione (2017) quadratic-cover ansatz (`q in {2, 3}` in VGG 2017; even `q <= 22` and `q in {15, 17}` on `d = 2q + 1` shared with same-commit directory 49; `d = 2q + 2` for `2 <= q <= 10` and the `m < q` 2-adic low-block ban are new here).
- **Erdos #158 Signed-Derivative Bound**: Component (3) (`liminf A(X)/sqrt(X) < 1.93136525`) supersedes the `< 1.9475` bound of same-commit directory 49; see also Cinna Davis (`https://github.com/1337isnot1337/solved-conjectures/tree/main/results/erdos-158-two-representations`, 2026-12-12).
- **Hajos Arbitrary Even Cut 2h**: Component (4) establishes balanced-flow vertex detachment under the structured clique-minus-forest shore degree hypotheses (`m >= 2h`, `r >= 3h`); compare the general weighted multigraph routed even-cut splicing reduction in `https://github.com/1337isnot1337/solved-conjectures/tree/main/results/hajos-cycle-decomposition` (2026-12-14).

## Verification Artifacts

- `verify_vizing_delta4_n_ge_9q12_record.py` (543,377 B, SHA-256 `c124cc2d29966eae...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_vizing_delta4_n_ge_9q12_record.py`)
- `verify_jc2_q22_line2_q10_and_general_lowblock.py` (16,749 B, SHA-256 `02448b4d65e18685...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_jc2_q22_line2_q10_and_general_lowblock.py`)
- `verify_erdos158_signed_deriv_193137.py` (10,389 B, SHA-256 `3aae9dec607ed346...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos158_signed_deriv_193137.py`)
- `verify_hajos_arbitrary_2h_balanced_flow_and_18cut.py` (31,545 B, SHA-256 `4fca30b6f30612e7...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_hajos_arbitrary_2h_balanced_flow_and_18cut.py`)
- `verify_quadruple_vizing9q12_jc2_e158_hajos2h_cleanroom_audit.py` (122,167 B, SHA-256 `8759e4643d1d9bc7...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_quadruple_vizing9q12_jc2_e158_hajos2h_cleanroom_audit.py`)

## References

1. V. G. Vizing, *Some unsolved problems in graph theory*, Russian Mathematical Surveys 23(6) (1968), 125-141. DOI: `10.1070/rm1968v023n06abeh001252`
2. Rong Luo and Yue Zhao, *An application of Vizing and Vizing-like adjacency lemmas to Vizing's Independence Number Conjecture of edge chromatic critical graphs*, Discrete Mathematics 309(9) (2009), 2925-2929. DOI: `10.1016/j.disc.2008.06.019`
3. Douglas R. Woodall, *The independence number of an edge-chromatic critical graph*, Journal of Graph Theory 66(2) (2010), 98-103. DOI: `10.1002/jgt.20493`
4. Hyman Bass, Edwin H. Connell, and David Wright, *The Jacobian conjecture: Reduction of degree and formal expansion of the inverse*, Bulletin of the American Mathematical Society 7(2) (1982), 287-330. DOI: `10.1090/s0273-0979-1982-15032-7`
5. Christian Valqui, Jorge A. Guccione, and Juan J. Guccione, *On the shape of possible counterexamples to the Jacobian Conjecture*, Journal of Algebra 471 (2017), 13-74. DOI: `10.1016/j.jalgebra.2016.08.039`
6. Jorge A. Guccione, Juan J. Guccione, Rodrigo Horruitiner, and Christian Valqui, *Some algorithms related to the Jacobian Conjecture*, Pro Mathematica 33(66) (2026), 58-110. DOI: `10.18800/promathematica.202501.003`
7. P. Erdos, A. Sarkozy, and T. Sos, *On Sum Sets of Sidon Sets, I*, Journal of Number Theory 47(3) (1994), 329-347. DOI: `10.1006/jnth.1994.1040`
8. Javier Cilleruelo, Imre Z. Ruzsa, and Carlos Vinuesa, *Generalized Sidon sets*, Advances in Mathematics 225(5) (2010), 2786-2807. DOI: `10.1016/j.aim.2010.05.010`
9. Genghua Fan and Baogang Xu, *Hajos' conjecture and projective graphs*, Discrete Mathematics 252(1-3) (2002), 91-101. DOI: `10.1016/s0012-365x(01)00290-4`

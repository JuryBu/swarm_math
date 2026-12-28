# JC2 Critical Infinite Families (5*2^e & 7*2^e) and Hajos Cycle Decomposition (Odd-Clique 6-Cut, Order >= 15 8-Cut, and Constructive Matching-Cut Closure)

- **Target Problems**: Two-Dimensional Jacobian Conjecture (GGV Zero-Low-Block Slice B = 0, 5*2^e & 7*2^e Families); Hajos Cycle Decomposition Conjecture (Odd-Clique 6-Cut, 8-Cut, and Matching-Forest Joins)
- **Audit Classification**: PARTIAL_OVERLAP (prior minimum-counterexample global-min-cut distinct-endpoint reduction in `1337isnot1337/solved-conjectures` PR #2230 at -700,225 s overlaps the `2k <= lambda(G)` matching-shore subcase; constructive Walecki joins, repeated-endpoint 6/8-cuts, and JC2 `5*2^e, 7*2^e` families are net-new and lead `lean4human/L4H-...-D47F` at +22,654 s)
- **Formal Verification**: Independent zero-float deterministic Python 3.9+ verifiers & clean-room independent audit
- **Initial Commit Timestamp (UTC)**: 2026-12-22T10:26:15Z (1797935175)

## Summary

1. **Two-Dimensional Jacobian Conjecture (GGV Zero-Low-Block Slice B = 0)**: Eliminates two critical-line (`d = 2q`) infinite families -- specifically **`q = 5 * 2^e` and `q = 7 * 2^e`** via exact adjacent-row cancellation and second-top collision -- together with all **`q = 7 * 2^e`** even endpoints (`d = 2q - 1`), `q = 3 * 2^e` (`e = 2..9`), and pivot/one-branch bounds at `q = 22, 26, 28, 30` (67/67 production mutations killed).
2. **Hajos Cycle Decomposition Conjecture**: Gives explicit constructive Walecki-based cycle decompositions proving that joining two disjoint odd cliques `K_{n_1}, K_{n_2}` by deleting equal-size linear forests `F_1, F_2` of `k` edges and cross-linking the `2k` half-edges into any simple graph satisfies the strengthened Hajos-Dean cycle bound `floor((|V| - 1) / 2)`:
   - for all **6-cuts** (`k = 3`, any odd cliques accommodating the deleted linear forests, including repeated cut endpoints on both shores);
   - for all **8-cuts** (`k = 4`) whenever **both odd cliques have order `min(n_1, n_2) >= 15`** (verified across `K_15` Walecki tours and `576` exact edge covers on `K_21/K_23`; odd cliques of order `9, 11, 13` are outside this `>= 15` theorem); and
   - constructively for **arbitrary-size `2k`-cuts** whenever at least one deleted forest is a matching (`a_X = 0` repeated endpoints on that shore, valid without assuming `2k <= lambda(G)` or a minimum-weight counterexample).
3. **External Priority Disclosure on Even-Cut Routing**: Cinna Davis (`1337isnot1337/solved-conjectures` PR `#2230`, commit `04793494bdc6`, 2026-12-14T07:55:50Z, `delta_sec = -700,225 s`, `results/hajos-cycle-decomposition/PROOF.md`) previously proved in a minimum-weight counterexample that any nontrivial global minimum even cut (`2k = lambda(G)`) with all `X` endpoints distinct (`a_X = 0`) is reducible even when `Y` has repeated endpoints (and reduced next-to-minimum cuts with `a_X <= 1` and distinct `Y` endpoints). That covers minimum-counterexample reducibility of the matching-forest subcase once `n_1, n_2` are large enough that `2k <= lambda(G)`, whereas our direct constructive Walecki decomposition and arbitrary linear-forest 6-cut / `>= 15` 8-cut closures with repeated endpoints (`a_X, a_Y >= 2` on both shores) are distinct.

## Primary & Secondary References

- O.-H. Keller, *Monatsh. Math. Phys.* 47:299-306 (1939), DOI: `10.1007/BF01695502`; J. A. Guccione, J. J. Guccione, and C. Valqui, *J. Algebra* 471:13-74 (2017), DOI: `10.1016/j.jalgebra.2016.08.039`, `arXiv:1401.1784`; *Quaestiones Mathematicae* (2026), DOI: `10.2989/16073606.2026.2701437`.
- L. Lovasz, "On covering of graphs," in *Theory of Graphs (Proc. Colloq., Tihany, 1966)*, Academic Press (1968), pp. 231-236 (attributing Hajos's cycle conjecture).
- N. Dean, *J. Graph Theory* 10(3):299-308 (1986), DOI: `10.1002/jgt.3190100307`; K. Seyffarth, *Discrete Math.* 101:291-306 (1992), DOI: `10.1016/0012-365x(92)90610-r`; G. Fan and B. Xu, *Discrete Math.* 252:91-101 (2002), DOI: `10.1016/S0012-365X(01)00290-4`; E. Fuchs, L. Gellert, and I. Heinrich, `arXiv:1705.07066`.
- Cinna Davis, `1337isnot1337/solved-conjectures` PR `#2230` (`04793494bdc6`, 2026-12-14T07:55:50Z, `results/hajos-cycle-decomposition/PROOF.md`).

## Scope and Honest Boundaries

All four scripts run deterministically with zero IEEE-754 floating-point arithmetic (`fractions.Fraction` exact division is used in the two JC2 scripts; `engine_hajos_8cut_bags.py` supports `--smoke`). `7 * 2^e` (`e >= 4`) is shared simultaneously (`0 s`) with `results/30_*` and later subsumed on B = 0 by `results/40_*` (`+14,709 s`); higher Hajos cuts (10/12/14/16-cuts) follow in Dirs 37, 38, 46, 49, and 50. The full 2D Jacobian Conjecture and the unrestricted Hajos Conjecture remain open.

## Verification Artifacts

- `verify_jc2_general_m2e_and_7twopow.py` (25,323 B, SHA-256 `b4de0a8f3ae5e66e...`) -- Zero-float exact-rational Python 3.9+ verifier (`python3 -B -S verify_jc2_general_m2e_and_7twopow.py`)
- `verify_hajos_odd_clique_6cut_8cut.py` (23,043 B, SHA-256 `1832604e764aef55...`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_hajos_odd_clique_6cut_8cut.py`, 77/77 mutations)
- `engine_hajos_8cut_bags.py` (23,732 B, SHA-256 `f3b78f7677c762fb...`) -- Zero-float deterministic Python 3.9+ engine (`python3 -B -S engine_hajos_8cut_bags.py --smoke`)
- `verify_jc2_hajos_cleanroom_audit.py` (91,906 B, SHA-256 `7d6ea6700c850203...`) -- Zero-float exact-rational clean-room Python 3.9+ audit (`python3 -B -S verify_jc2_hajos_cleanroom_audit.py`, 37/37 mutations)

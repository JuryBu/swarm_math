# Port-Parity Eliminations for Vizing Independence (Delta = 3, h = 3) and Tutte 3-Flow Z_3-Connectivity of All Simple 13-Vertex and 15-Vertex 5-Cut Shores

- **Target Problem**: Vizing Independence Number Conjecture (Delta = 3, h = 3); Tutte 3-Flow Conjecture (13-Vertex and 15-Vertex 5-Cut Shores)
- **Classification**: PARTIAL_OVERLAP (Prior External Order-<=11 Shore Reduction by Fischetti 2026-12-07 and Bond-8..10 Paper by Wu-Peng 2026-12-12 Noted; Co-Commit Shore-15 Split with Intra-Repo Dir 21)
- **Formal Verification**: Zero-float deterministic Python 3.9+ finite verifiers and partial clean-room audit (no Lean/Coq proof)
- **Initial Timestamp**: 2026-12-22T04:39:33Z (commit `0e71fc660414d478b37c14ddcd3ce3026fe60f35`; all-simple 13/15-vertex shore verifiers added 2026-12-22T05:57:18Z in commit `8fcecb4142d8536074957323315264b025856a84`)

## Summary

1. **Vizing Independence Number Conjecture (Delta = 3, h = 3)**: Establishes a 9-port parity and majority-color kernel reduction eliminating 4 of the 5 three-edge subcubic core classes at h = 3 (K_3, K_{1,3}, P_4, and P_3 + K_2, together with three equalities on 3-port boundaries), isolating the matching 3K_2 as the unique surviving core type for minimal hypothetical counterexamples.
2. **Tutte 3-Flow Conjecture (13-Vertex and 15-Vertex 5-Cut Shores)**: Certifies Z_3-connectivity and boundary-flow reductions for all 330 triangle-free 13-vertex 5-cut shores, all simple 13-vertex 5-cut shores (`14` terminal canonical graphs), and all simple 15-vertex 5-cut shores (`42` strong terminal cuts and `120` glued integer flows), pushing minimal nontrivial 5-edge-cut shores in simple 5-regular counterexamples beyond order 15.

## Scope and Honest Boundaries

1. **Prior External Context (`PARTIAL_OVERLAP`)**: Prior external preprint work by Matteo Fischetti (2026-12-07, Zenodo `10.5281/zenodo.24928913`, *On Tutte's 3-flow conjecture: five-edge-cut shores of order at most eleven are Z_3-connected in simple 5-regular 4-edge-connected graphs*) established Z_3-connectivity for 5-cut shores of orders 5, 7, 9, and 11 (pushing minimal nontrivial shores to odd order >= 13), and Peiwei Wu and Qian Peng (2026-12-12, Zenodo `10.5281/zenodo.25119432`) analyzed restrictions on essential bonds of orders 8, 9, and 10. This directory advances the simple 5-cut shore census to orders 13 and 15.
2. **Clean-Room Audit Scope and Bundled Auxiliary Code**: In `verify_vizing_tutte_cleanroom_audit.py` (`20/20` mutations), `10/20` mutations (`MUT01..MUT10`) test `vizing_h3` and triangle-free `tutte_s13`, whereas the remaining `10/20` (`MUT11..MUT20`) test auxiliary planar 16-point 7-distance checks (`AUX_PLANAR_W3`, `AUX_PLANAR_W4` for Erdos #1082(i) at n = 16, D <= 7), for which full priority belongs to Alon Amit (HexagonMath `2610.00534v1` 2026-10-26; `v3` 2026-12-06, produced with Claude). Clean-room mutation testing for `verify_tutte_3flow_shore15_all_simple.py` is split across `results/21_lovasz_360_noncayley_and_tutte_shore15_audit` (committed simultaneously in `8fcecb41`), while `verify_tutte_3flow_shore13_all_simple.py` relies on its own `21` internal self-mutations.
3. **Intra-Repository Evolution**: Follow-on Vizing Delta = 3 tight-layer eliminations building on `15_regular_ngon_nr01_quadratic_white_vizing` and this directory appear in `24_vizing_h3_13q28_and_ac03_border_rank`, `36_vizing_delta3_n_ge_13q32`, and `41_vizing_delta3_n_ge_13q30_and_a_c_b2_closure`. Full Vizing Independence and Tutte 3-Flow conjectures remain open.

## Verification Artifacts

- `verify_vizing_h3_4of5_classes.py` (`19,658` B, SHA-256 `8801391efd4dfc74d6f897ccd9863df43af1d33d0d12ba819e430d1d471e6a6c`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_vizing_h3_4of5_classes.py`)
- `verify_tutte_3flow_shore13_triangle_free.py` (`24,531` B, SHA-256 `47aa990b8e0c7031755f86730dda67687fc9d4e65b2589d4ad8c8b9c0f13bc68`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_tutte_3flow_shore13_triangle_free.py`)
- `verify_tutte_3flow_shore13_all_simple.py` (`15,372` B, SHA-256 `e61c132afae1e493489c040033cecad1a576b28e5f8132b94f57cc13d0174d46`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_tutte_3flow_shore13_all_simple.py`)
- `verify_tutte_3flow_shore15_all_simple.py` (`20,418` B, SHA-256 `3b660e356711760ace7269d46a6aabdcc81f3a2f94267ecac5d2234920973548`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_tutte_3flow_shore15_all_simple.py`)
- `verify_vizing_tutte_cleanroom_audit.py` (`94,873` B, SHA-256 `787c08bee3f0f32838e084f51a9b1873c198e7062576c2ef3ab09aa159eb21ec`) -- Zero-float Python 3.9+ audit verifier (`10/20` mutations on Vizing h=3 and triangle-free Tutte shore-13; `10/20` on auxiliary Erdos #1082(i))

## References

1. Vadim G. Vizing, *The chromatic class of a multigraph*, Cybernetics 1(3) (1965), 32-41. https://doi.org/10.1007/bf01885700
2. Vadim G. Vizing, *Some unsolved problems in graph theory*, Russian Mathematical Surveys 23(6) (1968), 125-141. https://doi.org/10.1070/rm1968v023n06abeh001252
3. Gunnar Brinkmann, Sheshayya A. Choudum, Stefan Grunewald, and Eckhard Steffen, *Bounds for the Independence Number of Critical Graphs*, Bulletin of the London Mathematical Society 32(2) (2000), 137-140. https://doi.org/10.1112/s0024609399006645
4. Douglas R. Woodall, *The independence number of an edge-chromatic critical graph*, Journal of Graph Theory 66(2) (2010), 98-103. https://doi.org/10.1002/jgt.20493
5. Martin Kochol, *An Equivalent Version of the 3-Flow Conjecture*, Journal of Combinatorial Theory, Series B 83(2) (2001), 258-261. https://doi.org/10.1006/jctb.2001.2054
6. Carsten Thomassen, *The weak 3-flow conjecture and the weak circular flow conjecture*, Journal of Combinatorial Theory, Series B 102(2) (2012), 521-529. https://doi.org/10.1016/j.jctb.2011.09.003
7. Laszlo M. Lovasz, Carsten Thomassen, Yezhou Wu, and Cun-Quan Zhang, *Nowhere-zero 3-flows and modulo k-orientations*, Journal of Combinatorial Theory, Series B 103(5) (2013), 587-598. https://doi.org/10.1016/j.jctb.2013.06.003
8. Matteo Fischetti, *On Tutte's 3-flow conjecture: five-edge-cut shores of order at most eleven are Z_3-connected in simple 5-regular 4-edge-connected graphs*, Zenodo preprint (2026-12-07). https://doi.org/10.5281/zenodo.24928913
9. Peiwei Wu and Qian Peng, *Three-flows with restrictions on bonds of orders eight, nine and ten*, Zenodo preprint (2026-12-12). https://doi.org/10.5281/zenodo.25119432
10. Alon Amit, *The Largest Planar Seven-Distance Sets*, HexagonMath 2610.00534v3 (v1 published 2026-10-26; v3 updated 2026-12-06). https://hexagonmath.org/works/2610.00534

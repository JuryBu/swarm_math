# Graphic Monomial q-Deformation Relative Syzygies: Cut Stabilization Bounds, Wheel/Cone Spectra, and Non-Hereditary Counterexamples

- **Target Problem**: Tongyu Nian (arXiv:2612.28574v1) Section 7 Questions (2) and (3)
- **Classification**: Open Problem (Questions 7(2)-(3) Resolved for Induced-Hereditariness Negation, Cut Stabilization, and Wheel/Cone Families; Question 7(1) Remains Open)
- **Formal Verification**: Lean 4.34.1 pure Init finite combinatorial/algebraic core (24 modules, 307 decls, 182 theorems, 0 custom axioms) + prime-field Python matrix replay
- **Initial Timestamp**: 2026-12-22T00:58:50Z (commit `0e6ccb255ca0`, Unix `1797901130`)

## Summary

Addressing Questions (2) and (3) in Section 7 ("Concluding remarks") of Tongyu Nian, *Logarithmic Derivations of Graphic Monomial Arrangements and q-Deformations* (`arXiv:2612.28574v1`), this entry establishes an input-independent `Tor_1` cokernel loss formula, a sequential pivot-cut stabilization bound `b(G) <= n - 1` for first-order loss `D`, clique-gluing additivity, and exact relative-syzygy degree spectra for all wheels `W_m` (`m >= 4`) and iterated cones `K_a * C_m` (`a >= 1`). For Question 7(2), it refutes induced-subgraph hereditariness of the condition `L subset m_S K` at `q = 2` and `q = 3` via an explicit 7-vertex, 11-edge witness `G*` (lexicographic edge mask `1072030`, containing bad 5-vertex and 6-vertex induced subgraphs isomorphic to canonical masks `254` and `2014`) and exhibits a same-characteristic `F_2 -> F_4` normalized defect shift `(1, 0) -> (1, 1)` on the 7-vertex, 13-edge graph `G_dagger` (mask `65468`).

## Scope and Honest Boundaries

1. **Section 7 Problem Coverage and Vertex-Mask Convention**: Section 7 of `arXiv:2612.28574v1` poses three questions `(1)-(3)`; Question `7(1)` (selecting a minimal generating set directly at the graphic level via separators and descending chains prior to base change) is not addressed here. Under lexicographic pair bit-packing `(0,1), (0,2), ...`, the literal restriction of `G*` (mask `1072030`) to vertices `{0,1,2,3,4}` has mask `494`, which is isomorphic to canonical mask `254` via `[3, 4, 0, 2, 1]`, while `{0,1,2,3,4,5}` induces mask `2014`. Induced-hereditariness is refuted specifically for `q = 2, 3` (not all `q`), and `b(G) <= n - 1` bounds the pivot-cut union invariant for loss `D` (relative to the vertex ordering) rather than the full generator sequence `m`.
2. **Lean 4 Core vs. Prime-Field Python Replay and Paper Bridge**: As detailed in `GraphicMonomialQDefCore_Lean4/README.md`, Lean 4.34.1 kernel-checks the sequential pivot-cut bound `stopping g <= g.n - 1`, signed rank-tuple loss arithmetic, clique-sum spectrum additivity, cone/wheel degree separation `4q - 3 + (a - 1)(q - 1) < q^a (3q - 2)` and `C(m - 1, 3) > 0`, and impossibility of any hereditary or forbidden-induced-subgraph characterization extending the certified `G*` / bad-subgraph ledger. Exact prime-field polynomial column elimination and kernel rank computations (`F_2`, `F_3`, and `F_4` descent to `F_2` with exponent step `3`) on the 7 witness graphs are independently executed by `python/verify_an internal pre-publication audit identifier.py`, while the commutative-algebraic `Tor_1` module identification, Frobenius flatness, path-ideal intersection in `k[y]`, and cycle Koszul exactness are analytic steps on paper. See companion sibling `results/11_elliptic_non_porc_graph_arrangements` for `arXiv:2612.27943v1`.

## Verification Artifacts

- `GraphicMonomialQDefCore_Lean4.tar.gz` (23,758 B, SHA-256 `8fe79d789cb086bde4d9682be60c80b0064169b53f0be3ddd3d069410b58e4c2`) -- Pure-Init Lean 4.34.1 core and standalone prime-field Python verifier (`python -B -S python/verify_an internal pre-publication audit identifier.py`).

## References

1. Tongyu Nian, *Logarithmic Derivations of Graphic Monomial Arrangements and q-Deformations*, preprint (17 Dec 2026), `arXiv:2612.28574v1` [math.CO], https://arxiv.org/abs/2612.28574v1 (Section 7, Questions (2)-(3)).
2. Tongyu Nian, Shuhei Tsujie, Ryo Uchiumi, and Masahiko Yoshinaga, *q-Deformation of Chromatic Polynomials and Graphical Arrangements*, The Electronic Journal of Combinatorics **33** (2026), no. 3, Paper No. P3.63, DOI: `10.37236/14149` (`arXiv:2412.08290v2`).
3. Tongyu Nian, *q-Deformation of Graphic Arrangements and Graphic Monomial Arrangements*, RIMS Kokyuroku (2026), DOI: `10.17983/304769`.
4. Tongyu Nian, *On the Polynomiality of Characteristic Polynomials of q-Deformations*, preprint (17 Dec 2026), `arXiv:2612.27943v1` [math.CO], https://arxiv.org/abs/2612.27943v1.
5. Peter Orlik and Hiroaki Terao, *Arrangements of Hyperplanes*, Grundlehren der mathematischen Wissenschaften, vol. 300, Springer-Verlag, Berlin, 1992, DOI: `10.1007/978-3-662-02772-1`.

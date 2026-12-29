# 647 — Finite-Height Vertices, Proof of Conjecture 4.9, and Disproof of Conjecture 4.6 for Leavitt Path Algebras of Kronecker Squares (Alarfaj–Martín Barquero–Srivastava, *Algebr. Represent. Theory* 29 (2026))

## Target Problem

- **Source**: J. Alarfaj, D. Martín Barquero, and A. K. Srivastava, *Leavitt Path Algebra Over Kronecker Square of Quivers and Cross Product Algebra*, *Algebras and Representation Theory* **29** (2026), 1013–1042 (`doi:10.1007/s10468-026-10400-w`; `arXiv:2503.18184v2`), **Conjecture 4.6** and **Conjecture 4.9**.
- **Statement**:
  - **Conjecture 4.9 (finite quivers)**: Does $L(E \times E)/S(L(E \times E)) \cong_{\mathrm{gr}} L(C_E) \boxtimes L(C_E)$ hold over an arbitrary field $K$ for every finite quiver $E$, where $S$ is the ordinary left socle and $C_E$ removes the hereditary saturated closure of the line points?
  - **Conjecture 4.6 (row-finite quivers)**: Does the transfinite upper-Loewy analogue $L(E \times E)/S_\infty(L(E \times E)) \cong_{\mathrm{gr}} L(C_E) \boxtimes L(C_E)$ hold for every row-finite quiver $E$?

## Main Result

- **Complete resolution of both conjectures over arbitrary fields $K$ (Theorem 2 proves Conjecture 4.9 in full; Theorem 3 disproves Conjecture 4.6 even as ungraded algebras)**:
  1. **Universal rectangular kernel & upper-Loewy bound (Proposition 1)**: For any row-finite quivers $E, F$ of arbitrary cardinality, the canonical graded epimorphism $\Phi_{E,F}: L(E \times F) \to L(C_E) \boxtimes L(C_F)$ has kernel $I_{E \times F}(J_{E,F})$ with $J_{E,F} = (H_E \times F^0) \cup (E^0 \times H_F)$ and always satisfies $S_\infty(L(E \times F)) \subseteq \ker \Phi_{E,F}$.
  2. **Proof of Conjecture 4.9 & bounded-height sufficient condition (Theorem 2)**: Whenever $H_E = D_E$ and $H_F = D_F$ (where $D_E$ is the set of finite-height vertices, equivalently the hereditary saturated closure of the sinks), one has $S(L(E \times F)) = S_\infty(L(E \times F)) = I_{E \times F}(J_{E,F})$. For every finite quiver $E$, $H_E = D_E$ (vertices from which no directed cycle is reachable), proving Conjecture 4.9 in complete generality over any field $K$.
  3. **Connected, locally finite, sinkless disproof of Conjecture 4.6 (Theorem 3)**: For every $m \ge 2$, the quiver $E_m$ consisting of a vertex $u$ with $m$ loops and an exit $u \to t_0$ into an infinite ray $t_0 \to t_1 \to \cdots$ is connected, in- and out-locally finite, and has no sources or sinks. Its square quotient $L(E_m \times E_m)/S_\infty(L(E_m \times E_m))$ retains a proper nonzero mixed-vertex ideal and is **nonsimple**, whereas $L(C_{E_m}) \boxtimes L(C_{E_m}) \cong L(R_{m^2})$ is **simple**; hence the two algebras are not even abstractly (ungraded) isomorphic.
  4. **Exact rose test criterion (Proposition 4)**: Pairing any row-finite quiver $E$ with the $m$-loop rose $R_m$ ($m \ge 2$) yields $S(L(E \times R_m)) = S_\infty(L(E \times R_m)) = I_{E \times R_m}(D_E)$, so $\ker \Phi_{E, R_m} = S_\infty(L(E \times R_m))$ holds if and only if $H_E = D_E$.

## Independent Verification & Audit

- **Independent zero-code blind review**: Passed with **`0 P0 / 1 P1 / 3 P2`**; every P1 and P2 referee recommendation was fully incorporated:
  - **P1**: Explicitly cited Abrams–Rangaswamy–Siles Molina (`arXiv:0906.4376`, Thms. 1.7, 1.11, 3.2) for arbitrary-cardinality row-finite quivers (ideal-vertex correspondence, quotient graphs, graded uniqueness without countability restriction).
  - **P2 (1–3)**: Credited Alahmedi–Alsulami–Jain–Zelmanov (*PNAS* 110 (2013), 15222–15224, Lemmas 4–5) for the polynomial-growth / disjoint-cycles antecedent (and distinguished the sink-only socle quotient from `[1, Lemma 5.3]`'s source-and-sink pruning); completed the two-sided induction proving $D_E = \operatorname{closure}(\text{sinks})$; and localized the infinite-ray remark to the $E_m$ family (noting the pure ray squared has zero on both sides, while the surviving parallel edges on mixed vertices drive the obstruction).
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_lpa_kronecker_socle.py`: exhaustive verification across `611` finite graphs / `1,222` product checks, hereditary saturated lattices, Cuntz–Krieger normal/terminal refinements, infinite counterexample row templates (`m = 2, 3, 5`, indices up to `10^6`) + **`17/17`** physical single-line source mutations rejected (`--mutate`).
  - `independent_verify_lpa_kronecker.py`: independent blind-referee clean-room verifier checking **`7,749`** ordered pairs (all `85 x 85` labeled multigraphs on `0..2` vertices with multiplicities `0..2` plus all `512` binary 3-vertex squares), **`193,725`** bigrades, `31,018` grade cases, `5,741` hulls, `972` infinite-row checks, `75` physical path lifts, `80` physical CK stages, and `243` finite rose checks.

## Files

- `paper.md` — Complete self-contained manuscript.
- `verify_lpa_kronecker_socle.py` — Primary offline verifier (`17/17` mutations killed).
- `independent_verify_lpa_kronecker.py` — Independent blind-referee clean-room verifier.

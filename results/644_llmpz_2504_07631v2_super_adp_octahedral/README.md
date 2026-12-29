# 644 — Octahedrality and 2-Roughness of Infinite-Dimensional Super ADP Banach Spaces (Langemets–Lõo–Martín–Perreau–Rueda Zoca, *Proc. Edinb. Math. Soc.* 2026, Question 6.1)

## Target Problem

- **Source**: J. Langemets, M. Lõo, M. Martín, Y. Perreau, and A. Rueda Zoca, *The super Alternative Daugavet property for Banach spaces*, *Proc. Edinb. Math. Soc.* **69** (2026), 471–499 (`doi:10.1017/S0013091525101168`, `arXiv:2504.07631v2`), **Question 6.1** (p. 496 / v2 p. 22).
- **Statement**: Does every infinite-dimensional real or complex Banach space with the super alternative Daugavet property (super ADP) have an octahedral (and in particular $2$-rough) norm?

## Main Result

- **Affirmative resolution over both $\mathbb{R}$ and $\mathbb{C}$ (no separability assumption)**: Every infinite-dimensional real or complex Banach space with the super alternative Daugavet property has a **given norm that is octahedral**, and consequently **$2$-rough** at every $x \in X$.
- **Proof Architecture**:
  1. Combine weak-star extreme-point slice localization with finite intersections of weak-open absolute-value incidence sets $G(U_i, \eta)$ (crediting the single-set incidence lemma to He 2026).
  2. Average over a finite phase net $A \subset \mathbb{T}$ to upgrade any common lower bound $r < 1$ to a weighted strict improvement $r + (b-r)/|A|$ across arbitrarily many prescribed weak-star open sets in $\operatorname{ext} B_{X^*}$.
  3. Convert weighted estimates into simultaneous estimates via a finite-horizon nested-neighborhood Blackwell squared positive-deficit bootstrap, keeping one fixed witnessing functional per neighborhood across all rounds without Baire category or separability.
  4. Conclude global finite-dimensional octahedrality via a $\delta$-net on $S_F$, deduce $2$-roughness directly over both scalar fields (noting that for a given norm octahedrality is strictly stronger than $2$-roughness, as illustrated by $\ell_1 \oplus_2 \ell_1$), and recover as a corollary Lõo–Perreau's (2026, Thm. 2.4) affirmative answer to the $\ell_1$-embedding part of Question 6.6.

## Independent Verification & Audit

- **Independent zero-code blind review**: Passed with **`0 P0`**; all `1 P1` (explicit priority credit to Lõo–Perreau `arXiv:2603.12947v1` Theorem 2.4 for Question 6.6(1)) and `2 P2` (explicit attribution of the single-set Lemma 1 incidence to He `doi:10.5281/zenodo.24800711` Lemmas 3–4, plus explicit scaling of roughness and separation of given-norm octahedrality vs. $2$-roughness and Godefroy 1989 renorming) were fully incorporated.
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_super_adp_octahedral.py`: exact quantitative checks + `47/47` physical single-line source mutations rejected (`--mutate`).
  - `verify_super_adp_octahedral_independent.py`: independent clean-room verification (3,025 rational deficit pairs, nested refinements, continuous-circle phase-net coverage, 2,340 weighted phase extractions, 52 roughness scales, 125 Gaussian-rational $\ell_1$ triples, and negative controls) + `30/30` physical single-line source mutations rejected (`--mutate`).

## Files

- `paper.md` — Complete self-contained proof manuscript.
- `verify_super_adp_octahedral.py` — Primary offline verifier (`47/47` mutations killed).
- `verify_super_adp_octahedral_independent.py` — Independent blind-referee clean-room verifier (`30/30` mutations killed).

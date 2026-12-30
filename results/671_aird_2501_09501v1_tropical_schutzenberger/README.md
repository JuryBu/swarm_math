# Exact Minimum Dimension ($n^* = 7$) and Classification of Non-Maximal Schützenberger Groups of Tropical Matrices

## Summary

This directory resolves Question 7.13 of Thomas Aird, *The Schützenberger groups and maximal subgroups of tropical matrices*, `arXiv:2501.09501v1` (2025), proving that the exact minimum dimension $n^*$ for which $M_n(\mathbb{FT})$ or $M_n(\mathbb{T})$ admits a Schützenberger group not isomorphic to any maximal subgroup of the same matrix semigroup is

$$n^* = 7 \quad \text{for both } M_n(\mathbb{FT}) \text{ and } M_n(\mathbb{T}),$$

and classifying all exceptional groups up to abstract isomorphism in dimension $7$ as precisely two types:

$$A_4 \times \mathbb{R} \quad \text{and} \quad \mathrm{GL}(3,2) \times \mathbb{R}.$$

Key contributions:

1. **Divisible-Subgroup Flattening for $M_n(\mathbb{T})$**: Identifying the unique maximal divisible abelian subgroup $D$ in Aird's wreath-product classification forces every wreath exponent $h_i = 1$ for abstract groups $F \times \mathbb{R}$, while properly handling multiple connected blocks (since $\mathbb{R}^k \cong \mathbb{R}$ abstractly) via disjoint labeled paired/ordinary closure flattening that respects both rectangular budgets.
2. **Conceptual Hand Proof of the Lower Bound $n^* \ge 7$**: Classifying from first principles all subgroups of $S_6$ without an ordinary $2$-closed action on $\le 6$ points — exactly $\{A_4,\, V_3 \rtimes \langle -I\rangle,\, \mathrm{AGL}(1,5),\, V_3 \rtimes \langle J\rangle,\, A_5,\, A_6\}$ — and ruling out every paired $2$-closed realization (including outer-automorphism twists) on $\le 6$ points per side without relying on any computer catalog.
3. **Explicit $7 \times 7$ Integral Witness & Complete Size-7 Classification**: Exhibiting an explicit $7 \times 7$ small-integer finitary tropical matrix $A$ (row and column generator ranks $7/7$, tropical determinantal rank $4$, `716` nonsingular $4 \times 4$ minors) realizing $\Gamma_{\mathcal{H}}(A) \cong A_4 \times \mathbb{R}$ via the tetrahedral $(V \sqcup M, E \sqcup \{*\})$ action, establishing the exact ordinary $2$-closed minimum degree $10$ for $A_4$ (matching Aird's correction of Izhakian–Johnson–Kambites), proving $\mathrm{GL}(3,2)$ is paired closed via Fano point-line incidence, and verifying via complete independent subgroup-lattice enumeration ($S_6$: `1,455` subgroups / `56` classes / `29` types; $S_7$: `11,300` subgroups / `96` classes / `55` types; `2,372` action pairs) that $\{A_4, \mathrm{GL}(3,2)\}$ exhausts all size-$7$ exceptions (even including noncentral wreath actions in $M_n(\mathbb{T})$).
4. **Topological Scalar-Dimension Refinement**: Equipping $\Gamma_{\mathcal{H}}(M)$ with the entry-induced evaluation topology proves that for topological direct products $F \times \mathbb{R}^k$, the first $k = 2$ separation occurs at $n = 8$ (and generally $n \ge 7 + k - 1$).

## Contents

- `paper.md`: Complete, self-contained proof with explicit $7 \times 7$ matrix witness, hand lower bound, reproducible $S_7$ classification table with 0-based permutation generators, and entry-topology continuity proof.
- `verify_tropical_schutzenberger.py`: Exact offline pure-Python verifier checking matrix extremality/ranks, all tropical minors, $A_4$ and Fano closures, complete $S_6$ and $S_7$ subgroup lattices and paired-closure minima, and `10/10` physical single-line mutation kills.
- `independent_verify_tropical_schutzenberger.py`: Independent zero-shared-code offline exact verifier recomputing the entire $S_6$ (`1,455` subgroups) and $S_7$ (`11,300` subgroups) lattices, `716` nonsingular $4 \times 4$ tropical minors, all `17` non-ordinary size-$7$ types and exact stripped exceptional rectangles `{(12,6,7), (12,7,6), (168,7,7)}`, and `24/24` physical single-line mutation kills.

## Verification

Run both independent verifiers under Python 3.9+ (pure standard library, offline, byte-identical under `-B -S` and `-B -S -O`):

```bash
python -B -S verify_tropical_schutzenberger.py
python -B -S verify_tropical_schutzenberger.py --mutate
python -B -S independent_verify_tropical_schutzenberger.py
python -B -S independent_verify_tropical_schutzenberger.py --mutate
```

## Lean 4 Formalization (`Dir671Lean4.tar.gz`)

- `Dir671Lean4.tar.gz`: Self-contained Lean 4.34.1 pure-Init (`PARTIAL_LEAN4_CORE`, 32 exported theorems) formalization verifying the 7x7 tetrahedral color-preserving two-sided action (exact cardinality 12 without assuming bijectivity), restriction to even vertex permutations (`A_4`), free-scalar gauge rigidity and two-sided ray separation, ordinary `A_4` small-orbit involutions and degree-10 `V \sqcup E` 2-closure, and the 168 invertible Fano incidence bases with unique duality (scope limited to `PARTIAL_LEAN4_CORE`; does not formalize the full Green `H`-class realization bridge, arbitrary degree <= 6 exclusion, or complete degree-7 census). Verified on native Windows via `lake --wfail build Dir671Core Challenge` and `lake env leanchecker -v` with zero `sorry` and standard axioms only.

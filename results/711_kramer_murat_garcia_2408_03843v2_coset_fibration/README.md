# Kramer–Murat García Problem 3.13: Homotopy Lifting for Discrete-Fibre Coset Projections

## Problem Statement

Linus Kramer and Raquel Murat García (*Transformation Groups* **31**(3) (2026), 3167–3177, DOI `10.1007/s00031-025-09903-5`, `arXiv:2408.03843v2`, Problem 3.13) asked: given a Hausdorff topological group $G$ and locally compact subgroups $K \le L \le G$ with $K$ open in $L$, is the natural projection $p: G/K \to G/L$ a fibration?

## Main Results

- **Affirmative Hurewicz (and hence Serre) fibration theorem (`manuscript.md`, Section 1)**: Without assuming paracompactness, metrizability, or local compactness of $G$ (and without assuming $L$ is globally pro-Lie), every locally compact subgroup $L \le G$ is closed and admits an open almost connected subgroup $H \le L$ ($H/H^\circ$ compact). Since $L/K$ is discrete, $H^\circ$ acts trivially on $L/K$, so every $H$-orbit $O \subseteq L/K$ is finite. Choosing an open identity neighbourhood $V \subseteq G$ with $V^{-1}V \cap L \subseteq H$, the preimage $p^{-1}(q_L(V))$ splits as a disjoint union of open orbit pieces $E_O$, each a finite $|O|$-sheeted covering over $q_L(V)$. Unique path lifting follows piece-by-piece, and finite chart subdivision along a lifted path yields unique continuous homotopy lifting for every topological parameter space $Y$.
- **Homogeneous non-covering counterexample (`manuscript.md`, Section 2)**: Taking $G = \mathbb{T}^{\mathbb{Z}} \rtimes_\sigma \mathbb{Z}$, $L = \{\pm 1\}^{\mathbb{Z}} \rtimes_\sigma \mathbb{Z}$, and $K = \{(c,0): c_0 = 1\}$ (and $G \times \mathbb{R}^{\mathbb{N}}$ for a non-locally compact ambient group), the projection $G/K \to G/L$ is a Hurewicz fibration whose $n$-th sheet is a two-sheeted squaring cover solely in coordinate $n$. No basic neighbourhood in the product topology evenly covers all sheets simultaneously, refuting the general covering assertion in Wigner (1973) and showing $p$ need not be a covering or locally trivial bundle.

## Files

- `manuscript.md` — Complete self-contained mathematical proof (revised to address all referee remarks).
- `verify_coset_fibration.py` — Primary offline pure-standard-library exact finite algebraic and cyclic-winding model verifier with `--mutate` physical mutation self-test (`26/26` kills).
- `independent_verify_coset_fibration.py` — Independent zero-shared-code exact verifier checking non-normal open-subgroup double-coset piece coverings in $S_5$ and $A_5$, explicit semidirect group axioms and shift-coordinate monodromy across finite torus quotients, and zero-slice pullback invariance in product ambient groups, with `--mutate` physical mutation self-test (`22/22` kills).

## Reproducibility

```sh
python -B -S verify_coset_fibration.py
python -B -S -O verify_coset_fibration.py
python -B -S verify_coset_fibration.py --mutate
python -B -S -O verify_coset_fibration.py --mutate
python -B -S independent_verify_coset_fibration.py
python -B -S -O independent_verify_coset_fibration.py
python -B -S independent_verify_coset_fibration.py --mutate
python -B -S -O independent_verify_coset_fibration.py --mutate
```

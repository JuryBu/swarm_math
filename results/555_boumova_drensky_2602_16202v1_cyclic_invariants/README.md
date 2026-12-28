# Conjecture 5.2 of Boumova–Drensky (`arXiv:2602.16202v1`): Complete Irredundant Degree-Profile Spectrum of Permutation-Stable Tensor Subalgebras and Counterexample in the $C_3$ Cyclic Invariant Algebra

## Result Summary

This directory contains a complete resolution of **Conjecture 5.2** of Silvia Boumova and Vesselin Drensky, *On cyclic invariants of the free associative algebra* (`arXiv:2602.16202v1`; *Mathematics and Education in Mathematics* **55**, 2026, 357–369, DOI `10.55630/mem.2026.55.357-369`), across every field $K$ of characteristic zero:

- **Disproof Under Inclusion-Minimal (Irredundant) Generation:** Reading "minimal" as homogeneous, elementwise, inclusion-minimal (the omission-test convention used in Boumova–Drensky Example 5.1 and their prior work *Mathematics* 2023, Thm. 10), Conjecture 5.2 is **false**, with an explicit counterexample already inside the three-letter cyclic invariant algebra $F = T(K^3)^{C_3}$ itself (and an even smaller two-letter counterexample $\langle xy \rangle_S = \langle xy+yx, xy-yx \rangle_S$ in $K\langle x,y\rangle$):
  - Replacing $v = \sum_j x_j x_{j+1}$ by its symmetric and antisymmetric components $v + v'$, $v - v'$ ($v' = v \circ (12)$) produces two homogeneous irredundant generating systems $\{u, v, a, b\}$ and $\{u, v+v', v-v', a, b\}$ over every characteristic-zero field $K$ (including $\mathbb{Q}$).
  - By exact computation of the degreewise indecomposable quotients $Q_n = F_n / D_n$ via weight-zero multiset atoms $\{0, 12, 111, 222\}$ (proving $Q_n = 0$ for all $n > 3$ without truncation), the **complete** list of homogeneous irredundant degree profiles of $T(K^3)^{C_3}$ is precisely $(1, 1, 2, 0, \dots)$ and $(1, 2, 2, 0, \dots)$.
- **Exact Degreewise Spectrum & Alternative Minimum-Cardinality Reading:** For any graded $S$-subalgebra $F = \bigoplus_{n \ge 0} F_n \subseteq T(V)$ over a characteristic-zero field $K$, decomposing each indecomposable right $K[S_n]$-module $Q_n = F_n / \sum_{i=1}^{n-1}(F_i F_{n-i}) \circ K[S_n] \simeq \bigoplus_{\lambda \vdash n} W_\lambda^{m_\lambda}$ ($f_\lambda = \dim_K W_\lambda$), the attainable degree-$n$ counts in homogeneous irredundant generating systems form the exact closed integer interval
  $$
  \left[L_n, U_n\right] = \left[\max_\lambda \left\lceil m_\lambda / f_\lambda \right\rceil,\; \sum_\lambda m_\lambda\right],
  $$
  and the full set of profiles is the Cartesian product $\prod_{n \ge 1} [L_n, U_n]$. Uniqueness holds in degree $n$ if and only if $Q_n = 0$ or $Q_n$ is isotypic and either simple or one-dimensional. Conversely, under the alternative **minimum total finite cardinality** reading for finitely generated graded $F$, degreewise counts are uniquely forced to $(L_n)$ (so the five-element system is not a counterexample under minimum cardinality).
- **Typographical Erratum in Boumova–Drensky Example 5.1:** In `SB_VD_cyclic_v3.tex` lines 633 & 636 (and journal p. 367), the printed cubic identities apply $1+(23)+(13)$ to both $v_{31}=a$ and $v_{32}=b$; since $(23)$ fixes $x_j x_{j+1}^2$, each identity mismatches on `6/27` words, and changing only the operator on $v_{32}$ to $1+(12)+(13)$ restores exact `27/27` agreement without affecting the four-element generation claim of Example 5.1.

**Attribution:** Generation of $T(K^3)^{C_3}$ by $\{u, v, a, b\}$ and $\{y_0, y_1y_2, y_1^3, y_2^3\}$ is established in Boumova–Drensky (`2602.16202v1`, Prop. 2.5, Thm. 4.1, Ex. 4.2(i), Ex. 5.1). At the abstract module level, the split semisimplicity of $K[S_n]$ over $\mathbb{Q}$ is classical (James–Kerber, Ch. 2), the lower bound $L_n = \max_\lambda \lceil m_\lambda / f_\lambda \rceil$ follows from Ivanyos–Karpinski–Saxena (*SIAM J. Comput.* **39**, 2010, Lemma 4.1), the upper bound $U_n$ is composition length, and gap-free interpolation between minimum and maximum irredundant generating sizes is a special case of Tarski's irredundant basis interpolation theorem (*Discrete Math.* **12**, 1975; Burris–Sankappanavar §II.4, Thm. 4.4). The contribution here is the degreewise indecomposable-quotient characterization for graded $S$-subalgebras, the explicit resolution of Conjecture 5.2 in both readings, the complete profile classification for $T(K^3)^{C_3}$, and the exact verification of the Example 5.1 cubic operator erratum.

## Contents

- [`proof.md`](proof.md): Self-contained proof including the two-letter obstruction, degreewise indecomposable quotient lemma, matrix-unit box-packing proof of the exact interval $[L_n, U_n]$ with explicit attribution to Tarski and Ivanyos–Karpinski–Saxena, full-degree zero-sum atom classification of $T(K^3)^{C_3}$, minimum-cardinality contrast, and Example 5.1 cubic operator erratum.
- [`verify_boumova_cyclic_invariants.py`](verify_boumova_cyclic_invariants.py): Primary zero-dependency pure Python 3.9 exact verifier (noncommutative word algebra with right $S_n$ place action, exact rational rank elimination in degrees 1–3, irredundancy omission checks for both profiles, zero-sum weight atoms `{0, 12, 111, 222}` and prefix certificates, `336` explicit semisimple matrix-unit box constructions, and `35` single-line physical mathematical mutation tests).
- [`verify_boumova_cyclic_referee.py`](verify_boumova_cyclic_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (exact rational sparse elimination in degrees 1–4 confirming $\dim F_n = (1,3,9,27)$ and $\dim D_n = (0,1,7,27)$, all `9` individual omission ranks `(0,1,8,8)` / `(0,2,2,8,8)`, Eisenstein integer verification of all `2 x 27` cubic words confirming `6` printed mismatches vs `0` corrected mismatches, self-exhausting zero-free frontier `(1,2,2,0)` / `4` atoms, `8` semisimple modules across `26` attainable sizes with full matrix-unit rank-loss checks, and `40` single-line physical mathematical mutation tests).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_boumova_cyclic_invariants.py
python -B -S -O verify_boumova_cyclic_invariants.py

python -B -S verify_boumova_cyclic_referee.py
python -B -S -O verify_boumova_cyclic_referee.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_boumova_cyclic_invariants.py` | `1d39427bba4ac56629092fa3b63e175b991787ee0616869148c6e3d9aaa64580` | `3113f66dc608b7e0` | `35/35` |
| `verify_boumova_cyclic_referee.py` | `272992d84e0c580f00553876ee0a1faeb8db82211b4ff72956b338df89e91651` | `7ca0e9035085dfe8` | `40/40` |

Total single-line physical mutations killed across both independent verifiers: **`75/75`**.

# Changing Coefficients in the Reflexivity Problem for Multiplier Modules (Frank, *NYJM* 32 (2026), Remark 3.5)

## Target Problem
- **Source**: M. Frank, *Multiplier modules of Hilbert $C^*$-modules revisited*, *New York J. Math.* **32** (2026), 221–238 (`arXiv:2502.17959v3`), **Remark 3.5** (pp. 234–235 / v3 pp. 12–13).
- **Question**: For a Hilbert $A$-module $X$ over a $C^*$-algebra $A$ with multiplier algebra $C = M(A)$ and intermediate $C^*$-subalgebra $A \subseteq B \subseteq C$, characterize reflexivity over $B$ for the multiplier module and compare coefficient-relative multipliers $M_B(X)$ with Paschke biduals $X''_B$.

## Main Results (`paper.md`)
1. **Coefficient-Change Slicing Formula**: A Hilbert $C$-module $Y$ inherits a Hilbert $B$-module structure iff its coefficient ideal satisfies $J_Y \subseteq B$; for every admissible $B$, $Y'_B = Y'_C$ and $Y''_B = Y''_C \cdot I(B)$, where $I(B)$ is the largest closed two-sided ideal of $C$ contained in $B$.
2. **All-or-None Rigidity for a Fixed Multiplier Module**: For fixed $E = M_A(X)$, the set of reflexive admissible coefficient algebras is either all $\{B : A + J_E \subseteq B \subseteq C\}$ (iff $E$ is $C$-reflexive) or empty; an intrinsic one-vector first-dual norm test characterizes this endpoint without constructing biduals. The same all-or-none dichotomy governs canonical equality $M_A(X) = X''_B$.
3. **Separation & Exact Criterion for Recomputed Multipliers**: Inside $X'_C$, $M_B(X) = \{e \in E : eB \subseteq X\}$, $X''_B = X''_C I(B)$, and $M_B(X) \cap X''_B = X$; hence $M_B(X) = X''_B$ iff both collapse to $X$ ($\{p \in E/X : pB = 0\} = 0$ and $(X''_C/X)I(B) = 0$). Furthermore, $X''_B A = X''_A$ is independent of $B$, refuting failure of Definition 2.1(iv) as a necessary obstruction.
4. **General One-Sided Conductor Formula & Complete Examples**: Removing $LM(A) = M(A)$, $A''_B = K_A \cap I(B)$ with $K_A = \{t \in C : LM(A)t \subseteq C\}$ (specializing Paschke's maximal-extension principle). Explicit compactification ($c_0 \subsetneq c \subsetneq \ell^\infty$), Calkin corona (unital proper $D$ vs $D = \mathbb{C}p$), Lin–Frank $2 \times 2$ sequence algebra ($K_A = A$), Banach-module dual contrast, and positive/negative strict-intermediate fixed-multiplier examples are proved.

## Independent Offline Verification
Two independent, zero-shared, pure Python 3.9+ standard-library exact-arithmetic scripts verify finite algebraic slices, conjugate duals, ideal cores, one-sided annihilators/conductors, and Gram/one-vector norm identities:

```bash
python -B -S verify_multiplier_b_reflexivity.py
python -B -S -O verify_multiplier_b_reflexivity.py --mutate
python -B -S independent_verify_multiplier_b_reflexivity.py
python -B -S -O independent_verify_multiplier_b_reflexivity.py --mutate
```

- `verify_multiplier_b_reflexivity.py`: `23/23` single-line physical mutations killed in both normal and `-O` modes (`stdout` SHA-256 `222de06bb159af330f498d0fb3e96133541425dc4470c6924a6882142153df5c`).
- `independent_verify_multiplier_b_reflexivity.py`: `16/16` single-line physical mutations killed in both normal and `-O` modes (`stdout` SHA-256 `8c4f54ea055433c7b67597d8116a43ae081ede7b3f6596f6e34c239d8ddca4fb`).

# Speckhofer Question 4.3: Linear-Depth Stabilization and Identity Factorization in All Haar System Hardy Spaces

## Problem Statement

Thomas Speckhofer (*Dimension dependence of factorization problems: Haar system Hardy spaces*, *Studia Mathematica* **281**(2) (2025), pp. 171–198, DOI `10.4064/sm240706-24-11`, `arXiv:2407.05187v1`, **Question 4.3**) proved that for bounded operators $T : Y_N \to Y_N$ on finite-dimensional Haar subspaces $Y_n$ of a Haar system Hardy space $Y = X_0(\mathbf{r})$, the identity $I_{Y_n}$ factors through $T$ (or $I_{Y_N} - T$) once $N$ is large enough, obtaining linear depth $N \ge C n$ when the Haar system is unconditional (and discussing endpoint spaces $L^1, L^\infty$), while general spaces required quadratic/superlinear ambient depth $N \asymp n^2$. Question 4.3 asks whether a linear depth bound $N \ge C(\Gamma, \delta, \eta, Y)\, n$ suffices for **every** Haar system Hardy space $Y$.

## Main Results

- **Complete affirmative resolution with a space-independent constant (`manuscript.md`)**: For **every** Haar system Hardy space $Y = X_0(\mathbf{r})$ (both independent and shared Rademacher sign laws, without assuming unconditionality) and every bounded operator $T : Y_N \to Y_N$ with $\|T\| \le \Gamma$, there exist contractions $B : Y_n \to Y_N$, $A : Y_N \to Y_n$ with $AB = I_{Y_n}$ and a scalar $|c| \le \|T\|$ (with $c \ge (1-\eta)\delta$ whenever $\langle h_I, T h_I \rangle \ge \delta |I|$) satisfying $\|A T B - c I_{Y_n}\| \le 3\eta\delta$, provided
  \[
  N \ge 21(g + L + n) + \max\{0, \lfloor 4\log_2(\Gamma/(\eta\delta)) \rfloor\},
  \qquad L = 2^g \ge \max(1, 2\Gamma n/(\eta\delta)),
  \]
  which grows linearly in $n$ with a constant $C(\Gamma, \delta, \eta)$ **independent of $Y$**. Both quantitative factorizations in Theorem 1.2 follow immediately at linear depth.
- **Core mechanism — Staggered dyadic copies**: Partition $[0,1)$ into $L = 2^g$ equal dyadic cells $Q_0, \dots, Q_{L-1}$ and place all $2^j$ level-$(g+j)$ seed subintervals inside $Q_j$. Because faithfulness does not require equal frequencies across blocks, a single norm-one faithful copy $(A_1, B_1)$ compresses any level multiplier $M = (a_k)$ directly to its $L$-step moving average $b_i = L^{-1}\sum_{j=0}^{L-1} a_{g+j+i}$, whose total variation is controlled by $2\Gamma n / L$ via summation by parts using only Haar basis monotonicity ($\|S_i\| \le 1$).

## Verification

Two independent zero-shared-code Python 3.9+ standard-library verifiers check faithfulness, staggered moving averages, exact distribution equidistribution under independent and shared sign laws, $L^1$/$L^\infty$/$H^1$ contraction bounds, exact factorization constants, and physical mutant rejection:

```bash
python -B -S verify_haar_hardy_linear.py
python -B -S -O verify_haar_hardy_linear.py
python -B -S verify_haar_hardy_linear.py --mutate
python -B -S independent_verify_haar_hardy_linear.py
python -B -S -O independent_verify_haar_hardy_linear.py
python -B -S independent_verify_haar_hardy_linear.py --mutate
```

## Files

- `manuscript.md`: Complete, self-contained proof resolving Question 4.3 affirmatively with space-independent linear depth and exact factorization constants.
- `verify_haar_hardy_linear.py`: Primary exact-rational verifier checking staggered faithful block systems, off-diagonal vanishing, perturbed near-level multipliers, exhaustive two-symbol total-variation and Abel summation identities, and 20/20 single-line physical mutants killed.
- `independent_verify_haar_hardy_linear.py`: Independent zero-shared-code dyadic-grid matrix verifier checking $A_1 B_1 = I$, $(B_1 A_1)^2 = B_1 A_1$, exact rearrangement equidistribution $F_{B_1 f} \sim F_f$ and pointwise $F_{A_1 y} \le U F_y$ across all $2^K$ independent Rademacher sign assignments, $L^1$/$L^\infty$ operator-norm bounds on alternating multipliers and single-level projections $P_k$, exact algebraic factorization identities, and 24/24 physical mutants killed.

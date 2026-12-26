# Negative Answer to Question 8.1 of Zhao and Xu (arXiv:2612.40920v1)

## Result Summary

We give a self-contained negative answer to Question 8.1 of Chongyun Zhao and Xiaoquan Xu,
*Finite approximation and quasicontinuity of formal balls with discrete radii* (arXiv:2612.40920v1).

On the countable product `X = Z^{N_0}` with dyadic radius set `S_+ = {2^{-n} : n >= 0}` and
`S = {0} U S_+`, define the bounded integer metric `h(u, v) = 0` for `u = v`, `1` for `|u - v| = 1`,
and `3/2` for `|u - v| >= 2`, and set

`d(a, b) = (3/4) sup_{i >= 0} 2^{-i} h(a_i, b_i) + (1/4) sum_{i >= 0} 2^{-i} h(a_i, b_i)`.

Then:
1. `(X, d)` is complete, separable, and strongly zero-dimensional (`ind(X) = Ind(X) = dim(X) = 0`),
   with prefix cylinders as open dyadic balls `B(a, 2^{-n}) = P_n(a)`.
2. For every center `a in X` and every positive admissible radius `2^{-n} in S_+`, the metric sphere
   `C(a, 2^{-n}) = {a - e_n, a + e_n}` has cardinality `2` and is therefore compact (while at radius `0`
   the open ball is empty and the sphere is `{a}`). By Zhao–Xu Theorem 4.3, `B_S(X)` is quasicontinuous.
3. For every nonempty finite family `{(a^j, 2^{-n_j})}` of positive dyadic balls, the lexicographically
   maximal right endpoint `p = max_lex {a^j + e_{n_j}}` lies in `U_j D(a^j, 2^{-n_j}) \ U_j B(a^j, 2^{-n_j})`.
   Hence by Zhao–Xu Theorem 6.2(3) (and independently Corollary 3.3(5)), `B_S(X)` is not quasialgebraic.

## Files

- `proof_zhao_xu_2612_40920_q81_formal_balls.md`: Complete, self-contained English proof.
- `verify_zhao_xu_2612_40920_q81.py`: Pure Python 3.9 standard-library, zero-float finite regression
  and 21-mutant physical source mutation suite (verified in both `python -B -S` and `python -B -S -O`).

## Reproduction

```bash
python -B -S verify_zhao_xu_2612_40920_q81.py
python -B -S -O verify_zhao_xu_2612_40920_q81.py
python -B -S verify_zhao_xu_2612_40920_q81.py --mutate
python -B -S -O verify_zhao_xu_2612_40920_q81.py --mutate
```

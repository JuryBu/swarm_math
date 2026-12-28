# Conjecture 5.1 of Ababneh–Kahle (`arXiv:2602.10783v1`) and Conjecture 4.0.6 of Ababneh (2022): Typical Homology of Real Chain Complexes via Path Matching

## Result Summary

This directory contains a complete resolution of **Conjecture 5.1** of Ayat Ababneh and Matthew Kahle (*Random chain complexes of real vector spaces*, `arXiv:2602.10783v1`) and **Conjecture 4.0.6** of Ayat Ababneh's doctoral dissertation (*Random Chain Complexes*, Ohio State, 2022), together with an exact characterization of all highest-dimensional rank strata and a binary-polynomial optimizer:

- **Almost-Sure Total Betti Number (Theorem 1 — proves Ababneh 2022 Conj. 4.0.6 in general):** In the Hausdorff-measure model on chain complexes $0 \leftarrow V_0 \leftarrow \cdots \leftarrow V_n \leftarrow 0$ with $a_i = \dim V_i$, every highest-dimensional rank stratum achieves the exact same rank sum $\sum_{i=1}^n r_i = m$, where $m$ is the minimum vertex-cover weight of the dimension path $\{0,\dots,n\}$ (computed in $O(n)$ integer operations). Hence the almost-sure total Betti number is $\sum_i a_i - 2m$, and its excess above $|\chi|$ equals $2(\min(E, O) - m)$. (The converse fails: e.g., for $a=(2,2,2)$, both $(2,0)$ and $(1,1)$ attain maximum flow $m=2$, yet only $(1,1)$ is highest-dimensional.)
- **Interval Hall Criterion (Corollary 2):** Almost surely $\sum_i b_i = |\chi|$ if and only if every consecutive same-parity block $B = \{p, p+2, \dots, q\}$ in the smaller parity shore $P$ satisfies $\sum_{i\in B} a_i \le \sum_{j\in N(B)} a_j$.
- **Sharp Failure Thresholds for Conjecture 5.1 (Theorem 3):**
  - Under the **zero-extended** local inequalities ($a_i \le a_{i-1} + a_{i+1}$ for all $0 \le i \le n$ with $a_{-1} = a_{n+1} = 0$, matching [AK, Theorem 3.3]), $\sum_i b_i = |\chi|$ holds unconditionally for every nonnegative dimension vector of length **$n \le 6$** (counting arrows), and fails sharply at **$n = 7$**: the family $a = k(1, 1, 2, 1, 1, 2, 1, 1)$ ($k \ge 1$) has $\chi = 0$, deterministic excess $\sum_i b_i = 2k$ almost surely, and **four** highest-dimensional strata for odd $k$ (at $k=1$, all four strata have ambient dimension $11$, constraint Jacobian rank $5$, and tangent/orbit dimension $6$).
  - Under the **interior-only** inequalities ($0 \le i \le n-2$), failure occurs sharply at length **$n = 3$** via [AK]'s own example $(2, 1, 1, 2)$.
- **Signed Interval-Exchange Characterization & Binary-Polynomial Compressed-Slope DP (Theorems 4 & §5):** A feasible rank is top iff no feasible unit alternating interval change lowers $\sum b_i^2$, and unique iff none is neutral ($O(n^2)$ test). Alongside a direct reduction to Minoux's (1986) integer separable convex minimum-cost flow, a path-specific compressed step-$2$ slope-list DP constructs an optimizer in **$O((n+1)^2 \log(A+2))$** exact integer operations and enumerates all optimizers with polynomial delay.

**Attribution:** The dimension and square-norm identity $2d_r = \sum_i(a_i^2 - b_i^2)$ and component structure are due to De Concini--Strickland (1981) and Cukierman (2014, Props. 1, 3(b), 8, 14); rank-sum constancy across top strata was conjectured in Ababneh (2022, Conj. 4.0.6, proved for $n=2$ in Prop. 4.0.7); nonuniqueness and paired-equal capacities were analyzed by Kahle and Zaimi (MathOverflow 2023); general binary-polynomial solvability of integer separable convex flows is due to Minoux (1986).

## Contents

- [`proof.md`](proof.md): Self-contained mathematical proof covering both endpoint conventions, sharp $n=7$ family, interval-exchange optimality/uniqueness, compressed-slope DP, and complete attributions.
- [`verify_ababneh_kahle_random_chain.py`](verify_ababneh_kahle_random_chain.py): Primary zero-dependency pure Python 3.9 exact verifier (`3,535` vectors / `30,680` strata exhaustive validation, $n=7$ four top strata and scaled family, weighted cover, interval Hall, interval exchanges, compressed-slope DP, and `38` single-line mathematical mutation tests).
- [`verify_ababneh_kahle_referee.py`](verify_ababneh_kahle_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (exhaustive `9,840` vectors / `130,741` rank strata on capacities $\{0,1,2\}$ for $n=0\dots 7$, `347` explicit matrix/tangent-map constructions, `1,531` exchange strata, $k=2^{210}$ large-integer tests, and `34` single-line mathematical mutation tests; micro-version guard generalized from `(3,9,25)` to `(3,9)` for cross-platform CPython 3.9 portability with zero change to any mathematical logic).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_ababneh_kahle_random_chain.py
python -B -S -O verify_ababneh_kahle_random_chain.py

python -B -S verify_ababneh_kahle_referee.py
python -B -S -O verify_ababneh_kahle_referee.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_ababneh_kahle_random_chain.py` | `4b6fa7a13f8c7db6e3d2b275bd3431ce49cadd4f673c52b0861e65d5e2639269` | `1ed7f9850df8f2b9` | `38/38` |
| `verify_ababneh_kahle_referee.py` | `1a1d5334ed5434ca1053323882b2d66fdb17edc02d6e62731a04670d820f1352` | `ec312a9112598bc6` | `34/34` |

Total single-line physical mutations killed across both independent verifiers: **`72/72`**.

# Disproof of the $K_n / K_{1,n-1}$ Variance-Maximizer Suggestion, $\frac{\pi^2}{6}n^2$ Amplification, and Exact Odd-Order Minimizers (Question 8.6 in Geneson-Lu-Worley, arXiv:2612.35538v1)

## Target Problem
- **Source**: Jesse Geneson, Haojun Lu, and Kyle Worley, *Probabilistic metric dimension of graphs*, `arXiv:2612.35538v1` (submitted 20 December 2026, 33 pages; Def. 2.4 p. 5, Thm. 3.1 p. 6, Prop. 3.5 & Cor. 3.6 p. 8, Question 8.6 p. 30).
- **Question 8.6 (p. 30)**: *Which graphs of order $n$ minimize and maximize $\operatorname{Var}(M^\ast)$? For the standard notion, $K_n$ and $K_{1,n-1}$ have the same variance $\sum_{i=1}^{n-2} \frac{ni}{(n-i)^2}$, and small cases suggest that they are the maximizers.*

## Main Results
1. **Unconditional Disproof of the $K_n / K_{1,n-1}$ Maximizer Suggestion (Theorem 1)**: For **every** prime $q \equiv 1 \pmod 4$ with $q \ge 149$, the Paley twin-blowup-plus-marker graph $G_q$ of order $n = 2q + 1$ strictly exceeds $\operatorname{Var}(M(K_n)) = \operatorname{Var}(M(K_{1,n-1}))$ (proved via an analytic Poisson-clock tail for $q \ge 256$ plus exact rational bridge for all `9` primes in `[149, 241]`). Deleting `4` vertices from $P_{149}$ gives a strictly smaller explicit counterexample **$G_{291}$** of order $n = 291$ (coarse lower-bound gap in `[39.996705, 39.996706)`, strengthened true-gap lower bound **`>= 161.491847`**).
2. **Asymptotic $\frac{\pi^2}{6} n^2$ Variance Amplification (Theorem 2)**: The $r$-marker universal-vertex family $G_{q,r}^+$ satisfies $\lim_{q\to\infty}\operatorname{Var}(M(G_{q,r}^+))/n^2 = \sum_{j=1}^r j^{-2}$ (proved via the exact block-race bound $I_m \le 1/\sqrt{m+1}$), establishing $\limsup_{n\to\infty} \max_{|V(G)|=n}\operatorname{Var}(M(G))/n^2 \ge \pi^2/6$—at least $\frac{\pi^2}{\pi^2 - 6} \approx 2.5505$ times the $\frac{\pi^2}{6} - 1$ constant of $K_n$ and $K_{1,n-1}$.
3. **Unique Odd-Order Minimizers & Even Crossover (Theorem 3)**: For every odd $n \ge 5$, the odd cycle $C_n$ is the **unique** minimizer of both $\operatorname{Var}(M(G))$ and $\operatorname{Var}(M^e(G))$, attaining $n / (n-1)^2$ (with $P_3, C_3$ tying at $n = 3$). For even $n \ge 4$, no graph attains $n / (n-1)^2$, and $P_n$ beats $C_n$ for $n \in \{4, 6, 8, 10\}$ while $C_n$ strictly beats $P_n$ for all even $n \ge 12$.

*(Cross-reference: `results/255_geneson_lu_worley_tree_expectation_and_unique_odd_cycle_variance` previously established standard-notion odd-cycle minimality and $\dim \ge n - 2$ maximality; this entry adds the unconditional disproof of the $K_n / K_{1,n-1}$ maximizer suggestion in Theorem 1, the $\frac{\pi^2}{6}n^2$ asymptotic amplification in Theorem 2, and the edge-notion odd-order uniqueness and even-order crossover in Theorem 3.)*

## Files
- `proof.md`: Complete proof with analytic tail constants, exact rational finite bridge, order-$291$ coarse and strengthened bounds, block-race amplification proof, and odd-order minimizer proof.
- `verify_pdim_variance_q86.py`: Self-contained pure Python 3.9+ stdlib-only exact rational verifier (zero floats, zero bare `assert`, pure 7-bit ASCII, pure LF, `<=115` cols, zero `/`, `\`, `**`). Verifies analytic tail anchors, all `9` primes in `[149, 241]`, $G_{291}$ coarse and strengthened gaps, $G_{q,r}^+$ structures & absorbing-chain cross-checks, exact enumeration of all `1 + 2 + 6 + 21 + 112 + 853 = 995` unlabeled connected graphs on $2 \le n \le 7$, `10` built-in negative controls, and `10/10` true-source physical mutants under both normal and `-O` modes.

## Verification
```sh
python -B -S verify_pdim_variance_q86.py
python -B -S -O verify_pdim_variance_q86.py
```
Both runs exit `0` with identical byte-for-byte stdout and `10/10` physical mutants killed.

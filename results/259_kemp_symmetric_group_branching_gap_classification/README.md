# Strict Inequality Repair of Equation (3.36) and Complete Classification of Minimal Branching-Number Gaps (Kemp `arXiv:2612.39288v1`)

## Target Problem & Exact Scope

**Garreth Kemp (`arXiv:2612.39288v1`, p. 20, Equations (3.35)-(3.36), and p. 61, Appendix D.2.4)**:

For a non-trivial cycle-type partition $\tau = (\tau_1 \ge \dots \ge \tau_t \ge 2)$ with $|\tau| > p$, let $L = \min\{j : \sum_{i \le j} \tau_i \ge p\}$ and define the branching number $B(\tau) = |\tau| - t$. In proving the strict bound (3.35) ($m_{\max} = p - L < B(\tau)$), Equation (3.36) wrote $B(\tau) = p - L + \sum_{i=L+1}^t (\tau_i - 1) > p - L$ by invoking the erroneous prefix equality $\sum_{i=1}^L \tau_i = p$ (confusing the $p$ occupied points with full cycle lengths), which collapses to $B(\tau) = p - L$ whenever $L = t$ (e.g., $p = 7, \tau = (5, 3)$ in Appendix D.2.4, p. 61, where $\sum_{i=1}^2 \tau_i = 8 \ne 7$, $B(\tau) = 6$, and $p - L = 5$).

*(Exact scope & boundary: We confirm that Equation (3.36) fails as an equality (e.g. $p = 7, \tau = (5, 3)$, already listed as an input in Appendix D.2.4, has $B(\tau) = 6$, $p - L = 5$), prove the exact decomposition $B(\tau) - (p - L) = (\sum_{i \le L} \tau_i - p) + \sum_{i > L}(\tau_i - 1) \ge 1$ which rescues Equation (3.35) unconditionally, and completely classify all partitions achieving the minimal strict gap $B(\tau) - (p - L) = 1$. This repairs the proof step without invalidating Kemp's main theorem.)*

## Main Proposition (Exact Gap Decomposition & Minimal-Gap Classification)

For every integer $p \ge 2$ and every partition $\tau = (\tau_1 \ge \dots \ge \tau_t \ge 2)$ with $|\tau| > p$,
$$B(\tau) - (p - L) = \Bigl(\sum_{i=1}^L \tau_i - p\Bigr) + \sum_{i=L+1}^t (\tau_i - 1) \ge 1.$$
Moreover, equality $B(\tau) - (p - L) = 1$ holds **if and only if** $\tau$ belongs to one of two disjoint families:
1. **No tail ($L = t$)**: $|\tau| = p + 1$;
2. **Single transposition tail ($L = t - 1$)**: $\sum_{i=1}^{t-1} \tau_i = p$ and $\tau_t = 2$.

## Proof

Write $B(\tau) - (p - L) = (\sum_{i=1}^t \tau_i - t) - (p - L) = (\sum_{i=1}^L \tau_i - p) + \sum_{i=L+1}^t (\tau_i - 1)$. By definition of $L$, the prefix excess $E = \sum_{i=1}^L \tau_i - p \ge 0$, and every tail part satisfies $\tau_i \ge 2$, so $\tau_i - 1 \ge 1$. If $L < t$, the tail sum is $\ge 1$; if $L = t$, then $E = |\tau| - p \ge 1$. Hence the gap is always $\ge 1$. Equality $1$ forces either $(L = t, E = 1)$ (i.e., $|\tau| = p + 1$) or $(L < t, E = 0, \sum_{i>L}(\tau_i - 1) = 1)$, which forces $L = t - 1$, $\sum_{i=1}^{t-1} \tau_i = p$, and $\tau_t = 2$. $\square$

## Independent Zero-Float Verification

`verify_kemp_branching_gap_classification.py` enumerates all 9,064 pairs $(p, \tau)$ with $2 \le p \le 18$ and $p < |\tau| \le 20$ (parts $\ge 2$), verifies the exact gap decomposition, strict positivity $B(\tau) \ge p - L + 1$, exact equivalence of gap $1$ with the two classified families, confirms $p = 7, \tau = (5, 3)$ has gap $1$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_kemp_branching_gap_classification.py
python -B -S -O verify_kemp_branching_gap_classification.py
```

## Attribution & Source Note

The target preprint `arXiv:2612.39288v1` includes an author acknowledgment (Section 5 / Acknowledgments) noting the use of OpenAI's ChatGPT during manuscript and code preparation. All gap decompositions and finite partition checks here are proved and verified independently in exact integer arithmetic.

## References

1. Garreth Kemp, *Branching number, cycle types, and the large $n$ limit of conjugacy class sum products*, arXiv:2612.39288v1 [hep-th], 23 December 2026, 65 pp. (Equations (3.35)-(3.36) on p. 20; Appendix D.2.4 on p. 61). https://arxiv.org/abs/2612.39288

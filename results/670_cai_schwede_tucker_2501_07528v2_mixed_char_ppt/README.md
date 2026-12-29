# Exact Mixed-Characteristic Plus-Pure Thresholds on Regular Arithmetic Surfaces

## Summary

This directory resolves Questions 5.1 and 5.2 of H. Cai, S. Pande, E. Quinlan-Gallego, K. Schwede, and K. Tucker, *Plus-pure thresholds of some cusp-like singularities in mixed characteristic*, J. Commut. Algebra **18** (2026), no. 3, 263–281 (`doi:10.1216/jca.2026.18.263`, `arXiv:2501.07528v2`), determining the exact plus-pure thresholds of the two open binomials in the unramified two-dimensional regular local rings $R_p = \mathbb{Z}_p[\![x]\!]$:

$$\operatorname{ppt}(\mathbb{Z}_3[\![x]\!],\, x^3 + 27) = \frac{1}{2}, \qquad \operatorname{ppt}(\mathbb{Z}_2[\![x]\!],\, x^4 + 16) = \frac{3}{8}.$$

Both values lie strictly between the characteristic-$p$ $F$-pure threshold ($1/d$) and the characteristic-zero diagonal log canonical threshold ($2/d$) — namely $1/3 < 1/2 < 2/3$ and $1/4 < 3/8 < 1/2$ — so each binomial independently refutes the numerical dichotomy conjectured in Question 5.2. This sharpens the strict lower bound $> 1/3$ of Benozzo–Jagathese–Pandey–Ramírez-Moreno–Schwede–Sridhar (*Math. Z.* **313**, Art. 32, 2026) and the interval $0 < \operatorname{ppt} \le 1/2$ from Yamaguchi (`arXiv:2605.22419v1`, Theorem 5.18).

Key ingredients:

1. **Directed Parameter-Rectangle Colon Calculus in $C = R_p^+$**: Every finite collection of elements lies in a module-finite normal (hence Cohen–Macaulay) 2D local domain $S$, so parameter systems $(a,b)$ remain regular sequences in all larger finite extensions and satisfy $((a^A, b^B) : a^i b^j) = (a^{A-i}, b^{B-j})$ in $C$.
2. **Cubic Self-Similar Colon Recursion ($\operatorname{ppt} = 1/2$)**: Factoring $x^3 + 27$ into three branches with common residue tangent and $v_3(c_i) = 3/2$ gives cube-root shift sum $U = b_1 + b_2$ satisfying $U^3 + t^2 U = \rho V$ ($V$ a unit), making $(U,t)$ a parameter system with $(\mathfrak{m} C : z) = (U^2, t)C$. For $I_n = (t^{1/3^n}, U^{2/3^n})C$, absorbing the unit error yields $z^{1/3^{n+1}} \equiv E T^2 H^4 \pmod{(T^3, H^6)}$, so $(I_n : z^{1/3^{n+1}}) = I_{n+1}$ and $z^{2/3^{n+1}} \in I_n$. Iterating ternary digits $0.111\dots_3$ versus final digit $2$ squeezes $\operatorname{ppt}(R_3, x^3 + 27) = 1/2$.
3. **Quartic Paired-Branch Lowest-Cost Binomial Parity ($\operatorname{ppt} = 3/8$)**: Factoring $x^4 + 16$ into two pairs of roots with intra-pair valuation $2$ and inter-pair valuation $3/2$ isolates two minimum-cost corrections $\lambda^3 a$, giving grouped expansion $T^{4m-j}\lambda^{3j} D_j$ with $D_j \equiv \binom{2m}{j} a^j \pmod{\lambda}$. At $Q = 8, m = 3$, the sole edge term $j = 5$ has even $\binom{6}{5} = 6$, proving actual containment $f^{3/8} \in (2,x)C$; for $1/4 \le m/Q < 3/8$, $J = Q/2$ has odd $\binom{2m}{J}$, isolating a nonzero unit monomial in $(T^{4m-J+1}, \lambda^{3J+1})$ and proving nonmembership down to $3/8$.

## Contents

- `paper.md`: Complete, self-contained proof for both exact plus-pure thresholds and endpoint comparisons.
- `verify_mixed_char_ppt.py`: Exact offline pure-Python verifier checking cyclotomic valuations, cubic colon recursion, quartic parity certificates, binomial-valuation inequalities, and `29/29` physical single-line mutation kills.
- `independent_verify_mixed_char_ppt.py`: Independent zero-shared-code offline exact verifier checking sparse polynomial cyclotomic reductions, `4,315` binomial-valuation inequalities across $p \in \{2,3,5\}$, `11` quartic $(Q,m)$ parameter grids in full and isolating rectangles, 50-level ternary convergence, and `31/31` physical single-line mutation kills.

## Verification

Run both independent verifiers under Python 3.9+ (pure standard library, offline, byte-identical under `-B -S` and `-B -S -O`):

```bash
python -B -S verify_mixed_char_ppt.py
python -B -S verify_mixed_char_ppt.py --mutate
python -B -S independent_verify_mixed_char_ppt.py
python -B -S independent_verify_mixed_char_ppt.py --mutate
```

# Complete All-Degree Classification of Radial Transposition Quartics on Specht Modules and Unconditional Closure of Theorem B (`arXiv:2612.39568v1`)

## Target Problem & Exact Scope

In **Ricardo A. E. Mendes and Bach Tran** (`arXiv:2612.39568v1`, submitted 23 Dec 2026), Theorem 3 and Theorem B establish that for $d \ge 10$ and $n \ge 3$, every real orthogonal action of the symmetric group $S_d$ on $\mathbb{R}^n$ satisfies $\lambda_1^{S_d}(S^{n-1}) \le 4(n + 2)$, via the non-radiality of the transposition quartic $Q(x) = \sum_{\tau \text{ transposition}} \langle x, \tau x \rangle^2$ on non-1-dimensional real irreducible Specht modules $V_\lambda$.

We remove the $d \ge 10$ restriction completely and classify all degrees $d \ge 1$:

1. **All-Degree Radiality Classification for $Q(x)$ ($d \ge 2$)**: Among all non-1-dimensional real irreducible Specht modules $V_\lambda$ ($\dim V_\lambda > 1$) for all $d \ge 2$, the transposition quartic $Q(x)$ is radial **if and only if** $(d, \lambda) \in \{(3, (2, 1)), (4, (2, 2))\}$ (both 2-dimensional). Certified exhaustively over all 79 non-1-dimensional partitions for $2 \le d \le 9$ via exact character tables, spherical fourth-moment gap $\max(R, C) f(f+2) - \binom{d}{2}(2f + t^2)$, and exact invariant spherical harmonic dimensions $\dim \mathcal{H}_4^{S_d}(V_\lambda)$, matching the infinite tail for $d \ge 10$.
2. **Unconditional Closure of Theorem B for All $d \ge 1, n \ge 3$ and Exact Sharpness**: For every $d \ge 1$, every $n \ge 3$, and every real orthogonal action of $S_d$ on $\mathbb{R}^n$, $\lambda_1^{S_d}(S^{n-1}) \le 4(n + 2)$. Sharpness at $n = 3$ is achieved specifically by the **sign-twisted** 3-dimensional representation $S_4[2, 1, 1]$ (first non-constant invariant harmonic degree $4$, giving $\lambda_1 = 20 = 4(3+2)$), whereas the standard representation $S_4[3, 1]$ already carries a cubic invariant (degree $3$).
3. **Representation-Specific Alternating Group Degrees ($A_d, d \le 8$)**: Explicitly verified via exact character-theoretic Molien series (without conflating distinct irreducible representations): the icosahedral rotation representation of $A_5$ on $\mathbb{R}^3$ has minimal degree $6$ ($\lambda_1 = 42$), both 8-dimensional split real representations of $A_6$ have minimal degree $3$ ($\lambda_1 = 27$), while the 10-dimensional real irreducible representation of $A_6$ still requires degree $4$.

## Verification

Run `python -B -S verify_mendes_tran_2612_39568_all_d_specht.py` and `python -B -S -O verify_mendes_tran_2612_39568_all_d_specht.py` (standard library only, zero floating-point arithmetic, 18 physical source-level mutations verified and rejected).

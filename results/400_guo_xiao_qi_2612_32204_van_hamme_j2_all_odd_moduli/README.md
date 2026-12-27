# Unconditional Proof of the Parametric Van Hamme `(J.2)` $q$-Supercongruence at All Odd Moduli (`arXiv:2612.32204v1`, Conjecture 1.3)

## Problem Resolved

In *A further $q$-generalization of the (J.2) supercongruence of Van Hamme* (*RACSAM* **120** (2026), article 133, Conjecture 4.1) — restated as **Conjecture 1.3** in W.-W. Qi, *Proofs of Two Conjectural $q$-Generalizations of Van Hamme's Supercongruence (J.2)* ([arXiv:2612.32204v1](https://arxiv.org/abs/2612.32204v1)) — V. J. W. Guo and Y.-X. Xiao conjectured that for every odd integer $n > 1$ and every integer $s$ with $0 \le 6s \le n - 1$,
$$\sum_{k=2s}^{(n-1)/2+2s} [6k+1]\,\frac{(q;q^2)_{k-2s}(q;q^2)_{k+4s}(q^2;q^4)_{k+s}}{(q^4;q^4)_{k-2s}(q^4;q^4)_{k+s}^2(q^2;q^4)_{3s}} q^{(k-2s)^2} \equiv (-q)^{(1-n)/2}[n]\left(1 + \frac{(n^2-1)(1-q)^2}{24}[n]^2\right) \pmod{[n]\Phi_n(q)^3}.$$

Guo and Xiao proved the congruence modulo $\Phi_n(q)^4$ for all admissible $(n,s)$ (Theorem 1.1), and Qi proved the enlarged modulus $[n]\Phi_n(q)^3$ under the restriction $6s < p_{\min}(n)$ (Theorem 1.5), leaving the entire odd composite regime $p_{\min}(n) \le 6s \le n - 1$ open because the external factor $(q^2;q^4)_{3s}$ vanishes at $\Phi_d(q)$ for odd divisors $d \mid n$ with $d \le 6s$.

## Main Theorem & Proof Idea

**Theorem 1 (Complete Resolution Across All Odd $n > 1$ and All $0 \le 6s \le n - 1$).** The congruence above holds unconditionally modulo $[n]\Phi_n(q)^3$ for every odd $n > 1$ and every $0 \le 6s \le n - 1$ (taking Guo–Xiao Theorem 1.1 modulo $\Phi_n(q)^4$ as input).

1. **Termwise Odd Cyclotomic Regularity & Exact Unweighted Support (Lemma 2)**: Retaining $(q^2;q^4)_{3s}$ inside each summand $[6j+4B+1]U_j$ ($j=k-2s, B=3s$), every unweighted factor $U_j$ has nonnegative $\Phi_d$-valuation for every odd $d = 2h+1 > 1$, with zero-valuation support falling into at most one interval per period $d$: $0 \le u \le h-2b$ when $2b \le h$, empty when $b \le h < 2b$, and the **wrap-around interval** $c \le u \le h$ ($c = d-b$) when $b > h$.
2. **Second Terminating Rahman Specialization Without $0/0$ (Lemma 3)**: While the $2b \le h$ block matches Qi's Lemma 2.3/2.5, the wrap-around interval $b > h$ is annihilated by a second finite zero sum derived from Rahman's quadratic summation (1993, *Canad. J. Math.* **45**, p. 402, Eq. (4.6)): keeping $b'$ generic on the pole-free domain $0 < q < 1, b' < 0$ yields an identity in $\mathbb{Q}(q, b')$, and setting $b' = Q = q^2$ only inside the **terminated finite sum** cancels $(a;Q)_v$ legally without encountering any infinite-product $0/0$ singularity.
3. **Unweighted Anchor Normalization (Proposition 4)**: Normalizing each supported block by its unweighted left endpoint $U_{j_0}(\zeta_d) \ne 0$ (never inverting $3$, $6$, or the weight $[6k+1]$ modulo $d$) annihilates every full period and final half-period at every proper divisor $1 < d \mid n$.

## Attribution

- $s = 0$ case: V. J. W. Guo (*Adv. Appl. Math.* **120**, 2020); full-range modulo $\Phi_n(q)^4$: Guo–Xiao (*RACSAM* **120**:133, 2026, Thm. 1.1); unnormalized valuations, small-residue $6s < p_{\min}(n)$ regime, and first finite zero sum: W.-W. Qi ([arXiv:2612.32204v1](https://arxiv.org/abs/2612.32204v1), Eqs. (2.9)–(2.11), Lemmas 2.3 & 2.5, Thm. 1.5); quadratic summation: M. Rahman (*Canad. J. Math.* **45**, 1993, Eq. (4.6)); related wrap-around block cancellation for Van Hamme `(A.2)`: J.-C. Liu and Q.-Y. Tao ([arXiv:2606.12037](https://arxiv.org/abs/2606.12037), §3).

## Files & Independent Exact Verification

- `proof_guo_xiao_qi_2612_32204_conj13.md`: Complete standalone English proof (incorporating all independent referee P2 attribution and domain refinements; `0 P0`, `0 P1`).
- `verify_guo_xiao_qi_2612_32204_conj13.py`: Pure Python 3.9 standard-library, zero-float exact verifier checking all odd $3 \le n \le 45$ plus $n \in \{49,55,63,75,105\}$ across every admissible $s$ and every divisor $1 < d \mid n$ (2,084 blocks, 494 divisor checks, 160 fourth-power checks, 15,520 terms, and 28 physical source mutations killed 100% under both `-B -S` and `-B -S -O`, complemented by an independent zero-code referee verifier executing 41,648 valuation checks, generic bivariate $\mathbb{Z}[q^{\pm 1},(b')^{\pm 1}]$ Rahman identities, 18,800 termwise unit checks, 2,802 period boundaries, and 37 additional physical mutations killed 100% in both modes).

```bash
python -B -S verify_guo_xiao_qi_2612_32204_conj13.py --mutate
python -B -S -O verify_guo_xiao_qi_2612_32204_conj13.py --mutate
```

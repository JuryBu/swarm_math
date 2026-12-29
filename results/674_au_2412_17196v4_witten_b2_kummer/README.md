# Two Kummer Congruences for the Witten Zeta Values of Type $B_2$

## Summary

This directory resolves Conjectures 4.7A and 4.7B of Kam Cheong Au, *On single-variable Witten zeta functions of rank two and three*, `arXiv:2412.17196v4` (2026) — proving both the $3$-adic and $2$-adic unit assertions and all-parameter Kummer congruences for the negative odd integer values $X_n = \xi_{B_2}(1 - 2n)$ of the rank-$2$ type-$B_2$ Witten zeta function $\xi_{B_2}(s) = \sum_{x,y \ge 1} [xy(x+y)(x+2y)]^{-s}$:

1. **Ternary ($3$-adic) Kummer Congruence (Conjecture 4.7A)**: For every $n \ge 1$, $U_n = 3^{2-2n}\xi_{B_2}(1-2n) \in \mathbb{Z}_3^\times$ is a $3$-adic unit, and for all $m \ge 2$ and $n > \lfloor m/2 \rfloor$ (equivalently $2n - 1 \ge m$),
   $$U_{n + 3^{m-2}} \equiv U_n \pmod{3^m}.$$
2. **Binary ($2$-adic) Kummer Congruence (Conjecture 4.7B)**: For every $n \ge 1$, $W_n = 2^{3n+3} n \frac{(3n)!}{(n!)^2} \xi_{B_2}(1-2n) \in \mathbb{Z}_2^\times$ is a $2$-adic unit, and for all $m \ge 3$ and $n > \lfloor (m+1)/4 \rfloor$ (equivalently $4n - 2 \ge m$),
   $$W_{n + 2^{m-1}} \equiv W_n \pmod{2^m}.$$

*(The quinary type-$G_2$ analogue, Conjecture 4.7C, is explicitly left open and not claimed here.)*

Key contributions:

1. **Bounded Alternating $3$-Adic Measure & Removable Moving Denominators**: Converting Au's Theorem 4.1 Bernoulli convolution via a bounded $\mathbb{Z}_3$-valued alternating measure $\mu$ and splitting at the three roots $\{0, -x, -x/2\}$ of $P(x,y)$ produces a Tate restricted power series $H \in \mathbb{Z}_3\langle T \rangle$ approximating $U_n$ with exponential precision $v_3(U_n - H(n)) \ge 2n - 1$ for all $n \ge 1$. All moving denominators cancel identically by the residue theorem on $\mathbb{P}^1$ (unit branch) and a degree bound (non-unit branch).
2. **Finite Rational Certificate for the Shortened Period $3^{m-2}$**: Three finite residue tables over $k \in \{2\dots 10\}$ ($\bmod\,9$), $\{2\dots 28\}$ ($\bmod\,27$), and $\{3\dots 11\}$ ($\bmod\,81$) — generated purely rationally without transcendental evaluations — prove $H'(t) \equiv 0 \pmod 9$ everywhere on $\mathbb{Z}_3$ via 1-Lipschitz continuity, explaining the shortened $3^{m-2}$ period for all $m \ge 4$ while sealing $m = 2, 3$ and the low-$n$ boundary unconditionally.
3. **Exact $2$-Adic Convolution Valuation**: Decomposing the Bernoulli convolution via $J_a = 2(1-2^{a-1})B_a$ and partial-fraction integrals yields the exact equality $v_2(S_n C) = 4n - 2$, isolating the dominant boundary term $S_n M = 4(2n-1)!!(1+2^{4n-1})\zeta(1-K)$ and giving the sharp threshold $m \le 4n - 2$.

## Contents

- `manuscript.md`: Complete, self-contained proof of Conjectures 4.7A and 4.7B with reproducible finite rational certificate tables and literature positioning relative to Furusho–Komori–Matsumoto–Tsumura (2017) and Rutard (2026).
- `verify_witten_b2_kummer.py`: Exact offline pure-Python verifier checking Bernoulli/Witten values, finite anchor certificates, polar moments, convolution valuations, and `30/30` physical single-line mutation kills.
- `independent_verify_witten_b2_kummer.py`: Independent zero-shared-code offline exact verifier computing Bernoulli numbers from Entringer triangles, directly evaluating the mod-$9$ rectangular $3$-adic integral for $H(n)$ ($v_3(U_n - H(n)) = 2n-1$ exact for $n=1\dots 9$), verifying exact $3$-adic and $2$-adic units, convolution equality, and congruences continuously through $n \le 90$ and at sparse edges up to $n = 262$ ($3$-adic $m=7$, $2$-adic $m=8,9$), and passing `34/34` physical single-line mutation kills.

## Verification

Run both independent verifiers under Python 3.9+ (pure standard library, offline, byte-identical under `-B -S` and `-B -S -O`):

```bash
python -B -S verify_witten_b2_kummer.py
python -B -S verify_witten_b2_kummer.py --mutate
python -B -S independent_verify_witten_b2_kummer.py
python -B -S independent_verify_witten_b2_kummer.py --mutate
```

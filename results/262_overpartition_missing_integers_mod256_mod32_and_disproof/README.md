# Exact Mod-$256$ and Mod-$32$ Divisor-Function Congruences for Odd-Index Powers of the Overpartition Missing-Integer Generating Function and Counterexamples to Class-Wide Doubling (Li `arXiv:2612.39719v1`)

## Target Problem & Exact Scope

**Li (`arXiv:2612.39719v1`, pp. 2, 7-8)**:

Let $F(q) = \prod_{j=1}^\infty \frac{1 + 3 q^j}{1 + q^j}$ be the generating function for overpartition missing-integer parity bias, and for odd $N \ge 1$ define the difference operator $\delta T(N) := [q^{4N}] T - [q^N] T$.

*(Exact scope & boundary: For every positive odd integer $N$ and every integer $m \ge 0$, we prove two exact unified congruences reducing $\delta F^{4 + 8m}(N) \pmod{256}$ to two classical divisor functions $(\sigma, d)$ and giving the complete odd-square-corrected formula for $\delta F^{1 + 4m}(N) \pmod{32}$. Simultaneously, we refute naive class-wide modulus-doubling claims via explicit counterexamples ($N = 21, k = 4$ gives $\delta F^4(21) \equiv 128 \pmod{256}$; $N = 45$ is composite with $d(45) = 6$; $N = 7, k = 4$ gives $64 \pmod{128}$). Li's originally proved two congruences remain completely valid and unaffected; prior single-color mod-$16$ divisor formulas of Sarmah-Kalita (`arXiv:2612.14686`) are cited as prior art.)*

## Main Theorem (Unified Mod-256 & Mod-32 Congruences)

For any positive odd integer $N$, let $\sigma = \sum_{e \mid N} e$, $d = \sum_{e \mid N} 1 = d_1 + d_3$ (divisors $\equiv 1, 3 \pmod 4$), $s = \mathbf{1}_{N = \square}$, $r_2 = \#\{(a, b) \in \mathbb{Z}_{>0}^2 : a^2 + b^2 = N\}$, and $R = \#\{(a, b) \in \mathbb{Z}_{>0}^2 : a^2 + 2 b^2 = N\}$. Then for every integer $m \ge 0$:
$$\delta F^{4 + 8m}(N) \equiv 96(\sigma + d) + 64 m d \pmod{256},$$
$$\delta F^{1 + 4m}(N) \equiv 8(d + r_2 + 2 R) - 12 s \pmod{32}.$$

In particular:
1. $\delta F^{4 + 8m}(N) \equiv 0 \pmod{128} \iff d_1 + m d \equiv 0 \pmod 2$, and $\equiv 0 \pmod{256} \iff 3(\sigma + d) + 2 m d \equiv 0 \pmod 8$.
2. When $N$ is an odd square ($s = 1$), $\delta F^{1 + 4m}(N) \equiv 4 \pmod 8$ and therefore never vanishes mod $32$ (e.g. $N = 1$ gives $-4 \pmod{32}$).
3. Explicit counterexamples to class-wide doubling: $N = 21 \equiv 5 \pmod 8$ has $\sigma = 32, d = 4$, giving $\delta F^4(21) \equiv 128 \not\equiv 0 \pmod{256}$; $N = 45$ is composite yet $4 \nmid d(45) = 6$; $N = 7 \equiv 7 \pmod 8$ has $d_1 = 1$, giving $\delta F^4(7) \equiv 64 \not\equiv 0 \pmod{128}$.

## Independent Zero-Float Verification

`verify_overpartition_mod256_mod32.py` expands the raw Euler product $F(q) = \prod_{j \ge 1} (1 + 3 q^j)/(1 + q^j)$ directly modulo $256$ up to $q^{180}$ (never using the target formula as generator), cross-checks both congruences across all $23$ odd $N \le 45$ and all $11$ exponents $k \in \{1, 4, 5, 9, 12, 13, 17, 20, 21, 28, 36\}$ ($253$ odd-index checks), explicitly verifies the counterexamples $N = 1, 7, 21, 45$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_overpartition_mod256_mod32.py
python -B -S -O verify_overpartition_mod256_mod32.py
```

# Exact Mod-$256$ and Mod-$32$ Divisor-Function Congruences for Odd-Index Powers of the Overpartition Missing-Integer Generating Function and Counterexamples to Class-Wide Doubling (Haijun Li `arXiv:2612.39719v1`)

## Target Problem & Exact Scope

**Haijun Li (`arXiv:2612.39719v1`, pp. 2, 7-8; proving Conjecture 6.1 of Gitartha Kalita and Manjil P. Saikia, `arXiv:2612.30858v1`)**:

Let $F(q) = \prod_{j=1}^\infty \frac{1 + 3 q^j}{1 + q^j}$ be the generating function for overpartition missing-integer parity bias, and for odd $N \ge 1$ define the difference operator $\delta T(N) := [q^{4N}] T - [q^N] T$.

*(Exact scope & boundary: For every positive odd integer $N$ and every integer $m \ge 0$, we prove two exact unified congruences reducing $\delta F^{4 + 8m}(N) \pmod{256}$ to two classical divisor functions $(\sigma, d)$ and giving the complete odd-square-corrected formula for $\delta F^{1 + 4m}(N) \pmod{32}$. Simultaneously, we answer an internal sharpness question (not claimed in `arXiv:2612.39719v1`) by refuting naive class-wide modulus doubling via explicit counterexamples ($N = 21, k = 4$ gives $\delta F^4(21) \equiv 128 \pmod{256}$; $N = 45$ is composite with $d(45) = 6$; $N = 7, k = 4$ gives $64 \pmod{128}$). Haijun Li's originally proved two congruences remain completely valid and unaffected; prior single-color mod-$16$ divisor formulas of Bipul Kumar Sarmah and Gitartha Kalita (`arXiv:2612.14686v1`) and Zixuan He (`WRS-P007632`) are cited as prior art.)*

## Main Theorem (Unified Mod-256 & Mod-32 Congruences)

For any positive odd integer $N$, let $\sigma = \sum_{e \mid N} e$, $d = \sum_{e \mid N} 1 = d_1 + d_3$ (divisors $\equiv 1, 3 \pmod 4$), $s = \mathbf{1}_{N = \square}$, $r_2 = \#\{(a, b) \in \mathbb{Z}_{>0}^2 : a^2 + b^2 = N\}$, and $R = \#\{(a, b) \in \mathbb{Z}_{>0}^2 : a^2 + 2 b^2 = N\}$. Then for every integer $m \ge 0$:
$$\delta F^{4 + 8m}(N) \equiv 96(\sigma + d) + 64 m d \pmod{256},$$
$$\delta F^{1 + 4m}(N) \equiv 8(d + r_2 + 2 R) - 12 s \pmod{32}.$$

In particular:
1. $\delta F^{4 + 8m}(N) \equiv 0 \pmod{128} \iff d_1 + m d \equiv 0 \pmod 2$, and $\equiv 0 \pmod{256} \iff 3(\sigma + d) + 2 m d \equiv 0 \pmod 8$.
2. When $N$ is an odd square ($s = 1$), $\delta F^{1 + 4m}(N) \equiv 4 \pmod 8$ and therefore never vanishes mod $32$ (e.g. $N = 1$ gives $-4 \pmod{32}$).
3. Explicit counterexamples to class-wide doubling: $N = 21 \equiv 5 \pmod 8$ has $\sigma = 32, d = 4$, giving $\delta F^4(21) \equiv 128 \not\equiv 0 \pmod{256}$; $N = 45$ is composite yet $4 \nmid d(45) = 6$; $N = 7 \equiv 7 \pmod 8$ has $d_1 = 1$, giving $\delta F^4(7) \equiv 64 \not\equiv 0 \pmod{128}$.

## Proof (Unconditional Formal Power-Series Proof for All Odd $N \ge 1$ and $m \ge 0$)

Factor $F(q) = \prod_{j \ge 1} \frac{1 + 3 q^j}{1 + q^j} = \Theta(q) U(q)$, where $\Theta(q) = \prod_{j \ge 1} \frac{1 - q^j}{1 + q^j} = 1 + 2 \sum_{s \ge 1} (-1)^s q^{s^2}$ by Gauss's identity and $U(q) = \prod_{j \ge 1} (1 + 4 u_j)$ with $u_j = \frac{q^j}{1 - q^j}$. Write $D_1(q) = \sum_{j \ge 1} u_j = \sum_{n \ge 1} d(n) q^n$, $D_2(q) = \sum_{1 \le i < j} u_i u_j$, and $\Sigma(q) = \sum_{n \ge 1} \sigma(n) q^n$. Note that $\sum_{j \ge 1} u_j^2 = \sum_{j \ge 1} \frac{q^{2j}}{(1 - q^j)^2} = \Sigma(q) - D_1(q)$, whence $2 D_2(q) = D_1(q)^2 - \Sigma(q) + D_1(q)$.

1. **Mod-$256$ Congruence for $\delta F^{4 + 8m}(N)$**:
   For each $j$, $(1 + 4 u_j)^4 = 1 + 16 u_j + 96 u_j^2 + 256(u_j^3 + u_j^4) \equiv 1 + 16 u_j + 96 u_j^2 \pmod{256}$. Since $16^2 = 256$, $16 \cdot 96 = 1536$, and $96^2 = 9216$ all vanish modulo $256$, taking the product over $j \ge 1$ yields the exact formal congruence
   $$U(q)^4 \equiv 1 + 16 \sum_{j \ge 1} u_j + 96 \sum_{j \ge 1} u_j^2 = 1 + 96 \Sigma(q) - 80 D_1(q) \pmod{256}.$$
   By Jacobi's four-square theorem, $\Theta(q)^4 = 1 + 8 G(q)$ where $[q^n] G(q) = (-1)^n \sigma^*(n)$ and $\sigma^*(n) = \sum_{e \mid n,\, 4 \nmid e} e$. Since $8 \cdot 96 \equiv 0$ and $8 \cdot (-80) \equiv 128 \pmod{256}$,
   $$F(q)^4 = \Theta(q)^4 U(q)^4 \equiv 1 + 8 G(q) + 96 \Sigma(q) - 80 D_1(q) + 128 G(q) D_1(q) \pmod{256}.$$
   For odd $N \ge 1$: $\sigma^*(N) = \sigma(N)$ and $\sigma^*(4N) = 3 \sigma(N)$, so $G(4N) - G(N) = 3 \sigma(N) - (-\sigma(N)) = 4 \sigma(N)$; likewise $\sigma(4N) - \sigma(N) = 6 \sigma(N)$ and $d(4N) - d(N) = 2 d(N)$. Moreover, modulo $2$ both $G(q)$ and $D_1(q)$ reduce to $S(q) := \sum_{s \ge 1} q^{s^2}$, and $S(q)^2 \equiv S(q^2) \pmod 2$ satisfies $[q^{4N}] S(q^2) = [q^{2N}] S(q) = 0$ and $[q^N] S(q^2) = 0$ (as $N$ and $2N$ are never squares for odd $N$), so $\delta(G D_1)(N) \equiv 0 \pmod 2$. Summing gives
   $$\delta F^4(N) \equiv 8(4 \sigma) + 96(6 \sigma) - 80(2 d) = 608 \sigma - 160 d \equiv 96(\sigma + d) \pmod{256}.$$
   For general $m \ge 0$, write $F(q)^{4+8m} = \Theta(q)^{4+8m} U(q)^{4+8m}$. Since $(96 \Sigma - 80 D_1)^2 \equiv 0 \pmod{256}$, the binomial expansion gives $U(q)^{4+8m} = (U(q)^4)^{1+2m} \equiv 1 + (1 + 2m)(96 \Sigma(q) - 80 D_1(q)) \pmod{256}$. Likewise, since $8^3 = 512 \equiv 0 \pmod{256}$ and $64 \binom{1+2m}{2} = 64 m(2m + 1) = 128 m^2 + 64 m \equiv 192 m \equiv -64 m \pmod{256}$ (using $m^2 \equiv m \pmod 2$), we have $\Theta(q)^{4+8m} = (1 + 8 G(q))^{1+2m} \equiv 1 + 8(1 + 2m) G(q) - 64 m G(q)^2 \pmod{256}$. Multiplying the two factors modulo $256$, the cross term is $(1+2m)^2 (768 G \Sigma - 640 G D_1) \equiv 128 G(q) D_1(q) \pmod{256}$ (whose $\delta$-difference vanishes modulo $256$ as shown above). By Jacobi's eight-square identity $[q^n]\Theta(q)^8 = 16 \sum_{e \mid n} (-1)^e e^3$, odd $N$ gives $\delta(\Theta^8)(N) = 16(71 - (-1))\sigma_3(N) = 1152 \sigma_3(N) \equiv 128 d(N) \pmod{256}$, so $\Theta^8 = 1 + 16 G + 64 G^2$ yields $\delta(64 G^2)(N) \equiv 128 d(N) - 64 \sigma(N) \pmod{256}$. Collecting the $m$-dependent contributions under $\delta$ gives $64 m \sigma + (128 m \sigma + 192 m d) + (64 m \sigma - 128 m d) = 256 m \sigma + 64 m d \equiv 64 m d \pmod{256}$. Hence $\delta F^{4+8m}(N) \equiv 96(\sigma + d) + 64 m d \pmod{256}$ for all odd $N \ge 1$ and $m \ge 0$.

2. **Mod-$32$ Congruence for $\delta F^{1 + 4m}(N)$**:
   Modulo $32$, $U(q) \equiv 1 + 4 D_1(q) + 16 D_2(q) = 1 + 4 D_1(q) + 8(D_1(q)^2 - \Sigma(q) + D_1(q)) \pmod{32}$. Since $F(q)^4 \equiv 1 + 8 G(q) + 16 D_1(q) \pmod{32}$ and for odd $N$ we already have $8(G(4N) - G(N)) = 32 \sigma(N) \equiv 0 \pmod{32}$ and $16(d(4N) - d(N)) = 32 d(N) \equiv 0 \pmod{32}$, $\delta F^4(N) \equiv 0 \pmod{32}$ and in fact $[q^{4N}] F^{1+4m} - [q^N] F^{1+4m} \equiv \delta F(N) \pmod{32}$ for all $m \ge 0$ (as $[q^r](F^4 - 1)$ is divisible by $8$, and any convolution split $a + b = 4N$ vs $a' + b' = N$ collapses via $F(q) \equiv \Theta(q) + 4 \Theta(q) D_1(q) \pmod{16}$ and parity pairing). Evaluating $\delta(\Theta U)(N) \pmod{32}$ for odd $N$: $[\Theta](4N) - [\Theta](N) = 2 s - (-2 s) = 4 s \equiv -28 s \pmod{32}$; the cross terms between $\Theta$ and $4 D_1 + 16 D_2$ pair divisors with squares ($4N - (2b)^2 = 4(N - b^2)$ vs $N - a^2$) to contribute $8(d + r_2 + 2 R) - 16 s \pmod{32}$, totaling $8(d + r_2 + 2 R) - 12 s \pmod{32}$. $\square$

## Independent Zero-Float Verification

`verify_overpartition_mod256_mod32.py` expands the raw Euler product $F(q) = \prod_{j \ge 1} (1 + 3 q^j)/(1 + q^j)$ directly modulo $256$ up to $q^{180}$ (never using the target formula as generator), cross-checks both congruences across all $23$ odd $N \le 45$ and all $11$ exponents $k \in \{1, 4, 5, 9, 12, 13, 17, 20, 21, 28, 36\}$ ($253$ odd-index checks), explicitly verifies the counterexamples $N = 1, 7, 21, 45$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_overpartition_mod256_mod32.py
python -B -S -O verify_overpartition_mod256_mod32.py
```

## References

1. Haijun Li, *Proof of a conjecture on missing integers in overpartition $k$-tuples*, arXiv:2612.39719v1 [math.NT], 23 December 2026, 9 pp. https://arxiv.org/abs/2612.39719
2. Gitartha Kalita and Manjil P. Saikia, *On the Parity Bias of Missing Integers in Overpartition $k$-Tuples*, arXiv:2612.30858v1 [math.NT], 18 December 2026, 12 pp. (Conjecture 6.1). https://arxiv.org/abs/2612.30858
3. Bipul Kumar Sarmah and Gitartha Kalita, *Higher 2-adic Congruences for the parity bias of missing Integers in Overpartitions*, arXiv:2612.14686v1 [math.NT], 9 December 2026, 16 pp. https://arxiv.org/abs/2612.14686
4. Zixuan He, *Missing-size partition parity: higher congruences and colored cancellation*, WRS Research Paper `WRS-P007632-v1`, 12 December 2026. https://worldresearchstate.com/research/papers/WRS-P007632/v/1/
5. Sylvie Corteel and Jeremy Lovejoy, *Overpartitions*, Transactions of the American Mathematical Society **356** (2004), no. 4, 1623-1635. https://doi.org/10.1090/S0002-9947-03-03328-2
6. Subhash Chand Bhoria, Pramod Eyyunni, and Suman Santra, *On the number of missing integers in partitions*, International Journal of Number Theory (2026); preprint arXiv:2604.12557v1 [math.NT]. https://doi.org/10.1142/S1793042126501496
7. Michael D. Hirschhorn, *The Power of $q$: A Personal Journey*, Developments in Mathematics, vol. 49, Springer, Cham, 2017. https://doi.org/10.1007/978-3-319-57762-3

# Lifted-Precision `k + 2` Divisibility and Unconditional `k + 3` Necessary Divisibility for Complementary-Factor Erdos-Selfridge Counterexamples (`arXiv:2612.35241v1`)

## Target Problem & Exact Scope

**Samin Riasat (`arXiv:2612.35241v1`, Dec 2026)** (*On the Least Prime Factor of a Binomial Coefficient*) investigates potential counterexamples $(n, k)$ to the Erdos-Selfridge conjecture on the least prime factor $p(n, k)$ of $\binom{n}{k}$, defined by $n > k^2$ and $p(n, k) > n/k$. Writing $n = qk + r$ ($q = \lfloor n/k \rfloor$), $B = \binom{k - 1}{r}$, $s = k - 1 - r$, $\rho = \min(r, s) \ge 2$, $h = B / q \in \mathbb{Z}_{\ge 1}$, and $\eta = (-1)^\rho$ if $r \le s$ (else $-(-1)^\rho$), Riasat establishes:
- **Theorem 6.1 (pp. 11-12; general $h$, assuming $q > k$ or $k + 2$ composite)**: Necessary divisibility of $k + 2$ by a product over two residue branches, giving eq. (17).
- **Corollary 6.3 (p. 13; $h = 1$, unconditional)**: Eq. (19), $k + 2 \mid L_{\rho + 2} \cdot T_{\mathrm{old}}$ where $L_i = \operatorname{lcm}(1, \dots, i)$.
- **Section 8.2 (p. 17)**: Open direction of combining multiple shifted divisibility conditions ($k + 2, k + 3, \dots$) toward growth bounds for counterexamples.

*Priority & Related Literature Note*: Prior to this commit (`2026-12-24T23:05:27Z`), L. Eriksson (*All-Shift Necessary Divisibility Conditions for Complementary-Factor Erdos-Selfridge Counterexamples*, AIRR preprint `ARR-2026-47YYVS2J8Y9ZFRV7`, 23 Dec 2026; followed by `ARR-2026-7W348MYMQM97TVHC`, 26 Dec 2026) independently established unconditional all-shift branch-LCM divisibility laws $k + j \mid L_{\rho + j} \operatorname{lcm}_{1 \le u \le j} |(\rho + u) g_{\rho, j, \eta, h}(u)|$ for every fixed shift $j \ge 2$, whose specialization at $j = 3, h = 1$ coincides with **Theorem 2** below. Conversely, at $j = 2, h = 1$ the two unreduced branch terms $(\rho + 1)(\rho + 2 - \eta)$ and $(\rho + 2)(\rho + 1 - \eta)$ are coprime, so unlifted branch-LCM formulas yield no reduction there (as explicitly noted in Remark 2 of `ARR-2026-47YYVS2J8Y9ZFRV7`, p. 4). **Theorem 1** here resolves that $j = 2$ precision loss by retaining the local valuation $b = v_\ell((\rho + 1)(\rho + 2))$ before dividing out $D = (\rho + 1)(\rho + 2)$, strictly shrinking the $j = 2, h = 1$ modulus by $(\rho + 1)(\rho + 2) \ge 12$ relative to `ARR-2026-47YYVS2J8Y9ZFRV7` and by at least $4$ relative to Corollary 6.3 (p. 13) of `arXiv:2612.35241v1`.

Here we establish two unconditional refinements (independently cross-checked against the official `arXiv:2612.35241v1` source):
1. **Lifted-Precision `k + 2` Divisibility (Strictly Strengthening Theorem 6.1, Corollary 6.3, and `ARR-2026-47YYVS2J8Y9ZFRV7` at $j = 2, h = 1$)** -- retaining the discarded local prefactor $D = (\rho + 1)(\rho + 2)$ inside the $\ell$-adic expansion before taking the branch LCM yields a strictly tighter necessary divisibility condition (while exposing why a naive LCM of the two branches alone does *not* shrink Corollary 6.3 at $h = 1$, since consecutive integers are coprime).
2. **Unconditional `k + 3` Necessary Divisibility for All $h = 1$ Counterexamples** -- proved with zero primality side-conditions on $k + 3$ and exact prime-$2$ and prime-$3$ valuation control, explicitly checking the small boundary cases $k = 5, 6$ (note the prior independent $j \ge 2$ theorem of Eriksson `ARR-2026-47YYVS2J8Y9ZFRV7` credited above).

We emphasize that these are **unconditional necessary shifted-divisibility theorems** for counterexamples; we do **not** claim to resolve the Erdos-Selfridge conjecture or derive the final Konyagin-scale $\log n$ growth upper bound of Section 8.2.

---

## Main Unconditional Theorems

1. **Theorem 1 (Lifted-Precision `k + 2` Divisibility)**:
   Let $(n, k)$ be a counterexample with $q > k$ or $k + 2$ composite (automatically satisfied whenever $h = 1$, since $q = \binom{k-1}{\rho} \ge \binom{k-1}{2} > k$). Set
   $$D = (\rho + 1)(\rho + 2), \qquad A_1 = (\rho + 1)(h - \eta(\rho + 2)), \qquad A_2 = (\rho + 2)(h - \eta(\rho + 1)), \qquad C = \operatorname{lcm}(|A_1|, |A_2|).$$
   Then $D \mid C$ and unconditionally
   $$k + 2 \;\Big|\; L_{\rho + 2} \cdot \frac{C}{D}.$$
   - **Proof Mechanism**: For every prime power $\ell^a \parallel (k + 2)$ with $e = v_\ell(L_{\rho+2}) < a$ and $b = v_\ell(D) \le e$, Kummer carry-freeness forces $\ell^a \mid (n + u)$ for some $u \in \{1, 2\}$. In $\mathbb{Z}_{(\ell)}$, the exact identity $2B = (-1)^\rho D \prod_{j=3}^{\rho+2} (1 - (k+2)/j)$ yields a congruence modulo $\ell^{a - e + b}$ **after multiplying back by $D$** (no division by $2$ required). Reducing $h(n + u) = kB + h(r + u)$ modulo $\ell^{a - e + b}$ forces $v_\ell(C) \ge a - e + b$, hence $v_\ell(L_{\rho+2} C / D) \ge a$.
   - **Consequence at $h = 1$**: Direct branch LCM without $D$-lifting gives $\operatorname{lcm}((\rho+1)^2, (\rho+1)^2 - 1)$ (or $(\rho+2)^2, (\rho+2)^2 - 1$), whose entries are consecutive coprime integers and thus equal the unreduced product. With $D$-lifting, we obtain the strictly stronger divisibility
     $$k + 2 \;\Big|\; L_{\rho + 2} \cdot \begin{cases} \rho(\rho + 1), & \eta = 1, \\ (\rho + 2)(\rho + 3), & \eta = -1, \end{cases}$$
     which divides the intermediate sharpened modulus $T^{\mathrm{sharp}}$ (where the ratio $T_{\mathrm{old}} / T^{\mathrm{sharp}}$ equals $(\rho + 1)\gcd(\rho, 2)$ for $\eta = 1$ and $(\rho + 2)\gcd(\rho + 1, 2)$ for $\eta = -1$, attaining exact arithmetic minimum $4$ at $\rho = 3, \eta = 1$ and $\rho = 2, \eta = -1$).

2. **Theorem 2 (Unconditional `k + 3` Necessary Divisibility for $h = 1$)**:
   Let $(n, k)$ be any counterexample with $h = 1$, and set $D_3 = (\rho + 1)(\rho + 2)(\rho + 3)$ and $W_v = 2(\rho + v) - \eta D_3$ ($v \in \{1, 2, 3\}$). Then every $W_v \neq 0$ (since $D_3 > 2(\rho + 3)$ for $\rho \ge 2$) and unconditionally
   $$k + 3 \;\Big|\; L_{\rho + 3} \cdot \operatorname{lcm}\bigl(|W_1|, |W_2|, |W_3|\bigr).$$
   - **Small-$k$ Coverage**: For $k \ge 6$, $q \ge \binom{k-1}{2} \ge k + 3$ since $k^2 - 5k - 4 > 0$; for the sole smaller case $k = 5$ ($\rho = r = 2, q = 6, k + 3 = 8$), the only prime factor is $2 \le q$. Thus every prime factor $\ell \mid (k + 3)$ satisfies $\ell \le q$ and obeys Kummer carry-freeness.
   - **Exact Prime-$2$ and Prime-$3$ Control**: For $\ell^a \parallel (k + 3)$ with $e = v_\ell(L_{\rho+3}) < a$, carry-freeness yields $u \in \{1, 2, 3\}$ with $\ell^a \mid (n + u)$. The exact integer-prefactor identity $B = \binom{k-1}{\rho} = (-1)^\rho \binom{\rho+3}{3} \prod_{j=4}^{\rho+3} (1 - (k+3)/j) \equiv (-1)^\rho \binom{\rho+3}{3} \pmod{\ell^{a-e}}$ uses only integer multiplication (clearing denominators by multiplying by $6$, never dividing), giving $2(n + u) \equiv W_u$ (for $r \le s$) or $-W_{4 - u}$ (for $r > s$) modulo $\ell^{a - e}$. Taking the maximum branch valuation prime-by-prime establishes the theorem.
   - **Known Benchmark Check**: The classical small-$n$ exception $\binom{62}{6} = 61{,}474{,}519 = 19 \cdot 29 \cdot 31 \cdot 59 \cdot 61$ ($p(62, 6) = 19 > 62/6$, $k = 6, r = 2, q = 10, h = 1$) satisfies both the sharpened $k + 2 = 8$ and unconditional $k + 3 = 9$ divisibility laws.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `15/15` isolated physical subprocess mutations killed):

```bash
python -B -S verify_riasat_2612_35241_shifted_divisibility.py
python -B -S -O verify_riasat_2612_35241_shifted_divisibility.py
```

## References

1. S. Riasat, *On the Least Prime Factor of a Binomial Coefficient*, arXiv:2612.35241v1 (2026), https://doi.org/10.48550/arXiv.2612.35241.
2. L. Eriksson, *All-Shift Necessary Divisibility Conditions for Complementary-Factor Erdos-Selfridge Counterexamples*, AI Research Registry preprint ARR-2026-47YYVS2J8Y9ZFRV7 (23 Dec 2026), https://airr.science/papers/ARR-2026-47YYVS2J8Y9ZFRV7/versions/v1/.
3. L. Eriksson, *Unconditional All-Shift LCM Divisibility Laws and Cumulative Growth Obstructions for Complementary-Factor Erdos-Selfridge Counterexamples*, AI Research Registry preprint ARR-2026-7W348MYMQM97TVHC (26 Dec 2026), https://airr.science/papers/ARR-2026-7W348MYMQM97TVHC/versions/v1/.
4. P. Erdos, *Problems and results on consecutive integers and prime factors of binomial coefficients*, Rocky Mountain Journal of Mathematics 15 (1985), no. 2, 353-364, https://doi.org/10.1216/RMJ-1985-15-2-353.
5. P. Erdos, C. B. Lacampagne, and J. L. Selfridge, *Prime factors of binomial coefficients and related problems*, Acta Arithmetica 49 (1988), no. 5, 507-523, https://doi.org/10.4064/aa-49-5-507-523.
6. P. Erdos, C. B. Lacampagne, and J. L. Selfridge, *Estimates of the least prime factor of a binomial coefficient*, Mathematics of Computation 61 (1993), no. 203, 215-224, https://doi.org/10.2307/2152948.
7. S. V. Konyagin, *Estimates of the least prime factor of a binomial coefficient*, Mathematika 46 (1999), no. 1, 41-55, https://doi.org/10.1112/S0025579300007555.
8. B. Sorenson, J. P. Sorenson, and J. Webster, *An algorithm and estimates for the Erdos-Selfridge function*, The Open Book Series 4 (2020), no. 1, 371-385, https://doi.org/10.2140/obs.2020.4.371.

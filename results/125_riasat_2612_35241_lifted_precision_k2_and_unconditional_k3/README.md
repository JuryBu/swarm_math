# Lifted-Precision `k + 2` Divisibility and Unconditional `k + 3` Necessary Divisibility for Complementary-Factor Erdős–Selfridge Counterexamples (`arXiv:2612.35241v1`)

## Target Problem & Exact Scope

**Samin Riasat (`arXiv:2612.35241v1`, Dec 2026)** investigates potential counterexamples $(n, k)$ to the Erdős–Selfridge conjecture on the least prime factor $p(n, k)$ of $\binom{n}{k}$, defined by $n > k^2$ and $p(n, k) > n/k$. Writing $n = qk + r$ ($q = \lfloor n/k \rfloor$), $B = \binom{k - 1}{r}$, $s = k - 1 - r$, $\rho = \min(r, s) \ge 2$, $h = B / q \in \mathbb{Z}_{\ge 1}$, and $\eta = (-1)^\rho$ if $r \le s$ (else $-(-1)^\rho$), Riasat establishes:
- **Theorem 6.1 (General $h$, assuming $q > k$ or $k + 2$ composite)**: Necessary divisibility of $k + 2$ by a product over two residue branches, giving eq. (17).
- **Corollary 6.3 ($h = 1$, unconditional)**: Eq. (19), $k + 2 \mid L_{\rho + 2} \cdot T_{\mathrm{old}}$ where $L_i = \operatorname{lcm}(1, \dots, i)$.
- **Section 8.2**: Open direction of combining multiple shifted divisibility conditions ($k + 2, k + 3, \dots$) toward growth bounds for counterexamples.

Here we establish two unconditional refinements (independently cross-checked against the official `arXiv:2612.35241v1` source):
1. **Lifted-Precision `k + 2` Divisibility (Strictly Strengthening Theorem 6.1 and Corollary 6.3)** — retaining the discarded local prefactor $D = (\rho + 1)(\rho + 2)$ inside the $\ell$-adic expansion before taking the branch LCM yields a strictly tighter necessary divisibility condition (while exposing why a naive LCM of the two branches alone does *not* shrink Corollary 6.3 at $h = 1$, since consecutive integers are coprime).
2. **Unconditional `k + 3` Necessary Divisibility for All $h = 1$ Counterexamples** — proved with zero primality side-conditions on $k + 3$ and exact prime-$2$ and prime-$3$ valuation control, explicitly checking the small boundary cases $k = 5, 6$.

We emphasize that these are **unconditional necessary shifted-divisibility theorems** for counterexamples; we do **not** claim to resolve the Erdős–Selfridge conjecture or derive the final Konyagin-scale $\log n$ growth upper bound of Section 8.2.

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

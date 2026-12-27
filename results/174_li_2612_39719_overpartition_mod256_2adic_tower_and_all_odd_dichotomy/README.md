# Modulo-256 Closed Congruence, Universal 2-Adic Power-Tower Sign Flip, and All-Odd Modulo-128 Dichotomy for Overpartition `k`-Tuples (`arXiv:2612.39719v1`)

## Target Problem & Exact Scope

Let $\sum_{N \ge 0} M_k(N) q^N = F(q)^k$, where $F(q) = (-3q; q)_\infty / (-q; q)_\infty = \prod_{j \ge 1} (1 + 3q^j)/(1 + q^j)$ counts weighted missing integers in overpartition $k$-tuples. **Gitartha Kalita and Manjil P. Saikia** (`arXiv:2612.30858v1`, Conjecture 6.1) conjectured $M_k(4N) \equiv M_k(N) \pmod{32}$ ($k \equiv 1 \pmod 4, N \equiv 3, 5 \pmod 8$) and $M_k(4N) \equiv M_k(N) \pmod{128}$ ($k \equiv 4 \pmod 8, N \equiv 5 \pmod 8$), which **Lluis Eriksson** (`ARR-2026-1Z4T93JHVG8MYA1J`, 21 December 2026, classifying $\Delta_N F^k \pmod{2^{\nu_2(k)+5}}$, i.e. modulo $128$ at $k \equiv 4 \pmod 8$) and **Haijun Li** (`arXiv:2612.39719v1`, 23 December 2026) independently proved (see also earlier sibling result `Dir 132` in this repository for the all-odd modulo-32/128 iff criteria). Building transparently on these foundations -- with Item 3 overlapping Eriksson's Theorems 1.3(b)-1.4(b) and sibling `Dir 132` Theorem II, while Items 1, 2, and 4 are net-new -- we establish:

1. **Universal Commutative-Ring 2-Adic Power-Tower Sign-Flip Law**: Over **any** unital commutative ring $R[[q]]$ (allowing 2-torsion and positive characteristic), write $F_0 = 1 + 2U$ and $W_0 = U + U^2$. Then $F_0^4 = 1 + 8W_0 + 16W_0^2$ is exact ($t = 2$, positive quadratic term), whereas for **every integer $t \ge 3$**, the quadratic sign flips permanently to negative:
   $$F_0^{2^t} \equiv 1 + 2^{t+1} W_0 - 2^{t+2} W_0^2 \pmod{2^{t+4}}.$$
2. **Exact Modulo-256 Closed Formula for $F(q)^4$**: Let $E_1(q) = \sum_{n \ge 1} d(n) q^n$, $\Sigma(q) = \sum_{n \ge 1} \sigma_1(n) q^n$, and $S^*(q) = \sum_{n \ge 1} (-1)^n (\sum_{d \mid n,\, 4 \nmid d} d) q^n$. Factoring $F = \Theta P$ with $\Theta = \prod (1 - q^j)/(1 + q^j)$ ($\Theta^4 = 1 + 8S^*$ by Jacobi's four-square theorem) and $P = \prod (1 + 4 q^j/(1 - q^j))$ yields the exact modulo-256 expansion:
   $$F(q)^4 \equiv 1 + 8 S^*(q) + 48 E_1(q) - 32 \Sigma(q) + 128\bigl(E_1(q)^2 + S^*(q) E_1(q)\bigr) \pmod{256}.$$
3. **Complete Necessary-and-Sufficient Modulo-128 Dichotomy for All Positive Odd Integers $N$**: For every odd $N \ge 1$ and every $k = 4 + 8m$ ($m \ge 0$), writing $\Delta_N G = [q^{4N}]G - [q^N]G$:
   $$\Delta_N F^{4+8m} \equiv 32\bigl(3d(N) - \sigma_1(N)\bigr) + 64m \mathbf{1}_{N = \square} \pmod{128} \in \{0, 64\}.$$
   Let $d_1(N)$ be the number of divisors of $N$ congruent to $1 \pmod 4$. Since $3d(N) - \sigma_1(N) \equiv 2 d_1(N) \pmod 4$, we obtain $M_{4+8m}(4N) \equiv M_{4+8m}(N) \pmod{128}$ **if and only if** $d_1(N) + m\mathbf{1}_{N=\square}$ is even, yielding a complete three-way partition of all positive odd integers:
   - **Non-square $N \equiv 1 \pmod 4$**: Always holds for all $k \equiv 4 \pmod 8$ (extending $N \equiv 5 \pmod 8$ to 100% asymptotic density of $N \equiv 1 \pmod 8$, e.g. $N = 17, 33, 41$).
   - **$N \equiv 3 \pmod 4$**: Holds for all $k \equiv 4 \pmod 8$ **if and only if** $N$ is not of Euler type $p^{4c+1} u^2$ with prime $p \equiv 3 \pmod 4$ and $p \nmid u$ (thus holding for composite values such as $N = 15, 27, 35$, and giving remainder $64$ on $N = 3, 7, 11, \dots$).
   - **Odd squares $N = u^2$ ($u \ge 1$ odd)**: Holds **if and only if** $m \equiv [u \equiv 1 \pmod 4] \pmod 2$ (equivalently $m + \Omega_3(u) \equiv 1 \pmod 2$, where $\Omega_3(u) = \sum_{p \equiv 3 (4)} v_p(u)$ counts prime factors $\equiv 3 \pmod 4$ with multiplicity, strictly distinct from the 3-square representation count $r_3$). Thus $N = 1$ ($u = 1$) fails at $k \equiv 4 \pmod{16}$ and holds at $k \equiv 12 \pmod{16}$, while $N = 9$ ($u = 3$) reverses the parity.
4. **Pointwise vs. Difference Reading Clarification**: Direct integer recurrence gives $M_1(5) = 8 \not\equiv 24 \equiv 952 = M_5(5) \pmod{32}$ (and $M_1(20) = 232 \equiv 8$, $M_5(20) = 12949368 \equiv 24 \pmod{32}$), confirming that the reduction from $k \equiv 1 \pmod 4$ to $k = 1$ holds strictly for the difference operator $\Delta_N$ rather than pointwise at fixed $N$.

## Independent Verification

Run in standard-library Python 3.9+ (exact unreduced integer product through $q^{400}$, all 401 coefficients checked against the modulo-256 closed formula, 300 direct odd differences across $m=0..5, 1\le N\le 99$, 600 arithmetic equivalences across $1\le N\le 599$, and universal power tower $t=2..8$; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 24/24 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_li_2612_39719_overpartition_mod256.py
python -B -S -O verify_li_2612_39719_overpartition_mod256.py
```

## References

1. Haijun Li, *Proof of a conjecture on missing integers in overpartition $k$-tuples*, arXiv:2612.39719v1 [math.NT], 23 December 2026, 9 pp. https://arxiv.org/abs/2612.39719v1
2. Gitartha Kalita and Manjil P. Saikia, *On the Parity Bias of Missing Integers in Overpartition $k$-Tuples*, arXiv:2612.30858v1 [math.NT], 18 December 2026, 12 pp. https://arxiv.org/abs/2612.30858v1
3. Lluis Eriksson, *Resolution of the Kalita-Saikia 4N-Congruence Conjecture and Complete Mod-2^(alpha+5) Classification of Overpartition k-Tuple Missing-Integer Parity Biases*, AIRR Working Paper `ARR-2026-1Z4T93JHVG8MYA1J` (v1), 21 December 2026, 14 pp. https://airr.science/papers/ARR-2026-1Z4T93JHVG8MYA1J/
4. Bipul Kumar Sarmah and Gitartha Kalita, *Higher 2-adic Congruences for the parity bias of missing Integers in Overpartitions*, arXiv:2612.14686v1 [math.NT], 9 December 2026, 16 pp. https://arxiv.org/abs/2612.14686v1
5. Subhash Chand Bhoria, Pramod Eyyunni, and Subhrangsu Santra, *On the number of missing integers in partitions*, International Journal of Number Theory (2026), 1-19; preprint arXiv:2604.12557v1 [math.NT]. https://doi.org/10.1142/S1793042126501496
6. Sylvie Corteel and Jeremy Lovejoy, *Overpartitions*, Transactions of the American Mathematical Society **356** (2004), no. 4, 1623-1635 (published online 2003). https://doi.org/10.1090/S0002-9947-03-03328-2
7. Michael D. Hirschhorn, *The Power of $q$: A Personal Journey*, Developments in Mathematics, vol. 49, Springer, Cham, 2017. https://doi.org/10.1007/978-3-319-57762-3

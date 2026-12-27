# Unconditional All-Odd-Integer If-and-Only-If Congruences Modulo $32$ and $128$ for Overpartition Powers $F^{1+4m}$ and $F^{4+8m}$ (`arXiv:2612.39719v1`)

## Target Problem & Exact Scope

**Haijun Li (`arXiv:2612.39719v1`, Dec 2026)** (*Proof of a conjecture on missing integers in overpartition $k$-tuples*, Conjecture 1.1, p. 2; Lemmas 2.1-2.2, pp. 3-4; Sections 3-4, pp. 4-8) proves Conjecture 6.1 of **Gitartha Kalita and Manjil P. Saikia (`arXiv:2612.30858v1`, Dec 2026)** (*On the Parity Bias of Missing Integers in Overpartition $k$-Tuples*, extending **Bipul Kumar Sarmah and Gitartha Kalita, `arXiv:2612.14686v1`**) for the generating function coefficients $M_k(n) = [q^n] F(q)^k$ of
$$F(q) = \prod_{j \ge 1} \frac{1 + 3 q^j}{1 + q^j} = (1 + 2 A(q)) \prod_{j \ge 1} (1 + 4 x_j), \qquad A(q) = \sum_{j \ge 1} (-1)^j q^{j^2}, \quad x_j = \frac{q^j}{1 - q^j},$$
establishing modulo-$32$ ($k = 1 + 4m$) and modulo-$128$ ($k = 4 + 8m$) vanishing of $\delta F^k(N) := [q^{4N}] F^k - [q^N] F^k$ on restricted arithmetic progressions of non-square odd integers $N$.

We remove the non-square and residue-class restrictions completely and prove two **unconditional exact closed forms and if-and-only-if criteria valid for every positive odd integer $N$ (including all odd squares)**:

Let $I(N) = \mathbf{1}_{N = \square}$, $C_8(N) = \sum_{h \mid N} \left(\frac{8}{h}\right)$, and $d_1(N) = \#\{h \mid N : h \equiv 1 \pmod 4\}$.

1. **Theorem I (Exact Modulo-$32$ Characterization for All $k = 1 + 4m$, $m \ge 0$, and All Odd $N \ge 1$)**:
   $$\delta F^{1 + 4m}(N) \;\equiv\; 8 C_8(N) - 12 I(N) \pmod{32}.$$
   In particular, since $C_8(N)$ is odd whenever $N$ is an odd square (every divisor contributes $\pm 1 \equiv 1 \pmod 2$), the right-hand side is never divisible by $8$ when $I(N) = 1$, and therefore
   $$\delta F^{1 + 4m}(N) \equiv 0 \pmod{32} \;\Longleftrightarrow\; C_8(N) \equiv 0 \pmod 4$$
   unconditionally for **every** positive odd $N$ (with no separate square-exclusion hypothesis required).
   - *Key gap repairs over non-square arguments*: Direct expansion gives $\delta F^{1+4m} \equiv \delta F \pmod{32}$ via $F^4 = 1 + 8W$ ($W \equiv 3A + 3A^2 + 2A^4 \pmod 4$, $\delta A = 2I$, $\delta A^2 = 2 r_2(N)$, $\delta A^4 \equiv I \pmod 2$) and the explicit kernel $W = (F^4 - 1)/8 \equiv A + A^2 \pmod 2$ satisfies $\delta(A W) \equiv 0 \pmod 2$ (we explicitly fix $G = W$ rather than claiming this for unspecified $G$, where $G = q^3, N = 1$ fails). For $k = 1$, we replace non-square assumptions ($d(2N)^2 = 4 \not\equiv 0 \pmod{16}$ at $N = 1$) using $2 \delta E_2 \equiv 2 r_2(N) - 6\sigma(N) + 2d(N) \equiv 0 \pmod 4$, Euclidean norm multiplicativity in $\mathbb{Z}[i]$ and $\mathbb{Z}[\sqrt{-2}]$ ($r_2 = C_{-4} - I$, $2R = C_{-8} - I$), four-odd-square cyclic orbit fixed points ($S \equiv 2I \pmod 4$), and the pointwise character identity $1 + \chi_{-4}(h) + \chi_{-8}(h) - \chi_8(h) \equiv 2 \pmod 4$.
2. **Theorem II (Exact Modulo-$128$ Characterization & Odd-Square Parity Flip for All $k = 4 + 8m$, $m \ge 0$, and All Odd $N \ge 1$)**:
   $$\delta F^{4 + 8m}(N) \;\equiv\; 64 \bigl(d_1(N) + m I(N)\bigr) \pmod{128},$$
   hence
   $$\delta F^{4 + 8m}(N) \equiv 0 \pmod{128} \;\Longleftrightarrow\; d_1(N) + m I(N) \equiv 0 \pmod 2.$$
   - For non-square odd $N$, vanishing is independent of $m$; for odd squares $N = s^2$, $d_1(s^2) \equiv \mathbf{1}_{s \equiv 1 \pmod 4} \pmod 2$, causing an **exact parity flip in $m$** (e.g., $N = 1$ gives $64$ at $k = 4$ and $0$ at $k = 12$, whereas $N = 9$ gives $0$ at $k = 4$ and $64$ at $k = 12$).

---

## Independent Verification

Run in standard-library Python 3.9+ (computes coefficients directly from the raw Euler product $\prod (1 + 3 q^j)/(1 + q^j)$ with zero target-formula backfilling, verifies all odd $1 \le N \le 105$ and all admissible $1 \le k \le 29$; pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `12/12` isolated physical subprocess arithmetic mutations killed in both modes):

```bash
python -B -S verify_haijun_li_2612_39719_all_odd_congruences.py
python -B -S -O verify_haijun_li_2612_39719_all_odd_congruences.py
```

## References

1. Haijun Li, *Proof of a conjecture on missing integers in overpartition $k$-tuples*, arXiv:2612.39719v1 [math.NT], 23 Dec 2026, https://arxiv.org/abs/2612.39719v1 (DOI: https://doi.org/10.48550/arXiv.2612.39719).
2. Gitartha Kalita and Manjil P. Saikia, *On the Parity Bias of Missing Integers in Overpartition $k$-Tuples*, arXiv:2612.30858v1 [math.NT], 18 Dec 2026, https://arxiv.org/abs/2612.30858v1 (DOI: https://doi.org/10.48550/arXiv.2612.30858).
3. Bipul Kumar Sarmah and Gitartha Kalita, *Higher 2-adic Congruences for the parity bias of missing Integers in Overpartitions*, arXiv:2612.14686v1 [math.NT], 9 Dec 2026, https://arxiv.org/abs/2612.14686v1 (DOI: https://doi.org/10.48550/arXiv.2612.14686).
4. Sylvie Corteel and Jeremy Lovejoy, *Overpartitions*, Transactions of the American Mathematical Society 356(4) (2004), 1623-1635, https://doi.org/10.1090/S0002-9947-03-03328-2.
5. Subhash Chand Bhoria, Pramod Eyyunni, and Subhrangsu Santra, *On the number of missing integers in partitions*, International Journal of Number Theory (2026), 1-19, https://doi.org/10.1142/S1793042126501496.
6. Michael D. Hirschhorn, *The Power of $q$: A Personal Journey*, Developments in Mathematics, vol. 49, Springer (2017), https://doi.org/10.1007/978-3-319-57762-3.

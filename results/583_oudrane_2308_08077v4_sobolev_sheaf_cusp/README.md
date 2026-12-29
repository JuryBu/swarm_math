# Oudrane (2026) Section 6 Question 1: Negative Answer for All Finite Sobolev Orders $s \ge 1/2$ on a Fixed Quadratic Cusp Complement

- **Target paper:** M'hammed Oudrane, *Sobolev sheaves on the plane*, arXiv:2308.08077v4 (Section 6, Case $(C_4)$, Question 1, p. 16) / *Annales Polonici Mathematici* **137** (2026), 155--195 (`doi:10.4064/ap250408-1-12`, p. 17).
- **Verdict:** **DISPROVED FOR EVERY FINITE REAL $s \ge \frac{1}{2}$** (settling the entire closed interval $s \in \left[\frac{1}{2}, \frac{1+\sqrt{5}}{2}\right]$ of Question 1 in the negative on a **single fixed** semialgebraic quadratic horn complement $B(0, 1/2) \setminus \{x \ge 0,\ 0 \le y \le x^2\}$, as well as every polynomial horn $y = x^q$ ($q \ge 2$) and every regular $C^1$ tangential cusp-complement germ).
- **Independent blind-referee audit:** `0 P0` (all `1 P1` attribution item and `3 P2` items fully absorbed into `proof.md`: explicit credit to Di Nezza--Palatucci--Valdinoci arXiv:1104.4345 Ex. 9.1 on strict $1/2 < s < 1$ order-dependent horns, Lebeau *Astérisque* 383 (2016) pp. 83--84 eq. (5.8) quadratic geometry, Jones 1981 / Koskela--Rajala--Zhang quasidisk reduction at $s = 1$, and Example 6.4 vs journal Example 6.1 / $s \ge 2$ Hölder caveat).

## Key Contributions

1. **Single Fixed Quadratic Cover for All $s \ge 1/2$ (Theorem 1):** Using $m$-th order vertical finite differences ($m > s$) across disjoint rapidly shrinking plateau squares at scales $a_k = 2^{-8^k}$ with $R_k = a_k / 8$, $c_k = 2^{-k} R_k^{s-1}$, we construct an explicit global bump sum $f \in H^s(\mathbb{R}^2)$ such that $(f|_P, 0) \in \ker(H^s(P) \oplus H^s(Q) \to H^s(P \cap Q))$ admits no global representative $G \in H^s(\mathbb{R}^2)$, because the additive energy lower bound diverges as $\frac{1}{8}\sum 4^{-k}(8^k \log 2 - \log(256m)) = +\infty$.
2. **Trace-Free Critical Endpoint $s = 1/2$ & General $C^1$ Tangential Germs (Remark 3, Corollary 4):** At $s = 1/2$ (where classical $tp > 1$ obstructions fail), an independent four-variable dyadic Gagliardo check detects the exact $8^k - 7$ logarithmic scale count without invoking traces; the mechanism transfers by isometry to arbitrary regular $C^1$ tangential arc germs without definability hypotheses.
3. **Sharp Contrast with Positive Monomials at $s = 1/2$ & Quantified Remark 6.3 Gap (Proposition 5, Section 5):** At $s = 1/2$, $(x_+^\alpha, 0)$ ($\alpha > 0$) *does* extend globally to $H^{1/2}(\mathbb{R}^2)$ on every fixed polynomial horn $y = x^q$ ($q \ge 2$), explaining why multiscale bumps are essential; we also quantify the strict quotient-vs-intrinsic $H^1$ norm gap on $B(0, r)$ as $\ge 4r$ (at least $2$ for $r = 1/2$).

## Files

| File | Description |
|---|---|
| `proof.md` | Full self-contained proof, endpoint positive-monomial extension, complete priority/attribution analysis, and Remark 6.3 quantification |
| `verify_oudrane_sobolev_sheaf_cusp.py` | Primary exact pure-Python 3.9 standard-library verifier (`28/28` physical single-line mutation kills in both `-B -S` and `-B -S -O`) |
| `verify_blind_referee_oudrane_sobolev_cusp.py` | Independent zero-shared blind-referee exact verifier (`788` classifications, `32` gap configs, dyadic `[1, 57, 505]`, `35/35` physical mutation kills; **`63/63` combined**) |

## Quick Verification

```bash
python -B -S verify_oudrane_sobolev_sheaf_cusp.py
python -B -S -O verify_oudrane_sobolev_sheaf_cusp.py --mutate
python -B -S verify_blind_referee_oudrane_sobolev_cusp.py
python -B -S -O verify_blind_referee_oudrane_sobolev_cusp.py --mutate
```

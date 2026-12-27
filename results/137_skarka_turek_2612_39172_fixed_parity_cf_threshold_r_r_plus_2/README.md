# Exact Summand Threshold $K = r(r+2)$ and Gap Intervals for Position-Fixed Infinite Continued Fractions (`arXiv:2612.39172v1`)

## Target Problem & Relation to `results/88_*`

In Section 5, third open problem (`TS26.tex`, line 955, p. 20) of *Representing numbers as sums and products of continued fractions with special partial quotients* (`arXiv:2612.39172v1`, 23 Dec 2026), **Richard Skarka and Ondrej Turek** ask for additive and multiplicative representation theorems when, instead of fixing the parity of partial quotients at prescribed positions, one fixes the odd-indexed or even-indexed partial quotients (or fixes the total number $r$ of odd/even partial quotients).

Whereas `results/88_skarka_turek_2612_39172_cf_sum_product_gaps` treats continued fractions whose partial quotients are value-restricted by parity ($\ge r$ odd or even), this entry independently resolves the **position-fixed infinite continued fraction** classes $O_r = \{[a_0; r, b_1, r, b_2, \dots] : a_0 \in \mathbb{Z},\; b_i \in \mathbb{Z}_{\ge 1}\}$ (odd positions fixed at $r \ge 2$) and $E_r = \{[a_0; b_1, r, b_2, r, \dots]\}$ (even positions fixed at $r \ge 2$), keeping infinite-expansion quantifiers strictly separated from dual finite expansions:

1. **Exact Summand Threshold $K = r(r+2)$ for $O_r$ (All $r \ge 2$)**:
   - The fractional part set $T \subset [a, h)$ has endpoints $a = (\sqrt{1 + 4/r} - 1)/2$, $h = 1/r$, and width $W = h - a = a^2$, with $K - 1 < 1/W < K$ for $K = r(r+2)$. Hence for every $k < K$, $k O_r$ omits the explicit open gap $(kh + j, ka + j + 1)$ for all $j \in \mathbb{Z}$.
   - **Self-Contained Finite-Alphabet Binary-Bridge Sufficiency**: Without invoking any converse to Newhouse's thickness theorem or relying on missing finite endpoints, restricting free digits to $\{1, \dots, N\}$ produces a compact set $T_N \subset [a, H]$ of width $v = H - a$. Recursively splitting suffix cylinders $\{b\}$ vs. $\{b+1, \dots, N\}$ preserves a two-sided bridge ratio $\ge \tau = v(N-1)/(N(1-v))$ relative to every gap. Choosing $N$ so that $Kv > 1$ and $(K-1)\tau > 1$, deleting the globally longest remaining gap among $K$ coordinate intervals always leaves an intersecting pair of sum-intervals, forcing convergence in $T_N^K$ to every target sum in $[Ka, KH]$ (length $> 1$). Thus $K O_r = \mathbb{R}$, establishing the exact threshold $K = r(r+2)$.
2. **Positive Product Forbidden Gap**:
   - Every positive element of $O_r$ is $\ge a$ and every negative element has absolute value $\ge 1 - h \ge h > a$, so $(0, a^2)$ is strictly omitted by $O_r \cdot O_r$ while the endpoint $a^2 = a \cdot a$ is attained (not claimed to classify the entire product set).
3. **Explicit Even-Position Two-Sum Open Gap for Every $r \ge 2$**:
   - Letting $p = 1/(r+1) < a < h$ and $j = 4$ ($r \in \{2, 3\}$) or $j = 3$ ($r \ge 4$), every translate of the explicit non-empty open interval $(L, U)$ with $L = \max\{\frac{1}{2+p}+\frac{1}{j+p}, \frac{r}{r+2}\}$ and $U = \min\{\frac{r}{r+1}, \frac{1}{2+h}+\frac{1}{j-1+h}\}$ is omitted by $E_r + E_r$ (giving $(60/91, 2/3)$, $(104/153, 51/70)$, $(135/176, 4/5)$ for $r = 2, 3, 4$; not claimed maximal).

### Related Subsequent Work

In subsequent independent work committed on 25 December 2026 (`https://github.com/mfflanag1/bitsandpieces/pull/11`, commit `d646507f` at `2026-12-25T23:41:14Z`), M. F. Flanagan independently established the same exact odd-count additive threshold $m = r(r + 2)$ (with finite-alphabet cutoff $N = 40r^2$) and two-summand non-universality for $r \ge 2$.

---

## Independent Verification

In `verify_skarka_turek_2612_39172_fixed_parity_threshold.py`, exact integer and rational arithmetic certifies the threshold inequalities $r(r + 2) - 1 < 1 / W(r) < r(r + 2)$, the certified finite-alphabet widths, and the even-$r$ two-sum rational gap across $2 \le r \le 100$, together with sample finite-alphabet right-bridge comparisons; the general-$r$ nonlinear Moebius distortion induction and the multiplicative product gap $(0, a^2)$ of Claim 2 are established analytically in this README.

Run in standard-library Python 3.9+ (exact integer square-root certification for $r = 2..100$, exact rational endpoint separation, cleared-denominator binary-bridge check; pure 7-bit ASCII, LF, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `8/8` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_skarka_turek_2612_39172_fixed_parity_threshold.py
python -B -S -O verify_skarka_turek_2612_39172_fixed_parity_threshold.py
```

## References

1. Richard Skarka and Ondrej Turek, *Representing numbers as sums and products of continued fractions with special partial quotients*, arXiv:2612.39172v1 [math.NT] (2026), https://arxiv.org/abs/2612.39172v1, https://doi.org/10.48550/arXiv.2612.39172.
2. Marshall Hall, Jr., *On the sum and product of continued fractions*, Annals of Mathematics (2) 48 (1947), no. 4, 966-993, https://doi.org/10.2307/1969389.
3. Thomas W. Cusick, *Sums and products of continued fractions*, Proceedings of the American Mathematical Society 27 (1971), no. 1, 35-38, https://doi.org/10.1090/S0002-9939-1971-0269603-3.
4. Thomas W. Cusick and R. A. Lee, *Sums of sets of continued fractions*, Proceedings of the American Mathematical Society 30 (1971), no. 2, 241-246, https://doi.org/10.1090/S0002-9939-1971-0282924-3.
5. Bohuslav Divis, *On the sums of continued fractions*, Acta Arithmetica 22 (1973), no. 2, 157-173, https://doi.org/10.4064/aa-22-2-157-173.
6. James L. Hlavka, *Results on sums of continued fractions*, Transactions of the American Mathematical Society 211 (1975), 123-134, https://doi.org/10.1090/S0002-9947-1975-0376545-X.
7. Stephen Astels, *Cantor sets and numbers with restricted partial quotients*, Transactions of the American Mathematical Society 352 (2000), no. 1, 133-170, https://doi.org/10.1090/S0002-9947-99-02272-2.
8. Jaroslav Hancl and Ondrej Turek, *Continued fractions with bounded even-order partial quotients*, The Ramanujan Journal 62 (2023), no. 1, 69-110, https://doi.org/10.1007/s11139-023-00741-1.

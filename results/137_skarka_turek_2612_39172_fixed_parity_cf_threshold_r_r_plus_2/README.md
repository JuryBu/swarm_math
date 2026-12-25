# Exact Summand Threshold $K = r(r+2)$ and Gap Intervals for Position-Fixed Infinite Continued Fractions (`arXiv:2612.39172v1`)

## Target Problem & Relation to `results/88_*`

**Richard Skarka and Ondřej Turek (`arXiv:2612.39172v1`, 23 Dec 2026)** (*TS26.tex*, lines 939–955, Section 5, Bullet 3) ask what can be said about sums and products of continued fractions whose odd-indexed or even-indexed partial quotients are held fixed.

Whereas `results/88_skarka_turek_2612_39172_cf_sum_product_gaps` treats continued fractions whose partial quotients are value-restricted by parity ($\ge r$ odd or even), this entry independently resolves the **position-fixed infinite continued fraction** classes $O_r = \{[a_0; r, b_1, r, b_2, \dots] : a_0 \in \mathbb{Z},\; b_i \in \mathbb{Z}_{\ge 1}\}$ (odd positions fixed at $r \ge 2$) and $E_r = \{[a_0; b_1, r, b_2, r, \dots]\}$ (even positions fixed at $r \ge 2$), keeping infinite-expansion quantifiers strictly separated from dual finite expansions:

1. **Exact Summand Threshold $K = r(r+2)$ for $O_r$ (All $r \ge 2$)**:
   - The fractional part set $T \subset [a, h)$ has endpoints $a = (\sqrt{1 + 4/r} - 1)/2$, $h = 1/r$, and width $W = h - a = a^2$, with $K - 1 < 1/W < K$ for $K = r(r+2)$. Hence for every $k < K$, $k O_r$ omits the explicit open gap $(kh + j, ka + j + 1)$ for all $j \in \mathbb{Z}$.
   - **Self-Contained Finite-Alphabet Binary-Bridge Sufficiency**: Without invoking any converse to Newhouse's thickness theorem or relying on missing finite endpoints, restricting free digits to $\{1, \dots, N\}$ produces a compact set $T_N \subset [a, H]$ of width $v = H - a$. Recursively splitting suffix cylinders $\{b\}$ vs. $\{b+1, \dots, N\}$ preserves a two-sided bridge ratio $\ge \tau = v(N-1)/(N(1-v))$ relative to every gap. Choosing $N$ so that $Kv > 1$ and $(K-1)\tau > 1$, deleting the globally longest remaining gap among $K$ coordinate intervals always leaves an intersecting pair of sum-intervals, forcing convergence in $T_N^K$ to every target sum in $[Ka, KH]$ (length $> 1$). Thus $K O_r = \mathbb{R}$, establishing the exact threshold $K = r(r+2)$.
2. **Positive Product Forbidden Gap**:
   - Every positive element of $O_r$ is $\ge a$ and every negative element has absolute value $\ge 1 - h \ge h > a$, so $(0, a^2)$ is strictly omitted by $O_r \cdot O_r$ while the endpoint $a^2 = a \cdot a$ is attained (not claimed to classify the entire product set).
3. **Explicit Even-Position Two-Sum Open Gap for Every $r \ge 2$**:
   - Letting $p = 1/(r+1) < a < h$ and $j = 4$ ($r \in \{2, 3\}$) or $j = 3$ ($r \ge 4$), every translate of the explicit non-empty open interval $(L, U)$ with $L = \max\{\frac{1}{2+p}+\frac{1}{j+p}, \frac{r}{r+2}\}$ and $U = \min\{\frac{r}{r+1}, \frac{1}{2+h}+\frac{1}{j-1+h}\}$ is omitted by $E_r + E_r$ (giving $(60/91, 2/3)$, $(104/153, 51/70)$, $(135/176, 4/5)$ for $r = 2, 3, 4$; not claimed maximal).

---

## Independent Verification

Run in standard-library Python 3.9+ (exact integer square-root certification for $r = 2..100$, exact rational endpoint separation, cleared-denominator binary-bridge check; pure 7-bit ASCII, LF, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `8/8` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_skarka_turek_2612_39172_fixed_parity_threshold.py
python -B -S -O verify_skarka_turek_2612_39172_fixed_parity_threshold.py
```

# Exact Continuous Two-Trap Saddle on Equal Stars $K_{1,m}$ ($m \ge 6$), Universal Partition Bound $1/8$, and Explicit Finite Mixed Improvements for $m = 4, 5$ (`arXiv:2612.38048v1`)

## Target Problem & Exact Scope

**Salim Rostami (`arXiv:2612.38048v1`, Dec 2026)** (*The Booby Trap Game on Trees and Beyond*) investigates the zero-sum continuous hide-and-seek game on a finite metric graph of total length $1$: the hider places $k = 2$ distinct trap points, while the seeker chooses a path-connected subset $S$ earning its total length if $S$ avoids both traps and $0$ otherwise. In Section 6.2, Proposition 7 (`prop:six-arms`, pp. 34-35, lines 1917-1955), Rostami proves on the equal $6$-arm star $S_6 = K_{1,6}$ that the single-partition value is $V_{\mathrm{part}, 2}(S_6) = 1/9$ while the unrestricted value satisfies the **lower bound** $V_2(S_6) \ge 10/87$; in Section 7 (*Conclusion*, p. 35, lines 1958-1967), Rostami poses the open problem of determining the worst possible loss between $V_{\mathrm{part}, 2}(T)$ and $V_2(T)$ across all metric trees $T$.

Here we prove:
1. The universal single-partition upper bound $V_{\mathrm{part}, 2}(G) \le 1/8$ (sharp on $K_{1,4}$) and exact star partition benchmarks $1/8, 3/25, 1/9$ for $m = 4, 5, 6$;
2. **Exact continuous saddle-point solution of the unrestricted two-trap game on every equal star $K_{1,m}$ ($m \ge 6$)** -- matching Rostami's lower bound $10/87$ on $S_6$ with an explicit continuous truncated-radial upper defense, proving $V_2(S_6) = 10/87$ and $V_{\mathrm{part}, 2}(S_6) / V_2(S_6) = 29/30$ across **all** connected subsets (including simultaneous fractional stubs on all arms);
3. For the small stars $m = 4, 5$, both a rigorous local contradiction proof showing $V_2(K_{1,m}) > V_{\mathrm{part}, 2}(K_{1,m})$ (with exact conditional local payoffs $57/448$ and $121/1000$) **and** explicit finite mixed strategies guaranteeing unconditional payoffs $449/3584 > 1/8$ ($m = 4$) and $961/8000 > 3/25$ ($m = 5$) against all unrestricted trap pairs without compactness or attainment assumptions.

*Honest Scope & Independent Subsequent Literature Note*: The global tree extremum question in Section 7 (p. 35) of `arXiv:2612.38048v1` -- determining the exact infimum of $V_{\mathrm{part}, 2}(T) / V_2(T)$ over **all** metric trees $T$ -- remains **open**; the equal-star family yields exact values on $K_{1,m}$ ($m \ge 6$) and upper bounds on the worst tree ratio. For $m = 4, 5$, the fractions $57/448$ and $121/1000$ are conditional payoffs against a hypothetical defense capped at $V_{\mathrm{part}, 2}$ (not guaranteed values against arbitrary defenses), whereas $449/3584$ and $961/8000$ are unconditional finite mixed lower bounds; exact unrestricted values for $m = 4, 5$ remain open. Subsequent to our repository commit (`2026-12-24T22:42:08Z`), independent works by H. C. Jung (`2026-12-25`, DOI `10.5281/zenodo.25618939` and later revisions studying glued double-star trees) and Z. He (`2026-12-27`, WorldResearchState `WRS-P012832` v1 studying global tree ratio bounds) independently recovered $V_2(S_6) = 10/87$ and explored multi-hub trees.

---

## Main Unconditional Theorems

Independently derived and cross-verified via two zero-shared derivations:

1. **Theorem 1 (Universal Two-Trap Partition Bound $1/8$ & Exact Benchmarks on $K_{1,4}, K_{1,5}, K_{1,6}$)**:
   For any partition of total reward $\le 1$ into parts of lengths $s_i > 0$, sorting $u_i = p_i s_i$ non-increasingly with gaps $h_j = u_j - u_{j + 1}$ and placing two traps in the two largest contributions gives remainder $\sum_{j \ge 3} (j - 2) h_j$ subject to $\sum_j h_j \sum_{i \le j} s_i^{-1} \le 1$. Since $\sum_{i \le j} s_i^{-1} \ge j^2$ by Cauchy-Schwarz and $j^2 - 8(j - 2) = (j - 4)^2 \ge 0$, every partition value is at most $1/8$. On equal stars $K_{1,m}$ of normalized total length $1$, convexity redistribution yields exact single-partition values $V_{\mathrm{part}, 2}(K_{1,m}) = (m - 2) / m^2$ for $m \in \{4, 5, 6\}$, i.e. $1/8$, $3/25$, and $1/9$.

2. **Theorem 2 (Exact Continuous Two-Trap Saddle on Every Equal Star $K_{1,m}$, $m \ge 6$)**:
   Working first in unit-arm length (divide payoffs and radii by $m$ to normalize total length to $1$), set $k = \lfloor m / 3 \rfloor$ and
   $$G := \max_{0 \le j \le m} \frac{j(m - j)(m - j - 1)}{m(m - 1)} = \frac{k(m - k)(m - k - 1)}{m(m - 1)}, \qquad p := \frac{mG}{1 + mG}, \qquad v := \frac{m - 1}{m} p, \qquad c := mv - m + 2, \qquad h := \frac{1 - v}{v}.$$
   Then $0 < c < 1$ and $0 < h \le 1/2$ for all $m \ge 6$, and the exact unrestricted continuous game value in normalized units is **$V_2(K_{1,m}) = v / m$**:
   - **Attaining Finite Seeker Strategy**: With probability $p$, pick a uniformly random full arm minus the center; with probability $1 - p$, pick the center together with $k$ uniformly random full arms. Every trap pair yields expected payoff $\ge v$ (in unit-arm units).
   - **Attaining Continuous Truncated-Radial Defense**: With probability $c$, place one trap at the center and one uniformly on $[0, h]$ along a uniformly random arm; with probability $1 - c$, choose two distinct arms uniformly and place traps independently uniformly on $[0, h]$ along each chosen arm.
     - *Center-free intervals* of length $t \le 1$ on one arm earn $\le t\bigl[1 - (1 - v)\max(0, (t - 1 + h)/h)\bigr] \le v$ (concave on $[1 - h, 1]$ with zero derivative and value $v$ at $t = 1$).
     - *Arbitrary center-connected sets* with arm prefix lengths $x_i \in [0, 1]$ ($f_i = \min(1, x_i / h)$, $q$ saturated arms, $N = m - q$ unsaturated arms, $r = \sum_{\text{unsat}} f_i$):
       - For $N \ge 4$: independently rounding each unsaturated arm to full with probability $f_i$ preserves exact two-arm survival probability; reversed Chebyshev inequality on oppositely ordered weights $w_i = (1 - f_i)\sum_{j \neq i}(1 - f_j)$ yields conditional rounded length $\ge q + (1 - 2/N)r \ge q + hr$ (since $h \le 1/2 \le 1 - 2/N$), dominating the fractional payoff by $\max_K K(m - K)(m - K - 1)/(m(m - 1)) = G$.
       - For $N \in \{2, 3\}$: the pairwise survival average is $\le (1 - r/N)^2$, and $(q + hr)(1 - r/N)^2$ is non-increasing on $0 \le r \le N$ (since $q = m - N \ge 3 \implies hN - 2q - 3hr \le 0$), bounded by its value at $r = 0$, which is $\le G$.
     - Hence every connected set earns at most $(1 - c)G = v$ in arm units.
   - **Exact $S_6$ Evaluation**: At $m = 6$, $k = 2$, $G = 4/5$, $p = 24/29$, $c = 4/29$, $v = 20/29$, normalized truncation radius $h / 6 = 3/40$, exact unrestricted value **$V_2(S_6) = 10/87$**, and exact ratio **$V_{\mathrm{part}, 2}(S_6) / V_2(S_6) = 29/30$**.

3. **Theorem 3 (Small Stars $m = 4, 5$: Local Contradiction & Unconditional Finite Mixed Improvements)**:
   For $m \in \{4, 5\}$ with normalized benchmark $b = (m - 2)/m^2$:
   - *Conditional Local Contradiction*: Against any hypothetical defense capping every connected set at $b$, symmetrizing gives $F(y) = \mathbb{P}(R < y) \le (m - 2)y / (2(1 - y))$ from closed distal intervals $[y, 1]$; the connected set consisting of one full closed arm plus the open proximal arc $(0, y)$ on a second arm then earns at least $b(1 + y)\bigl[1 - (m - 2)y / ((m - 1)(1 - y))\bigr]$, yielding $57/448 > 1/8$ at $(m, y) = (4, 1/8)$ and $121/1000 > 3/25$ at $(m, y) = (5, 1/10)$.
   - *Unconditional Finite Mixed Guarantee*: Mixing three rotation-symmetric families -- single center-free full arm ($A$), closed distal $[y, 1]$ ($B$), and one full closed arm plus open proximal $(0, y)$ on a second arm ($C = 1/8$, $B = C(1 + y)(m - 2)/((1 - y)(m - 1))$, $A = 1 - B - C$) -- cancels dependence on the number of proximal traps and unconditionally guarantees:
     $$V_2(K_{1, 4}) \ge \frac{449}{3584} > \frac{1}{8} = V_{\mathrm{part}, 2}(K_{1, 4}), \qquad V_2(K_{1, 5}) \ge \frac{961}{8000} > \frac{3}{25} = V_{\mathrm{part}, 2}(K_{1, 5}).$$

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `14/14` isolated physical subprocess mutations killed):

```bash
python -B -S verify_rostami_2612_38048_two_trap_stars.py
python -B -S -O verify_rostami_2612_38048_two_trap_stars.py
```

## References

1. S. Rostami, *The Booby Trap Game on Trees and Beyond*, arXiv:2612.38048v1 (2026), https://doi.org/10.48550/arXiv.2612.38048.
2. T. Lidbetter and K. Y. Lin, *A booby trap game*, Operations Research, Articles in Advance (2026), https://doi.org/10.1287/opre.2024.1518.
3. E. C. Akrida, A. Deligkas, T. Melissourgos, and P. G. Spirakis, *Connected subgraph defense games*, Algorithmica 83 (2021), no. 11, 3403-3431, https://doi.org/10.1007/s00453-021-00858-z.
4. S. Alpern, T. Bui, T. Lidbetter, and K. Papadaki, *Continuous patrolling games*, Operations Research 70 (2022), no. 6, 3076-3089, https://doi.org/10.1287/opre.2022.2346.
5. S. Alpern, A. Morton, and K. Papadaki, *Patrolling games*, Operations Research 59 (2011), no. 5, 1246-1257, https://doi.org/10.1287/opre.1110.0983.
6. V. J. Baston, F. A. Bostock, and T. S. Ferguson, *The number hides game*, Proceedings of the American Mathematical Society 107 (1989), no. 2, 437-447, https://doi.org/10.2307/2047834.
7. H. C. Jung, *Exact Value of $S_6$ and Improved Loss Bounds for the Two-Trap Booby Trap Game on Trees*, Zenodo preprint v1.0.0 (25 Dec 2026), https://doi.org/10.5281/zenodo.25618939.

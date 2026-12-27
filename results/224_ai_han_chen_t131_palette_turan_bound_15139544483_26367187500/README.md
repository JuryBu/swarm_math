# Improved Finite-Order Palette and Out-Degree-Square Turan Upper Bound $15{,}139{,}544{,}483 / 26{,}367{,}187{,}500$ for the Self-Converse 5-Tournament $T_{1,3,1}$

## Target Problem & Exact Scope

**Jiangdong Ai, Bin Chen, Ming Chen, Zilong Yan, and Tianxiao Zhao (`arXiv:2606.03520v2`, §1.2, Theorem 1.1, p. 3; Problem 9.1, p. 22)** and **Zhuoran Han and Yaojun Chen (`arXiv:2610.01047v1`, Section 1, pp. 1–4)**:

For the self-converse 5-vertex tournament $T_{1,3,1}$ (a source beating a directed 3-cycle beating a sink), Theorem 1.1 of `arXiv:2606.03520v2` (valid generally for every self-converse tournament $T$ on at least 2 vertices) identifies its palette / Turan extremal density with the maximum normalized sum of squared out-degrees $\frac{1}{m^3}\sum_{i=1}^m (d_i^+)^2$ over all $m$-vertex loopless $T_{1,3,1}$-free oriented/directed hosts (where bidirectional arcs contribute to both out-degrees). The trivial balanced 4-partite blow-up gives the lower bound $9/16 = 0.5625$, while $23/40 = 0.575$ and $993{,}281/1{,}728{,}000$ (plateau slope $c = 27/40$) serve as elementary / unoptimized-slope comparison baselines (neither `arXiv:2606.03520v2` nor `arXiv:2610.01047v1` mentions $T_{1,3,1}$ specifically or proves those comparison bounds).

*(Exact scope & boundary: This establishes an unconditional finite-order upper bound valid for **every** integer $m \ge 1$, tightening the gap above $9/16$ by **43.93%** without claiming optimality or characterizing the extremal value. Note also that $T_{1,3,1}$ is not the sole non-transitive, non-regular self-converse 5-tournament—for example, blowing up a directed 3-cycle with vertex weights $(1, 2, 2)$ yields another self-converse 5-tournament with score sequence $(1, 2, 2, 2, 3)$.)*

## Main Theorem

For every integer $m \ge 1$ and every $m$-vertex loopless $T_{1,3,1}$-free digraph $D$ with out-degrees $d_1^+ \ge \dots \ge d_m^+$,
$$\frac{1}{m^3} \sum_{i=1}^{m} (d_i^+)^2 \le \frac{15{,}139{,}544{,}483}{26{,}367{,}187{,}500} \approx 0.5741812 < \frac{993{,}281}{1{,}728{,}000} < \frac{23}{40} = 0.575.$$

## Proof Summary

1. **Prefix-Out-Degree Envelope for All $m \ge 1$**: For any prefix $U$ of normalized size $u = |U|/m$ with cross-out-arc saturation $\theta$ into $V \setminus U$, every outside vertex's in-neighborhood $S \subseteq U$ cannot contain a source-plus-3-cycle (else adding the outside vertex creates a sink, forming $T_{1,3,1}$). By the exact finite-$k$ Turan bound $2\,\mathrm{ex}(k, K_4) \le \frac{2}{3}k^2$ (valid for every integer $k \ge 0$ without asymptotic error), averaging over outside vertices and applying Cauchy-Schwarz yields
   $$\frac{1}{m^2} \sum_{i \in U} d_i^+ \le H_u(\theta) := \min\!\left(\frac{3}{4},\, 1 - \frac{\theta^2}{3}\right) u^2 + \theta u(1 - u).$$
   Maximizing over $\theta \in [0, 1]$ gives the three-branch exact envelope $F_0(u) = u - u^2/3$ on $[0, 3/5]$, $F_2(u) = u^2 + \frac{3}{4}(1 - u)^2$ on $[3/5, (3 - \sqrt{3})/2]$, and $\frac{3}{4}u^2 + \frac{\sqrt{3}}{2}u(1 - u)$ on $[(3 - \sqrt{3})/2, 1]$, which is majorized on the tail by $F_A(u) = \frac{13}{15}u - \frac{7}{60}u^2$ (since $\sqrt{3}/2 < 13/15$).
2. **Parametric $C^1$ Concave Majorant & Finite-Sum Stieltjes Transfer**: For any plateau slope $c$, defining knots $s = \frac{3}{2}(1 - c)$, $t = \frac{30}{7}(\frac{13}{15} - c)$, intercept $I = \frac{3}{4}(1 - c)^2$, and lift $\delta = I - \frac{15}{7}(\frac{13}{15} - c)^2$ yields a $C^1$ concave piecewise-quadratic majorant $G_c$ on $[0, 1]$ matching $F_0$ on $[0, s]$, $I + cu$ on $[s, t]$, and $F_A + \delta$ on $[t, 1]$. Choosing $c = 421/625$ gives $s = 306/625 < 3/5$, $t = 724/875 > 16/25 > (3 - \sqrt{3})/2$, $\delta = 232/8{,}203{,}125 > 0$, and positive gap above $F_2$ at both endpoints of $[3/5, 16/25]$ (hence everywhere on that interval by strict concavity of $I + cu - F_2(u)$). By exact discrete summation by parts on $D(u) = G_c(u) - \int_0^u a$, every finite $m \ge 1$ satisfies
   $$\frac{1}{m^3}\sum_{i=1}^m (d_i^+)^2 \le \int_0^1 (G_c'(u))^2\,du = \frac{15{,}139{,}544{,}483}{26{,}367{,}187{,}500}.$$

## Independent Zero-Float Verification

`verify_t131_palette_turan_bound.py` verifies with pure Python standard library (zero floats) the exact knots, radical-free algebraic inequalities ($3/4 < (13/15)^2$ and $(3 - 32/25)^2 < 3$), strict positivity of $\delta$ and both $F_2$ endpoint gaps for both $c = 27/40$ and $c = 421/625$, exact rational squared-derivative integrals, the strict ordering $9/16 < \text{new} < \text{old} < 23/40 < 7/12$, and 6 physical source-level semantic mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_t131_palette_turan_bound.py
python -B -S -O verify_t131_palette_turan_bound.py
```

## Priority & Attribution Note

This result was committed on `2026-12-25T07:18:12Z` (`36d625e5a719016f4c55c8dcd6edf19df2d6e3d6`). The general equivalence $\mathrm{pal}_T(m) = \mathrm{ex}_2^+(m, T)$ for every self-converse tournament $T$ with $|V(T)| \ge 2$ (allowing digons, with bidirectional arcs contributing to both out-degrees) and the general determination question (Problem 9.1, p. 22) are due to Jiangdong Ai, Bin Chen, Ming Chen, Zilong Yan, and Tianxiao Zhao (`arXiv:2606.03520v2`, §1.2, Theorem 1.1, p. 3). Related exact degree-square Turán results for transitive tournaments $TT_r$ and the regular 5-tournament $RT_5$ are proved by Zhuoran Han and Yaojun Chen (`arXiv:2610.01047v1`, Section 1, pp. 1–4, Theorems 1.4–1.5; *erratum*: an earlier header cited non-existent `§1.2` of `arXiv:2610.01047v1`). Neither `arXiv:2606.03520v2`, `arXiv:2610.01047v1`, nor related preprints (`arXiv:2609.05042v1`, `arXiv:2610.03347v1`) treat $T_{1,3,1}$ specifically; the comparison values $23/40 = 0.575$ and $993{,}281 / 1{,}728{,}000$ (plateau slope $c = 27/40$) serve as elementary / unoptimized-slope baselines rather than previously published external theorems. No external collision on $T_{1,3,1}$ was found across any archival source as of `2026-12-28 UTC` (note that `aixiv.online/abs/2610.01047` is an unrelated FK–Ising interface paper sharing only a synthetic numeric string).

## References

- Jiangdong Ai, Bin Chen, Ming Chen, Zilong Yan, and Tianxiao Zhao, *Finite palette endpoints and degree-square Turán problems* (v2 PDF title: *Palette extremality via degree-square Turán problems*), [arXiv:2606.03520v2](https://arxiv.org/abs/2606.03520) [math.CO], July 15, 2026 (v1: June 2, 2026), 23 pp., §1.2, Theorem 1.1 (p. 3), and Problem 9.1 (p. 22) (DOI: `10.48550/arXiv.2606.03520`).
- Zhuoran Han and Yaojun Chen, *Degree-square Turán problem for two self-converse tournaments*, [arXiv:2610.01047v1](https://arxiv.org/abs/2610.01047) [math.CO], October 1, 2026, 20 pp., Section 1 (pp. 1–4) (DOI: `10.48550/arXiv.2610.01047`).
- Dávid Iľkovič, *$L_2$ Turán Problems for Small Tournaments and Stability*, [arXiv:2609.05042v1](https://arxiv.org/abs/2609.05042) [math.CO], September 4, 2026 (DOI: `10.48550/arXiv.2609.05042`).

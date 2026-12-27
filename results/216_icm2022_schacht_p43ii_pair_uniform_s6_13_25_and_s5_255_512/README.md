# Exact Vertex-Pair Uniform Turan Density $\pi_{\dot{-}}(S_6) = 13/25$ (Computer-Free Algebraic Proof for All $t \ge 6$) and Sub-Half Bound $\pi_{\dot{-}}(S_5) \le 255/512$ (ICM 2022 Mathias Schacht Problem 4.3(ii))

## Target Problem & Exact Scope

**Mathias Schacht (ICM 2022, *Proc. ICM 2022*, Vol. 6, pp. 4646–4658, DOI `10.4171/ICM2022/193`, Problem 4.3(ii) on p. 4653 / chapter PDF p. 8; author preprint p. 9, Problem 4.2(ii))**, **Ander Lamaison (`arXiv:2408.09643v1`, Section 5, Theorem 5.1)**, and **Hao Lin and Wenling Zhou (`arXiv:2510.12576v2`, Corollary 1.3)**:

Let $\pi_{\dot{-}}(S_t)$ denote the **vertex-pair uniform Turan density** of the 3-uniform $t$-leaf star $S_t$ (requiring density $\ge d$ between every linear-size vertex set $X$ and linear-size ordered pair set $P$; this is distinct from the vertex-triple density $\pi_{\therefore}$). By Lamaison's Theorem 5.1, $\pi_{\dot{-}}(S_t)$ equals the supremum of minimum color degrees in finite $S_t$-bad palettes.

*(Prior-art attribution & exact scope: Lin-Zhou `arXiv:2510.12576v2` Corollary 1.3 already established the exact value for $t \ge 9$. The new results here are the computer-free one-page algebraic proof closing $t = 6$ and giving a unified proof for all $t \ge 6$, plus the first sub-$1/2$ upper bound for $t = 5$. Exact values for $t = 4, 5$ remain open.)*

## Main Theorem (Computer-Free Pure Algebraic Proof)

1. **Exact Density for $t = 6$ (and Unified Algebraic Proof for All $t \ge 6$)**:
   $$\pi_{\dot{-}}(S_6) = \frac{13}{25}, \qquad \pi_{\dot{-}}(S_t) = \frac{t^2 - 5t + 7}{(t - 1)^2} \quad (\forall t \ge 6).$$
2. **First Sub-$1/2$ Upper Bound for $t = 5$**:
   $$\frac{7}{16} \le \pi_{\dot{-}}(S_5) \le \frac{255}{512} < \frac{1}{2},$$
   strictly improving the baseline upper bound $9/16 = 288/512$ by $33/512$.

## Proof Summary

Set $n = t - 1$, $L = (n^2 - 3n + 3)/n^2$, $r = (n - 1)/n$, $h = (n - 2)/(2n)$. Using the incompatible-clock survival argument (each copy survives iff its independent exponential clock rings before all incompatible copies, probability $1/(N - q)$) yields the three single- and two-layer reciprocal expectations for the loopless projections $(P_{23}, P_{12}, P_{13})$. By Lamaison's per-color minimum degree condition, every color satisfies $ys, xy, xt' \ge d$, and second-order Bonferroni yields $\mu \le \mathbb{E}[B]$ up to an explicit sub-half compensation at most $2(1 - d)(1/2 - d)_+$.

Adding $\alpha = (n - 2)/(2n^3)$ and $\beta = 4\alpha$ times the three nonnegative reciprocal slacks to $B - L$ produces the exact identity
$$-G = h\left(\frac{u^2}{1 - x} + \frac{v^2}{1 - y} + \frac{H^2}{2 - x - s} + \frac{J^2}{2 - y - t'}\right) - uJ - vH + uv,$$
where $u = x - r$, $v = y - r$, $H = x + s - 2r$, $J = y + t' - 2r$. Completing the squares in $H, J$ and applying $y + t' \ge 2L/x$, $x + s \ge 2L/y$ reduces sign positivity to the quadratic $Q_n(z) = (3n^2 - 2n)z^2 - (4n^2 - 4n + 2)z + 2n^2 - 6n + 6$, whose discriminant satisfies
$$-\Delta_n = 36 + 648(n - 5) + 448(n - 5)^2 + 104(n - 5)^3 + 8(n - 5)^4 \ge 36 > 0 \quad (\forall n \ge 5).$$
Thus $G \le 0$ pointwise for every $n \ge 5$, immediately proving $\pi_{\dot{-}}(S_t) = L$ for all $t \ge 6$. At $n = 4$ ($t = 5$), setting $d_0 = 255/512$ gives net budget $7679/131072$, while the total negative deficit on $[d_0, 81/100]$ is at most $2909170375/61203283968$, leaving a strict positive margin of $676492601/61203283968 > 0$.

## Independent Zero-Float Verification

`verify_schacht_p43ii_pair_uniform_stars.py` verifies with pure Python standard library (zero floats): cyclic modular palette degrees and star avoidance for $n = 3 \dots 9$, exact negative discriminant polynomial identity for $n = 4 \dots 18$, exact square-completion envelope identity across rational grids, exhaustive 2-color two-layer survival-clock expectation theorem over all $256$ palettes, exact $t = 5$ margin `676492601/61203283968`, and 8 physical source-level semantic mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_schacht_p43ii_pair_uniform_stars.py
python -B -S -O verify_schacht_p43ii_pair_uniform_stars.py
```

## Verification Scope & Post-Baseline Concurrent Work Note

- **Verification & Manuscript Scope**: This directory summarizes the algebraic proof directly in `README.md` without a separate `.tex`/`.pdf` manuscript. `verify_schacht_p43ii_pair_uniform_stars.py` certifies cyclic modular palettes ($n = 3 \dots 9$), the exact quartic discriminant $-\Delta_n \ge 36$ ($n = 5 \dots 18$), the square-completion identity on an $81$-point rational grid, the two-layer survival-clock expectation on all $2$-color palettes, and the final $t = 5$ rational margin `676492601/61203283968`, while taking as analytical inputs the general-$|C|$ survival-clock bound, the sub-half Bonferroni compensation $2(1 - d)(1/2 - d)_+$, and the $n = 4$ negative-deficit constants `37761/2560` and `2500/(64*1539)`.
- **Post-Baseline Concurrent Work**: Independently, `45.84 h` (`+165,011 s`) **after** commit `36d625e5` (`2026-12-25T07:18:12Z`), HexagonMath published `hexagon:2612.09054v1` (`2026-12-27T05:08:23Z`, *Uniform Turan densities of stars*), claiming $\pi_{\dot{-}}(S_t) = (t^2 - 5t + 7)/(t - 1)^2$ for all $t \ge 3$.

## References

1. Mathias Schacht, *Restricted problems in extremal combinatorics*, in *Proceedings of the International Congress of Mathematicians 2022*, Vol. 6, EMS Press, Berlin, 2023, pp. 4646–4658, DOI: `10.4171/ICM2022/193` (Problem 4.3(ii), p. 4653).
2. Ander Lamaison, *Palettes determine uniform Turán density*, `arXiv:2408.09643v1` (2024), Section 5, Theorem 5.1.
3. Hao Lin and Wenling Zhou, *Turán density of stars in uniformly dense hypergraphs*, `arXiv:2510.12576v2` (2026), Corollary 1.3.

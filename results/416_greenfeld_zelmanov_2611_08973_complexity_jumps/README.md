# Greenfeld-Leemann-Moreira-Zelmanov (arXiv:2611.08973v2): Relative Factor-Complexity Jumps Below 3/2 and a Strictly Ergodic Binary Example

## Source Problem

B. Greenfeld, P.-H. Leemann, C. G. Moreira, and E. Zelmanov, *Polynomial complexity, random graphs, and strict ergodicity*, [arXiv:2611.08973v2](https://arxiv.org/abs/2611.08973v2) (24 November 2026), Questions 1.3 and 1.4, Theorem 1.5, Corollary 1.6, and Section 4.1:

- For an infinite word or almost-prolongable subshift of polynomial (or subexponential) factor complexity $p(n)$, when must the relative discrete derivative $s(n)/p(n) = (p(n+1)-p(n))/p(n)$ vanish, equivalently when do the uniformly rooted unlabelled Rauzy graphs converge in the Benjamini-Schramm sense to the infinite line?
- Prior positive results of Leemann-Nagnibeda-Skripchenko-Veprev (Groups Geom. Dyn. 20, 2026, Cor. 1.2, 2.18, 2.19) covered upper-power-only growth $O(n^\alpha)$ for $\alpha < 4/3$, and mismatched or matching two-sided power envelopes $c n^\gamma \le p(n) \le C n^\beta$ below $\beta < 3/2$ with $3(\beta-1) < \gamma \le \beta$.
- In the negative direction, Greenfeld-Leemann-Moreira-Zelmanov (Thm. 1.5, Cor. 1.6) constructed a ternary recurrent (not minimal or uniquely ergodic) word with $p(n) \le n^{3+o(1)}$ and positive limsup relative jumps, while their strictly ergodic realization (Thm. 1.8) controlled complexity only up to coarse asymptotic equivalence.

## Main Results

- **Theorem A (Two-scale relative jump bound and $o(n^{3/2})$ threshold without lower power bounds)**: For every finite alphabet size $q$, there is $K_q < \infty$ such that every nonempty factorial two-sided prolongable language satisfies, for all $n \ge 2$,
  $$\frac{s(n)}{p(n)} \le K_q \left(\frac{p(n)p(2n)}{n^3} + \frac{p(2n)}{n^2} + \frac{1}{n}\right),$$
  with explicit binary coefficients $(24, 6, 2)$ derived by applying Cassaigne's binary peak lemma on $[ \lfloor n/2 \rfloor, 2n ]$ before normalizing by $p(n)$. Consequently, $p(n) = o(n^{3/2})$ implies $s(n) = o(p(n))$ with no lower power envelope required, and the same holds for any finite union of one-sided forward orbit closures (via Cassaigne's left-padding device with prefix deduplication). By LNSV Thm. 2.11, all unbounded-complexity languages in this $o(n^{3/2})$ regime have uniformly rooted unlabelled Rauzy graphs converging to the line.
- **Theorem B (Strictly ergodic binary $n^{3+o(1)}$ example with persistent relative jumps)**: We construct an explicit binary minimal, uniquely ergodic two-sided subshift $X$ via a fused spine-collar and FIFO complete-tile guest schedule with isolated single-tile defect control on $[N_k, N_{k+1}/4]$, satisfying $p_X(n) = O(n^3 (1 + \log\log(n+3))^4) \le n^{3+o(1)}$ and $\limsup_{n \to \infty} s_X(n)/p_X(n) \ge 1/(4H) > 0$. In particular, its uniformly rooted unlabelled Rauzy graphs have no full Benjamini-Schramm limit, confining the critical exponents of recurrent, minimal, and strictly ergodic languages simultaneously to $[3/2, 3]$.
- **Exact exponent of the original spacer construction**: We also prove $p(2n_k) \ge (n_k + 1) s_k$ for the original construction in [2, Section 4.1], showing its upper growth exponent is exactly $3$ and its complexity is not $O(n^3)$.

## Files and Verification

- `paper_greenfeld_zelmanov_2611_08973_complexity_jumps.md`: Complete self-contained English proof incorporating all independent blind-referee clarifications (exact LNSV Cor. 2.18 citation, Cassaigne Section 10 attribution, and precise Rauzy-graph hypothesis scope).
- `verify_greenfeld_zelmanov_2611_08973_complexity_jumps.py`: Zero-float, stdlib-only Python 3.9 exact combinatorial verification script covering finite and periodic languages, bilateral bispecial identities, Cassaigne two-scale peak bounds, injective binary alphabet coding, fused spine-collar adjacency, single-defect window counts, and exact scale inequalities, passing both `python -B -S` and `python -B -S -O` with byte-identical stdout and `40/40` physical source mutants killed.

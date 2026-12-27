# Conze–Janson–Öberg (arXiv:2611.13996v1) Problem 6.3: Exact Eventual Period of the Rational Frege Map

## Source Problem

J.-P. Conze, S. Janson, and A. Öberg, *Frege's election method: discrepancy, invariant polygons and Farey geometry*, [arXiv:2611.13996v1](https://arxiv.org/abs/2611.13996v1) (10 November 2026), §§2, 5, 6, **Problem 6.3**:

- Fix a positive rational probability vector $p = (q_1/Q, \ldots, q_m/Q)$ with $m \ge 2$, $q_i \in \mathbb{Z}_{>0}$, $\gcd(q_1, \ldots, q_m) = 1$, $Q = \sum_i q_i$, and fix any single-valued tie-breaking selector $\theta : \mathbb{R}^m \to \{1, \ldots, m\}$ satisfying $s_{\theta(s)} = \max_i s_i$. The modified Frege map is $T(z) = z + p - e_{\theta(z+p)}$.
- Conze–Janson–Öberg proved exact period $Q$ from $z(0) = 0$ and $[0, 1/m)^m$ (Theorem 6.1) and divisibility $Q \mid P$ for every $u \in \mathbb{R}^m$ (Theorem 6.4), asking in **Problem 6.3** whether every real initial state $u \in \mathbb{R}^m$ has **least eventual period equal to $Q$** (rather than a strict multiple of $Q$).

## Main Results

- **Theorem (Affirmative Resolution of Problem 6.3)**: For every $m \ge 2$, every strictly positive rational probability vector $p = q/Q$ ($\gcd(q_1, \ldots, q_m) = 1$), every real initial state $u \in \mathbb{R}^m$ (without sum normalization), and every fixed single-valued state-dependent selector $\theta$, the orbit $\{T^n u\}_{n \ge 0}$ is eventually periodic with **least eventual period exactly $Q$**.
  - **Minimal Winning-Peak Pivot & Strict Cycle Floor**: On the periodic extension of the eventual cycle of least period $P$ (which satisfies $Q \mid P$ and at least one win per coordinate per turn), let $M = \min_{1 \le t \le P} \max_i s_i(t)$ be the minimum pre-election winning score, attained at a pivot round $t_*$. Looking back to the last strictly earlier win $h \in [t-P, t-1]$ of any coordinate $i$ before any round $t$ yields the strict uniform floor $s_i(t) = s_i(h) - 1 + (t-h)p_i \ge M - 1 + (t-h)p_i > M - 1$. At the pivot $t_*$, every coordinate satisfies $s_i(t_*) \le M$, so the integer differences $s_i(t_* + Q) - s_i(t_*) = q_i - r_i(t_* - 1, t_* + Q - 1) \in \mathbb{Z}_{>-1} = \mathbb{Z}_{\ge 0}$ sum to $0$ (by score-sum conservation) and hence vanish identically: $z(t_* + Q - 1) = z(t_* - 1)$. Determinism gives $P \mid Q$, hence $P = Q$.
- **Corollary (Uniqueness per Projected Orbit and Sum)**: For a fixed selector $\theta$, any two eventual cycles with the same score sum and the same projected torus orbit in $\mathbb{R}^m / \mathbb{Z}^m$ coincide up to phase (taking $M$ to be the smaller of their two minimal winning peaks).
- **Sharp Boundary Counterexamples**:
  1. Transient $Q$-step displacement can be nonzero ($p = (1/3, 2/3), u = (10, -10) \implies T^3 u - u = (-2, 2)$) and $T$ does not commute with general integer shifts ($p = (1/2, 1/2)$, smallest-index priority);
  2. Relaxing fixed single-valuedness to a 1-bit alternating tie memory produces least period $4 \ne 2$ for $p = (1/2, 1/2)$ from $u = (0, 0)$.

## Precedents & Attribution Note

- Prior partial precedents are explicitly credited and delineated in the paper: Harrenstein–Lackner–Lackner (*Erkenntnis* 87 (2022), `arXiv:1907.03643`, Def. 2, Thm. 3) already imply exact period $Q$ from the standard zero initialization $u = 0$ via upper-quota counts; Adler–Nowicki–Świrszcz–Tresser (*ETDS* 30, 2010) and Adler–Kitchens–Martens–Pugh–Shub (IMS14-04, 2014, §VI.2.2 & Thm. VII.2) establish nearest-vertex error diffusion on the simplex (equivalent to maximal-coordinate selection on standard vertices $e_i$), yielding exact period $Q$ and fiber uniqueness in the low-dimensional $m \in \{2, 3\}$ zero-sum interior regime (while their all-dimensional Thm. I.16 assumes ergodicity, which fails for rational rotations); Conze–Janson–Öberg [1, Thm. 5.2(i) & proof of Thm. 6.1] provide arbitrary-start boundedness and the zero-sum integer-difference closure mechanism, and Coppersmith et al. (*ACM TALG* 7:37) use last-win ordering in discrepancy bounds. The contribution here is the cycle-intrinsic minimal winning-peak pivot $M$ and uniform strict floor $s_i(t) > M - 1$, resolving all dimensions $m \ge 2$, arbitrary real initial states $u \in \mathbb{R}^m$, and arbitrary fixed state-dependent selectors $\theta$.

## Files and Verification

- `paper_conze_2611_13996_frege_election_period.md`: Complete, self-contained English proof incorporating all three attribution revisions (`P2-1`, `P2-2`, `P2-3`, with `0 P0 / 0 P1`) from the independent zero-code blind audit.
- `verify_conze_2611_13996_frege_election_period.py`: Zero-float, stdlib-only Python 3.9 exact integer/rational verification script testing `31,104` orbits (`1,283,164` steps) across dimensions $m = 2..5$, four deterministic policies including full-state-dependent selectors, cross-cycle uniqueness, and boundary counterexamples; passes both `python -B -S` and `python -B -S -O` with byte-identical stdout and `30/30` physical source mutants killed (and independently cross-verified across `940` pairs, `6` exact $\mathbb{Q}(\sqrt{2})$ irrational orbits, `153` stationary decision-tree branches, and `31/31` physical mutants in both modes by a clean-room audit script).

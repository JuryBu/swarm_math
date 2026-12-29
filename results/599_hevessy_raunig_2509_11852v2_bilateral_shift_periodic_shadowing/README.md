# Complete Resolution of Question 4.13 of Hevessy–Raunig (`arXiv:2509.11852v2`, *J. Math. Anal. Appl.*)

## Problem Statement

In *Dynamical properties of weighted shifts on sequence spaces* (`arXiv:2509.11852v2`, §4; journal record *J. Math. Anal. Appl.* **568**(2), 131341, doi:`10.1016/j.jmaa.2026.131341`), M. Hevessy and T. Raunig ask in **Question 4.13** whether an invertible bilateral weighted backward shift has the periodic shadowing property (PSP) on one of the classical sequence spaces $c_0(\mathbb{Z}), \ell_p(\mathbb{Z})$ ($1 \le p < \infty$) if and only if it has PSP on all of them (note that their Theorem 4.11–4.12 treated $c_0$ separately via a finite-sum criterion).

## Main Result

We **completely resolve Question 4.13 in the affirmative** across all classical sequence spaces $c_0(\mathbb{Z})$ and $\ell_p(\mathbb{Z})$ ($1 \le p < \infty$), establish the exact space-independent necessary and sufficient criterion for both branches, and correct the finite weight inequality of `arXiv:2509.11852v2`:

1. **Exact space-independent PSP dichotomy (Main Theorem, §1–§4)**:
   - After isometric diagonal phase conjugation $D^{-1} B_w D = B_{|w|}$, set $v_j = |w_j|$, $q_0 = 1$, $q_j = v_j q_{j-1}$, and define the cumulative left/right masses $L_j = \sum_{s < j} q_s$, $R_j = \sum_{s \ge j} q_s$, and the scalar capacity
     $$H = \sup_{j \in \mathbb{Z}} \frac{\min(L_j, R_j)}{q_j}.$$
   - On every space $X \in \{c_0(\mathbb{Z}), \ell_p(\mathbb{Z}) : 1 \le p < \infty\}$, $B_w$ has PSP if and only if **either** $H < \infty$ (zero-periodic-point branch) **or** the outward-decay / generalized-hyperbolic condition (2) holds (nonzero-periodic-point branch, where $1/q \in \ell_1(\mathbb{Z})$ forces the same nonzero fixed-point ray across all spaces).
   - **Core new passage (§2–§3)**: In the zero-periodic-point branch, exact scalar zero-to-zero excursions force $H < \infty$. Crucially, finiteness of $H$ produces a **single time-independent spatial partition** $I = \{j : L_j \le R_j\}$ (initial interval) and $J = \mathbb{Z} \setminus I$ (final interval) with uniform geometric decay $\sup_{j \in I} q_{j-h}/q_j \le C r^h$ and $\sup_{j \in J} q_{j+h}/q_j \le C r^h$ ($C = H + 2$, $r = 1 - C^{-1}$). Taking the sequence norm *before* summing time lags in the forward/backward telescoping identities yields $\sup_t \|x_t\| \le \frac{C(1+r)}{1-r} \sup_t \|e_t\|$ simultaneously on $c_0$ and every $\ell_p$ ($1 \le p < \infty$), excluding every nonzero bounded full orbit in all spaces.
   - **Exclusion of mixed branches**: Whenever periodic-point existence differs between two spaces (e.g. $q_j = (1 + |j|)^\alpha$ with $\alpha = 1$, giving a fixed point on $c_0, \ell_2$ but none on $\ell_1$), both $H < \infty$ and (2) fail, so PSP fails on every stated space.
2. **Precise correction to `arXiv:2509.11852v2` Theorems 4.11–4.12 (§5)**:
   - Restricted explicitly to the cited preprint `arXiv:2509.11852v2` (making no assertion about the unseen journal text), the as-printed finite disjunction remains *necessary* in the zero-periodic-point branch (via $\delta(1 + W + W^2) H \le \varepsilon$), but fails *sufficiency* even on $c_0$ (witnessed by both $v_j \equiv 1$ and Example 4.8).
   - After normalizing to moduli and correcting the summation index in (b) to $\sum_{i=0}^{l-k-1} v_k \cdots v_{k+i}$ (and time endpoint $m - k + 2$), the one-sided inequality (6) is equivalent window-by-window to $\delta M(k, l, m) \le \varepsilon$ and universally equivalent to $H < \infty$; restoring outer absolute values on positive weights changes fixed-window tests without altering the universally quantified criterion, whereas raw signed weights ($w_j = -1$) still produce false positives without prior phase conjugation.

## Files in This Directory

- `manuscript.md`: Complete, self-contained publication-grade mathematical manuscript (incorporating all independent zero-code blind audit refinements).
- `verify_bilateral_shift_periodic_shadowing.py`: Pure Python 3.9 standard-library offline exact verifier (exact diagonal phase conjugation, window excursion optimality, capacity-to-partition geometric bounds, telescoping & Green identities, corrected vs. printed preprint inequalities, and 26/26 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`).
- `verify_blind_audit_bilateral_shift_periodic_shadowing.py`: Independent zero-shared-code blind-audit offline exact verifier written from scratch solely from `manuscript.md` (1,296 space windows across 27 periodic weight triples, 11×11 exact matrix/operator norms $\ell_1/\ell_2/\ell_\infty$, dyadic shell bounds for $1/(1+|j|)$, forward-shift reflection, and 34/34 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`; 60/60 combined physical mutants killed).

## Independent Reproduction

```bash
python -B -S verify_bilateral_shift_periodic_shadowing.py
python -B -S verify_bilateral_shift_periodic_shadowing.py --mutate
python -B -S verify_blind_audit_bilateral_shift_periodic_shadowing.py
python -B -S verify_blind_audit_bilateral_shift_periodic_shadowing.py --mutate
```

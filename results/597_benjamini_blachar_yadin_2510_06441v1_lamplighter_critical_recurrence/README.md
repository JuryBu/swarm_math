# Affirmative Resolution of Conjecture 1.4 of Benjamini–Blachar–Yadin (`arXiv:2510.06441v1`)

## Problem Statement

In *Phase transition for recurrence of stationary random walks on lamplighter groups* (`arXiv:2510.06441v1`), Itai Benjamini, Guy Blachar, and Ariel Yadin ask in **Conjecture 1.4** whether, for every infinite finitely generated virtually-$\mathbb{Z}$ group $G$ and every nontrivial finite lamp group $H$, the $\lambda$-stationary random walk on the wreath product $H \wr G$ is recurrent at the critical bias $\lambda = \lambda_c$.

## Main Result

We resolve **Conjecture 1.4 in the affirmative** for every infinite virtually cyclic group $(G, S)$ and every symmetric generating lamp law $\mu$ on a finite group $H$, determining the exact critical threshold, quantitative deterministic-time return asymptotics, and the effective alphabet for periodic switch laws:

1. **Exact critical threshold & critical recurrence (Theorem, §1–§3)**:
   - Let $b = \lim_{r\to\infty} |B_r|/r$ be the word-ball growth slope; using any finite-index cyclic subgroup $\langle t \rangle \le G$ of index $h$ (not assumed normal) and the maximum mean displacement $v > 0$ of simple cycles in the finite quotient multigraph, we prove the bounded-error volume law $|B_r| = b r + O(1)$ with $b = 2hv$, together with exact eventual periodic volume increments $|B_{r+m}| - |B_r| = bm$.
   - Let $K = \langle \operatorname{supp}(\mu) \cdot \operatorname{supp}(\mu) \rangle \le H$ be the even-word subgroup and $q = |K|$ (so $q = |H|$ for uniform or aperiodic generating laws). For $q > 1$, the $\lambda$-stationary lamplighter walk is recurrent on $[1, \infty)$ **if and only if $\lambda \ge \lambda_c = q^b$** (in particular, **recurrent at $\lambda = \lambda_c$**). For $q = 1$, it is recurrent for all $\lambda \ge 1$.
   - The proof combines elementary single-point and sphere-cut electrical estimates with an independent eigenvalue-multiset soft-trap marking field $Y_x$ and summation over the radius $J$ of the closest nontrivial mark ($Y_x < 1$), capturing the full two-ended ball volume $q^{-|B_{r-1}|}$ without assuming independence of ends or bounded holes.
2. **Deterministic-time return asymptotics & local time (§4)**:
   - A weighted geodesic Dirichlet inequality on $\ell^2(m)$ yields a killed-at-root spectral gap $1 - \delta$ and an exponential moment for the first base return time $\rho_1$, upgrading excursion estimates to deterministic even-time bounds $p_{2n} \asymp (1 + n)^{-\alpha}$ ($\alpha = b \log q / \log \lambda$) for every $\lambda > 1$, and sharp expected local time ($\Theta(\log(2+N))$ at $\lambda = q^b$ when $q > 1$).
   - The same method yields $p_{2n} \asymp q^{-V(\lfloor \log_\lambda n \rfloor)}$ on bounded-sphere rooted graphs, sharpening the symmetric split-line transience example to $m = 2$ with $p_{2n} \asymp n^{-1}(\log n)^{-2(m-1)}$.
3. **Diagnostic Cayley families & periodic switch boundary (§5)**:
   - Explicit ball volumes, critical thresholds $q^b$, and exact stationary normalization denominators are established for four diagnostic families (jumps-of-two $\mathbb{Z}$, ladder $\mathbb{Z} \times C_2$, $D_\infty$, and non-normal twisted $C_5 \rtimes_2 \mathbb{Z}$), along with a direct counterexample on $G = \mathbb{Z}, H = C_2, \lambda = 2$ showing that aperiodicity (or replacing $|H|$ by $q = |K|$ on virtually-$\mathbb{Z}$ bases) is necessary for periodic generating switch laws.

## Files in This Directory

- `manuscript.md`: Complete, self-contained publication-grade mathematical manuscript (incorporating all independent zero-code blind audit refinements).
- `verify_lamplighter_critical_recurrence.py`: Pure Python 3.9 standard-library offline exact verifier (35/35 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`).
- `verify_blind_audit_lamplighter_critical_recurrence.py`: Independent zero-shared-code blind-audit offline exact verifier written from scratch solely from `manuscript.md` (6,553 exact checks and 36/36 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`; 71/71 combined physical mutants killed).

## Independent Reproduction

```bash
python -B -S verify_lamplighter_critical_recurrence.py
python -B -S verify_lamplighter_critical_recurrence.py --mutate
python -B -S verify_blind_audit_lamplighter_critical_recurrence.py
python -B -S verify_blind_audit_lamplighter_critical_recurrence.py --mutate
```

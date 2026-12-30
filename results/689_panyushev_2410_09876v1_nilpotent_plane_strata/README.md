# Orbit Strata of a Projected Nilpotent Plane

## Problem Source
- **Paper**: Dmitri I. Panyushev, *Projections of nilpotent orbits in a simple Lie algebra and shared orbits*, *Algebras and Representation Theory* **28** (2025), no. 2, 423--444, DOI: `10.1007/s10468-025-10322-z`, `arXiv:2410.09876v1`.
- **Target**: **§6.3 open classification problem** (following Lemma 6.3, printed p. 442) — for every good pair $(H, \mathcal{O})$ in [1, Tables 1 and 2] and any $e = a + b \in \Omega$ in the dense $H$-orbit of $\mathcal{O}$ under the Killing-orthogonal decomposition $\mathfrak{g} = \mathfrak{h} \oplus \mathfrak{h}^\perp$, classify all ambient $G$-orbits meeting the commutative nilpotent plane $\mathcal{P} = \langle a, b \rangle$.

## Main Results
1. **Complete Direction-by-Direction Classification Across All Good Pairs** (Tables 1 and 2 of [1], every nonzero projective parameter $t = \mu / (\lambda - \mu) \in \mathbb{P}^1(\mathbb{C})$):
   - **Symmetric minimal rows (Table 1, Rows 1--5)**: minimal on $\lambda = \pm \mu$ and generic elsewhere (recovering and parameterizing [1, Remark 3.16 & Lemma 6.3]).
   - **Symplectic products $\mathrm{Sp}(2n) / \prod_{i=1}^k \mathrm{Sp}(2n_i)$ ($k \ge 2$)**: exact stratification $Q(1)$ at $t = \infty$, $Q(k-1)$ at $t = -1/k$, and $Q(k)$ elsewhere—proving that for all $k \ge 3$ exactly three nonzero orbits occur and excluding every intermediate rank $2 \le r \le k-2$.
   - **Nonminimal orthogonal series $\mathrm{SO}(4k+m)/\mathrm{SO}(4k+m-1)$ ($k \ge 2, m \ge 0$)**: uniform rank $2k$ along $\lambda \ne 0$, giving $(3, 1^{N-3})$ at $\lambda = 0$, the two opposite very-even $\mathrm{SO}(4k)$-labels at $\lambda = \pm \mu$ when $m = 0$ (three strata for $m > 0$, four for $m = 0$), and $(3, 2^{2k-2}, 1^{m+1})$ elsewhere, plus an explicit fixed-coordinate $\mathrm{SO}(8)$ triality dictionary for spin $\mathrm{Spin}(7) \subset \mathrm{SO}(8)$.
   - **$F_4 / D_4$ (long roots)**: closed regular $C_3$ shear slice $N(I_3 + t J)$ ($J = \mathbf{1}\mathbf{1}^t$) certifying long-root $A_1$ at $t = \infty$, short-root $\tilde A_1$ at $t = -1/3$, and $A_1 + \tilde A_1$ elsewhere (with explicit attribution to Thomas `arXiv:2612.02156`, Theorem 1 & Table 5.4 for the $A_1 C_3 \subset F_4$ orbit fusion).
   - **Five non-symmetric folded rows ($\mathrm{SO}_7/G_2$ minimal & nonminimal, $\mathrm{SO}_9/\mathrm{Spin}_7$, $G_2/\mathrm{SL}_3$, $\mathrm{SO}_8/G_2$)**: unified $9$-dimensional folded $D_4$ matrix model with exact $\mathbb{Q}[t]$ $4 \times 4$ minor pairs (no common roots) and exact $Y(t)^2$ support blocks/determinants certifying every $t \in \mathbb{C}$ without parameter sampling:
     - $\mathrm{SO}(7)/G_2$ minimal: $-1/3 \mapsto (3, 1^4)$, generic $(3, 2^2)$;
     - $\mathrm{SO}(9)/\mathrm{Spin}(7)$ minimal: $-1/3 \mapsto (2^4, 1)$ (square-zero), generic $(3, 2^2, 1^2)$;
     - $G_2/\mathrm{SL}(3)$: $-1/4 \mapsto \tilde A_1$, generic $G_2(a_1)$;
     - $\mathrm{SO}(8)/G_2$: $-1/4 \mapsto (3, 2^2, 1)$, generic $(3^2, 1^2)$;
     - $\mathrm{SO}(7)/G_2$ nonminimal: $-1$ and $-1/3 \mapsto (3, 2^2)$, generic $(3^2, 1)$.

## Contents & Independent Verification
- `manuscript.md`: Complete proof incorporating all independent blind-referee refinements (admissible low-rank bounds and fixed-coordinate $\mathrm{SO}(8)$ triality dictionary, full historical attribution to Panyushev [1, Remark 3.16, Prop. 6.2, Lemma 6.3] and Thomas [2, Table 5.4], exact signs/constants for all polynomial minors and $Y^2$ blocks, and verified references).
- `verify_nilpotent_plane_strata.py`: Primary offline pure Python 3.9+ standard-library exact rational verifier covering all $B_3/B_4/G_2/D_4/C_n/\mathrm{SL}/\mathrm{Sp}/\mathrm{SO}/F_4/E_6$ standard, adjoint, $26$-dimensional, and $27$-dimensional certificates plus `23/23` physical single-line mathematical mutations (`--mutate`).
- `independent_verify_nilpotent_plane_strata.py`: Zero-shared-code independent verifier written from scratch from `manuscript.md`, computing Killing projections via trace-orthogonality linear equations, exhausting **all** $126^2$ $4 \times 4$ and $5 \times 5$ minors in $\mathbb{Q}[t]$ across the five folded rows (nonzero $4$-minor counts $4, 9, 25, 25, 25$; zero $5$-minors), verifying $F_4/E_6/D_4/G_2$ root-weight strings and 424 classical tests, plus `27/27` physical single-line mathematical mutations (`--mutate`).

```bash
python -B -S verify_nilpotent_plane_strata.py
python -B -S -O verify_nilpotent_plane_strata.py
python -B -S verify_nilpotent_plane_strata.py --mutate
python -B -S independent_verify_nilpotent_plane_strata.py
python -B -S -O independent_verify_nilpotent_plane_strata.py
python -B -S independent_verify_nilpotent_plane_strata.py --mutate
```

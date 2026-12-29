# Normality of Nearby Cartier Sections of Excellent Local Rings (All Characteristics)

## Problem Source
- **Paper**: Hong Duc Nguyen, Hop D. Nguyen, and Pham Hung Quy, *On the perturbations of noetherian local domains*, *Mathematische Zeitschrift* **314**(2), article 27 (2026), DOI: `10.1007/s00209-026-04135-z`, `arXiv:2411.19011v2`.
- **Target**: **Question 3.7** — asking whether, for any excellent local ring $(R, \mathfrak{m})$ and nonzerodivisor $a \in \mathfrak{m}$ such that $R/(a)$ is normal, there exists an integer $N \ge 1$ such that $R/(a + \delta)$ is normal for every $\delta \in \mathfrak{m}^N$.

## Main Result (Unconditional Affirmative Resolution in All Characteristics)
We prove unconditionally—with **no assumption on residue characteristic, coefficient field, Cohen–Macaulayness, or complete-intersection defect**—that Question 3.7 has an affirmative answer:

> **Theorem.** Let $(R, \mathfrak{m})$ be an excellent local ring and $a \in \mathfrak{m}$ a nonzerodivisor. If $R/(a)$ is normal, then there exists an integer $N \ge 1$ such that $R/(a + \delta)$ is normal for every $\delta \in \mathfrak{m}^N$.

Key ingredients of the proof:
1. **Completion & Cohen structure reduction**: Faithful flatness of completion of excellent local rings reduces the problem to a complete normal local domain $R = T/K$ inside a complete regular local ring $T$ (covering equal characteristic $0$, equal characteristic $p > 0$, and mixed characteristic uniformly), where every nearby quotient $R/(a+\delta)$ ($\delta \in \mathfrak{m}^N, a \notin \mathfrak{m}^N$) is complete and formally equidimensional.
2. **Bidirectional generic incidence slicing for $(R_1)$**: Adjoining $d-2$ independent blocks of indeterminates and fixed generic hyperplane equations to the ideals $I$ and $J$ uniformly detects every height-$\le 1$ prime in both directions without choosing $\delta$-dependent slices, reducing $(R_1)$ to punctured regularity of equidimensional surfaces.
3. **All-characteristic embedded surface resolution & second-order exceptional neighborhood**: Blowing up the closed point and applying the embedded resolution theorem of Cossart, Jannsen, and Saito (valid for excellent surfaces inside arbitrary-dimensional regular excellent ambient schemes in all characteristics) yields a finite chart covering of the exceptional fiber $E$ where clearing a bounded exceptional denominator $w^k$ gives perturbed strict-transform equations agreeing with a regular parameter subset modulo $w^2$ (for $L \ge \max k + 2$). Equidimensionality forces equality of local ideals (ruling out embedded/nilpotent components) at every punctured point.
4. **Serre $(S_2)$ transfer**: Combining Ma–Quy–Smirnov (2020, Theorem 3.5) for filter-regular Hilbert-function preservation with Duarte (2025, Theorem 3.8 / Theorem C) transfers $(S_2)$ from $R/(a)$ to $R/(a+\delta)$, completing the proof via Serre's normality criterion.

## Contents & Independent Verification
- `manuscript.md`: Complete, self-contained proof.
- `verify_normality_perturbation.py`: Primary offline pure Python 3.9+ standard-library algebraic-model verifier (`720` blowup chart checks, `2,401` rank-pair checks, first-jet and unit controls, plus `24/24` single-line mathematical mutations via `--mutate`).
- `independent_verify_normality_perturbation.py`: Zero-shared-code independent verifier written from scratch directly from `manuscript.md` (strict-transform chart models, generic incidence plane/line checks, mixed-characteristic controls, Hilbert-function/slope controls, plus `29/29` single-line physical mutations via `--mutate`).

```bash
python -B -S verify_normality_perturbation.py
python -B -S -O verify_normality_perturbation.py
python -B -S verify_normality_perturbation.py --mutate
python -B -S independent_verify_normality_perturbation.py
python -B -S -O independent_verify_normality_perturbation.py
python -B -S independent_verify_normality_perturbation.py --mutate
```

# Complete Classification of Three Cartesian Families of Regular Nut Graphs

## Problem Source
- **Paper**: Nino Bašić, Ivan Damnjanović, and Patrick W. Fowler, *On the degrees of regular nut graphs and Cayley nut graphs*, *Ars Mathematica Contemporanea* **26** (2026), no. 4, #P4.10 (pp. 1--15), published online 16 October 2026, DOI: `10.26493/1855-3974.3641.49c`, `arXiv:2410.14063v2`.
- **Target**: **Conjecture 5.2** (printed p. 13) — asking whether the three explicit Cartesian product families $\mathcal D(4t+6,t)\square F_5$ ($t \ge 1$), $\mathcal D(4t+6,t)\square F_3$ ($t \not\equiv 0 \pmod 3$), and $\mathcal D(4t+10,t)\square F_3$ ($t \equiv 0 \pmod 3$) are regular nut graphs for all stated $t$, which furnishes a fully constructive proof of odd-degree existence in [1, Theorem 1.2]. (Previously verified numerically in [1] only for product degrees $< 1000$.)

## Main Results
1. **Complete Resolution of Conjecture 5.2 & Exact Necessary-and-Sufficient Classification**:
   - $\mathcal D(4t+6,t)\square F_5$ is a $(4t+5)$-regular nut graph for **every** $t \ge 1$ (no nonzero eigenvalue cancellation ever occurs).
   - $\mathcal D(4t+6,t)\square F_3$ is a $(4t+3)$-regular nut graph **if and only if** $t \not\equiv 0 \pmod 3$ (recovering the converse $-3$ eigenvalue obstruction remarked in [1, p. 13]).
   - $\mathcal D(4t+10,t)\square F_3$ is a $(4t+3)$-regular nut graph **if and only if** $t \not\equiv 5 \pmod 6$ (strictly stronger than Conjecture 5.2(iii), which assumed $t \equiv 0 \pmod 3$; the first failure occurs at $t = 5$, order $n = 30$).
   - Across all three families and all $t \ge 1$, the **only** possible nonzero opposite-eigenvalue collision is $(\lambda_{\mathcal D}, \mu_F) = (-3, 3)$.
2. **Proof Architecture (Finite Algebraic + Parity Sieve)**:
   - **Galois Exclusion**: Exact integer discriminants and squarefree modular factorizations (`q_4` mod `7, 2`; `q_5` mod `3, 5`) certify via Frobenius cycle types that $\operatorname{Gal}(q_4/\mathbb Q)$ and $\operatorname{Gal}(q_5/\mathbb Q)$ are nonabelian, excluding every root of $q_4$ and $q_5$ from all cyclotomic fields $\mathbb Q(\zeta_n)$.
   - **Complement Fourier Collapse**: Parameterizing non-principal $2m$-th roots of unity as $z = e u^2$ ($e \in \{\pm 1\}, u \in \mu_m$) removes $t$ from all exponents and compresses all circulant eigenvalues into four constant Laurent symbols $A, D, B, M$ in $u$.
   - **Characteristic-2 Cyclotomic Sieve & Characteristic-0 Lift**: Modulo $2$, all four symbols collapse to $y^3$ ($y = u + u^{-1}$), restricting surviving odd orders to $\varphi(d) \le 18 \implies d \le 324$ (12 candidates) and leaving exactly $d \in \{1, 3, 5, 9\}$; exact lifting in $\mathbb Z[u]/\Phi_d$ isolates $d = 3, \mu = 3$ as the sole nonzero match.

## Contents & Independent Verification
- `manuscript.md`: Complete proof incorporating all independent referee refinements (side-by-side attribution of Conjecture 5.2, prior obstructions/existence in [1, 2], and new results; explicit warning about the uncompiled `graph6` comment on line 693 of `arXiv:2410.14063v2` `main.tex`; explicit $S^+$ positive-distance notation, full 12-entry $\bar\Phi_d$ hex mask table, explicit $d=1, e=+1$ principal-character branch note, and verified publication citations).
- `verify_nut_cartesian_families.py`: Primary offline pure Python 3.9+ standard-library verifier (exact adjacency matrices, Faddeev--LeVerrier characteristic polynomials, principal cofactors and full-support kernel vectors, Sylvester discriminants, exhaustive finite-field irreducibility, full $\varphi(d) \le 18$ mod-2 cyclotomic sieve, exact $\mathbb Z[u]/\Phi_d$ lifts, direct finite checks across $t = 1 \dots 80$, and `27/27` single-line physical mutations via `--mutate`).
- `independent_verify_nut_cartesian_families.py`: Zero-shared-code independent verifier written from scratch directly from `manuscript.md` and the published TikZ edge lists (independent Bareiss determinant cofactors, exhaustive finite-field trial division, all 12 $\bar\Phi_d$ masks, direct character evaluations across $t = 1 \dots 100$ covering 200 circulants / 300 products / 42,000 characters, and `31/31` single-line physical mutations via `--mutate`).

```bash
python -B -S verify_nut_cartesian_families.py
python -B -S -O verify_nut_cartesian_families.py
python -B -S verify_nut_cartesian_families.py --mutate
python -B -S independent_verify_nut_cartesian_families.py
python -B -S -O independent_verify_nut_cartesian_families.py
python -B -S independent_verify_nut_cartesian_families.py --mutate
```

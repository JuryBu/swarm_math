# Polynomial Toeplitz Data and Closed Shift-Covariant Realizations on Hardy Spaces

## Problem Source
- **Paper**: G. J. Groenewald, S. ter Horst, J. J. Jaftha, and A. C. M. Ran, *A Toeplitz-like operator with rational matrix symbol having poles on the unit circle: matrix representation and spectral analysis*, *Afrika Matematika* **36** (2025), no. 2, article 68, 1--15, DOI: `10.1007/s13370-025-01291-z`, `arXiv:2409.19113v1`.
- **Target**: **Remark 2.2** (published VoR pp. 5--6; `arXiv:2409.19113v1`, p. 5, `GtHJR7arXiv.tex:390-415`), asking whether a prescribed block Toeplitz matrix acting on vector polynomials in $H^p(\mathbb{D}; \mathbb{C}^m)$ ($1 < p < \infty$, $1 \le m < \infty$) with first column in $H^p(\mathbb{D}; \mathbb{C}^m)$ defines an unbounded Toeplitz operator satisfying Sarason's four axioms (i)--(iv), and whether such a realization is unique.

## Main Results
1. **Complete Necessary and Sufficient Existence Criterion (Theorem 1)**:
   - For arbitrary $1 < p < \infty$ and finite matrix multiplicity $m \ge 1$, the polynomial block Toeplitz action $T_0$ admits a closed shift-covariant realization satisfying all four Sarason axioms if and only if $T_0$ is closable, if and only if the dual coefficient test domain $D(T_0^*)$ is norm-dense in $H^q(\mathbb{D}; \mathbb{C}^m)$, if and only if the reflected adjoint formal coanalytic tail $F(z) = \sum_{n \ge 1} a_{-n}^* z^n$ has all entries in the Smirnov class $N^+$.
   - Whenever this condition holds, the graph closure $T_{\min} = \overline{T_0}$ automatically satisfies all four Sarason axioms (including forward shift invariance and backward division at zero) and is the least realization. Explicit scalar and block obstructions ($a_{-n} = 2^n$ and $a_{-n} = 2^{n^2}$) rule out unconditional existence from first-column integrability alone.
2. **Geometric Quotient Classification, Dual-Test Maximality, and Bounded-Column Uniqueness (Theorem 2, Propositions 3--4)**:
   - All realizations ordered by graph inclusion correspond bijectively to closed subspaces $W \subset (X \oplus X) / G_0$ satisfying $W \cap J = 0$ and $r W = W$ for the induced backward-shift quotient map $r$.
   - Every bounded outer multiplier $d$ with $d P \subset D(T_0^*)$ produces a realization $T_d = (T_0^*|_{dP})^*$ maximal among realizations containing $dP$ in their adjoint domain; when a nonzero outer polynomial $d$ satisfies $d F \in H^\infty$ and $|d|\|A\| \in L^\infty$, $T_d$ is genuinely greatest among *all* realizations.
   - If $A \in H^\infty$ entrywise (including any rational first column in $H^p$) and the data are closable, the realization is unique for every $m \ge 1$ (extending the scalar $H^s$ shift-commutant theorem of Hadwin--Liu--Nordgren [8, Theorem 4 and Corollaries 3--4] to arbitrary coupled finite matrix domains).
3. **Genuine Nonuniqueness for Every $(p, m)$ & Non-Greatest Row Maximal Remark (Theorem 5 & Remark)**:
   - Extending the classical $p=2$ Hilbert-space separation of Hartman--Wintner [9] (see also Gérard--Pushnitski [10, Appendix A]) to all conjugate pairs $(p, q)$ with $1 < p < \infty$, the explicit symbol $\phi = (1-z)^\alpha (1-\bar{z})^{\beta-1}$ ($\epsilon = \min(1/p, 1/q)/4$, $\alpha = 1/p - \epsilon$, $\beta = 1/q - \epsilon$) strictly separates $T_{\min} \subsetneq T_1$ for the *same polynomial matrix* at every $(p, m)$, yielding continuously many distinct realizations for $m \ge 2$.
   - For $1 < p < 2$ and purely analytic $A = u = (1-z)^{-1/2}$, the one-dimensional graph enlargement $G(M_A) + \operatorname{span}\{(u, 0)\}$ is a legitimate Sarason realization strictly larger than the maximal row realization $T_1 = M_A$.

## Contents & Independent Verification
- `manuscript.md`: Complete short paper incorporating all independent referee refinements (adding Hadwin--Liu--Nordgren [8] for scalar $H^s$ shift-commutant attribution, Hartman--Wintner [9] and Gérard--Pushnitski [10, Appendix A] for the 1954 Hilbert-space same-matrix precedent, crediting Suárez via Rosenfeld [4, Thm. 6.10], specifying [7, Props. 6.1 and 6.4] and publisher byline `J. Jaftha`, qualifying existence of $d$ to closable data and the chosen-line realization as the scalar row realization, labeling Theorem 2 as a geometric quotient criterion, and separating v1 vs. VoR pagination).
- `verify_sarason_block_toeplitz.py`: Primary offline pure Python 3.9+ standard-library verifier checking $m=2$ block Toeplitz forward/backward/adjoint identities, base-2 geometric and superexponential obstructions, all-$p$ rational power-series branch cancellations, reflection identities, the $1 < p < 2$ outside-row enlargement, and `27/27` physical single-line mathematical mutations (`--mutate`).
- `independent_verify_sarason_toeplitz.py`: Zero-shared-code independent verifier written from scratch from `manuscript.md`, verifying $m=3$ asymmetric block Toeplitz forward/backward/quotient-lift and polynomial-outer adjoint identities, $2 \times 2$ matrix meromorphic-pole determinant cancellation ($\det L(1/2) = 0$), base-3 vertical-fiber obstructions, exact rational complex unit-circle Pythagorean-point reflection identities, $m=3$ complex-line orthogonal separation, 24-term exact expansions for the $1 < p < 2$ remark, and `22/22` independent physical single-line mathematical mutations (`--mutate`).

```bash
python -B -S verify_sarason_block_toeplitz.py
python -B -S -O verify_sarason_block_toeplitz.py
python -B -S verify_sarason_block_toeplitz.py --mutate
python -B -S independent_verify_sarason_toeplitz.py
python -B -S -O independent_verify_sarason_toeplitz.py
python -B -S independent_verify_sarason_toeplitz.py --mutate
```

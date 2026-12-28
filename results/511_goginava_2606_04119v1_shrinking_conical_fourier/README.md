# Thin Sets of Rectangular Fourier Sums along Shrinking Cones (Goginava Questions 1 and 2)

## Target Problem

- **Source**: U. Goginava, *Almost everywhere divergence of double Fourier series along shrinking conical regions*, [arXiv:2606.04119v1](https://arxiv.org/abs/2606.04119v1), Section 7, Question 1 and Question 2 (`DivConeTrig_02_06_2026_RMI.tex`, lines 965–969 and 989–992, PDF pp. 12–13).
- **Questions**: For $\Omega_\lambda = \{(M,L) \in \mathbb{N}^2 : (1+\lambda_M)^{-1} \le M/L \le 1+\lambda_L\}$ with $\lambda_n > 0$ and $\sup_n n\lambda_n = \infty$:
  - **Question 1**: Without assuming $\{\lambda_n\}$ is nonincreasing, does there always exist $f \in L^2(\mathbb{T}^2)$ whose symmetric rectangular partial sums $S_{M,L}f$ diverge a.e. along $\Omega_\lambda$?
  - **Question 2**: Assuming $\{\lambda_n\}$ is nonincreasing, does there exist a continuous function $f \in C(\mathbb{T}^2)$ whose symmetric rectangular partial sums $S_{M,L}f$ diverge a.e. along $\Omega_\lambda$?

## Result Summary

We settle both questions completely (`proof.md`):

- **Question 1 — Negative (Theorem 1, Bounded-Overlap Convergence Criterion)**: Writing $w(n) = \lfloor n\lambda_n \rfloor$ and $I_n = (n, n+w(n)] \cap \mathbb{Z}$, whenever the overlap multiplicity $D = \sup_{r \ge 1} \#\{n : r \in I_n\}$ is finite, the symmetric rectangular partial sums $S_{M,L}f$ converge to $f$ a.e. along $\Omega_\lambda$ for *every* $f \in L^2(\mathbb{T}^2)$, via an explicit arm-error square-sum bound $\sum_n \|H_n\|_2^2 \le C^2 D \|f\|_2^2$ combining Tevzadze/Fefferman square convergence with one-dimensional Carleson–Hunt. Choosing sparse peaks (even with arbitrarily fast growing heights $b_k$ or genuinely shrinking peak apertures $\lambda_{4^k} = 2^{-k}$) yields $D \le 1$ with $\sup_n n\lambda_n = \infty$, refuting Question 1. (As noted explicitly in `proof.md`, the qualitative negative answer to Question 1 already follows from Sjölin 1971 Thm. 7.3 at lacunary anchors, and the qualitative finite-$D$ conclusion also follows by $D$-coloring the intervals $I_n$ into at most $2D+1$ monotone paths via Tevzadze/Kojima 1977.)
- **Question 2 — Affirmative in Stronger Everywhere-Unbounded Real Continuous Form (Theorem 2, Thick Diagonal Windows)**: For *any* index set $E \subseteq \mathbb{N}^2$ containing integer squares $[h, h+W]^2 \cap \mathbb{Z}^2$ with both $h$ and $W$ simultaneously unbounded (which holds for every nonincreasing $\lambda_n > 0$ with $\sup_n n\lambda_n = \infty$), there exists a real continuous function $f \in C(\mathbb{T}^2)$ such that $\lim_{B \to \infty} \sup_{(M,L) \in E,\, \min(M,L) \ge B} |S_{M,L}f(z)| = \infty$ at **every** point $z \in \mathbb{T}^2$. We give both a quantitative flat-top Fejér lattice chirp construction (achieving $|Z(z)| \ge (4\pi)^{-1} \log Q$ uniformly on a fixed rectangle of area $1/32$, tiled by 32 translates with three-phase realification and separated four-corner mixed differences) and an independent qualitative localization proof from classical unrestricted divergence (or Lewko's finite uniform block).
- **Scope Note**: The cutoffs yielding unbounded partial sums in Theorem 2 depend on the point $z$; no single sequence of cutoffs diverging to infinity uniformly at all points is claimed.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript against the official arXiv v1 TeX source (`DivConeTrig_02_06_2026_RMI.tex`, 42,900 bytes, SHA-256 `d34201164e8505b36c8af76ca600d9a220e0bcd52fb377bbd4031372f5a83f3d`; v2 confirmed HTTP 404) and public literature indexes, reporting **0 P0 (fatal), 0 P1 (major), and 3 P2 (minor)** attribution/comparison items (Q1 qualitative answer `PREEMPTED` by Sjölin 1971 / Kojima 1977; Q2 all-aperture continuous theorem `OVERLAP_SUBSTANTIAL` with Lewko `Hexagon 2612.09972v1` §2 Lemma 4, Antonov 2014, and classical localization; no exact prior printed all-aperture theorem located). All three minor revisions are incorporated in `proof.md`:

1. **P2.1 (Monotone-path coloring attribution, Abstract & Section 2)**: Explicitly documented the greedy $D$-coloring decomposition of finite-overlap arms into at most $2D+1$ monotone paths (yielding the qualitative bounded-overlap conclusion from Tevzadze/Kojima 1977 Thm. 1) alongside Sjölin 1971 Thm. 7.3, distinguishing both from the quantitative arm-error square-sum bound.
2. **P2.2 (Side-by-side placement of Lewko's finite uniform block, Section 3 & Section 4)**: Placed Lewko (`Hexagon 2612.09972v1`, §2 Lemma 4 and pp. 5–7) explicitly beside the flat-top block, acknowledging shared Fejér lattice interpolation, three phases $(1,1,i)$, reflected boxes, four-corner mixed differences, and separated-scale telescoping, while noting the exact flat-top central weights and arbitrary escaping-square scope.
3. **P2.3 (Exact literature comparison, Section 5 & References)**: Compared Antonov (2014, p. 498: $(\log\lambda_n)^2 = o(\log n)$, excluding e.g. $\lambda_n = n^{-1/2}$) and Antonov (2017, Thm. 2), distinguished Bakhvalov's (1997/2002) fixed-eccentricity quantifiers $\rho > 1$ from moving shrinking-cone thresholds $1+\lambda_n$, and added Bakhbukh–Nikishin (1973, §4, p. 1196) as a modulus-of-continuity antecedent.

## Exact Independent Verification

Two independently authored pure Python 3.9 standard-library exact-arithmetic scripts (zero shared code, zero floating point, zero assertions, zero true division, exact integer/Fraction/cyclotomic-ring arithmetic and physical single-line source mutation killing) accompany the proof:

| Script | Size (bytes) | SHA-256 | Independent checks & physical mutants killed |
|---|---:|---|---|
| `verify_goginava_2606_04119v1_conical_fourier.py` | 9,221 | `d66ca199137af35c4d237ca5cd1559a67b06f444cbe117a05bf225901ca58b74` | Exact cone/arm equivalence, sparse-peak overlap, flat-top Fejér lattice Fourier identities, exact chirp summation, three-phase realification bound, 32-translate torus tiling; **34/34** physical single-line mathematical mutants killed across both modes |
| `verify_goginava_2606_04119v1_referee.py` | 9,937 | `2ea7d1547e16db727bcdf10ef604bf5b6185a0624e4b9bbd98148f63d17df788` | Independent verification over $24^2$ cone pairs, 35 integer windows, cyclotomic ring $\mathbb{Z}[X]/(X^{Q/2}+1)$ Fejér autocorrelation ($Q=4,8,16$, 460 frequency pairs), 36,450 three-scale/three-carrier/two-sign mask checks, 729 exact rational unit-circle phase checks, 128 product-face tiling tests; **34/34** physical single-line mathematical mutants killed across both modes |

Both scripts exit with code `0`, empty `stderr`, and byte-identical `stdout` across normal and optimized CPython 3.9 runs (`68/68` combined physical one-line mathematical mutants killed across both modes):

```bash
python -B -S verify_goginava_2606_04119v1_conical_fourier.py
python -B -S -O verify_goginava_2606_04119v1_conical_fourier.py
python -B -S verify_goginava_2606_04119v1_referee.py
python -B -S -O verify_goginava_2606_04119v1_referee.py
```

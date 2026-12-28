# Leading Coefficients and the Second Gap in Polynomial Volume Growth (Resolution of Hu–Jiang Conjecture 1.9 & Fivefold Spectrum)

## Problem Statement

Let $X$ be an integral normal projective variety of dimension $d$ over a field $K$ and $f \in \operatorname{Aut}_K(X)$ a zero-entropy automorphism with first-degree growth $\deg_1(f^n) \asymp n^k$ ($k \in 2\mathbb{Z} \cap [0, 2d-2]$) and polynomial volume growth $v = \operatorname{plov}(f)$. In *A lower bound for polynomial volume growth of automorphisms of zero entropy* ([arXiv:2604.21398v2](https://arxiv.org/abs/2604.21398v2)), Fei Hu and Chen Jiang determined the exact spectrum of $\operatorname{plov}(f)$ in dimension $d = 4$, proved the submaximal rigidity statement for $d \le 7$, and posed **Conjecture 1.9 (Second Gap Principle)** for all $d \ge 2$ together with **Question 5.3** (cf. Lin–Oguiso–Zhang Question 1.5(2)), whose minimal open case was $(d, k) = (5, 4)$ with the single open value $v = 15$.

## Main Results (`proof.md`)

1. **Resolution of Conjecture 1.9 (Second Gap Principle) in all dimensions $d \ge 2$ over arbitrary fields (Theorem A)**:
   - For every $d \ge 2$ and every base field $K$, $k = 2d - 4 \iff \operatorname{plov}(f) = (d-1)^2 + 1$, and no value of $\operatorname{plov}(f)$ lies strictly in $((d-1)^2 + 1, d^2)$.
   - Proved by combining formal single-slot leading-coefficient extraction of the full dynamical intersection polynomial $P(x_1,\dots,x_d)$ (preserving translation invariance, lattice nonnegativity, and lexicographic positive endpoints) with the classical $\mathfrak{sl}_2$ center bound $[D, R] = mK - 2E$, bypassing the nonzero below-center linear kernels of Hu–Jiang's truncated incidence matrix (e.g., nullity $13$ at $d = 8$).
2. **Complete classification of the fivefold spectrum and sevenfold $k = 4$ slice (Theorem B)**:
   - In dimension $d = 5$ at $k = 4$, the translation-invariant width-$\le 4$ top-degree candidate space is $1$-dimensional (corresponding classically to the binary-quartic invariant $I \cdot J$). Evaluating on the four-point orbit slice $(z_1,z_2,z_3)=(-1,0,1)$, $u=(-2,-1,0,1)$ produces a $4 \times 4$ integer Gram matrix with determinant $245{,}366{,}784 > 0$ and exact $LDL^\top$ pivots $(1872, -208/9, -272/13, +4608/17)$ of signature $(2,2)$, contradicting the mixed Hodge index theorem (and Brändén–Huh Theorem 4.6) and eliminating $v = 15$.
   - Complete fivefold spectrum over any field $K$: $\{5\}$ ($k=0$), $\{7,9\}$ ($k=2$), $\{11,13\}$ ($k=4$), $\{17\}$ ($k=6$), $\{25\}$ ($k=8$).
   - Same mixed-index slice obstruction eliminates $v = 21$ at $(d, k) = (7, 4)$ (determinant $1{,}424{,}863{,}789{,}056 > 0$, pivots $(32448, -22188/169, -240480/1849, +2147328/835)$), establishing the exact $(7, 4)$ spectrum $\{13, 15, 17, 19\}$.
3. **Recursive necessary upper bounds for general $(d, k)$ (Proposition 5.1) & arbitrary-field reduction (§6)**:
   - Establishes a general prefix-extraction recursion preserving mixed-index slice obstructions without constructing lower-dimensional varieties, strictly improving parity-adjusted bounds such as $(8, 8): 40 \to 38$ and $(9, 10): 53 \to 51$ (while explicitly noting that $(8, 4)$ value $24$ and general non-divisible Question 5.3 remain open).
   - Gives a complete arbitrary-field reduction via the fundamental cycle $[X_{\overline{K}}] = \sum \ell_i [Z_i]$, finite normalizations, and Galois transitivity, plus direct elliptic-curve power realization over $K$.

## Verification Artifacts

Two independent, zero-shared-code pure Python 3.9 standard-library exact verifiers are included:

- `verify_hu_jiang_2604_21398v2_plov_second_gap.py`: Verifies the $\mathfrak{sl}_2$ center identities, multiplicity matrix non-scalability, $1$-dimensional kernel uniqueness for $(5, 4)$ and $(7, 4)$, exact $4 \times 4$ mixed-index principal minors (`245366784`, `1424863789056`), fivefold & sevenfold spectra, recursive prefix sieve (`(8,8)<=38`, `(9,10)<=51`, `(8,4)<=24`), abelian geometric controls, and `--mutations` (`38/38` physical single-line mutations killed identically in `-B -S` and `-B -S -O`).
- `verify_hu_jiang_2604_21398v2_referee.py`: Independent clean-room verifier computing exact rational RREF kernels, independent $LDL^\top$ inertia pivots (`+ - - +`), `405` center tensor probes, `95` abelian partition realizations with `590` extracted slice checks, recursive prefix evaluations, and `--mutations` (`37/37` physical single-line mutations killed identically in `-B -S` and `-B -S -O`).

### Reproduction

```sh
python -B -S verify_hu_jiang_2604_21398v2_plov_second_gap.py
python -B -S -O verify_hu_jiang_2604_21398v2_plov_second_gap.py
python -B -S verify_hu_jiang_2604_21398v2_plov_second_gap.py --mutations

python -B -S verify_hu_jiang_2604_21398v2_referee.py
python -B -S -O verify_hu_jiang_2604_21398v2_referee.py
python -B -S verify_hu_jiang_2604_21398v2_referee.py --mutations
```

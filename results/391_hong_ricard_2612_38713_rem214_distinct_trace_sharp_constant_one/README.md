# Sharp Constant One for the Distinct-Index Trace Inequality in Every Integer Degree (Hong–Ricard, Remark 2.14)

## Overview

This directory resolves the constant-one question in **Remark 2.14** (following Theorem 2.13, equation (21)) of G. Hong and É. Ricard, *A noncommutative Ionescu-Wainger multiplier theorem* (`arXiv:2612.38713v1`), for every integer degree \(r \ge 2\) and every semifinite von Neumann algebra \((\mathcal{M}, \tau)\) with a normal semifinite faithful trace.

- **Main Theorem (optimal constant \(C_r = 1\) in every integer degree \(r \ge 2\))**:
  For every finite family \(f_1, \ldots, f_n \in L_r^+(\mathcal{M}, \tau)\) with \(S = \sum_{i=1}^n f_i\), \(T_r = \tau(S^r)\), and \(D_r = \sum_{i_1,\ldots,i_r\text{ distinct}} \tau(f_{i_1}\cdots f_{i_r})\),
  \[
  -\left(1 - \frac{2}{r}\right) T_r \le D_r \le T_r, \qquad |D_r| \le T_r,
  \]
  with uniform optimal absolute constant \(C_r = \sup_{T_r > 0} |D_r|/T_r = 1\) (without any matricial approximation hypothesis or summand-count threshold).
- **Key mechanism**:
  Reduce to a block Gram operator \(G = XX^* \in L_r^+\) affiliated with \(M_{n+1}(\mathcal{M})\). For spectral projections \(P_1,\ldots,P_r\) at arbitrary thresholds, anchor the trace at a minimum-trace projection \(P_1\) and expand biased Boolean reflections \(R_j = 2P_j - 1\) against a random diagonal involution \(Z = \sum_i \varepsilon_i E_i\) (\(Z^2 = 1\)); Chebyshev leading-coefficient extraction yields \(|K(P_1,\ldots,P_r)| \le \min_j \sigma(P_j)\) without dimensional loss, and for nested spectral layers the per-layer minima integrate *exactly* to \(\sigma(G^r) = \tau(S^r)\).
- **Exact cubic signed range \([-1/8, 1]\) and explicit sign failure for all \(r \ge 3\)**:
  The sum-of-squares identity \(8D_3 + T_3 = \sum_i \|(4f_i - 3S)f_i^{1/2}\|_2^2\) pins down the exact cubic signed range \([-1/8, 1]\) (attained at \(-1/8\) by the integer tetrahedral frame) and characterizes equality. Three fixed \(2\times 2\) integer PSD matrices padded by \(r-3\) labeled identities yield \(D_r = -3r! < 0\) in every integer degree \(r \ge 3\).
- **Attribution**:
  Boolean/Chebyshev extraction of distinct words (Zhong, *Frontiers Appl. Math.* 2, 2026, `doi:10.3934/fam.2026008`), endpoint retention, identity padding, and Thomas Ahle's one-sided finite-matrix statement (Math.SE 5056729, 2025-04-16, without proof) are explicitly cited and distinguished in Section 6 of `proof.md`.

## Files

- `proof.md`: Complete, self-contained proof in arbitrary semifinite von Neumann algebras.
- `verify_hong_ricard_2612_38713_rem214.py`: Zero-float, pure Python 3.9 standard-library verification companion (exact Chebyshev extraction in \(\mathbb{Q}[\cos(k\pi/r)]\), anchored Boolean reflection identities, nested spectral layer integration, cubic SOS and tetrahedral extremum, all-degree \(2\times 2\) negative witnesses, and 28 physical source-code mutations verified in both `-B -S` and `-B -S -O` modes).

## Verification

```bash
python -B -S verify_hong_ricard_2612_38713_rem214.py
python -B -S -O verify_hong_ricard_2612_38713_rem214.py
python -B -S verify_hong_ricard_2612_38713_rem214.py --mutate
python -B -S -O verify_hong_ricard_2612_38713_rem214.py --mutate
```

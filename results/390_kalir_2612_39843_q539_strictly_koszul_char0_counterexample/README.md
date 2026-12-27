# Order-Ideal Obstruction to Strictly Koszul Presentations in Characteristic Zero (Kalir–Pollicove–Watson, Question 5.3.9)

## Overview

This directory resolves **Question 5.3.9** of D. Kalir, K. Pollicove, and R. Watson, *Systems of higher homotopies and Koszul homomorphisms* (`arXiv:2612.39843v1`), in the **negative** in characteristic zero.

- **Counterexample (characteristic zero)**:
  Let \(R = \mathbb{Q}[a,b,c,x,y]_{(a,b,c,x,y)}\) and \(S = R/(ax, bxy, cy)\).
  The quotient map \(R \to S\) has a minimal Taylor resolution of ranks \((1,3,3,1)\), formal derived fibre, and Koszul Tor algebra \(B = \operatorname{Tor}^R(S,\mathbb{Q})\) with indecomposable generator counts \((q_1, q_2, q_3) = (3, 2, 1)\).
- **Presentation-independent obstruction**:
  For any local quotient with \(\operatorname{rank} F_n = q_n = 1\) (\(n \ge 2\)), any strictly Koszul presentation \(A = T_R(V)/(W)\) (KPW 5.1.2–5.1.3) forces \(\mu_R(o(\partial t)) \le q_{n-1}\), where \(o(\partial t)\) is the coordinate (order) ideal of the top differential. For \(S = R/(ax, bxy, cy)\), \(d e_{123} = a e_{23} - b e_{13} + c e_{12}\) has coordinate ideal \((a,b,c)\) with \(\mu_R(a,b,c) = 3 > 2 = q_2\), ruling out every strictly Koszul presentation regardless of generators, weight gradings, or higher operations.
- **General graph criteria and non-closed strict positive example**:
  For any minimal-Taylor monomial quotient with common-factor graph \(G\):
  1. If \(G\) is connected and has a cut vertex, \(R \to S\) is Koszul but not strictly Koszul.
  2. If every connected component of \(G\) is a clique, \(R \to S\) admits an explicit strictly Koszul DG presentation (giving a complete dichotomy for 3-generator minimal-Taylor ideals, and producing the explicit non-Golod, non-closed strictly Koszul example \((ax, bx, cy)\)).
- **Attribution**:
  Koszulity of minimal-Taylor quotients is due to Briggs–Cameron–Letz–Pollitz (BCLP, *Forum Math. Sigma* 13, 2025, Prop. 3.22), and deleting \(acf\) from the 4-generator example in BCLP Remark 3.23 recovers the same 3-generator monomial configuration after variable renaming; minimality of Taylor resolutions is characterized by Alesandroni (Thm. 4.4). The order-ideal obstruction, negative answer to KPW Question 5.3.9, and the two strictness criteria are established here.

## Files

- `proof.md`: Complete, self-contained mathematical proof.
- `verify_kalir_2612_39843_q539.py`: Zero-float, pure Python 3.9 standard-library verification companion (exact Taylor DGA, formal fibre, Koszul colon induction, order-ideal minimal generator rank, 3- and 4-vertex graph censuses, non-closed positive example, and 26 physical source-code mutations verified in both `-B -S` and `-B -S -O` modes).

## Verification

```bash
python -B -S verify_kalir_2612_39843_q539.py
python -B -S -O verify_kalir_2612_39843_q539.py
python -B -S verify_kalir_2612_39843_q539.py --mutate
python -B -S -O verify_kalir_2612_39843_q539.py --mutate
```

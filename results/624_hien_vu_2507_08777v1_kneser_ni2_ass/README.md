# The Maximal Associated Prime of a Squared Kneser Closed Neighborhood Ideal

## Overview

This directory completely resolves **Conjecture 2.14** of Ha Thi Thu Hien and Thanh Vu, *Associated primes of the second power of closed neighborhood ideals of graphs* (*Journal of Algebra and Its Applications*, article 2750187; `doi:10.1142/S0219498827501878`; `arXiv:2507.08777v1`, §2, p. 7), giving the complete field-independent classification of all integers `1 <= k < n` for which the homogeneous maximal ideal `m` is an associated prime of `S / NI(K(n, k))^2`.

## Main Result

- **Complete Classification Theorem:** Over any field `F` and for all integers `1 <= k < n`, letting `I = NI(K(n, k))` be the closed neighborhood ideal of the Kneser graph `K(n, k)`,
  `m in Ass_S(S / I^2)  <==>  (k < n < 2k)  or  (k >= 2 and n = 3k - 1).`
  On the intended connected/edge-bearing domain `n >= 2k`, this completely proves Hien and Vu's Conjecture 2.14. On the literal unrestricted domain `1 <= k < n` of Definition 2.12, the edgeless range `k < n < 2k` (where `I = m`, already noted and formalized in Google DeepMind `formal-papers-2025` commit `dbf4993261a477ad5c76c1189d1617b5ef27e5e4`, `Errata.lean` L350-375) also belongs to the positive set.
- **Uniform Six-Line Obstruction on the Critical Range `2k < n < 3k - 1`:** Any socle witness `f = prod_{D in U} x_D` is squarefree with nonempty support `U`; calling `A` active when `R_A \subseteq U`, (1) every pair of active closed neighborhoods meets, and (2) every `T in U` is the unique common vertex `R_C \cap R_D = {T}` of two active centers, which for `n >= 2k` forces `C \cup D = [n] \setminus T` and `T \cap (C \cup D) = empty`. Starting from any active `A` and applying (2) at `A in R_A \subseteq U` yields a disjoint active `B`. Picking `b in B` and `z not in A \cup B` (valid since `n > 2k`), the swapped vertex `T = (B \setminus {b}) \cup {z}` lies in `R_A \subseteq U`; one of the two active centers `C` for `T` contains `b` and misses `T`, forcing `B \cap C = {b}`. Since `k >= 3` and `n < 3k - 1`, `|[n] \setminus (B \cup C)| = n - 2k + 1 < k`, so `R_B \cap R_C = empty`, contradicting (1).

## Contents

- `manuscript.md`: Self-contained mathematical paper (passed independent zero-code blind referee audit with `0 P0 / 0 P1 / 1 P2`, with the Formal Papers Lean erratum and Valencia-Pabon-Vera diameter attribution fully integrated).
- `verify_kneser_ni2_ass.py`: Primary offline pure-stdlib Python 3.9+ verifier (full boundary/critical-range verification across `K(3,2)..K(10,4)`, 84 exhaustive squarefree supports on small graphs, all 1,134,000 forced disjoint-row rejections on `K(10,4)`, plus 39 physical single-line mathematical mutation checks).
- `audit_verify_kneser_ni2_ass.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier built during blind review (all 1,124 squarefree monomials across `K(3,2), K(4,3), K(2,1), K(3,1), K(4,2), K(5,2)`, 5,372 nonsquarefree exponent-2/3 controls, 1,512,000 forced-center checks on `K(10,4)`, plus 37 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_kneser_ni2_ass.py
python -B -S -O verify_kneser_ni2_ass.py
python -B -S verify_kneser_ni2_ass.py --mutate
python -B -S -O verify_kneser_ni2_ass.py --mutate

python -B -S audit_verify_kneser_ni2_ass.py
python -B -S -O audit_verify_kneser_ni2_ass.py
python -B -S audit_verify_kneser_ni2_ass.py --mutate
python -B -S -O audit_verify_kneser_ni2_ass.py --mutate
```

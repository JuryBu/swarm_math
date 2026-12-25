# Explicit Counterexample to the Disjoint Golomb Rulers Conjecture at $(I, J) = (3, 10)$: $H(3, 10) = 61 < 62 \le Y(3, 10)$

## Target Problem & Exact Scope

Let $H(I, J)$ denote the smallest integer $N$ such that $\{1, \dots, N\}$ contains $I$ pairwise disjoint $J$-mark Golomb rulers (each ruler having all $\binom{J}{2}$ positive pairwise differences distinct), and let $Y(I, J)$ denote the smallest $N$ such that **every** $N$-element set of positive integers contains $I$ pairwise disjoint $J$-mark Golomb rulers. Xiu, Fan, and Liang (`arXiv:1405.4535`, `arXiv:2409.14409`) conjectured $Y(I, J) = H(I, J)$ for all $I, J \ge 1$.

While the overall conjecture was recently refuted at $(I, J) = (2, 9)$ (Phal 2026-12-02) and $(I, J) = (1, 10)$ (Hughes, `PALOMAR-2026-12-12-000069-v2`, 2026-12-20), the three-ruler regime $(I, J) = (3, 10)$ was not covered. We establish a new explicit punctured-interval counterexample at $(I, J) = (3, 10)$ (giving a strict lower bound $Y(3, 10) \ge 62 > 61 = H(3, 10)$, without claiming $Y(3, 10) = 62$):

- **Exact Exhaustive Census**:
  1. All optimal lower ruler spans $s_2, \dots, s_9 = 1, 3, 6, 11, 17, 25, 34, 44$ are independently derived from scratch without hardcoding unverified tables.
  2. There are exactly **$98$** rooted $10$-mark Golomb rulers starting at $0$ with length $\le 61$, distributed by length as $\{55: 2, 58: 2, 59: 4, 60: 28, 61: 62\}$ (note the zero-ruler spectrum gap at lengths $56$ and $57$).
  3. Translating into $\{1, \dots, 62\}$ yields exactly **$152$** distinct $10$-mark rulers, forming **$359$** disjoint pairs (earliest max element $59$, establishing $H(2, 10) = 59$) and exactly **$10$** pairwise disjoint unordered triples (earliest max element $61$ with $2$ triples, plus $8$ triples reaching $62$, establishing **$H(3, 10) = 61$**).
  4. **Explicit $H(3, 10) = 61$ witness triple**:
     $$R_1 = \{1, 3, 15, 22, 30, 33, 46, 50, 55, 56\},\quad R_2 = \{2, 4, 17, 23, 24, 34, 48, 52, 57, 60\},\quad R_3 = \{6, 7, 12, 16, 29, 32, 40, 47, 59, 61\}.$$
  5. **Common Hitting Core & Strict Refutation**: The intersection of the unions of all $10$ disjoint triples inside $\{1, \dots, 62\}$ is non-empty and equals
     $$\bigcap_{t=1}^{10} (R_{t,1} \cup R_{t,2} \cup R_{t,3}) = \{2, 3, 60, 61\}.$$
     Removing any single element $x \in \{2, 3, 60, 61\}$ yields a $61$-element set $A_x = \{1, \dots, 62\} \setminus \{x\}$ containing **no** three pairwise disjoint $10$-mark Golomb rulers, proving **$Y(3, 10) \ge 62 > 61 = H(3, 10)$**.

## Verification

Run `python -B -S verify_disjoint_golomb_3_10_counterexample.py` and `python -B -S -O verify_disjoint_golomb_3_10_counterexample.py` (standard library only, exact bitmask enumeration from scratch, 15 physical source-level mutations verified and rejected in both normal and `-O` modes).

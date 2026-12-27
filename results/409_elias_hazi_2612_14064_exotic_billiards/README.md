# Complete Interior Proof for Affine Type $A_2$, Rank-One Correction, and Graded Wall Certificates for Elias-Hazi's Exotic Anti-Spherical Conjectures (`arXiv:2612.14064v1`)

## Problems Addressed

In *Matrix recursion for exotic realizations* ([arXiv:2612.14064v1](https://arxiv.org/abs/2612.14064v1), pp. 43-44), Ben Elias and Amit Hazi stated **Conjecture 6.15** (relating the ungraded exotic anti-spherical basis $E_x(1)$ at a root of unity with $\operatorname{ord}(\zeta^2) = p$ to second-generation quantum tilting characters for interior shifted weights $z_x \in p\rho + X^+$), illustrated it in **Example 6.16** for affine type $A_1$, and stated the graded wall **Conjecture 6.17** for affine type $A_2$.

## Main Results

1. **Affine Type $A_1$ Complete Comparison and Correction of Example 6.16 (Proposition 1):** For every odd prime $p \ge 3$ and every alternating word $x_i$ of length $i \ge 1$ ($i = kp + r$, $0 \le r < p$), $E_{x_i} = d_{x_i} + \mathbf{1}_{kr \ne 0}\, d_{x_{kp-r}}$, confirming Conjecture 6.15 at all lengths and showing that the displayed adjacent-index formulas in Example 6.16 fail already at $i = 1$ (the first genuine correction is at $i = p + 1$ with lower index $p - 1$).
2. **Coefficientwise Interior Two-Sided Bounds and Higher-Rank Subregion (Theorems 2, 3, 5; Corollary 6; Proposition 7):**
   - For every odd prime $p \ge 3$ and every interior alcove in affine type $A_2$, compulsory coarse blocks from Elias-Hazi Corollary 6.13 together with modulo-$pQ$ (not $pX$) orbit disjointness and right-star invariance prove $c_\nu \le a_\nu \le C_\nu$ term by term for $E_x(1) = \sum_\nu a_\nu d_{y(\nu)}(1)$, with explicit one-, two-, six-, and twelve-term infinite families and an analogous lower-alcove subregion in arbitrary affine type $A_{n-1}$ for $p \ge 2n - 2$.
3. **Complete Proof of Conjecture 6.15 Throughout the Interior of Affine Type $A_2$ (Theorem 8):** Combining the compulsory lower bound of Theorem 5 with an actual ordinary exotic object constructed via Elias's three-color diagrammatic quantum Satake functor (Part I, Theorem 3.21 and Appendix A, Proposition A.12) and sign projection yields the matching upper bound $a_\nu \le c_\nu$, establishing Conjecture 6.15 for **every odd prime $p \ge 3$ and every interior weight $x$ in affine type $A_2$** (including genuinely distinct quantum vs. modular cases such as $p = 3$, $z_x = (19, 19)$ and $p = 5$, $z_x = (76, 76)$).
4. **Independent Graded Wall Certificates for Conjecture 6.17 (Theorem 4):** Using Jensen's published modular character plates (`arXiv:2105.04665`, Figures 5-8) without heuristic third-generation stripping, coarse-block inequality propagation with simultaneous star gluing certifies graded equality $E_{x_i} = {}^p\xi_{x_i}$ on both walls through lengths $i \le 23$ ($p = 3$), $58$ ($p = 5$), $111$ ($p = 7$), and $183$ ($p = 11$). Conjecture 6.17 for all wall lengths remains open.

## Files

- `proof_elias_hazi_2612_14064_exotic_billiards.md`: Complete self-contained English proof incorporating all minor-revision refinements (principal-orbit $D \in Q$ restriction in Theorem 3, parabolic stabilizer order $|W_I|$ clarification vs. Ryom-Hansen Corollary 1, and odd-prime $q \mapsto -q$ convention).
- `verify_elias_hazi_2612_14064_exotic_billiards.py`: Zero-float, pure Python 3.9+ standard-library verification script implementing exact cyclotomic affine permutation windows, ordinary KL recursions, rank-one tensor checks, $A_2$ / $A_3$ coarse cosets, Gelfand-Tsetlin weight/Weyl sign projections, and exact Jensen vector-plate decoding & billiards merging, with 36/36 physical source mutations killed in both `-B -S` and `-B -S -O` modes.

## Independent Verification

Run with Python 3.9+ (standard library only):

```bash
python -B -S verify_elias_hazi_2612_14064_exotic_billiards.py --mutate
python -B -S -O verify_elias_hazi_2612_14064_exotic_billiards.py --mutate
```

# Dir 381: Pointwise Optimality Classification for Random-Order Permanent Row Factors (arXiv:2612.40351v1, Section 11)

- **Target Problem**: The Nguyen, *Random-order entropy bounds for permanents and two conjectures of Gurvits and Samorodnitsky*, [arXiv:2612.40351v1](https://arxiv.org/abs/2612.40351) (24 Dec 2026), Section 11, Open Problems 5, 1, and 3.
- **Main Result (Complete Pointwise Classification for Open Problem 11.5)**:
  Interpreting item 5 pointwise over all symmetric, zero-padding-invariant admissible row factors $N$ (with $\operatorname{per} A \le \prod_i N(a_i)$ for all nonnegative square matrices and no everywhere restriction $N \le R$), we prove for every nonzero nonnegative row $a$:
  $$R(a) = \inf_{N\ \text{admissible}} N(a) \iff a \text{ is uniform on its support or } |\operatorname{supp} a| \le 2.$$
  For every nonuniform row with $|\operatorname{supp} a| \ge 3$, we construct an explicit full-dimension admissible competitor $N_a$ with $N_a(a) = R(a) e^{-\delta_a} < R(a)$ via minimal-odds separation ($r < z < r^2$), two-row late exposure on the visible history $\sigma$-field, and $k$-copy direct-sum padding (including explicit constant $\delta_{(3,1,1)} = 1/160000$).
- **Secondary Certified Local Results (Open Problems 11.1 and 11.3)**:
  1. First proof of subadditivity $R(u+v) \le R(u) + R(v)$ and an unconditional, dimension-free $\ell_1$-neighborhood certificate ($\|a - (2/5,2/5,1/5)\|_1 \le 1/2000$ at $m=2/5$) for $R(a) < g(m) F(a)$;
  2. Certified strict six-dimensional local maximality and uniqueness of the symmetric matrix $A(x) = xI + \frac{1-x}{2}(J-I)$ ($x \in (0.66999, 0.67001)$) on the full $3\times 3$ row-stochastic polytope cube (radius $10^{-5}$ in all six row-major off-diagonal coordinates, via outward $2^{-60}$ dyadic interval arithmetic and unpivoted symmetric Schur complement floors `[5089, 2111, 2874, 1596, 2052, 503]` $\times 10^{-3}$).
- **Prior Art & Scope Attribution**:
  - Builds directly on Nguyen [arXiv:2612.40351v1](https://arxiv.org/abs/2612.40351) (noting §8 (8.4) as an entropy-deficit precursor relative to $2^{n/2}F(A)$).
  - Explicitly credits Henry Chan Jung ([transoperability.com/research/1314](https://www.transoperability.com/research/1314/), DOI [10.5281/zenodo.25644245](https://doi.org/10.5281/zenodo.25644245) and v1.0.5 DOI [10.5281/zenodo.25661598](https://doi.org/10.5281/zenodo.25661598)) for the two-coordinate circulant sharpness identity, conditional scalar certificates, and the stronger global numerical lower bound $C_3 \ge 2.69577$.
  - Does not claim an everywhere-dominated competitor $N \le R$, a global proof of the continued Gamma branch on $[1/3, 1/2]$, or a global upper bound on $C_3$.
- **Independent Verification & Blind Audit**:
  - Passed independent zero-code referee audit (`MINOR_REVISION`: `0 P0 / 0 P1 / 3 P2`, all 3 P2 points resolved in this publication; independent verifier confirmed 7,648 visible-history states, 3,576 witnesses, 1,202 forced orientations, and 14/14 physical mutation kills).
  - Companion script [`verify_nguyen_2612_40351_pointwise_optimality.py`](verify_nguyen_2612_40351_pointwise_optimality.py) uses pure Python 3.9+ stdlib (zero floats, zero `ast.Div`, zero bare `assert`), passes dual-mode `-B -S` and `-B -S -O`, and rejects `16/16` physical source mutations via `--mutate`.

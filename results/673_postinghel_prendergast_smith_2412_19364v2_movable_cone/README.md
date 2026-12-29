# Extreme Rays of the Movable Cone for $n+2$ General Points on $\mathbb{P}^n \times \mathbb{P}^{n+1}$

## Summary

This directory resolves Question 5.3 of Elisa Postinghel and Artie Prendergast-Smith, *Bilinear secants and birational geometry of blowups of $\mathbb{P}^n \times \mathbb{P}^{n+1}$*, *Journal of Pure and Applied Algebra* **230** (2026), no. 3, 108194 (`doi:10.1016/j.jpaa.2026.108194`, `arXiv:2412.19364v2`), proving for **every** $n \ge 1$ (over an algebraically closed field of characteristic zero, matching the authors' geometric hypotheses for Theorems 5.1–5.2) that the six proposed divisor families generate the movable cone $\operatorname{Mov}(X^{n,n+1}_{n+2})$ and that every distinct listed ray is primitive and extreme.

Key contributions:

1. **All-Dimensional Polytope Classification via Deficit Normalization**: Normalizing by total bidegree $a + b = 1$ with $t = a$, $x_i = 1 - m_i$, and $S = \sum_{i=1}^{n+2} x_i$ converts Theorems 5.1–5.2 of Postinghel–Prendergast-Smith into the cube section $0 \le t, x_i \le 1$, $S \ge 1+t$, $S - x_i \ge 1$, $S - x_i - x_j \ge t$ ($i \ne j$). Stratifying by the number of unit deficits and maximum/second-maximum multiplicities classifies all vertices across every $n \ge 1$, generalizing the authors' Normaliz verification for $n \le 6$ (`doi:10.17028/rd.lboro.32263104`) to an exact closed-form classification yielding $8n - 2$ distinct orbits for every $n \ge 1$ (with the unique mixed overlap $M_{1,1,1} = M_{1,1}$ at bidegree $(1,1)$).
2. **Unsorted Full-Rank Extremality & Finite Rational Decomposition**: Necessity on tied strata is strictly separated from sufficiency in the full unsorted hyperplane system, where differencing tied deletion equations establishes full homogeneous active rank $n+3$ for every listed vertex. A finite rank-increasing chord decomposition expresses any rational class in $\operatorname{Mov}(X^{n,n+1}_{n+2})$ as a nonnegative rational combination of the listed primitive rays.
3. **Cone vs. Integral Monoid Distinction**: Gives a short self-contained proof explaining why the unique extra Hilbert-basis vector $(1,1;1,1,1,1)$ appearing in the authors' $n=2$ Normaliz output (`52` Hilbert basis elements vs. `51` extreme rays) belongs to the cone (as the midpoint of $(1,1;0,1,1,2)$ and $(1,1;2,1,1,0)$) yet cannot be written as a nonnegative integer combination of primitive extreme rays.

## Contents

- `manuscript.md`: Complete, self-contained proof of the all-$n$ extreme-ray classification, orbit deduplication, finite rational chord-decomposition algorithm, and cone-vs-monoid remark.
- `verify_movable_cone.py`: Exact offline pure-Python verifier enumerating sorted-deficit chamber vertices for $n = 1, \dots, 12$ (up to `158` chamber vertices, `94` genuine orbits, and `516,892` labeled rays at $n=12$), testing unsorted original-system active rank $n+3$, checking exact recursive chord certificates for every spurious chamber ray, and passing `21/21` physical single-line mutation kills.
- `independent_verify_movable_cone.py`: Independent zero-shared-code offline exact verifier directly enumerating the original-multiplicity chamber from scratch for $n = 1, \dots, 5$ (`6, 14, 22, 30, 38` orbits; `10, 51, 189, 582, 1593` rays), verifying unsorted rank, primitivity, deduplication, and closed-form labeled counts for $n = 1, \dots, 12$, exhaustively checking all `560` candidate integer sums at $n=2$, validating `12` exact rational chord decompositions, and passing `24/24` physical single-line mutation kills.

## Verification

Run both independent verifiers under Python 3.9+ (pure standard library, offline, byte-identical under `-B -S` and `-B -S -O`):

```bash
python -B -S verify_movable_cone.py
python -B -S verify_movable_cone.py --mutate
python -B -S independent_verify_movable_cone.py
python -B -S independent_verify_movable_cone.py --mutate
```

# ICM 2022 Richard Schwartz Conjecture 5.11: Same-Side Scalene Disproof, Six Sharp Class Minima, and All-Length Rank-Three Obstruction

## Target Problem
- **Source**: Richard Evan Schwartz, *Survey lecture on billiards*, *Proceedings of the International Congress of Mathematicians 2022*, Vol. 4, Section 5 (Geometry), EMS Press, 2023, pp. 2392-2429, DOI `10.4171/ICM2022/66`, Section 5.4, p. 2409.
- **Conjecture 5.11**: *For any $N$ there is some $\epsilon > 0$ so that no triangle within $\epsilon$ of the equilateral triangle has an orthogonal periodic billiard path of length less than $N$.*

## Main Results
1. **Unconditional disproof under the strictest reading**: Even requiring a scalene triangle with all three angles irrational multiples of $\pi$ and requiring both normal impacts on the **same physical side** (matching EMS Fig. 3 right), Conjecture 5.11 is **false**. Family $F_6$ (half-word `21012101210120102`, direction $(u, v, -u-v) = (-1, 5, -4)$) yields primitive $32$-bounce orthogonal periodic orbits converging to the equilateral triangle $T_{\mathrm{eq}}$ with bounded scale-normalized Euclidean length ($< 15$ for $AB = 1$, limit $8\sqrt{3}$), certified across all sufficiently small real $\delta > 0$ (and all irrational $\delta/\pi$ giving three irrational angles, a continuum-cardinality dense subset) as well as all explicit algebraic witnesses $\delta = 2\arctan(1/M)$ for every integer $M \ge 200$.
2. **Six sharp class minima**: Across the six regimes `(isosceles / semi-rational scalene / totally irrational scalene) x (different-side / same-side normal impacts)`, the exact minimum primitive bounce lengths attainable arbitrarily close to $T_{\mathrm{eq}}$ are **`(4, 16, 12, 24, 16, 32)`**, proved sharp by exhaustive weak-limit enumeration through half-length $16$ (`134` weak horizontal candidates, of which `36` fail first-perpendicularity prefix non-collinearity such as `21012`, leaving exactly `98` first-perpendicular necessary candidates with half-length counts `2, 2, 4, 6, 12, 14, 28, 30`). The isosceles $4$-bounce family $F_1$ is credited to Vorobets-Gal'perin-Stepin (1992, Section 4A, p. 14) for the geometric family and Hooper-Schwartz (*J. Mod. Dyn.* 2009, Fig. 1.1, word `2131`) for the symbolic code; it is included only for completeness.
3. **Non-exhaustiveness of periods**: The six values are class minima rather than the full period spectrum near $T_{\mathrm{eq}}$; explicit positive-jet primitive near-equilateral families of bounce lengths **8, 20, and 28** are also certified.
4. **All-length rank-three obstruction (Theorem 3)**: Using a purely algebraic per-slab local identity $2 b_q - b_t - b_b = 3 b_q - (1, -1)$ on the $\widetilde{A}_2$ tiling, every finite orthogonal half-word accumulating at $T_{\mathrm{eq}}$ has even half-length $m = 2h$ and nonzero terminal angle-derivative vector $g_m \neq (0, 0)$. Hence Conjecture 5.11 **holds** on the full-measure locus $\dim_{\mathbb{Q}}\operatorname{span}_{\mathbb{Q}}\{1, \alpha/\pi, \beta/\pi\} = 3$ (for both combinatorial bounce count and scale-normalized Euclidean length via the $6$-bounce three-side bound $s \ge a/3$), and no open $2$-dimensional fixed-word orthogonal orbit tile accumulates at $T_{\mathrm{eq}}$.

## Files
- `proof.md`: Complete proof, exact prior-art boundaries, all six family certificates, 98-candidate sharpness classification, additional periods 8/20/28, and all-length Theorem 3.
- `verify_schwartz_conj511.py`: Self-contained pure Python 3.9+ stdlib-only exact verifier in $\mathbb{Q}(\sqrt{3})$ and $\mathbb{Z}[\zeta_6][t, t^{-1}]$ (zero floats, zero bare `assert`, pure 7-bit ASCII, pure LF, `<=115` cols). Verifies the local slab identity, `134 -> 98` exhaustive enumeration, all-integer Newton forward-difference tail certificates (`13, 91, 57, 183, 91, 307` exact conditions), independent physical triangle reconstruction (`264` closed flight segments, `792` exact vertex-clearance checks), additional periods `8/20/28`, and `14/14` true-source physical mutants under both normal and `-O` modes.

## Verification
```sh
python -B -S verify_schwartz_conj511.py
python -B -S -O verify_schwartz_conj511.py
```
Both runs produce identical byte-for-byte stdout with exit code `0` and `14/14` physical mutants killed.

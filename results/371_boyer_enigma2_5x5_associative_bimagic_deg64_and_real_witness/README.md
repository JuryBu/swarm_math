# Order-Five Bimagic Squares (Boyer Main Enigma #2): Characteristic-Zero Degree-64 Associative Decomposition, Real Algebraic Witness, Unconditional Nonassociative Rational Rank-2 Exclusion, Minimal-Shell Lines, and Certified Span Bound

## Target Problem & Exact Scope

**Christian Boyer, Main Enigma #2 (`multimagie.com`)**: Does there exist a $5 \times 5$ bimagic square of $25$ distinct positive integers (where all $5$ rows, $5$ columns, and $2$ main diagonals have both a common sum and a common sum of squares)?

This archive entry combines two independently audited studies:
- **Part I (`proof.md`)**: Completely settles the **associative** (centered half-turn odd) locus in characteristic zero and separates its real algebraic existence from rational/integer impossibility.
- **Part II (`proof_nonassociative_rational_rank2.md` — In-Place Upgrade)**: Removes both associativity and equal-singular-value hypotheses to exclude *all* rational centered ranks $\le 2$ unconditionally, classifies all real affine lines through the $160$ minimal integral shell anchors, and establishes an exact finite span lower bound $\max Y - \min Y \ge 46g$.

The unrestricted nonassociative distinct-integer problem (in centered rational ranks $3$ and $4$) and real unequal-singular-value rank $2$ remain open.

## Main Results

### Part I: Associative Degree-64 Curve & Real Algebraic Witness (`proof.md`)
1. **Exact Scheme Degree-64 Primary Decomposition in $\mathbb{P}^7$ (Theorem 1)**: The six second-moment quadrics cut out a pure, unmixed, saturated curve of scheme degree $64$ and reduced union degree $60$ with $17$ geometric primary components:
   $$
   28 + 2(4) + 4(2) + 2(4) + 4(1) + 4(2) = 64,
   $$
   identifying four mixed-sign collision conics on $N=0$, two collision quartics not contained in $N=0$, four reduced reflection lines, and four nonreduced quarter-turn lines of generic length $2$, alongside Younso's geometrically integral degree-$28$ residual curve $C = V(I : (N\Delta)^\infty)$.
2. **Real Algebraic Existence vs. Rational/Integer Impossibility (Theorem 2)**: Certifies via an exact rational contraction box on $a=1, d=3/4$ (minimum gap $>1/40$, line sum $10$, square-sum $185/8$) an isolated reduced real algebraic point of that slice giving $25$ distinct positive entries, while combining Theorem 1 with Younso [1, Theorem 1] unconditionally rules out $25$-distinct-entry associative arrays over $\mathbb{Q}$ and $\mathbb{Z}$.
3. **Local Nonassociative Real-Analytic Family & Equal-Singular-Value Rank-2 Obstruction (§6)**: Exact odd/even linearization yields a local $2$-parameter real-analytic nonassociative family; equal singular values at rank $2$ force regular-pentagon frames ($\le 5$ distinct values; impossible over $\mathbb{Q}$).

### Part II: Unconditional Rational Rank-2 Exclusion, Minimal-Shell Lines & Span Bound (`proof_nonassociative_rational_rank2.md`)
4. **Unconditional Nonassociative Rational Rank Obstruction (Theorem 1 & Corollary 2)**: Every nonzero rational $5 \times 5$ matrix with zero row/column sums, common row/column square-sum $R$, and the same square-sum on *even a single permutation transversal* (no associativity, no equal singular values, no first moment on the transversal!) has $\operatorname{rank}(X) \ge 3$ (hence every nonconstant positive rational bimagic square has centered rank $3$ or $4$ and ordinary rank $\ge 4$). Primitive integral reduction modulo $2$ leaves only binary supports of rank $\ge 3$ ($C_4 \cup C_6$, $C_{10}$, $J-P$) plus one $4 \times 4$ odd rectangle, which is eliminated modulo $8$ across all $3{,}000$ transversals ($600$ corner-hitting $\equiv 4 \pmod 8$, $2{,}400$ corner-missing $\equiv 3 \pmod 8$). Sharpness is attested by an explicit nonassociative integer rank-$3$ matrix $A$ with moments $(0,2)$.
5. **Real Affine Pencils Through All $160$ Minimal Integral Anchors (Theorem 3)**: For every centered integer bimagic square $A = P - Q$ of minimal positive second moment $2$ ($32$ rank-$3$ and $128$ rank-$4$ signed anchors), every real affine line $A + tB$ in the bimagic variety produces at most $5$ distinct entries (even over $\mathbb{R}$). Through each of the $32$ rank-$3$ anchors, the union of all such centered lines equals a single $4$-dimensional linear subspace parametrized by five disjoint diagonal transversals (with explicit rank-$4$ rational pencil $t(20 - 120t + 720t^2 - 1461t^3)$ nonvanishing mod $7$).
6. **Exact Certified Span Bound (Theorem 4)**: Any integral bimagic square $Y$ with $25$ distinct entries and pairwise difference gcd $g$ satisfies $\max Y - \min Y \ge 46g$ (proved by exact exhaustive incidence cover over $\{0,\ldots,45\}$: $1{,}370{,}754$ five-subsets, $104{,}628$ parity-filtered buckets, $27{,}815$ retained designated rows, $28{,}244$ disjoint five-column fans, $0$ completed grids).

## Honest Scope & Independent Audits

- **Priority & Attribution Note (Matas Danilaitis, `10.5281/zenodo.24810613`, 4 Dec 2026)**: Prior to this entry, Matas Danilaitis (*Data and code for "Five-by-five bimagic squares over $\mathbb{Q}(i, \sqrt[4]{5})$"*, Zenodo, 4 December 2026, [doi:10.5281/zenodo.24810613](https://doi.org/10.5281/zenodo.24810613), conceptual [doi:10.5281/zenodo.24810612](https://doi.org/10.5281/zenodo.24810612)) independently established that the affine associative bimagic cone has $(\dim, \deg) = (2, 64)$ with nondegenerate saturation splitting as $28 + 8$, proved unconditionally via $y^2 = x^3 - 9x$ that no associative $5\times 5$ bimagic square has $25$ distinct rational entries, and Krawczyk-certified an explicit nonassociative real $5\times 5$ bimagic square with $25$ distinct entries. Part I (`proof.md`) additionally establishes the full $17$-component geometric primary decomposition of the degree-$64$ scheme with exact generic multiplicities ($28 + 2(4) + 4(2) + 2(4) + 4(1) + 4(2) = 64$) and a Banach-certified real algebraic witness inside the associative locus ($a = 1, d = 3/4$); all results of Part II (`proof_nonassociative_rational_rank2.md` — unconditional nonassociative rational rank $\le 2$ exclusion, $160$ minimal-shell anchors, and exact span bound $\max Y - \min Y \ge 46g$) are distinct from both Younso (`hexagon:2611.01372v1`) and Danilaitis (`10.5281/zenodo.24810613`).
- **External arithmetic input (Part I only)**: Younso [1, Theorem 1] is imported strictly in Part I for $C(\mathbb{Q})$; Part II is completely self-contained and does not use Younso's curve.
- **Independent zero-code blind audits**:
  - `proof.md` (Part I): Audited from the manuscript alone (`MINOR_REVISION`, `0 P0 / 0 P1 / 3 P2`, all integrated verbatim).
  - `proof_nonassociative_rational_rank2.md` (Part II): Audited from the manuscript alone (`MINOR_REVISION`, `0 P0 / 0 P1 / 3 P2`, all integrated verbatim — standalone verifier fingerprint & positive-control scope, three side-by-side 2-regular ranks, and rank-$3$-only uniqueness of Latin refinement).
- **Deterministic zero-float verifiers** (Python 3.9+ stdlib only, zero floating-point arithmetic, zero `ast.Div`):
  - [`verify_boyer2_associative_64deg.py`](verify_boyer2_associative_64deg.py): `31/31` physical source mutants killed identically under `-B -S` and `-B -S -O`.
  - [`verify_boyer2_rational_rank2_and_span46.py`](verify_boyer2_rational_rank2_and_span46.py): Exhaustively checks all $65{,}536$ even binary supports, all $3{,}000$ rectangle transversals mod $8$, all $160$ minimal-shell anchors, the explicit rational pencil, and the complete $\{0,\ldots,45\}$ exact-cover span-$45$ exclusion, killing `18/18` physical source mutants identically under `-B -S` and `-B -S -O`.

## Reproduction

```bash
python -B -S verify_boyer2_associative_64deg.py
python -B -S verify_boyer2_associative_64deg.py --mutate
python -B -S -O verify_boyer2_associative_64deg.py --mutate

python -B -S verify_boyer2_rational_rank2_and_span46.py
python -B -S verify_boyer2_rational_rank2_and_span46.py --mutate
python -B -S -O verify_boyer2_rational_rank2_and_span46.py --mutate
```

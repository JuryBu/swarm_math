# Complete Characteristic-Zero Degree-64 Primary Decomposition, Real Algebraic Witness, and Low-Rank Obstruction for Associative $5 \times 5$ Bimagic Squares (Boyer Main Enigma #2)

## Target Problem & Exact Scope

**Christian Boyer, Main Enigma #2 (`multimagie.com`)**: Does there exist a $5 \times 5$ bimagic square of $25$ distinct positive integers (where all $5$ rows, $5$ columns, and $2$ main diagonals have both a common sum and a common sum of squares)?

This archive entry settles the **associative** (centered half-turn odd) locus completely in characteristic zero and separates its real and rational geometry, while leaving the unrestricted nonassociative integer problem open.

## Main Results (`proof.md`)

1. **Exact Scheme Degree-64 Primary Decomposition in $\mathbb{P}^7$ (Theorem 1)**: In the $8$-dimensional linear space of centered associative $5 \times 5$ magic arrays ($\mathbb{P}^7$), the six second-moment quadrics form a regular sequence defining a pure, unmixed, saturated Cohen–Macaulay curve of scheme degree $64$ and reduced union degree $60$ (proved via $N=0$ matrix determinant $-20$ across all $16$ sign spaces and $N \neq 0$ torus elimination with nonvanishing Sylvester resultant $53084160000000000$ at $v=2$). Its $17$ geometric primary components decompose the Bezout budget completely:
   $$
   28 + 2(4) + 4(2) + 2(4) + 4(1) + 4(2) = 64,
   $$
   identifying four previously missed mixed-sign collision conics on $N=0$, two collision quartics not contained in $N=0$, four reduced reflection lines, and four nonreduced quarter-turn lines certified to have exact generic length $2$ via explicit transverse dual-number deformations ($\eta^2 = 0$), alongside Younso's geometrically integral degree-$28$ residual curve $C = V(I : (N\Delta)^\infty)$.
2. **Exact Real Algebraic Existence vs. Rational/Integer Impossibility (Theorem 2)**: Refuting the naive conjecture that associative $5 \times 5$ bimagic squares fail already over $\mathbb{R}$, we certify via an exact rational contraction box on the slice $a = 1, d = 3/4$ (Lipschitz constant $\le 154008157 / (25 \cdot 10^9) < 1/100$, minimum pairwise entry gap $> 0.02552507 > 1/40$) an **isolated reduced real algebraic point of that slice** giving $25$ distinct positive real algebraic numbers with exact line sum $10$ and square-sum $185/8$. Combining Theorem 1 with Younso's theorem on $C(\mathbb{Q})$ [1, Theorem 1] unconditionally rules out $25$-distinct-entry associative arrays over $\mathbb{Q}$ and $\mathbb{Z}$.
3. **Local Nonassociative Family & Equal-Singular-Value Rank-2 Obstruction (§6)**: Exact odd/even linearization at the real witness (nonzero $4 \times 4$ even minor determinant $\approx -22.88075545$) yields a local $2$-parameter real-analytic family of genuinely nonassociative distinct positive bimagic arrays (not a rational parametrization). Independently of diagonals, any nonzero centered real $5 \times 5$ array with equal row/column square-sums and rank $2$ with equal singular values locks both frames to regular pentagons ($\le 5$ distinct values; impossible over $\mathbb{Q}$ since $2\cos(2\pi/5)$ is irrational).

## Honest Scope & Independent Audit

- **External arithmetic input**: Younso [1, Theorem 1] is explicitly imported for the geometric integrality/degree-$28$/genus-$29$ and $24$-rational-point exhaustion of the residual curve $C$; this work verifies the exact coordinate-change equivalence to Appendices A–B of [1] but does not reprove the arithmetic descent and does not solve the general nonassociative integer bounty.
- **Independent zero-code blind audit**: Independently audited from the manuscript alone (zero shared code), passing with `0 P0 / 0 P1 / 3 P2` (all 3 precision P2 items incorporated verbatim into [`proof.md`](proof.md)).
- **Deterministic zero-float verifier**: [`verify_boyer2_associative_64deg.py`](verify_boyer2_associative_64deg.py) (Python 3.9+ standard library only, zero floating-point arithmetic, zero `ast.Div`) independently verifies all eight exact algebraic/rational audit groups and kills **31/31** physical source-file mutants identically under `python -B -S` and `python -B -S -O`.

## Reproduction

```bash
python -B -S verify_boyer2_associative_64deg.py
python -B -S verify_boyer2_associative_64deg.py --mutate
python -B -S -O verify_boyer2_associative_64deg.py --mutate
```

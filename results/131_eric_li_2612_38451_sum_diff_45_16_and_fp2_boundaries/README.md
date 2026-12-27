# Sharp $\log k$-Free Parameter Bound $F \le \frac{45}{16} D$ ($k \ge 1$), Exact $k = 0$ Exception ($28/9$), and $\mathbb{F}_q^2$ Projection / Sample-Collision Boundaries (`arXiv:2612.38451v1`)

## Target Problem & Exact Scope

**Eric Li (`arXiv:2612.38451v1`, Dec 2026)** (*A proof of Tao's conjecture on sum-difference exponents and rational complexity*, Theorem 1, pp. 2, 4, 9; Proposition 5, pp. 7-8; Corollary 6 and Proposition 7, p. 8; Theorem 8, p. 10; companion Lean 4 repository `ericlisg/sum-difference-exponents-lean`) proves explicit sum-difference exponent deficits over $\mathbb{Q}$ for complexity $D \ge 1$ and slope parameter $k \ge 0$, using $z = 4k + 1$, $p = \lfloor \log_2(4k + 2) \rfloor + 1$, $m = \lfloor \sqrt{D} \rfloor$, $b = m + 1$, $F = b(p + b + 1)$, and $B = (8k + 1)\{16(D + 1) + 400kF\}$, and bounding $F$ by the $p$-dependent coarse estimate $F \le 4(p + 2)D$ (giving denominator $360000(k + 1)^2(p + 2)D$ on p. 9, valid for all $k \ge 0$).

We establish exact $\log k$-free sharp constants, their $k = 0$ threshold boundary, and finite-field structural obstructions for this proof pipeline:
1. **Sharp $\log k$-Free Universal Bound for $k \ge 1$ in the High-$D$ Regime ($D \ge (p + 1)^2$)**:
   - Whenever $k \ge 1$ and $D \ge (p + 1)^2$, we have $p \ge 3$, $m \ge p + 1 \ge 4$, and $p \le m - 1$, giving $F \le (m + 1)(2m + 1)$ and the exact algebraic identity:
     $$45 m^2 - 16(m + 1)(2m + 1) = (m - 4)(13m + 4) \ge 0.$$
   - Hence **$F \le \frac{45}{16} D$** for all $k \ge 1$ and $D \ge (p + 1)^2$, with **unique equality at $k = 1, D = 16$** ($p = 3, m = 4, b = 5, F = 45$). For fixed $k$, the exact optimal coefficient is $\frac{(p + 2)(2p + 3)}{(p + 1)^2}$ (since $F/m^2 = 1 + \frac{p+3}{m} + \frac{p+2}{m^2}$ strictly decreases in $m$ and worst-case $D = m^2$ within each $m$-bucket).
   - Substituting into the projection transfer yields the explicit $\log k$-free lower bound $2 - \mathrm{SD} \ge [28(8k + 1)\{16(D + 1) + 1125 k D\} + 8]^{-1}$ for $k \ge 1, D \ge (p + 1)^2$. At the anchor $(k, D) = (1, 16)$, the same-proof denominator tightens from $115,200,000$ to $4,604,552$ (ratio $\approx 25.0187\times$; we explicitly note this is a point-specific comparison between two algebraic estimates inside the same proof, not a uniform $25\times$ improvement on true exponents).
2. **Exact $k = 0$ Threshold Boundary for the $\log k$-Free Constant ($28/9$ vs. $45/16$)**:
   - While `arXiv:2612.38451v1`'s own $p$-dependent estimate $F \le 4(p + 2)D$ holds for all $k \ge 0$ (and the final deficit bound is unaffected at $k = 0$ since $400 k F = 0$), our $\log k$-free bound $F \le \frac{45}{16} D$ on $D \ge (p + 1)^2$ requires $k \ge 1$: at **$k = 0, D = 9$** we have $p = 2, m = 3, b = 4, F = 28$, so $F / D = 28 / 9 > 45 / 16$ ($16 F = 448 > 405 = 45 D$). Extending a $p$-free bound $F \le c D$ on $D \ge (p + 1)^2$ down to $k = 0$ therefore requires constant **$c = 28/9$**, whereas **$c = 45/16$** is sharp for all $k \ge 1$.
3. **Positive-Characteristic $\mathbb{F}_q^2$ Projection & Sample-Collision Boundaries**:
   - Over every prime field $\mathbb{F}_q$, the $(q + 1)$-point $L$-frame $A = \{(0, y) : y \in \mathbb{F}_q\} \cup \{(1, 0)\}$ admits **zero** injective linear functionals $u x + v y$ (while removing $(1, 0)$ immediately restores injectivity).
   - Below $q + 1$ points, injectivity is still not guaranteed: in $\mathbb{F}_5^2$, the $4$-point set $\{(0, 0), (1, 0), (0, 1), (2, 2)\}$ realizes all $6$ projective directions and admits zero injective linear projections.
   - One column in the interpolation scheme contains **$L = (z + 1) b$** samples (not $z b$); consecutive integers modulo $q$ are distinct iff $L \le q$ (and $L < q$ if an excluded center is required), e.g., $k = 1, b = 3, q = 17$ satisfies $q > z b = 15$ yet $1 \equiv 18 \pmod{17}$ collides.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `10/10` isolated physical subprocess arithmetic mutations killed in both modes):

```bash
python -B -S verify_eric_li_2612_38451_45_16_and_fp2.py
python -B -S -O verify_eric_li_2612_38451_45_16_and_fp2.py
```

## References

1. Eric Li, *A proof of Tao's conjecture on sum-difference exponents and rational complexity*, arXiv:2612.38451v1 [math.CO], 23 Dec 2026, https://arxiv.org/abs/2612.38451v1 (DOI: https://doi.org/10.48550/arXiv.2612.38451); companion Lean 4 formalization: https://github.com/ericlisg/sum-difference-exponents-lean.
2. Jean Bourgain, *On the dimension of Kakeya sets and related maximal inequalities*, Geometric and Functional Analysis 9(2) (1999), 256-282, https://doi.org/10.1007/s000390050087.
3. Boris Bukh, *Sums of dilates*, Combinatorics, Probability and Computing 17(5) (2008), 627-639, https://doi.org/10.1017/S096354830800919X.
4. Benny Sudakov, Endre Szemeredi, and Van H. Vu, *On a question of Erdos and Moser*, Duke Mathematical Journal 129(1) (2005), 129-155, https://doi.org/10.1215/S0012-7094-04-12915-X.
5. Terence Tao and Van H. Vu, *Additive Combinatorics*, Cambridge Studies in Advanced Mathematics, vol. 105, Cambridge University Press (2006), https://doi.org/10.1017/CBO9780511755149.
6. Imre Z. Ruzsa, *Sumsets and entropy*, Random Structures & Algorithms 34(1) (2009), 1-10, https://doi.org/10.1002/rsa.20248.
7. Ben Green and Imre Z. Ruzsa, *On the arithmetic Kakeya conjecture of Katz and Tao*, Periodica Mathematica Hungarica 78(2) (2019), 135-151, https://doi.org/10.1007/s10998-018-0270-z.

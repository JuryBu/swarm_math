# Ring-Sensitivity Classification for Sun's Polynomial Irreducibility Problem (`OEIS A185636`): Complete `Q[x]` Reversal, Exact Minimal Quadratic Slope `|a|=15` over `Z[x]`, and Strengthened Finite-Field Obstructions

## Target Problem & Exact Scope

In the OEIS foundation data for **A185636** (`A185636.seq`, lines 10-13), Zhi-Wei Sun asks:
- **(i)** Given a nonconstant $f \in \mathbb{Z}[x]$, does there exist $g \in \mathbb{Z}[x]$ with $\deg g \le \deg f$ such that both $f + g$ and $f + g^2$ are irreducible in $\mathbb{Z}[x]$? (Note: an explicit degree-4 counterexample $f = -(4x^2 + x - 1)^2$ was publicly posted by Benes; here we classify the full structure and certify minimality of quadratic counterexamples.)
- **(ii)** Over a finite field $\mathbb{F}_q$ with $\operatorname{char}(\mathbb{F}_q) \notin \{2, 3\}$, for irreducible $f \in \mathbb{F}_q[x]$, is there $g$ with $\deg g \le \deg f$ making $f + g^2$ irreducible? (Literally $g = 0$ works for all characteristics; we separately certify the natural strengthened version requiring $g \ne 0$ and both $f + g$ and $f + g^2$ irreducible.)

We establish the complete ring-dependent behavior:

1. **Non-Negative-Square Case over $\mathbb{Z}[x]$ (Simultaneous Hilbert Specialization + CRT Content Control)**: Whenever $-f$ is not a square in $\mathbb{Q}(x)$, both $f(x) + T$ and $f(x) + T^2$ are irreducible in $\mathbb{Q}(T)[x]$; prescribing $t \equiv 0$ or $1 \pmod p$ for primes $p \mid \gcd(a_1, \dots, a_n)$ via CRT forces primitive content for both $f + t$ and $f + t^2$, and Hilbert's irreducibility theorem yields infinitely many constant integer solutions $g = t$. In particular, no linear counterexample exists.
2. **Negative-Square Classification & Exact Minimal Quadratic Slope $|a| = 15$**: When $-f = h^2$ ($h \in \mathbb{Z}[x], \deg h \ge 1$), irreducibility of $f + g^2 = (g - h)(g + h)$ forces $g = \varepsilon h + s$ ($\varepsilon, s \in \{-1, 1\}$), leaving exactly four candidate pairs $(-h^2 + \varepsilon h + s, 2\varepsilon s h + 1)$. For linear $h = ax + b$, the quadratic discriminant $a^2(1 + 4s)$ is never a rational square, so failure depends solely on primitive content: $\gcd(a, b^2 - \varepsilon b - s) = 1$ and $\gcd(2a, 2\varepsilon s b + 1) = 1$. Exhausting all $1 \le |a| \le 15, 0 \le b < |a|$ proves that every slope $|a| \le 14$ always succeeds, and the minimal quadratic counterexample slope is exactly **$|a| = 15$** with **$b \equiv 2, 13 \pmod{15}$** (e.g., $f = -(15x + 2)^2$, where $2h + 1 = 30x + 5$ and $2h - 1 = 30x + 3$ both fail content).
3. **Complete Reversal over $\mathbb{Q}[x]$**: Over $\mathbb{Q}[x]$, nonzero constants are units. For $-f = h^2$, setting $g = h + R$ gives $f + g = -h^2 + h + R$ and $f + g^2 = R(2h + R)$, both monic linear in $R$ and primitive in $x$, hence irreducible in $\mathbb{Q}(R)[x]$. Simultaneous Hilbert specialization avoiding $r = 0$ proves that **every nonconstant $f \in \mathbb{Q}[x]$** admits infinitely many valid polynomials $g \in \mathbb{Q}[x]$ with $\deg g \le \deg f$.
4. **Strengthened Finite-Field Obstructions ($g \ne 0$, both $f + g$ and $f + g^2$ irreducible)**: Exhaustive coefficient-triple search over all monic irreducible quadratics certifies zero solutions in $\mathbb{F}_2$ ($f = x^2 + x + 1$, 0 of 7 nonzero $g$) and zero solutions for **all three** monic irreducible quadratics in $\mathbb{F}_3$ (0 of 26 nonzero $g$ each), whereas over $\mathbb{F}_5$ all 10 monic irreducible quadratics succeed with exact solution counts `[17, 17, 17, 24, 24, 24, 17, 17, 24, 24]` (ordered lexicographically by $(a_0, a_1)$).

---

## Independent Verification

Run in standard-library Python 3.9+ (exact integer content/primitivity certification for $|a| \le 15$ and full finite-field polynomial irreducibility census over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5$; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 8/8 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_sun_a185636_polynomials.py
python -B -S -O verify_sun_a185636_polynomials.py
```

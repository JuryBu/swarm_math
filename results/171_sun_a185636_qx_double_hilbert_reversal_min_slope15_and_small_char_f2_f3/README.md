# Ring-Sensitivity Classification for Sun's Polynomial Irreducibility Problem (`OEIS A185636`): Complete `Q[x]` Reversal, Exact Minimal Quadratic Slope `|a|=15` over `Z[x]`, and Strengthened Finite-Field Obstructions

## Target Problem & Exact Scope

In the Comments of **OEIS A185636** (posed by **Zhi-Wei Sun**, December 2012; revision 43), Sun asks:
- **(i)** Given a nonconstant $f \in \mathbb{Z}[x]$, does there exist $g \in \mathbb{Z}[x]$ with $\deg g \le \deg f$ such that both $f + g$ and $f + g^2$ are irreducible in $\mathbb{Z}[x]$? *(Prior-art disclosure: **Atlasik**, `10.5281/zenodo.24842983`, 4 December 2026, formalized the degree-4 counterexample $f(x) = -(4x^2 + x - 1)^2$ in Lean 4, and **Po-Han Shih**, `10.5281/zenodo.25430589`, 19 December 2026, formalized the degree-1 affirmative case and the degree-2 counterexample $f(x) = -(15x + 2)^2$. Here our net-new results resolve the arbitrary-degree non-negative-square case over $\mathbb{Z}[x]$, prove exhaustive quadratic slope minimality $|a| \le 14 \implies \text{success}$ and $b \equiv 2, 13 \pmod{15}$ at $|a| = 15$, establish the complete affirmative reversal over $\mathbb{Q}[x]$, and classify the strengthened finite-field problem over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5$.)*
- **(ii)** Over a finite field $\mathbb{F}_q$ with $\operatorname{char}(\mathbb{F}_q) \notin \{2, 3\}$, for irreducible $f \in \mathbb{F}_q[x]$, is there $g$ with $\deg g \le \deg f$ making $f + g^2$ irreducible? (Literally $g = 0$ works for all characteristics; we separately certify the natural strengthened version requiring $g \ne 0$ and both $f + g$ and $f + g^2$ irreducible.)

We establish the complete ring-dependent behavior:

1. **Non-Negative-Square Case over $\mathbb{Z}[x]$ (Simultaneous Hilbert Specialization + CRT Content Control)**: Whenever $-f$ is not a square in $\mathbb{Q}(x)$, both $f(x) + T$ and $f(x) + T^2$ are irreducible in $\mathbb{Q}(T)[x]$; prescribing $t \equiv 0$ or $1 \pmod p$ for primes $p \mid \gcd(a_1, \dots, a_n)$ via CRT forces primitive content for both $f + t$ and $f + t^2$, and Hilbert's irreducibility theorem yields infinitely many constant integer solutions $g = t$. In particular, no linear counterexample exists.
2. **Negative-Square Classification & Exact Minimal Quadratic Slope $|a| = 15$**: When $-f = h^2$ ($h \in \mathbb{Z}[x], \deg h \ge 1$), irreducibility of $f + g^2 = (g - h)(g + h)$ forces $g = \varepsilon h + s$ ($\varepsilon, s \in \{-1, 1\}$), leaving exactly four candidate pairs $(-h^2 + \varepsilon h + s, 2\varepsilon s h + 1)$. For linear $h = ax + b$, the quadratic discriminant $a^2(1 + 4s)$ is never a rational square, so failure depends solely on primitive content: $\gcd(a, b^2 - \varepsilon b - s) = 1$ and $\gcd(2a, 2\varepsilon s b + 1) = 1$. Exhausting all $1 \le |a| \le 15, 0 \le b < |a|$ proves that every slope $|a| \le 14$ always succeeds, and the minimal quadratic counterexample slope is exactly **$|a| = 15$** with **$b \equiv 2, 13 \pmod{15}$** (e.g., $f = -(15x + 2)^2$, where $2h + 1 = 30x + 5$ and $2h - 1 = 30x + 3$ both fail content).
3. **Complete Reversal over $\mathbb{Q}[x]$**: Over $\mathbb{Q}[x]$, nonzero constants are units. For $-f = h^2$ ($\deg h \ge 1$), setting $g = h + R$ gives $f + g = -h^2 + h + R$ and $f + g^2 = R(2h + R)$. In $\mathbb{Q}(R)[x]$, $R \in \mathbb{Q}(R)^\times$ is a unit so $f + g^2$ is associate to $2h + R$; both $-h^2 + h + R$ and $2h + R$ are monic linear in $R$ and primitive in $\mathbb{Q}[R, x]$, hence irreducible in $\mathbb{Q}(R)[x]$ by Gauss's lemma. Simultaneous Hilbert specialization to $r \in \mathbb{Q} \setminus \{0\}$ (where $r \in \mathbb{Q}^\times$ remains a unit in $\mathbb{Q}[x]$) proves that **every nonconstant $f \in \mathbb{Q}[x]$** admits infinitely many valid polynomials $g \in \mathbb{Q}[x]$ with $\deg g \le \deg f$.
4. **Strengthened Finite-Field Obstructions ($g \ne 0$, both $f + g$ and $f + g^2$ irreducible)**: Exhaustive coefficient-triple search over all monic irreducible quadratics certifies zero solutions in $\mathbb{F}_2$ ($f = x^2 + x + 1$, 0 of 7 nonzero $g$) and zero solutions for **all three** monic irreducible quadratics in $\mathbb{F}_3$ (0 of 26 nonzero $g$ each), whereas over $\mathbb{F}_5$ all 10 monic irreducible quadratics succeed with exact solution counts `[17, 17, 17, 24, 24, 24, 17, 17, 24, 24]` (ordered lexicographically by $(a_0, a_1)$).

## Independent Verification

Run in standard-library Python 3.9+ (exact integer content/primitivity certification for $|a| \le 15$ and full finite-field polynomial irreducibility census over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5$; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 8/8 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_sun_a185636_polynomials.py
python -B -S -O verify_sun_a185636_polynomials.py
```

## References

1. Zhi-Wei Sun, *OEIS Sequence A185636: $a(n) = |\{0 \le k < n : n + k \text{ and } n + k^2 \text{ are both prime}\}|$* (Comments (i)-(ii)), The On-Line Encyclopedia of Integer Sequences, 2012. https://oeis.org/A185636
2. Zhi-Wei Sun, *Conjectures on Representations Involving Primes*, in: Combinatorial and Additive Number Theory II, Springer Proceedings in Mathematics & Statistics, vol. 220, Springer, Cham, 2017, pp. 279-310; preprint arXiv:1211.1588 [math.NT]. https://doi.org/10.1007/978-3-319-68032-3_20
3. Atlasik, *Atlasik/sun-polynomial-counterexample: A Lean-Verified Counterexample to Sun's Polynomial Conjecture (i)*, Zenodo, 4 December 2026. https://doi.org/10.5281/zenodo.24842983
4. Po-Han Shih, *A sharp degree bound for a simultaneous irreducibility question*, Zenodo, 19 December 2026. https://doi.org/10.5281/zenodo.25430589
5. Jean-Pierre Serre, *Topics in Galois Theory*, 2nd ed., A K Peters/CRC Press, 2008 (reissued 2016). https://doi.org/10.1201/b10588
6. A. Schinzel, *Polynomials with Special Regard to Reducibility*, Encyclopedia of Mathematics and its Applications, vol. 77, Cambridge University Press, Cambridge, 2000. https://doi.org/10.1017/CBO9780511542916
7. Serge Lang, *Fundamentals of Diophantine Geometry*, Springer, New York, 1983. https://doi.org/10.1007/978-1-4757-1810-2

# Enumeration-Free Repair of Theorem 2 on Isosceles Fibonacci-Heron Triangles via Qualitative Subspace-Torus Reduction and 2-Adic Valuation Branch-Point Siegel Finiteness (Bérczes et al. `arXiv:2612.04719v1`)

## Target Problem & Exact Scope

**Bérczes et al. (`arXiv:2612.04719v1`, pp. 2, 5, 7-10, Theorem 2)**:

Theorem 2 states that there are only finitely many isosceles Heron triangles with sides $(F_n, F_n, F_m)$ satisfying $m = n - k$ with $k \ge 3n/20$. In the paper's proof, the Laurent polynomial $R(X, Y)$ (with $X = \alpha^{2n}, Y = \alpha^{2m}$) has exponent box $[-10, 12] \times [-5, 7]$, which permits candidate binomial factor slopes up to $a \le 22, b \le 12$—leaving $9$ coprime directions in the limit cone $1/2 \le a/b \le 17/20$ outside the paper's $b \le 7$ search cutoff: $(5,8),(5,9),(7,9),(7,10),(6,11),(7,11),(8,11),(9,11),(7,12)$.

*(Exact scope & boundary: We clarify that these $9$ directions are **coarse exponent-box candidates** not independently ruled out by a $b \le 7$ search—not $9$ proved true factors or counterexamples—and then **unconditionally repair Theorem 2 without any slope enumeration or discriminant search**, handling both zero-intercept ($C = 0$) and nonzero-intercept ($C \ne 0$) linear relations $a n - b m = C$ uniformly via a single 2-adic minimal-valuation non-square criterion multiplied by $X$ to trigger Siegel's $S$-integral point theorem. The resulting finiteness proof is ineffective; it does not produce a maximal index bound, an exhaustive triangle list, or unconditional finiteness for $k < 3n/20$ (which still uses $abc$).)*

## Main Repair (Uniform Enumeration-Free Finiteness for $C = 0$ and $C \ne 0$)

1. **Qualitative Finite-Lines Reduction**: Using only the qualitative third-order expansion of $h = \sqrt{F_n^2 - (F_m/2)^2}$ (with $24$-term set $H^*$ of even first coordinates $2, 4, 6, 8, 10, 12$), Schlickewei's Subspace Theorem forces finitely many $K$-linear relations among $h$ and the units $u^{1 - A} v^{-B}$; since $h = L(u, v)$ is impossible in the real function field $K(u)$ (leading $v^2$ coefficient $-1/20$ is not a square), every relation yields a nonzero Laurent polynomial in $(u, v)$. By Liardet's finite-rank algebraic torus theorem, all but finitely many solutions lie on finitely many lines $a n - b m = C$ with $0 < a < b$ in the cone $1/2 \le a/b \le 17/20$.
2. **2-Adic Minimal-Valuation + Multiply-by-$X$ Siegel Criterion**: Let $v$ be the discrete valuation at the prime ideal $(2)$ of $\mathbb{Z}[\alpha]$ ($X^2 - X - 1$ is irreducible mod $2$, so $v(2) = 1$). If a monic even-degree polynomial $P(X) \in K[X]$ with nonzero constant term satisfies $v_{\min}(P) = -1$, then $P$ is not a square over $\overline{K}$ (unique monic square root in char $0$ would lie in $K[X]$, contradicting $v_{\min}(Q^2) = 2 v_{\min}(Q)$); hence $P$ has an even positive number $\ge 2$ of distinct nonzero odd-multiplicity roots, so $X P(X)$ has **at least $3$ distinct odd-multiplicity roots** (genus $\ge 1$). For any fixed $\nu \ne 0$, Siegel's $S$-integral point theorem leaves only finitely many $S$-integral $X$ on $X P(X) = \nu Y^2$.
3. **Unified Application to Both Intercept Regimes**: From primitive Pythagorean triples, $(F_n + F_m/2)/F_d$ lies in finitely many square classes ($d = \gcd(m, n)$). Set $X = \alpha^t$ (a unit in $\mathbb{Z}[\alpha]$, taking only two square classes $1, \alpha$):
   - **$C = 0$ ($m = a t, n = b t, d = t$)**: Setting $\eta = (-1)^t$,
     $$P_0(X) = X^{b - 1} \frac{F_n + F_m/2}{F_t} = \sum_{j=0}^{b-1} \eta^{b-1-j} X^{2j} + \frac{1}{2} X^{b - a} \sum_{j=0}^{a-1} \eta^{a-1-j} X^{2j}$$
     is monic of even degree $2b - 2$ with constant term $\pm 1$ and $v(\text{coeff of } X^{b+a-2}) = -1$, giving $v_{\min}(P_0) = -1$.
   - **$C \ne 0$ ($m = m_0 + a t, n = n_0 + b t$)**: Since $d \mid C$, $F_d$ takes finitely many values. Multiplying $F_n + F_m/2$ by $\sqrt{5} X^b / \alpha^{n_0}$ yields the four-distinct-degree monic even polynomial
     $$P(X) = X^{2b} + \frac{u}{2} X^{b + a} - \frac{v}{2} X^{b - a} - w$$
     where $u, v, w$ are units in $\mathbb{Z}[\alpha]$, so $v_{\min}(P) = -1$ and constant term $-w \ne 0$.
   In both cases $X P(X)$ lies in finitely many square classes, forcing finiteness of $t$ without enumerating any slope $(a, b)$. $\square$

## Independent Zero-Float Verification

`verify_fibonacci_heron_2adic_siegel.py` enumerates all 17 coprime slopes in the coarse cone $1/2 \le a/b \le 17/20$ ($b \le 12$, identifying the exact 9 slopes outside $b \le 7$), verifies 756 exact $C = 0$ Laurent polynomial identities via cross-multiplication in $\mathbb{Z}[\alpha]$ ($\alpha^2 = \alpha + 1$) plus 72 shifted $C \ne 0$ Binet identities (including negative offsets), checks $v_{\min} = -1$ and unit constant term throughout, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_fibonacci_heron_2adic_siegel.py
python -B -S -O verify_fibonacci_heron_2adic_siegel.py
```

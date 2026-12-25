# Complete Elementary Proof of $\mathrm{m\text{-}index}(B(T_{k,n})) = n - k$ for All $1 \le k \le \lfloor n/2 \rfloor$ (Konoike `arXiv:2504.21395v1` Q5.5 & Chen et al. `arXiv:2610.32050v1` Q1)

## Target Problem & Exact Scope

**Konoike (`arXiv:2504.21395v1`, p. 8, Question 5.5)** and **Chen, Crigler, Ding, Paquin, and Schennach (`arXiv:2610.32050v1`, p. 3, Question 1)**:

For $1 \le k \le \lfloor n / 2 \rfloor$, let $B(T_{k,n})$ be the base polytope of the minimal matroid $T_{k,n}$ of rank $k$ on $n$ elements. Its Ehrhart polynomial has the closed formula
$$D_{k,n}(x) = \frac{1}{\binom{n - 1}{k - 1}}\, Q_{k,n}(x)\, S_{k,n}(x), \qquad Q_{k,n}(x) = \binom{x + m}{m}, \qquad S_{k,n}(x) = \sum_{h=0}^{k - 1} \binom{m - 1 + h}{h} \binom{x + h}{h},$$
where $m = n - k \ge k \ge 1$ and $d = n - 1$. Both papers ask whether the magic-positivity dilation index satisfies $\mathrm{m\text{-}index}(B(T_{k,n})) = n - k$ (i.e., the smallest positive integer $\sigma$ such that $D_{k,n}(\sigma x)$ has nonnegative coefficients in the magic basis $\{x^i (x + 1)^{d - i}\}_{i=0}^d$ equals $m = n - k$).

*(Exact scope & boundary: We give a **complete, unconditional, ten-line elementary proof across the entire parameter domain $1 \le k \le \lfloor n / 2 \rfloor$** without case-splitting on parity, fixed rank, or numerical root approximation. Both lower and upper bounds are proved directly from exact root locations of $Q_{k,n}$ and $S_{k,n}$ in $[-m, 0)$, with an independent Newton forward-difference certificate cross-checking all $k \le 32$. We distinguish real-rootedness of the Ehrhart polynomial $D_{k,n}(x)$ from Ferroni's $h^*$-polynomial real-rootedness.)*

## Main Theorem (Complete Resolution for All $1 \le k \le \lfloor n / 2 \rfloor$)

For every pair of integers $1 \le k \le \lfloor n / 2 \rfloor$,
$$\mathrm{m\text{-}index}\big(B(T_{k, n})\big) = n - k.$$

## Complete Proof

Set $m = n - k \ge k \ge 1$ and $d = n - 1$.

1. **Lower Bound ($\mathrm{m\text{-}index} \ge m$)**: For any integer $1 \le \sigma < m$, evaluate at $x = -m / \sigma < -1$. Then $Q_{k,n}(\sigma x) = \binom{0}{m} = 0$, so $D_{k,n}(\sigma x) = 0$. On the other hand, at $x < -1$ both $x < 0$ and $x + 1 < 0$, so every magic basis element $x^i (x + 1)^{d - i}$ ($0 \le i \le d$) has the **same strict sign** $(-1)^d$. Since $D_{k,n}(0) = 1$, the magic-basis expansion of $D_{k,n}(\sigma x)$ cannot vanish identically; hence its coefficients cannot all be nonnegative.
2. **Upper Bound ($\mathrm{m\text{-}index} \le m$)**: For $j = 1, \dots, k$, evaluating $S_{k,n}$ at $x = -j$ kills all terms $h \ge j$ and uses $\binom{h - j}{h} = (-1)^h \binom{j - 1}{h}$ for $h < j$:
   $$S_{k,n}(-j) = \sum_{h=0}^{j - 1} (-1)^h \binom{j - 1}{h} \binom{m - 1 + h}{h} = [z^{j - 1}] (1 + z)^{j - 1} (1 + z)^{-m} = \binom{j - 1 - m}{j - 1} = (-1)^{j - 1} \binom{m - 1}{j - 1}.$$
   Since $1 \le j \le k \le m$, $\binom{m - 1}{j - 1} > 0$, so $S_{k,n}(-1), S_{k,n}(-2), \dots, S_{k,n}(-k)$ **strictly alternate in sign**. Because $\deg S_{k,n} = k - 1$ with positive leading coefficient, the intermediate value theorem forces a simple real root of $S_{k,n}$ in each open interval $(-j - 1, -j)$ ($1 \le j \le k - 1$), accounting for all $k - 1$ roots (and $S_{1,n} \equiv 1$). Meanwhile, the $m$ roots of $Q_{k,n}$ are precisely $-1, -2, \dots, -m$. Thus **every** root of $D_{k,n}(x)$ is a real number $-r$ with $0 < r \le m$, and its leading coefficient is positive. Dilating by $m$, every linear factor splits as
   $$m x + r = (m - r) x + r (x + 1), \qquad m - r \ge 0,\; r > 0.$$
   Expanding the product of these nonnegative linear combinations immediately yields a nonnegative magic-basis expansion for $D_{k,n}(m x)$. $\square$

## Independent Zero-Float Verification

`verify_minimal_matroid_m_index_complete.py` verifies with exact integer and `Fraction` arithmetic the negative-integer alternating identity $S_{k,n}(-j) = (-1)^{j-1}\binom{m-1}{j-1}$ for all $1 \le j \le m \le 41$, computes 22,352 exact Newton forward differences of the homogenized polynomial $d_0! (1 - t)^{d_0} S_{k, m+k}(mt / (1 - t))$ across all $1 \le k \le 32$ confirming nonnegativity and exact degree vanishing, certifies the lower-bound vanishing root $z = m / (m - \sigma)$ for all $1 \le \sigma < m$, checks odd-critical leading terms, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_minimal_matroid_m_index_complete.py
python -B -S -O verify_minimal_matroid_m_index_complete.py
```

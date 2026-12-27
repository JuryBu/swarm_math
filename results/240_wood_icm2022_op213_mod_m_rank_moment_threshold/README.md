# Exact Threshold $b < 2m - 1$, One-Dimensional Critical Nullspace, and Limit-Moment Robustness for Mod-$m$ Rank Residue Masses (Wood `arXiv:2301.09687v1`, Open Problem 2.13)

## Target Problem & Exact Scope

**Melanie Matchett Wood (*Proc. Int. Congr. Math. 2022*, Vol. 6, pp. 4476–4508, `doi:10.4171/icm2022/145`; `arXiv:2301.09687v1`, pp. 4–10, Theorems 2.3, 2.8, 2.10 & Open Problem 2.13)**:

Theorem 2.10 of `arXiv:2301.09687v1` establishes uniqueness of a nonnegative rank distribution $x = (x_s)_{s \ge 0}$ with $\mathrm{Hom}$-moments $M_k = \sum_{s \ge 0} x_s p^{ks} = O(p^{(k^2 + bk)/2})$ for $b < 3$ once the signed parity sum $\sum (-1)^s x_s$ is also specified; Open Problem 2.13 asks for further natural additional moments determining distributions beyond the quadratic threshold.

*(Exact scope & attribution: Using Euler-product perturbations and Jensen's zero-counting bound on geometric lattices goes back to Sofiya Ostrovska and Mehmet Turan (*Filomat* **34** (2020), no. 8, 2533–2540, `doi:10.2298/FIL2008533O`; preprint `arXiv:1808.03086v2`, pp. 4–6), so the entire-function technique itself is attributed to prior literature rather than claimed as novel. Our contribution is (1) the exact sharp exponent threshold $b < 2m - 1$ (and endpoint $M_N = o(p^{(N^2 + (2m-1)N)/2})$) when all $m$ residue-class masses $\sum_{s \equiv a \pmod m} x_s$ are prescribed alongside $\mathrm{Hom}$-moments $M_k$ ($m \ge 3$ strictly extends Wood Thm. 2.10's $b < 3$), (2) sharpness showing the critical $O(p^{(k^2 + (2m-1)k)/2})$ zero-moment difference space is **strictly one-dimensional** (spanned by $G(z) = (z^m - 1)A(z)$), and (3) a robust weak-convergence upgrade requiring **only** termwise convergence of moments and residue masses plus the subcritical bound on the **limit** sequence, without any uniform-in-$n$ constant $C$. This does not solve general random abelian groups or classify all possible additional moments.)*

## Main Theorems

Fix a real parameter $p > 1$ (a prime for finite-field vector spaces) and an integer $m \ge 1$.

1. **Sharp Uniqueness Threshold ($b < 2m - 1$)**: Suppose two probability distributions $(x_s)_{s \ge 0}, (x'_s)_{s \ge 0}$ share all moments $M_k = \sum_{s \ge 0} x_s p^{ks}$ ($k \ge 0$) and all $m$ residue-class total masses $\sum_{s \equiv a \pmod m} x_s$ ($0 \le a < m$). If either $M_N = O(p^{(N^2 + bN)/2})$ with $b < 2m - 1$, or $M_N = o(p^{(N^2 + (2m - 1)N)/2})$, then $x_s = x'_s$ for every $s \ge 0$.
2. **Sharpness and One-Dimensional Critical Difference Space**: Set $a_0 = 1$, $a_s = (-1)^s / \prod_{j=1}^s (p^j - 1)$ ($s \ge 1$), $a_s = 0$ ($s < 0$), and $A(z) = \sum_{s \ge 0} a_s z^s$ (satisfying $A(pz) = (1 - z)A(z)$). Then $G(z) = (z^m - 1)A(z) = \sum_{s \ge 0} (a_{s - m} - a_s) z^s$ vanishes at all $m$-th roots of unity and all $p^k$ ($k \ge 0$), yields two distinct probability distributions sharing all moments and mod-$m$ masses with $M_k \asymp_{p, m} p^{(k^2 + (2m - 1)k)/2}$, and spans the **entire one-dimensional** space of signed sequences with $O(p^{(k^2 + (2m - 1)k)/2})$ absolute moments and zero moments/residue masses.
3. **Limit-Only Robust Convergence**: If random ranks $X_n$ have $\mathbb{E}[p^{k X_n}] \to M_k < \infty$ for every $k \ge 0$ and $\mathbb{P}(X_n \equiv a \pmod m) \to r_a$ for every $a$, and the **limit** sequence $(M_k)$ satisfies the subcritical growth bound of Theorem 1 (no uniform-in-$n$ constant $C$ assumed), then $X_n$ converges in distribution to the unique probability law determined by $(M_k, r_a)$.

## Proof Summary

The difference power series $D(z) = \sum (x_s - x'_s) z^s$ is entire and vanishes at all $m$ roots of unity $\zeta_m^j$ plus $p, p^2, \dots$ ($1 = p^0$ counted once). Writing $D(z) = z^h H(z)$ with $H(0) \ne 0$, Jensen's formula on $|z| = p^N$ gives $\max_{|z| = p^N} |D(z)| \ge |H(0)| p^{(N^2 + (2m - 1 + 2h)N)/2}$, contradicting $\le 2 M_N$ whenever $b < 2m - 1$ (or at the critical $O$ rate whenever $h \ge 1$, forcing $D - (D(0)/G(0))G \equiv 0$, i.e., a 1D critical nullspace). For robustness, Markov's inequality on $k = 1$ gives tightness, while for each $k$ the tail $\mathbb{E}[p^{k X_n} \mathbf{1}_{X_n \ge R}] \le p^{-R} \sup_n \mathbb{E}[p^{(k+1)X_n}] \to 0$ as $R \to \infty$, passing all moments and residue masses to every weak subsequential limit.

## Independent Zero-Float Verification

`verify_wood_mod_m_moment_threshold.py` verifies with exact rational arithmetic the Jensen zero-budget identity $2(m + h)N + 2\sum_{j=1}^{N-1}(N - j) = N(N + 2m - 1 + 2h)$, exact residue-class telescoping of $y_s = a_{s-m} - a_s$ across $m = 1 \dots 7$, the Euler identity $A(pz) = (1 - z)A(z)$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_wood_mod_m_moment_threshold.py
python -B -S -O verify_wood_mod_m_moment_threshold.py
```

## Priority & Attribution Note

- **Repository Priority Anchor**: First committed in this repository (`5abefb2a125124a51fb710bccff3f985fd9e044e`) on `2026-12-25T07:57:53Z` (Unix `1798185473`).
- **Prior-Art & Internal Follow-Up Cross-Link**: The $q$-Euler product perturbation $A(z)$ and Jensen zero-counting framework on geometric progressions $p^k$ ($m = 1$) originate in discrete Stieltjes-class theory (Sofiya Ostrovska and Mehmet Turan, *Filomat* **34** (2020), 2533–2540 / `arXiv:1808.03086v2`), and the $m = 2$ rank-parity threshold $b < 3$ is Theorem 2.10 of Melanie Matchett Wood (*Proc. ICM 2022*, Vol. 6, pp. 4476–4508 / `arXiv:2301.09687v1`). Addressing Wood's Open Problem 2.13, this note establishes the sharp mod-$m$ residue-mass exponent threshold $b < 2m - 1$, strict one-dimensionality of the critical zero-moment difference space $\mathbb{R}\cdot(z^m - 1)A(z)$, and limit-only weak convergence without uniform pre-limit moment constants. For the subsequent internal extension to character-twisted $\mathrm{Hom}$-moments on finite abelian $P$-groups, see `results/329_icm2022_wood_open_problem_213_twisted_hom_moments` (committed `2026-12-25T12:47:54Z`).

## References

1. Melanie Matchett Wood, *Probability theory for random groups arising in number theory*, in *Proceedings of the International Congress of Mathematicians 2022*, Vol. 6, EMS Press, Berlin, 2023, pp. 4476–4508, `doi:10.4171/icm2022/145` (`arXiv:2301.09687v1` [math.NT], Section 2.2, Theorems 2.3, 2.8, 2.10, and Open Problem 2.13, pp. 4–10).
2. Sofiya Ostrovska and Mehmet Turan, *Stieltjes Classes for Discrete Distributions of Logarithmic Type*, *Filomat* **34** (2020), no. 8, 2533–2540, `doi:10.2298/FIL2008533O` (published version of *Discrete Stieltjes classes for log-Heine type distributions*, `arXiv:1808.03086v2` [math.PR], Theorems 2.1–2.3, pp. 4–6).

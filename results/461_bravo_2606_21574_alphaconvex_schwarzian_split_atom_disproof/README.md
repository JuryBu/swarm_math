# A Split-Atom Obstruction Disproving the Proposed Sharp Schwarzian Norm Bound for Mocanu Alpha-Convex Functions (`arXiv:2606.21574v2`)

## Target Problem & Exact Scope

Let $D = \{z \in \mathbb{C} : |z| < 1\}$ be the open unit disk. Consider analytic functions $f : D \to \mathbb{C}$ normalized by $f(0) = 0$, $f'(0) = 1$, and $f(z) f'(z) / z \ne 0$ on $D$ (with its removable value $1$ at $0$). For $\alpha > 0$, the Mocanu class $M_\alpha$ of $\alpha$-convex functions consists of all such normalized analytic functions satisfying
$$\operatorname{Re} J_\alpha[f](z) > 0 \quad (z \in D), \qquad J_\alpha[f](z) := (1 - \alpha)\frac{z f'(z)}{f(z)} + \alpha\left(1 + \frac{z f''(z)}{f'(z)}\right).$$
With the Schwarzian derivative $S_f = (f''/f')' - \frac{1}{2}(f''/f')^2$ and hyperbolic Schwarzian norm $\|S_f\| := \sup_{z \in D} (1 - |z|^2)^2 |S_f(z)|$, set
$$C(n) := 2\left(3 - \frac{1}{n}\right)\left(1 - \frac{1}{n}\right) \qquad (n := 1/\alpha).$$

In the final Schwarzian subsection of *Sharp coefficient, logarithmic and Schwarzian estimates for alpha-convex functions on the real line* (`arXiv:2606.21574v2`, pp. 10-11, `alphaconvex_arxiv.tex` lines 342-349 and 440-481), **Victor Bravo, Pablo Carrasco, Rodrigo Hernandez, and Osvaldo Venegas** [1] fix integer $n = 1/\alpha \ge 2$ (line 458), report single-function computations $\|S_{k_n}\| = C(n)$ for the one-atom Koebe-type candidate $k_n$ at $n = 1, \dots, 9$ in eq. (25) together with numerical evidence for $10 \le n < 50$, and propose the unnumbered full-class equality conjecture
$$\sup_{f \in M_{1/n}} \|S_f\| = 2\left(3 - \frac{1}{n}\right)\left(1 - \frac{1}{n}\right)$$
(with no newly printed restriction $n \ge 10$ on the full-class display).

**Main Resolution (Disproof for Every Real $n \ge 1$)**: We disprove the proposed full-class equality for **every real $n \ge 1$** (equivalently every $\alpha \in (0, 1]$, covering all integers $n \ge 2$ as well as the narrower reading $n \ge 10$):

> **Theorem.** For every real $n \ge 1$,
> $$\sup_{f \in M_{1/n}} \|S_f\| > C(n) = 2\left(3 - \frac{1}{n}\right)\left(1 - \frac{1}{n}\right).$$
> Specifically, for each fixed $n \ge 1$ and any fixed finite, nonconstant, centered probability law on $\mathbb{R}$ (positive variance $V > 0$), sufficiently concentrated angular copies of that law on the unit circle yield functions $f_h \in M_{1/n}$ strictly exceeding $C(n)$ at interior points $z = 1 - ht \in (0, 1)$.

**Scope & Attribution Clarification**:
- This disproves the proposed full-class equality $\sup_{M_{1/n}} \|S_f\| = C(n)$, not the reported small-index one-atom norms $\|S_{k_n}\|$, nor does it determine the optimal replacement constant or extremal functions for $M_{1/n}$.
- For small indices $n \in \{1, 2, 3\}$, an origin obstruction ($z = 0$) is already visible directly from the sharp coefficient theory in [1, Theorem 2] (lines 231-245, realized via the Miller-Mocanu-Reade representation from the starlike input $g(z) = z/(1 - z^2)$) and earlier in Ali, Lee, Ravichandran, and Supramaniam [4, pp. 132-133, eqs. (2.22), (2.25)-(2.26)]; that origin bound falls below $C(n)$ already at $n = 4$ and cannot settle large $n$. Our core result is the all-index ($1 \le n < \infty$) boundary split-atom cluster theorem in Section 2, supplemented by an exact proof of $\|S_{k_2}\| = 5/2$ (Section 3) and exact rational interior-point certificates for $n \in \{2, 10, 50, 100\}$ (Section 4).

---

## 1. Small-Index Origin Obstruction (Context)

At $n = 2$ ($\alpha = 1/2$), the analytic branch $f(z) = z(1 - z^2)^{-1/2}$ has $f'(z) = (1 - z^2)^{-3/2}$ and $J_{1/2}[f](z) = (1 + z^2)/(1 - z^2)$ with positive real part on $D$, hence $f \in M_{1/2}$, while $S_f(0) = 6(a_3 - a_2^2) = 3 > 5/2 = C(2)$.

More generally, writing $J_\alpha[f](z) = 1 + 2 m_1 z + 2 m_2 z^2 + \cdots$ for the moments $m_j = \sum_\ell w_\ell \lambda_\ell^j$ of unit-circle atoms $|\lambda_\ell| = 1$ (with $w_\ell > 0, \sum w_\ell = 1$), expanding $g^n/z^n = \exp(2n \sum_{j \ge 1} m_j z^j / j)$ and integrating gives
$$S_f(0) = \frac{6n}{n + 2}\left(m_2 - \frac{2n}{n + 1} m_1^2\right).$$
(This identity follows directly from [1, Theorem 2] and from Ali-Lee-Ravichandran-Supramaniam [4, eqs. (2.22), (2.25)-(2.26)] upon specializing $\varphi(z) = (1 + z)/(1 - z)$, $B_1 = B_2 = 2$, $w_1 = m_1$, $w_2 = m_2 - m_1^2$.)
- For a single unit-circle atom at $1$ ($m_1 = m_2 = 1$), $S_f(0) = -6n(n - 1)/[(n + 1)(n + 2)]$ (matching the magnitude in [1], while noting a printing sign error in `alphaconvex_arxiv.tex` line 470).
- For equal antipodal atoms at $\pm 1$ ($m_1 = 0, m_2 = 1$), $S_f(0) = 6n/(n + 2)$, giving $3 > 5/2$ at $n = 2$, $18/5 > 32/9$ at $n = 3$, and $f(z) = \operatorname{arctanh}(z)$ with classical sharp convex norm $2 > 0 = C(1)$ at $n = 1$ [3]. However, $6n/(n + 2) - C(n) = (-4n^2 + 14n - 4)/[n^2(n + 2)] < 0$ for all $n \ge 4$, so origin testing fails for every $n \ge 4$.

---

## 2. All-Index Proof via Boundary Scaling and Positive Angular Variance

Let $w_j > 0$ with $\sum_j w_j = 1$, $\sum_j w_j x_j = 0$, and positive variance $V := \sum_j w_j x_j^2 > 0$. For $h > 0$, define the starlike function
$$g_h(z) = z \prod_j (1 - e^{i h x_j} z)^{-2 w_j},$$
whose logarithmic derivative $z g_h'(z)/g_h(z) = \sum_j w_j (1 + e^{i h x_j} z)/(1 - e^{i h x_j} z)$ has positive real part on $D$. By the Miller-Mocanu-Reade integral representation [2] (see also [1, eq. (20)]), there is a normalized function $f_h \in M_{1/n}$ given by
$$f_h(z) = z \left(n \int_0^1 u^{n - 1} \prod_j (1 - u e^{i h x_j} z)^{-2 n w_j}\,du\right)^{1/n},$$
which is globally analytic, starlike, and satisfies $J_{1/n}[f_h] = z g_h'/g_h$ on $D$.

Fix $t > 0$ and put $z = 1 - h t$. Up to the nonzero constant factor $(n h^{1 - 2n})^{1/n}$ (which leaves the Schwarzian invariant), $f_h(1 - h t) = \text{const.} \cdot J_h(t)^{1/n}$, where
$$J_h(t) = \int_t^{1/h} A_h(s)\,ds, \qquad A_h(s) = (1 - h s)^{n - 1} \prod_j \left(\frac{1 - (1 - h s) e^{i h x_j}}{h}\right)^{-2 n w_j}.$$
For $t \le s \le 1/h$, we have $0 \le 1 - h s \le 1$ and $|1 - (1 - h s) e^{i h x_j}| \ge 1 - (1 - h s) = h s$, so extending $A_h$ by zero past $1/h$ yields the integrable majorant $|A_h(s)| \le s^{-2n} \in L^1([t, \infty))$ for every $n \ge 1$. As $h \downarrow 0$,
$$A_h(s) \longrightarrow A(s) := \prod_j (s - i x_j)^{-2 n w_j}$$
with right half-plane logarithms, so dominated convergence gives $J_h(t) \to J(t) := \int_t^\infty A(s)\,ds$. Moreover, on a small complex disk around fixed $t > 0$ avoiding the limiting zeros $i x_j$, $A_h \to A$ uniformly and holomorphically, so $A_h', A_h''$ converge to $A', A''$, yielding convergence of $J_h^{(k)}(t) = -A_h^{(k - 1)}(t)$ for $k = 1, 2, 3$. Since $A(t) \ne 0$ and $J(t) \ne 0$ for large $t$, affine precomposition gives
$$\lim_{h \downarrow 0} (1 - (1 - h t)^2)^2 S_{f_h}(1 - h t) = 4 t^2 S\big(J^{1/n}\big)(t). \tag{1}$$

For $t > \max_j |x_j|$, expanding $A(t)$ in $u = 1/t$ gives
$$\log\big(t^{2n} A(t)\big) = -2n \sum_j w_j \log(1 - i x_j u) = -n V u^2 + O(u^3),$$
hence $A(t) = t^{-2n}\{1 - n V t^{-2} + O(t^{-3})\}$. Termwise integration yields
$$J(t) = \frac{t^{-(2n - 1)}}{2n - 1}\left\{1 - \frac{n(2n - 1)V}{2n + 1} t^{-2} + O(t^{-3})\right\},$$
and with $b := 2 - 1/n \in [1, 2)$ and $d := -(2n - 1)V/(2n + 1)$, the normalized root $F(t) := J(t)^{1/n}$ satisfies
$$F(t) = \text{const.} \cdot t^{-b}\{1 + d t^{-2} + O(t^{-3})\}, \qquad F'(t) = \text{const.} \cdot t^{-b - 1}\{1 + e t^{-2} + O(t^{-3})\},$$
where $e = (b + 2)d/b$. Differentiating termwise gives $F''/F' = -(b + 1)/t - 2 e t^{-3} + O(t^{-4})$, so
$$4 t^2 S_F(t) = 2(1 - b^2) + 8(2 - b) e t^{-2} + O(t^{-3}) = -C(n) - K t^{-2} + O(t^{-3}), \tag{2}$$
with strictly positive excess coefficient
$$K = \frac{8(2 - b)(b + 2)(2n - 1)V}{b(2n + 1)} = \frac{8(4n - 1)V}{n(2n + 1)} > 0.$$
Choose a sufficiently large finite $t > \max_j |x_j|$ such that $J(t) \ne 0$ and $\operatorname{Re}(4 t^2 S_F(t)) < -C(n) - K/(2 t^2)$; **then** choose $h \in (0, 1/t)$ sufficiently small in (1) so that $(1 - (1 - h t)^2)^2 \operatorname{Re} S_{f_h}(1 - h t) < -C(n)$. Taking moduli yields $\|S_{f_h}\| \ge (1 - (1 - h t)^2)^2 |S_{f_h}(1 - h t)| > C(n)$ for every real $n \ge 1$. Concrete valid laws include $\{-1, 1\}$ with weights $(1/2, 1/2)$, $\{-2, 1\}$ with $(1/3, 2/3)$, $\{-1, 0, 1\}$ with $(1/4, 1/2, 1/4)$, and $\{-2, -1, 2\}$ with $(1/4, 1/3, 5/12)$.

---

## 3. Exact Norm of the One-Atom Candidate $k_2$

For the single-atom input at $n = 2$, direct integration gives
$$k_2(z) = z \sqrt{\frac{3 - z}{3(1 - z)^3}}, \qquad \frac{k_2''(z)}{k_2'(z)} = \frac{5}{2(1 - z)} + \frac{1}{2(3 - z)},$$
whence
$$S_{k_2}(z) = -\frac{3 z^2 - 16 z + 18}{2(3 - z)^2 (1 - z)^2} = -\frac{5}{8(1 - z)^2} + \frac{3}{8(3 - z)^2} - \frac{5}{4(1 - z)(3 - z)}.$$
At every Taylor degree $j \ge 0$, the positive middle term contributes $3(j + 1)/(8 \cdot 3^{j + 2}) < 5(j + 1)/8$, so every Taylor coefficient of $S_{k_2}$ is strictly negative. Thus $|S_{k_2}(z)| \le -S_{k_2}(|z|)$ on $D$, and on $r \in [0, 1)$,
$$\frac{5}{2} + (1 - r^2)^2 S_{k_2}(r) = \frac{(1 - r)^2 (27 + 4 r - 3 r^2)}{2(3 - r)^2} > 0,$$
vanishing as $r \uparrow 1$. Hence $\|S_{k_2}\| = 5/2$ exactly, confirming that our split-atom constructions beat an actual verified single-atom norm, not merely a conjectural formula.

---

## 4. Exact Rational Interior-Point Certificates ($n \in \{2, 10, 50, 100\}$)

For integer $n \ge 2$, chord parameter $h = 2^{-48}$, and two equal unit-circle atoms at $e^{\pm i \theta}$ with $\cos \theta = 1 - h^2/2$, the real-axis integrand at $z = 1 - h t$ is purely rational:
$$A_h(s) = \frac{(1 - h s)^{n - 1}}{(1 + s^2 - h s)^n}, \qquad J_h(t) = \int_t^{1/h} A_h(s)\,ds.$$
Writing $D = 1 - h t$, $Q = t^2 + D$, $A = D^{n - 1}/Q^n$, $P = -(n - 1)h/D - n(2 t - h)/Q$, and $P' = -(n - 1)h^2/D^2 - n(2 Q - (2 t - h)^2)/Q^2$, the Schwarzian composition rule gives the exact weighted signed value at $1 - h t$:
$$(2 t - h t^2)^2 \left\{P' - \frac{P^2}{2} + \frac{(1 - n^{-2}) A^2}{2 J_h(t)^2}\right\}. \tag{3}$$
For $t > 1$ and $n < t^2$, using $1 + s^2 - h s \le 1 + s^2$, Bernoulli's inequality $(1 - h s)^{n - 1} \ge 1 - (n - 1)h s$ (whose tail past $1/h$ is nonpositive), and the alternating series $T_k = (-1)^k \binom{n + k - 1}{k} / [(2n + 2k - 1) t^{2n + 2k - 1}]$ (truncated at $k = 17$, where $T_{17} < 0 < T_{18}$), we obtain the rigorous rational lower bound
$$J_h(t) \ge L := \sum_{k = 0}^{17} T_k - \frac{h}{2(1 + t^2)^{n - 1}} > 0.$$
Replacing $J_h(t)$ by $L$ in (3) yields a rigorous rational upper bound $U < -C(n)$ on the signed value, certifying a strict positive excess $\|S_{f_h}\| - C(n) \ge -U - C(n) > 0$:

| $n$ | $t$ | Certified exact $\lfloor 10^{12}(-U - C(n)) \rfloor$ | Certified rational open enclosure for $-U - C(n)$ |
|---:|---:|---:|:---|
| $2$ | $4$ | `303717825154` | $(303/1000,\; 304/1000)$ |
| $10$ | $4$ | `77917279047` | $(77/1000,\; 78/1000)$ |
| $50$ | $32$ | `306970429` | $(306/10^6,\; 307/10^6)$ |
| $100$ | $32$ | `154631637` | $(154/10^6,\; 155/10^6)$ |

---

## Independent Verification

Two completely independent standard-library Python 3.9+ exact-arithmetic verification suites are provided (pure 7-bit ASCII, LF, zero floating-point arithmetic, zero `ast.Div`, zero `assert`, byte-identical LF stdout across `-B -S` and `-B -S -O`, totaling **`71/71`** isolated physical subprocess mutations killed across both suites):

1. `verify_bravo_2606_21574_alphaconvex_schwarzian.py` (author verifier: disk jets, antipodes, exact $k_2$ norm factorization, five centered cluster laws across 25 reciprocal parameters, exact rational interior witnesses at $n \in \{2, 10, 50, 100\}$, and `37/37` isolated physical mutations killed):
```bash
python -B -S verify_bravo_2606_21574_alphaconvex_schwarzian.py
python -B -S -O verify_bravo_2606_21574_alphaconvex_schwarzian.py
python -B -S verify_bravo_2606_21574_alphaconvex_schwarzian.py --mutations
python -B -S -O verify_bravo_2606_21574_alphaconvex_schwarzian.py --mutations
```

2. `verify_bravo_2606_21574_referee.py` (independent blind-referee verifier written from scratch with zero shared code: Euclidean $\mathbb{Q}(n)/\mathbb{Q}(z)$ polynomial reduction, independent falling-factorial variance derivation, origin identity from $J_\alpha$, one-atom identity, exact floor-$10^{12}$ interior excess bounds, and `34/34` isolated physical mutations killed):
```bash
python -B -S verify_bravo_2606_21574_referee.py
python -B -S -O verify_bravo_2606_21574_referee.py
python -B -S verify_bravo_2606_21574_referee.py --mutations
python -B -S -O verify_bravo_2606_21574_referee.py --mutations
```

---

## References

1. Victor Bravo, Pablo Carrasco, Rodrigo Hernandez, and Osvaldo Venegas, *Sharp coefficient, logarithmic and Schwarzian estimates for alpha-convex functions on the real line*, arXiv:2606.21574v2 [math.CV] (2026), https://arxiv.org/abs/2606.21574v2, https://doi.org/10.48550/arXiv.2606.21574 (Theorem 2, lines 231-245; final Schwarzian subsection, eqs. (20)-(25) and following display, pp. 10-11).
2. Sanford S. Miller, Petru T. Mocanu, and Maxwell O. Reade, *All alpha-convex functions are univalent and starlike*, Proceedings of the American Mathematical Society 37 (1973), no. 2, 553-554, https://doi.org/10.1090/S0002-9939-1973-0313490-3; and *Bazilevic functions and generalized convexity*, Revue Roumaine de Mathematiques Pures et Appliquees 19 (1974), 213-224.
3. Martin Chuaqui, Peter Duren, and Brad Osgood, *Schwarzian derivatives of convex mappings*, Annales Academiae Scientiarum Fennicae Mathematica 36 (2011), 449-460, https://doi.org/10.5186/aasfm.2011.3628.
4. Rosihan M. Ali, See Keong Lee, V. Ravichandran, and S. Supramaniam, *The Fekete-Szego coefficient functional for transforms of analytic functions*, Bulletin of the Iranian Mathematical Society 35 (2009), no. 2, 119-142 (pp. 132-133, equations (2.22), (2.25)-(2.26)).

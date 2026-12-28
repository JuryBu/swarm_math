# A Small Slice in an Ultrapower of a Countable $\ell_p$-Sum of Uniform Diameter-Two Spaces

## Abstract

We answer Question 1 of A. Rueda Zoca (`arXiv:2607.13788v1`) negatively for every finite real exponent $1 \le p < \infty$ (including $p = 1$). We construct a single sequence of explicitly normed real Banach spaces $(X_{r_n})_{n \ge 1}$ with $r_n = 1 + 1/n$ such that every summand $X_{r_n}$ has the uniform diameter two property (uniform D2P), while for every $1 \le p < \infty$ and every free ultrafilter $\mathcal{U}$ on $\mathbb{N}$, the ultrapower of $Z_p = (\bigoplus_{n \ge 1} X_{r_n})_p$ admits a strongly exposed point of its unit ball and therefore fails even the slice diameter two property. The construction combines a norm separating positive and negative parts, two weakly null perturbations controlled by different reflexive sequence spaces for each fixed $r > 1$, the emergence of an additive positive-cone norm along $r_n \to 1$, and a moving-coordinate $\ell_p$-summand projection.

## 1. Statement, Definitions, and Target Question

All Banach spaces are real. For a Banach space $X$ with closed unit ball $B_X$, a *slice* of $B_X$ is a nonempty set of the form
$$S(B_X, x^*, \alpha) = \{ x \in B_X : x^*(x) > \sup_{B_X} x^* - \alpha \},$$
where $x^* \in X^* \setminus \{0\}$ and $\alpha > 0$. We say that $X$ has:
- the *slice diameter two property* (*slice-D2P*) if every slice of $B_X$ has diameter $2$;
- the *diameter two property* (*D2P*) if every nonempty relatively weakly open subset of $B_X$ has diameter $2$;
- the *uniform diameter two property* (*uniform D2P*) if its ultrapower $X_{\mathcal{U}}$ has D2P for every free ultrafilter $\mathcal{U}$ on $\mathbb{N}$.

A unit vector $e \in B_X$ is a *strongly exposed point* of $B_X$ if there exists a norm-one functional $x^* \in X^*$ with $x^*(e) = 1$ such that the slices $S(B_X, x^*, \delta)$ shrink in norm to $e$ as $\delta \downarrow 0$; in particular, a space whose unit ball has a strongly exposed point fails slice-D2P (and hence fails D2P).

In [1, §7, Question 1 (`question:uniformd2plpsums`, `main.tex:709-715`)], Rueda Zoca asks whether, for an arbitrary family $(X_i)_{i \in I}$ of Banach spaces with uniform D2P and any finite exponent $1 \le p < \infty$, the $\ell_p$-sum $(\bigoplus_{i \in I} X_i)_p$ must have uniform D2P. Note two distinctions from neighboring results in [1]:
1. Proposition 7.1 of [1] assumes $1 < p < \infty$ and concerns convex combinations of slices of arbitrarily small diameter in the *original* countable sum, rather than a single small slice or weakly open set in its ultrapower.
2. Example 7.3 of [1] uses scalar summands and $1 < p < \infty$, $p \neq 2$, to show that taking an ultrapower does not commute with an infinite $\ell_p$-sum; scalar summands do not satisfy the uniform-D2P hypothesis of Question 1.

Taking $I = \mathbb{N}$ resolves Question 1 negatively across the entire range $1 \le p < \infty$.

For $1 < r < \infty$, put
$$E_r = \ell_r(\mathbb{N}, L_1[0,1]), \qquad X_r = \mathbb{R} \times E_r,$$
where $[0,1]$ carries Lebesgue measure and lattice operations on $E_r$ are defined coordinatewise and almost everywhere; in particular $y^- = (-y)^+ \ge 0$ and $|y| = y^+ + y^-$. Define the norm $N_r$ on $X_r$ by
$$N_r(t, y) = \max\{ |t|,\; \|y\|,\; t + \|y^-\|,\; -t + \|y^+\| \}.$$
The two signed terms are subadditive by the pointwise inequalities $(y + z)^\pm \le y^\pm + z^\pm$, lattice monotonicity, and Minkowski's inequality; global sign reversal $(t, y) \mapsto (-t, -y)$ interchanges them, and positive homogeneity is immediate. Writing $m(t, y) = \max\{|t|, \|y\|\}$, we have $m(t, y) \le N_r(t, y) \le 2 m(t, y)$ uniformly in $r$. Hence $(X_r, N_r)$ is a real Banach space and $N_r(0, y) = \|y\|$.

**Theorem.** *Set $r_n = 1 + 1/n$ for $n \ge 1$. Every space $X_{r_n}$ has uniform D2P. Yet for every finite exponent $1 \le p < \infty$, the countable sum $Z_p = (\bigoplus_{n \ge 1} X_{r_n})_p$ fails uniform D2P; in fact, for every free ultrafilter $\mathcal{U}$ on $\mathbb{N}$, the unit ball of $(Z_p)_{\mathcal{U}}$ has a strongly exposed point and thus $(Z_p)_{\mathcal{U}}$ fails even slice-D2P.*

## 2. Uniform D2P for Each Fixed Inner Exponent $r > 1$

Fix a finite exponent $r > 1$, a free ultrafilter $\mathcal{U}$ on $\mathbb{N}$, and an arbitrary $x \in B_{(X_r)_{\mathcal{U}}}$. Represent $x$ by rows $(t_k, y_k) \in B_{X_r}$ (possible by radially retracting each row to $B_{X_r}$, since $\lim_{\mathcal{U}} N_r(t_k, y_k) \le 1$). Since $r < \infty$, for each $k$ truncate $y_k$ outside a finite coordinate set so that the tail has $E_r$-norm at most $1/k$. Coordinate deletion contracts $\|y_k\|$, $\|y_k^+\|$, and $\|y_k^-\|$ separately while leaving $t_k$ unchanged, so all four ball inequalities are preserved and the equivalence class $x$ is unchanged. Set $d_k = (1 - \|y_k\|^r)^{1/r} \ge 0$, and put $\sigma_k = 1$ if $t_k \ge 0$ and $\sigma_k = -1$ if $t_k < 0$.

For each row $k$ and each coordinate $i$ in the finite support of $y_k$, let $f = y_k(i) \in L_1[0,1]$. On each of the disjoint sign supports $\{f > 0\}$ and $\{f < 0\}$ of positive mass, the normalized measures $f^+\,ds / \|f^+\|_1$ and $f^-\,ds / \|f^-\|_1$ are atomless probability measures. Repeatedly bisecting every preceding measurable cell into two cells of equal measure on each active sign support produces measurable signs $R_{k,i,j} : [0,1] \to \{-1, +1\}$ ($j \ge 1$) that form i.i.d. fair signs with respect to each active sign-support probability measure (assigning arbitrary measurable signs on $\{f = 0\}$). Since the normalized total variation measure $|f|\,ds / \|f\|_1$ (when $f \neq 0$) is a convex combination of identical joint distributions on the disjoint sign supports, $(R_{k,i,j})_{j \ge 1}$ are also i.i.d. fair signs with respect to $|f|\,ds / \|f\|_1$. Write $R_{k,j} y_k$ for the coordinatewise product $(R_{k,i,j} y_k(i))_i$. Because $1 \pm R_{k,i,j} \in \{0, 2\}$ doubles half the mass and annihilates the other half on each sign support, $(1 \pm R_{k,j}) y_k$ has, coordinate by coordinate, the exact same positive mass, negative mass, and $L_1$-norm as $y_k$.

For each row $k$, select pairwise distinct fresh coordinates $m_{k,j}$ ($j \ge 1$) outside the finite support of $y_k$. Let $h_+, h_- \in L_1[0,1]$ be disjoint nonnegative functions of integral $1$ (for instance $h_+ = 2 \mathbf{1}_{[0, 1/2]}$ and $h_- = 2 \mathbf{1}_{(1/2, 1]}$). Define
$$v_{k,j}^{\pm} = (1 \pm R_{k,j}) y_k + \sigma_k d_k e_{m_{k,j}} h_{\pm}.$$
By coordinate disjointness and the choice of $d_k$, $\|v_{k,j}^{\pm}\|_{E_r} = (\|y_k\|^r + d_k^r)^{1/r} = 1$. If $t_k \ge 0$, then $\sigma_k = 1$ and the added term is nonnegative, so $\|(v_{k,j}^{\pm})^-\| = \|y_k^-\| \le 1 - t_k$ and $\|(v_{k,j}^{\pm})^+\| \le \|v_{k,j}^{\pm}\| = 1 \le 1 + t_k$; if $t_k < 0$, the roles of positive and negative parts reverse symmetrically. Hence $(t_k, v_{k,j}^{\pm}) \in B_{X_r}$ for every $k, j$. Moreover,
$$v_{k,j}^+ - v_{k,j}^- = 2 R_{k,j} y_k + \sigma_k d_k e_{m_{k,j}}(h_+ - h_-),$$
whose old part has $E_r$-norm $2\|y_k\|$ and whose fresh part has $E_r$-norm $d_k \|h_+ - h_-\|_1 = 2 d_k$, giving
$$N_r\bigl((t_k, v_{k,j}^+) - (t_k, v_{k,j}^-)\bigr) = \|v_{k,j}^+ - v_{k,j}^-\|_{E_r} = \bigl((2\|y_k\|)^r + (2 d_k)^r\bigr)^{1/r} = 2.$$

Set $v_j^{\pm} = [(t_k, v_{k,j}^{\pm})]_{\mathcal{U}} \in B_{(X_r)_{\mathcal{U}}}$. Both sequences converge weakly to $x$ with respect to the *entire* Banach dual $((X_r)_{\mathcal{U}})^*$. Indeed, for any finitely supported scalar sequence $b = (b_j)$ and any nonzero $f = y_k(i)$, orthogonality of the fair signs $R_{k,i,j}$ under $|f|\,ds / \|f\|_1$ and Cauchy–Schwarz yield
$$\int_0^1 |f| \Bigl|\sum_j b_j R_{k,i,j}\Bigr|\,ds \le \|f\|_1 \Bigl(\sum_j |b_j|^2\Bigr)^{1/2}.$$
Taking the $\ell_r$-norm over $i$ gives $\|\sum_j b_j R_{k,j} y_k\|_{E_r} \le \|y_k\|\|b\|_2 \le \|b\|_2$, while pairwise distinctness of $m_{k,j}$ gives $\|\sum_j b_j \sigma_k d_k e_{m_{k,j}} h_{\pm}\|_{E_r} = d_k \|b\|_r \le \|b\|_r$. Because these bounds are independent of $k$, passing to the ultrapower and extending by density defines bounded linear operators $T : \ell_2 \to (X_r)_{\mathcal{U}}$ and $S_{\pm} : \ell_r \to (X_r)_{\mathcal{U}}$ such that $v_j^{\pm} - x = \pm T(e_j) + S_{\pm}(e_j)$. Since $1 < r < \infty$, the standard unit bases of both $\ell_2$ and $\ell_r$ are weakly null, so $v_j^{\pm} \to x$ weakly for every functional in $((X_r)_{\mathcal{U}})^*$. Therefore every nonempty relatively weakly open subset of $B_{(X_r)_{\mathcal{U}}}$ containing $x$ eventually contains both $v_j^+$ and $v_j^-$ at distance $2$, proving that $X_r$ has uniform D2P.

## 3. Varying Inner Exponent and Emergent Strong Exposure

Fix any free ultrafilter $\mathcal{U}$ on $\mathbb{N}$ and consider the ultraproducts $E = (E_{r_n})_{\mathcal{U}}$ and $H = (X_{r_n})_{\mathcal{U}}$. By the uniform equivalence $m \le N_{r_n} \le 2m$, the map $[(t_n, y_n)]_{\mathcal{U}} \mapsto (\lim_{\mathcal{U}} t_n, [y_n]_{\mathcal{U}})$ identifies $H$ linearly with $\mathbb{R} \times E$. On $E$, the pointwise $1$-Lipschitz inequality $|u^+ - v^+| \le |u - v|$ implies that coordinatewise lattice operations descend to a Banach lattice structure on $E$, every positive element of $E$ is represented by positive rows, and passing to the ultralimit in the finite maximum gives
$$\|(t, y)\|_H = \max\{ |t|,\; \|y\|_E,\; t + \|y^-\|_E,\; -t + \|y^+\|_E \}.$$

For nonnegative $u_n, v_n \in E_{r_n}$, write $a_i = \|u_n(i)\|_1$ and $b_i = \|v_n(i)\|_1$. Additivity of the $L_1$-norm on nonnegative functions and $(a_i + b_i)^{r_n} \ge a_i^{r_n} + b_i^{r_n}$ together with convexity of $s \mapsto s^{r_n}$ give
$$2^{1/r_n - 1}(\|u_n\| + \|v_n\|) \le (\|u_n\|^{r_n} + \|v_n\|^{r_n})^{1/r_n} \le \|u_n + v_n\| \le \|u_n\| + \|v_n\|.$$
Since $r_n = 1 + 1/n \to 1$ along the free ultrafilter $\mathcal{U}$, we obtain $\|u + v\|_E = \|u\|_E + \|v\|_E$ for all $u, v \in E_+$. Hence $E$ is an AL-space, and setting $M(a - b) = \|a\|_E - \|b\|_E$ for $a, b \in E_+$ yields a well-defined bounded linear functional $M \in E^*$ (if $a - b = c - d$ then $a + d = c + b$, so $\|a\|_E + \|d\|_E = \|c\|_E + \|b\|_E$) with $|M(y)| \le \|y^+\|_E + \|y^-\|_E = \|y\|_E$.

Now take $e = (1, 0) \in B_H$ and define $L \in H^*$ by $L(t, y) = t - M(y)/2$. For any $(t, y) \in B_H$, set $d = 1 - t \ge 0$, $A = \|y^+\|_E$, and $B = \|y^-\|_E$. Because $t + B \le 1$, we have $B \le d$, and hence
$$\|(t, y) - e\|_H = \|(-d, y)\|_H = \max\{ d,\; A + B,\; -d + B,\; d + A \} = d + A.$$
At the same time, since $M(y) = A - B$,
$$2\bigl(1 - L(t, y)\bigr) = 2d + A - B \ge d + A = \|(t, y) - e\|_H.$$
Thus $L \le 1$ on the symmetric unit ball $B_H$ and $L(e) = 1$, so $\|L\| = 1$ and $L$ strongly exposes $e$ in $B_H$ with $\|(t, y) - e\|_H \le 2(1 - L(t, y))$.

## 4. Moving-Coordinate Lift for Every Finite Outer Exponent $1 \le p < \infty$

Fix any finite $1 \le p < \infty$ and let $Z_p = (\bigoplus_{n \ge 1} X_{r_n})_p$. On row $n$ of $Z_p$, let $P_n : Z_p \to Z_p$ keep the $n$-th summand and annihilate all other coordinates. Both $P_n$ and $I - P_n$ are contractive, so rowwise application induces a contractive projection $P$ on $(Z_p)_{\mathcal{U}}$ whose range is isometric to $H = (X_{r_n})_{\mathcal{U}}$ via $[u_n]_{\mathcal{U}} \mapsto [e_n u_n]_{\mathcal{U}}$. Taking the ultralimit of the exact rowwise disjoint-support identity yields
$$\|z\|^p = \|Pz\|^p + \|(I - P)z\|^p \qquad \bigl(\forall z \in (Z_p)_{\mathcal{U}}\bigr).$$

Identify $e = (1, 0) \in H$ with its isometric image in $\mathrm{ran}(P) \subset B_{(Z_p)_{\mathcal{U}}}$. The functional $L \circ P \in ((Z_p)_{\mathcal{U}})^*$ has norm $1$ and satisfies $(L \circ P)(e) = 1$. For any $0 < \delta < 1$ and any $z \in S(B_{(Z_p)_{\mathcal{U}}}, L \circ P, \delta)$ (so $z \in B_{(Z_p)_{\mathcal{U}}}$ and $(L \circ P)(z) > 1 - \delta$), we have both $\|Pz - e\| < 2\delta$ and $\|Pz\| > 1 - \delta$. Consequently $\|(I - P)z\|^p \le 1 - \|Pz\|^p < 1 - (1 - \delta)^p$, and the triangle inequality yields the radius estimate
$$\|z - e\| \le 2\delta + \bigl[1 - (1 - \delta)^p\bigr]^{1/p},$$
so the diameter of the nonempty slice $S(B_{(Z_p)_{\mathcal{U}}}, L \circ P, \delta)$ satisfies
$$\mathrm{diam}\, S(B_{(Z_p)_{\mathcal{U}}}, L \circ P, \delta) \le 4\delta + 2\bigl[1 - (1 - \delta)^p\bigr]^{1/p} \xrightarrow{\delta \downarrow 0} 0.$$
Notice that at $p = 1$ this reduces directly to $\|(I - P)z\| < \delta$, radius $< 3\delta$, and diameter $< 6\delta$, with no appeal to strict or uniform convexity. Hence $e$ is a strongly exposed point of $B_{(Z_p)_{\mathcal{U}}}$, and $(Z_p)_{\mathcal{U}}$ fails slice-D2P (and D2P) for every finite $1 \le p < \infty$ and every free ultrafilter $\mathcal{U}$ on $\mathbb{N}$. $\square$

## 5. Related Work and Scope of Increment

The general strategy of placing distinct spaces into a countable sum and extracting a small-slice witness in the moving $n$-th coordinate of an ultrapower is not new: in [2, Theorems 4.4–4.6], Rueda Zoca used a moving-coordinate $\ell_1$-sum of Kadets–Werner-type Daugavet spaces to construct, for each $\varepsilon > 0$, a space whose free ultrapowers have a slice of diameter at most $\varepsilon$. Likewise, ordinary (non-ultrapower) stability of D2P for direct sums was treated in [4] and small slices/weakly open sets of ordinary countable sums in [5, §4, Theorem 4.6(1)], while uniform strong D2P and finite sums were studied in [3] and [1, §7].

The increment established here is specifically the combination of: (i) an explicit single sequence $(X_{r_n})$ in which *every individual summand* satisfies the full *uniform D2P* (not merely the ordinary Daugavet property), (ii) a single fixed strongly exposed point (rather than an $\varepsilon$-dependent space with one small slice), and (iii) simultaneous validity across all finite outer exponents $1 \le p < \infty$ and every free ultrafilter on $\mathbb{N}$. We make no claim for identical/constant summands ($X_n \equiv X$) or for $p = \infty$, nor do we assert global historical priority beyond the searched literature.

## References

[1] A. Rueda Zoca, *Uniform diameter two properties in Banach spaces*, [arXiv:2607.13788v1](https://arxiv.org/abs/2607.13788v1), §2.1, §7, Question 1 (`question:uniformd2plpsums`), Proposition 7.1, and Example 7.3.

[2] A. Rueda Zoca, *Slice diameter two property in ultrapowers*, Bull. Malays. Math. Sci. Soc. 48 (2025), [DOI:10.1007/s40840-025-01847-z](https://doi.org/10.1007/s40840-025-01847-z) ([arXiv:2406.02129](https://arxiv.org/abs/2406.02129)), Theorems 4.4–4.6.

[3] A. Martínez Vañó and A. Rueda Zoca, *The uniform strong diameter two property*, J. Math. Anal. Appl. (2026), [DOI:10.1016/j.jmaa.2026.130593](https://doi.org/10.1016/j.jmaa.2026.130593).

[4] M. D. Acosta, J. Becerra Guerrero, and G. López-Pérez, *Stability results of diameter two properties*, J. Convex Anal. 22 (2015), 1–17.

[5] J. Langemets and S. Saealle, *Small diameter properties in direct sums and Bochner spaces*, [arXiv:2612.30669v1](https://arxiv.org/abs/2612.30669v1), §4, Theorem 4.6(1).

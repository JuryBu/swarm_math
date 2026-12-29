# A Dimension-Eight Reversal for Reciprocal and Skew-Reciprocal Integral Matrices

## Abstract

Without a positivity or irreducibility assumption, skew-reciprocity need not decrease the least nonunit spectral radius in $\mathrm{GL}_{2g}(\mathbb{Z})$. We resolve Question 1.3 of Livio Liechti (*New York Journal of Mathematics* 30 (2024), 307–322; `arXiv:2306.17628v2`, Question 3) in the negative: the first reversal occurs in dimension eight ($g=4$), where
$$R_4 = H(X^8 - X^5 + X^4 - X^3 + 1) < \frac{117}{100} < \varphi^{1/3} = S_4,$$
and the four skew-reciprocal extremizers are the reducible polynomials $(X^6 \pm X^3 - 1)(X^2 \pm 1)$ (with independent signs). Using a fully exact integer rational-disk certificate via Newton power-sum bounds, Schur–Cohn reduction, and cyclotomic factor removal, we determine the exact minima $R_g, S_g$ and complete extremizer sets for every even dimension $2g \le 12$ ($1 \le g \le 6$), showing that the comparison reverses back to $S_g < R_g$ in dimensions ten and twelve. For all odd half-dimensions $g$, we prove the exact sector reduction
$$S_g = \min\{\varphi^{1/g},\, R_{\lfloor g/2\rfloor}^{1/2}\}, \qquad S_g < R_g \iff R_g^g > \varphi,$$
together with complete rigidity of the non-even extremizers $X^{2g} \pm X^g - 1$. Finally, setting $C = \inf_{g\ge 1} R_g^g$, we prove that both normalized sequences converge unconditionally across all $g$ (not merely along multiplicative subsequences): $\lim_{g\to\infty} R_g^g = C$ and $\lim_{g\to\infty} S_g^g = \min\{C, \varphi\}$.

---

## 1. Problem Statement and Prior Context

Let $g \ge 1$ and $d = 2g$. For $A \in \mathrm{GL}_d(\mathbb{Z})$, write its characteristic polynomial as $P(X) = \sum_{j=0}^d c_j X^{d-j} \in \mathbb{Z}[X]$ with $c_0 = 1$ and $c_d = \delta = \pm 1$, and denote the house (maximal root modulus / spectral radius) by $H(P) = \max\{|z| : P(z) = 0\}$.

Following Liechti [1, Section 1, p. 307] (`arXiv:2306.17628v2`, p. 1), the eigenvalue multiset of $A$ (counted with algebraic multiplicity) is:
- **reciprocal** ($\epsilon = +1$) if it is invariant under $z \mapsto 1/z$;
- **skew-reciprocal** ($\epsilon = -1$) if it is invariant under $z \mapsto -1/z$.

Define $R_g$ and $S_g$ to be the least spectral radii strictly greater than $1$ attained by reciprocal and skew-reciprocal matrices in $\mathrm{GL}_{2g}(\mathbb{Z})$, respectively, with **no** hypothesis of primitivity, nonnegativity, irreducibility, positive real dominant root, or prescribed determinant sign. Put $\varphi = (1+\sqrt{5})/2$.

**Question 1.3 of [1] (Question 3 of `arXiv:2306.17628v2`).** *Let $g \ge 1$. Do the skew-reciprocal matrices $A \in \mathrm{GL}_{2g}(\mathbb{Z})$ realize a smaller spectral radius $> 1$ than the reciprocal ones?*

**Main Results.**

**Theorem 1 (Exact Low-Dimensional Classification and Dimension-Eight Reversal).** *For $1 \le g \le 6$, one has $S_g < R_g$ for $g \in \{1, 2, 3, 5, 6\}$, whereas at $g = 4$ (dimension eight),*
$$R_4 = H(X^8 - X^5 + X^4 - X^3 + 1) < \frac{117}{100} < \varphi^{1/3} = S_4.$$
*In particular, the universal inequality $S_g < R_g$ in [1, Question 1.3] is false. The exact rational isolating intervals and complete extremizer sets for all twelve pairs $(g, \epsilon) \in \{1,\dots,6\} \times \{+1,-1\}$ are given in Table 1.*

**Theorem 2 (Odd Half-Dimension Reduction, Rigidity, and Normalized Limits).** *Adopt the empty-sector convention $R_0 = +\infty$.*
1. *For every $g \ge 1$, the even-sector minimum above $1$ is $E_g = R_{\lfloor g/2\rfloor}^{1/2}$ (with $E_1 = +\infty$), and $S_g \ge \min\{\varphi^{1/g},\, E_g\}$.*
2. *For every odd $g \ge 1$,*
   $$S_g = \min\{\varphi^{1/g},\, R_{\lfloor g/2\rfloor}^{1/2}\}, \qquad S_g < R_g \iff R_g^g > \varphi.$$
   *Moreover, within the non-even skew-reciprocal sector at odd $g$, the minimum $\varphi^{1/g}$ is attained uniquely by the two irreducible trinomials $X^{2g} - X^g - 1$ and $X^{2g} + X^g - 1$.*
3. *Let $C = \inf_{g \ge 1} R_g^g$. Then*
   $$\lim_{g \to \infty} R_g^g = C, \qquad \lim_{g \to \infty} S_g^g = \min\{C, \varphi\}.$$
   *Consequently, if $C > \varphi$ then $S_g < R_g$ holds for all sufficiently large $g$; if $C < \varphi$ then $S_g = E_g \ge R_g$ holds for all sufficiently large $g$ (realized eventually by even polynomials). No numerical value of $C$ or unconditional eventual ordering is asserted, and the negative resolution at $g = 4$ does not resolve the power-of-two asymptotic question connected to Schinzel–Zassenhaus in [1, 2].*

**Scope and Relation to Prior Literature.**
- *Ordinary reciprocal algebraic integers.* Tables of irreducible reciprocal algebraic integers of small house appear in Boyd [3, Table 2, p. 245] (which contains up to $X \mapsto -X$ the six reciprocal representatives in Table 1) and Stankov [4, Table 1, p. 7]. Boyd [3, §4, pp. 246–248] already employed Newton's identities on the first half of the coefficients with power-sum pruning up to $3d$, using numerical QR root-finding at the final stage and restricting to minimal polynomials of irreducible algebraic integers. Liechti–Strenner [5, Cor. 5.3, §5.2] also used Newton trace enumeration under the hypothesis of a positive real dominant root $\lambda$. By contrast, our certificate operates over the **entire** unrestricted classes in $\mathrm{GL}_{2g}(\mathbb{Z})$ (both $\delta = \pm 1$, reducible polynomials, and arbitrary complex dominant roots) via signed power-sum bounds and purely exact integer Schur–Cohn disk tests with zero floating-point arithmetic.
- *Orientation-reversing surface stretch factors.* Dehornoy, Lanneau, Liechti, and Perroud [6] (`arXiv:2610.19828v1`, Oct. 2026) determine minimal orientation-reversing pseudo-Anosov stretch factors for closed surfaces of genus $2, 3, 4$. In their Perron/homological candidate tables, [6, Prop. 14 / Table 3] already lists the two quartic skew-reciprocal representatives (`Q5`, `Q6`), and [6, §5 / Table 5, p. 14] lists two of the four octic skew-reciprocal extremizers, $(X^2 - 1)(X^6 \mp X^3 - 1)$ (`Q4`, `Q9`, determinant $\delta = +1$), with approximate house values. However, those topological candidate lists do not constitute an unrestricted $\mathrm{GL}_{2g}(\mathbb{Z})$ certificate: they exclude the $\delta = -1$ factors $(X^2 + 1)(X^6 \pm X^3 - 1)$ and use strict Perron/homological filters. Indeed, even within $\delta = +1$ alone, the non-cyclotomic skew-reciprocal octic polynomial
  $$Q_{\mathrm{omitted}}(X) = X^8 + X^7 - X^5 + X^4 + X^3 - X + 1$$
  is absent from Table 5 of [6] despite having exact house in $(77578, 77579)/65536 < 6/5$ (strictly below the genus-4 topological bound of [6], and strictly above $S_4$). What is established here is the global unrestricted $\mathrm{GL}_{2g}(\mathbb{Z})$ minimality across both determinant signs, full extremizer completeness, the dimension-eight reversal against $R_4$, and the general odd-half-dimension and limiting theorems.

---

## 2. Polynomial Symmetry, Odd-Trace Obstruction, and Proof of Theorem 2

### 2.1. Exact Symmetry, Realizability, and Existence

Write $d = 2g$ and $P(X) = \sum_{j=0}^d c_j X^{d-j} \in \mathbb{Z}[X]$ with $c_0 = 1$. The root multiset of $P$ is invariant under $z \mapsto \epsilon/z$ ($\epsilon \in \{+1, -1\}$) if and only if $P$ has no zero root and
$$P(X) = \delta X^d P(\epsilon / X), \qquad \delta = c_d = P(0) \in \{+1, -1\}.$$
Comparing coefficients gives
$$c_{d-j} = \delta \epsilon^j c_j \qquad (0 \le j \le d),$$
in particular $(1 - \delta \epsilon^g) c_g = 0$ at the middle index $j = g$. Every such monic integral polynomial is the characteristic polynomial of its integral companion matrix, whose determinant is $(-1)^d \delta = \delta = \pm 1$, hence lies in $\mathrm{GL}_{2g}(\mathbb{Z})$.

For any finite upper bound $M \ge 1$, the inequalities $|c_j| \le \binom{d}{j} M^j$ force only finitely many candidate polynomials with $H(P) \le M$. Moreover, both classes are nonempty above $1$: multiplying $X^2 - 3X + 1$ ($\epsilon = +1$) or $X^2 - X - 1$ ($\epsilon = -1$) by $(X^2 + 1)^{g-1}$ preserves both symmetry classes and the house $> 1$. Thus the minima $R_g$ and $S_g$ exist and are attained.

*(Determinant-flip note for skew-reciprocity.)* If $\epsilon = -1$ and $\delta \ne (-1)^g$, evaluating $P(X) = \delta X^{2g} P(-1/X)$ at $X = i$ yields $P(i) = \delta (-1)^g P(i) = -P(i)$, so $X^2 + 1 \mid P(X)$. Replacing one factor $X^2 + 1$ by $X^2 - 1$ preserves skew-reciprocity and $H(P)$ while flipping $\delta$. Keeping both signs $\delta = \pm 1$ is nonetheless essential for complete extremizer classification (e.g., at $g = 4$, two extremizers have $\delta = +1$ and two have $\delta = -1$).

### 2.2. Signed Power-Sum Bound

Let $s_k = \sum_{z} z^k$ denote the $k$-th power sum of the roots of $P$ counted with multiplicity. Since $P \in \mathbb{R}[X]$, the multiset of roots is invariant under complex conjugation $z \mapsto \bar{z}$, hence under the involution $T(z) = \epsilon / \bar{z}$. For $z = r e^{i\theta}$, we have $T(z) = \epsilon r^{-1} e^{i\theta}$, and $H^{-1} \le r \le H$ where $H = H(P) \ge 1$. Averaging the real part of $s_k$ over the identity permutation and $T$ gives
$$s_k = \frac{1}{2} \sum_{z} \operatorname{Re}\bigl(z^k + T(z)^k\bigr) = \frac{1}{2} \sum_{z} \bigl(r^k + \epsilon^k r^{-k}\bigr) \cos(k\theta).$$
Notice that $T$ pairs roots via the multiset permutation without requiring distinct indices (in particular, when $\epsilon = -1$ and $z = i$, $T(i) = -i$ and $\operatorname{Re}(i^k + (-i)^k) = 0$ for odd $k$, matching $r^k - r^{-k} = 0$ at $r = 1$). On $[H^{-1}, H]$, the quantity $|r^k + \epsilon^k r^{-k}|$ is maximized at the endpoints $r \in \{H, H^{-1}\}$, where it equals $H^k + \epsilon^k H^{-k} \ge 0$. Hence, for every integer $k \ge 1$,
$$|s_k| \le \frac{d}{2} \bigl(H^k + \epsilon^k H^{-k}\bigr) = g \bigl(H^k + \epsilon^k H^{-k}\bigr). \tag{1}$$

### 2.3. Non-Even Skew-Reciprocal Sector and Rigidity

Suppose $P$ is skew-reciprocal ($\epsilon = -1$) and is **not** an even polynomial (i.e., $P$ has at least one nonzero odd-index coefficient $c_{2m+1}$). By the symmetry $c_{d-j} = \delta (-1)^j c_j$, the indices $j$ and $d - j$ have the same parity and vanish simultaneously; hence the smallest odd index $k$ with $c_k \ne 0$ satisfies $1 \le k \le g$.

For every odd $j < k$, Newton's identity reads
$$s_j + \sum_{i=1}^{j-1} c_i s_{j-i} + j c_j = 0.$$
In each term $c_i s_{j-i}$ with $1 \le i \le j-1$, either $i$ is odd (so $c_i = 0$ by minimality of $k$) or $j - i$ is odd and strictly smaller than $j$ (so $s_{j-i} = 0$ by induction). Hence $s_j = 0$ for all odd $j < k$, and at $j = k$ the same parity argument gives
$$s_k = -k c_k, \qquad \text{so } |s_k| = k |c_k| \ge k.$$
Write $h = \log H$. Clearly $h > 0$ (if $h = 0$ then (1) gives $s_k = 0$, contradiction). Applying (1) with $\epsilon = -1$ and $k$ odd yields
$$k \le |s_k| \le 2g \sinh(kh) \implies \frac{\sinh(kh)}{kh} \ge \frac{1}{2gh}.$$
Since $f(t) = \sinh(t)/t$ is strictly increasing on $(0, \infty)$ (as $\frac{d}{dt}(t\cosh t - \sinh t) = t\sinh t > 0$), $k \le g$ implies
$$2 \sinh(gh) = H^g - H^{-g} \ge 1 \implies H^g \ge \varphi = \frac{1+\sqrt{5}}{2}, \tag{2}$$
with **strict** inequality whenever $k < g$. For even $g$, any odd $k \le g$ actually satisfies $k \le g - 1$, strengthening (2) on the non-even sector to $h \ge \operatorname{arsinh}\bigl((g-1)/(2g)\bigr)/(g-1)$.

**Rigidity for odd $g$.** When $g$ is odd, the lower bound $H = \varphi^{1/g}$ is attained by $X^{2g} \pm X^g - 1$. Suppose conversely that a non-even skew-reciprocal polynomial $P$ of degree $2g$ ($g$ odd) satisfies $H(P) = \varphi^{1/g}$. Equality in (2) forces $k = g$, $|c_g| = 1$, and equality in every term of the averaging estimate leading to (1): every root $z = r e^{i\theta}$ must satisfy $r \in \{H, H^{-1}\}$ and $|\cos(g\theta)| = 1$, with $\cos(g\theta) = \eta \in \{+1,-1\}$ on all outer-circle roots ($r = H$) and $\cos(g\theta) = -\eta$ on all inner-circle roots ($r = H^{-1}$), for a single common sign $\eta$. Thus every root $z$ satisfies $z^g \in \{\eta\varphi,\, -\eta\varphi^{-1}\}$, i.e., $z$ is a root of the monic polynomial $T_\eta(X) = X^{2g} - \eta X^g - 1$.

We prove $T_\eta(X)$ is irreducible over $\mathbb{Q}$ for every odd $g \ge 1$. Since $T_{-1}(X) = T_{+1}(-X)$ for odd $g$, it suffices to treat $T_{+1}$. Let $\beta = \varphi^{1/g} > 0$, $K = \mathbb{Q}(\sqrt{5}) \subset \mathbb{Q}(\beta)$, and $m = [K(\beta) : K] \le g$. Because $\beta$ is a root of $X^{2g} - X^g - 1$, $\beta$ is an algebraic unit; hence its relative norm $u = N_{K(\beta)/K}(\beta)$ is a unit of $\mathcal{O}_K$ satisfying $u^g = \varphi^m$ (up to sign, and since $g$ is odd and $u$ is real with $u^g = \varphi^m > 0$ under the standard real embedding $\sqrt{5} > 0$, we have $u > 0$). Every positive unit of $\mathcal{O}_K$ is an integer power of $\varphi$: indeed, if $v \in \mathcal{O}_K^\times$ satisfied $1 < v < \varphi$, its trace $v + v^{-1}$ (if $N_{K/\mathbb{Q}}(v) = +1$) would lie strictly in $(2, 3)$, while $v - v^{-1}$ (if $N_{K/\mathbb{Q}}(v) = -1$) would lie strictly in $(0, 1)$, contradicting integrality of the trace; dividing any positive unit by the appropriate integer power of $\varphi$ yields $1$. Thus $u = \varphi^a$ for some $a \in \mathbb{Z}$, giving $ga = m$. Since $1 \le m \le g$, we deduce $m = g$, so $[\mathbb{Q}(\beta):\mathbb{Q}] = [K:\mathbb{Q}]\cdot m = 2g$. Therefore $T_\eta$ is irreducible and separable over $\mathbb{Q}$. Since every root of $P$ is a root of $T_\eta$ and $\deg P = \deg T_\eta = 2g$, we conclude $P = T_\eta$.

### 2.4. Even Skew-Reciprocal Sector and Proof of Theorem 2(1)–(2)

Suppose $P$ is an even skew-reciprocal polynomial of degree $2g$, so $P(X) = Q(X^2)$ for a monic integral polynomial $Q$ of degree $g$ with $Q(0) = \pm 1$. Because $(-1/z)^2 = 1/z^2$, the root multiset of $P$ is invariant under $z \mapsto -1/z$ if and only if the root multiset of $Q$ is invariant under $w \mapsto 1/w$ (pairing square roots $\pm\sqrt{w}$ with matching multiplicities), and $H(P) = H(Q)^{1/2}$. Moreover, any even polynomial satisfies $P(-z) = P(z)$, so invariance under $z \mapsto -1/z$ automatically implies invariance under $z \mapsto 1/z$; thus every even skew-reciprocal polynomial is also ordinary reciprocal.

- If $g = 1$, then $\deg Q = 1$, so $Q(X) = X \pm 1$ and $H(P) = 1$; the even sector with $H(P) > 1$ is empty, matching $E_1 = R_0^{1/2} = +\infty$.
- If $g = 2m$ ($m \ge 1$), then $Q$ ranges precisely over all degree-$2m$ reciprocal integral polynomials, giving $E_{2m} = R_m^{1/2}$.
- If $g = 2m + 1$ ($m \ge 1$), any degree-$(2m+1)$ reciprocal polynomial $Q$ must have an odd total multiplicity at the fixed points $\{+1, -1\}$ of $w \mapsto 1/w$; removing one factor $(X - 1)$ or $(X + 1)$ yields a degree-$2m$ reciprocal polynomial with the same house, and conversely multiplying any degree-$2m$ reciprocal polynomial by $(X \pm 1)$ gives a degree-$(2m+1)$ reciprocal polynomial with the same house. Hence $E_{2m+1} = R_m^{1/2}$ as well.

Combining the two sectors yields $S_g \ge \min\{\varphi^{1/g},\, E_g\}$ for all $g \ge 1$, with equality for every odd $g$ because $\varphi^{1/g}$ is attained in the non-even sector. Furthermore, since every even skew-reciprocal polynomial is reciprocal, $R_g \le E_g$. For odd $g$:
- if $R_g^g > \varphi$, then $S_g \le \varphi^{1/g} < R_g$;
- if $R_g^g \le \varphi$, then both $\varphi^{1/g} \ge R_g$ and $E_g \ge R_g$, so $S_g = \min\{\varphi^{1/g}, E_g\} \ge R_g$.
This proves Theorem 2(1)–(2).

### 2.5. Full-Sequence Normalized Limits: Proof of Theorem 2(3)

Let $C = \inf_{m \ge 1} R_m^m \ge 1$. Fix any $m \ge 1$ and an extremizer $P_m$ attaining $R_m$. For every $g \ge m$, write $g = qm + r$ with integers $q \ge 1$ and $0 \le r < m$. The polynomial
$$P_{m,g}(X) = P_m(X^q)\,(X^2 + 1)^r$$
is monic of degree $2g$ with constant term $\pm 1$, is reciprocal, and satisfies $H(P_{m,g}) = R_m^{1/q} > 1$. Therefore
$$C \le R_g^g \le \bigl(R_m^{1/q}\bigr)^g = \bigl(R_m^m\bigr)^{g/(qm)}.$$
Holding $m$ fixed and letting $g \to \infty$, we have $g/(qm) = 1 + r/(qm) \to 1$, so $\limsup_{g\to\infty} R_g^g \le R_m^m$. Taking the infimum over all $m \ge 1$ gives $\lim_{g\to\infty} R_g^g = C$.

Now analyze $S_g^g$ for $g \ge 2$ (noting $E_1 = +\infty$ is excluded for $g \ge 2$, where $m = \lfloor g/2\rfloor \ge 1$). For every $g \ge 2$, since $C \ge 1$ and $g/(2m) \ge 1$,
$$E_g^g = R_m^{g/2} = \bigl(R_m^m\bigr)^{g/(2m)} \ge C^{g/(2m)} \ge C, \qquad \text{and} \qquad \lim_{g\to\infty} E_g^g = \lim_{g\to\infty} \bigl(R_m^m\bigr)^{g/(2m)} = C$$
because $R_m^m \to C$ and $g/(2m) \to 1$. Hence:
1. *Lower bound:* By Theorem 2(1), $S_g^g \ge \min\{\varphi,\, E_g^g\} \ge \min\{\varphi,\, C\}$ for all $g \ge 1$, so $\liminf_{g\to\infty} S_g^g \ge \min\{C, \varphi\}$.
2. *Upper bound by $C$:* Since $S_g \le E_g$, we have $\limsup_{g\to\infty} S_g^g \le \lim_{g\to\infty} E_g^g = C$.
3. *Upper bound by $\varphi$:* For odd $g$, the trinomial $X^{2g} - X^g - 1$ gives $S_g^g \le \varphi$. For even $g \ge 2$, padding the odd-$(g-1)$ trinomial by the skew-reciprocal cyclotomic factor $X^2 + 1$ gives $(X^{2(g-1)} - X^{g-1} - 1)(X^2 + 1)$ of degree $2g$ and house $\varphi^{1/(g-1)}$, hence
   $$S_g^g \le \varphi^{g/(g-1)} \xrightarrow{g\to\infty} \varphi.$$
   Thus $\limsup_{g\to\infty} S_g^g \le \varphi$.

Combining (1)–(3) establishes $\lim_{g\to\infty} S_g^g = \min\{C, \varphi\}$. Finally, if $C > \varphi$ then $\lim S_g^g = \varphi < C = \lim R_g^g$, so $S_g < R_g$ eventually; if $C < \varphi$ then eventually $E_g^g < \varphi$, which rules out the non-even sector by (2) and forces $S_g = E_g \ge R_g$ for all sufficiently large $g$. This completes the proof of Theorem 2. *(The quadratic-substitution dichotomy $P(X) = Q(X^2)$ connects to [2, Lemmas 6 and 8]; here (1) works directly from the first odd coefficient without invoking Mahler measure.)* $\square$

---

## 3. Exact Rational-Disk Finite Certificate (Proof of Theorem 1)

Fix a denominator $D = 65536$. For each of the twelve pairs $(g, \epsilon) \in \{1,\dots,6\} \times \{+1, -1\}$, we certify an integer $h$ such that the exact minimum lies strictly inside the rational interval $((h-1)/D,\, h/D)$ and simultaneously enumerate **every** polynomial in the class with $1 < H(P) < h/D$.

### 3.1. Exact Integer Procedure

Set $d = 2g$, $U = h/D$, and exact integer upper bounds
$$B_j = \bigl\lfloor g (U^j + \epsilon^j U^{-j}) \bigr\rfloor \qquad (1 \le j \le 3d).$$
Since $R \mapsto R^j + \epsilon^j R^{-j}$ is nondecreasing on $R \ge 1$ for all $j \ge 1$ and $\epsilon = \pm 1$, any target polynomial with $H(P) \le U$ must satisfy $|s_j| \le B_j$ for all $j \ge 1$ by (1).

1. **Newton prefix enumeration ($1 \le k \le g$).** Start with $c_0 = 1$. At depth $k$, let $L = \sum_{i=1}^{k-1} c_i s_{k-i}$. Since $s_k = -L - k c_k$, the bound $|s_k| \le B_k$ restricts $c_k$ to the exact integer interval
   $$\left\lceil \frac{-B_k - L}{k} \right\rceil \le c_k \le \left\lfloor \frac{B_k - L}{k} \right\rfloor.$$
   Set $s_k = -L - k c_k$ on each branch.
2. **Dual-determinant completion and $3d$-trace sieve.** For each $\delta \in \{+1, -1\}$ compatible with $(1 - \delta \epsilon^g) c_g = 0$, complete $c_{d-j} = \delta \epsilon^j c_j$ ($0 \le j \le d$). Record this as the first count (`completed`). Compute $s_j$ for $g < j \le 3d$ via Newton's identities and discard the branch if $|s_j| > B_j$. (This step is purely an exact necessary sieve; completeness is preserved by (1).)
3. **Exact Schur–Cohn strict open-disk test.** To test whether every root of $P$ satisfies $|z| < a/b$ ($a, b \in \mathbb{Z}_{>0}$), form the scaled integer polynomial $F(X) = b^d P((a/b) X) = \sum_{i=0}^d v_i X^{d-i}$ with $v_i = c_i a^{d-i} b^i \in \mathbb{Z}$. While $\ell = \deg F > 0$, let $u = v_0 > 0$ and $t = v_\ell$:
   - if $|t| \ge u$, reject;
   - otherwise replace $F$ by $F_{\mathrm{new}}(X) = (u F(X) - t F^*(X)) / X$ of degree $\ell - 1$ (coefficients $w_i = u v_i - t v_{\ell-i}$ for $0 \le i < \ell$), dividing out $\gcd(|w_0|, \dots, |w_{\ell-1}|) > 0$.

   *Proof of exactness.* If all roots of $F$ lie in $\{|z| < 1\}$, the product of root moduli gives $|t|/u < 1$, and on $|z| = 1$ we have $|t F^*(z)| = |t| |F(z)| < u |F(z)|$ (with no boundary zeros), so Rouché's theorem shows $X F_{\mathrm{new}} = u F - t F^*$ has the same $\ell$ interior zeros as $F$, hence $F_{\mathrm{new}}$ has $\ell - 1$ interior zeros. Conversely, if $|t| < u$ and $F_{\mathrm{new}}$ is strictly unit-disk stable, then $F$ cannot vanish on $|z| = 1$ (any unit-circle zero of $F$ is also a zero of $F^*$, hence of $F_{\mathrm{new}}$), so Rouché's theorem yields $\ell$ interior zeros for $F$. Note that $u_{\mathrm{new}} = u^2 - t^2 > 0$ at every step, and strict inequality $|t| < u$ rejects repeated boundary zeros as well. Applying this at $(a, b) = (h, D)$ yields the second count (`in_disk`).
4. **Exact cyclotomic removal and Kronecker characterization.** A monic integral polynomial with $|c_d| = 1$ has $H(P) = 1$ if and only if every root is a root of unity (Kronecker's theorem), i.e., $P$ is a product of cyclotomic polynomials $\Phi_m$ with $\phi(m) \le d$. For every prime power $p^a$, $\phi(p^a)^2 / p^a = p^{a-2}(p-1)^2$, which equals $1/2$ for $p^a = 2$ and $\ge 1$ otherwise; multiplying over prime powers gives $2 \phi(m)^2 \ge m$ for all $m \ge 1$, so $\phi(m) \le d \implies m \le 2 d^2$ (for $d \le 12$, $m \le 288$). Since $j \mid m \implies \phi(j) \le \phi(m)$, building $\Phi_m = (X^m - 1) / \prod_{j\mid m, j<m} \Phi_j$ over $m \le 2d^2$ (omitting degrees $> d$) and dividing every $\Phi_m$ out of $P$ repeatedly until no remainder-zero division occurs reduces $P$ to a constant if and only if $H(P) = 1$. Retaining the non-constant survivors gives the third count (`noncyclotomic`).
5. **Exact strict lower bound.** Every surviving extremizer fails the Schur–Cohn test at $(a, b) = (h - 1, D)$, proving $H(P) \ge (h - 1)/D$. Equality $H(P) = (h - 1)/D$ is impossible: if $|z| = H(P)$ then $z$ and $\bar{z}$ are algebraic integers, so $H(P)^2 = z\bar{z}$ is an algebraic integer, whereas $((h-1)/D)^2 \notin \mathbb{Z}$ because $(h - 1)^2 \bmod D^2 \ne 0$ for every row of Table 1. Hence $(h - 1)/D < H(P) < h/D$.

### 3.2. Complete Table of Minima ($1 \le g \le 6$, $D = 65536$)

| $g$ | $\epsilon$ | $h$ | completed / in\_disk / noncyclotomic | Representative (high-to-low coefficients) |
|---:|:---:|---:|---:|---|
| 1 | $+1$ | 171576 | 8 / 8 / 2 | `1, -3, 1` |
| 1 | $-1$ | 106040 | 4 / 4 / 2 | `1, -1, -1` |
| 2 | $+1$ | 100875 | 54 / 26 / 2 | `1, -1, 3, -1, 1` |
| 2 | $-1$ | 86002 | 16 / 8 / 2 | `1, -1, -1, 1, 1` |
| 3 | $+1$ | 86617 | 508 / 80 / 2 | `1, -2, 2, -1, 2, -2, 1` |
| 3 | $-1$ | 76939 | 28 / 12 / 2 | `1, 0, 0, -1, 0, 0, -1` |
| **4** | **$+1$** | **76631** | **4076 / 226 / 2** | **`1, 0, 0, -1, 1, -1, 0, 0, 1`** |
| **4** | **$-1$** | **76939** | **404 / 28 / 4** | **`(X^6 ± X^3 - 1)(X^2 ± 1)`** (4 extremizers, independent signs) |
| 5 | $+1$ | 73775 | 41920 / 586 / 2 | `1, 0, 1, -1, 0, -1, 0, -1, 1, 0, 1` |
| 5 | $-1$ | 72157 | 244 / 40 / 2 | `1, 0, 0, 0, 0, -1, 0, 0, 0, 0, -1` |
| 6 | $+1$ | 72618 | 465486 / 1422 / 2 | `1, -1, 1, 0, -1, 1, -1, 1, -1, 0, 1, -1, 1` |
| 6 | $-1$ | 71751 | 6480 / 80 / 2 | `1, 0, 0, -1, 0, 0, -1, 0, 0, 1, 0, 0, 1` |

Except at $(g, \epsilon) = (4, -1)$, the complete set of polynomials with $1 < H(P) < h/D$ consists precisely of the displayed representative and its negation $P(-X)$ (cardinality $2$). At $(4, -1)$, the exact determinant split is:
- $\delta = +1$: `363` completed, `21` in\_disk, `2` noncyclotomic — namely $(X^6 \pm X^3 - 1)(X^2 - 1)$;
- $\delta = -1$: `41` completed, `7` in\_disk, `2` noncyclotomic — namely $(X^6 \pm X^3 - 1)(X^2 + 1)$.

All four have exact house $\varphi^{1/3} \in (76938, 76939)/65536$. Meanwhile, at $(4, +1)$ (determinant split $\delta = +1$: `3931 / 167 / 2`; $\delta = -1$: `145 / 59 / 0`), the two extremizers are $X^8 \mp X^5 + X^4 \mp X^3 + 1$ with house $R_4 \in (76630, 76631)/65536$. Exact cross-multiplication gives
$$76631 \cdot 100 = 7{,}663{,}100 < 7{,}667{,}712 = 117 \cdot 65536 < 7{,}693{,}800 = 76938 \cdot 100,$$
and directly $117^6 - 117^3 \cdot 100^3 - 100^6 = -36{,}448{,}798{,}231 < 0$ verifies $(117/100)^3 < \varphi$. Hence
$$R_4 < \frac{76631}{65536} < \frac{117}{100} < \frac{76938}{65536} < \varphi^{1/3} = S_4,$$
completing the proof of Theorem 1. $\square$

---

## References

1. L. Liechti, *On the minimal spectral radii of skew-reciprocal integer matrices*, New York Journal of Mathematics **30** (2024), 307–322 (`arXiv:2306.17628v2`).
2. L. Liechti, *On the arithmetic and the geometry of skew-reciprocal polynomials*, Proceedings of the American Mathematical Society **147** (2019), 4739–4747, `doi:10.1090/proc/14668`.
3. D. W. Boyd, *The maximal modulus of an algebraic integer*, Mathematics of Computation **45** (1985), 243–249, `doi:10.1090/S0025-5718-1985-0790657-8`.
4. D. Stankov, *On the integer polynomials with small house*, `arXiv:1806.06424` (2018).
5. L. Liechti and B. Strenner, *Minimal pseudo-Anosov stretch factors on nonorientable surfaces*, Algebraic & Geometric Topology **20** (2020), 451–485 (`arXiv:1806.00033`).
6. P. Dehornoy, E. Lanneau, L. Liechti, and Q. Perroud, *The orientation-reversing minimal stretch factor problem in small genus*, `arXiv:2610.19828v1` (2026).

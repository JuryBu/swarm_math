# Leading Coefficients and the Second Gap in Polynomial Volume Growth

## Abstract

For a zero-entropy automorphism $f$ of an integral normal projective variety $X$ of dimension $d$ over an arbitrary field, we prove Conjecture 1.9 (the Second Gap Principle) of Hu and Jiang (`arXiv:2604.21398v2`) in **every** dimension $d \ge 2$: the first-degree growth rate satisfies $\deg_1(f^n) \asymp n^{2d-4}$ if and only if the polynomial volume growth satisfies $\operatorname{plov}(f) = (d-1)^2 + 1$, and no value of $\operatorname{plov}(f)$ lies strictly between $(d-1)^2 + 1$ and $d^2$. The proof extracts successive leading coefficients of the full dynamical intersection polynomial, combining geometric lexicographic vanishing with the classical $\mathfrak{sl}_2$ center bound for translation invariants without assuming that truncated linear kernels vanish.

In dimension five we additionally rule out the sole remaining open value $\operatorname{plov}(f) = 15$ at first-degree exponent $k = 4$: the unique one-dimensional space of candidate leading forms violates the mixed Hodge index theorem on a four-point orbit slice (exhibiting signature $(2,2)$). This completes the classification of all possible values of $\operatorname{plov}(f)$ in dimension five, extending Artin–Van den Bergh ($d=2$), Lin–Oguiso–Zhang ($d=3$), and Hu–Jiang ($d=4$). The same mixed-index slice obstruction settles $k = 4$ in dimension seven by ruling out $\operatorname{plov}(f) = 21$. For general $(d, k)$ we establish a recursive necessary upper bound (strictly improving parity-adjusted bounds such as $(8,8): 40 \to 38$ and $(9,10): 53 \to 51$), while noting that the full fixed-$(d,k)$ spectrum remains open in general.

---

## 1. Statements and Geometric Inputs

Let $X$ be an integral normal projective variety of dimension $d$ over a field $K$, let $f \in \operatorname{Aut}_K(X)$ be a zero-entropy automorphism, and let $H$ be an ample Cartier divisor on $X$. Write $k$ for the first-degree growth exponent $(f^n)^* H \cdot H^{d-1} \asymp n^k$ ($k \in 2\mathbb{Z}_{\ge 0}$) and $v = \operatorname{plov}(f)$ for the polynomial growth exponent of $(\sum_{a=0}^{n-1} (f^a)^* H)^d$. We work with numerical Cartier divisor classes over $\mathbb{R}$, regardless of the characteristic of $K$.

**Theorem A (Resolution of [Hu–Jiang, Conjecture 1.9] in All Dimensions).** *For every $d \ge 2$ and every zero-entropy automorphism $f$ of an integral normal projective variety of dimension $d$ over any field $K$,*
\[
k = 2d - 4 \quad \Longleftrightarrow \quad v = (d - 1)^2 + 1.
\]
*Consequently, no value of $v$ lies strictly between $(d - 1)^2 + 1$ and $d^2$.*

**Theorem B (Complete Fivefold Spectrum and Sevenfold $k=4$ Slice).** *Over any field $K$:*
1. *In dimension $d = 5$, the exact sets of values attained by $v = \operatorname{plov}(f)$ as $X$ varies over all normal projective $5$-folds and $f \in \operatorname{Aut}_K(X)$ has first-degree exponent $k = 0, 2, 4, 6, 8$ respectively are*
   \[
   \{5\}, \qquad \{7, 9\}, \qquad \{11, 13\}, \qquad \{17\}, \qquad \{25\}.
   \]
2. *In dimension $d = 7$ at first-degree exponent $k = 4$, the exact set of values attained by $v$ is $\{13, 15, 17, 19\}$.*

In §§2–5 we work over an algebraically closed field (matching the standing setting of Hu–Jiang [2]); §6 explains the reduction from an arbitrary base field $K$ to its algebraic closure as well as direct realization over $K$. After replacing $f$ by a positive iterate $f^a$ (which preserves both $k$ and $v$), the pullback $f^*$ on $N^1(X)_{\mathbb{R}}$ is unipotent. Set $L = \log(f^*)$, $k = 2r$, and consider the dynamical intersection polynomial of [2, Definition 3.7]:
\[
P(x_1, \ldots, x_d) = \prod_{a=1}^d \exp(x_a L) H.
\]
Here the product is numerical intersection; the coefficient of $x^\lambda$ is $w_\lambda / \prod_{a=1}^d \lambda_a!$, where $w_\lambda = \prod_{a=1}^d L^{\lambda_a} H$. We use four established inputs from [1, 2, 3, 4]:

1. $P$ is symmetric of individual degree at most $2r$, takes strictly positive values on $\mathbb{Z}^d$, and is invariant under simultaneous translation $(x_1,\dots,x_d) \mapsto (x_1+c,\dots,x_d+c)$ for all $c \in \mathbb{R}$ (on integer shifts by pullback invariance of intersection numbers, hence identically as a polynomial).
2. $v = d + \deg P$ [2, Theorem 3.12], with strictly positive integral of the leading homogeneous term over $[0,1]^d$.
3. In descending lexicographic order on sorted exponent vectors, the largest exponent vector with nonzero coefficient in the **whole** polynomial $P$ (not necessarily in its top homogeneous part) has the form
   \[
   \kappa = \bigl((2r)^{t_r},\, (2r-2)^{t_{r-1}},\, \ldots,\, 2^{t_1},\, 0^{t_0}\bigr), \qquad t_i \ge 1, \quad \sum_{i=0}^r t_i = d,
   \]
   and its coefficient is strictly positive [2, Proposition 3.16] (exponents denote multiplicities).
4. $k \le 2d - 2$, $d + r(r+1) \le v \le (r+1)d$, $v \equiv d \pmod 2$, and $v = d^2 \iff k = 2d - 2$ [1, 2, 3]. Moreover, for every partition $\mu$ of $d$ with largest part $\mu_1 = r + 1$, the value $v = \sum \mu_i^2$ is realized over any base field $K$ by an integer unipotent Jordan block matrix acting on the $d$-fold product $E^d$ of an elliptic curve $E/K$ [2, Lemma 3.6; 4].

---

## 2. Two Polynomial Lemmas

On the space of polynomials in $m$ variables of individual degree at most $K$, define $D = \sum_{i=1}^m \partial_i$, $R = \sum_{i=1}^m (K x_i - x_i^2 \partial_i)$, and the Euler degree operator $E = \sum_{i=1}^m x_i \partial_i$. Direct computation on monomials gives $[D, R] = m K - 2E$. Equipping monomials $x^a$ with orthogonal squared norms $\prod_{i=1}^m \binom{K}{a_i}^{-1}$ makes $R = D^*$ (because $(a_i + 1) / \binom{K}{a_i} = (K - a_i) / \binom{K}{a_i + 1}$). Both operators and the inner product restrict to symmetric polynomials.

**Lemma 2.1 (Center Bound).** *If a nonzero homogeneous polynomial $V$ in $m$ variables of total degree $n$ and individual degree at most $K$ is translation invariant ($D V = 0$), then $2n \le m K$.*

**Proof.** From $D V = 0$ and $R = D^*$, we have $0 \le \|R V\|^2 = \langle [D, R] V, V \rangle = (m K - 2n) \|V\|^2$. Since $D$ lowers homogeneous degree by exactly $1$ on every term it does not annihilate, this bound applies separately to each homogeneous component of any translation-invariant polynomial. (This $\mathfrak{sl}_2$ commutator and its maximal-rank consequences are classical; see [1, Theorem 4.1; 6, 7].) $\square$

**Lemma 2.2 (Leading-Coefficient Extraction).** *Let $Q(x_1,\dots,x_m)$ be a symmetric, translation-invariant polynomial that is nonnegative on $\mathbb{Z}^m$, with lexicographically largest sorted exponent vector $\eta = (K, \eta')$ having positive coefficient and $K$ even. Then $C(x_2,\dots,x_m) := [x_1^K] Q$ is a nonzero, symmetric, translation-invariant polynomial in $m-1$ variables, nonnegative on $\mathbb{Z}^{m-1}$, with largest sorted exponent vector $\eta'$ and positive coefficient there.*

**Proof.** Fix $(x_2,\dots,x_m) \in \mathbb{Z}^{m-1}$ and let $x_1 \to +\infty$ through positive integers; dividing $Q(x_1,\dots,x_m) \ge 0$ by $x_1^K > 0$ yields $C(x_2,\dots,x_m) \ge 0$. Comparing the coefficient of $x_1^K$ in $Q(x_1+c, x_2+c, \dots, x_m+c) = Q(x_1, \dots, x_m)$ shows $C(x_2+c,\dots,x_m+c) = C(x_2,\dots,x_m)$, because shifting $x_1$ alters only lower powers of $x_1$. Symmetry in $x_2,\dots,x_m$ is inherited, and prefixing the maximal entry $K$ preserves descending lexicographic order on sorted tuples, preserving both the endpoint $\eta'$ and its positive coefficient. (This is a purely formal polynomial extraction and requires no lower-dimensional invariant subvariety.) $\square$

**Parity and width observation.** For *any* nonzero polynomial $Q$ nonnegative on $\mathbb{Z}^m$, its top homogeneous component $F$ is nonnegative on $\mathbb{R}^m$: along rational rays take large positive integer dilations landing on $\mathbb{Z}^m$ and invoke density. Consequently, every variable's individual degree in $F$ is even (specialize the remaining real variables where the leading coefficient is nonzero and inspect $\pm\infty$). In particular, if $F$ has individual degree strictly below an even integer $2r$, its individual degree is at most **$2r - 2$**, not merely $2r - 1$.

---

## 3. Proof of Theorem A (The Submaximal Exponent $k = 2d - 4$)

Assume $r = d - 2$ (so $k = 2d - 4$). Since $\kappa$ has $d = r + 2$ slots containing every even integer $0, 2, \dots, 2r$ at least once, precisely one even part $2j$ ($0 \le j \le r$) is repeated twice and all others occur once.

**Step 1: $j = 0$.** Suppose to the contrary that $j > 0$. Applying Lemma 2.2 successively to extract $2r, 2r-2, \dots, 2j+2$ (no extraction if $j = r$) produces a nonzero symmetric translation-invariant polynomial in $j + 2$ variables of individual width $2j$ containing the monomial $(2j, 2j, 2j-2, \dots, 2, 0)$ of total degree $j(j+1) + 2j$. By Lemma 2.1, every homogeneous component of width at most $2j$ in $j+2$ variables has total degree at most $j(j+2) = j(j+1) + j$, strictly smaller by $j$, a contradiction. Thus $j = 0$ and $\kappa = (2r, 2r-2, \dots, 2, 0, 0)$.

**Step 2: $\deg P = r(r+1)$.** We prove by induction on $s \ge 0$ that every symmetric translation-invariant polynomial $Q$ in $s + 2$ variables, nonnegative on $\mathbb{Z}^{s+2}$ with lexicographic endpoint $(2s, 2s-2, \dots, 2, 0, 0)$ (positive coefficient), has total degree $s(s+1)$. The base case $s = 0$ is a positive constant (degree $0$). For $s \ge 1$, the endpoint gives $\deg Q \ge s(s+1)$. Let $F$ be the top homogeneous component of $Q$, of degree $N = \deg Q$.
- If $F$ has individual degree strictly below $2s$, the width observation forces its individual degree to be at most $2s - 2$; Lemma 2.1 then yields $N \le (s-1)(s+2) = s(s+1) - 2$, contradicting $N \ge s(s+1)$.
- Otherwise $[x_1^{2s}] F \ne 0$ by symmetry. Because $[x_1^{2s}] F$ has degree $N - 2s$ while every lower homogeneous component of $Q$ contributes strictly smaller degree to $[x_1^{2s}] Q$, we have $\deg([x_1^{2s}] Q) = N - 2s$. By Lemma 2.2, $[x_1^{2s}] Q$ satisfies the induction hypothesis for $s - 1$, giving $N - 2s \le (s-1)s$ and hence $N \le s(s+1)$.

Thus $\deg P = (d-2)(d-1)$ and $v = d + (d-2)(d-1) = (d-1)^2 + 1$. Conversely, if $k \le 2d - 6$ then $v \le (k/2 + 1) d \le d(d-2) < (d-1)^2 + 1$, whereas $k = 2d - 2$ gives $v = d^2$. This proves Theorem A for all $d \ge 2$ (including $d = 2$, the constant case $k = 0, v = 2$). $\square$

*Remark on truncated incidence matrices.* This proof bypasses the nonzero below-center kernels of Hu–Jiang's weighted incidence matrix (for instance, [2, Table 2] exhibits nullity $13$ at $d = 8$, endpoint $(12,10,8,6,4,2,0,0)$, total degree $44$). Moreover, the weighted multiplicity entries cannot in general be scaled to unweighted covering indicators: at width and length $3$ between weights $4$ and $5$, rows $(013, 022, 112)$ and columns $(023, 122, 113)$ yield $\begin{pmatrix} 1 & 0 & 1 \\ 2 & 1 & 0 \\ 0 & 2 & 1 \end{pmatrix}$ whose $6$-cycle alternating products are $1$ and $4$. Our extraction argument does not claim those linear kernels vanish; it proves they cannot arise as top homogeneous components of lattice-nonnegative polynomials with endpoint $\kappa$.

---

## 4. Mixed Hodge-Index Slice Obstruction in Dimensions Five and Seven

**Lemma 4.1 (Orbit Slice Lemma).** *Let $F$ be the top homogeneous component of $P$, of degree $N$. For any integers $z_1,\dots,z_{d-2}$ and $u_1,\dots,u_s$, the symmetric $s \times s$ matrix*
\[
\bigl(F(z_1, \ldots, z_{d-2}, u_i, u_j)\bigr)_{1 \le i, j \le s}
\]
*has at most one positive eigenvalue.*

**Proof.** For any positive integer $T$, the pullbacks $A_a = (f^{T z_a})^* H$ ($1 \le a \le d-2$) and $B_i = (f^{T u_i})^* H$ ($1 \le i \le s$) are ample Cartier divisors (even when $z_a$ or $u_i$ is negative). By the mixed Hodge index theorem in arbitrary characteristic—equivalently, cutting down to a surface by general sufficiently divisible very ample representatives and applying the surface Hodge index theorem after normalization and surface resolution (cf. [1, proof of Lemma 2.10]), or applying the Lorentzian volume-polynomial signature theorem of Brändén–Huh [9, Theorem 4.6] to the $(d-2)$-fold partial derivative of the volume polynomial—the intersection pairing $(D_1, D_2) \mapsto A_1 \cdots A_{d-2} \cdot D_1 \cdot D_2$ has positive inertia index at most $1$ on $N^1(X)_{\mathbb{R}}$, hence also on any finite list of test vectors $B_1,\dots,B_s$ (whether linearly independent or not). Dividing the Gram matrix $\bigl(P(T z_1, \dots, T z_{d-2}, T u_i, T u_j)\bigr)_{i,j}$ by $T^N > 0$ and letting $T \to \infty$ converges entrywise to $\bigl(F(z_1,\dots,z_{d-2},u_i,u_j)\bigr)_{i,j}$. Since the second largest eigenvalue is continuous on symmetric matrices, the closed condition $\lambda_2 \le 0$ passes to the limit. $\square$

**Proof of Theorem B(1) ($d = 5$).** Suppose $(d, r) = (5, 2)$ ($k = 4$) and $v = 15$, so $F$ is a nonzero symmetric translation-invariant homogeneous polynomial of total degree $N = 10$ and individual width at most $4$. The spaces of symmetric polynomials in $5$ variables of individual degree $\le 4$ have dimensions $12$ in degree $10$ and $11$ in degree $9$ (coefficients of $q^{10}, q^9$ in $\prod_{i=1}^5 (1-q^{4+i})/(1-q^i)$). In degree $9$, the $\mathfrak{sl}_2$ identity $\|R V\|^2 - \|D V\|^2 = (20 - 18)\|V\|^2 = 2\|V\|^2$ shows $R$ is injective, hence $D = R^*$ is surjective onto degree $9$. Thus the translation-invariant kernel in degree $10$ is **one-dimensional**. (Classically, this space is the $1$-dimensional $\mathrm{SL}_2$-invariant space $\operatorname{Sym}^5(\operatorname{Sym}^4)^{\mathrm{SL}_2}$ spanned by $I \cdot J$, where $I$ and $J$ are the degree-$2$ and degree-$3$ fundamental invariants of binary quartics; see Bhargava–Shankar [10, §2].) Explicitly, it is spanned by the nonnegative sum-of-squares form
\[
G(x_1,\dots,x_5) = \sum_{\substack{I \subset \{1,\dots,5\} \\ |I| = 2}} \prod_{\substack{i < j \\ i, j \in I}} (x_i - x_j)^4 \prod_{\substack{i < j \\ i, j \notin I}} (x_i - x_j)^2,
\]
which is strictly positive whenever all five coordinates are distinct. Since $F \ge 0$ and $F \ne 0$, we have $F = c G$ for a strictly positive scalar $c > 0$.

Now fix $(z_1, z_2, z_3) = (-1, 0, 1)$ and test nodes $u = (-2, -1, 0, 1)$. Direct exact evaluation of $G$ gives
\[
M_5 = \begin{pmatrix}
1872 & 208 & 208 & 1872 \\
208 & 0 & 16 & 256 \\
208 & 16 & 0 & 16 \\
1872 & 256 & 16 & 0
\end{pmatrix}.
\]
Its leading principal minors are $(1,\; 1872,\; -43264,\; 905216,\; 245366784)$, yielding exact $L D L^\top$ diagonal pivots $(1872,\; -208/9,\; -272/13,\; +4608/17)$ with signature **$(2, 2)$** (two strictly positive eigenvalues). Since $c > 0$, $c M_5$ also has two positive eigenvalues, contradicting Lemma 4.1. (Note that plain nonnegativity of $F$ cannot detect this obstruction, as $G$ is already a sum of squares.)

For $k = 4$, general bounds ($11 \le v \le 15$) and parity ($v$ odd) leave $\{11, 13, 15\}$; eliminating $15$ leaves $\{11, 13\}$, realized by partitions $(3,1,1)$ and $(3,2)$. For $k = 2$, bounds and parity give $\{7, 9\}$, realized by $(2,1,1,1)$ and $(2,2,1)$. For $k = 0, 6, 8$, Theorem A and [2, Theorem 1.1] give $\{5\}$, $\{17\}$, and $\{25\}$, realized by $(1^5)$, $(4,1)$, and $(5)$ respectively. This completes Theorem B(1). $\square$

**Proof of Theorem B(2) ($d = 7, k = 4$).** At $(d, r) = (7, 2)$, general bounds ($13 \le v \le 21$) and parity leave only $v = 21$ beyond the abelian values $\{13, 15, 17, 19\}$ (realized by $(3,1^4)$, $(3,2,1,1)$, $(3,2,2)$, $(3,3,1)$). At $v = 21$, $F$ has degree $N = 14$ and width $\le 4$. The symmetric dimensions in degrees $13$ and $14$ are $23$ and $24$, and the same adjoint identity makes the kernel one-dimensional (corresponding classically to $I^2 \cdot J \in \operatorname{Sym}^7(\operatorname{Sym}^4)^{\mathrm{SL}_2}$ [10, §2]), spanned by
\[
J_7(x_1,\dots,x_7) = \sum_{\substack{I \subset \{1,\dots,7\} \\ |I| = 2}} \prod_{\substack{i < j \\ i, j \in I}} (x_i - x_j)^4 \, G(x_{[7] \setminus I}),
\]
so $F = c J_7$ with $c > 0$. Fixing $(z_1,\dots,z_5) = (-1, -1, 0, 0, 1)$ and $u = (-2, -1, 0, 1)$ gives
\[
M_7 = \begin{pmatrix}
32448 & 2064 & 2064 & 32448 \\
2064 & 0 & 144 & 3072 \\
2064 & 144 & 0 & 192 \\
32448 & 3072 & 192 & 3072
\end{pmatrix},
\]
with leading principal minors $(1,\; 32448,\; -4260096,\; 554065920,\; 1424863789056)$ and exact $L D L^\top$ diagonal pivots $(32448,\; -22188/169,\; -240480/1849,\; +2147328/835)$, again of signature **$(2, 2)$**, contradicting Lemma 4.1. $\square$

---

## 5. Recursive Necessary Upper Bounds for General $(d, k)$

Define recursively a bound $b(t) \in 2\mathbb{Z}_{\ge 0} \cup \{\text{discarded}\}$ on tuples of positive multiplicities $t = (t_0, \dots, t_r)$ with $m = \sum_{i=0}^r t_i$ and endpoint degree $e(t) = 2 \sum_{i=0}^r i t_i$:
- For $r = 0$, set $b(t_0) = 0$.
- For $r \ge 1$, let $t' = (t_0, \dots, t_{r-1})$. If $t'$ is discarded, discard $t$. Otherwise compute
  \[
  U = \min\!\left(r m,\; \max\!\left\{2 r t_r + b(t'),\; \max_{0 \le h < t_r}\bigl(2 r h + (r - 1)(m - h)\bigr)\right\}\right),
  \]
  round $U$ down to an even integer, replace $U$ by $\min(U, 8)$ when $(m, r) = (5, 2)$ and by $\min(U, 12)$ when $(m, r) = (7, 2)$, and discard $t$ if the resulting integer is $< e(t)$; otherwise set $b(t)$ to that integer.

**Proposition 5.1.** *For any zero-entropy automorphism of a normal projective $d$-fold with $k = 2r$,*
\[
v \;\le\; d + \max_{\substack{t = (t_0,\dots,t_r) \in \mathbb{Z}_{\ge 1}^{r+1} \\ \sum t_i = d,\; t \text{ not discarded}}} b(t).
\]

**Proof.** Apply induction on $r$ to the full dynamical intersection polynomial $P$ and its successive full-polynomial extractions via Lemma 2.2. Let $h \in \{0, \dots, t_r\}$ be the maximum number of coordinates equal to $2r$ in any monomial of the top homogeneous component $F$ of $P$. If $h = t_r$, extracting $t_r$ copies of $2r$ yields a polynomial of top degree $N - 2r t_r$ with endpoint $t'$, bounded by $b(t')$. If $h < t_r$, extracting $h$ slots from $F$ leaves a nonzero, symmetric, translation-invariant, nonnegative homogeneous polynomial in $m - h$ variables of individual width strictly below $2r$, hence at most $2r - 2$ by the width observation, giving $N - 2rh \le (r-1)(m-h)$ by Lemma 2.1. Global center bound ($N \le rm$), evenness of $N$, and endpoint dominance ($N \ge e(t)$) justify the remaining steps. Crucially, the mixed Hodge-index slice property of Lemma 4.1 is also preserved under full-polynomial extraction: fix the remaining $d - 2 - \ell$ integer prefix coordinates and test nodes $u_1,\dots,u_s$, and send the $\ell$ extracted prefix variables sequentially to $+\infty$ through positive integers, dividing at each step by the corresponding leading positive power; every pre-limit matrix has at most one positive eigenvalue, and this closed condition survives sequential limits and a final simultaneous dilation $T \to \infty$ onto the top homogeneous form—requiring no lower-dimensional projective variety. Hence the $(5,2)$ and $(7,2)$ obstructions apply legitimately inside the recursion. $\square$

Evaluating Proposition 5.1 across all $\binom{d-1}{r}$ positive compositions yields strict improvements over the parity-adjusted Hu–Jiang bound $\lfloor (r+1)d \rfloor_{\equiv d \pmod 2}$, for instance:
- $(d, k) = (8, 8)$: $v \le 38$ (strictly improving $40$);
- $(d, k) = (9, 10)$: $v \le 51$ (strictly improving $53$).

*Saturation remarks and open boundary.* Achieving $N = rd$ (i.e., $v = (r+1)d$) requires $h \ge \lceil d/(r+1) \rceil$ in the recursion above (since $rd \le 2rh + (r-1)(d-h)$). This is **not** a general divisibility theorem: at $(d, k) = (8, 4)$, Proposition 5.1 still permits $v = 24$ (retaining $8$ of $21$ tuples) while the maximum abelian value is $22$, and whether $v = 24$ occurs on a non-abelian $8$-fold remains open. By contrast, among abelian varieties of dimension $d$ with first-degree exponent $k = 2r$, there **exists** a saturating automorphism ($v = (r+1)d$) if and only if $r + 1$ divides $d$, and a **given** abelian automorphism saturates if and only if every positive part of its associated Jordan partition $\mu$ equals $r + 1$ (since every part $a \le r + 1$ obeys $a^2 \le (r+1)a$ with equality iff $a = r + 1$; e.g., on an elliptic $6$-fold with $k = 4$, $r+1 = 3 \mid 6$, the partition $(3,2,1)$ yields $v = 14 < 18$ whereas $(3,3)$ achieves $v = 18$).

---

## 6. Arbitrary Base Fields and Structural Scope

**Reduction from an arbitrary field $K$ to $\overline{K}$.** Let $X$ be an integral normal projective variety over an arbitrary (possibly imperfect) field $K$ and $f \in \operatorname{Aut}_K(X)$. We compare only the two polarization-defined growth exponents $k$ and $v$ before and after base change to $\overline{K}$ (we do not claim that $N^1(X)_{\mathbb{R}}$ or the Jordan normal form is preserved under base change). Over $\overline{K}$, write the fundamental cycle $[X_{\overline{K}}] = \sum_i \ell_i [Z_i]$, where $Z_i$ are the reduced geometric irreducible components and $\ell_i \ge 1$ are the generic lengths. Intersection numbers of pulled-back Cartier divisors are invariant under field extension (via the multigraded Hilbert polynomial) and decompose linearly over $[X_{\overline{K}}]$. Let $\nu_i : Y_i \to Z_i$ be the finite birational normalizations; then $(\nu_i)_*[Y_i] = [Z_i]$, so pulled-back intersection numbers on $Y_i$ agree with those on $Z_i$ by the projection formula, and $\nu_i^*(H|_{Z_i})$ remains ample.

By [Stacks, Section 33.8], the absolute Galois group acts transitively on the geometric irreducible components of the integral $K$-variety $X$ (purely inseparable steps being universal homeomorphisms affecting only the multiplicities $\ell_i$). Choose $a \ge 1$ so that $g = f^a$ fixes every component $Z_i$; since $g$ is defined over $K$, it commutes with Galois conjugation and lifts canonically to each normalization $Y_i$. Because $H$ and $g$ are defined over $K$, the polarized intersection sequences on all $(Y_i, g|_{Y_i}, \nu_i^* H|_{Z_i})$ are Galois conjugate and therefore **identical term-by-term**, so the intersection sequence of $(X, g, H)$ equals a single constant positive multiple $\sum_i \ell_i$ of that of $(Y_1, g|_{Y_1}, \nu_1^* H|_{Z_1})$. Replacing $f$ by $g = f^a$ preserves $k$ (along times $an$) and $v$ (at times $an$, $\sum_{t=0}^{an-1} (f^t)^* H = \sum_{m=0}^{n-1} (g^m)^* H_a$ for the ample divisor $H_a = \sum_{j=0}^{a-1} (f^j)^* H$; any two ample divisors bound positive multiples of each other in the nef order, and intermediate times are sandwiched between consecutive multiples of $a$). Thus Theorems A, B and Proposition 5.1 hold over every base field $K$, while for the realization direction in Theorem B an integer unipotent Jordan block matrix acts directly on $E^d$ for any elliptic curve $E$ defined over $K$ itself (requiring no descent from $\overline{K}$).

**Compatibility with products, covers, and toric varieties.** On a product $X_1 \times X_2$ with sum polarization, the volume polynomial scales as a binomial product so $v$ adds while $k$ takes the maximum, corresponding to partition concatenation. Finite equivariant covers multiply intersection numbers by the cover degree, preserving $(k, v)$. Smooth equivariant birational modifications preserve $(k, v)$ over $\mathbb{C}$ [3, Lemma 2.9, Prop. 2.11]. On any projective toric variety, the nef cone is rational polyhedral with finitely many primitive extremal rays spanning $N^1(X)_{\mathbb{R}}$, so any automorphism acts with finite order numerically ($k = 0$).

---

## References

1. F. Hu and C. Jiang, *An upper bound for polynomial volume growth of automorphisms of zero entropy*, Peking Math. J. (2025), [doi:10.1007/s42543-025-00106-1](https://doi.org/10.1007/s42543-025-00106-1), [arXiv:2408.15804](https://arxiv.org/abs/2408.15804).
2. F. Hu and C. Jiang, *A lower bound for polynomial volume growth of automorphisms of zero entropy*, [arXiv:2604.21398v2](https://arxiv.org/abs/2604.21398v2) (2026).
3. H.-Y. Lin, K. Oguiso, and D.-Q. Zhang, *Polynomial log-volume growth and the GK-dimensions of twisted homogeneous coordinate rings*, J. Noncommut. Geom. **19** (2025), 451–493, [arXiv:2104.03423](https://arxiv.org/abs/2104.03423).
4. F. Hu, *Polynomial volume growth of quasi-unipotent automorphisms of abelian varieties*, Int. Math. Res. Not. IMRN (2024), 6374–6399, [doi:10.1093/imrn/rnad170](https://doi.org/10.1093/imrn/rnad170).
5. T.-C. Dinh, H.-Y. Lin, K. Oguiso, and D.-Q. Zhang, *Zero entropy automorphisms of compact Kähler manifolds and dynamical filtrations*, Geom. Funct. Anal. **32** (2022), 568–594, [arXiv:1810.04827](https://arxiv.org/abs/1810.04827).
6. R. P. Stanley, *Weyl groups, the hard Lefschetz theorem, and the Sperner property*, SIAM J. Algebraic Discrete Methods **1** (1980), 168–184, [doi:10.1137/0601021](https://doi.org/10.1137/0601021).
7. R. A. Proctor, *Representations of $\mathfrak{sl}(2,\mathbb{C})$ on posets and the Sperner property*, SIAM J. Algebraic Discrete Methods **3** (1982), 275–280, [doi:10.1137/0603026](https://doi.org/10.1137/0603026).
8. The Stacks Project Authors, *Stacks Project*, [Section 33.8: Geometrically irreducible schemes](https://stacks.math.columbia.edu/tag/0364).
9. P. Brändén and J. Huh, *Lorentzian polynomials*, Ann. of Math. **192** (2020), 821–891, [arXiv:1902.03719](https://arxiv.org/abs/1902.03719), Theorem 4.6.
10. M. Bhargava and A. Shankar, *Binary quartic forms having bounded invariants, and the boundedness of the average rank of elliptic curves*, Ann. of Math. **181** (2015), 191–242, [arXiv:1006.1002](https://arxiv.org/abs/1006.1002), §2.

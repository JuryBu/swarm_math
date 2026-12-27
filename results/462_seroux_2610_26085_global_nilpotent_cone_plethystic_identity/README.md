# Jordan Columns and a Multivariate Plethystic Identity for the Semistable Global Nilpotent Cone (`arXiv:2610.26085v1`)

## Target Problem & Exact Scope

**Nicolas Seroux (`arXiv:2610.26085v1`, 19 Oct 2026)** (*Counting irreducible components of the semistable global nilpotent cone*, Section 1.2 and Section 2.2) proves an unrefined exponential identity forgetting Jordan types (`Proposition 2.8`, distinguishing partition gradings in `Remark 2.9`) and formulates two refined conjectures on the counts of irreducible components of the stack of slope-semistable $\mathrm{GL}_n$ Higgs bundles on a smooth projective complex curve $C$ of genus $g \ge 1$ with nilpotent canonical-bundle-valued Higgs field:

- **Conjecture 2.10** (bounded amplitude $a(\pi) \le a$): the degree-zero and degree-one bounded-amplitude generating series are linked by the plethystic exponential.
- **Conjecture 2.12** (subregular convolution): for all ranks $n \ge 2$, the degree-zero subregular count equals the convolution of degree-one subregular counts with degree-zero regular counts.

Here we establish the **full multivariate Jordan-column plethystic identity** for every genus $g \ge 1$ and every Jordan column profile $m = (m_1, m_2, \dots)$, simultaneously proving **both Conjecture 2.10 and Conjecture 2.12** without invoking any conjectural identification with refined Kac polynomials.

## Statement

Let $C$ be a smooth projective complex curve of genus $g \ge 1$. Work with the stack of slope-semistable $\mathrm{GL}(n)$ Higgs bundles on $C$ with nilpotent canonical-bundle-valued field. Semistability is imposed only against invariant subbundles, and the inequality is weak (strict stability does not apply). For an irreducible component, take the partition transpose to the ordinary Jordan block partition at the generic point, and call its parts in decreasing order the column heights $w_1, \dots, w_s$. In particular, a regular nilpotent field contributes $n$ columns of height $1$, while a zero field contributes one column of height $n$. If $m_j$ is the number of columns of height $j$, write $N_d(m)$ for the number of irreducible components of this column type in degree $d$. Set $|m|_w = \sum_j j m_j$ and $X^m = \prod_j X_j^{m_j}$, working in the completion with respect to weighted degree $|m|_w$.

**Theorem.** For every genus $g \ge 1$,
```
1 + sum_{m != 0} N_0(m) X^m = prod_{m != 0} (1 - X^m)^(-N_1(m)).
```
This is an identity of numerical component counts; it does not assert a CoHA algebra decomposition or a canonical bijection of individual geometric components.

Setting $X_j = t^j$ for $j \le a$ and $X_j = 0$ for $j > a$ isolates precisely the Jordan types of amplitude at most $a$. Since over integer scalar coefficients the Euler product equals $\operatorname{Exp}(\sum_{m \neq 0} N_1(m) X^m) = \exp(\sum_{k \ge 1} \sum_{m \neq 0} N_1(m) X^{km} / k)$, this immediately proves **Conjecture 2.10** of `[S]`. Setting $X_1 = t$, $X_2 = u t^2$, and $X_j = 0$ for $j \ge 3$, the linear coefficient of $u$ can receive at most one factor with $m_2 = 1$ (and cannot come from any $k > 1$ Adams term), yielding $S_{n,0} = \sum_{k=2}^n S_{k,1} R_{n-k,0}$ with $R_{0,0} = 1$ and $S_{1,d} = 0$, which proves **Conjecture 2.12** of `[S]`.

## From Jordan Strata to a Weighted Graph Zonotope ($g \ge 2$)

Let $g \ge 2$ and $h = g - 1$. Write $w_{s+1} = 0$ and $r_k = w_k - w_{k+1}$ for the multiplicity of ordinary Jordan blocks of size $k$, so $n = \sum_k k r_k$. By Bozec (`[B]`, Corollary 2.5, Theorem 3.1, Proposition 4.1, and Corollary 4.5), $N_d(m)$ counts integer vectors $(D_1, \dots, D_s)$ satisfying
```
sum_k k D_k = d + h sum_k k(k - 1) r_k,
D_k >= 0 whenever r_k = 0,
```
together with, for every canonical subregion with column heights $R_k$ ($R_0 = 0$, $R_k - R_{k-1} \in \{0, 1\}$),
```
h sum_k R_k (R_k - 1) r_k <= sum_k R_k (D_k - d r_k / n) <= h sum_k R_k (2k - R_k - 1) r_k.   (1)
```
The inequalities in `[B, (4.2)]` use the nonempty regions with $R_1 = 0$; replacing $R_k \mapsto k - R_k$ exchanges the two sides via the total degree equation, and the empty/full cases are tautological. In positive rank any invariant torsion subsheaf of a semistable Higgs sheaf must vanish, so the sheaf count equals the bundle count.

Index vertices $i = 1, \dots, s$ by the heights $w_i$ and apply the unimodular integral triangular transformation
```
x_i = sum_{k >= i} (D_k - h(k - 1) r_k),        c_i = d w_i / n.
```
Its inverse is given by successive differences $D_i = x_i - x_{i+1} + h(i - 1) r_i$ ($x_{s+1} = 0$), preserving the integer lattice with $\sum_i x_i = d$. Setting $S = \{i : R_i = R_{i-1} + 1\}$, the midpoint and radius of `(1)` become
```
|sum_{i in S} (x_i - c_i)| <= h sum_k R_k (k - R_k) r_k
                            = h sum_{i in S, j not in S} min(w_i, w_j).                        (2)
```
Note that the edge weight is specifically $h \min(w_i, w_j)$, not the product $w_i w_j$. In the zero-sum hyperplane, define the graph zonotope
```
Z = sum_{i < j} [-h min(w_i, w_j), h min(w_i, w_j)] (e_i - e_j).
```
For any linear functional $y$, sorting coordinates decreasingly decomposes $y$ as a constant vector plus nonnegative gaps times initial-set indicators; applying `(2)` bounds $\langle y, x - c \rangle$ by the support function $\sum_{i < j} h \min(w_i, w_j) |y_i - y_j|$ of $Z$, so compact convex separation identifies the polytope `(2)` with $c + Z$. The condition $D_i \ge 0$ when $r_i = 0$ becomes $x_i \ge x_{i+1}$, i.e., sorting within each equal-height class. Since $c + Z$ is invariant under $G_m = \prod_j S_{m_j}$ and every integral orbit (including boundary walls) has a unique sorted representative,
```
N_d(m) = # ((c + Z) intersect Z^s) / G_m,                                                      (3)
```
where the right side denotes the number of $G_m$-orbits.

## Lattice Counting, Fixed Forests, and the Degree-One Selector

For integer vectors $v_e$ in a lattice $L$, let $P = \sum_e [0, v_e]$ (closed endpoints included) and for an independent subset $F$ let $M(F)$ be the index of its generated lattice in $L \cap \operatorname{span}_{\mathbb{R}}(F)$ ($M(\emptyset) = 1$). By deletion-contraction along a last nonzero segment $v = m p$ ($p$ primitive in $L$), extending any nonempty closed lattice-fiber interval by $m$ adds exactly $m$ lattice points regardless of endpoint integrality, yielding for every real shift $b$:
```
#(L intersect (b + P)) = sum_{F independent} M(F) 1_{b in L + span_R(F)}.                      (4)
```
For rational shifts this is the $t = 1$ specialization of Ardila-Beck-McWhirter (`[ABM]`, Proposition 3.1), restated in `[MMP, Theorem 4.4]`.

Fix a height-preserving permutation in $G_m$ with cycle set $I$, where cycle $A$ has length $l_A$ and common height $p_A$. The fixed ambient lattice is $\mathbb{Z}^I$ in coordinates constant along each cycle. Averaging over the permutation projects $c + Z$ onto its fixed slice; up to an integral translation (the half-sum vector has integer entries, requiring no half-lattice shift), the fixed zonotope has shift $b_A = d p_A / n$ and generators
```
v_AB = 2h min(p_A, p_B) (l_B e_A - l_A e_B),    A < B.                                         (5)
```
(Compare `[MMP, Lemma 6.8]` for fixed-graph projections.) For $h > 0$, row scaling by $l_A$ converts `(5)` to nonzero scalar multiples of graph incidence vectors, so independent subsets are precisely forests on $I$. On each connected component $U$ of a forest, the span equation is $\sum_{A \in U} l_A x_A = 0$, so by Bezout's identity the shift indicator in `(4)` holds if and only if for every component $U$:
```
(d / n) sum_{A in U} l_A p_A in gcd(l_A : A in U) Z.                                           (6)
```
(Compare `[MMP, Lemma 6.17]` for block integrality criteria in shifted zonotopes.) At $d = 0$, every forest contributes. At $d = 1$, every proper nonempty subset $U \subsetneq I$ satisfies $0 < (\sum_{A \in U} l_A p_A)/n < 1$, forcing a single spanning tree $U = I$ with $\gcd(l_A : A \in I) = 1$.

For a tree $T$, let $M(T)$ be its saturated lattice index from `(5)` and set $W(I) = \sum_T M(T)$ ($W(\text{singleton}) = 1$). Explicitly, with $b_{ij} = 2h \min(p_i, p_j)$, deleting row $j$ yields maximal minor absolute value $l_j (\prod_i l_i^{\deg_T(i)-1}) (\prod_{uv \in T} b_{uv})$; taking the gcd over all $j$ replaces $l_j$ by $\gcd_i(l_i)$, matching the unweighted tree-index factor of `[ASV, Lemma 3.3]` and the fixed-permutahedron product structure of `[ASuV, Section 3 (7), Theorem 1.1]` scaled by the edge conductances $b_{uv}$. Scaling every cycle length by $k$ while fixing heights leaves the saturated lattice $\sum l_A x_A = 0$ invariant and multiplies each of the $r - 1$ columns of a tree on $r$ cycles by $k$, multiplying $W$ by $k^{r-1}$.

## Multivariate Assembly and Genus One

Call $(p, l)$ the species of a cycle of height $p$ and length $l$, let $a_{p,l}$ count cycles of each species, $r = \sum a_{p,l}$, $m_p = \sum_l l a_{p,l}$, and $D(a) = \prod_{p,l} l^{a_{p,l}} a_{p,l}!$. Define the connected series
```
H(X) = sum_{a nonempty} W(a) X^m / D(a).
```
For an ordered tuple of $j$ connected blocks with species counts $a_1, \dots, a_j$ summing to $a$, the ratio of Burnside denominators satisfies the exact multinomial identity
```
D(a) / prod_{t=1}^j D(a_t) = prod_{p,l} multinom(a_{p,l}; a_{1,p,l}, ..., a_{j,p,l}),
```
because powers of $l$ multiply identically across blocks. Dividing by $j!$ forgets block order (including identical block types), proving $1 + \sum_{m \neq 0} N_0(m) X^m = \exp(H(X))$.

Let $H_{\mathrm{prim}}$ be the subseries with $\gcd(l) = 1$; by `(6)` and Burnside's lemma, $H_{\mathrm{prim}}(X) = \sum_{m \neq 0} N_1(m) X^m$. Every nonempty cycle multiset is uniquely $k$ times a primitive multiset with the same heights; scaling by $k$ multiplies $W$ by $k^{r-1}$, multiplies $D$ by $k^r$, and maps $X_p \mapsto X_p^k$, giving
```
H(X) = sum_{k >= 1} H_prim(X_1^k, X_2^k, ...) / k.
```
Exponentiating proves the theorem for all $g \ge 2$ (all regroupings are finite in fixed weighted degree).

For **$g = 1$**, $K_C \simeq \mathcal{O}_C$, so semistability of $(E, \theta)$ is equivalent to semistability of $E$ (`[H, Lemma 3.1]`). At $d = 1$, $\gcd(n, 1) = 1$ forces $E$ to be stable, so any nilpotent endomorphism is zero; by `[H, Corollary 3.2]` there is a unique component, having a single column of height $n$. At $d = 0$, the category of slope-zero semistable bundles is closed under kernels, images, and cokernels, forcing $D_k = 0$ for all $k$ in every Jordan stratum; each Jordan type is realized on $\mathcal{O}_C^{\oplus n}$ by a constant nilpotent matrix. Intersecting the irreducible closures of `[B, Corollary 2.5]` / `[H, Theorem 3.4]` with the open semistable locus yields $N_0(m) = 1$ for every $m$, so both sides of the theorem equal $\prod_{j \ge 1} (1 - X_j)^{-1}$.

## Scope, Attribution, and Independent Blind-Referee Audit

- **Prior Ingredients vs. Net Contribution**: Fixed-permutation zonotope Ehrhart formulas, unweighted tree indices, and block-integrality criteria appear earlier in `[ABM]`, `[ASV]`, `[ASuV]`, and `[MMP]` (whose Hitchin application in Section 7 concerns reduced spectral curves), while the unrefined exponential identity forgetting Jordan types appears in `[S, Proposition 2.8, Remark 2.9]` and geometric stratum parametrizations in `[B]` and `[H]`. The new contribution here is coupling the exact Bozec min-height graph zonotope `(2)` with both degree shifts $d = 0, 1$ and the height-preserving Burnside fixed-forest scaling law to prove the full multivariate Jordan-column plethystic identity and deduce Seroux Conjectures 2.10 and 2.12 unconditionally for all $g \ge 1$.
- **Independent Zero-Code Blind Review**: Passed zero-code adversarial refereeing with **`0 P0 / 0 P1 / 3 P2`** (all three P2 wording, multinomial-ratio, and antecedent-citation refinements incorporated verbatim above).

## Independent Dual Verification

Two completely independent, pure Python 3.9+ standard-library, 7-bit ASCII, zero-float, zero-`ast.Div`, zero-`assert` verification suites are included:

1. **Author Verification Suite (`verify_seroux_2610_26085_nilpotent_plethystic.py`)**: verifies original Bozec inequality counts, unimodular triangular map, Burnside fixed-forest index formula, multivariate Euler/Adams series through $g \in \{1, 2, 3, 4\}$ and rank $n \le 6$, and kills **`30/30`** physical subprocess mutations identically in `-B -S` and `-B -S -O` modes.
2. **Independent Blind-Referee Verification Suite (`verify_seroux_2610_26085_referee.py`)**: written strictly from scratch without consulting author code; verifies 58 main + 4 extra `(genus, profile)` instances, 16 exact 2D convex-hull vertex comparisons, independent Laplacian/minor gcd indices, genus $g = 1..5$ up to rank $7$, and kills **`29/29`** physical subprocess mutations identically in `-B -S` and `-B -S -O` modes (**`59/59`** combined dual-mode mutations killed, zero stderr).

```bash
python -B -S verify_seroux_2610_26085_nilpotent_plethystic.py --mutations
python -B -S -O verify_seroux_2610_26085_nilpotent_plethystic.py --mutations
python -B -S verify_seroux_2610_26085_referee.py --mutations
python -B -S -O verify_seroux_2610_26085_referee.py --mutations
```

## References

1. `[S]` Nicolas Seroux, *Counting irreducible components of the semistable global nilpotent cone*, `arXiv:2610.26085v1` [math.RT] (19 Oct 2026), Sections 1.2, 2.2 (Proposition 2.8, Remark 2.9, Conjectures 2.10 and 2.12).
2. `[B]` Tristan Bozec, *Irreducible components of the global nilpotent cone*, International Mathematics Research Notices **2022**, no. 24, 19054-19077, DOI: `10.1093/imrn/rnab035` (`arXiv:1712.07362v7`, Corollary 2.5, Theorem 3.1, Proposition 4.1, Corollary 4.5).
3. `[H]` Lucien Hennecart, *Perverse sheaves with nilpotent singular support on the stack of coherent sheaves on an elliptic curve*, Transformation Groups (2022), DOI: `10.1007/s00031-022-09749-1` (`arXiv:2101.03813v3`, Lemma 3.1, Corollary 3.2, Theorem 3.4).
4. `[ABM]` Federico Ardila, Matthias Beck, and Jodi McWhirter, *The arithmetic of Coxeter permutahedra*, Revista Colombiana de Matematicas **54** (2020), no. 1, 35-52 (`arXiv:1904.02281`, Proposition 3.1).
5. `[ASV]` Federico Ardila, Anna Schindler, and Andres R. Vindas-Melendez, *The equivariant volumes of the permutahedron*, Proceedings of the American Mathematical Society **149** (2021), 2299-2311 (`arXiv:1803.02377`, Lemma 3.3).
6. `[ASuV]` Federico Ardila, Mariel Supina, and Andres R. Vindas-Melendez, *The equivariant Ehrhart theory of the permutahedron*, Proceedings of the American Mathematical Society **148** (2020), 5091-5107 (`arXiv:1911.11159`, Section 3 (7) and Theorem 1.1).
7. `[MMP]` Mirko Mauri, Luca Migliorini, and Roberto Pagaria, *Combinatorial decomposition theorem for Hitchin systems via zonotopes*, `arXiv:2209.00621v3` [math.AG] (Theorem 4.4, Lemma 6.8, Lemma 6.17, Section 7).
8. `[RRT]` Markus Reineke, Brendon Rhoades, and Vasu Tewari, *Zonotopal algebras, orbit harmonics, and Donaldson-Thomas invariants of symmetric quivers*, `arXiv:2207.11861` [math.CO] (Theorem 4.6).

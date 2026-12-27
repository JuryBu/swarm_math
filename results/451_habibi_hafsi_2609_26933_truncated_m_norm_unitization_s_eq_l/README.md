# The Positive Unit Ball Detects Uniqueness of a Truncation Unitization Norm (Habibi–Hafsi `arXiv:2609.26933v1`, Problem 3.11)

## Abstract

For a real normed vector lattice with a lattice $M$-norm and a weak, nonunital, bounded truncation normalized by $\sup_{x \ge 0} N(Tx) = 1$, the smallest and largest unitization lattice norms $S$ and $L$ coincide on the canonical unitization $U = E \oplus \mathbb{R} e$ if and only if the truncation fixes every positive contraction: $\{x \ge 0 : T(x) = x\} = \{x \ge 0 : N(x) \le 1\}$. Moreover, at every positive contraction $x \in E^+$, the single unitization probe $x \vee e$ satisfies $S(x \vee e) = 1$ and $L(x \vee e) - S(x \vee e) = N(x - Tx)$. The proof does not assume completeness of $E$ (it uses Kakutani's AM-space embedding on the Banach lattice completion solely to lift the disjoint $M$-norm rule to all positive pairs, without extending $T$ or pulling suprema back to $E$). We also record that the separate quotient question (Problem 3.22) already has an affirmative answer in Boulabiar and Hajji (2020, Proposition 2.3).

## 1. Setting and Main Theorem

Vector lattices are real. Write $x^+ = x \vee 0$ and $x^- = (-x) \vee 0$. A truncation $T : E^+ \to E^+$ obeys $T(x) \wedge y = x \wedge T(y)$ for all $x, y \in E^+$; its values are fixed points and $0 \le T(x) \le x$. A truncation is *weak* if $T(x) = 0 \Rightarrow x = 0$, and *nonunital* if there is no $u \in E^+$ with $T(x) = x \wedge u$ for all $x \in E^+$. A lattice norm $N$ on $E$ is an *$M$-norm* if $N(a \vee b) = \max(N(a), N(b))$ for all disjoint positive $a, b \in E^+$.

We use the canonical unitization $U = E \oplus \mathbb{R} e$ of [1, 2]. In this ordering $E$ is a maximal lattice ideal, the coefficient functional $\pi(x + re) = r$ is a lattice homomorphism, and $x \wedge e = T(x)$ for all $x \in E^+$. Explicitly, $x + re \ge 0$ in $U$ iff either $r = 0$ and $x \ge 0$, or $r > 0$ and $T(x^-/r) = x^-/r$. Nonunitality makes $E$ order dense in $U$: below every strictly positive element of $U$ lies a strictly positive element of $E$.

A *unitization norm* is a lattice norm on $U$ extending $N$ with $\|e\| = 1$. By the extremal norm theorem [1, Theorem 2.4; 2], when $T$ is weak, nonunital, and normalized by $\sup_{x \ge 0} N(Tx) = 1$, the smallest and largest unitization norms on $U$ are given for $z \in U$ and $r = |\pi z|$ by
$$
S(z) = \sup_{0 \le h \in E,\ h \le |z|} N(h), \qquad
L(z) = r + N\bigl((|z| - re)^+\bigr).
$$
Since $\pi(|z| - re) = 0$, the positive part inside $N$ lies in $E$. Both $S$ and $L$ are admissible unitization lattice norms, so $U$ is Archimedean in this normed setting.

**Theorem (Resolution of Problem 3.11 of [1]).** *Let $E$ be a real normed vector lattice equipped with a lattice $M$-norm $N$ and a weak, nonunital, bounded truncation $T$ satisfying $\sup_{x \ge 0} N(Tx) = 1$. Then the following are equivalent:*
1. *$U = E \oplus \mathbb{R} e$ admits a unique unitization lattice norm.*
2. *$S = L$ on $U$.*
3. *$\{x \in E^+ : T(x) = x\} = \{x \in E^+ : N(x) \le 1\}$.*

*More precisely, for every $x \in E^+$ with $N(x) \le 1$,*
$$
S(x \vee e) = 1, \qquad L(x \vee e) - S(x \vee e) = N(x - Tx).
$$
*When conditions (1)–(3) hold, the unique unitization norm coincides with the order-unit gauge of $e$ on $U$.*

### Priority & Scope Delimitation

Prior literature established important neighboring facts in different directions or under stronger hypotheses: Boulabiar and Hafsi [2, Corollary 4.3] define the gauge norm from the fixed-point set in the Banach strongly truncated setting (rather than characterizing uniqueness of extensions of a pre-given norm $N$); Boulabiar and Hajji [4, Remark 4.3] identify the positive unit ball inside their $C_0$-representation of strongly truncated spaces, and [4, Corollary 6.2] construct a truncation from a given Fatou $M$-norm via interval suprema (opposite direction and extra hypotheses); and Habibi and Hafsi [1, Theorems 2.4 and 3.9] establish the extremal formulas $S, L$ and the disjoint $M$-norm property of $S$. The contribution here is the complete necessary-and-sufficient characterization of $S = L$ for a *pre-given* pair $(N, T)$ without assuming completeness of $E$, together with the exact per-element quantitative defect $L(x \vee e) - S(x \vee e) = N(x - Tx)$ and the sufficiency argument via order-density without Dedekind completeness or Fatou assumptions. Problem 3.22 in Section 4 below is recorded solely as an already-resolved literature reference [4, Proposition 2.3], not as a new result.

## 2. Proof

We record two ingredients so that completeness of $E$ is never silently assumed.

**Step 1 (Full positive maximum rule without completeness of $E$).** Any lattice $M$-norm $N$ on a normed vector lattice $E$ satisfies $N(a \vee b) = \max(N(a), N(b))$ for *all* pairs $a, b \in E^+$, not merely disjoint ones. Indeed, let $\widehat{E}$ be the Banach lattice completion of $(E, N)$. Given disjoint $u, v \in \widehat{E}^+$, take sequences $a_j, b_j \in E^+$ converging in norm to $u, v$ (approximating first and taking positive parts). Then $(a_j - b_j)^+$ and $(b_j - a_j)^+$ are disjoint positive elements of $E$ converging in norm to $(u - v)^+ = u$ and $(v - u)^+ = v$ by continuity of the lattice operations, so $\widehat{N}(u \vee v) = \max(\widehat{N}(u), \widehat{N}(v))$. By Kakutani's AM-space representation theorem (an isometric lattice embedding of $\widehat{E}$ into a $C(K)$ space; see [3, §5]), $\widehat{N}$ obeys the maximum rule on all positive pairs in $\widehat{E}$, hence $N$ does on $E^+$. This step uses no extension of $T$ to $\widehat{E}$ and pulls no suprema back from $\widehat{E}$ to $E$.

**Step 2 (Order density yields exact suprema in $U$).** For every $y \in U^+$, $y = \sup_U D_y$ where $D_y = \{h \in E : 0 \le h \le y\}$. Indeed, let $b \in U$ be any upper bound of $D_y$. Since $0 \in D_y$, replacing $b$ by $b \wedge y$ preserves the upper-bound property with $0 \le b \le y$. If $b < y$, order density of $E$ in $U$ gives $v \in E$ with $0 < v \le y - b$. Inductively, $kv \le b$ implies $(k+1)v \le y$, hence $(k+1)v \in D_y$ and $(k+1)v \le b$. Thus $kv \le b$ for all $k \ge 1$, so $k N(v) \le S(b)$ for every $k$, contradicting $N(v) > 0$. Therefore $b \ge y$. This proves the least-upper-bound property for each existing element $y \in U^+$ without assuming Dedekind completeness, order continuity, or approximate units.

**Step 3 (Exact detector identity and $(2) \Rightarrow (3)$).** Let $x \in E^+$ satisfy $N(x) \le 1$, and set $z = x \vee e \in U^+$. For any $h \in D_z$, lattice distributivity gives
$$
h = h \wedge (x \vee e) = (h \wedge x) \vee (h \wedge e) = (h \wedge x) \vee T(h).
$$
Both summands lie in $E^+$, with $N(h \wedge x) \le N(x) \le 1$ and $N(T(h)) \le 1$ by normalization. By Step 1, $N(h) = \max(N(h \wedge x), N(T(h))) \le 1$, so $S(z) \le 1$. Conversely, $z \ge e$ gives $S(z) \ge S(e) = 1$, whence $S(x \vee e) = 1$. Since $\pi(x) = 0$ and $\pi(e) = 1$, we have $\pi(z) = 1$ and $z = |z|$, with
$$
(|z| - e)^+ = z - e = (x \vee e) - e = (x - e)^+ = x - (x \wedge e) = x - Tx \in E^+.
$$
Substituting into the formula for $L$ yields $L(x \vee e) = 1 + N(x - Tx)$, giving the exact defect $L(x \vee e) - S(x \vee e) = N(x - Tx)$. In particular, $S = L$ forces $Tx = x$ for every $x \in E^+$ with $N(x) \le 1$. The reverse inclusion $\{x \ge 0 : Tx = x\} \subseteq \{x \ge 0 : N(x) \le 1\}$ holds unconditionally by normalization $\sup_{f \ge 0} N(Tf) = 1$.

**Step 4 ($(3) \Rightarrow (2)$ and equivalence with $(1)$).** Assume (3). For every $h \in E^+$ and every real $t \ge 0$,
$$
N(h) \le t \quad\Longleftrightarrow\quad h \le te.
$$
Indeed, for $t > 0$ this is (3) applied to $h/t$ combined with $T(h/t) = (h/t) \wedge e$; for $t = 0$ both sides are equivalent to $h = 0$. Now take any $z \in U$, write $y = |z| \in U^+$, and put $s = S(y) = S(z)$. Every $h \in D_y$ satisfies $N(h) \le s$, hence $h \le se$. By Step 2, $y \le se$. Conversely, $y \le te$ implies $S(y) \le t S(e) = t$, so $e$ is an order unit of $U$ and $S$ is its order-unit gauge. Applying the positive lattice homomorphism $\pi$ to $y \le se$ gives $r = |\pi z| = \pi y \le s$. Hence
$$
0 \le (y - re)^+ \le (se - re)^+ = (s - r)e,
$$
and because $(y - re)^+ \in E^+$, the equivalence above gives $N((y - re)^+) \le s - r$ (including when $s = r$). Thus $L(z) = r + N((y - re)^+) \le s = S(z)$. Combined with $S \le L$, this yields $S = L$. Finally, $(1) \Leftrightarrow (2)$ is immediate because both $S$ and $L$ are admissible unitization norms. $\square$

## 3. Examples and Sharp Boundary Cases

1. **Complete and incomplete sequence lattices ($c_0$ and $c_{00}$).** Equip $E = c_0(\mathbb{N})$ or the incomplete normed lattice $E = c_{00}(\mathbb{N})$ with the supremum norm $N = \|\cdot\|_\infty$ and $T(f) = f \wedge w$ on $E^+$, where $w = (a, 1, 1, \ldots)$ and $0 < a \le 1$. Coordinate unit vectors show $\sup_{f \ge 0} N(Tf) = 1$, and any internal truncation unit would have to agree with $w$ at every coordinate, so $T$ is nonunital on both spaces. Strict positivity of $w$ makes $T$ weak, and $\inf_i w_i = a > 0$ makes $T$ strong. When $a = 1$, condition (3) holds and $S = L$. When $a < 1$, taking the first unit vector $x = \delta_1$ yields $S(x \vee e) = 1$ and $L(x \vee e) = 2 - a > 1$, showing that even a strong truncation bounded away from zero does not force $S = L$. Finite-support probes realize every coordinate in $S$, so no completion element in $c_{00}$ is needed; similarly, the same nonunital incomplete behavior transfers isometrically to finitely supported real step functions on $[0, \infty)$ constant on $[k-1, k)$.

2. **Continuous example of [1, Example 3.10(ii)].** On $E = C_0(\mathbb{R})$ with $N = \|\cdot\|_\infty$ and weight $w(t) = 1$ ($t \le 0$), $w(t) = 1/(1+t)$ ($t \ge 0$), the tent function $x(t) = (1 - |t - 2|)^+$ satisfies $T(x)(2) = 1/3 < 1$, violating (3). The published probe $x + e$ has $S(x + e) = 4/3$ and $L(x + e) = 2$ (as $x + w$ increases on $[1, 2]$ with derivative $1 - (1+t)^{-2} > 0$, decreases on $[2, 3]$, and is at most $1$ outside $[1, 3]$), while the join detector $x \vee e$ cleanly yields $S(x \vee e) = 1$ and $L(x \vee e) = 1 + N(x - Tx) = 5/3$.

3. **Why nonunitality cannot be omitted (finite-dimensional boundary).** Every finite-dimensional real normed vector lattice is lattice isomorphic to a finite weighted coordinate space, where any bounded normalized truncation has a coordinatewise supremum inside $E^+$ and is therefore unital (see [1, Theorem 3.4]). In $U = E \oplus \mathbb{R} e$ for a unital truncation with internal unit $w$, the nonzero positive element $e - w$ has no positive $E$-minorant, so the formula $S$ vanishes on $e - w$ while $L(e - w) = 1$. Thus the nonunital hypothesis in the theorem statement is essential.

## 4. Literature Note on Problem 3.22

Problem 3.22 of [1, p. 13] asks whether the quotient truncation $E / I$ by the ideal $I = \{x \in E : T(n|x|) = n|x| \text{ for all } n \ge 1\}$ is truncation-Archimedean (admits no nonzero truncation infinitesimals) without assuming that $E$ is Archimedean. This already has an affirmative answer in Boulabiar and Hajji [4, Lemma 2.2 and Proposition 2.3]: downward closure of fixed points makes their positive-real-dilate ideal identical to the integer-dilate ideal $I$, and Proposition 2.3 applies to arbitrary truncations, not only strong truncations. For completeness, if $q(g) \ge 0$ is a quotient infinitesimal with lift $g \in E^+$, then for each $n \ge 1$, setting $b = T(2ng)$ and $d = 2ng - b$ gives $d \in I^+$ (hence $d$ is fixed), so $d \le 2ng$ and the exchange identity give $d = d \wedge T(2ng) \le b$; thus $ng = (b+d)/2 \le b$ is fixed for every $n$, whence $g \in I$. As noted in [4, Example 4.4], in the lexicographic plane truncated at $(0, 1)$ one has $I = \{0\}$ while $n(0, 1) < (1, 0)$ for all $n$, so truncation-Archimedean does not imply lattice-Archimedean.

## 5. Independent Exact Finite Verification

`verify_habibi_hafsi_2609_26933_s_eq_l.py` (pure Python 3.9+ standard library, zero floats, exact `fractions.Fraction` arithmetic) checks the weighted unitization norms $S, L$, join-probe defect $L(x \vee e) - S(x \vee e) = N(x - Tx)$, continuous tent-weight differences on $[1, 2]$ and $[2, 3]$, and lexicographic quotient truncation identities across finite rational witness models, and kills **28/28** physical on-disk semantic mutants identically in both `-B -S` and `-B -S -O` modes. Finite witness checks illustrate and sanity-check the identities; the infinite-dimensional theorem is established by the analytic proof in Section 2.

## References

1. Mohamed Habibi and Hamza Hafsi, *Truncation bands, unitality, and homomorphisms in truncated Riesz spaces: Boulabiar's problems and beyond*, arXiv:2609.26933v1 [math.FA], 2026, 22 pp., doi:10.48550/arXiv.2609.26933 (especially Theorems 2.4 and 3.9, Example 3.10, Problem 3.11, and Problem 3.22).
2. Karim Boulabiar and Hamza Hafsi, *Lattice norms on the unitization of a truncated normed Riesz space*, Positivity **24** (2020), no. 4, 1151–1167, doi:10.1007/s11117-019-00722-z (preprint arXiv:1910.11715).
3. Héctor Jardón-Sánchez, Niels Jakob Laustsen, Mitchell A. Taylor, Pedro Tradacete, and Vladimir G. Troitsky, *Free Banach lattices under convexity conditions*, Revista de la Real Academia de Ciencias Exactas, Físicas y Naturales. Serie A. Matemáticas **116** (2022), no. 1, article 15, 25 pp., doi:10.1007/s13398-021-01155-8 (§5).
4. Karim Boulabiar and Rawaa Hajji, *Representation of strongly truncated Riesz spaces*, Indagationes Mathematicae **31** (2020), no. 5, 741–757, doi:10.1016/j.indag.2020.03.005 (preprint arXiv:1910.11687v2; especially Lemma 2.2, Proposition 2.3, Remark 4.3, Example 4.4, and Corollary 6.2).

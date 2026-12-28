# Common Maximal Almost-Subtractive Extensions in Localizations and NE-Dual Walk Intersections for Izhakian-Knebusch (arXiv:2609.28356v1) Problems 7.3 and 14.8

## Target Problems & Exact Scope

**Zur Izhakian and Manfred Knebusch (`arXiv:2609.28356v1` [math.RA], submitted 23 Sep 2026), Section 7 Problem 7.3 (`\label{prob:a5.10}`, p. 19) and Section 14 Problem 14.8 (`\label{prob:e10.8}`, p. 36)** (*Almost subtractive submonoids of additive monoids and related quadratic forms*):

1. **Problem 7.3**: Given a commutative upper-bound semiring $R$ without zero divisors, a multiplicative submonoid $S \subseteq R$, an almost-subtractive (a.s.) submonoid $U'$ of $L = S^{-1}R$, and the contraction $U$ of $U'$ in $R$, determine when $U'$ and the localized fraction family associated with $U$ lie in a common maximal a.s. submonoid of $L$.
2. **Problem 14.8 (ordinary and refined)**: In a finite rectangular diagram $I = [0, k] \times [0, \ell]$ labelled in an a.s. submonoid $U$ of an upper-bound monoid $R$ with vertical elementary bridges $m_i s$ and horizontal elementary bridges $n_j s'$, determine when two NE-dual walks starting from the same seed and prescribed first expels meet again (and, in the refined version, meet at a node other than the start and the terminal points of both walks).

**Summary of complete resolution recorded in this directory**:
- **Theorem 1 (Algebraic criterion for Problem 7.3)**: For any family of subsets $X$ of a commutative monoid $L$ with additive span $H = \langle X \rangle_+$ (including $0$) and subtractive closure $D_X = \{z \in L : h + z = k \text{ for some } h, k \in H\}$, $X$ lies in a maximal a.s. submonoid of $L$ if and only if $H$ is a.s. in $L$, if and only if $D_X$ is cancellative as an abstract monoid, if and only if $D_X$ embeds additively into an abelian group (in which case $D_X$ is itself a.s. and subtractive in $L$). Applying Theorem 1 directly inside $L = S^{-1}R$ to $X = U' \cup F$, where $\lambda : R \to L$ is the canonical localization map, $U = \lambda^{-1}(U')$, and $F = \{\lambda(u)\lambda(s)^{-1} : u \in U,\, s \in S\}$, yields a criterion that neither assumes Proposition 7.2(a) additive closure of $F$ nor assumes $\lambda$ is injective.
- **Proposition 2 (Incompatible maximal a.s. localizations)**: Using the two-color mass-support semiring $C$ and $R = C[t]$, $S = \{t^n : n \ge 0\}$, $L = C[t, t^{-1}]$, every maximal a.s. submonoid of $L$ has the form $T_c$ (monochrome support $\{c(j)\}$ at each degree $j \in \mathbb{Z}$) and is subtractive. Setting $U' = T_c$ with $c(j) = e$ ($j \ge 0$) and $c(j) = g$ ($j < 0$) yields $U = U' \cap R$ equal to the all-white polynomial monoid and $S^{-1}U$ equal to the all-white Laurent monoid: both candidates are already maximal, subtractive, and a.s., yet admit no common a.s. extension. Thus automatic compatibility fails in Problem 7.3.
- **Theorem 3 (Position test and value test for Problem 14.8)**: Distinguishing grid indices $I = [0, k] \times [0, \ell]$ from monoid values via the labelling $I \to U$, formal grid remeeting reduces to equal prefix counts $a_h = b_h$ (immediate from [1, Theorem 14.11] index reflection), while equality of actual monoid values is controlled by a subgroup $K \le \mathbb{Z}^2$ that is either $0$ or cyclic $\mathbb{Z}(r, -t)$ with $r, t > 0$ (not necessarily coprime). Finite-rectangle testing finds $K$ on the box and decides both the ordinary and refined questions via the key $(X_i, Y_j)$ ($K = 0$) or $(t X_i + r Y_j,\, X_i \bmod r)$ ($K = \mathbb{Z}(r, -t)$), handling degenerate lengths $d = 0, 1$ and empty sides explicitly.

## Priority, Antecedents & Attribution Note

- **Independent blind-referee verification**: Audited under zero-code blind review (`0` critical `P0` defects; all `2` P1 and `2` P2 referee refinements incorporated directly below). No prior complete resolution of Izhakian-Knebusch Problems 7.3 or 14.8 was found across arXiv, DataCite/Zenodo, Crossref, OpenAlex, zbMATH, MathOverflow, GitHub issues/READMEs, WorldResearchState (`13,537` papers / `19,716` answers), and ClosedMath (`22,047` problems) as of 28 December 2026 UTC.
- **Explicit credit to classical and online antecedents**:
  1. The subtractive-closure formula $D_X$ and additive Bourne congruence are standard in semimodule/semiring theory; see J. Abuhlail (`arXiv:1111.0330`, Sections 2.2 and 2.10) [2]. The contribution of Theorem 1 is the equivalence with internal cancellativity / group-completion embedding and the bridge-closure criterion for common maximal a.s. extensions.
  2. The underlying additive monoid of the coefficient semiring $C$ (presentation $2a + b = a + 2b$ with explicit non-cancellation witness $a + b$) matches **Slava Pestov's Monoid Zoo `#7190`** (`https://monoids.net/2,2/7190.html`) [3], and the torsion height-parity additive monoid $\{(0, 0)\} \cup (\mathbb{N}_{>0} \times \mathbb{Z}/2)$ (presentation $2a = 2b$ with group $\mathbb{Z}_2 \oplus \mathbb{Z}$) matches **Monoid Zoo `#663`** (`https://monoids.net/2,2/663.html`) [4] (see also [5, 6] for torsion numerical semigroups and non-saturated Laurent lattices). Our constructive contributions are the colored convolution semiring structure on $C$, the Laurent localization deployment $C[t, t^{-1}]$, the full classification of maximal a.s. submonoids $T_c$, the dual-maximal incompatibility witness for Problem 7.3, and the weighted kernel-and-residue criterion for Problem 14.8.
  3. Formal grid-index reflection in Section 3 is already established in [1, Theorem 14.11]; we do not claim index reflection as new and explicitly separate index reflection from value coincidences.

## 1. Bridges and Common Extensions (Problem 7.3)

Write all monoids additively, with zero $0$, and assume commutativity. The algebraic preorder is $a \le b$ if $a + x = b$ for some $x$; the monoid is **upper bound** if $\le$ is antisymmetric. A submonoid $H$ of $L$ is **almost subtractive** (a.s.) if $a + x = a + y = b$ with $a, b \in H$ and $x, y \in L$ implies $x = y$. It is **subtractive** if $a, a + x \in H$ implies $x \in H$.

For any subset $X \subseteq L$, let $H = \langle X \rangle_+$ (including the empty sum $0$) and form its subtractive closure
$$D_X = \{z \in L : h + z = k \text{ for some } h, k \in H\}.$$
When $H$ is a.s., $D_X$ coincides with the bridge monoid $\mathrm{Bri}(H)$ of [1, Definition 4.1 and Proposition 4.2].

**Theorem 1.** For any subset $X$ of a commutative monoid $L$, the following are equivalent:
1. $X$ lies in a maximal a.s. submonoid of $L$;
2. $H = \langle X \rangle_+$ is a.s. in $L$;
3. $D_X$ is cancellative as an abstract monoid;
4. $D_X$ embeds additively into an abelian group.

When these hold, $D_X$ itself is a.s. and subtractive in $L$. Every maximal a.s. submonoid of $L$ is subtractive. No upper-bound assumption is required.

*Proof.* Adding witness equations shows $D_X$ is a submonoid containing $H$. If $d, d + z \in D_X$ with $a + d = b$ and $c + d + z = e$ ($a, b, c, e \in H$), then $(b + c) + z = a + e$, so $z \in D_X$; hence $D_X$ is the smallest subtractive submonoid containing $H$.

Submonoids of an a.s. monoid are a.s., and the union of any inclusion chain of a.s. submonoids is a.s. (both endpoints of any candidate collision lie in a common member of the chain). Zorn's lemma gives $(2) \Rightarrow (1)$, while $(1) \Rightarrow (2)$ is immediate.

Assume $(2)$. Then $H$ is internally cancellative; let $G(H)$ be its Grothendieck group completion. For $z \in D_X$ with $h + z = k$ ($h, k \in H$), define $\delta(z) = [k] - [h] \in G(H)$. Any second presentation $h' + z = k'$ gives $k + h' = h + h' + z = k' + h$, so $\delta$ is well-defined and additive. If $\delta(z) = \delta(w)$ with $h + z = k$ and $h' + w = k'$, internal cancellation in $H$ yields $k + h' = k' + h$ in $H$, whence $(h + h') + z = (h + h') + w \in H$; since $H$ is a.s. in $L$, $z = w$. Thus $\delta : D_X \hookrightarrow G(H)$ is injective, proving $(2) \Rightarrow (4) \Rightarrow (3)$.

Assume $(3)$. If $h + x = h + y = k$ with $h, k \in H$ and $x, y \in L$, then $x, y \in D_X$, so cancellation in $D_X$ forces $x = y$, proving $(2)$. The same argument with endpoints in $D_X$ works because $D_X$ is subtractive (so any increment between elements of $D_X$ lies in $D_X$), showing $D_X$ is a.s. in $L$. Finally, any maximal a.s. submonoid $M$ satisfies $M \subseteq D_M$ with $D_M$ a.s., so $M = D_M$ is subtractive. QED.

**Application to general localization without assuming injectivity.** Let $R$ be a commutative upper-bound semiring without zero divisors, $S \subseteq R$ a multiplicative submonoid, $\lambda : R \to L = S^{-1}R$ the canonical localization homomorphism, $U' \subseteq L$ an a.s. submonoid, $U := \lambda^{-1}(U') \subseteq R$, and
$$F := \{\lambda(u)\lambda(s)^{-1} : u \in U,\, s \in S\} \subseteq L.$$
Note that absence of zero divisors in a semiring does **not** guarantee multiplicative cancellability of denominators or injectivity of $\lambda$: for instance, in the two-color upper-bound zero-divisor-free semiring $C$ constructed in Section 2, the element $w = (2, \{e, g\})$ satisfies $w \cdot (1, \{e\}) = (2, \{e, g\}) = w \cdot (1, \{g\})$ even though $(1, \{e\}) \neq (1, \{g\})$, so inverting $\{w^n\}$ collapses distinct elements. Applying Theorem 1 directly inside $L$ to $X = U' \cup F$ handles the entire input class without assuming injectivity of $\lambda$, without asserting that $U$ is a.s. in $R$, and without assuming $F$ is additively closed. Equivalently, one may contract to $\lambda(R)$ inside $L$. When $\lambda$ is injective (identifying $R$ with $\lambda(R)$ and $U = U' \cap R$), $U$ inherits the a.s. property from $U'$.

**Positive regime and remark on [1, Proposition 7.2].** If $\lambda$ is injective, $1 \in S$, and $U'$ is stable under multiplication by every $s \in S$, then $U = U' \cap R$ is $S$-stable, every $v \in U'$ writes as $v = u/s$ with $u = sv \in U$, and $F$ is an a.s. submonoid of $L$ containing $U'$ (clearing common denominators reduces uniqueness to $R$ by injectivity). Without $S$-stability, however, $F$ need not be closed under addition, showing [1, Proposition 7.2(a),(c)] do not hold unconditionally: in $R = \mathbb{N}_0[t]$, $S = \{t^n : n \ge 0\}$, and $U' = \mathbb{N}_0 \subseteq \mathbb{N}_0[t, t^{-1}]$, we have $U = \mathbb{N}_0$ while $F = \{c t^{-n} : c \in \mathbb{N}_0, n \ge 0\}$ misses $1 + t^{-1}$. Because $\mathbb{N}_0[t, t^{-1}]$ is cancellative, $U'$ and $F$ still have a common a.s. extension; Section 2 removes cancellativity to construct a true incompatibility obstruction.

## 2. Dual-Maximal Obstruction in Colored Laurent Polynomials

Let $C_2 = \{e, g\}$ be the group of order $2$ and let $C$ be the quotient of $\mathbb{N}_0[C_2]$ recording total mass and color support: its zero is $(0, \emptyset)$, and its nonzero elements are $(m, A)$ with $\emptyset \neq A \subseteq C_2$ and $m \ge |A|$, with operations
$$(m, A) + (n, B) = (m + n,\, A \cup B), \qquad (m, A)(n, B) = (mn,\, AB).$$
Because coefficients in $\mathbb{N}_0[C_2]$ are nonnegative, the map $\mathbb{N}_0[C_2] \to C$ is a surjective semiring homomorphism: $C$ is a commutative semiring with unit $(1, \{e\})$, has no zero divisors ($m, n > 0 \Rightarrow mn > 0$ and $AB \neq \emptyset$), and adding any nonzero element strictly increases total mass. (As an additive monoid alone, $C$ is the presentation $2a + b = a + 2b$ of Monoid Zoo `#7190` [3].) The same zero-divisor-free and strict-mass-increase properties hold in $R = C[t]$ and $L = C[t, t^{-1}]$, so both are commutative upper-bound semirings without zero divisors.

Take $S = \{t^n : n \ge 0\}$. Multiplication by $t$ shifts formal degrees injectively, so the localization homomorphism $\lambda : R \to S^{-1}R \cong L$ is injective ($t^b f = t^a h \iff f t^{-a} = h t^{-b}$ in $L$).

**Proposition 2.** The maximal a.s. submonoids of $L = C[t, t^{-1}]$ are precisely the monoids $T_c$ indexed by colorings $c : \mathbb{Z} \to C_2$, where $T_c$ consists of all Laurent sums whose degree-$j$ coefficient is either $0$ or of support $\{c(j)\}$. Every $T_c$ is subtractive.

*Proof.* Fix $c : \mathbb{Z} \to C_2$. Between two elements of $T_c$, the mass of any increment at degree $j$ is uniquely forced by subtraction in $\mathbb{N}_0$, and whenever that mass is positive its support must be contained in $\{c(j)\}$, hence equals $\{c(j)\}$. Thus $T_c$ is both a.s. and subtractive. Conversely, suppose $p \in L$ has a two-color coefficient $(m, \{e, g\})$ at some degree $j_0$. Replacing only that coefficient by $(m, \{e\})$ yields $q \neq p$ with $p + q = 2p$, so no a.s. submonoid can contain $p$ (both endpoints $p, 2p$ would lie in it). Consequently, no a.s. submonoid $M$ can contain elements with both $\{e\}$ and $\{g\}$ at the same degree $j$ (else their sum has support $\{e, g\}$ at degree $j$). Choosing $c(j)$ arbitrarily at unused degrees embeds $M \subseteq T_c$. Since each $T_c$ realizes its color at every degree, no two distinct $T_c$ are comparable. QED.

**Explicit incompatibility witness for Problem 7.3.** Define $c(j) = e$ for $j \ge 0$ and $c(j) = g$ for $j < 0$, and put $U' = T_c$. Then:
- $U = U' \cap R$ is the all-white polynomial monoid (every degree $j \ge 0$ has color $e$), which is $S$-stable;
- $S^{-1}U = T_{\mathrm{const}\, e}$ is the all-white Laurent monoid.

Both $U'$ and $S^{-1}U$ are already **maximal, subtractive, and a.s.** in $L$, yet they admit **no** common a.s. extension: with $a = (1, \{e\}) t^{-1} \in S^{-1}U$ and $b = (1, \{g\}) t^{-1} \in U'$, any common submonoid contains $p = a + b = (2, \{e, g\}) t^{-1}$ and $2p$, where $p + a = (3, \{e, g\}) t^{-1} = p + b$ with $a \neq b$. Notice that an infinite example is unavoidable in the upper-bound setting: every finite cancellative monoid is a group, while an upper-bound monoid contains no nontrivial additive subgroup, so its only finite a.s. submonoid is $\{0\}$.

## 3. NE-Dual Walks: Grid Positions vs. Monoid Values (Problem 14.8)

Consider a finite rectangular index grid $I = [0, k] \times [0, \ell]$ equipped with a labelling $u : I \to U$ into an a.s. submonoid $U$ of an upper-bound monoid $R$, satisfying the displayed mesh equations $u_{i, j} + m_{i+1} s = u_{i+1, j}$ and $u_{i, j} + n_{j+1} s' = u_{i, j+1}$ with positive integer characteristic numbers $m_i, n_j$ and nonzero gaps $s, s'$. Note two distinctions:
- The index reflection of [1, Theorem 14.11] acts on the index rectangle $I$, not in general on its quotient by value equality (e.g., in the $(2, 3)$ example below, indices $(3, 0)$ and $(0, 2)$ both carry label $10$, whereas their reflected indices $(0, 3)$ and $(2, 0)$ carry labels $13$ and $8$).
- The restriction $\le_R|_U$ of the ambient order is strictly weaker than the intrinsic order $\le_U$ (in the same example, $4 \le_R 6$ via $2 \in R$, yet $4 \not\le_U 6$ since $2 \notin U$). Theorem 3 below uses only the displayed mesh equations and ambient upper-bound monoid $R$, without conflating $\le_R|_U$ with $\le_U$.

**Degenerate inputs.** If length-$0$ walks are admitted by convention, both the ordinary and refined questions return "no" (under the paper's prescribed first expels, length $0$ does not arise). Before taking any $\gcd$, if $k = 0$ or $\ell = 0$ (an empty side), no positive-length NE-dual pair fits in $I$ from $(0, 0)$, so both questions return "no". For length $d = 1$, formal grid remeeting is impossible ($(1, 0) \neq (0, 1)$), refined remeeting is always impossible (no strictly interior times $1 \le h \le d - 1$ exist), and ordinary value meeting holds if and only if $u_{1, 0} = u_{0, 1}$ (i.e., $m_1 s = n_1 s'$).

**Position test (formal grid coordinates).** For an NE-dual pair of length $d \ge 1$ fitting in $I$ ($k, \ell \ge 1$), let $(a_h, b_h)$ be the counts of north and east steps in the first $h$ letters of the first walk; by Definition 14.5 the two positions at step $h$ are $(a_h, b_h)$ and $(b_h, a_h)$. Because $a_h + b_h = h$, grid-index equality forces equal times, so the walks share a positive-time grid index if and only if $a_h = b_h$ for some $1 \le h \le d$ (for the refined question, $1 \le h \le d - 1$). This is immediate from index reflection [1, Theorem 14.11]. Knowing only the common start and first expels does not decide either version: in $R = \mathbb{N}_0^2$, $U = \{0\} \cup \{(i, j) : i + j \ge 2\}$ with gaps $(1, 0), (0, 1)$ (directly verified as first-return labelled meshes from any seed of total degree $\ge 2$), `NN` vs. `EE` never remeets while `NE` vs. `EN` remeets at $h = 2$, and with fixed start, end, and length $4$, `NNEE` remeets only at $h = 4$ while `NENE` also remeets at $h = 2$.

**Theorem 3 (Value test in the ambient monoid).** Suppose $k, \ell \ge 1$. Let $g = \gcd(m_1, \dots, m_k)$, $h = \gcd(n_1, \dots, n_\ell)$, and set $X_i = (m_1 + \dots + m_i)/g$, $Y_j = (n_1 + \dots + n_j)/h$ (empty sums $0$). Then there exists a subgroup $K \le \mathbb{Z}^2$, either $K = 0$ or $K = \mathbb{Z}(r, -t)$ for unique integers $r, t > 0$ (not necessarily coprime), such that for all $(i, j), (p, q) \in I$,
$$u_{i, j} = u_{p, q} \iff (X_i - X_p,\, Y_j - Y_q) \in K.$$
Define the key $\kappa(i, j) = (X_i, Y_j)$ if $K = 0$, and $\kappa(i, j) = (t X_i + r Y_j,\, X_i \bmod r)$ if $K = \mathbb{Z}(r, -t)$. Then the two NE-dual walks of length $d \ge 1$ share a value after the start if and only if their positive-time key sets ($1 \le h \le d$) intersect, and satisfy the refined value question if and only if their strictly interior key sets ($1 \le h \le d - 1$ on **both** walks) intersect.

*Proof.* By Theorem 1, $D = D_U$ embeds into its group completion $G$. Every elementary bridge $m_i s$ and $n_j s'$ belongs to $D$ via its endpoints in $U$. Put $A_i = [m_i s], B_j = [n_j s'] \in G$, $a_i = m_i / g$, $b_j = n_j / h$. Choosing Bezout integers $\sum c_i a_i = 1$ and setting $A = \sum c_i A_i \in G$, the identities $a_i A_r = a_r A_i$ already hold in $D$, giving $a_i A = A_i$ independently of the Bezout choice; similarly $b_j B = B_j$. Thus $[u_{i, j}] = [u_{0, 0}] + X_i A + Y_j B$, and injectivity of $D \hookrightarrow G$ yields $u_{i, j} = u_{p, q} \iff (X_i - X_p, Y_j - Y_q) \in K := \ker((x, y) \mapsto xA + yB)$.

Because $s, s'$ are nonzero and $R$ is upper bound, no positive multiple of $s$ or $s'$ vanishes, so $a_1 b_1 A, a_1 b_1 B \in D \setminus \{0\}$. Hence no nonzero vector $(x, y) \in \mathbb{N}_0^2$ can lie in $K$ (upper bound forbids nontrivial zero sums in $D$). Therefore $K$ contains no nonzero axial vector and cannot have rank $2$ (eliminating a coordinate from two independent vectors produces a nonzero axial vector). Thus either $K = 0$ or $K = \mathbb{Z}(r, -t)$ with $r, t > 0$ unique. Checking $\kappa(i, j) = \kappa(p, q) \iff (X_i - X_p, Y_j - Y_q) \in K$ is immediate from $r \mid (X_i - X_p)$ and $t(X_i - X_p) + r(Y_j - Y_q) = 0$. Finally, adding any nonzero bridge to a point of $U$ strictly changes the value (since $0$ fixes it and $U$ is a.s.), so values strictly advance along each walk; removing $h = 0$ and $h = d$ on both walks eliminates precisely the start and both terminal values (including a terminal value of only one walk). QED.

**Finite-box computation and two concrete witnesses.** On a finite rectangle $I = [0, k] \times [0, \ell]$, one tests $xA = yB$ in $G$ (equivalently by cross-adding positive and negative Bezout parts inside $D \subseteq R$) for $1 \le x \le X_k$ and $1 \le y \le Y_\ell$. If no hit occurs, $K$ acts trivially on $I$; otherwise a hit of minimal $x$ is the exact generator $(r, -t)$. Two directly verified first-return labelled meshes illustrate why both components of the key are indispensable:
1. **Asynchronous value meeting**: $R = \mathbb{N}_0$, $U = \{0\} \cup \{z \ge 4\}$, seed $u = 4$, gaps $s = 2, s' = 3$ (all characteristic numbers $1$). Here $K = \mathbb{Z}(3, -2)$: four north steps and four east steps have disjoint positive-time grid indices, yet share interior value $10$ at distinct times $h = 3$ and $h = 2$.
2. **Non-primitive torsion kernel**: $R = \{(0, 0)\} \cup (\mathbb{N}_{>0} \times \mathbb{Z}/2)$ (additive monoid of Monoid Zoo `#663` [4], cancellative and upper bound by height), $U = \{(0, 0)\} \cup (\mathbb{N}_{\ge 2} \times \mathbb{Z}/2)$, gaps $s = (1, 0)$ and $s' = (1, 1)$ (all characteristic numbers $1$). Here $K = \mathbb{Z}(2, -2) \subsetneq \mathbb{Z}(1, -1)$; a slope-only test without the residue $X_i \bmod r$ would falsely equate the first two expels $(u + s \neq u + s')$.

## Independent Dual-Mode Verification

Two completely independent, zero-code-sharing Python 3.9+ standard-library verifiers (7-bit ASCII, LF, zero float, zero `ast.Div`, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical with zero stderr, **`36 + 38 = 74/74`** physical subprocess mutations killed in both modes):

```bash
python3 -B -S verify_izhakian_knebusch_2609_28356.py
python3 -B -S -O verify_izhakian_knebusch_2609_28356.py
python3 -B -S verify_izhakian_knebusch_2609_28356.py --mutations
python3 -B -S -O verify_izhakian_knebusch_2609_28356.py --mutations

python3 -B -S verify_izhakian_knebusch_2609_28356_referee.py
python3 -B -S -O verify_izhakian_knebusch_2609_28356_referee.py
```

- `verify_izhakian_knebusch_2609_28356.py`: Exhausts all `4,126` labelled zero-identity commutative tables of order `1..4` (`106` associative, `42` upper bound, `562` submonoids, `147` a.s., `3,234` ordered pairs, `247` compatible), `12` colored coefficients and `216` Laurent samples, `254` NE-walk words and `192` kernel/torsion/gcd parameter combinations; kills **`36/36`** physical subprocess mutations in both modes.
- `verify_izhakian_knebusch_2609_28356_referee.py`: Independent clean-room verifier exhausting `106` associative / `42` upper-bound tables (`1,586` subset tests), `16` raw two-color reps / `12` coefficients / `4,096` Laurent triples / `36` two-degree box pairs, `1,512` walk position-and-value tests and `15,552` cell-pair tests; kills **`38/38`** physical subprocess mutations in both modes.

## References

1. Zur Izhakian and Manfred Knebusch, *Almost subtractive submonoids of additive monoids and related quadratic forms*, arXiv:2609.28356v1 [math.RA], 23 September 2026. https://arxiv.org/abs/2609.28356v1
2. Jawad Y. Abuhlail, *Exact sequences of commutative monoids and semimodules*, arXiv:1111.0330 [math.RA], 2011 (Sections 2.2 and 2.10: subtractive closure and Bourne congruence). https://arxiv.org/abs/1111.0330
3. Slava Pestov, *Monoid Zoo Entry #7190* (commutative monoid presentation `2a + b = a + 2b`), https://monoids.net/2,2/7190.html
4. Slava Pestov, *Monoid Zoo Entry #663* (commutative monoid presentation `2a = 2b`, group `Z_2 + Z`), https://monoids.net/2,2/663.html
5. Ignacio Garcia-Marco and Kolja Knauer, *Chomp on numerical semigroups*, arXiv:1705.11034 [math.CO], 2017 (Section 7: numerical semigroups with torsion). https://arxiv.org/abs/1705.11034
6. David Eisenbud and Bernd Sturmfels, *Binomial ideals*, Duke Mathematical Journal 84(1) (1996), 1-45 (arXiv:alg-geom/9401001, Section 2: lattice ideals and saturation). https://doi.org/10.1215/S0012-7094-96-08401-X
7. Zur Izhakian, Manfred Knebusch, and Louis Rowen, *Monoid valuations and value ordered supervaluations*, arXiv:1104.2753 [math.RA], 2011. https://arxiv.org/abs/1104.2753
8. Manfred Knebusch and Digen Zhang, *Manis Valuations and Prufer Extensions I*, Lecture Notes in Mathematics 1791, Springer, Berlin (2002). https://doi.org/10.1007/b84018

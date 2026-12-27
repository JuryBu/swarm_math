# Recursive Binary Cut-Chain Encoding in Polytope Face Lattices, Concave Full-Prefix Entropy Optimization, and Sharpened Unconditional Exponential Face-Count Lower Bounds for Centrally Symmetric Polytopes

## Abstract

Let $P$ be a $d$-dimensional convex polytope ($d \ge 1$), let $N(P)$ be its number of nonempty faces (including $P$ itself), and let $\Phi(P) := \mathcal{F}(P)/d!$ be its normalized number of complete flags. Recently, Bondarenko and Poliakova (`arXiv:2612.40105v1`, Dec. 24, 2026) established the universal fourth-power flag–face inequality $\Phi(P) \le N(P)^4 / (6\sqrt{3})^d$ ($6\sqrt{3} \approx 10.392305$) via a two-face encoding of three cuts, a marking-and-left-shift scheme (Propositions A–C), and Cartesian simplex-padding tensorization; combining this with the classical volume-product bound of Kuperberg (*Geom. Funct. Anal.* **18**, 2008) and the flag–volume inequality of Winter (`arXiv:2610.09990v1`, Cor. 2) yields the unconditional exponential lower bound $N(P) \ge (3\sqrt{3}\pi)^{d/4} > 2.01^d$ for every centrally symmetric convex $d$-polytope (resolving Kalai's weak $(2+\varepsilon)^d$ conjecture).

Building explicitly upon Bondarenko–Poliakova's marking, left-shift, and tensorization framework—and using **strictly the same classical Kuperberg (2008) + Winter (2026) volume input**, without assuming any unreviewed or conjectural sharp Mahler bound—we introduce arbitrary-depth recursive binary cut-chain compression with explicit rank control and solve the resulting full-prefix variational problem in closed form for every depth $\ell \ge 2$:

1. **Rank-Controlled Lifting Without Modularity and Arbitrary-Depth Binary Cut-Chain Encoding (Lemma 1, Theorem 1, and Proposition 1A)**: In any finite graded lattice whose every interval is atomistic (in particular, any finite graded Eulerian lattice or convex polytope face lattice), for every $X \le B \le D$ there exists $Y \le D$ with $Y \wedge B = X$, $Y \vee B = D$, and exact rank $\operatorname{rk}(Y) = \operatorname{rk}(X) + \operatorname{rk}(D) - \operatorname{rk}(B)$ (Lemma 1; we exhibit a $7$-element graded globally atomistic lattice showing that global atomisticity alone is insufficient). Iterating this lifting recursively across odd-indexed cuts compresses any $2^\ell - 1$ interior cuts into $\ell$ co-vertex faces of prescribed exact ranks $\mathbf{s} = (s_1, \dots, s_\ell)$ with deterministic meet/join decoding. Paired with primal and dual fixed-rank full-prefix marking schedules of split rank $s$, this yields the exact finite inequality (Theorem 1)
   $$
   \frac{\mathcal{F}(P)}{r!}\, D_r \;\le\; J_{\mathbf{s}}(P)\, f_{[s]}(P)^2 \;\le\; N(P)^{\ell + 2}, \qquad r := d + 1, \quad D_r := \binom{r}{l_1, \dots, l_b} K_L K_R,
   $$
   where $b := 2^\ell$. We separate the surplus-marking variant ($|M| \ge s$) cleanly into Proposition 1A: because terminal ranks vary, the single-rank factor $f_{[s]}$ fails in general (demonstrated by a rank-$5$ Boolean counterexample giving $15 > 5 = f_{[1]}$), while disjointness over all nonempty faces yields the valid finite bound $(\mathcal{F}(P)/r!) D_r^{\mathrm{surp}} \le J_{\mathbf{s}}(P) N(P)^2 \le N(P)^{\ell + 2}$.
2. **Exact Closed-Form Concave Variational Solution Across All Cut Profiles (Theorem 2)**: For every $\ell \ge 2$ ($p := \ell + 2$, $m := 2^{\ell - 1} \ge 2$), the limiting exponential rate $C_p$ over the finite union of rational cut-and-marking polytopes—permitting non-palindromic segment lengths, unequal left/right totals, arbitrary splits $a \in \{1, \dots, 2^\ell - 1\}$, fewer than $2^\ell$ segments, full valid prefix sums, and surplus markings—is attained by the balanced mirror profile and equals
   $$
   C_{\ell + 2} \;=\; \frac{2 Z (1 + t^2)}{t^2}, \qquad Z := m - 1 + 2t + (m - 2)t^2,
   $$
   where $t \in (1, 4/3)$ is the unique positive root of $(m - 2)t^4 + t^3 - t - (m - 1) = 0$.
3. **Sharpened Same-Power ($p = 4$) Bound, Optimal $p = 6$ Unconditional Exponential Base, and Family-Wide Uniqueness (Corollary 3(1)–(3))**:
   - At $\ell = 2$ ($p = 4$, $3$ cuts), the quartic reduces to $t^3 - t - 1 = 0$, giving $C_4 \in [11.45806307, 11.45806308)$ (with explicit rational witness $C_{\mathrm{rat}}^{11} = 11^{22}/(2^{13} \cdot 3^3 \cdot 7^7)$ strictly above $(6\sqrt{3})^{11}$), improving Bondarenko–Poliakova at the exact same fourth power and raising the $p = 4$ centrally symmetric base from $> 2.01$ to $B_4 \in [2.05971803, 2.05971804)$.
   - At $\ell = 4$ ($p = 6$, $15$ cuts encoded by $4$ co-vertex faces), $t > 1$ solves $6t^4 + t^3 - t - 7 = 0$ and $C_6 \in [59.92847844, 59.92847845)$, proving that **every** convex $d$-polytope ($d \ge 1$) satisfies $\Phi(P) \le N(P)^6 / C_6^d$, and **every** centrally symmetric convex $d$-polytope ($d \ge 1$) satisfies unconditionally (using only Kuperberg 2008 + Winter 2026)
     $$
     N(P) \;\ge\; B_6^d, \qquad B_6 := \left(\frac{\pi C_6}{2}\right)^{1/6}, \qquad 2.13284283 \;\le\; B_6 \;<\; 2.13284284.
     $$
   - Combining exact rational root enclosures for $p \in \{3, 4, 5, 6, 7, 8\}$ with the universal simplex upper bound $C_p \le 2^p$ for all $p \ge 8$ shows that **$p = 6$ is uniquely optimal** throughout the entire binary-cut encoding + primal/dual fixed-rank $N$-only family (including all geometric interpolations).
4. **Dimension-Weighted Tensor Bounds, Antipodal Cross-Polytope Coupling Barrier, and Eulerian Lattice Closure (Propositions 4–5)**: We derive a rank-weighted generating-function tensor inequality refining $N^{\ell + 2}$ to $J_P(\mathbf{z}) A_P(w)^2$; prove via an explicit uniform ternary-word coupling (mapping the all-zero word to the full face) that $J_{C_d^\circ}(\mathbf{1}) / N(C_d^\circ)^\ell \ge 1 - (1 - 2/3^\ell)^d \to 1$, so one-sided antipodal disjointness alone yields no exponential improvement; establish complete closure of all axioms on finite graded Eulerian lattices via join-filtered Möbius inversion and the adjoined-bottom face-product lattice $\mathcal{L}_1 \boxtimes \mathcal{L}_2$; and exhibit a rank-$3$ non-lattice Eulerian poset obstructing meet/join decoding.

**Explicit Scope and Volume-Input Boundary.** Our unconditional bound $2.13284283 \le B_6 < 2.13284284$ relies solely on Kuperberg (2008) and Winter (2026). We explicitly distinguish this from conditional bounds using the publicly announced sharp symmetric Mahler claim $\operatorname{vol}(P)\operatorname{vol}(P^\circ) \ge 4^d/d!$ (which we neither assume nor independently review here): under $4^d/d!$, Winter Cor. 2 combined with the original Bondarenko–Poliakova Theorem 1 already yields $(12\sqrt{3})^{1/4} > 2.135$, and Bondarenko–Poliakova (p. 2) report a dimension-weighted variant reaching $2.4^d$. Neither Kalai's full $3^d$ conjecture (including $d = 6$), nor Bárány's linear flag problem, nor optimality beyond the stated binary-cut $N$-only family is claimed.

---

## 1. Setup, Primary Attribution, and Exact Statement of Bondarenko–Poliakova Propositions A–C

Let $P$ be a convex $d$-polytope ($d \ge 1$) with face lattice $\mathcal{L}(P)$ of rank $r := d + 1$, where $\operatorname{rk}(X) := \dim(X) + 1$ ($\operatorname{rk}(\varnothing) = 0$, $\operatorname{rk}(P) = r$). Let $N(P) := |\mathcal{L}(P) \setminus \{\varnothing\}|$ denote the number of nonempty faces (including $P$ itself), and let $f_{[h]}(P) := |\{X \in \mathcal{L}(P) : \operatorname{rk}(X) = h\}|$ for $0 \le h \le r$. Let $\mathcal{F}(P)$ denote the number of complete flags $C = (\varnothing = C_0 \lessdot C_1 \lessdot \cdots \lessdot C_r = P)$ and $\Phi(P) := \mathcal{F}(P)/d!$. For $A \le Y$ in $\mathcal{L}(P)$, let $L(A, Y)$ denote the number of complete flags in the interval $[A, Y]$ (with $L(A, A) = 1$), and define
$$
u(A, Y) := \frac{L(A, Y)}{(\operatorname{rk}(Y) - \operatorname{rk}(A))!}, \qquad F_{a, b} := \operatorname{GM}_C u(C_a, C_b) \quad (0 \le a \le b \le r),
$$
where $\operatorname{GM}_C$ denotes the geometric mean over a uniformly random complete flag $C$ of $P$. Note that $F_{0, r} = \mathcal{F}(P)/r! = \Phi(P)/r$.

### 1.1 Classical Volume Inputs and Prior-Art Attribution

We record the exact primary inputs and clearly delineate prior work from the new contributions of this paper:

- **Kuperberg [Kup08, Cor. 1.6]** (*Geom. Funct. Anal.* **18** (2008), 870–892; `arXiv:math/0610904`): For every origin-symmetric convex body $P \subset \mathbb{R}^d$, $\operatorname{vol}(P)\operatorname{vol}(P^\circ) \ge \gamma_d (\pi/4)^d \frac{4^d}{d!} = \gamma_d \frac{\pi^d}{d!}$ with $\gamma_d \ge 4/\pi > 1$, which implies unconditionally $\operatorname{vol}(P)\operatorname{vol}(P^\circ) \ge \pi^d / d!$.
- **Winter [Win26, Thm. 1 and Cor. 2]** (*A relation between Mahler volume and flag number for convex polytopes*, `arXiv:2610.09990v1`): Theorem 1 bounds the volume product of the difference body $\operatorname{vol}(P)\operatorname{vol}((P - P)^\circ)$ via flags; specializing to a centrally symmetric convex $d$-polytope $P$ (centered at $0$, so $P - P = 2P$, taking the polar in its affine span) gives Corollary 2: $\operatorname{vol}(P)\operatorname{vol}(P^\circ) \le \frac{2^d \mathcal{F}(P)}{(d!)^2}$. Combining Kuperberg [Kup08, Cor. 1.6] and Winter [Win26, Cor. 2] yields unconditionally
  $$
  \Phi(P) \;=\; \frac{\mathcal{F}(P)}{d!} \;\ge\; \left(\frac{\pi}{2}\right)^d. \tag{1}
  $$
- **Bondarenko–Poliakova [BP26]** (*Flags, faces and Kalai's $3^d$ conjecture*, `arXiv:2612.40105v1`, Dec. 24, 2026):
  - **Proposition A (p. 3)** already introduces the $3$-cut into $2$ co-vertex faces encoding and meet/join recovery of the $3$-cut chain, obtaining for $r = 4k$ the inequality $F_{0, 4k} \le N(P)^2 \binom{4k}{k,k,k,k}^{-1} \prod_{j=0}^3 F_{jk, (j+1)k}$.
  - **Marking Scheme and Disjointness (p. 3)**: Given a complete flag $C$ and a subset $M \subseteq \{1, \dots, r\}$, construct a sequence $\varnothing = X_0 \le X_1 \le \cdots \le X_r$ by setting $X_i = X_{i-1}$ if $i \notin M$, and choosing any cover $X_{i-1} \lessdot X_i \le C_i$ with $X_i \not\le C_{i-1}$ if $i \in M$ (such a cover exists whenever $[X_{i-1}, C_i]$ is atomistic). In both cases $X_{i-1} = X_i \wedge C_{i-1}$ (for $i \notin M$, $X_{i-1} \le C_{i-1}$ gives $X_i \wedge C_{i-1} = X_{i-1}$; for $i \in M$, $X_{i-1} \le X_i \wedge C_{i-1} < X_i$ and the cover relation force $X_i \wedge C_{i-1} = X_{i-1}$). Hence, for a **fixed** flag $C$, the terminal face $X_r$ uniquely determines the entire path $(X_0, \dots, X_r)$ and the marking set $M$, with $\operatorname{rk}(X_r) = |M|$. Letting $n(C, M)$ be the number of terminal faces produced by $M$ on $C$ and $n(M) := \operatorname{GM}_C n(C, M)$, the terminal face sets for distinct $M \neq M'$ on the same flag $C$ are pairwise disjoint. In particular, for any family $\mathcal{M}$ of marking sets of common size $s$, $\sum_{M \in \mathcal{M}} n(C, M) \le f_{[s]}(P)$; taking arithmetic then geometric means over $C$ gives
    $$
    \sum_{M \in \mathcal{M}} n(M) \;\le\; \frac{1}{\mathcal{F}(P)} \sum_C \sum_{M \in \mathcal{M}} n(C, M) \;\le\; f_{[s]}(P) \;\le\; N(P). \tag{2}
    $$
  - **Proposition C (p. 4, eq. (5))**: In an interval $[A, Y]$ of rank difference $m \ge 2$ equipped with positive weights $w_v > 0$ on its atoms $v$, setting $Z_J := \sum_{v \not\le J} w_v$ for coatoms $J$, a uniformly random complete flag $D$ of $[A, Y]$ with $V = D_1$, $B = D_{m-1}$, and $H = D_s$ ($1 \le s \le m$) satisfies
    $$
    \operatorname{GM}_D Z_B \;\ge\; \operatorname{GM}_D\!\left(w_V\, \frac{u(A, H)}{u(V, H)}\right). \tag{3}
    $$
    *Self-contained proof summary*: Flip interior elements of $D$ top-down ($i = m-1, \dots, 1$) across rank-$2$ diamonds; each flip is a bijection on flags. Inductively downward, if the flipped rank-$k$ element lay below $B$, then both rank-$k$ elements of the diamond would lie below $B$, forcing their join (the rank-$(k+1)$ element) below $B$, a contradiction; thus the final atom $V'$ satisfies $V' \not\le B$ while having the same marginal law as $V$. Putting $c_v := \min_{J \not\ge v} Z_J > 0$, we get $\operatorname{GM} Z_B \ge \operatorname{GM} c_{V'} = \operatorname{GM} c_V$. Starting from $G = H$ and greedily selecting a coatom $J \not\ge G$ minimizing $Z_J$ (feasible because coatoms meet to $A$), every atom $v \le G$ with $v \not\le J$ satisfies $c_v = Z_J$ (since any coatom avoiding $v$ also avoids $G$), so their $\sum w_v / c_v \le 1$; replacing $G \leftarrow G \wedge J$ strictly lowers rank at most $s$ times, giving $\sum_{v \le H} w_v / c_v \le s$. Conditional on $H$, $\mathbb{P}(V = v \mid H) = L(v, H)/L(A, H) = u(v, H)/(s\, u(A, H))$, so $\mathbb{E}[w_V u(A, H)/(c_V u(V, H)) \mid H] \le 1$, and AM–GM yields (3).
  - **Proposition B (stated p. 3, proved pp. 4–5)**: Inside the proof of Proposition B, Bondarenko–Poliakova establish the general single-step left-shift ratio: suppose $M$ contains $\{1, \dots, t-1\}$ and its next mark is $i > t$, and let $M' := (M \setminus \{i\}) \cup \{t\}$. Conditioning on $C_{t-1}$ and the upper tail $(C_i, \dots, C_r)$ fixes the positive completion weight $w_v$ from $X_i = v \gtrdot C_{t-1}$ (independent of the interior flag in $[C_{t-1}, C_i]$), yielding $n(C, M) = Z_{C_{i-1}}$ and $n(C, M') = w_{C_t}$. Applying (3) with any $q$ satisfying $t \le q < i$ (setting $s = q - t + 1$) and taking global geometric means gives
    $$
    \frac{n(M)}{n(M')} \;\ge\; \frac{F_{t-1, q}}{F_{t, q}}. \tag{4}
    $$
    (Disjointness (2) is always applied on each fixed flag to the **original** family $\mathcal{M}$ before taking means; (4) is then applied individually to each $n(M)$.)
  - **Global inequality, simplex-padding tensorization, and remarks**: Combining Propositions A–C at $r = 4k$ yields eq. (4) of [BP26, p. 3], $F_{0, 4k} \le N(P)^4 / \bigl[\binom{4k}{k,k,k,k}\binom{3k}{2k}^2\bigr]$; padding $P^{\times n}$ with a simplex factor ($h = 4$) removes divisibility restrictions to give Theorem 1 ($\Phi(P) \le N(P)^4 / (6\sqrt{3})^d$) and Corollary 1 ($N(P) > 2.01^d$). On p. 2, [BP26] report a dimension-weighted variant reaching $2.4^d$ conditional on the sharp symmetric Mahler bound $4^d/d!$; on p. 5, [BP26] assert a modification lowering the exponent on $N$ to $2$ (without an explicit constant or proof there).

### 1.2 Precise Delimitation of New Contributions

We do **not** claim novelty for the $3$-cut / $2$-face encoding, marking disjointness, left-shift ratio (4), or simplex-padding tensorization, all of which originate in [BP26]; we also note that single-step rank control can alternatively be viewed as applying the [BP26] marked-cover step along a terminal marked subchain. The specific additions of the present paper are:

1. **Arbitrary-depth recursive binary cut-chain compression with explicit exact rank control** (Lemma 1 and Theorem 1): compressing $2^\ell - 1$ interior cuts into $\ell$ co-vertex faces of exact prescribed rank vector $\mathbf{s}$ with explicit meet/join decoding, paired with full-prefix primal/dual marking families and fixed-rank terminal control $J_{\mathbf{s}} f_{[s]}^2$ (plus the cleanly separated surplus variant in Proposition 1A).
2. **Exact closed-form concave variational optimization for every $p = \ell + 2 \ge 3$** (Theorem 2 and Corollary 3(1)–(3)): solving the full multi-segment variational problem over all palindromic, non-palindromic, unequal-split, subdivided, and surplus profiles; sharpening $p = 4$ strictly above $6\sqrt{3}$; proving $p = 6$ is uniquely optimal within the binary-cut $N$-only family; and obtaining the unconditional Kuperberg–Winter bound $2.13284283 \le B_6 < 2.13284284$.
3. **Structural refinements and boundaries** (Propositions 4–5): the rank-weighted generating-function tensor inequality, the uniform full-face coupling proof of the cross-polytope antipodal barrier, and the explicit Eulerian lattice closure proof (filtered Möbius inversion and adjoined-bottom face-product lattice) contrasted with the rank-$3$ non-lattice Eulerian poset obstruction.

---

## 2. Rank-Controlled Lifting, Binary Cut-Chain Encoding, Fixed-Rank and Surplus Finite Inequalities, and Tensorization

### 2.1 Lemma 1 (Rank-Controlled Complement Lifting Without Modularity)

**Lemma 1.** *Let $\mathcal{L}$ be a finite graded lattice in which **every interval is atomistic** (that is, for every $A \le Y$ in $\mathcal{L}$, $Y$ equals the join of the atoms of $[A, Y]$). Then for any $X \le B \le D$ in $\mathcal{L}$, there exists $Y \in \mathcal{L}$ such that*
$$
Y \le D, \qquad Y \wedge B = X, \qquad Y \vee B = D, \qquad \operatorname{rk}(Y) = \operatorname{rk}(X) + \operatorname{rk}(D) - \operatorname{rk}(B).
$$

*Proof.* Choose any saturated chain $B = B_0 \lessdot B_1 \lessdot \cdots \lessdot B_h = D$, where $h := \operatorname{rk}(D) - \operatorname{rk}(B) \ge 0$. Set $X_0 := X$. If $h = 0$ then $B = D$ and $Y := X$ satisfies all four claims immediately. Inductively for $i = 1, \dots, h$, assume $X_{i-1} \le B_{i-1}$, $X_{i-1} \wedge B = X$, $X_{i-1} \vee B = B_{i-1}$, and $\operatorname{rk}(X_{i-1}) = \operatorname{rk}(X) + i - 1$. Since $X_{i-1} \le B_{i-1} < B_i$ and the interval $[X_{i-1}, B_i]$ is atomistic, not all atoms of $[X_{i-1}, B_i]$ can lie below $B_{i-1}$ (otherwise their join $B_i$ would lie below $B_{i-1}$, contradicting $B_{i-1} < B_i$). Pick any atom $X_i$ of $[X_{i-1}, B_i]$ (so $X_{i-1} \lessdot X_i \le B_i$) with $X_i \not\le B_{i-1}$. Then:
- $\operatorname{rk}(X_i) = \operatorname{rk}(X_{i-1}) + 1 = \operatorname{rk}(X) + i$;
- $X_{i-1} \le X_i \wedge B_{i-1} < X_i$ (strict since $X_i \not\le B_{i-1}$), and because $X_{i-1} \lessdot X_i$ is a cover relation, $X_i \wedge B_{i-1} = X_{i-1}$; hence $X_i \wedge B = (X_i \wedge B_{i-1}) \wedge B = X_{i-1} \wedge B = X$;
- $B_{i-1} = B \vee X_{i-1} < B \vee X_i \le B_i$ (strict since $X_i \not\le B_{i-1}$), and because $B_{i-1} \lessdot B_i$ is a cover relation, $B \vee X_i = B_i$.

No modular identity is used at any step, and the endpoints $X = B$ or $B = D$ hold verbatim. Setting $Y := X_h$ completes the induction. $\square$

**Remark 1.1 (Necessity of the interval-atomistic hypothesis: a $7$-element counterexample).** Bare global atomisticity of a finite graded lattice does **not** suffice for Lemma 1. Consider the intersection-closed family
$$
\mathcal{L}_7 := \bigl\{\varnothing,\; \{a\},\; \{b\},\; \{c\},\; \{a, b\},\; \{a, c\},\; \{a, b, c\}\bigr\}
$$
ordered by inclusion. Every element of $\mathcal{L}_7$ is a join of its atoms $\{a\}, \{b\}, \{c\}$, and all maximal chains have length $3$, so $\mathcal{L}_7$ is finite, graded, and globally atomistic. Yet for $X := \{b\} \le B := \{a, b\} \le D := \{a, b, c\}$, the interval $[X, D] = \{\{b\}, \{a, b\}, \{a, b, c\}\}$ has unique atom $\{a, b\} \neq D$ (so $[X, D]$ is not atomistic), and there is no element $Y \in \mathcal{L}_7$ satisfying $Y \le D$, $Y \wedge B = X$, and $Y \vee B = D$.

---

### 2.2 Theorem 1 (Lossless Binary Cut-Chain Encoding and Exact Fixed-Rank Finite Inequality)

**Theorem 1.** *Let $\mathcal{L}$ be a finite graded Eulerian lattice of rank $r \ge 2$ (such as $\mathcal{L}(P)$ for a convex $d$-polytope $P$, $r = d + 1$). Fix an integer $\ell \ge 1$, put $b := 2^\ell$, and choose strictly increasing cut ranks $0 = e_0 < e_1 < \cdots < e_b = r$ with segment lengths $l_i := e_i - e_{i-1} \ge 1$ (so $r \ge b$).*

1. ***Deterministic Lossless Encoding of $2^\ell - 1$ Interior Cuts into $\ell$ Co-Vertex Faces***: *Define recursively the rank vector $\mathbf{s} = (s_1, \dots, s_\ell)$ by $s_1 := \sum_{j=0}^{b/2 - 1} l_{2j+1}$ (sum of odd-indexed segment lengths) and, for $\ell \ge 2$, $(s_2, \dots, s_\ell)$ as the rank vector for the coarsened $2^{\ell-1}$-segment profile $(l_1 + l_2, l_3 + l_4, \dots, l_{b-1} + l_b)$. Fix any linear order on $\mathcal{L}$. Given any cut chain $\varnothing = D_0 < D_1 < \cdots < D_b = \hat{1}$ with $\operatorname{rk}(D_i) = e_i$:*
   - *Set $X^{(0)} := D_1$. For $j = 1, \dots, b/2 - 1$, apply Lemma 1 to $X^{(j-1)} \le D_{2j} \le D_{2j+1}$ (breaking ties by the fixed linear order) to obtain $X^{(j)} \le D_{2j+1}$ satisfying*
     $$
     X^{(j)} \wedge D_{2j} = X^{(j-1)}, \qquad X^{(j)} \vee D_{2j} = D_{2j+1}, \qquad \operatorname{rk}(X^{(j)}) = \operatorname{rk}(X^{(j-1)}) + l_{2j+1}.
     $$
     *Output $Y_1 := X^{(b/2 - 1)}$, which has exact rank $s_1$ and satisfies $D_1 \le Y_1$.*
   - *If $\ell = 1$ ($b = 2$), output $(Y_1) = (D_1)$. If $\ell \ge 2$, recursively encode the even subchain $D_0 < D_2 < D_4 < \cdots < D_b$ into $(Y_2, \dots, Y_\ell)$.*

   *Then every $Y_k$ has exact rank $s_k$, their common meet contains $D_1 \neq \hat{0}$ (so $\bigwedge_{k=1}^\ell Y_k \neq \hat{0}$), and the map $(D_1, \dots, D_{b-1}) \mapsto (Y_1, \dots, Y_\ell)$ is **injective**, with explicit deterministic inverse decoding: first recursively decode $(D_2, D_4, \dots, D_{b-2})$ from $(Y_2, \dots, Y_\ell)$; then set $X := Y_1$ and for $j = b/2 - 1, \dots, 1$ descending, recover $D_{2j+1} = X \vee D_{2j}$ and update $X \leftarrow X \wedge D_{2j}$; finally recover $D_1 = X$.*
2. ***Exact Fixed-Rank Finite Cut-and-Marking Inequality***: *Choose any split index $a \in \{1, \dots, b - 1\}$ and set $s := e_a \in \{1, \dots, r - 1\}$. Define the primal fixed-rank full-prefix valid marking count*
   $$
   K_L := \sum_{\mathbf{j}} \left(\prod_{i=1}^{a} \binom{l_i}{j_i}\right) \binom{r - s}{s - \sum_{i=1}^a j_i},
   $$
   *summed over all integer tuples $(j_1, \dots, j_a)$ with $0 \le j_i \le l_i$ and $\sum_{h=1}^i j_h \le e_{i-1}$ for every $1 \le i \le a$ (so in particular $j_1 = 0$; out-of-range binomials vanish). Define $K_R$ by the identical formula applied to the reversed length vector $(l_b, l_{b-1}, \dots, l_1)$ with split index $b - a$ and split rank $r - s$. Let $J_{\mathbf{s}}(\mathcal{L})$ denote the number of ordered $\ell$-tuples $(Y_1, \dots, Y_\ell) \in \mathcal{L}^\ell$ with $\operatorname{rk}(Y_k) = s_k$ and $\bigwedge_{k=1}^\ell Y_k \neq \hat{0}$. Then*
   $$
   \frac{\mathcal{F}(\mathcal{L})}{r!}\, D_r \;\le\; J_{\mathbf{s}}(\mathcal{L})\, f_{[s]}(\mathcal{L})^2 \;\le\; N(\mathcal{L})^{\ell + 2}, \qquad D_r := \binom{r}{l_1, \dots, l_b} K_L K_R. \tag{5}
   $$

*Proof.* By Proposition 5 below, every interval of a finite graded Eulerian lattice is both atomistic and coatomistic, and every rank-$2$ interval is a diamond, so Lemma 1, (2), (3), and (4) all apply to $\mathcal{L}$ and to its dual $\mathcal{L}^\circ$.

(1) Just before step $j$, $X^{(j-1)} \le D_{2j-1} < D_{2j} < D_{2j+1}$, so $X^{(j-1)} \le D_{2j} \le D_{2j+1}$ is a valid input to Lemma 1. Inductively, $\operatorname{rk}(X^{(j)}) = l_1 + l_3 + \cdots + l_{2j+1}$ and $D_1 = X^{(0)} \le X^{(1)} \le \cdots \le X^{(b/2-1)} = Y_1$, giving $\operatorname{rk}(Y_1) = s_1$. By recursion on the even subchain (whose first interior cut is $D_2 \ge D_1$), every $Y_k$ has rank $s_k$ and satisfies $Y_k \ge D_2 \ge D_1$ for $k \ge 2$, whence $\bigwedge_{k=1}^\ell Y_k \ge D_1 > \hat{0}$. Descending from $j = b/2 - 1$ to $1$, the defining equations $X^{(j)} \vee D_{2j} = D_{2j+1}$ and $X^{(j)} \wedge D_{2j} = X^{(j-1)}$ recover $(D_{2j+1}, X^{(j-1)})$ uniquely from $(X^{(j)}, D_{2j})$, ending at $X^{(0)} = D_1$; hence the map is injective (though not necessarily surjective onto all rank-$\mathbf{s}$ co-vertex tuples).

(2) For each complete flag $C$, let $T(C) := \prod_{i=1}^b L(C_{e_{i-1}}, C_{e_i})$ be the number of complete flags sharing the cut chain $(C_{e_1}, \dots, C_{e_{b-1}})$. Summing $1/T(C)$ over all flags counts each realized cut chain exactly once, so AM–GM and part (1) yield
$$
\frac{\mathcal{F}(\mathcal{L})}{\operatorname{GM}_C T(C)} \;\le\; \sum_{C} \frac{1}{T(C)} = \#\{\text{realized cut chains}\} \;\le\; J_{\mathbf{s}}(\mathcal{L}).
$$
Dividing by $r!$ and writing $\operatorname{GM}_C T(C) = (\prod_{i=1}^b l_i!) \prod_{i=1}^b F_{e_{i-1}, e_i}$ gives
$$
F_{0, r} \binom{r}{l_1, \dots, l_b} \;\le\; J_{\mathbf{s}}(\mathcal{L}) \prod_{i=1}^b F_{e_{i-1}, e_i}.
$$
Next, let $\mathcal{M}_L$ be the family of all $s$-element subsets $M \subseteq \{1, \dots, r\}$ whose intersection counts $j_i := |M \cap (e_{i-1}, e_i]|$ ($1 \le i \le a$) satisfy $\sum_{h=1}^i j_h \le e_{i-1}$ for every $1 \le i \le a$. Clearly $|\mathcal{M}_L| = K_L$. Write $M = \{i_1 < i_2 < \cdots < i_s\}$. For any $t \in (e_{i-1}, e_i]$ ($1 \le i \le a$), the number of marks of $M$ in $[1, e_i]$ is $\sum_{h=1}^i j_h \le e_{i-1} < t$, so the $t$-th mark satisfies $i_t > e_i \ge t$. Shifting $i_1, i_2, \dots, i_s$ leftwards in order to $1, 2, \dots, s$—at step $t$, the first $t - 1$ marks already occupy $\{1, \dots, t-1\}$ while $i_t$ has not moved—and invoking (4) with $q = e_i$ for each $t \in (e_{i-1}, e_i]$ telescopes segment-by-segment (using $n(\{1, \dots, s\}) = 1$, since $X_r = C_s$ uniquely) to give
$$
n(M) \;\ge\; \prod_{i=1}^a \prod_{t = e_{i-1}+1}^{e_i} \frac{F_{t-1, e_i}}{F_{t, e_i}} \;=\; \prod_{i=1}^a F_{e_{i-1}, e_i}.
$$
Applying disjointness (2) to the **original** $s$-element family $\mathcal{M}_L$ yields $K_L \prod_{i=1}^a F_{e_{i-1}, e_i} \le f_{[s]}(\mathcal{L})$. Passing to the dual Eulerian lattice $\mathcal{L}^\circ$ reverses uniform complete flags and replaces rank $h$ by $r - h$ (sending strictly interior split rank $r - s$ to $s$, so $f_{[r-s]}(\mathcal{L}^\circ) = f_{[s]}(\mathcal{L})$), giving $K_R \prod_{i=a+1}^b F_{e_{i-1}, e_i} \le f_{[s]}(\mathcal{L})$. Multiplying the three inequalities establishes (5). $\square$

---

### 2.3 Proposition 1A (Surplus-Marking Finite Inequality and Fixed-Rank Obstruction)

Because Theorem 2 also encompasses surplus markings ($|M| \ge s$ instead of $|M| = s$), we state and prove the finite surplus inequality separately from (5), highlighting why the single-rank factor $f_{[s]}(\mathcal{L})$ does not survive.

**Proposition 1A.** *Under the hypotheses of Theorem 1, let $\mathcal{M}_L^{\mathrm{surp}}$ be the family of all subsets $M \subseteq \{1, \dots, r\}$ of size $|M| \ge s$ whose first-$a$-segment intersection counts $j_i := |M \cap (e_{i-1}, e_i]|$ satisfy $\sum_{h=1}^i j_h \le e_{i-1}$ for all $1 \le i \le a$. Its cardinality is the upper-tail binomial sum*
$$
K_L^{\mathrm{surp}} := \sum_{\mathbf{j}} \left(\prod_{i=1}^{a} \binom{l_i}{j_i}\right) \sum_{k = s - \sum_{i=1}^a j_i}^{r - s} \binom{r - s}{k},
$$
*and $K_R^{\mathrm{surp}}$ is defined identically on the reversed profile $(l_b, \dots, l_1)$ with split index $b - a$. Put $D_r^{\mathrm{surp}} := \binom{r}{l_1, \dots, l_b} K_L^{\mathrm{surp}} K_R^{\mathrm{surp}}$. Then:*
1. ***Valid Finite Surplus Bound***:
   $$
   \frac{\mathcal{F}(\mathcal{L})}{r!}\, D_r^{\mathrm{surp}} \;\le\; J_{\mathbf{s}}(\mathcal{L})\, N(\mathcal{L})^2 \;\le\; N(\mathcal{L})^{\ell + 2}. \tag{5s}
   $$
2. ***Non-Applicability of the Single-Rank Factor $f_{[s]}$***: *Replacing $N(\mathcal{L})$ by $f_{[s]}(\mathcal{L})$ in (5s) is false in general. Explicitly, in the rank-$5$ Boolean lattice $B_5 = \mathcal{L}(\Delta_4)$ with $a = 1$ and $l_1 = 1$ ($s = 1$), $\mathcal{M}_L^{\mathrm{surp}}$ consists of all $15$ nonempty subsets of $\{2, 3, 4, 5\}$; on every complete flag $C$, each produces one distinct nonempty terminal face (with ranks spanning $1, 2, 3, 4$), so $\sum_{M \in \mathcal{M}_L^{\mathrm{surp}}} n(M) = 15 > 5 = f_{[1]}(B_5)$, whereas $15 \le 31 = N(B_5)$.*

*Proof.* (1) Write any $M \in \mathcal{M}_L^{\mathrm{surp}}$ as $M = \{i_1 < i_2 < \cdots < i_{|M|}\}$ with $|M| \ge s$. The prefix constraint $\sum_{h=1}^i j_h \le e_{i-1}$ still forces $i_t > e_i \ge t$ for every $t \in (e_{i-1}, e_i]$ ($1 \le i \le a$). Shift **only the first $s$ marks** $i_1, \dots, i_s$ leftwards into $\{1, \dots, s\}$ using (4) with $q = e_i$; the remaining marks $i_{s+1} < \cdots < i_{|M|}$ stay untouched to the right of $i_t$ throughout. This yields $M^* = \{1, \dots, s\} \cup \{i_{s+1}, \dots, i_{|M|}\}$ and $n(M) \ge n(M^*) \prod_{i=1}^a F_{e_{i-1}, e_i}$. For every flag $C$, starting from $X_s = C_s$ and repeatedly invoking interval atomisticity at each remaining mark $i_u > s$ guarantees **at least one** valid completion (though not necessarily exactly one), so $n(C, M^*) \ge 1$ and $n(M^*) \ge 1$. Because distinct sets $M \neq M' \in \mathcal{M}_L^{\mathrm{surp}}$ still produce pairwise disjoint nonempty terminal face sets on each fixed flag $C$ (as $X_r$ recovers the entire path and $M$, and $\operatorname{rk}(X_r) = |M| \ge s \ge 1$), summing over the variable terminal ranks $\in [s, r]$ gives $\sum_{M \in \mathcal{M}_L^{\mathrm{surp}}} n(C, M) \le N(\mathcal{L})$. Taking arithmetic then geometric means yields $K_L^{\mathrm{surp}} \prod_{i=1}^a F_{e_{i-1}, e_i} \le N(\mathcal{L})$, and duality gives $K_R^{\mathrm{surp}} \prod_{i=a+1}^b F_{e_{i-1}, e_i} \le N(\mathcal{L})$. Multiplying by the cut-chain inequality of Theorem 1 proves (5s).

(2) In $B_5$, every marked step has a unique upward cover, so $n(C, M) = 1$ for all $C$ and $M$, and $F_{0, 1} = 1$. With $l_1 = 1$, $j_1 = 0$ leaves all $2^4 - 1 = 15$ nonempty subsets of $\{2, 3, 4, 5\}$ in $\mathcal{M}_L^{\mathrm{surp}}$ (producing $4, 6, 4, 1$ faces of ranks $1, 2, 3, 4$ respectively), exceeding $f_{[1]}(B_5) = 5$. $\square$

---

### 2.4 Lemma 2 (Cartesian Tensorization to Arbitrary Dimension $d \ge 1$)

**Lemma 2** (generalizing the $h = 4$ simplex-padding device of [BP26]). *Suppose a rational cut-and-marking profile with common denominator $h \ge 1$ achieves exponential growth $D_R^{1/R} \to C$ (or $(D_R^{\mathrm{surp}})^{1/R} \to C$) along ranks $R$ divisible by $h$, under (5) or (5s) with the $N$-only upper bound $N^{\ell + 2}$. Then for **every** convex $d$-polytope $P$ ($d \ge 1$, with no divisibility hypothesis on $d + 1$ and no symmetry hypothesis on $P$),*
$$
\Phi(P) = \frac{\mathcal{F}(P)}{d!} \;\le\; \frac{N(P)^{\ell + 2}}{C^d}. \tag{6}
$$

*Proof.* For any integer $m \ge 1$, set $n := h m$ and form the Cartesian product $Q_m := P^{\times n} \times \Delta_{h-1}$, where $\Delta_{h-1}$ is the $(h - 1)$-simplex (rank $h$, $N(\Delta_{h-1}) = 2^h - 1$, $\mathcal{F}(\Delta_{h-1}) = h!$, $\Phi(\Delta_{h-1}) = h$, including $h = 1$ where $\Delta_0$ is a point). Then $\operatorname{rk}(Q_m) = R_m := n d + h = h(m d + 1)$ is divisible by $h$. Nonempty faces of a Cartesian product are Cartesian products of nonempty faces, so $N(Q_m) = N(P)^n (2^h - 1)$; complete flags of $P_1 \times P_2$ choose a starting pair of vertices and interleave $\dim P_1$ and $\dim P_2$ rank-increasing steps, giving $\mathcal{F}(P_1 \times P_2) = \binom{\dim P_1 + \dim P_2}{\dim P_1}\mathcal{F}(P_1)\mathcal{F}(P_2)$ and hence $\Phi(Q_m) = h \Phi(P)^n$. Applying (5) (or (5s)) to $Q_m$ yields
$$
\frac{h \Phi(P)^n}{R_m}\, D_{R_m} \;\le\; \bigl(N(P)^n (2^h - 1)\bigr)^{\ell + 2}.
$$
Taking $n$-th roots and letting $m \to \infty$ (so $R_m / n = d + h/n \to d$, $(h / R_m)^{1/n} \to 1$, and $(2^h - 1)^{(\ell + 2)/n} \to 1$) gives $\Phi(P) C^d \le N(P)^{\ell + 2}$. By continuity of the variational entropy functional and density of rational points in the compact rational polytopes of feasible profiles (made precise in Section 3), (6) extends to the supremum $C_p$ over all continuous feasible profiles. $\square$

---

## 3. Exact Concave Variational Solution Over All Cut Profiles

Fix $\ell \ge 2$, $p := \ell + 2$, $b := 2^\ell$, and $m := b/2 = 2^{\ell - 1} \ge 2$. Write $H((a_i)) := -\sum a_i \log a_i$ (natural logarithm, $0 \log 0 := 0$) and $h(x) := H(x, 1 - x)$ on $[0, 1]$, extended to boundary faces by perspective continuity ($0 \cdot h(0/0) := 0$). For the surplus variant, define the upper-tail binary entropy
$$
g(x) := \begin{cases} \log 2, & 0 \le x \le \tfrac{1}{2}, \\ h(x), & \tfrac{1}{2} < x \le 1, \end{cases}
$$
which is continuous, non-increasing, and concave on $[0, 1]$ (with $g'(x) = 0$ on $(0, 1/2)$ and $g'(x) = \log\frac{1-x}{x} < 0$ on $(1/2, 1)$).

**Feasible domain as a finite union of compact rational polytopes.** For fixed $b = 2^\ell$ and each split index $a \in \{1, \dots, b - 1\}$, normalize total rank to $1$ and parametrize segment $i$ on the left ($1 \le i \le a$) by $(u_i^L, v_i^L) \ge 0$ (unmarked and primal-marked masses, $x_i^L := u_i^L + v_i^L$) and segment $j$ on the right ($1 \le j \le b - a$, indexed from the outer right end inward) by $(u_j^R, v_j^R) \ge 0$ ($x_j^R := u_j^R + v_j^R$), with left/right totals $L := \sum_{i=1}^a x_i^L$, $R := \sum_{j=1}^{b-a} x_j^R$, $L + R = 1$, unmarked totals $U_L := \sum_{i=1}^a u_i^L$, $U_R := \sum_{j=1}^{b-a} u_j^R$, $U := U_L + U_R$, and marked totals $V_L := L - U_L$, $V_R := R - U_R$, $V := V_L + V_R = 1 - U$. The linear prefix and opposite-side capacity inequalities
$$
\sum_{h=1}^i v_h^L \le \sum_{h=1}^{i-1} x_h^L \;\; (1 \le i \le a), \qquad
\sum_{h=1}^j v_h^R \le \sum_{h=1}^{j-1} x_h^R \;\; (1 \le j \le b - a), \qquad
U_L \le R, \qquad U_R \le L
$$
define a compact convex **rational polytope** $\mathcal{P}_{b, a}$ (equivalently, $\sum_{h=1}^i v_h^L \le \sum_{h=1}^{i-1} (u_h^L + v_h^L) \iff v_i^L \le \sum_{h=1}^{i-1} u_h^L$, and similarly $v_j^R \le \sum_{h=1}^{j-1} u_h^R$; in particular $v_1^L = v_1^R = 0$). Across all allowed splits, the continuous feasible set is the **finite union** $\bigcup_{a=1}^{b-1} \mathcal{P}_{b, a}$. For fixed $b$, the number of integer compositions $(j_1, \dots, j_a)$ is bounded polynomially by $(r + 1)^b$. By Stirling's approximation, every sequence of integer profiles has $\limsup D_r^{1/r}$ bounded above by the maximum of the continuous entropy functional over the real closure $\bigcup_{a=1}^{b-1} \mathcal{P}_{b, a}$, and conversely every rational point of any $\mathcal{P}_{b, a}$ (including rational points on tight constraint faces such as $v_2 = u_1$) achieves its continuous entropy rate along multiples of its common denominator $h$. Since rational points are dense in every rational polytope and every rational face thereof, the limiting integer-profile rate $\limsup_{r \to \infty} \max D_r^{1/r}$ equals the exact maximum of the continuous objective over $\bigcup_{a=1}^{b-1} \mathcal{P}_{b, a}$ (and identically for $D_r^{\mathrm{surp}}$ with $h$ replaced by $g$ on the two opposite-side fills).

### Theorem 2 (Exact Closed-Form Variational Optimum Over All Cut Profiles and Surplus Markings)

**Theorem 2.** *For every $\ell \ge 2$ ($m = 2^{\ell - 1} \ge 2$, $p = \ell + 2$), let $t \in (1, 4/3)$ be the unique positive root of the quartic*
$$
P_m(t) := (m - 2)t^4 + t^3 - t - (m - 1) = 0, \qquad Z := m - 1 + 2t + (m - 2)t^2. \tag{7}
$$
*Then over **all** binary-cut profiles with at most $2^\ell$ segments—allowing arbitrary non-palindromic lengths, arbitrary split index $a \in \{1, \dots, 2^\ell - 1\}$, unequal left/right totals $L \neq R$, full valid prefix sums $K_L, K_R$, and surplus markings ($D_r^{\mathrm{surp}}$)—the exact limiting exponential rate equals*
$$
C_{\ell + 2} \;=\; \frac{2 Z (1 + t^2)}{t^2}, \tag{8}
$$
*and is attained by the balanced mirror profile ($L = R = 1/2$, $a = m$) with half-normalized segment masses ($u_i$ unmarked, $v_i$ marked, $x_i = u_i + v_i$ on each half):*
$$
v_1 = 0, \qquad u_1 = v_2 = \frac{t}{Z}, \qquad u_i = \frac{1}{Z} \;\; (2 \le i \le m), \qquad v_i = \frac{t^2}{Z} \;\; (3 \le i \le m). \tag{9}
$$

*Proof.*
**Step 1 (Existence, uniqueness, and feasibility of the mirror solution).** Since $m \ge 2$, $P_m(t)$ has positive leading coefficient(s) followed by negative terms, i.e., exactly one sign change; by Descartes' rule of signs, $P_m$ has a unique positive root $t$. Evaluating at $1$ and $4/3$ gives
$$
P_m(1) = -1 < 0, \qquad P_m\!\left(\tfrac{4}{3}\right) = (m - 2)\frac{256}{81} + \frac{64}{27} - \frac{4}{3} - (m - 1) = \frac{175(m - 2) + 3}{81} > 0,
$$
so $1 < t < 4/3$, and in particular $t^2 < 16/9 < 2 < t + 1$. For the half-normalized masses (9), $\sum_{i=1}^m (u_i + v_i) = Z^{-1}(t + (m - 1) + t + (m - 2)t^2) = 1$, total half-unmarked mass is $U = (t + m - 1)/Z$, total half-marked mass is $V = (t + (m - 2)t^2)/Z$, and
$$
t^2 V - U = \frac{t^2\bigl(t + (m - 2)t^2\bigr) - (t + m - 1)}{Z} = \frac{P_m(t)}{Z} = 0,
$$
so $U/V = t^2$, whence $U = \frac{t^2}{1 + t^2} \in (\frac{1}{2}, 1)$ and $V = \frac{1}{1 + t^2}$. All prefix constraints $v_i \le \sum_{h < i} u_h$ hold: $v_1 = 0$, $v_2 = u_1$ (tight), and for $3 \le i \le m$, $Z v_i = t^2 < t + 1 \le t + (i - 2) = Z \sum_{h < i} u_h$ (strictly slack).

**Step 2 (Global KKT optimality for all interior splits $a \ge 2$ and $b - a \ge 2$, fixed-rank and surplus).** On $\mathcal{P}_{b, a}$, the multinomial gives $H((x_i^L), (x_j^R))$, the same-side binomials give $\sum_{i=1}^a x_i^L h(v_i^L / x_i^L) + \sum_{j=1}^{b-a} x_j^R h(v_j^R / x_j^R)$, and the two independent opposite-side fills request $L - V_L = U_L$ marks out of $R$ (primal) and $R - V_R = U_R$ marks out of $L$ (dual). By the chain rule for Shannon entropy, the first three terms combine identically into the single joint cell entropy $H(\mathbf{u}^L, \mathbf{v}^L, \mathbf{u}^R, \mathbf{v}^R)$. Hence the fixed-rank log-objective is
$$
\Phi_{\mathrm{fix}} = H(\mathbf{u}^L, \mathbf{v}^L, \mathbf{u}^R, \mathbf{v}^R) + R\, h\!\left(\frac{U_L}{R}\right) + L\, h\!\left(\frac{U_R}{L}\right),
$$
and the surplus log-objective is
$$
\Phi_{\mathrm{surp}} = H(\mathbf{u}^L, \mathbf{v}^L, \mathbf{u}^R, \mathbf{v}^R) + R\, g\!\left(\frac{U_L}{R}\right) + L\, g\!\left(\frac{U_R}{L}\right).
$$
By concavity of $h$ and $g$ (Jensen's inequality with weights $R + L = 1$),
$$
R\, h\!\left(\frac{U_L}{R}\right) + L\, h\!\left(\frac{U_R}{L}\right) \;\le\; h(U), \qquad
R\, g\!\left(\frac{U_L}{R}\right) + L\, g\!\left(\frac{U_R}{L}\right) \;\le\; g(U),
$$
with equality when $L = R = 1/2$ and $U_L = U_R = U/2$ (in general for surplus, $R g(U_L/R) + L g(U_R/L) \le g(U)$ is an inequality, not an identity). Now relax all prefix inequalities except $v_1^L = v_1^R = 0$, $v_2^L \le u_1^L$, and $v_2^R \le u_1^R$. Because $a \ge 2$ and $b - a \ge 2$, the relaxed problem depends **only** on the total slot counts: $b = 2m$ unmarked slots ($u_1^L, u_1^R$ plus $2m - 2$ free unmarked slots) and $b - 2 = 2m - 2$ marked slots ($v_2^L, v_2^R$ plus $2m - 4$ free marked slots, where $2m - 4 = 0$ when $m = 2$), subject only to $v_2^L \le u_1^L$ and $v_2^R \le u_1^R$. Both relaxed upper-bound functionals
$$
\mathcal{J}_{\mathrm{fix}} := H(\mathbf{u}, \mathbf{v}) + h(U), \qquad \mathcal{J}_{\mathrm{surp}} := H(\mathbf{u}, \mathbf{v}) + g(U)
$$
are strictly concave on the simplex (since $H$ is strictly concave and $h, g$ are concave). At the halved mirror candidate ($\frac{1}{2} u_i, \frac{1}{2} v_i$ on each side), we have $U = \frac{t^2}{1 + t^2} > \frac{1}{2}$, so $g(U) = h(U)$ and $g'(U) = h'(U) = \log(V/U) = -2 \log t$. Computing partial derivatives at this point (valid for both $\mathcal{J}_{\mathrm{fix}}$ and $\mathcal{J}_{\mathrm{surp}}$):
- For every free unmarked slot $u = 1/(2Z)$: $\partial \mathcal{J} / \partial u = -1 - \log\frac{1}{2Z} - 2 \log t = -1 + \log(2Z) - 2 \log t =: \Lambda$;
- For every free marked slot $v = t^2/(2Z)$ (present for $m \ge 4$): $\partial \mathcal{J} / \partial v = -1 - \log\frac{t^2}{2Z} = \Lambda$;
- For the two tied pairs $(u_1^L, v_2^L)$ and $(u_1^R, v_2^R)$ at value $t/(2Z)$: $\partial \mathcal{J}/\partial u_1 = \Lambda - \log t$ and $\partial \mathcal{J}/\partial v_2 = \Lambda + \log t$.

For every feasible perturbation $(\delta \mathbf{u}, \delta \mathbf{v})$ with $\sum(\delta u + \delta v) = 0$, the first-order directional derivative satisfies
$$
\delta \mathcal{J} \;=\; \log t \cdot \bigl(\delta(v_2^L - u_1^L) + \delta(v_2^R - u_1^R)\bigr) \;\le\; 0,
$$
since $v_2^L = u_1^L$, $v_2^R = u_1^R$, and $\log t > 0$. By strict concavity, the halved mirror candidate is the unique global maximizer of both $\mathcal{J}_{\mathrm{fix}}$ and $\mathcal{J}_{\mathrm{surp}}$; moreover, at this point Jensen's inequality is tight ($L = R = 1/2$, $U_L = U_R = U/2$), and every discarded prefix constraint holds in the balanced ordering $a = m$. (In fact, moving $k$ free paired slots between right and left shifts $U_L$ by $k/(2Z)$ and $R$ by $-k(1 + t^2)/(2Z)$, so the Jensen equality $U_L = R U$ forces $k = 0$ and uniquely selects $a = m$.) Evaluating the objective at (9): the equal tied entries $(t/(2Z), t/(2Z))$ split their $-\frac{2t}{2Z}\log t$ contribution across the two types, giving cell entropy $\log(2Z) - 2V \log t$ and binary fill entropy $\log(1 + t^2) - 2U \log t$; summing with $U + V = 1$ yields
$$
\log C_{\ell + 2} = \log(2Z) + \log(1 + t^2) - 2(U + V)\log t = \log\frac{2Z(1 + t^2)}{t^2}.
$$

**Step 3 (Elimination of extreme one-segment splits $a = 1$ or $b - a = 1$, and of $< 2^\ell$ segments).** By symmetry assume $a = 1$ and $b - a = M := 2m - 1$. Consider labelled words of length $r$ where each position chooses a segment label in $\{0, 1, \dots, M\}$ together with its membership bits $(p_i, q_i) \in \{0, 1\}^2$ in the primal and dual mark sets, dropping all prefix constraints except $p_i = 0$ on label $0$ (first left segment) and $q_i = 0$ on label $M$ (first right segment). For any positive weights $A, B > 0$, assign each position weight $A^{p_i - \mathbf{1}_{\text{left}}} B^{q_i - \mathbf{1}_{\text{right}}}$. Fixing label multiplicities produces the multinomial factor while the primal and dual mark choices factor independently; exact configurations carry total weight $A^0 B^0 = 1$, and surplus configurations carry weight $\ge 1$ whenever $A, B \ge 1$. Summing over all $r$-letter words proves $D_r \le D_r^{\mathrm{surp}} \le W(A, B)^r$, where the single-letter generating sum is
$$
W(A, B) := \frac{1 + B}{A} + \frac{(1 + A)\bigl(1 + (M - 1)(1 + B)\bigr)}{B}.
$$
Setting $A = 1, B = 3$ gives $W(1, 3) = 4 + \frac{2(4M - 3)}{3} = \frac{8M}{3} + 2$ (specifically $10$, $62/3$, and $42$ for $m = 2, 4, 8$). For $m = 2$ ($M = 3$), $W(1, 3) = 10 < 11.45 < C_4$. For $m \ge 4$ ($M \ge 7$), $W(1, 3) = \frac{8M}{3} + 2 < 3M$; meanwhile, placing equal mass $1/M$ on all $2m - 1 = M$ nonzero cells of a balanced mirror half gives a feasible profile with $U = m/M \in (1/2, 2/3]$, achieving $C_{\ell+2} \ge 2M \exp(h(m/M)) \ge 2M \exp(h(2/3)) = 2M \cdot 3 / 4^{1/3} > 3M$ (since $2 > 4^{1/3} \iff 8 > 4$). Thus $a = 1$ (and symmetrically $b - a = 1$) is strictly suboptimal for every $m \ge 2$.

Finally, if a profile has fewer than $b = 2^\ell$ positive segments and total rank $r \ge b$, some segment $[c, d]$ has length $d - c \ge 2$ and can be subdivided at an interior integer $v \in (c, d)$. For any previously valid primal marking set $M$, the cumulative mark count through $v$ is at most the count through $d$, which is at most $c$, and the count through $d$ is at most $c < v$ (and if $[c, d]$ is the very first segment, $M$ has no marks in $[c, d]$, so both new pieces remain unmarked); the reversed dual schedule obeys the identical inclusion, while the multinomial multiplies by $\binom{d - c}{v - c} \ge 2$. Hence subdivision never decreases $D_r$ or $D_r^{\mathrm{surp}}$ whenever $r \ge b$ (which holds automatically in the asymptotic $r \to \infty$ limit for fixed $b$). $\square$

---

## 4. Concrete Consequences, $p = 6$ Uniqueness, and Exact Rational Certificates

### Corollary 3 (Sharpened Same-Power $p = 4$ Bound, Optimal $p = 6$ Unconditional Bound, and Family-Wide Uniqueness)

**Corollary 3.**
1. ***Same-Power ($p = 4$) Improvement and Rational Witness***: *At $\ell = 2$ ($m = 2$, $3$ cuts), (7) simplifies to the cubic $t^3 - t - 1 = 0$ (the plastic constant $t \approx 1.324717957$), giving $Z = 1 + 2t$ and*
   $$
   C_4 = \frac{2(1 + 2t)(1 + t^2)}{t^2}, \qquad 11.45806307 \;\le\; C_4 \;<\; 11.45806308.
   $$
   *Equivalently, setting $x := u_1 = \frac{t}{1 + 2t}$ solves the fixed-block cubic $f(x) := 5x^3 - 8x^2 + 5x - 1 = 0$ via the exact polynomial identity*
   $$
   (1 + 2t)^3\, f\!\left(\frac{t}{1 + 2t}\right) \;=\; t^3 - t - 1
   $$
   *(where $f'(x) = 15x^2 - 16x + 5 > 0$ on $\mathbb{R}$, $f(1/3) = -1/27 < 0$, and $x_* = \frac{t}{1 + 2t} \approx 0.362992525$). Choosing the explicit rational mirror half-masses $(u_1, u_2, v_2) = (4, 3, 4)/11$ ($v_1 = 0$, $U = 7/11$) gives the concrete rational witness*
   $$
   C_{\mathrm{rat}} := 2 \exp\!\Bigl(H\!\left(\tfrac{4}{11}, \tfrac{3}{11}, \tfrac{4}{11}\right) + h\!\left(\tfrac{7}{11}\right)\Bigr) = \left(\frac{11^{22}}{2^{13} \cdot 3^3 \cdot 7^7}\right)^{1/11} \approx 11.4580050,
   $$
   *which satisfies the exact integer inequalities $(6\sqrt{3})^{22} = 108^{11} < C_{\mathrm{rat}}^{22} < C_4^{22}$ and $(\pi C_{\mathrm{rat}}/2)^{1/4} > 2.0597$. Consequently, every convex $d$-polytope ($d \ge 1$) satisfies $\Phi(P) \le N(P)^4 / C_4^d$, strictly improving [BP26, Thm. 1] at the exact same fourth power, and every centrally symmetric convex $d$-polytope satisfies unconditionally $N(P) \ge B_4^d$ with $2.05971803 \le B_4 < 2.05971804$.*
2. ***Optimal $p = 6$ ($\ell = 4$, $15$ Cuts in $4$ Co-Vertex Faces) Unconditional Bound***: *At $\ell = 4$ ($m = 8$), $t \in (1, 4/3)$ is the unique positive root of $6t^4 + t^3 - t - 7 = 0$ and*
   $$
   C_6 = \frac{2(7 + 2t + 6t^2)(1 + t^2)}{t^2}, \qquad 59.92847844 \;\le\; C_6 \;<\; 59.92847845.
   $$
   *Hence **every** convex $d$-polytope ($d \ge 1$) satisfies $\Phi(P) \le N(P)^6 / C_6^d$, and combining with (1) (Kuperberg 2008 + Winter 2026 only) proves that **every centrally symmetric convex $d$-polytope ($d \ge 1$) satisfies unconditionally***
   $$
   N(P) \;\ge\; B_6^d, \qquad B_6 := \left(\frac{\pi C_6}{2}\right)^{1/6}, \qquad \mathbf{2.13284283 \;\le\; B_6 \;<\; 2.13284284}. \tag{10}
   $$
3. ***Uniqueness of $p = 6$ Across the Binary-Cut Primal/Dual Fixed-Rank $N$-Only Family***: *The following exact integer-floor certificates at scale $10^8$ (meaning $k \cdot 10^{-8} \le X < (k + 1) \cdot 10^{-8}$; $C_3 = 2$ is exact) hold across $p \in \{3, 4, 5, 6, 7, 8\}$:*

| Encoding Faces $\ell$ | Interior Cuts $2^\ell - 1$ | Power $p = \ell + 2$ | $\lfloor 10^8 C_p \rfloor$ | $\lfloor 10^8 B_p \rfloor$ | Status in Family |
|---:|---:|---:|---:|---:|---|
| $1$ | $1$ | $3$ | `200000000` | `146459188` | Exact $C_3 = 2$ |
| $2$ | $3$ | $4$ | `1145806307` | `205971803` | Improves [BP26] at $p = 4$ |
| $3$ | $7$ | $5$ | `2783210937` | `212879185` | Suboptimal vs. $p = 6$ |
| **$4$** | **$15$** | **$6$** | **`5992847844`** | **`213284283`** | **Unique optimum** |
| $5$ | $31$ | $7$ | `12396665732` | `212354114` | Suboptimal vs. $p = 6$ |
| $6$ | $63$ | $8$ | `25198386991` | `211196432` | Suboptimal vs. $p = 6$ |

*Proof.* For $\ell = 1$ ($p = 3$), one cut requires $s \le r - s$ and $r - s \le s$ (so $s = r/2$ and both opposite pools are completely marked, $K_L = K_R = 1$), giving $D_r = \binom{r}{r/2}$ and $C_3 = 2$. For $\ell \ge 2$, Theorem 2 and Lemma 2 yield $\Phi(P) \le N(P)^p / C_p^d$, and (1) gives $N(P) \ge (\pi C_p / 2)^{d/p} = B_p^d$. To establish the exact rational brackets, perform $72$ rational bisections of $P_m(t)$ on $[1, 4/3]$ to obtain $[t_{\mathrm{lo}}, t_{\mathrm{hi}}]$ with $P_m(t_{\mathrm{lo}}) < 0 < P_m(t_{\mathrm{hi}})$; since $Z(t)$ is strictly increasing and $1 + t^{-2}$ is strictly decreasing on $(0, \infty)$, we get the valid rational enclosure
$$
2 Z(t_{\mathrm{lo}})\bigl(1 + t_{\mathrm{hi}}^{-2}\bigr) \;<\; C_p \;<\; 2 Z(t_{\mathrm{hi}})\bigl(1 + t_{\mathrm{lo}}^{-2}\bigr).
$$
Enclosing $\pi = 16 \arctan(1/5) - 4 \arctan(1/239)$ via $20$-term alternating Taylor sums (and their next positive term) certifies $3.141592653589793 < \pi < 3.141592653589794$, and exact integer $p$-th-root comparisons confirm every entry in the table, including $2.13284283 \le B_6 < 2.13284284$ and $B_p < 2.13284283$ for $p \in \{3, 4, 5, 7, 8\}$.

For all $p \ge 8$, testing any universal inequality $\Phi(P) \le N(P)^p / C^d$ on the $d$-simplex $\Delta_d$ ($N(\Delta_d) = 2^{d+1} - 1$, $\Phi(\Delta_d) = d + 1$) and taking $d$-th roots forces $C \le 2^p$. Therefore, for every $p \ge 8$,
$$
B_p \;\le\; 2\left(\frac{\pi}{2}\right)^{1/p} \;\le\; 2\left(\frac{\pi}{2}\right)^{1/8} \;<\; 2.13284283 \;\le\; B_6,
$$
where the penultimate inequality is verified in exact integer arithmetic by $2^7 \pi_{\mathrm{hi}} < (213284283 / 10^8)^8$. Finally, for any geometric interpolation $p = \sum \lambda_j p_j$, $C = \prod C_{p_j}^{\lambda_j}$ ($\lambda_j \ge 0$, $\sum \lambda_j = 1$), $\log B = \sum (\lambda_j p_j / p) \log B_{p_j}$ is a convex combination of $\log B_{p_j}$ and is strictly less than $\log B_6$ unless all nonzero weight rests on $p = 6$. $\square$

---

## 5. Dimension-Weighted Tensor Bounds, Antipodal Cross-Polytope Coupling Barrier, and Eulerian Lattice Axioms

### 5.1 Proposition 4 (Dimension-Weighted Tensor Inequality and Antipodal Cross-Polytope Barrier)

**Proposition 4.**
1. ***Dimension-Weighted Tensor Inequality***: *Define the face generating polynomial $A_P(w) := \sum_{\varnothing \neq F} w^{\dim F}$ and the co-vertex $\ell$-tuple generating function $J_P(z_1, \dots, z_\ell) := \sum_{\bigcap_{k=1}^\ell F_k \neq \varnothing} \prod_{k=1}^\ell z_k^{\dim F_k}$ (ordered $\ell$-tuples of nonempty faces, allowing repetition and including $P$). Both are strictly multiplicative under Cartesian products. For any rational cut-and-marking profile with rank ratios $\theta_k := s_k / r$ and $\lambda := s / r$ achieving exponential rate $C$, every convex $d$-polytope $P$ ($d \ge 1$) and all positive real numbers $z_1, \dots, z_\ell, w > 0$ satisfy*
   $$
   \Phi(P)\, C^d \;\le\; \frac{J_P(z_1, \dots, z_\ell)\, A_P(w)^2}{\left(\left(\prod_{k=1}^\ell z_k^{\theta_k}\right) w^{2\lambda}\right)^d}. \tag{11}
   $$
   *For the balanced mirror optimum (9), $\theta_k = \lambda = 1/2$ for every $k = 1, \dots, \ell$ (extending to the irrational optimum by rational approximation).*
2. ***Antipodal Disjointness Barrier (Uniform Full-Face Coupling on $C_d^\circ$)***: *For any centrally symmetric convex $d$-polytope $P$ centered at $0$, antipodal proper faces $(F, -F)$ cannot share a vertex (otherwise $x \in F \cap (-F)$ would give $0 = \frac{1}{2}(x + (-x)) \in F$, contradicting a strict supporting hyperplane at $0$), yielding the coarse cap $J_P(\mathbf{1}) \le N^{\ell - 2}(N^2 - (N - 1))$ for $\ell \ge 2$. However, this co-vertex statistic yields **no universal exponential improvement** on its own: for the $d$-dimensional cross-polytope $C_d^\circ = \operatorname{conv}\{\pm e_1, \dots, \pm e_d\}$ ($N(C_d^\circ) = 3^d$), every fixed $\ell \ge 1$ satisfies*
   $$
   1 - \left(1 - \frac{2}{3^\ell}\right)^d \;\le\; \frac{J_{C_d^\circ}(\mathbf{1})}{N(C_d^\circ)^\ell} \;\le\; 1,
   $$
   *so $J_{C_d^\circ}(\mathbf{1}) / N(C_d^\circ)^\ell \to 1$ exponentially fast as $d \to \infty$.*

*Proof.* (1) A face of $P_1 \times P_2$ is nonempty if and only if both factors are nonempty, dimensions add, and a tuple of product faces has nonempty intersection if and only if both component tuples have nonempty intersection; hence $A_{P_1 \times P_2}(w) = A_{P_1}(w) A_{P_2}(w)$ and $J_{P_1 \times P_2}(\mathbf{z}) = J_{P_1}(\mathbf{z}) J_{P_2}(\mathbf{z})$. By positivity of all summands, for any positive $z_1, \dots, z_\ell, w > 0$,
$$
J_{\mathbf{s}}(Q) \;\le\; \frac{J_Q(z_1, \dots, z_\ell)}{\prod_{k=1}^\ell z_k^{s_k - 1}}, \qquad f_{[s]}(Q) \;\le\; \frac{A_Q(w)}{w^{s - 1}}.
$$
Substituting these into (5) on $Q_m = P^{\times n} \times \Delta_{h-1}$ (where $n = h m$, $R_m = n d + h$), noting $(s_k - 1)/n = (\theta_k R_m - 1)/n \to \theta_k d$ and $(s - 1)/n \to \lambda d$ while the fixed-rank $\Delta_{h-1}$ factor contributes a constant base whose $n$-th root tends to $1$, yields (11). For any palindromic profile $(l_1, \dots, l_b)$ ($l_i = l_{b+1-i}$), pairing index $i$ with $b + 1 - i$ swaps parity, so the odd-index sum equals half the total, and coarsening adjacent pairs preserves palindromicity; hence $\theta_k = \lambda = 1/2$ for every $k = 1, \dots, \ell$.

(2) Define a bijection $\varphi \colon \{0, +, -\}^d \to \mathcal{L}(C_d^\circ) \setminus \{\varnothing\}$ by mapping each nonzero ternary word $w \in \{0, +, -\}^d \setminus \{0^d\}$ to the proper face $\varphi(w) := \operatorname{conv}\{w_j e_j : w_j \neq 0\}$, and mapping the all-zero word $0^d$ to the **full face** $C_d^\circ$. Draw $\ell$ independent uniform words $(w^{(1)}, \dots, w^{(\ell)}) \in (\{0, +, -\}^d)^\ell$; then $(\varphi(w^{(1)}), \dots, \varphi(w^{(\ell)}))$ is uniformly distributed over all $3^{d\ell}$ ordered $\ell$-tuples of nonempty faces of $C_d^\circ$. Let $E$ be the event that there exists at least one coordinate $j \in \{1, \dots, d\}$ where $w^{(1)}_j = \cdots = w^{(\ell)}_j \in \{+, -\}$. On $E$, every word has the same nonzero sign $\sigma$ at coordinate $j$, so every $\varphi(w^{(k)})$ contains the common vertex $\sigma e_j$ (even if a word were $0^d$, its image $C_d^\circ$ contains every vertex and never spoils a common intersection). By coordinate independence across the $d$ coordinates, $\mathbb{P}(E) = 1 - (1 - 2/3^\ell)^d$, giving the lower bound; the upper bound $J_{C_d^\circ}(\mathbf{1}) \le N(C_d^\circ)^\ell$ is trivial. $\square$

---

### 5.2 Proposition 5 (Eulerian Lattice Closure, Filtered Möbius Inversion, New-Bottom Product, and Non-Lattice Obstruction)

**Proposition 5.**
1. ***Interval Atomisticity, Coatomisticity, and Diamonds via Join-Filtered Möbius Inversion***: *In any finite graded Eulerian lattice $\mathcal{L}$, every interval $[A, Y]$ is atomistic, coatomistic, and—when $\operatorname{rk}(Y) - \operatorname{rk}(A) = 2$—a diamond (exactly two intermediate elements).*
2. ***Closure Under the Adjoined-Bottom Face-Product Lattice $\mathcal{L}_1 \boxtimes \mathcal{L}_2$***: *Given two finite graded bounded Eulerian lattices $\mathcal{L}_1, \mathcal{L}_2$ of ranks $r_1, r_2 \ge 1$ (with bottoms $\hat{0}_1, \hat{0}_2$), define the adjoined-bottom face-product*
   $$
   \mathcal{L}_1 \boxtimes \mathcal{L}_2 := \{\hat{0}\} \sqcup \bigl((\mathcal{L}_1 \setminus \{\hat{0}_1\}) \times (\mathcal{L}_2 \setminus \{\hat{0}_2\})\bigr)
   $$
   *(distinct from the ordinary poset direct product), ordered by $\hat{0} < (u, v)$ for all positive pairs and $(u, v) \le (u', v') \iff u \le u'$ and $v \le v'$. Then $\mathcal{L}_1 \boxtimes \mathcal{L}_2$ is again a finite graded bounded Eulerian lattice of rank $r_1 + r_2 - 1$, with $N(\mathcal{L}_1 \boxtimes \mathcal{L}_2) = N(\mathcal{L}_1) N(\mathcal{L}_2)$ and*
   $$
   \mathcal{F}(\mathcal{L}_1 \boxtimes \mathcal{L}_2) = \binom{(r_1 - 1) + (r_2 - 1)}{r_1 - 1} \mathcal{F}(\mathcal{L}_1)\mathcal{F}(\mathcal{L}_2), \qquad \Phi(\mathcal{L}_1 \boxtimes \mathcal{L}_2) = \Phi(\mathcal{L}_1)\Phi(\mathcal{L}_2).
   $$
   *Consequently, Theorem 1, Proposition 1A, Lemma 2 (padding with Boolean lattices $B_h = \mathcal{L}(\Delta_{h-1})$), Theorem 2, Corollary 3, and Proposition 4(1) hold verbatim for every finite graded Eulerian lattice.*
3. ***Non-Lattice Eulerian Poset Obstruction***: *The rank-$3$ poset with bottom $\hat{0}$, top $\hat{1}$, two atoms $a_1, a_2$, and two coatoms $b_1, b_2$ satisfying $a_i < b_j$ for all $i, j \in \{1, 2\}$ (whose proper part is $K_{2, 2}$) is Eulerian (every nontrivial interval has vanishing alternating sum and every rank-$2$ interval is a diamond), yet $b_1$ and $b_2$ have two incomparable maximal common lower bounds $\{a_1, a_2\}$, so $b_1 \wedge b_2$ does not exist. This blocks the meet/join decoder of Theorem 1 (without ruling out all conceivable poset encodings).*

*Proof.* (1) Fix an interval $[A, Y]$ in $\mathcal{L}$ and let $\mathcal{A}$ be its set of atoms. For each $z \in [A, Y]$, define the join-filtered alternating sum
$$
c(z) := \sum_{\substack{S \subseteq \mathcal{A} \\ \bigvee S = z}} (-1)^{|S|} \qquad (\text{with } \bigvee \varnothing := A).
$$
For any $w \in [A, Y]$, letting $\mathcal{A}_w := \{v \in \mathcal{A} : v \le w\}$, we have $\bigvee S \le w \iff S \subseteq \mathcal{A}_w$, so
$$
\sum_{z \in [A, w]} c(z) = \sum_{S \subseteq \mathcal{A}_w} (-1)^{|S|} = \begin{cases} 1, & w = A, \\ 0, & w > A, \end{cases}
$$
because every $w > A$ in a finite poset dominates at least one atom, making $\mathcal{A}_w$ nonempty (note that without the filter $\bigvee S = Y$, the unfiltered sum over all $S \subseteq \mathcal{A}$ equals $0$ whenever $Y > A$, not $\mu(A, Y)$). By Möbius inversion (uniqueness of $\sum_{z \in [A, w]} \mu(A, z) = \delta_{A, w}$), $c(z) = \mu(A, z)$ for all $z \in [A, Y]$. In particular, since $\mathcal{L}$ is Eulerian,
$$
\sum_{\substack{S \subseteq \mathcal{A} \\ \bigvee S = Y}} (-1)^{|S|} = c(Y) = \mu(A, Y) = (-1)^{\operatorname{rk}(Y) - \operatorname{rk}(A)} \neq 0,
$$
so at least one subset $S \subseteq \mathcal{A}$ satisfies $\bigvee S = Y$, forcing $\bigvee \mathcal{A} = Y$ (every interval is atomistic). Applying the exact dual argument to the dual Eulerian lattice $\mathcal{L}^\circ$ (for coatoms $\mathcal{C}$ of $[A, Y]$, $\sum_{S \subseteq \mathcal{C} : \bigwedge S = A} (-1)^{|S|} = \mu(A, Y) \neq 0$) shows that every interval is coatomistic. Finally, if $\operatorname{rk}(Y) - \operatorname{rk}(A) = 2$, the Eulerian condition $\sum_{z \in [A, Y]} (-1)^{\operatorname{rk}(z) - \operatorname{rk}(A)} = 0$ reads $1 - |\{v : A < v < Y\}| + 1 = 0$, giving exactly two intermediate elements.

(2) In $\mathcal{L}_1 \boxtimes \mathcal{L}_2$, the join of two positive pairs is componentwise $(u, v) \vee (u', v') = (u \vee u', v \vee v')$, and their meet is $(u \wedge u', v \wedge v')$ if $u \wedge u' > \hat{0}_1$ and $v \wedge v' > \hat{0}_2$, or $\hat{0}$ otherwise; thus $\mathcal{L}_1 \boxtimes \mathcal{L}_2$ is a finite bounded lattice. Its cover relations are $\hat{0} \lessdot (a_1, a_2)$ for atom pairs and single-coordinate covers between positive pairs, so it is graded with rank $\operatorname{rk}(\hat{0}) = 0$, $\operatorname{rk}(u, v) = \operatorname{rk}_1(u) + \operatorname{rk}_2(v) - 1$, and top rank $r_1 + r_2 - 1$. Every positive interval $[(u_0, v_0), (u_1, v_1)]$ is isomorphic to the poset product $[u_0, u_1] \times [v_0, v_1]$, whose alternating sum factors as the product of the two interval alternating sums (hence $0$ whenever $(u_0, v_0) < (u_1, v_1)$). For every bottom interval $[\hat{0}, (u, v)]$ ($u > \hat{0}_1, v > \hat{0}_2$), each $\mathcal{L}_i$ satisfies $\sum_{\hat{0}_i < x \le u} (-1)^{\operatorname{rk}_i(x)} = -(-1)^0 = -1$, so
$$
\sum_{z \in [\hat{0}, (u, v)]} (-1)^{\operatorname{rk}(z)} = 1 + \sum_{\substack{\hat{0}_1 < x \le u \\ \hat{0}_2 < y \le v}} (-1)^{\operatorname{rk}_1(x) + \operatorname{rk}_2(y) - 1} = 1 - (-1)(-1) = 0.
$$
Thus $\mathcal{L}_1 \boxtimes \mathcal{L}_2$ is Eulerian. Clearly $N(\mathcal{L}_1 \boxtimes \mathcal{L}_2) = N(\mathcal{L}_1) N(\mathcal{L}_2)$; a complete flag chooses a starting atom pair $(a_1, a_2)$ and interleaves $r_1 - 1$ steps in $\mathcal{L}_1$ with $r_2 - 1$ steps in $\mathcal{L}_2$, proving the flag interleaving product formula.

(3) Direct inspection of the six-element poset $\{\hat{0}, a_1, a_2, b_1, b_2, \hat{1}\}$ verifies every nontrivial interval has alternating sum $0$ (rank-$1$ intervals: $1 - 1 = 0$; rank-$2$ intervals: $1 - 2 + 1 = 0$; full interval: $1 - 2 + 2 - 1 = 0$), while the common lower bounds of $b_1, b_2$ are $\{\hat{0}, a_1, a_2\}$, whose maximal elements are the incomparable pair $\{a_1, a_2\}$. $\square$

---

## 6. Extremal Family Benchmarks, Honest Scope Boundaries, and Finite Computational Checks

### 6.1 Extremal Polytope Benchmarks

| Polytope Family | $N(P)$ | $\Phi(P) = \mathcal{F}(P)/d!$ | Exact Constraints & Closed-Form Statistics |
|---|---:|---:|---|
| $d$-Simplex $\Delta_d$ | $2^{d+1} - 1$ | $d + 1$ | Forces $C_p \le 2^p$; $J_{\Delta_d}(\mathbf{1}) = 2^{\ell(d+1)} - (2^\ell - 1)^{d+1}$ |
| $d$-Cube $C_d$ & Cross-Polytope $C_d^\circ$ | $3^d$ | $2^d$ | Forces $C_p \le 3^p/2$; $J_{C_d}(\mathbf{1}) = (2^{\ell+1} - 1)^d$ |
| Arbitrary Hanner $d$-Polytope | $3^d$ | $2^d$ | Identical $N, \Phi$ (multiplicative under Cartesian product and polarity) |
| Cyclic $C(n, d)$ ($n \ge d + 1 \ge 3$) | $\sum_{i=0}^d 2^{d-i} h_i$ | $\sum_{i=0}^d h_i = f_{d-1}$ | Linear $\Phi \le N$ holds ($h_i = \binom{n - d - 1 + i}{i}$ for $i \le \lfloor d/2 \rfloor$; $h$-eval at $2$ replaces $\varnothing$ by $P$) |

### 6.2 Explicit Scope Boundaries and Volume-Input Comparison

1. **Classical Kuperberg–Winter unconditional regime vs. conjectural sharp Mahler input**:
   - Using **only** Kuperberg [Kup08, Cor. 1.6] and Winter [Win26, Cor. 2] ($\Phi(P) \ge (\pi/2)^d$), [BP26, Thm. 1] achieves $(3\sqrt{3}\pi)^{1/4} > 2.01$; our $p = 4$ bound improves this at fixed power $4$ to $B_4 \in [2.05971803, 2.05971804)$, and our optimal $p = 6$ bound achieves **$2.13284283 \le B_6 < 2.13284284$**.
   - Public preprints and repositories—notably OpenAI Mathematics (`github.com/openai/math`, family `087`, *The symmetric Mahler conjecture and its equality cases*)—have announced a sharp symmetric Mahler bound $\operatorname{vol}(P)\operatorname{vol}(P^\circ) \ge 4^d/d!$. Both [Win26, §1.1] and [BP26, p. 2] expressly distinguish results depending on this claim from Kuperberg-only bounds; we neither assume nor independently review that claim or its formalization here. If $4^d/d!$ is assumed as input (giving $\Phi(P) \ge 2^d$ via Winter Cor. 2), then even the original [BP26, Thm. 1] already gives $(12\sqrt{3})^{1/4} > 2.135$ (checked in exact integers via $2.135^8 < 432$), and [BP26, p. 2] report a dimension-weighted variant reaching $2.4^d$. Accordingly, $B_6 \approx 2.132843$ is strictly characterized as an unconditional bound resting solely on classical Kuperberg (2008) + Winter (2026).
2. **Low dimensions and small $N$**: Our $p = 6$ inequality does not dominate $p = 4$ pointwise when $N$ is small; only our $p = 4$ constant $C_4 \approx 11.45806307$ dominates [BP26, Thm. 1] pointwise at power $4$. In dimension $d = 6$, $\lceil B_6^6 \rceil = 95$ lies below the simplex lower bound $127$ and far below Kalai's $3^6 = 729$; asymptotic base improvements do not address $d = 6$ (nor sharp $3^d$, cf. [DL26] for $d = 5$ and [CP26] under reflection symmetries).
3. **Method-class optimality boundary**: Corollary 3(3) proves uniqueness of $p = 6$ strictly within the **unconditional binary-cut encoding + primal/dual fixed-rank $N$-only family**. Global optimality over arbitrary rank-weighted, adaptive, or $p = 2$ methods (cf. the remark on p. 5 of [BP26]), as well as Bárány's linear flag problem, remains open.
4. **Bounded literature comparison**: A bounded search of public preprints and open mathematical registries as of December 26, 2026 found no prior work combining arbitrary-depth rank-controlled binary cut-chain encoding, the closed-form concave full-prefix entropy solution for $p \ge 3$, and the Kuperberg–Winter-only base $2.13284283 \le B_6 < 2.13284284$. As with any literature search, this negative finding does not certify absence of undisclosed or unindexed work.

### 6.3 Finite Computational Verification Summary

The general combinatorial, variational, tensorization, and Eulerian lattice theorems are proved analytically above. To catch algebraic, combinatorial, or boundary slips on explicit finite instances, the companion offline Python 3.9+ standard-library script [`verify_kalai_binary_cut_21328.py`](verify_kalai_binary_cut_21328.py) (exact integer and `Fraction` arithmetic, zero floats, zero `ast.Div`, zero bare `assert`) exhaustively verifies:
- **9 explicit finite Eulerian lattice models** (tetrahedron $\Delta_3$, cube $C_3$, octahedron $C_3^\circ$, triangular prism, square pyramid, pentagon, moment-curve cyclic polytope $C(6, 4)$, triangle product $\Delta_2 \times \Delta_2$, and the non-polytopal Eulerian lattice of two disjoint $3$-cycles capped by top and bottom): f-vectors and complete flag censuses, Eulerian intervals and join-filtered vs. unfiltered Möbius identities, all **$5{,}748$** comparable triples $(X \le B \le D)$ for Lemma 1 lifting and local cover escapes, all **$1{,}274$** cut-chain binary encode/decode round-trips ($b \in \{2, 4\}$), both the fixed-rank inequality (5) and the surplus inequality (5s) across all $66$ low-rank split profiles ($32$ with $D_r > 0$), plus **$1{,}725$** weighted Proposition C interval/rank tests and **$174$** left-shift full-flag product checks;
- **Boolean controls and explicit counterexamples**: all $8! = 40{,}320$ complete flags of $\Delta_7$ (depth $3$) and the canonical $S_{16}$-orbit representative of $\Delta_{15}$ (depth $4$; not a full $16!$ enumeration), the $7$-element globally atomistic counterexample to unqualified Lemma 1, the rank-$5$ Boolean surplus counterexample ($15 > 5 = f_{[1]}$), and the rank-$3$ $K_{2, 2}$ non-lattice Eulerian poset obstruction;
- **Marking DP, subdivisions, extreme splits, rational constants, and tensor laws**: **$1{,}538$** finite marking-profile DP-vs.-enumeration checks and **$4{,}092$** subdivisions ($2{,}088$ at an outer segment), extreme $a = 1$ bivariate Laurent expansions, Machin $\pi$ and $72$-step quartic bisection proofs of every $\lfloor 10^8 C_p \rfloor$ and $\lfloor 10^8 B_p \rfloor$ entry for $p = 3..8$, the $p = 4$ identity $(1 + 2t)^3 f(t/(1+2t)) = t^3 - t - 1$ and $(4, 3, 4)/11$ rational witness, the simplex tail $p \ge 8$, the adjoined-bottom product $\text{two\_rings} \boxtimes \Delta_1$, dimension-weighted tensor bounds (11), cross-polytope coupling bounds ($d = 1..3, \ell = 1..3$), and extremal benchmark identities;
- **47 physical single-site semantic source mutations** (`--mutate`), all killed identically in `-B -S` and `-B -S -O` modes.

This computational script verifies these finite models, explicit counterexamples, and exact rational numerical certificates; it does not constitute a general machine-checked formal proof over arbitrary dimensions or lattices.

### 6.4 Pure-`Init` Lean 4.34.1 Formal Core and Exact Machine-Checked Scope

To elevate the core algebraic, lattice-theoretic, Eulerian-product, and rational-cut layers beyond finite Python testing without importing Mathlib or any external dependency, the bundled archive [`KalaiBinaryCut21328Core_Lean4.tar.gz`](KalaiBinaryCut21328Core_Lean4.tar.gz) (SHA-256 `bc17bd3ae5fb24bb5deed05678814dee0654c9756deaaad65c53d70d9d9141e2`) formalizes **18 production modules** (`Kalai.Lift`, `Codec`, `Examples`, `Mobius`, `Product`, `ProductOrder`, `ProductGrade`, `Euler`, `Positive`, `Roots`, `Algebra`, `Machin`, `Constants`, `Certificates`, `Ceiling`, `Cuts`, `Stationary`, and root `KalaiCore`) with **166 handwritten public theorems** and **621 environment-declared owners** exclusively over Lean 4 `Init` (Lean 4.34.1, commit `5045d0056413266e57c625dcd7c365b10e377c52`).

- **Zero-`Classical.choice`, zero-`sorry`, zero-`._unsafe_rec` kernel footprint**: Across all 621 environment owners (including generated and private declarations), 339 depend on **no axioms**, 69 depend only on `propext`, and 213 depend only on `{propext, Quot.sound}`; there is zero use of `Classical.choice`, `sorryAx`, custom `axiom`, `unsafe`, `native_decide`, or `._unsafe_rec` (independently verified both via `tools/Owners.lean`, per-theorem `#print axioms`, raw `.olean` byte scans, and `leanchecker -v` replay of all 18 modules).
- **Machine-checked theorems**:
  1. **Modularity-free lifting & arbitrary-depth binary cut-chain codec** (`Kalai.Lift`, `Kalai.Codec`): interval-atomistic lifting without modularity (`escape`, `lifting`, `select_good`, `rank_exact`) and arbitrary-depth binary cut-chain compression with deterministic left-inverse, length, rank vector, common vertex, and injectivity (`codec`, `strict_codec`, `injective`).
  2. **Join-filtered Möbius inversion, adjoined-bottom Eulerian product, and counterexamples** (`Kalai.Mobius`, `Product*`, `Euler`, `Examples`): filtered vs. unfiltered alternating sums (`mobius_of_atoms`, `unfiltered`), full graded lattice and Eulerian row closure of $\mathcal{L}_1 \boxtimes \mathcal{L}_2$ including $1 - (-1)(-1) = 0$ on bottom intervals (`product_graded`, `bottom_interval`, `prod_rows`), the 7-element globally atomistic counterexample (`obstruction`, `interval_fails`), the rank-5 Boolean surplus counterexample `15 > 5` (`surplus_counts`), and the finite surplus skeleton (`terminal_bound`, `surplus_skeleton`).
  3. **Quartic roots, Machin rational brackets, all six $10^8$-scale floors, and family-wide uniqueness** (`Kalai.Positive`, `Roots`, `Algebra`, `Machin`, `Constants`, `Certificates`, `Ceiling`, `Cuts`, `Stationary`): homogeneous rational substitutions (`numerator`, `shifted`), exact root-address bisection (`isolates`, `unique_cell`, `unique_root_address`), arbitrary-precision alternating Machin bounds (`atan_encloses`, `angle_identity`, `nested_pi`), family-wide ceiling $C_p \le 2^p$ (`power_cap`), strict $10^8$-scale Dedekind rational lower-cut enclosures `floor3..floor8` and `sixth_decimal` ($213284283/10^8 \le B_6 < 213284284/10^8$ with explicit strict upper separators), universal family uniqueness `Cuts.unique_max` quantifying over **every** $p \ge 3, p \neq 6$, strict $p = 4$ separation `witness_between`, and stationary first-order tangent balance (`balance`, `tangent`).
- **30 physical Lean source mutations**: [`verify_kalai_21328_lean4.py`](verify_kalai_21328_lean4.py) runs two completely clean cold builds (`-B -S` and `-B -S -O`), replays every module with `leanchecker -v`, audits all 621 owners and 166 public theorems, and applies 30 single-site semantic mutations directly to production theorem proof bodies, verifying that `lean` rejects every mutant with a located mathematical diagnostic inside the mutated theorem body. All 8 core mathematical and compiled binary evidence digests—including all 18 compiled `.olean` binaries (`objects.sha256`), `owners.txt`, `public-axioms.txt`, `replay.txt`, `mutations.txt`, `mutation-diagnostics.txt`, `counts.txt`, and `source.sha256`—match byte-for-byte between Linux x86-64 and native Windows x86-64.
- **Honest scope boundary**: The pure-`Init` Lean 4 core formalizes the lattice, codec, Eulerian product, algebraic, rational-cut, and family-uniqueness core above; it does **not** formalize the identification of the Machin `piCut` series with geometric $\pi$, Stirling/tensor asymptotics, global concavity/variational optimality over all cut profiles, or the Kuperberg–Winter geometric volume bridge to $N(P) \ge B_6^d$, all of which remain paper-level analytic proofs in Sections 1–5 above.

---

## References

1. **[BP26]** A. Bondarenko and D. Poliakova, *Flags, faces and Kalai's $3^d$ conjecture*, `arXiv:2612.40105v1` (Dec. 24, 2026).
2. **[CP26]** G. Chambers and E. Portnoy, *A Note on Kalai's $3^d$ Conjecture*, Electron. J. Combin. **33** (2026), no. 3, Paper #P3.24, `doi:10.37236/13956`.
3. **[DL26]** J. A. De Loera, E. Fang, S. Guo, J. Lu, S. Morales, Y. Yao, and H. Zheng, *A Short Certified Proof of Kalai's $3^d$ Conjecture in Dimension Five*, `arXiv:2612.32282v1` (Dec. 19, 2026).
4. **[Kal89]** G. Kalai, *The number of faces of centrally-symmetric polytopes*, Graphs Combin. **5** (1989), 389–391; see also Jerusalem Combinatorics 2020, Problem #5.
5. **[Kup08]** G. Kuperberg, *From the Mahler conjecture to Gauss linking integrals*, Geom. Funct. Anal. **18** (2008), 870–892 (`arXiv:math/0610904`, Cor. 1.6).
6. **[Win26]** M. Winter, *A relation between Mahler volume and flag number for convex polytopes*, `arXiv:2610.09990v1` (2026), Thm. 1 and Cor. 2.
7. **[WP26]** Peiwei Wu and Qian Peng, *An exponential lower bound for the number of faces of centrally symmetric polytopes*, Zenodo (15 Dec 2026), `doi:10.5281/zenodo.25230617` (concept `doi:10.5281/zenodo.25229470`; independent Gaussian nearest-point projection entropy bound $N(P) > (107/50)^d = 2.14^d$ for centrally symmetric polytopes, superseding Corollary 3(2)'s CS numerical constant while disjoint from the general-polytope flag–face inequalities and Lean 4.34.1 core proved here).

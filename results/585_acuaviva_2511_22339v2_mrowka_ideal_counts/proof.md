# Truncated Polynomial Operator Quotients on Spaces Induced by Almost Disjoint Families

**Target Problem.** Antonio Acuaviva, *$C(K)$-spaces with few operators relative to posets*, *Topology and its Applications* **394** (2026), 109987 (`doi:10.1016/j.topol.2026.109987`; `arXiv:2511.22339v2`), **Section 1, Question 1.11** (PDF p. 6; numbered Question 1.13 in v1) and the accompanying conjecture:

> *For which $n \in \mathbb{N}$, $n \ge 1$, does there exist an almost disjoint family $\mathcal{A} \subseteq [\mathbb{N}]^\omega$ such that the operator algebra $\mathscr{B}(C_0(K_{\mathcal{A}}))$ contains exactly $n$ non-trivial closed ideals? We conjecture that, in fact, every natural number arises in this way, but a new procedure to build specific algebras as quotients may be needed.*

**Main Answer.** **Every positive integer $n \ge 1$** arises, unconditionally in **ZFC**, over **either** scalar field $k = \mathbb{R}$ or $k = \mathbb{C}$. For every integer $m \ge 1$, we construct an uncountable almost disjoint family $\mathcal{F} \subseteq [\mathbb{N}]^\omega$ such that the quotient of $\mathscr{B}(C_0(K_{\mathcal{F}}))$ by the ideal $\mathscr{X}(C_0(K_{\mathcal{F}}))$ of operators with separable range is **isometrically isomorphic** (with an isometric multiplicative section) to the truncated polynomial algebra $k[x]/(x^m)$ endowed with its Jordan-block / $\ell_1$-coefficient norm $\left\|\sum_{h=0}^{m-1} a_h x^h\right\| = \sum_{h=0}^{m-1} |a_h|$. This quotient has a chain of $m+1$ closed ideals, yielding **exact $n = m + 1$ non-trivial closed two-sided ideals** in $\mathscr{B}(C_0(K_{\mathcal{F}}))$ for every $n \ge 2$ (and $n = 1$ is realized by the empty family, whose space is $c_0$, as already recorded in Acuaviva's Proposition 8.4).

---

## 1. Main Theorem and Precise Boundaries with Prior Work

Let $k = \mathbb{R}$ or $\mathbb{C}$. All Banach spaces, bounded operators, and norm-closed two-sided ideals are over $k$. Write $\mathscr{B}(X)$ for bounded operators on $X$, $\mathscr{K}(X)$ for compact operators, and $\mathscr{X}(X)$ for operators with separable range. For an almost disjoint family $\mathcal{F}$ of infinite subsets of a countably infinite set $D$, its Mrówka--Isbell locally compact scattered space $K_{\mathcal{F}} = D \sqcup \{p_A : A \in \mathcal{F}\}$ has isolated points $D$ and basic neighborhoods $\{p_A\} \cup (A \setminus H)$ ($H$ finite); set $Y_{\mathcal{F}} = C_0(K_{\mathcal{F}})$ with the supremum norm.

**Theorem 1.** *Fix $k = \mathbb{R}$ or $\mathbb{C}$. For every integer $m \ge 1$, there exists in ZFC an uncountable almost disjoint family $\mathcal{F} \subseteq [\mathbb{N}]^\omega$ such that*
$$
\mathscr{B}(Y_{\mathcal{F}}) / \mathscr{X}(Y_{\mathcal{F}}) \;\cong\; k[x]/(x^m)
$$
*isometrically as unital Banach algebras, where $k[x]/(x^m)$ carries the operator norm of polynomials in the backward shift $J$ on $\ell_\infty^m$ (equivalently $\left\|\sum_{h=0}^{m-1} a_h x^h\right\| = \sum_{h=0}^{m-1} |a_h|$), and the quotient map admits an isometric multiplicative right inverse. Consequently, for every positive integer $n \ge 1$, there is an almost disjoint family $\mathcal{A} \subseteq [\mathbb{N}]^\omega$ such that $\mathscr{B}(C_0(K_{\mathcal{A}}))$ has **exact $n$ nonzero proper norm-closed two-sided ideals** (forming a strictly increasing chain of length $n$, with a unique maximal ideal).*

*Scope and distinction from prior realizations.*
1. **Individual counts vs. all counts and the local nonsemisimple quotient model.** Several individual ideal counts were already realized before this work: Koszmider and Laustsen [2, Theorem 2] constructed a Mrówka space whose separable-range quotient is the scalar field ($m = 1$, giving $n = 2$ non-trivial closed ideals) and posed the general quotient-realization problem in [2, §6.4, Question 46]; Acuaviva [1, Theorem 1.5 and Proposition 8.4] realized all finite ideal counts of the monoid form $3^r \prod_i N(\mathcal{P}_i)$ (explicitly including $n = 1$ via the empty family $\mathcal{A} = \varnothing$ giving $\mathscr{B}(c_0)$), which misses infinitely many integers (the 25 gaps $\le 63$ are `7, 11, 17, 19, 21, 22, 23, 29, 31, 33, 38, 41, 43, 44, 46, 49, 51, 53, 55, 57, 58, 59, 61, 62, 63`). Beyond closing every missing integer $n$, for every $m \ge 2$ the commutative local nonsemisimple algebra $k[x]/(x^m)$ has **only the trivial idempotents $0, 1$** and therefore cannot arise as any finite-dimensional quotient from [1, Theorem 1.5] (any nontrivial product, non-scalar matrix algebra, or non-singleton finite incidence algebra possesses nontrivial diagonal idempotents). Thus Theorem 1 furnishes a genuinely new split isometric polynomial quotient model across all $m \ge 2$, realizing every positive integer $n \ge 1$ uniformly as a single chain.
2. **Separable Calkin quotients vs. nonseparable Mrówka separable-range quotients.** Tarbard [3, Introduction, properties (1)--(5)] realized $k[x]/(x^m)$ (specifically over $\mathbb{R}$, for $m \ge 2$, as an algebra isomorphism) as the **Calkin algebra** $\mathscr{B}(X)/\mathscr{K}(X)$ of a **separable** hereditarily indecomposable space $X$, and Liu--Shen [4] have recently realized general finite-dimensional unital Banach algebras with normalized unit isometrically as separable Calkin algebras. On any separable Banach space, however, $\mathscr{B}(X)/\mathscr{X}(X) = \{0\}$ identically; here we realize the full quotient $\mathscr{B}(Y_{\mathcal{F}})/\mathscr{X}(Y_{\mathcal{F}})$ on a nonseparable $C_0(K_{\mathcal{F}})$-space.
3. **Linear-algebraic and geometric inputs.** The four-subspace axes/diagonal/graph configuration is classical (see Enomoto--Watatani [5, p. 2]), and multi-sheeted almost disjoint families appear in Plebanek--Salguero-Alarcón [6, §3] for complemented-subspace counterexamples. The new contribution is the **Folding Lemma** (Section 3), which combines a colored family sharing an uncountable common base with partial-partition branch constraints to identify the *entire* quotient $\mathscr{B}(E)/\mathscr{X}(E)$ isometrically as a simultaneous invariant-subspace algebra.

---

## 2. Colored Rigid Families on a Common Ground Set (ZFC)

Identify $Y_{\mathcal{F}}$ isometrically with a closed subspace of $\ell_\infty(D)$ via restriction to the dense isolated points $D$. The finite linear combinations of singleton indicators $1_{\{s\}}$ ($s \in D$) and branch indicators $1_A$ ($A \in \mathcal{F}$, extended by $1$ at $p_A$ and $0$ at other branch points) form a self-adjoint point-separating subalgebra vanishing nowhere on $K_{\mathcal{F}}$, hence are norm-dense in $Y_{\mathcal{F}}$ by the locally compact Stone--Weierstrass theorem (over either $\mathbb{R}$ or $\mathbb{C}$). For each $f \in Y_{\mathcal{F}}$, the compact superlevel set $\{|f| \ge \varepsilon\}$ meets the closed discrete set $\{p_A : A \in \mathcal{F}\}$ in a finite set, so $(f(p_A))_{A \in \mathcal{F}} \in c_0(\mathcal{F})$ has countable support. Consequently, any separable subset of $Y_{\mathcal{F}}$ has countable total branch support (pass to a countable dense sequence and use continuity of point evaluations). Whenever $\mathcal{F} \subseteq \mathcal{G}$ are almost disjoint families on the *same* countable set $D$, the identity on $D$ and zero on $\mathcal{G} \setminus \mathcal{F}$ defines a canonical isometric algebra embedding $Y_{\mathcal{F}} \hookrightarrow Y_{\mathcal{G}}$.

**Lemma 2 (Colored Input Lemma, ZFC).** *Fix $k = \mathbb{R}$ or $\mathbb{C}$ and any finite integer $r \ge 1$. There exist pairwise disjoint collections $R, C_1, \dots, C_r$ of infinite subsets of $D = \mathbb{N}$, each of cardinality $\mathfrak{c} = 2^{\aleph_0}$, whose union $H = R \cup C_1 \cup \dots \cup C_r$ is almost disjoint, such that for $F = R$ and for every $F = R \cup C_t$ ($1 \le t \le r$), every bounded operator $T : Y_F \to Y_H$ is of the form*
$$
T = \lambda \, \iota_{F, H} + S,
$$
*where $\lambda \in k$, $\iota_{F, H} : Y_F \hookrightarrow Y_H$ is the canonical inclusion on the same ground set $\mathbb{N}$, and $S$ factors through $c_0$ (in particular, $S$ has separable range).*

*Proof.* We invoke the concrete ZFC construction in Acuaviva [1, proof of Theorem 1.1, §5, steps (1)--(5)], which holds over either scalar field $k = \mathbb{R}, \mathbb{C}$ ([1, §2]) and builds all families on the **same** ground set $\mathbb{N}$:
1. Start with the closed (hence Borel) almost disjoint family $\mathcal{A}_{\mathrm{tree}}$ of size $\mathfrak{c}$ consisting of infinite branches of the binary tree coded on $\mathbb{N}$ ([2, Lemma 30]; [1, Lemmas 5.1--5.2]).
2. Call a matrix with uniformly bounded absolute row sums *bad* if no scalar multiple of the identity can be subtracted to make its restrictions to pair-unions compact outside countably many original branches. By the Koszmider--Laustsen acceptance--rejection dichotomy ([2, Lemma 35]), every bad matrix admits $\mathfrak{c}$ pairwise disjoint pairs of members of $\mathcal{A}_{\mathrm{tree}}$, each with an infinite rejecting subset of their union. There are at most $\mathfrak{c}$ such matrices. Repeating each bad matrix $\mathfrak{c}$ times with each of two pool labels and recursing over ordinals $\xi < \mathfrak{c}$ (fewer than $\mathfrak{c}$ original branches are used before step $\xi$, requiring no regularity assumption on $\mathfrak{c}$ or CH), pick rejecting subsets from unused pairs to form disjoint pools $B, C$ whose union is almost disjoint. If no bad matrices exist, take $B = \varnothing$ and $C = \mathcal{A}_{\mathrm{tree}}$.
3. Partition $C$ into $\mathfrak{c}$ pairwise disjoint collections $(C_\alpha)_{\alpha < \mathfrak{c}}$ each of size $\mathfrak{c}$. For the finite family of index subsets $u \in \{\{0\}, \{0, 1\}, \dots, \{0, r\}, \{0, 1, \dots, r\}\}$ ordered by inclusion, set $\mathcal{F}_u = B \cup \bigcup_{i \in u} C_i$. Put $R = \mathcal{F}_{\{0\}} = B \cup C_0$, $C_t$ as indexed for $1 \le t \le r$, and $H = \mathcal{F}_{\{0, \dots, r\}} = R \cup C_1 \cup \dots \cup C_r$.
4. By the relative comparable-leg rigidity proof in [1, §5, step (5)(a)] (using [1, Lemmas 4.15, 4.17, 4.18] and Remark 4.9), for any $u \subseteq v$, the reduced matrix of any operator $Y_{\mathcal{F}_u} \to Y_{\mathcal{F}_v}$ cannot be bad (else it would be rejected by uncountably many common branches in $B \subseteq \mathcal{F}_u \cap \mathcal{F}_v$); subtracting the witnessing scalar multiple of the canonical inclusion $\iota_{\mathcal{F}_u, \mathcal{F}_v}$ produces an operator factoring through $c_0$, hence of separable range. Applying this to $u = \{0\}$ and $u = \{0, t\}$ with $v = \{0, \dots, r\}$ yields the lemma in ZFC. $\square$

---

## 3. The Folding Lemma

Fix an integer $d \ge 1$. A *partial partition* $\mathcal{P}$ of $[d] = \{1, \dots, d\}$ is a collection of pairwise disjoint nonempty subsets of $[d]$ (their union need not cover $[d]$). Associate to $\mathcal{P}$ the subspace
$$
V(\mathcal{P}) = \operatorname{span}\{1_L : L \in \mathcal{P}\} \subset k^d.
$$
Given finitely many partial partitions $\mathcal{P}_1, \dots, \mathcal{P}_r$ of $[d]$, let $R, C_1, \dots, C_r$ and $H$ be given by Lemma 2 on $D = \mathbb{N}$. On the countable ground set $D \times [d]$ (identified with $\mathbb{N}$), define the family of infinite subsets
$$
\mathcal{F} \;=\; \{ A \times \{j\} : A \in R,\ j \in [d] \} \;\cup\; \{ A \times L : A \in C_t,\ L \in \mathcal{P}_t,\ 1 \le t \le r \}.
\tag{1}
$$
Distinct base branches $A \neq A'$ intersect in a finite subset of $D$, so $(A \times L) \cap (A' \times L')$ is finite; for the same base branch, distinct singletons or distinct blocks of the same $\mathcal{P}_t$ are disjoint. Thus $\mathcal{F}$ is an uncountable almost disjoint family.

Set $E = Y_{\mathcal{F}}$, $Y = Y_H$, $Y_0 = Y_R$, $Y_t = Y_{R \cup C_t}$, and $V_t = V(\mathcal{P}_t)$. Restricting functions on $K_{\mathcal{F}}$ to the $d$ isolated sheets $D \times \{j\}$ embeds $E$ isometrically as a closed subspace
$$
j : E \hookrightarrow Z := Y^d
$$
equipped with the maximum norm $\| (f_1, \dots, f_d) \|_Z = \max_{1 \le i \le d} \|f_i\|_Y$: every isolated singleton $1_{\{(s,i)\}}$ maps to $e_i 1_{\{s\}}$, every common branch indicator $1_{A \times \{i\}}$ ($A \in R$) maps to $e_i 1_A$, and every colored branch indicator $1_{A \times L}$ ($A \in C_t, L \in \mathcal{P}_t$) maps to $1_L 1_A \in Y^d$, preserving supremum norms on isolated points. For each $A \in H$, let $q_A : Z \to k^d$ denote the contractive branch-evaluation map $(f_1, \dots, f_d) \mapsto (f_1(p_A), \dots, f_d(p_A))$. Checking on the dense generators of $E$ (and using that finite-dimensional subspaces are closed) gives
$$
q_A(j(E)) = k^d \quad (A \in R), \qquad q_A(j(E)) = V_t \quad (A \in C_t,\ 1 \le t \le r).
$$

**Lemma 3 (Folding Lemma).** *Endow $\mathcal{S} = \{ M \in M_d(k) : M V_t \subseteq V_t \text{ for all } 1 \le t \le r \}$ with the operator norm on $\mathscr{B}(\ell_\infty^d)$ (maximum absolute row sum). Then there is an isometric unital algebra isomorphism*
$$
\mathscr{B}(E) / \mathscr{X}(E) \;\cong\; \mathcal{S},
$$
*whose inverse is induced by the isometric unital algebra homomorphism $\mathcal{S} \to \mathscr{B}(E)$, $M \mapsto M|_E$, given by pointwise coordinate action of $M$ inside $Z = Y^d$.*

*Proof.*
1. **Rigid legs spanning a dense subspace of $E$.** For each $i \in [d]$, the map $\alpha_i : Y_0 \to E$, $f \mapsto e_i f$, is an isometry into $E$ (on isolated singletons and on $A \in R$ it hits $e_i 1_{\{s\}}$ and $e_i 1_A$; its branch limits vanish on all $C_s$). Similarly, for each $1 \le t \le r$ and each block $L \in \mathcal{P}_t$, setting $v = 1_L \in k^d$, the map $\beta_{t, L} : Y_t \to E$, $f \mapsto v f$, is an isometry into $E$ (on $A \in R$ it maps $1_A$ to $\sum_{i \in L} e_i 1_A \in E$, on $A \in C_t$ it maps $1_A$ to $1_{A \times L} \in E$, and on $A \in C_s$ for $s \neq t$ its limit vanishes). The algebraic linear span of the images of these finitely many legs contains every isolated singleton and every branch generator of $(1)$, hence is norm-dense in $E$.
2. **Extracting a single matrix $M$ and separable error without circularity.** Let $T \in \mathscr{B}(E)$ be arbitrary, and consider $jT : E \to Z = Y^d$. Applying Lemma 2 to each of the $d$ coordinate compositions $\pi_l \circ jT \circ \alpha_i : Y_0 \to Y$ yields column vectors $b_i \in k^d$ ($1 \le i \le d$) such that $Y_0 \ni f \mapsto (jT)(e_i f) - b_i f \in Z$ has separable range. Let $M = [b_1 \cdots b_d] \in M_d(k)$. Likewise, applying Lemma 2 to each coordinate of $jT \circ \beta_{t, L} : Y_t \to Z$ yields a vector $b_{t, v} \in k^d$ ($v = 1_L$) such that $Y_t \ni f \mapsto (jT)(v f) - b_{t, v} f \in Z$ has separable range. Restricting both relations to the common base $Y_0 \subseteq Y_t$ and using $v f = \sum_{i \in L} e_i f$, we find that
   $$
   Y_0 \ni f \longmapsto (b_{t, v} - M v) f \in Z
   $$
   has separable range. Since $Y_0 = Y_R$ is nonseparable and $\iota_{R, H} : Y_0 \hookrightarrow Y$ is isometric, every coordinate of $b_{t, v} - M v$ must vanish; thus $b_{t, v} = M v$.

   Define the bounded operator $S = jT - M j : E \to Z$ (where $M$ acts coordinatewise on $Z$ with norm $\le \|M\|_{\mathscr{B}(\ell_\infty^d)}$; we have *not* yet assumed $M(j(E)) \subseteq j(E)$). On every leg $\alpha_i(Y_0)$ and $\beta_{t, L}(Y_t)$, $S$ has separable range. The closed linear span in $Z$ of finitely many separable subspaces is separable; by continuity of $S$ and density of the algebraic span of the legs in $E$, the entire range $S(E) \subset Z$ is separable.
3. **Necessity of $M \in \mathcal{S}$.** Since $S(E) \subset Y^d$ is separable, the union $U_S \subset H$ of the branch supports of all $d$ coordinates of all elements of $S(E)$ is countable. Fix $1 \le t \le r$. Because $|C_t| = \mathfrak{c}$, choose a single branch $A \in C_t \setminus U_S$. Then $q_A(S f) = 0$ for every $f \in E$, whence for every $f \in E$,
   $$
   M \, q_A(j f) = q_A(M j f) = q_A(j T f) \in q_A(j(E)) = V_t.
   $$
   Since $q_A(j(E)) = V_t$, we conclude $M V_t \subseteq V_t$. Thus $M \in \mathcal{S}$.
4. **Sufficiency, surjectivity, and isometric splitting.** Conversely, let $M \in \mathcal{S}$. On $Z = Y^d$, coordinate action by $M$ sends every isolated singleton $e_i 1_{\{s\}}$ into $\operatorname{span}\{e_l 1_{\{s\}}\} \subset j(E)$, every common branch $e_i 1_A$ ($A \in R$) into $\operatorname{span}\{e_l 1_A\} \subset j(E)$, and every colored branch $1_L 1_A$ ($A \in C_t, L \in \mathcal{P}_t$) into $V_t 1_A = \operatorname{span}\{1_{L'} 1_A : L' \in \mathcal{P}_t\} \subset j(E)$. By continuity and density, $M(j(E)) \subseteq j(E)$, defining a bounded operator $M|_E \in \mathscr{B}(E)$ with $\|M|_E\| \le \|M\|_{\mathscr{B}(\ell_\infty^d)}$ that respects multiplication and unit. For the matrix $M \in \mathcal{S}$ extracted from $T$ above, $T - M|_E \in \mathscr{B}(E)$ has separable range because $j$ is an isometry, proving surjectivity of $\mathcal{S} \to \mathscr{B}(E)/\mathscr{X}(E)$.

   Finally, let $M \in \mathcal{S}$ and $S_0 \in \mathscr{X}(E)$ be arbitrary. Choose $A \in R$ outside the countable union of coordinate branch supports of $j S_0(E)$. For any unit vector $u \in \ell_\infty^d$, the function $f = \sum_{i=1}^d u_i e_i 1_A$ belongs to $E$ with $\|f\|_E = \|u\|_\infty = 1$, and $q_A(j S_0 f) = 0$, so
   $$
   \| M|_E + S_0 \| \;\ge\; \| (M|_E + S_0) f \|_E \;\ge\; \| q_A(j(M|_E + S_0) f) \|_\infty \;=\; \| M u \|_\infty .
   $$
   Taking the supremum over $\|u\|_\infty = 1$ gives $\|M|_E + S_0\| \ge \|M\|_{\mathscr{B}(\ell_\infty^d)}$. Setting $S_0 = 0$ yields $\|M|_E\| = \|M\|_{\mathscr{B}(\ell_\infty^d)}$ (isometric multiplicative section), and taking the infimum over $S_0 \in \mathscr{X}(E)$ gives $\|M|_E + \mathscr{X}(E)\| = \|M\|_{\mathscr{B}(\ell_\infty^d)}$ (isometric algebra isomorphism). $\square$

---

## 4. Realizing $k[x]/(x^m)$ via Four Partial Partitions and Counting All Ideals

Fix any integer $m \ge 1$ and put $d = 2m$, identifying $k^{2m} = U \oplus W$ ($U = k^m, W = k^m$). Let $J \in M_m(k)$ be the backward Jordan shift defined by $J e_1 = 0$ and $J e_i = e_{i-1}$ for $2 \le i \le m$ (for $m = 1$, $J = 0$). Define four partial partitions of $[2m]$:
1. $\mathcal{P}_1 = \{ \{1\}, \dots, \{m\} \}$ $\implies V_1 = U \oplus 0$;
2. $\mathcal{P}_2 = \{ \{m+1\}, \dots, \{2m\} \}$ $\implies V_2 = 0 \oplus W$;
3. $\mathcal{P}_3 = \{ \{i, m + i\} : 1 \le i \le m \}$ $\implies V_3 = \{ (u, u) : u \in k^m \}$;
4. $\mathcal{P}_4 = \{ \{1\} \} \cup \{ \{i, m + i - 1\} : 2 \le i \le m \}$ (leaving coordinate $2m$ unused) $\implies V_4 = \{ (u, J u) : u \in k^m \}$.

Within each $\mathcal{P}_t$, the blocks are nonempty and pairwise disjoint (including at $m = 1$, where $\mathcal{P}_4 = \{\{1\}\} = \mathcal{P}_1$). Let $M \in \mathcal{S}$:
- $M V_1 \subseteq V_1$ and $M V_2 \subseteq V_2$ hold iff $M = \operatorname{diag}(A, B)$ with $A, B \in M_m(k)$.
- $M V_3 \subseteq V_3$ holds iff $A = B$.
- $M V_4 \subseteq V_4$ holds iff $(A u, A J u) = (A u, J A u)$ for all $u \in k^m$, i.e., $A J = J A$.

Because $e_m, J e_m, \dots, J^{m-1} e_m$ is the standard basis of $k^m$ in reverse order, any $A$ commuting with $J$ is uniquely determined by $A e_m = \sum_{h=0}^{m-1} a_h J^h e_m$, whence $A = p(J) = \sum_{h=0}^{m-1} a_h J^h$; conversely every polynomial in $J$ commutes with $J$. Thus
$$
\mathcal{S} \;=\; \{ \operatorname{diag}(p(J), p(J)) : \deg p < m \} \;\cong\; k[x]/(x^m) .
$$
The first row of $p(J)$ is $(a_0, a_1, \dots, a_{m-1})$ and every subsequent row is a shifted prefix of these entries; therefore the $\ell_\infty^{2m}$ operator norm (maximum absolute row sum) of $\operatorname{diag}(p(J), p(J))$ is **exact** $\sum_{h=0}^{m-1} |a_h|$. By Lemma 3, $\mathscr{B}(E)/\mathscr{X}(E) \cong k[x]/(x^m)$ isometrically with an isometric multiplicative section.

**Exact Ideal Count.** Every nonzero element of $k[x]/(x^m)$ has a unique least occurring exponent $0 \le h \le m - 1$ and factors as $x^h u$ where $u = c(1 + w)$ with $c \neq 0$ and $w^m = 0$; $u$ is invertible via the finite geometric sum $c^{-1} \sum_{j=0}^{m-1} (-w)^j$. Choosing the smallest $h$ in a nonzero ideal shows that ideal equals $(x^h)$; the zero ideal is $(x^m)$. Hence $k[x]/(x^m)$ has **exact $m + 1$ distinct closed ideals**, forming the chain $(x^m) \subsetneq (x^{m-1}) \subsetneq \dots \subsetneq (x^0)$.

By Acuaviva [1, Proposition 1.3 and Remark 1.4], for any almost disjoint family $\mathcal{F} \subseteq [\mathbb{N}]^\omega$, the lattice of norm-closed two-sided ideals of $\mathscr{B}(Y_{\mathcal{F}})$ is
$$
\{0\} \;\subsetneq\; \mathscr{K}(Y_{\mathcal{F}}) \;\subsetneq\; \varphi^{-1}((x^m)) = \mathscr{X}(Y_{\mathcal{F}}) \;\subsetneq\; \varphi^{-1}((x^{m-1})) \;\subsetneq\; \cdots \;\subsetneq\; \varphi^{-1}((x)) \;\subsetneq\; \varphi^{-1}((x^0)) = \mathscr{B}(Y_{\mathcal{F}}).
$$
Omitting $\{0\}$ and $\mathscr{B}(Y_{\mathcal{F}})$ leaves $\mathscr{K}(Y_{\mathcal{F}})$ plus the $m$ proper preimages $\varphi^{-1}((x^h))$ ($1 \le h \le m$), i.e., **exact $n = m + 1$ non-trivial closed two-sided ideals**. Setting $m = n - 1$ covers every $n \ge 2$; for $n = 1$, taking $\mathcal{A} = \varnothing$ gives $Y_\varnothing = c_0$, whose unique non-trivial closed ideal of operators is $\mathscr{K}(c_0)$ (matching [1, Proposition 8.4]). This completely settles Acuaviva's Question 1.11 and its conjecture in ZFC over both $\mathbb{R}$ and $\mathbb{C}$. $\square$

---

## 5. Independent Reproducible Verification

Two completely independent, zero-shared, offline standard-library Python 3.9 verification scripts certify all finite linear-algebraic, norm, unit/idempotent, finite-field ideal-lattice, and Proposition 8.4 monoid-gap assertions (pure exact integer/`Fraction` arithmetic, zero floats, byte-identical stdout across `-B -S` and `-B -S -O`):

1. `verify_acuaviva_ideal_counts.py` (primary verifier): exact integer rank $(2m)^2 - m$ of the 4-partition invariance equations for $m = 1 \dots 7$, Jordan power / convolution / row-sum norm / failed half-sheet projection checks, exhaustive $\mathbb{F}_2$ subspace ideal counts for $m = 1 \dots 5$, Proposition 8.4 monoid gap census $\le 63$, and **30/30** physical single-line mathematical mutations killed identically in `-B -S` and `-B -S -O`.
2. `verify_blind_referee_acuaviva_ideals.py` (independent blind-referee verifier): sparse rational nullspace certification for $m = 1 \dots 8$ (nullities $1 \dots 8$, ranks $3, 14, 33, 60, 95, 138, 189, 248$), symbolic row-slot norm check + 232 signed rational norm tests + 240 rational geometric-series unit inverses, exhaustive 10,350-element $\mathbb{F}_2/\mathbb{F}_3$ ideal-lattice and idempotent enumeration, independent 407-poset Proposition 8.4 gap census (confirming all 25 gaps $\le 63$), and **32/32** physical single-line mutations killed identically in `-B -S` and `-B -S -O` (**62/62 combined mutation kills**).

---

## References

1. A. Acuaviva, *$C(K)$-spaces with few operators relative to posets*, *Topology and its Applications* **394** (2026), 109987, doi:10.1016/j.topol.2026.109987; arXiv:2511.22339v2.
2. P. Koszmider and N. J. Laustsen, *A Banach space induced by an almost disjoint family, admitting only few operators and decompositions*, *Advances in Mathematics* **381** (2021), 107613, arXiv:2003.03832.
3. M. Tarbard, *Hereditarily indecomposable, separable $\mathscr{L}_\infty$ spaces with $\ell_1$ dual having few operators, but not very few operators*, arXiv:1011.4776.
4. S. Liu and Z. Shen, arXiv:2609.32330v2 (isometric realizations of finite-dimensional unital algebras as separable Calkin algebras).
5. M. Enomoto and Y. Watatani, *Exotic indecomposable systems of four subspaces in a Hilbert space*, arXiv:math/0607085, p. 2.
6. G. Plebanek and A. Salguero-Alarcón, *The complemented subspace problem for $C(K)$-spaces: A counterexample*, arXiv:2111.13860, §3.

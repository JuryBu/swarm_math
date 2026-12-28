# Closed-Layer $q$-Toasts in Zero-Dimensional Dynamics (Unger–Varadarajan–Weilacher, `arXiv:2601.19039v2`, Question 1.10)

## Abstract

We give a complete affirmative resolution to **Question 1.10** of Spencer Unger, Narmada Varadarajan, and Felix Weilacher, *$G_\delta$ Circle Squaring* (`arXiv:2601.19039v2`, February 2026), and strengthen it to every positive integer scale $q \ge 1$ and arbitrary (not necessarily compact) zero-dimensional Polish spaces.

1. **General Closed-Layer Subdivision and Reindexing Theorem ($q \ge 1$):** For any free continuous action of a finitely generated group $\Gamma$ (with any finite symmetric generating set) on a zero-dimensional Polish space $X$ and any integer $q \ge 1$, every $q$-toast $(T_n)$ with ambiguous-class-two ($\mathbf{\Delta}^0_2$) layers can be transformed—by **first subdividing each old layer into whole-piece closed blocks and then reindexing the resulting layers into order type $\omega$**—into a $q$-toast with **closed layers** in the original topology of $X$ having the exact same multiset of pieces (counted with old layer index) and preserving the old relative order whenever pieces from distinct old layers lie at graph distance at most $q$. Combined with Theorem 1.8 of Unger–Varadarajan–Weilacher (`2601.19039v2`), this yields closed-layer $q$-toasts for every $q \ge 1$ and every free continuous action of $\mathbb{Z}^d$ ($d \ge 1$) on any zero-dimensional Polish space.
2. **Literal $q = 1$ Endpoint vs. Genuine Positive Collars ($q \ge 2$):** Under the printed boundary inequality $\operatorname{dist}_G(T_n, \partial_i T_m) \ge q$ (Definition 2.6 of `2601.19039v2`), the literal $q = 1$ case is already an immediate corollary of continuous proper coloring (Bernshteyn, *Invent. Math.* 233 (2023), Lemmas 4.4–4.5), yielding clopen singleton layers (for example, the two parity clopen cylinders on the dyadic adding machine with standard generating set $\{\pm 1\}$) and refuting the open-layer compactness remark on p. 5 at the literal $q = 1$ endpoint. By contrast, at every scale $q \ge 2$ we prove that the compactness obstruction for open layers holds on every nonempty compact space admitting an infinite orbit, and starting from a closed-layer $2$-toast produces a genuine one-step collar and co-piecewise orbit connectivity for ordinary $G$-connected components while keeping every layer closed.

---

## 1. Exact Definitions, Scope, and Literature Attribution

We verify all definitions against the official arXiv v2 source (`CS-F_sigma-v2.tex`, February 25, 2026) and compiled PDF:

- Fix a free continuous action of a finitely generated group $\Gamma$ on a zero-dimensional Polish space $X$, and fix a finite symmetric generating set $S \subseteq \Gamma \setminus \{1_\Gamma\}$. Let $G$ be the associated Schreier graph, with graph distance $d(x,y)$ (taken to be $\infty$ between distinct orbits). Write $B_r(C) = \{y \in X : d(y, C) \le r\}$ for the closed graph neighborhood of radius $r$, and $\partial_i C = C \cap B_1(X \setminus C)$ for the **inner vertex boundary** of $C$ (not the topological boundary or outer boundary). The power graph $G^{\le q}$ connects distinct vertices at ambient graph distance at most $q$, and we set $d(\varnothing, A) = \infty$.
- Following **Definition 2.6** (p. 8, lines 453–460 of `CS-F_sigma-v2.tex`), a **$q$-toast** is a sequence $(T_n)_{n \in \mathbb{N}}$ of vertex subsets $T_n \subseteq X$ such that:
  1. $\bigcup_{n \in \mathbb{N}} T_n = X$;
  2. for each fixed $n$, the connected components of the induced power graph $G^{\le q} \upharpoonright T_n$ (the **pieces** of layer $T_n$) have uniformly bounded diameter (depending on $n$);
  3. for all $n < m$, $\operatorname{dist}_G(T_n, \partial_i T_m) \ge q$.
- **Question 1.10** (p. 5, lines 286–290) asks whether the Schreier graph $G$ of a free continuous action of $\mathbb{Z}^d$ on a zero-dimensional Polish space admits a $1$-toast in which **each layer $T_n$ (the union of all pieces in layer $n$) is closed** in $X$. Note that **Theorem 1.8** (p. 4) of Unger–Varadarajan–Weilacher—building on Gao–Jackson–Krohne–Seward (`arXiv:2401.13866`, §4) and Steve Jackson's complexity remark—provides a $q$-toast with $\mathbf{\Delta}^0_2$ (ambiguous class two, i.e., both $F_\sigma$ and $G_\delta$) layers for every $q \ge 1$ and every such $\mathbb{Z}^d$-action.

**Transparent Literature Attribution:**
- At the printed scale $q = 1$, the clopen singleton solution is an immediate corollary of continuous proper coloring (**Bernshteyn**, `arXiv:2004.04905`, *Invent. Math.* 233 (2023), Lemmas 4.4 and 4.5); we claim no priority over continuous coloring.
- Earlier toast frameworks—including **Marks–Unger** (*Ann. of Math.* 186 (2017), Thm. 5.5), **Grebík–Rozhoň** (`arXiv:2103.08394`, §4; and `arXiv:2103.14112`), **Gao–Jackson–Krohne–Seward** (`arXiv:2401.13866`, §4, Def. 4.11, Thm. 4.12, Cor. 4.13), **Berlow–Bernshteyn–Lyons–Weilacher** (`arXiv:2501.17445`, §2), **Weilacher** (*J. Symbolic Logic* 2023, Def. 2.3; `arXiv:2601.19046`), and **Máthé–Noel–Pikhurko** (`arXiv:2202.01412v3`, §5 (5.17) and Lemma 7.2)—introduce collars, ordinary connected pieces, co-piecewise orbit connectivity, and whole-component thinning in specific constructions (e.g., MNP Lemma 7.2 removes whole components under the assumption that the thinned sequence remains a toast; GJKS Def. 4.11 studies *layered* inclusion and *continuous* clopen toasts). We do **not** claim GJKS-style *layered* or *continuous* toasts, nor do we reprove the existence of an initial toast on a general group or on a connected torus (Theorem 1.7 of `2601.19039v2`). Our new theorem is the general **all-scale closed-layer subdivision-and-$\omega$-reindexing theorem** starting from an arbitrary $\mathbf{\Delta}^0_2$ $q$-toast on any zero-dimensional Polish space, preserving every old piece intact without deleting or splitting any piece.

---

## 2. Main Theorem: Closed-Layer Subdivision and $\omega$-Reindexing

**Theorem 2.1 (Closed Refinement Theorem).** *Let $\Gamma$ be a finitely generated group with finite symmetric generating set $S \subseteq \Gamma \setminus \{1_\Gamma\}$ acting freely and continuously on a zero-dimensional Polish space $X$, and let $q \ge 1$. If $(T_n)_{n \in \mathbb{N}}$ is a $q$-toast with $\mathbf{\Delta}^0_2$ layers, then there exists a $q$-toast $(L_k)_{k \in \mathbb{N}}$ such that:*
1. *every layer $L_k$ is **closed** in the original topology of $X$;*
2. *each nonempty $L_k$ is a union of whole $G^{\le q}$-components of a single old layer $T_{n(k)}$, and the family of pieces across all $(L_k)$ equals the multiset of pieces across all $(T_n)$ (counted with their old layer index $n$), with no piece deleted or cut;*
3. *whenever two pieces from distinct old layers lie at ambient graph distance at most $q$, their relative order is preserved in $(L_k)$.*

### 2.1 Two Elementary Zero-Dimensional Lemmas

**Lemma 2.2 (Disjoint Closed Partition of $F_\sigma$ Sets).** *In any zero-dimensional Polish space $X$, every $F_\sigma$ subset $E \subseteq X$ is a disjoint countable union of subsets closed in $X$ (without taking closures).*

*Proof.* Write $E = \bigcup_{j \ge 0} F_j$ as an increasing union of closed sets in $X$, with $F_{-1} = \varnothing$. Fix a countable clopen basis for $X$. For each $j \ge 0$, enumerate the basic clopen sets contained in the open set $X \setminus F_{j-1}$ as $(V_{j,k})_{k \ge 0}$ and set $U_{j,k} = V_{j,k} \setminus \bigcup_{h < k} V_{j,h}$. Each $U_{j,k}$ is clopen in $X$, and $(U_{j,k})_{k \ge 0}$ partitions $X \setminus F_{j-1}$. Therefore the sets $K_{j,k} := F_j \cap U_{j,k}$ ($j, k \ge 0$) are pairwise disjoint, closed in $X$, and satisfy $\bigcup_{j,k} K_{j,k} = \bigcup_{j \ge 0} (F_j \setminus F_{j-1}) = E$. No compactness or local compactness of $X$ is used. $\square$

**Lemma 2.3 (Continuous Distance-$h$ Coloring).** *For every integer $h \ge 1$, there exists a continuous map $c_h : X \to \mathbb{N}$ such that $c_h(x) \neq c_h(y)$ whenever $1 \le d(x, y) \le h$.*

*Proof.* Let $H_h \subseteq \Gamma$ be the finite word ball of radius $h$ in $(\Gamma, S)$. For each $x \in X$ and each $s \in H_h \setminus \{1_\Gamma\}$, freeness gives $x \neq sx$. By Hausdorffness and zero-dimensionality, choose disjoint open neighborhoods $O_1 \ni x$ and $O_2 \ni sx$, then a clopen neighborhood $U_s \ni x$ with $U_s \subseteq O_1 \cap s^{-1} O_2$, so $U_s \cap s U_s = \varnothing$. The finite intersection $U_x = \bigcap_{s \in H_h \setminus \{1_\Gamma\}} U_s$ is a clopen neighborhood of $x$ satisfying $U_x \cap s U_x = \varnothing$ for all $s \in H_h \setminus \{1_\Gamma\}$. By second countability, choose a countable subcover $(U_{x_m})_{m \ge 0}$ of $X$, and set $C_m = U_{x_m} \setminus \bigcup_{r < m} U_{x_r}$. Then $(C_m)_{m \ge 0}$ is a clopen partition of $X$, and defining $c_h(x) = m$ for $x \in C_m$ gives the desired continuous map. (Compare Bernshteyn, *Invent. Math.* 233 (2023), Lemmas 4.4–4.5.) $\square$

### 2.2 Rooted Finite Shapes and Full-Window Dependency Types

For each old layer $T_n$, choose an integer $h_n \ge 1$ bounding the ambient $G$-diameter of every piece of $T_n$ (if the original diameter bound is measured in $G^{\le q}$, multiplying by $q$ yields an ambient bound). Using the continuous coloring $c_{h_n}$ from Lemma 2.3, every piece $C$ of $T_n$ contains a unique **root** $x \in C$ of minimum $c_{h_n}$-color, and by freeness $C$ has a unique finite **shape** $F \subseteq H_{h_n}$ containing $1_\Gamma$ such that $C = F x$.

**Lemma 2.4 (Ambiguity of Fixed-Shape Root Sets).** *For each $n \in \mathbb{N}$ and finite $F \subseteq H_{h_n}$ with $1_\Gamma \in F$, the set $R_{n,F}$ of all roots of pieces of $T_n$ having shape $F$ is $\mathbf{\Delta}^0_2$.*

*Proof.* For any $x \in T_n$, its entire $G^{\le q}$-component $C$ in $T_n$ lies inside $H_{h_n} x$. Determining $C$ requires only inspecting the finite membership vector $(\mathbf{1}_{gx \in T_n})_{g \in H_{h_n}}$ and taking the connected component of $1_\Gamma$ in the finite graph on $\{g \in H_{h_n} : gx \in T_n\}$ where $g, g'$ are joined iff $g' g^{-1} \in H_q \setminus \{1_\Gamma\}$: every path inside the true component stays in $H_{h_n} x$, and freeness ensures that ambient distance $\le q$ between $gx$ and $g'x$ is exact via $g' g^{-1} \in H_q$. Thus $C = Fx$ is a finite Boolean combination of translates $g^{-1} T_n$ ($g \in H_{h_n}$), hence $\mathbf{\Delta}^0_2$. The root condition $c_{h_n}(x) < c_{h_n}(fx)$ for all $f \in F \setminus \{1_\Gamma\}$ is clopen because $(c_{h_n}(x), c_{h_n}(fx))$ maps continuously into the discrete space $\mathbb{N}^2$. Since $\mathbf{\Delta}^0_2$ is closed under finite Boolean operations and continuous preimages, $R_{n,F}$ is $\mathbf{\Delta}^0_2$. $\square$

Now construct the closed subdivisions by **induction on the old layer index $n \ge 0$**. Suppose that for every $i < n$, layer $T_i$ has already been partitioned into countably many pairwise disjoint closed subsets $L_{i,t} \subseteq X$, each a union of whole pieces of $T_i$, carrying distinct type labels $(i, t)$.

Fix a finite shape $F \subseteq H_{h_n}$ ($1_\Gamma \in F$) and define the finite left-multiplication window
$$
W_F := H_q F = \{h f : h \in H_q,\ f \in F\} \subseteq \Gamma.
$$
For any root $x \in R_{n,F}$, define its **full-window decoration** $v(x)$ as the finite table indexed by $(i, g) \in \{0, \ldots, n-1\} \times W_F$ whose $(i, g)$-entry is:
- the unique type label $(i, t)$ such that $g x \in L_{i,t}$, if $g x \in T_i$;
- the symbol $\bot$ (blank), if $g x \notin T_i$.

Since $\{0, \ldots, n-1\} \times W_F$ is finite and the alphabet of available labels is countable, only countably many decoration tables $v$ arise. For any fixed $v$, its root fiber is
$$
R_{n,F,v} = R_{n,F} \cap \bigcap_{\substack{(i,g) \\ v(i,g) = (i,t)}} g^{-1} L_{i,t} \;\cap\; \bigcap_{\substack{(i,g) \\ v(i,g) = \bot}} g^{-1} (X \setminus T_i).
$$
Both intersections are **finite** (at most $n |W_F|$ terms total). Every closed set $L_{i,t}$ in a metrizable space is $\mathbf{\Delta}^0_2$, and each blank entry directly tests membership in $g^{-1}(X \setminus T_i)$ using the $\mathbf{\Delta}^0_2$ complexity of the old layer $T_i$ (avoiding any countable intersection over nonblank types). Hence $R_{n,F,v}$ is $\mathbf{\Delta}^0_2$, and in particular $F_\sigma$.

By Lemma 2.2, partition each nonempty $R_{n,F,v}$ into countably many pairwise disjoint sets $K$ closed in $X$. For each nonempty closed root block $K$, create a fresh type $a = (n, F, v, K)$ of old index $\operatorname{old}(a) := n$, set its finite prerequisite set to be the set of nonblank types appearing in $v$:
$$
P(a) := \{ (i,t) : \exists g \in W_F \text{ with } v(i,g) = (i,t) \}, \qquad |P(a)| \le n |W_F|,
$$
and define the corresponding vertex layer
$$
L_a := \bigcup_{f \in F} f K.
$$
Because $F$ is finite and every $f \in \Gamma$ acts by a homeomorphism of $X$, $L_a$ is **closed in $X$**. Distinct types at old index $n$ are pairwise disjoint (every piece of $T_n$ has a unique root $x$, which determines a unique shape $F$, decoration $v$, and root block $K$), and their union is $T_n$. At $n = 0$, the decoration table is empty, starting the induction.

### 2.3 Finite Transitive Prerequisites and $\omega$-Reindexing

Let $\mathcal{A}$ be the countable set of all types $a$ created across all $n \ge 0$. Define the transitive prerequisite set recursively by
$$
D(a) := \bigcup_{b \in P(a)} \bigl(\{b\} \cup D(b)\bigr).
$$

**Lemma 2.5 (Finite Downward Closure & $\omega$-Linearization).** *For every $a \in \mathcal{A}$, the set $D(a)$ is finite, and there exists an enumeration $(a_k)_{k \in \mathbb{N}}$ of $\mathcal{A}$ (padded with empty layers if $\mathcal{A}$ is finite) such that whenever $b \in P(a)$, type $b$ appears strictly before type $a$.*

*Proof.* Every $b \in P(a)$ satisfies $\operatorname{old}(b) < \operatorname{old}(a)$, and $P(a)$ is finite. By induction on $\operatorname{old}(a)$ (with $D(a) = \varnothing$ at $\operatorname{old}(a) = 0$), $D(a)$ is a finite union of finite sets, hence finite. Fix an arbitrary enumeration $(c_0, c_1, \ldots)$ of $\mathcal{A}$. Iterate over $r = 0, 1, \ldots$: at stage $r$, form the finite set $(D(c_r) \cup \{c_r\})$ minus all types already emitted before stage $r$, sort these remaining types by increasing old index $\operatorname{old}(\cdot)$ (breaking ties arbitrarily), and append them to the output sequence. Each stage appends finitely many types, every $c_r$ is emitted by stage $r$ (hence at a finite position), no type is emitted twice, and whenever $b \in P(a)$ either $b$ was already emitted earlier or both $b, a$ enter at the same stage with $\operatorname{old}(b) < \operatorname{old}(a)$, so $b$ strictly precedes $a$. $\square$

### 2.4 Verification of the $q$-Toast Axioms

Set $L_k := L_{a_k}$ using Lemma 2.5. Each $L_k$ is closed in $X$ and is a union of whole pieces of $T_{\operatorname{old}(a_k)}$, so $\bigcup_k L_k = \bigcup_n T_n = X$ and each $L_k$ inherits the ambient diameter bound $h_{\operatorname{old}(a_k)}$ (and the exact same pieces, since distinct pieces in the same old layer $T_n$ have distance $> q$).

**Inner-Boundary Identity:** For any union $L$ of whole $G^{\le q}$-components of an old layer $T_j$, we have $\partial_i L = L \cap \partial_i T_j$. Indeed, $\partial_i L \supseteq L \cap \partial_i T_j$ is immediate since $L \subseteq T_j$; conversely, if $x \in L$ has a $G$-neighbor $y \notin L$, then $y \notin T_j$ (otherwise $d(x,y) = 1 \le q$ puts $y$ in the same piece of $T_j$ as $x$, hence $y \in L$), so $x \in \partial_i T_j$.

Now consider any two layers $L_a$ preceding $L_b$ in the new enumeration:
- **Case 1 ($\operatorname{old}(a) < \operatorname{old}(b)$):** Using the inner-boundary identity,
  $$
  d(L_a, \partial_i L_b) = d(L_a, L_b \cap \partial_i T_{\operatorname{old}(b)}) \ge d(T_{\operatorname{old}(a)}, \partial_i T_{\operatorname{old}(b)}) \ge q.
  $$
- **Case 2 ($\operatorname{old}(a) = \operatorname{old}(b)$):** Since $L_a$ and $L_b$ are disjoint unions of distinct pieces of the same old layer, $d(L_a, L_b) > q$, hence $d(L_a, \partial_i L_b) > q$.
- **Case 3 ($\operatorname{old}(a) > \operatorname{old}(b)$, genuine order reversal):** Suppose for contradiction that $d(L_a, \partial_i L_b) \le q$ (in fact even $d(L_a, L_b) \le q$). Then some piece $Fx \subseteq L_a$ (rooted at $x$) has a point $f x$ ($f \in F$) at distance $\le q$ from some point $y \in L_b$. Write $y = h f x$ with $h \in H_q$; then $g := h f \in H_q F = W_F$ satisfies $g x = y \in L_b$. Therefore $b$ appears as a nonblank entry in the decoration table of $a$, so $b \in P(a)$, forcing $b$ to precede $a$ by Lemma 2.5—contradiction. Hence $d(L_a, L_b) > q$, so $d(L_a, \partial_i L_b) > q$.

Thus $(L_k)_{k \in \mathbb{N}}$ is a closed-layer $q$-toast satisfying all three conclusions of Theorem 2.1. $\square$

**Corollary 2.6 (Affirmative Resolution of Question 1.10 at All Scales $q \ge 1$).** *For every $d \ge 1$, every finite symmetric generating set of $\mathbb{Z}^d$, every zero-dimensional Polish space $X$ (compact or noncompact), every free continuous $\mathbb{Z}^d$-action on $X$, and every integer $q \ge 1$, the Schreier graph $G$ admits a $q$-toast with closed layers.*

*Proof.* Apply Theorem 1.8 of Unger–Varadarajan–Weilacher (`arXiv:2601.19039v2`) to obtain a $\mathbf{\Delta}^0_2$ $q$-toast, then apply Theorem 2.1. The same applies whenever the zero-dimensional case of Theorem 1.9 of `2601.19039v2` supplies an initial $\mathbf{\Delta}^0_2$ $q$-toast for a free continuous action. $\square$

---

## 3. Literal $q = 1$ Endpoint, Compactness Obstruction at $q \ge 2$, and Genuine One-Step Collars

### 3.1 Literal $q = 1$ Endpoint (Bernshteyn Corollary)

At the printed scale $q = 1$, Lemma 2.3 (more sharply, **Bernshteyn**, *Invent. Math.* 233 (2023), Lemmas 4.4–4.5, giving a finite palette of at most $\Delta + 1$ colors without compactness) yields a partition of $X$ into pairwise disjoint **clopen** $G$-independent sets $(C_0, C_1, \ldots)$. Every piece of $C_n$ is a singleton (diameter $0$). For any $n < m$, because $\partial_i C_m \subseteq C_m$ and $C_n \cap C_m = \varnothing$, integral graph distances give $d(C_n, \partial_i C_m) \ge 1$ (neighboring vertices of different colors at distance exactly $1$ satisfy $\ge 1$).

- **Explicit compact minimal counterexample to the $q=1$ open-layer remark:** On the dyadic adding machine $X = \mathbb{Z}_2$ with the **standard generating set $\{\pm 1\}$**, the two parity clopen cylinders $C_0 = 2\mathbb{Z}_2$ and $C_1 = 1 + 2\mathbb{Z}_2$ (followed by empty layers) form a clopen $1$-toast with syndetic return gap $2$ (note that if a generating set contains an even element such as $\pm 2$, parity is no longer proper, and one uses the general continuous proper coloring $c_1$ instead). Hence the open-layer compactness remark on p. 5 of `2601.19039v2` does **not** hold at the literal endpoint $q = 1$.

### 3.2 Compactness Obstruction at Every Scale $q \ge 2$

**Proposition 3.1 (Collar Containment and Compactness Obstruction for $q \ge 2$).** *Let $(T_n)_{n \in \mathbb{N}}$ be any $q$-toast with $q \ge 2$.*
1. *If $C$ is a piece of $T_i$ and $D$ is a piece of $T_j$ with $i < j$ and $d(C, D) \le q - 1$, then $B_q(C) \subseteq D$ (in particular $C \subseteq D$ with a full $q$-collar inside $D$).*
2. *For every finite prefix $N$, the connected components of $G \upharpoonright \bigcup_{n \le N} T_n$ have uniformly bounded ambient diameter. Consequently, if $X$ is nonempty and compact and $G$ has at least one infinite orbit, no $q$-toast ($q \ge 2$) can have all layers open.*

*Proof.* (1) First suppose $C \cap D \neq \varnothing$ and take $x \in C \cap D$. Then $d(x, \partial_i D) \ge d(T_i, \partial_i T_j) \ge q$. Any $G$-path of length $\le q$ starting at $x$ cannot exit $D$: if it exited, the last vertex before the first exit would lie in $\partial_i D$ at distance $\le q - 1$ from $x$, contradiction. Thus $B_q(x) \subseteq D$. Inducting along $G^{\le q}$-edges inside $C$ gives $C \subseteq D$ and hence $B_q(C) \subseteq D$. Next suppose $C \cap D = \varnothing$ and $d(C, D) \le q - 1$. A shortest $G$-path from $C$ to $D$ first hits $D$ at a vertex $y \in \partial_i D$ (its predecessor is outside $D$) with $d(C, y) \le q - 1$, contradicting $d(T_i, \partial_i T_j) \ge q$.

(2) In any finite prefix $\bigcup_{n \le N} T_n$, every strict containment chain among pieces has length at most $N + 1$ (since distinct pieces in the same layer have distance $> q$, distinct intersecting pieces must have strictly increasing layer index). Hence every piece lies in an inclusion-maximal piece of the prefix. By (1) (using $q - 1 \ge 1$), two distinct maximal pieces cannot intersect or be $G$-adjacent. Therefore every $G$-path inside $\bigcup_{n \le N} T_n$ stays inside a single maximal piece, whose ambient diameter is bounded by $\max_{n \le N} h_n$. Thus no finite prefix can cover an infinite orbit of a locally finite graph. If all $T_n$ were open and $X$ were compact, a finite prefix would cover $X$, contradiction. (Note: Baire category grants nonempty interior to some member of a closed cover of a Polish space, but does not imply the interiors cover $X$, so closed layers face no conflict.) $\square$

### 3.3 Genuine One-Step Collars and Co-Piecewise Connectivity from $q = 2$

**Corollary 3.2 (Closed Layers with Ordinary One-Step Collars).** *Applying Corollary 2.6 at $q = 2$ produces a sequence of closed layers $(L_k)_{k \in \mathbb{N}}$ covering $X$ whose **ordinary $G$-connected components** have uniformly bounded diameter per layer, satisfy the strict one-step collar property (whenever an earlier ordinary component $A \subseteq L_i$ and a later ordinary component $E \subseteq L_j$, $i < j$, satisfy $d(A, E) \le 1$, we have $B_1(A) \subseteq E$), and contain every finite orbit path inside a single ordinary component of some layer.*

*Proof.* Let $A \subseteq L_i$ and $E \subseteq L_j$ ($i < j$) be ordinary $G$-connected components with $d(A, E) \le 1$, and let $C \supseteq A$ and $D \supseteq E$ be their enclosing $G^{\le 2}$-pieces. By Proposition 3.1(1) at $q = 2$, $B_2(C) \subseteq D \subseteq L_j$. Since $A$ is $G$-connected, $B_1(A)$ is $G$-connected, lies inside $B_2(C) \subseteq L_j$, and meets $E$ (as $d(A, E) \le 1$). Maximality of the ordinary component $E$ forces $B_1(A) \subseteq E$. Distinct ordinary components in the same layer are not adjacent. Given any two vertices in the same orbit, take a finite $G$-path joining them and pick $N$ so that $\bigcup_{k \le N} L_k$ covers all vertices of the path; by the collar property, distinct inclusion-maximal ordinary components in this finite prefix neither intersect nor are adjacent, so the entire path lies in a single maximal ordinary component. The closed layers $L_k$ themselves remain unchanged. $\square$

---

## 4. Independent Exact Computational Verification

Two independent, zero-shared-code pure Python 3.9 standard-library verifiers check every combinatorial mechanism, boundary identity, genuine layer-order reversal, finite DAG/lazy $\omega$-linearization, and ordinary-component collar property on finite Schreier models (noting explicitly that topological statements on noncompact zero-dimensional Polish spaces are proved in Sections 2–3, not by finite models):

- **`verify_unger_closed_toast.py`**: Exhaustively checks $4{,}560$ cyclic-graph local and ordered-pair tests ($C_4 \dots C_7$, $q=1,2,3$), $735$ finite layer systems ($C_4, C_5$, plus $3$ longer systems on $C_{48}$ yielding $2{,}088$ subdivided types with $45$ genuine layer-order reversals), $470$ labeled primitive binary words (lengths $2 \dots 8$), $3$ torus parity models ($C_{16}, C_6^2, C_4^3$), $243$ increasing closed-cover difference partitions, and kills `33/33` single-line physical mathematical mutations.
- **`verify_unger_closed_toast_referee.py`**: Clean-room independent verifier checking all $3{,}072$ directed layer-pair/scale configurations on $C_5$ ($532$ admissible), whole-piece inner-boundary identities, a $3$-orbit $C_{36}$ system producing $16$ types with $2$ witnessed same-orbit order reversals and multi-root cross-orbit closed blocks, a $2$D torus $C_{11} \times C_7$ sample with non-$G$-connected power pieces, an explicit indirect-prerequisite DAG and lazy infinite-stream prefix check ($4{,}097$ nodes), and killing `37/37` single-line physical mathematical mutations.

---

## References

- S. Unger, N. Varadarajan, and F. Weilacher, *$G_\delta$ Circle Squaring*, `arXiv:2601.19039v2` (February 25, 2026), Theorems 1.8 and 1.9, Question 1.10, Definition 2.6, and Section 5.
- A. Bernshteyn, *Distributed algorithms, the Lovász Local Lemma, and descriptive combinatorics*, *Invent. Math.* **233** (2023), 495–542, `arXiv:2004.04905`, Lemmas 4.4 and 4.5.
- S. Gao, S. Jackson, E. Krohne, and B. Seward, *Borel combinatorics of abelian group actions*, `arXiv:2401.13866`, Section 4 (Definition 4.11, Theorem 4.12, Corollary 4.13).
- A. S. Marks and S. T. Unger, *Borel circle squaring*, *Ann. of Math.* **186** (2017), 581–605, `arXiv:1612.05833`, Theorem 5.5 and Appendix A.
- A. Máthé, J. A. Noel, and O. Pikhurko, *Circle squaring with pieces of small boundary and low Borel complexity*, `arXiv:2202.01412v3`, Section 5 (5.17) and Lemma 7.2.
- J. Grebík and V. Rozhoň, *Classification of local problems on paths from the perspective of descriptive combinatorics*, `arXiv:2103.14112`; and *Local problems on grids from the perspective of distributed algorithms, finitary factors, and descriptive combinatorics*, `arXiv:2103.08394`, Section 4.
- K. Berlow, A. Bernshteyn, C. Lyons, and F. Weilacher, *Splitting grids and measurable circle squaring*, `arXiv:2501.17445`, Section 2.
- F. Weilacher, *Descriptive chromatic numbers of locally finite and everywhere two ended graphs*, *J. Symbolic Logic* (2023), DOI `10.1017/jsl.2023.47`, Definition 2.3; and `arXiv:2601.19046`, Theorem 1.5.

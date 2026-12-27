# Unconditional Affirmative Resolution of Question 4.2 in Wang and Wu (`arXiv:2612.41223v1`) on Subcubic Spanning Trees with Prescribed Odd-Degree Vertices under Ore's Condition

## Abstract

In *Subcubic spanning trees with a prescribed set of odd-degree vertices* (`arXiv:2612.41223v1 [math.CO]`, 24 December 2026), Tao Wang and Baoyindureng Wu proved (Theorem 1.2) that for any fixed graph $G$ of order $n \ge 2$ and nonempty even-cardinality subset $S \subseteq V(G)$, if $d_G(x) + d_G(y) \ge n + 1$ holds for every nonadjacent pair $xy \notin E(G)$ **and** every adjacent pair $\{x, y\} \subseteq S$, then $G$ has a subcubic spanning tree $T$ with $d_T(v) \in \{1, 3\}$ for all $v \in S$ and $d_T(v) = 2$ for all $v \in V(G) \setminus S$. Observing that for $n \ge 3$ the degree-sum condition on adjacent pairs in $S$ is used only once (in their Lemma 3.2), they asked in **Question 4.2** (Section 4.2, p. 12; `Spanning_trees.tex`, lines 673-685) whether Ore's classical Hamilton-connectedness condition alone—requiring $d_G(x) + d_G(y) \ge n + 1$ **solely for distinct nonadjacent vertices** $x, y$—suffices for every nonempty even set $S \subseteq V(G)$.

We resolve **Question 4.2** unconditionally in the affirmative for all $n \ge 2$. Our core new ingredient (**Lemma 4.1**, the *Double-Leaf-Branch Surgery Lemma*) establishes that whenever a nonspanning admissible tree $T$ has an edge inside its omitted set $R_T = V(G) \setminus V(T)$, Ore's nonadjacent degree-sum condition alone forces the existence of **two** omitted vertices (not necessarily a prespecified edge) admitting a direct two-vertex admissible extension $T'$ on $V(T) \cup \{x_1, x_2\}$ within edge-symmetric difference $\mathcal{D}(T, T') \le 8$. (We explicitly exhibit the sharp minimum-order $n = 6$ counterexample $K_6 - \{02, 13\}$ showing that the stronger *prespecified-edge* quantifier is false even without any edge-difference bound.) Combined with the inherited independent-$R_T$ extension of Wang and Wu (Section 3.3, Proposition 3.4; $\mathcal{D} \le 14$, which uses only nonadjacent pairs), Wang and Wu's $O(n^2)$ Type-(ii) edge-reduction steps are bypassed entirely: given an initial admissible tree $T_0$, at most $\lfloor n/2 \rfloor$ direct two-vertex extensions construct the spanning tree in $O(n^3)$ time (while end-to-end construction from $(G, S)$ remains $O(n^4)$ via the initial tree). Known extremal families also certify sharpness of the threshold $n + 1$ for every $n \ge 4$.

---

## 1. Source Problem and Exact Scope

- **Primary Source**: Tao Wang and Baoyindureng Wu, *Subcubic spanning trees with a prescribed set of odd-degree vertices*, `arXiv:2612.41223v1 [math.CO]` (24 December 2026, 13 pages; p. 2 Condition `(T)` & Theorem 1.2, Lemma 3.1 on pp. 7-8 [statement on p. 7, proof on p. 8], Eq. `(9)` on p. 8, Lemma 3.2 on pp. 8-9, Proposition 3.4 in Section 3.3, Proposition 4.1 in Section 4.1, and Question 4.2 in Section 4.2 on p. 12, `Spanning_trees.tex` lines 673-685).
- **Target Condition `(T)`**: For a simple undirected graph $G$ of order $n \ge 2$ and nonempty even $S \subseteq V(G)$, a spanning tree $T$ of $G$ satisfies
  $$d_T(v) \in \{1, 3\} \quad (v \in S), \qquad d_T(v) = 2 \quad (v \in V(G) \setminus S). \tag{T}$$
- **Ore's Nonadjacent Condition `(O)`**:
  $$d_G(x) + d_G(y) \ge n + 1 \qquad \text{for every pair of distinct nonadjacent vertices } x, y \in V(G). \tag{O}$$
- **Question 4.2 (p. 12)**: *Let $G$ have order $n \ge 2$ and suppose that $d_G(x) + d_G(y) \ge n + 1$ for every pair of distinct nonadjacent vertices $x, y$. Does $G$ have a spanning tree satisfying `(T)` for every nonempty even set $S \subseteq V(G)$?*
- **Scope and Prior-Art Boundaries**:
  - Prior work by Jingyu Zheng and Baoyindureng Wu (`arXiv:2503.17676`, 2025) treats odd spanning trees ($S = V(G)$, without the degree-3 cap) under minimum degree $\delta(G) \ge n/2 + 1$; Ore (1963) gives Hamilton-connectedness ($|S| = 2$). Neither resolves Question 4.2 for arbitrary nonempty even $S$ under `(O)`.
  - The independent-omitted-set extension ($\mathcal{D} \le 14$) is inherited directly from Wang and Wu's Section 3.3 / Proposition 3.4, and the two sharpness families in Proposition 2.3 come from the known Hamilton-connectedness extremal join family $L_n^{(2)} = K_2 \vee (K_1 \sqcup K_{n-3})$ (e.g. Wei-You-Lai 2019) and Wang-Wu Section 4.1 / Proposition 4.1 ($K_{m,m}$). The new mathematical contribution here is **Lemma 4.1** (eliminating the adjacent-pair degree-sum assumption via the direct $\mathcal{D} \le 8$ Double-Leaf-Branch Surgery when $e(R_T) > 0$) together with Proposition 5.1.
  - We do **not** claim that the edge-symmetric-difference constants $8$ or $14$ are optimal, nor that end-to-end construction from $(G, S)$ runs in $O(n^3)$ time (only the extension phase from a given initial admissible tree runs in $O(n^3)$ time).

---

## 2. Main Results

For two subgraphs $U, U' \subseteq G$, write $\mathcal{D}(U, U') := |E(U) \mathbin{\triangle} E(U')|$. Fix a nonempty even subset $S \subseteq V(G)$ and set $W := V(G) \setminus S$. A tree $T \subseteq G$ is *admissible* (with respect to $S$) if $|V(T)| \ge 2$, $W \subseteq V(T)$, $d_T(v) \in \{1, 3\}$ for all $v \in V(T) \cap S$, and $d_T(v) = 2$ for all $v \in W$. Write $R_T := V(G) \setminus V(T)$ and $e(X) := |E(G[X])|$.

**Theorem 2.1 (Affirmative Resolution of Question 4.2).** *Let $G$ be a simple graph of order $n \ge 2$ satisfying $(\mathrm{O})$. Then for every nonempty even subset $S \subseteq V(G)$, $G$ has a spanning tree $T$ satisfying $(\mathrm{T})$, constructible in $O(n^4)$ time.*

**Theorem 2.2 (Direct Two-Vertex Extension without Type-(ii) Steps).** *Let $G$ have order $n \ge 3$ and satisfy $(\mathrm{O})$, let $S \subseteq V(G)$ be nonempty of even cardinality, and let $T \subseteq G$ be a nonspanning admissible tree with $R_T = V(G) \setminus V(T)$. Then:*
1. *(New, Lemma 4.1) If $e(R_T) > 0$, there exist two vertices $x_1, x_2 \in R_T$ and an admissible tree $T' \subseteq G$ on $V(T) \cup \{x_1, x_2\}$ with $\mathcal{D}(T, T') \le 8$.*
2. *(Inherited from Wang-Wu Section 3.3 / Proposition 3.4) If $e(R_T) = 0$, there exists an admissible tree $T' \subseteq G$ with $|V(T')| = |V(T)| + 2$ and $\mathcal{D}(T, T') \le 14$.*

*Given $T$, such an extension is found in $O(n^2)$ time (in the adjacency-matrix / tree-adjacency-list model); hence extending a given initial admissible tree $T_0$ to a spanning tree takes at most $\lfloor (n - |V(T_0)|)/2 \rfloor$ steps and $O(n^3)$ total time.*

**Proposition 2.3 (All-Order Sharpness of $(\mathrm{O})$ via Known Extremal Families).** *For every integer $n \ge 4$, the classical Hamilton-connectedness extremal join graph $G_n := K_2 \vee (K_1 \sqcup K_{n-3})$ satisfies $d_{G_n}(x) + d_{G_n}(y) = n$ on every nonadjacent pair, yet for $S = V(K_2)$ no spanning tree satisfies $(\mathrm{T})$. Moreover, as in Wang and Wu Proposition 4.1, for every even $n = 2m \ge 4$ and every even $s$ with $2 \le s < n$, $K_{m,m}$ satisfies $d(x) + d(y) = n$ on every nonadjacent pair, yet admits an $s$-element set $S$ with no spanning tree having odd-vertex set $S$.*

---

## 3. Audit of Nonedge Sufficiency Across Preliminary Lemmas

### 3.1 Base Orders $n = 2, 3$
For $n = 2$, $(\mathrm{O})$ forces $G = K_2$ and $S = V(K_2)$, solved by $T = K_2$. For $n = 3$, any nonedge has degree sum $\le 2 < 4$, so $G = K_3$; every nonempty even $S$ has $|S| = 2$ and the $2$-edge path between the two vertices of $S$ (with the unique vertex of $W$ in the middle) satisfies $(\mathrm{T})$. Assume henceforth $n \ge 3$, $s = |S| = 2k \ge 2$, $w = |W| = n - s$.

### 3.2 Initial Admissible Tree under $(\mathrm{O})$
For a tree $U \subseteq G$, let $R_U := V(G) \setminus V(U)$, $d_X(v) := |N_G(v) \cap X|$, and $b_U(z) := \sum_{v \in N_G(z) \cap V(U)} (2 - d_U(v))$.

**Lemma 3.1 (Single-Vertex Leaf Insertion under $(\mathrm{O})$).** *Let $G$ satisfy $(\mathrm{O})$, $U \subseteq G$ be a tree, $p \in V(U)$, and $z \in R_U$ with $r := |R_U|$. If $pz \in E(G)$ or $d_{R_U}(p) + d_{R_U}(z) + b_U(z) < r + 2$, then there is a tree $U'$ on $V(U) \cup \{z\}$ with leaf $z$, $d_{U'}(p) = d_U(p) + 1$, all other $U$-degrees unchanged, and $\mathcal{D}(U, U') \le 3$.*

*Proof.* If $pz \in E(G)$, take $U' = U + pz$. Otherwise **$pz \notin E(G)$**. Root $U$ at $p$. If some directed parent-child edge $v \to u$ has $vz, pu \in E(G)$, then $v \neq p$ so $pu \notin E(U)$ and $U' = (U - vu) + pu + vz$ works ($\mathcal{D} = 3$). Else inside $V(U) \setminus \{p\}$ (size $n - r - 1$), $N_G(p) \cap V(U)$ (size $d_G(p) - d_{R_U}(p)$) is disjoint from the children of $N_G(z) \cap V(U)$ (size $d_G(z) - d_{R_U}(z) - b_U(z)$), so applying $(\mathrm{O})$ strictly to the **nonedge** $pz$ gives $d_{R_U}(p) + d_{R_U}(z) + b_U(z) \ge r + 2$, contradiction. $\square$

**Lemma 3.2 (Initial Admissible Tree under $(\mathrm{O})$).** *For $n \ge 3$ and $(\mathrm{O})$, an admissible tree $T_0 \subseteq G$ can be constructed in $O(n^4)$ time.*

*Proof.* Every degree-sum invocation in Section 2 of `arXiv:2612.41223v1` (Lemmas 2.2-2.3, Prop. 2.4) uses strictly nonadjacent pairs:
1. $G$ is $2$-connected with $\delta(G) \ge 3$ whenever non-complete (deleting a cut-vertex $v$ yields nonadjacent $x, y$ in distinct components with $d(x) + d(y) \le n - 1 < n + 1$).
2. If $w = 0$ (empty path cover $t = 0$), any edge of $G$ gives $T_0$. Otherwise ($w \ge 1$), on termination of the $O(n^4)$ path-merging cover of $G[W]$ with $t \ge 1$ paths, distinct-path ends $u, v \in W$ are **nonadjacent** ($uv \notin E(G)$) with $d_W(u) + d_W(v) \le w - t$, so $(\mathrm{O})$ on $uv$ gives $|A(u)| + |A(v)| \ge s + t + 1$ ($A(u) := N_G(u) \cap S$).
3. When $t = 1$ ($w \ge 1$): $w = 1$ uses $d_G(x) \ge 2$; $w = 2$ uses $2$-connectivity (Menger) for two disjoint $S$-$W$ edges; for $w \ge 3$, closing the Hamilton path to a cycle $C$ uses $(\mathrm{O})$ only when its ends $u, v$ are nonadjacent, and rerouting in $G_{\mathrm{aux}} = G[W] + q$ (adjacent to $x, y$) uses $(\mathrm{O})$ only when $x^+, y^+$ are nonadjacent in $G_{\mathrm{aux}}$ (hence **nonadjacent in $G$**), where $d_{G_{\mathrm{aux}}}(x^+) + d_{G_{\mathrm{aux}}}(y^+) \ge d_G(x^+) + d_G(y^+) - 2 \ge w + s - 1 \ge w + 1$.
4. For $t \ge 2$, the three-way mergers and at most two connector degree adjustments rely solely on step (2) and Lemma 3.1. $\square$

### 3.3 Omitted-Vertex Balance Lemma under $(\mathrm{O})$
For an admissible tree $T \subseteq G$, write $R := R_T$, $r := |R|$ (even since $S = R \dot\cup L \dot\cup C$ and $|L| = |C| + 2$), $L := \{v \in V(T) : d_T(v) = 1\}$, $C := \{v \in V(T) : d_T(v) = 3\}$, $B_z := N_G(z) \cap V(T)$, $b_z := d_L(z) - d_C(z)$, $L_0 := \{a \in L : d_R(a) = 0\}$, and $C_0 := \{c \in C : d_R(c) = 0\}$.

**Lemma 3.3 (Omitted-Vertex Balance under $(\mathrm{O})$).** *Assume $G$ satisfies $(\mathrm{O})$ and $T \subseteq G$ is an admissible tree with $r = |R| \ge 2$ such that **no** pair of vertices $x_1, x_2 \in R$ admits an admissible tree $T'$ on $V(T) \cup \{x_1, x_2\}$ with $\mathcal{D}(T, T') \le 6$. Then:*
1. *$d_R(a) \le 1$ for every $a \in L$;*
2. *$b_z = d_L(z) - d_C(z) \ge r + 1 - d_R(z) \ge 2$ for every $z \in R$;*
3. *$|C_0| \ge |L_0| - 2 + \sum_{z \in R} b_z \ge 2r - 2 \ge 2$, and $|L| \ge 4$, $|V(T)| \ge 6$.*

*Proof.* (1) If $a \in L$ had distinct $y_1, y_2 \in N_G(a) \cap R$, then $T + ay_1 + ay_2$ would extend $T$ with $\mathcal{D} = 2 \le 6$.
(2) If some $z \in R$ had $d_L(z) = 0$ ($b_z \le 0$): if some $a \in L$ has a neighbor $y \in R$, then $d_R(a) + d_R(z) + b_z \le 1 + (r - 1) + 0 < r + 2$, so Lemma 3.1 at $(a, z)$ plus $+ay$ gives $\mathcal{D} \le 4 \le 6$; if $e(L, R) = 0$, picking any $a \in L$ and applying Lemma 3.1 at $(a, z)$ yields $U$ where any $y \in R \setminus \{z\}$ has $d_{R_U}(a) + d_{R_U}(y) + b_U(y) \le 0 + (r - 2) + 1 < |R_U| + 2$, so a second call to Lemma 3.1 gives $\mathcal{D} \le 6$. Hence $d_L(y) \ge 1$ for all $y \in R$. Now for any $z \in R$, choose $y \in R \setminus \{z\}$ and $a \in N_G(y) \cap L$; by (1), $d_R(a) = 1$ and $az \notin E(G)$, so avoiding Lemma 3.1 at $(a, z)$ plus $+ay$ ($\mathcal{D} \le 4$) forces $1 + d_R(z) + b_z \ge r + 2$, i.e., $b_z \ge r + 1 - d_R(z) \ge 2$.
(3) By (1), $e(L, R) = |L| - |L_0|$, while $e(C, R) \ge |C| - |C_0|$ and $|C| = |L| - 2$, giving $|C_0| \ge |L_0| - 2 + \sum_{z \in R} b_z \ge 2r - 2 \ge 2$. Distinct $y, z \in R$ have disjoint leaf neighborhoods of size $\ge 2$ each, so $|L| \ge 4$, $|C| \ge 2$, and $|V(T)| \ge 6$. $\square$

---

## 4. The Double-Leaf-Branch Surgery Lemma and Proofs of Main Theorems

### 4.1 Lemma 4.1 (Double-Leaf-Branch Surgery Lemma; Theorem 2.2(1))
**Lemma 4.1.** *Let $G$ have order $n \ge 3$ and satisfy $(\mathrm{O})$, and let $T \subseteq G$ be a nonspanning admissible tree with $R = V(G) \setminus V(T)$ and $r = |R| \ge 2$. If $e(R) > 0$, then there exist two vertices $x_1, x_2 \in R$ and an admissible tree $T' \subseteq G$ on $V(T) \cup \{x_1, x_2\}$ such that $\mathcal{D}(T, T') \le 8$.*

*Proof.* Suppose for contradiction that **no** pair $\{x_1, x_2\} \subseteq R$ admits an admissible tree $T'$ on $V(T) \cup \{x_1, x_2\}$ with $\mathcal{D}(T, T') \le 8$. In particular, no pair admits $\mathcal{D}(T, T') \le 6$, so all conclusions of Lemma 3.3 hold (this global hypothesis across all pairs in $R$ is essential; see Section 5). Fix an edge $yz \in E(G[R])$; we will **never** apply $(\mathrm{O})$ to $yz$.

- **Step 1 (Independence of $B_z, B_y$ in $T$)**: If $pq \in E(T)$ has $p, q \in B_z$, then $(T - \{pq\}) \cup \{pz, zq, zy\}$ is an admissible tree on $V(T) \cup \{y, z\}$ with $\mathcal{D} = 4 \le 8$, contradiction. By symmetry, both $B_z$ and $B_y$ are independent sets in $T$.
- **Step 2 (Selection of $b_1, b_2$ and $u_1$)**: By Lemma 3.3(2), $d_L(z) \ge b_z \ge 2$; pick distinct $b_1, b_2 \in B_z \cap L$, and let $u_1$ be the unique $T$-neighbor of $b_1$. Since $|V(T)| \ge 6$, $u_1 \neq b_2$. Since $B_z$ is independent in $T$, **$u_1 z \notin E(G)$ is a nonedge**. Since $b_2 \in B_z \cap L$ and $d_R(b_2) \le 1$, $z$ is the unique $R$-neighbor of $b_2$, so $d_R(b_2) = 1$ and **$b_2 y \notin E(G)$ is a nonedge**.
- **Step 3 (First rooting: $T_1 := T - \{b_1\}$ rooted at $u_1$)**: Every $p \in B_z \setminus \{b_1\}$ lies in $V(T_1) \setminus \{u_1\}$ with $d_{T_1}(p) = d_T(p)$, so the disjoint child union $\operatorname{Ch}_z := \{q \in V(T_1) \setminus \{u_1\} : \mathrm{parent}_{u_1}(q) \in B_z \setminus \{b_1\}\}$ satisfies
  $$|\operatorname{Ch}_z| = \sum_{p \in B_z} \bigl(1 - (2 - d_T(p))\bigr) = d_G(z) - d_R(z) - b_z.$$
  If some $q \in \operatorname{Ch}_z$ (parent $p \in B_z \setminus \{b_1\}$) has $u_1 q \in E(G)$, then $u_1 q \notin E(T)$ and $T' := (T - \{b_1 u_1, pq\}) \cup \{b_1 z, zp, zy, u_1 q\}$ is admissible on $V(T) \cup \{y, z\}$ with $\mathcal{D} = 6 \le 8$, contradiction. Thus $N_G(u_1) \cap \operatorname{Ch}_z = \emptyset$. Setting $M(u_1) := (V(T) \setminus \{b_1, u_1\}) \setminus (N_G(u_1) \cup \operatorname{Ch}_z)$ and applying $(\mathrm{O})$ to the **nonedge** $u_1 z$ gives
  $$|M(u_1)| = (n - r - 2) - (d_G(u_1) - d_R(u_1) - 1) - (d_G(z) - d_R(z) - b_z) \le b_z + d_R(z) + d_R(u_1) - r - 2. \tag{4.1}$$
- **Step 4 (Second rooting: full $T$ rooted at $b_2$)**: Since $b_2 \notin B_y$, the child union $\operatorname{Ch}_y := \{q \in V(T) \setminus \{b_2\} : \mathrm{parent}_{b_2}(q) \in B_y\}$ satisfies $|\operatorname{Ch}_y| = d_G(y) - d_R(y) - b_y$. If some $q \in \operatorname{Ch}_y$ (parent $v \in B_y$) has $b_2 q \in E(G)$, then $(T - \{vq\}) \cup \{b_2 q, vy, b_2 z\}$ is admissible on $V(T) \cup \{y, z\}$ with $\mathcal{D} = 4 \le 8$, contradiction. Thus $N_G(b_2) \cap \operatorname{Ch}_y = \emptyset$. Using $d_R(b_2) = 1$, setting $M(b_2) := (V(T) \setminus \{b_2\}) \setminus (N_G(b_2) \cup \operatorname{Ch}_y)$, and applying $(\mathrm{O})$ to the **nonedge** $b_2 y$ gives
  $$|M(b_2)| = (n - r - 1) - (d_G(b_2) - 1) - (d_G(y) - d_R(y) - b_y) \le b_y + d_R(y) - r - 1. \tag{4.2}$$
- **Step 5 (Double-leaf-branch surgery across $C_0$ and final contradiction)**: Root $T$ at $b_2$. Every $c \in C_0$ has $c \notin \{b_1, b_2\}$.
  - *Case A ($c = u_1 \in C_0$)*: In $T$ rooted at $b_2$, $u_1$ has two children: $b_1$ and another child $w_1(u_1) \notin \operatorname{Ch}_y$ (since its parent $u_1 \in C_0$ is outside $B_y$). If $b_2 w_1(u_1) \in E(G)$, then $(T - \{b_1 u_1, u_1 w_1(u_1)\}) \cup \{b_1 z, z b_2, zy, b_2 w_1(u_1)\}$ is admissible ($d_{T'}(u_1) = 1, d_{T'}(b_2) = 3$) with $\mathcal{D} = 6 \le 8$, contradiction. Hence $w_1(u_1) \in M(b_2)$.
  - *Case B ($c \in C_0 \setminus \{u_1\}$)*: In $T_1 = T - \{b_1\}$ rooted at $b_2$, $c$ has two distinct children whose subtrees are vertex-disjoint; label them $w_1(c), w_2(c)$ so that **$u_1 \notin V(T_{w_2(c)})$**. Then:
    1. The parent of $w_1(c)$ in $T$ rooted at $b_2$ is $c \in C_0 \setminus B_y$, so $w_1(c) \notin \operatorname{Ch}_y$.
    2. Since $u_1 \notin V(T_{w_2(c)})$, $w_2(c) \neq u_1$ and the unique $T_1$-path from $u_1$ to $w_2(c)$ enters $T_{w_2(c)}$ via $c \to w_2(c)$; thus $c$ is also the parent of $w_2(c)$ in $T_1$ rooted at $u_1$. Since $c \in C_0 \setminus B_z$, $w_2(c) \notin \operatorname{Ch}_z$.
    If both $b_2 w_1(c) \in E(G)$ and $u_1 w_2(c) \in E(G)$ held, then $b_2 w_1(c), u_1 w_2(c)$ are distinct non-tree edges (as $c \neq b_2$, $c \neq u_1$, $w_1(c) \neq w_2(c)$, and $w_2(c) \neq b_2$), and
    $$T' := \bigl(T - \{b_1 u_1,\; c w_1(c),\; c w_2(c)\}\bigr) \cup \{b_1 z,\; z b_2,\; zy,\; b_2 w_1(c),\; u_1 w_2(c)\}$$
    merges the root component $K_{\mathrm{root}}$ with $T_{w_1(c)}$ via $b_2 w_1(c)$ (producing a tree containing $u_1$, whether $u_1 \in K_{\mathrm{root}}$, $u_1 \in T_{w_1(c)} \setminus \{w_1(c)\}$, or $u_1 = w_1(c)$), reconnects $T_{w_2(c)}$ via $u_1 w_2(c)$, and attaches $z, b_1, y$ at $b_2$. Checking degrees gives $d_{T'}(c) = 1$, $d_{T'}(b_2) = 3$, $d_{T'}(z) = 3$, $d_{T'}(y) = 1$, $d_{T'}(b_1) = 1$, and all other degrees unchanged (if $u_1 = w_1(c)$, it loses $2$ edges and gains $2$ edges), with $\mathcal{D}(T, T') = 3 + 5 = 8$, contradiction. Thus either $w_1(c) \in M(b_2)$ or $w_2(c) \in M(u_1)$.

  Partition $C_0 = C_0^{(1)} \dot\cup C_0^{(2)}$ with $C_0^{(1)} := \{c \in C_0 : w_1(c) \in M(b_2)\}$ and $C_0^{(2)} := C_0 \setminus C_0^{(1)} \subseteq \{c \in C_0 \setminus \{u_1\} : w_2(c) \in M(u_1)\}$. By uniqueness of parents in $T$ rooted at $b_2$, $c \mapsto w_1(c)$ is injective on $C_0^{(1)}$ and $c \mapsto w_2(c)$ is injective on $C_0^{(2)}$ (note $M(b_2)$ and $M(u_1)$ need not be disjoint). Combining Lemma 3.3(3) with $(4.1)$-$(4.2)$:
  $$|L_0| - 2 + b_y + b_z + \sum_{x \in R \setminus \{y, z\}} b_x \;\le\; |C_0| \;\le\; |M(b_2)| + |M(u_1)| \;\le\; b_y + b_z + d_R(y) + d_R(z) + d_R(u_1) - 2r - 3.$$
  Canceling $b_y + b_z$ and using $|L_0| \ge 0$, $b_x \ge 2$ ($x \in R \setminus \{y, z\}$), $d_R(y), d_R(z) \le r - 1$, and $d_R(u_1) \le r - 1$ (since $u_1 z \notin E(G)$) gives
  $$2r - 6 = -2 + 2(r - 2) \;\le\; 3(r - 1) - 2r - 3 = r - 6,$$
  forcing $r \le 0$, contradicting $r \ge 2$. $\square$

### 4.2 Completion of Theorems 2.2 and 2.1 and Proposition 2.3
*Proof of Theorem 2.2.* Let $T \subseteq G$ be a nonspanning admissible tree ($r = |R_T| \ge 2$).
- If $e(R_T) > 0$, Lemma 4.1 gives (1). Constructively, scanning $L \times R_T$, $C \times R_T$, and $E(G[R_T])$ takes $O(n^2)$ time; finding a failure witness of Lemma 3.3 takes at most two rooted tree scans ($O(n)$ each); if Lemma 3.3 holds, fixing one $yz \in E(G[R_T])$, scanning $B_z, B_y$ for a tree edge, and running two $O(n)$ DFS/BFS traversals (with entry/exit timestamps so deciding $u_1 \notin V(T_{w_2(c)})$ is $O(1)$ per $c \in C_0$) finds $T'$ in $O(n^2)$ time.
- If $e(R_T) = 0$, $R_T$ is independent, so **every distinct pair $y, z \in R_T$ is nonadjacent** and satisfies $d_G(y) + d_G(z) \ge n + 1$ under $(\mathrm{O})$ with $d_{R_T}(y) = d_{R_T}(z) = 0$. Therefore Wang and Wu's independent-$R_T$ proof (Section 3.3, Proposition 3.4, together with their Lemma 3.3 *Two choices of the root* and Eq. `(9)`) applies verbatim under $(\mathrm{O})$: if no admissible $T'$ with $|V(T')| = |V(T)| + 2$ has $\mathcal{D}(T, T') \le 14$, then Lemma 3.3 applies to $T$ and to any single-vertex replacement $U$ of $c \in C_0$ (with $N_T(c) \subseteq B_z$) by $z \in R_T$ ($\mathcal{D}(T, U) = 6$), $B_z$ is independent in $T$ for all $z \in R_T$, and $\sum_{z \in R_T} h_z \le \sum_{z \in R_T} b_z - r(r + 2)$, where $h_z = n - r - 1 - 2|B_z| + b_z$ counts edges of $T$ disjoint from $B_z$. Letting $P := \{c \in C_0 : N_T(c) \subseteq B_z\ \forall z \in R_T\}$, any uncovered edge incident to two vertices of $C_0$ contributes to all $r \ge 2$ terms $h_z$, so $|C_0 \setminus P| \le \sum_{z \in R_T} h_z$ and $|P| \ge |L_0| - 2 + r(r + 2) > |L_0|$. Applying Lemma 3.3 to single-vertex replacements gives $\emptyset \neq F_c := N_G(c) \cap L \subseteq L_0$ for every $c \in P$; by pigeonhole, distinct $c, d \in P$ share $a \in F_c \cap F_d \subseteq L_0$. Moreover **$cd \notin E(T)$** (if $cd \in E(T)$, $c \in P \implies d \in B_z$, contradicting $d \in C_0$). Simultaneously replacing $c, d$ by distinct $y, z \in R_T$ and adding $ac, ad$ gives an admissible tree $T'$ with $|V(T')| = |V(T)| + 2$ and $\mathcal{D}(T, T') \le 12 + 2 = 14$, contradiction. Constructively, scanning $B_z$ and intersections takes $O(n^2)$ time.
Since $|V(T)|$ increases by $2$ per step, at most $\lfloor (n - |V(T_0)|)/2 \rfloor$ steps take $O(n^3)$ time. $\square$

*Proof of Theorem 2.1.* Immediate from Section 3.1 ($n = 2$), Lemma 3.2 ($O(n^4)$ initial tree $T_0$), and Theorem 2.2 ($O(n^3)$ extension phase). $\square$

*Proof of Proposition 2.3.* In the known extremal join graph $G_n = K_2 \vee (K_1 \sqcup K_{n-3})$ ($n \ge 4$, e.g. $L_n^{(2)}$ of Wei-You-Lai 2019), the unique nonedge type connects $K_1$ to $K_{n-3}$ with degree sum $2 + (n - 2) = n$. For $S = V(K_2)$, any spanning tree satisfying $(\mathrm{T})$ must be a Hamilton path with endpoints $S$, whose deletion leaves a connected path of order $n - 2 \ge 2$, contradicting $G_n - S = K_1 \sqcup K_{n-3}$. In $K_{m,m}$ ($n = 2m \ge 4$, nonedge sum $2m = n$; Wang and Wu Proposition 4.1), every spanning tree $T$ has sum of degrees on bipartition side $A$ equal to $n - 1$, forcing $|O(T) \cap A| \equiv n - 1 \pmod 2$. For any even $s$ with $2 \le s < n$, the feasible values of $|S \cap A|$ span $[\max(0, s - m), \min(s, m)]$, containing at least two consecutive integers; choosing $|S \cap A| \not\equiv n - 1 \pmod 2$ rules out every spanning tree (even without the degree-3 cap). $\square$

---

## 5. Sharpness of the Existential Quantifier in Lemma 4.1 (Minimum $n = 6$ Counterexample to Prespecified-Edge Extension)

It is essential that Lemma 4.1 asserts the existence of **some** extendable pair $\{x_1, x_2\} \subseteq R$ rather than claiming that **every prespecified edge** $yz \in E(G[R])$ must itself admit an admissible tree on $V(T) \cup \{y, z\}$.

**Proposition 5.1 (Failure of the Prespecified-Edge Version at Minimum Order $n = 6$).** *Let $G := K_6 - \{02, 13\}$ on $V = \{0, 1, 2, 3, 4, 5\}$, $S = V$, $T = \{01\}$ (admissible with $W = \emptyset$), and prespecified omitted edge $yz = 23 \in E(G[R])$. Then $G$ satisfies $(\mathrm{O})$ (indeed $\delta(G) = 4$ and every nonedge has degree sum $8 \ge 7$), yet **no** admissible tree on $V(T) \cup \{2, 3\} = \{0, 1, 2, 3\}$ exists (for any symmetric difference).*

*Proof.* The induced subgraph $G[\{0, 1, 2, 3\}]$ is precisely the $4$-cycle $0-1-2-3-0$. A spanning tree of $\{0, 1, 2, 3\}$ with all vertex degrees odd must have degree sequence $(3, 1, 1, 1)$ (i.e. $K_{1,3}$), impossible since $\Delta(C_4) = 2$. Meanwhile, selecting the alternative omitted pair $\{4, 5\} \subseteq R$ gives the admissible extension $T' = \{01, 04, 05\}$ on $V(T) \cup \{4, 5\}$ with $\mathcal{D}(T, T') = 2$.

*Analytic proof that $n = 6$ is minimal (no computer check required):* For $2 \le n \le 5$, since $|V(T)| \ge 2$ and $r = |R|$ is a positive even integer, any nonspanning admissible tree with $e(R) > 0$ must have $r = 2$. Hence the prespecified edge $yz$ is the **only** unordered pair in $R$, so Lemma 4.1's existential statement immediately guarantees that $yz$ itself admits an admissible extension on $V(T) \cup \{y, z\}$. (This agrees with exhaustive verification across all $33,866$ labeled graphs on $2 \le n \le 6$.) $\square$

---

## References

1. M. O. Albertson, D. M. Berman, J. P. Hutchinson, and C. Thomassen, *Graphs with homeomorphically irreducible spanning trees*, J. Graph Theory **14** (1990), 247-258.
2. G. Gutin and A. Yeo, *Perfect forests in graphs and their extensions*, J. Graph Theory **101** (2022), 572-592.
3. O. Ore, *Hamilton connected graphs*, J. Math. Pures Appl. (9) **42** (1963), 21-27.
4. T. Wang and B. Wu, *Subcubic spanning trees with a prescribed set of odd-degree vertices*, preprint (24 December 2026), `arXiv:2612.41223v1 [math.CO]`.
5. J. Wei, Z. You, and H.-J. Lai, *Spectral analogues of Erdős’ theorem on Hamilton-connected graphs*, Appl. Math. Comput. **340** (2019), 242–250, doi:10.1016/j.amc.2018.08.005.
6. J. Zheng and B. Wu, *Odd spanning trees of a graph*, preprint (2025), `arXiv:2503.17676 [math.CO]`.

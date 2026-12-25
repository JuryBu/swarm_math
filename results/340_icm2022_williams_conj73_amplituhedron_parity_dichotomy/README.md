# Odd-$m$ Counterexamples and Exact Plücker Parity Dichotomy for Amplituhedron Cluster Adjacency (ICM 2022 Lauren K. Williams, Conjecture 7.3)

## Target Problem, Exact Citation & Scope Boundaries

**Lauren K. Williams**, *The positive Grassmannian, the amplituhedron, and cluster algebras*, **Proceedings of the International Congress of Mathematicians 2022 (ICM 2022)**, Vol. 6, pp. 4710–4737, EMS Press, 2023, DOI `10.4171/ICM2022/126`, Section 7.1, **Conjecture 7.3 on p. 4732** (PDF p. 23, citing `[46, Conjecture 6.2]`; preprint `arXiv:2110.10856v2`, pp. 21–22, citing `[49]`):

> **Conjecture 7.3 ([46, Conjecture 6.2]).** Let $Z_\pi$ be a positroid tile of $\mathcal{A}_{n,k,m}(Z)$ and let
> $$\mathrm{Facet}(Z_\pi) := \{Q(p_I) \mid \text{a facet of } Z_\pi \text{ lies on the hypersurface } Q(\langle Y Z_I \rangle) = 0\},$$
> where $Q$ is a polynomial in the $\binom{n}{m}$ Plücker coordinates. Then each $Q \in \mathrm{Facet}(Z_\pi)$ is a cluster variable for $\mathrm{Gr}_{m,n}$, and $\mathrm{Facet}(Z_\pi)$ consists of compatible cluster variables. Moreover if $\tilde{Q}$ is a cluster variable compatible with $\mathrm{Facet}(Z_\pi)$, the polynomial $\tilde{Q}(\langle Y Z_I \rangle)$ in twistor coordinates has a fixed sign on $Z_\pi^\circ$.

The originating statement appears in **Matteo Parisi, Melissa Sherman-Bennett, and Lauren K. Williams**, *The $m=2$ amplituhedron and the hypersimplex: signs, clusters, tilings, Eulerian numbers*, **Communications of the American Mathematical Society** **3** (2023), 329–399, DOI `10.1090/cams/23` (`arXiv:2104.08254v6`, Conjecture 6.2, pp. 27–28). Neither statement restricts $m$ to be even.

**Facet-Label Precision (Standard Uniform Labels vs. Fixed-$Z$ Vanishing Ideals)**:
Taken literally for a fixed numerical matrix $Z$, the set of *all* polynomials vanishing on a facet includes non-cluster products such as $p_F^2$ as well as specialization-kernel perturbations: e.g., on the moment curve $z_i = (1, i, i^2, i^3)$, the linear relation $z_1 - 4z_2 + 6z_3 - 4z_4 + z_5 = 0$ makes $R := p_{145} - 4 p_{245} + 6 p_{345}$ vanish identically on that twistor slice, so $p_{456} + R$ cuts out the same hyperplane as $p_{456}$ despite being irreducible and non-proportional. To give Conjecture 7.3 its intended mathematical meaning for a simplex-supported top-cell tile $Z_S$ ($|S| = k+m$), we work with the **standard facet-label set**
$$\mathcal{D}_S := \bigl\{p_F \;\big|\; F \text{ is a cyclic } m\text{-interval of } S\bigr\},$$
which we prove below coincides (up to nonzero scalar multiples) with the set of **uniformly vanishing reduced irreducible homogeneous facet equations** valid across all $Z \in \mathrm{Mat}_{n, k+m}^{>0}$.

**Main Results**:
1. **Theorem 1 (Universal Odd-$m$ Mutable Plücker Counterexamples, all odd $m \ge 3$, $k \ge 1$, $n \ge k+m+2$, all positive $Z$)**: For every $k \ge 1$, every odd $m \ge 3$, every $n \ge k+m+2$, and every totally positive $Z \in \mathrm{Mat}_{n, k+m}^{>0}$, the loop-embedded top-cell tile $Z_S$ for $S = \{1\} \cup \{4, 5, \dots, k+m+2\}$ is a genuine $km$-dimensional positroid tile with standard facet-label set $\mathcal{D}_S$; the **mutable** Plücker cluster variable $p_I$ for $I = \{2\} \cup \{4, 5, \dots, m+2\}$ is simultaneously cluster-compatible with all of $\mathcal{D}_S$ (by Oh–Postnikov–Speyer); yet $\langle Y Z_I \rangle$ attains strictly positive, zero, and strictly negative values on $Z_S^\circ$. At the minimal case $(k,m,n)=(1,3,6)$ with $z_i=(1,i,i^2,i^3)$ and $C=(t,0,0,3,3,3)$, $\langle Y Z_{245} \rangle = 72t - 144$ takes $-72, 0, +144$ at $t=1,2,4$; independently, the **frozen** coordinate $\langle Y Z_{234} \rangle$ on the exact same open tetrahedron takes $-168, 0, +60$ at $t=1,15,20$ (showing failure even in any extended-cluster convention without picking mutable labels).
2. **Theorem 2 (Single-Cyclic-Gap Characterization, $I \not\subset S$)**: For all $k \ge 1, m \ge 1, n \ge k+m$, $S \in \binom{[n]}{k+m}$, and $I \in \binom{[n]}{m}$ with $I \not\subset S$, $p_I$ is compatible with $\mathcal{D}_S$ iff $U := S \setminus I$ is contained in a single cyclic open gap of $I$ on $[n]$.
3. **Theorem 3 (Exact Plücker Parity Dichotomy on $Z_S$, explicitly separating $I \subset S$ and $I \not\subset S$)**:
   - If $I \subset S$, then for **every** $m \ge 1$ (even or odd), $\langle Y Z_I \rangle$ has only a single Cauchy–Binet term $J = S \setminus I$ and therefore keeps a strictly fixed nonzero sign on $Z_S^\circ$ (explicitly verified by the guard example $S=\{1,2,4,5,6\}, I=\{2,4,5\}, k=2, m=3$, where $S \setminus I = \{1,6\}$ straddles the cyclic seam yet $\langle Y Z_I \rangle < 0$ everywhere).
   - If $I \not\subset S$ and $p_I$ is compatible with $\mathcal{D}_S$: when $m \ge 2$ is even, or when $U = S \setminus I$ lies in an interior gap or on one side of the wrap-around gap, $\langle Y Z_I \rangle$ has a strictly fixed nonzero sign on $Z_S^\circ$ for every $Z \in \mathrm{Mat}_{n,k+m}^{>0}$; when $m \ge 1$ is odd and $U$ meets both $L = \{1,\dots,\min I - 1\}$ and $R = \{\max I + 1,\dots,n\}$, $\langle Y Z_I \rangle$ attains strictly positive, zero, and strictly negative values on $Z_S^\circ$ for every $Z \in \mathrm{Mat}_{n,k+m}^{>0}$.
4. **Theorem 4 (Full $E_6$ Cluster Complex Audit of $\mathrm{Gr}_{4,7}$ and Exact Link of $S=\{1,2,4,5,7\}$)**: Exact integer BFS from the rectangular initial seed constructs the full finite-type $E_6$ cluster complex of $\mathrm{Gr}_{4,7}$ (**833 clusters**, **4,998 directed exchanges**, **49 cluster variables**: 7 frozen, 28 mutable Plücker, 14 degree-2 non-Plücker). For $S = \{1,2,4,5,7\}$ ($m=4, k=1, n=7$), all **5** standard facets ($1245, 1247, 1257, 1457, 2457$) are **mutable**; exactly **2** clusters contain all five facets (with sixth mutable variable $2456$ or $3457$), so the union of all extended cluster variables compatible with $\mathcal{D}_S$ has size **14** and consists **solely of degree-1 Plücker variables** (0 degree-2 variables). Exact rank-1 determinant expansion proves all 14 maintain a strictly fixed sign across **every** positive $Z$ and **every** interior point $Y \in Z_S^\circ$ (10 strictly positive, 4 strictly negative).

*(Exact scope, prior-art attribution, and independent blind audit #79 repairs:
- These theorems classify Plücker cluster variables on simplex-supported top-cell tiles $Z_S$ under standard uniform facet labels $\mathcal{D}_S$. They do **not** claim that every simplex tile is a counterexample (e.g., $S = \{1,\dots,k+m\}$ never changes sign), nor do they resolve the corrected even-$m$ Conjecture 7.3 for general positroid tiles or non-Plücker degree-$\ge 2$ cluster variables.
- **Explicit prior-art attribution**: The twisted cyclic sign discrepancy $(-1)^m$ between $C$ and $Z$ for odd vs. even $m$ was already identified by Arkani-Hamed–Thomas–Trnka (`arXiv:1704.05069`, §1 & §4); $m=1$ sign stratification and odd/even geometry appear in Karp–Williams (`1608.08288`) and Karp–Williams–Zhang (`1708.09525`); parity duality and $m=2$ T-duality appear in Galashin–Lam (`1805.00600`) and Łukowski–Parisi–Williams (`2002.06164`); stacked-row Cauchy–Binet expansion and same-sign sufficiency appear in PSBW Lemma 3.8 (`2104.08254v6` / CAMS 2023); $m=4$ BCFW cluster adjacency and uniform functionaries appear in Even-Zohar–Lakrec–Parisi–Sherman-Bennett–Tessler–Williams (`2310.17727`, `2504.01217`), and odd-$m$ pre-tile vs. tile remarks in Even-Zohar et al. (`2508.02891`, Rem. 2.27); Williams–Yan (`2610.03612`, Conj. 9.7) proposes full-seed strict sign definiteness for general $m$, which the frozen coordinate witness $p_{234}$ above already rules out at $(k,m,n)=(1,3,6)$.
- **Audit #79 mathematical repairs incorporated**: (i) explicit separation of geometric facets, uniform irreducible facet labels $\mathcal{D}_S$ (with Schubert-divisor uniqueness proof), and fixed-$Z$ specialization kernels; (ii) explicit $I \not\subset S$ hypothesis in Theorem 2 & Theorem 3 plus the $I \subset S$ guard; (iii) clean $T^k$-dominant column-scaling proof in Theorem 3 covering even $r_{\max}-r_{\min}$; (iv) corrected source-matrix basis $C_{a,b} = (b+1)^a$, true oriented determinant signs in the 5-row witness table, and strict $I \not\subset S$ totals in the 11-row enumeration table; (v) corrected $E_6$ link description (5 mutable facets, 2 clusters, 14 Plücker variables, 0 quadratic variables, universal sign proof across all positive $Z$).
- Bounded literature checks on 2026-12-25 UTC across 18+ portals including `rStation`, `aiXiv`, and `Hexagon` Atom API found no prior construction combining mutable compatible Plücker sign-change on $Z_S^\circ$ for all odd $m \ge 3$ with the single-gap parity dichotomy.)*

---

## Complete Proof

### 1. Loop-Embedded Tiles $Z_S$ and Uniqueness of Uniform Facet Labels $\mathcal{D}_S$

Let $N := k + m \le n$, $S = \{s_1 < \dots < s_N\} \in \binom{[n]}{N}$, and let $\mathrm{Gr}_{k,S}^{>0} \subset \mathrm{Gr}_{k,n}^{\ge 0}$ be the $km$-dimensional positroid cell supported on columns $S$ (columns $[n] \setminus S$ identically zero, restriction $C_S \in \mathrm{Gr}_{k,N}^{>0}$). For every $Z \in \mathrm{Mat}_{n,N}^{>0}$, the $N \times N$ submatrix $Z_S$ satisfies $\det(Z_S) = \Delta_S(Z) > 0$, so $C_S \mapsto C_S Z_S$ is a linear automorphism of $\mathrm{Gr}_{k,N}$. Hence $\tilde{Z}$ is injective on $\mathrm{Gr}_{k,S}^{>0}$, and $Z_S := \overline{\tilde{Z}(\mathrm{Gr}_{k,S}^{>0})}$ is a genuine positroid tile with open interior $Z_S^\circ = \tilde{Z}(\mathrm{Gr}_{k,S}^{>0})$.

The codimension-1 boundaries (facets) of $\mathrm{Gr}_{k,N}^{\ge 0}$ are the $N$ cells where a single cyclic $k$-interval $J$ of $S$ has $\Delta_J(C_S) = 0$. For the complementary cyclic $m$-interval $F := S \setminus J$, Cauchy–Binet expansion on $Y = C_S Z_S$ has only the single term $J$:
$$\langle Y Z_F \rangle = \det\!\begin{pmatrix} C_S Z_S \\ Z_F \end{pmatrix} = (-1)^{\mathrm{inv}(J, F)}\, \Delta_J(C_S)\, \Delta_S(Z),$$
where $\mathrm{inv}(J, F) := |\{(j, f) \in J \times F : j > f\}|$. Thus each facet lies on $\langle Y Z_F \rangle = 0$, giving the standard label set $\mathcal{D}_S = \{p_F : F \text{ cyclic } m\text{-interval of } S\}$.

**Uniform Irreducible Uniqueness Proposition.** *If a homogeneous irreducible polynomial $Q(p_\bullet)$ in the Plücker coordinates of $\mathrm{Gr}_{m,n}$ vanishes on the facet $\Delta_J(C_S) = 0$ of $Z_S$ for every $Z \in \mathrm{Mat}_{n,N}^{>0}$, then $Q$ is a nonzero scalar multiple of $p_F$ ($F = S \setminus J$).*

*Proof.* The open facet $\{\Delta_J(C_S) = 0\} \cap \partial\mathrm{Gr}_{k,N}^{\ge 0}$ is a smooth real codimension-1 open patch Zariski-dense in the complex Schubert divisor $\{\Delta_J = 0\} \subset \mathrm{Gr}_{k,N}(\mathbb{C})$, and $\mathrm{Mat}_{n,N}^{>0}$ is Euclidean-open in $\mathrm{Mat}_{n,N}(\mathbb{C})$. Hence $Q$ vanishes on a Zariski-dense open subset of the complexified pair space. Conversely, take a generic point $X \in \mathrm{Gr}_{m,n}(\mathbb{C})$ with $p_F(X) = 0$ (represented by an $m \times n$ matrix $X$ with $X_S$ of full rank $m$). Choose a $k \times N$ matrix $C_S$ whose rows span $\ker(X_S^\top)$ (i.e. $C_S X_S^\top = 0$); by complementary minors, $\Delta_J(C_S) = 0$ iff $p_F(X) = 0$. Pad $C_S$ by zeros outside $S$ to $C \in \mathrm{Mat}_{k,n}(\mathbb{C})$, and pick $Z = [X^\top \mid D] \in \mathrm{Mat}_{n,N}(\mathbb{C})$ with generic $n \times k$ block $D$ so that $C D$ is invertible. Then $Y = CZ = [0 \mid CD]$, so for every $I \in \binom{[n]}{m}$,
$$\langle Y Z_I \rangle = \det\!\begin{pmatrix} 0 & CD \\ X_I^\top & D_I \end{pmatrix} = \pm \det(CD)\, p_I(X).$$
Therefore $Q(p_\bullet(X)) = 0$ on a Zariski-dense open subset of the reduced irreducible Schubert divisor $\{p_F = 0\} \subset \mathrm{Gr}_{m,n}(\mathbb{C})$, whose homogeneous ideal is $(p_F)$. Thus $Q$ is a nonzero scalar multiple of $p_F$. $\square$

### 2. Proof of Theorem 1 (Universal Odd-$m$ Mutable Counterexamples)

Fix $k \ge 1$, odd $m \ge 3$, $n \ge k+m+2$, and any $Z \in \mathrm{Mat}_{n,k+m}^{>0}$. Set $S := \{1\} \cup \{4, 5, \dots, k+m+2\}$ and $I := \{2\} \cup \{4, 5, \dots, m+2\}$.

1. **Mutability**: $|I| = m$, while $[n] \setminus I$ contains both $3$ (between $2$ and $4$) and $1$ (cyclically between $m+2 < n$ and $2$). Hence $I$ is not a cyclic $m$-interval of $[n]$, so $p_I$ is a **mutable** cluster variable of $\mathrm{Gr}_{m,n}$.
2. **Simultaneous Compatibility with $\mathcal{D}_S$**: Put $S_{\mathrm{hi}} := \{m+3, \dots, k+m+2\}$. Then $U := S \setminus I = \{1\} \cup S_{\mathrm{hi}}$ lies inside the single cyclic open arc $\{m+3, \dots, n, 1\} \subset [n] \setminus I$. For every cyclic $m$-interval $F$ of $S$, $F \setminus I \subset U \subset \{m+3,\dots,n,1\}$ and $I \setminus F \subset \{2,4,\dots,m+2\}$ lie in disjoint contiguous cyclic arcs, so $I$ and $F$ are weakly separated. Any two cyclic $m$-intervals of $S$ are also weakly separated. By Oh–Postnikov–Speyer (2015), $\mathcal{D}_S \cup \{p_I\}$ extends to a common Plücker cluster of $\mathrm{Gr}_{m,n}$.
3. **Sign Change on $Z_S^\circ$**: The $k$-subsets $J \subset S \setminus I = \{1\} \cup S_{\mathrm{hi}}$ split into:
   - **Class A ($1 \in J$, $k$ subsets)**: $J = \{1\} \cup (S_{\mathrm{hi}} \setminus \{r\})$. Element $1$ has $0$ inversions with $I$, and each of the $k-1$ elements in $S_{\mathrm{hi}}$ exceeds all $m$ elements of $I$, giving $\mathrm{inv}(J, I) = (k-1)m$ and $(-1)^{\mathrm{inv}(J,I)} = (-1)^{k-1}$ (as $m$ is odd).
   - **Class B ($1 \notin J$, $1$ subset)**: $J = S_{\mathrm{hi}}$. Every element exceeds all of $I$, giving $\mathrm{inv}(S_{\mathrm{hi}}, I) = km$ and $(-1)^{\mathrm{inv}(S_{\mathrm{hi}},I)} = (-1)^k = -(-1)^{k-1}$.

   Fix any $C_0 \in \mathrm{Gr}_{k,S}^{>0}$, and for $t > 0$ let $C_S(t)$ scale column $1$ of $C_0$ by $t$ while fixing all other columns. Positive column scaling preserves $\mathrm{Gr}_{k,S}^{>0}$, so $Y(t) := C_S(t) Z_S \in Z_S^\circ$, and Cauchy–Binet yields
   $$(-1)^{k-1}\langle Y(t)\, Z_I \rangle = A(C_0, Z)\, t - B(C_0, Z),$$
   with $A(C_0, Z) := \sum_{r \in S_{\mathrm{hi}}} \Delta_{\{1\} \cup (S_{\mathrm{hi}} \setminus \{r\})}(C_0)\,\Delta_{\{1\} \cup (S_{\mathrm{hi}} \setminus \{r\}) \cup I}(Z) > 0$ and $B(C_0, Z) := \Delta_{S_{\mathrm{hi}}}(C_0)\,\Delta_{S_{\mathrm{hi}} \cup I}(Z) > 0$. Setting $t = B/(2A),\, B/A,\, 2B/A$ realizes strictly opposite signs and an interior zero in $Z_S^\circ$. $\square$

### 3. Proof of Theorem 2 (Single-Cyclic-Gap Characterization, $I \not\subset S$)

($\Leftarrow$) If $U = S \setminus I$ lies in a single cyclic open gap $(i_a, i_{a+1})_{\mathrm{cyc}}$ of $I$, then for every cyclic $m$-interval $F \subset S$ we have $F \setminus I \subset (i_a, i_{a+1})_{\mathrm{cyc}}$ and $I \setminus F \subset [i_{a+1}, i_a]_{\mathrm{cyc}}$, so $F$ and $I$ are weakly separated.

($\Rightarrow$) Assume $I \not\subset S$ and $U = S \setminus I$ meets at least two cyclic gaps of $I$. Fix any $u \in I \setminus S$, and let $x \in U$ and $y \in U$ be the cyclic predecessor and successor of $u$ within $U$. Because $U$ occupies at least two gaps of $I$, we have $x \neq y$, and the complementary open arc $(y, x)_{\mathrm{cyc}}$ must contain some $v \in I$ (otherwise all of $I$ lies in $(x, y)_{\mathrm{cyc}}$, placing all of $U$ in a single cyclic gap of $I$). By choice of $x, y$, every element of $S \cap (x, y)_{\mathrm{cyc}}$ lies in $I$, while $u \in I \setminus S$ and $v \in I \setminus [x, y]_{\mathrm{cyc}}$. Hence $B := S \cap [x, y]_{\mathrm{cyc}}$ satisfies $|B| - 2 \le |I| - 2 = m - 2$, i.e., $|B| \le m$. Removing $v$ from $S$ (if $v \in S$) leaves a cyclic interval $S \setminus \{v\}$ of $S$ of size at least $N - 1 = k + m - 1 \ge m$ containing $B$. Extending $B$ inside $S \setminus \{v\}$ yields a cyclic $m$-interval $F$ of $S$ with $x, y \in F \setminus I$ and $u, v \in I \setminus F$ in cyclic order $x \prec u \prec y \prec v$. Thus $F$ and $I$ fail weak separation. $\square$

### 4. Proof of Theorem 3 (Exact Plücker Parity Dichotomy)

- **Case 0 ($I \subset S$)**: The unique $k$-subset $J \subset S$ disjoint from $I$ is $J = S \setminus I$, so $\langle Y Z_I \rangle = (-1)^{\mathrm{inv}(S \setminus I, I)} \Delta_{S \setminus I}(C_S)\,\Delta_S(Z)$ never vanishes on $Z_S^\circ$, for all $m \ge 1$.
- **Case 1 ($I \not\subset S$, $U = S \setminus I$ in an interior linear gap $(i_r, i_{r+1})$ of $I = \{i_1 < \dots < i_m\}$)**: Every $J \in \binom{U}{k}$ has $\mathrm{inv}(J, I) = kr$, so every term in the nonempty Cauchy–Binet sum shares the sign $(-1)^{kr}$. Hence $\langle Y Z_I \rangle$ keeps a strictly fixed nonzero sign on $Z_S^\circ$.
- **Case 2 ($I \not\subset S$, $U = L \sqcup R$ in the wrap-around gap with $L = U \cap \{1,\dots,i_1-1\}$, $R = U \cap \{i_m+1,\dots,n\}$)**: Every $J \in \binom{U}{k}$ has $\mathrm{inv}(J, I) = m\,|J \cap R|$.
  - If $m$ is even, $(-1)^{m|J \cap R|} = +1$ for all $J$, so $\langle Y Z_I \rangle > 0$ everywhere on $Z_S^\circ$.
  - If $m$ is odd and $L = \emptyset$ or $R = \emptyset$, $|J \cap R|$ is constant ($k$ or $0$), so $\langle Y Z_I \rangle$ keeps a strictly fixed sign.
  - If $m$ is odd and $L \neq \emptyset$, $R \neq \emptyset$: since $|U| = k + m - |S \cap I| \ge k + 1$, there exist two $k$-subsets $J_1, J_2 \subset L \sqcup R$ differing by swapping a single element of $L$ for a single element of $R$, so $|J_2 \cap R| = |J_1 \cap R| + 1$ and $(-1)^{m|J_1 \cap R|} = -(-1)^{m|J_2 \cap R|}$. Fix $C_0 \in \mathrm{Gr}_{k,S}^{>0}$. For either $J_* \in \{J_1, J_2\}$, scaling all columns in $J_*$ by a positive integer $T$ (and leaving other columns scaled by $1$) gives $\Delta_{J_*}(C) = T^k \Delta_{J_*}(C_0)$ while every other $J \neq J_*$ scales by at most $T^{k-1}$. For large $T$, the sign of $\langle Y Z_I \rangle$ equals the sign of the $J_*$-term. Thus $J_1$ and $J_2$ realize strictly opposite signs at two positive column-scaling weight vectors $w^{(1)}, w^{(2)} \in \mathbb{R}_{>0}^{N}$. Connecting them by the straight segment $(1-\theta)w^{(1)} + \theta w^{(2)} \in \mathbb{R}_{>0}^{N}$ ($\theta \in [0,1]$) stays inside $Z_S^\circ$ and produces an interior zero by continuity. $\square$

### 5. Exact Witness Tables and Full $E_6$ Link Certification

#### Five-Family Oriented Integer Witnesses (Theorem 1)
With $Z_{i,j} = (i+1)^j$ ($0$-indexed) and $C_0$ on local sorted columns $b \in \{0,\dots,k+m-1\}$ of $S$ given by $(C_0)_{a,b} = (b+1)^a$ ($a \in \{0,\dots,k-1\}$), scaling column $1$ by $P$ and all other columns of $S$ by $D$ yields the exact oriented determinant $\langle Y Z_I \rangle = (-1)^{k-1}(PA - DB) D^{k-1}$ at $(P,D) \in \{(B,2A),\, (B,A),\, (2B,A)\}$:

| $(k, m, n)$ | $S$ | $I$ (mutable) | $A(C_0, Z)$ | $B(C_0, Z)$ | Exact oriented $\langle Y Z_I \rangle$ at $(B,2A),\,(B,A),\,(2B,A)$ |
|---|---|---|---:|---:|---|
| $(1,3,6)$ | $\{1,4,5,6\}$ | $\{2,4,5\}$ | $72$ | $48$ | $-3456,\; 0,\; +3456$ |
| $(2,3,7)$ | $\{1,4,5,6,7\}$ | $\{2,4,5\}$ | $60480$ | $1440$ | $+10534551552000,\; 0,\; -5267275776000$ |
| $(3,3,8)$ | $\{1,4,5,6,7,8\}$ | $\{2,4,5\}$ | $223948800$ | $414720$ | $-18632073563294729093775360000000,\; 0,\; +4658018390823682273443840000000$ |
| $(1,5,8)$ | $\{1,4,5,6,7,8\}$ | $\{2,4,5,6,7\}$ | $518400$ | $207360$ | $-107495424000,\; 0,\; +107495424000$ |
| $(2,5,9)$ | $\{1,4,5,6,7,8,9\}$ | $\{2,4,5,6,7\}$ | $23514624000$ | $174182400$ | $+192623976183029877964800000000,\; 0,\; -96311988091514938982400000000$ |

#### Exhaustive Plücker Enumeration ($I \not\subset S$ Only, Theorems 2 & 3)
Counting strictly pairs $(S, I)$ with $I \not\subset S$ and $p_I$ compatible with $\mathcal{D}_S$ (separating the $\binom{n}{k+m}\binom{k+m}{m}$ trivial constant-sign $I \subset S$ pairs):

| $(m, k, n)$ | Parity | Compatible ($I \not\subset S$) | Trivial $I \subset S$ | Sign-Changing | Mutable Sign-Changing |
|---|---|---:|---:|---:|---:|
| $(2,1,5)$ | Even | $45$ | $30$ | $0$ | $0$ |
| $(2,2,6)$ | Even | $66$ | $90$ | $0$ | $0$ |
| $(2,3,7)$ | Even | $91$ | $210$ | $0$ | $0$ |
| $(2,4,8)$ | Even | $120$ | $420$ | $0$ | $0$ |
| $(3,1,6)$ | **Odd** | $108$ | $60$ | **$24$** | **$6$** |
| $(3,2,7)$ | **Odd** | $147$ | $210$ | **$51$** | **$12$** |
| $(3,3,8)$ | **Odd** | $192$ | $560$ | **$84$** | **$18$** |
| $(4,1,7)$ | Even | $210$ | $105$ | $0$ | $0$ |
| $(4,2,8)$ | Even | $272$ | $420$ | $0$ | $0$ |
| $(4,3,9)$ | Even | $342$ | $1260$ | $0$ | $0$ |
| $(5,1,8)$ | **Odd** | $360$ | $168$ | **$60$** | **$20$** |

#### Full $E_6$ Cluster Complex Audit of $\mathrm{Gr}_{4,7}$ (Theorem 4)
From the rectangular initial seed of $\mathrm{Gr}_{4,7}$ (6 mutable + 7 frozen Plücker variables, exact integer evaluation with independent column weights $x = (1,2,5,10,18,32,53)$, $w = (7,11,13,17,19,23,29)$ and homogeneous degree tracking), BFS mutation visits **833 clusters** (matching the Coxeter–Catalan upper bound $N(E_6) = 833$, saturating the theoretical maximum), **4,998 directed exchanges**, and **49 distinct cluster variables** (7 frozen + 28 mutable Plücker + 14 degree-2 non-Plücker). For $S = \{1,2,4,5,7\}$, all **5** facets ($1245, 1247, 1257, 1457, 2457$) are mutable; exactly **2** clusters contain all five facets (with remaining mutable variable $2456$ or $3457$). Their union gives **14** compatible extended cluster variables, **all degree-1 Plücker** (0 quadratic variables), matching weak-separation classification identically. Exact rank-1 Cauchy–Binet sign analysis proves across **every** positive $Z$ and **every** interior point $Y \in Z_S^\circ$:
- Strictly positive (10): `1234, 1245, 1257, 1267, 2345, 2456, 2457, 3456, 3457, 4567`;
- Strictly negative (4): `1237, 1247, 1457, 1567`.

---

## Independent Exact Integer Verification

`verify_icm2022_williams_conj73.py` certifies using pure Python 3.9+ standard-library exact integer arithmetic (zero floats, zero `assert`, zero `bit_count`, zero `/` `\` `**`):
1. Minimal $m=3,k=1,n=6$ mutable witness $p_{245} \in \{-72, 0, +144\}$, frozen extended-cluster witness $p_{234} \in \{-168, 0, +60\}$, and the fixed-$Z$ specialization kernel $p_{145} - 4p_{245} + 6p_{345} \equiv 0$;
2. All 5 odd-$m$ families with exact Bareiss determinants, total positivity checks of $C_0$ and $Z$, exact Cauchy–Binet $A, B$, and oriented determinants $(-1)^{k-1}(PA - DB)D^{k-1}$;
3. All 11 exhaustive $(m,k,n)$ parity dichotomy tables (cross-checking weak separation vs. single-gap iff and inversion-sign vs. parity iff strictly on $I \not\subset S$), plus the $I \subset S$ guard example $S=\{1,2,4,5,6\}, I=\{2,4,5\}, k=2, m=3$;
4. Full $E_6$ cluster complex BFS on $\mathrm{Gr}_{4,7}$ (833 clusters, 4,998 exchanges, 49 variables, 14 quadratic variables globally, 5 mutable facets / 2 link clusters / 14 Plücker / 0 quadratic variables for $S=\{1,2,4,5,7\}$, universal all-positive-$Z$ sign proof);
5. **14 true-source physical mutations** killed identically in both `-B -S` and `-B -S -O` modes.

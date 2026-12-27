# Complete Classification of Connected Tricyclic Graphs with Exactly Three Distinct Distance Eigenvalues (Resolution of Problem 5.1 in Hayat and Murad ul Islam Khan, arXiv:2612.32925v1)

> **Priority & Independent Prior Resolutions Notice**: Following independent post-commit audit, we acknowledge two earlier independent public resolutions of Hayat–Khan Problem 5.1 (`arXiv:2612.32925v1`) predating this directory's initial commit (`747140a`, `2026-12-25T16:59:48Z`):
> 1. **Pranav Bijwe**, *Hayat–Khan Problem 5.1: Tricyclic Graphs with Three Distance Eigenvalues*, `https://github.com/pranavbijwe/hayat-khan-tricyclic-distance-eigenvalues` (commit `011cd942a2b1590a7bb2c76069779c558c0385d2`, `2026-12-24T14:29:31Z`, 26h 30m earlier; $D \le 8, n \le 35$, `4,037,797`-graph C++17 census + 38 Lean 4.37.1 algebraic theorems);
> 2. **Henry Chan Jung**, *Connected Tricyclic Graphs with Exactly Three Distinct Distance Eigenvalues*, Zenodo v1.0.0 `10.5281/zenodo.25622521` (`2026-12-25T06:46:35Z`, 10h 13m earlier; v1.0.1 `10.5281/zenodo.25652039` on `2026-12-26T08:51:05Z`; degree-2 path second-difference bound $n \le 48$ + `153,703`-graph C/Python census + 12 Lean 4.35 lemmas).
> This directory is retained strictly as an independent alternative verification route (5-point fourth-difference clean-index obstruction, explicit analytic cut-cycle elimination, and `2,464,546`-graph unfiltered `nauty geng` $n \le 14$ + 10-family marked-core census) without any claim of priority.

## 1. Target Problem, Primary-Source Conventions, and Prior-Art Boundaries

- **Source Preprint**: Sakander Hayat and Murad ul Islam Khan, *Graphs with three distinct distance eigenvalues: two classifications and an infinite family*, `arXiv:2612.32925v1`, submitted 20 December 2026 (Section 5, Problem 5.1, printed p. 14).
- **Target Problem (Problem 5.1, p. 14)**:
  > *"Determine the connected tricyclic graphs with exactly three distinct distance eigenvalues."*
- **Conventions (pp. 1-2)**: Graphs are finite, simple, and connected. The cyclomatic number is $e - n + 1$; thus a connected tricyclic graph satisfies $e = n + 2$. A connected graph has two distinct distance eigenvalues if and only if it is complete of order $n \ge 2$; among tricyclic graphs, $n(n-1)/2 = n + 2$ yields uniquely $K_4$.
- **Prior-Art Boundaries**:
  - Known results from `arXiv:2612.32925v1`: Theorem 1.1 classifies connected unicyclic graphs with exactly three distinct distance eigenvalues ($C_4, C_5$); Theorem 1.2 classifies connected bicyclic graphs ($K_{2,3}$); Lemmas 2.1, 2.2, 3.2, Cor. 3.3, and Lemmas 3.4, 3.5, 3.6 establish the rank-one quadratic identity $Q = D^2 - \sigma D + p I = \alpha \alpha^T$ ($\alpha > 0$, $\sigma = \mu + \nu$, $p = \mu\nu$), the minimum-eigenvalue bound $\nu \le -2$ for non-complete graphs, the at-most-one-pendant-leaf bound, the degree-$\ge 3$ support constraint for a unique leaf, the cycle distance spectrum, and the exclusion of a unicyclic end-block lacking the unique leaf on its non-cut vertices. None of these background tools are claimed as novel here.
  - The distance spectrum of $K_{2,4}$ itself—namely $\{-2^{(4)}, 4 - 2\sqrt{3}, 4 + 2\sqrt{3}\}$—is classical (Stevanović and Indulal, *Appl. Math. Lett.* **22** (2009), Cor. 3, DOI `10.1016/j.aml.2008.11.007`; S. Hayat, Asad Khan, and M. J. F. Alenazi, *Axioms* **13**(8) (2024), 494, doi:10.3390/axioms13080494). What is proved here is the **complete classification** excluding every other connected simple tricyclic graph.

**Main Theorem.** *A connected simple tricyclic graph $G$ has exactly three distinct distance eigenvalues if and only if $G \cong K_{2,4}$. Equivalently, a connected simple tricyclic graph has at most three distinct distance eigenvalues if and only if $G \in \{K_4, K_{2,4}\}$.*

---

## 2. Theorem A (Arbitrary Finite Detour Obstruction on Bare Paths)

Let $G$ have distance matrix $D$ with exactly three distinct eigenvalues $\rho > \mu > \nu$, and set $Q := D^2 - \sigma D + p I = \alpha \alpha^T$ with $\sigma := \mu + \nu$, $p := \mu\nu$, and strictly positive Perron vector $\alpha > 0$ (`arXiv:2612.32925v1`, Lemma 2.1). Suppose $P = (x_0, x_1, \dots, x_L)$ is a bare path of length $L$ between distinct endpoints $a = x_0$ and $b = x_L$ whose internal vertices $x_1, \dots, x_{L-1}$ are distinct and all have degree $2$ in $G$ (**allowing $ab$ itself to be an edge of $G$**; $P$ need not be induced). Assume the detour distance $d_* := d_{G - P^\circ}(a, b)$ is **finite**, and write $G_0 := L + d_*$.

**Theorem A.** *If $L - d_* \ge 4$ and $G_0 = L + d_* \ge 9$, then $G$ cannot have at most three distinct distance eigenvalues. (In particular, for $d_* = 1, 2, 3$ the earliest lengths excluded by this criterion are $L = 8, 7, 7$, and for all $d_* \ge 3$ the criterion applies for $L \ge d_* + 4$; this does not assert realizability below those thresholds.)*

**Proof.** Consider $h := e_{x_0} - 2 e_{x_1} + e_{x_2}$. Since every vertex $u \notin P^\circ$ reaches internal vertices of $P$ only via $a$ or $b$, $d(u, x_k) = \min(d(u, a) + k,\; d(u, b) + L - k)$. By the triangle inequality $|d(u, b) - d(u, a)| \le d_*$. Because $L - d_* \ge 4$, for $k \in \{0, 1, 2\}$ we have $k \le d(u, b) - d(u, a) + L - k$ (with at most a tie at $k = 2$ when $d(u, a) - d(u, b) = d_*$ and $L - d_* = 4$), so $d(u, x_k) = d(u, a) + k$ is affine on $k \in \{0, 1, 2\}$. Thus $(D h)_u = 0$ for all $u \notin P^\circ$.

On $P$ itself, $d(x_k, x_m) = \min(|k - m|,\; G_0 - |k - m|)$ (which remains valid even when $ab \in E(G)$, i.e. $d_* = 1$). Let $q := \lfloor G_0 / 2 \rfloor$.
- **Even $G_0 = 2 q \ge 10$**: Since $L - d_* \ge 4$, $L - q = (L - d_*)/2 \ge 2$, so $q + 1 \le L - 1$. Direct evaluation gives $D h = 2 e_{x_1} - 2 e_{x_{q+1}}$. Vertices $x_3$ and $x_q$ are distinct and lie outside the supports of $h$ and $D h$, while
  $$(D^2 h)_{x_3} = 2 d(x_3, x_1) - 2 d(x_3, x_{q+1}) = 4 - 2(q - 2) = 8 - 2 q < 0,$$
  $$(D^2 h)_{x_q} = 2 d(x_q, x_1) - 2 d(x_q, x_{q+1}) = 2(q - 1) - 2 = 2 q - 4 > 0.$$
- **Odd $G_0 = 2 q + 1 \ge 9$**: Here $L - d_*$ is odd and $\ge 4$, hence $L - d_* \ge 5$, so $L - q = (L - d_* + 1)/2 \ge 3$ and $q + 2 \le L - 1$. Direct evaluation gives $D h = 2 e_{x_1} - e_{x_{q+1}} - e_{x_{q+2}}$. At $x_3$ and $x_q$ (distinct and outside the supports of $h, D h$),
  $$(D^2 h)_{x_3} = 4 - (q - 2) - (q - 1) = 7 - 2 q < 0,$$
  $$(D^2 h)_{x_q} = 2(q - 1) - 1 - 2 = 2 q - 5 > 0.$$

In both cases $(Q h)_{x_3} = (D^2 h)_{x_3} < 0$ and $(Q h)_{x_q} = (D^2 h)_{x_q} > 0$, contradicting $(Q h)_v = (\alpha^T h)\alpha_v$ with $\alpha > 0$. Complete graphs ($2$ eigenvalues) contain no bare paths of length $\ge 7$. $\square$

---

## 3. Marked-Edge Clean-Index Lemma (Theorem B)

Suppose $G$ consists of a loopless subdivided multigraph core $M$ together with at most one pendant leaf $z$ attached to a vertex of $M$ (no other pendant trees are present). Let the **marked vertex set** $V_{\mathrm{mark}} \subseteq V(M)$ contain every vertex of degree $\ge 3$ in $M$ **and** the support vertex of any pendant leaf $z$ (mandatory: omitting a leaf's support vertex from $V_{\mathrm{mark}}$ breaks step 1 below). Let $P = (x_0, \dots, x_L)$ be a full subdivided marked edge of $M$ with endpoints $a = x_0, b = x_L$, true graph distance $d := d_G(a, b)$, length $L \ge 7$, and excess $s := L - d \le 3$. For each $u \in V_{\mathrm{mark}}$, set $r(u) := d_G(u, b) - d_G(u, a)$. Call an index $j \in \{2, \dots, L - 2\}$ **clean** if
$$|2 j - L - r(u)| \ge 5 \qquad \text{for every } u \in V_{\mathrm{mark}} \setminus E_0,$$
where $E_0 = \{a, b\}$ if $d = L$ (isometric marked edge), and $E_0 = \emptyset$ if $d < L$.

**Theorem B (Marked-Edge Clean-Index Obstruction).** *If $G$ has three distinct distance eigenvalues, then no marked edge $P$ with $L \ge 7$ and $L - d \le 3$ admits a clean index $j \in \{2, \dots, L - 2\}$.*

**Proof.** Suppose $j$ is clean and set $w := e_{x_{j-2}} - 4 e_{x_{j-1}} + 6 e_{x_j} - 4 e_{x_{j+1}} + e_{x_{j+2}}$.
1. **Action of $D w$ on $P$, marked vertices, and any pendant leaf**: If $d = L$, then $P$ is isometric and the endpoint kinks lie at the boundary points $0, L$ (the window $\{j-2, \dots, j+2\} \subseteq [0, L]$ stays affine even when touching $0$ or $L$). If $s = L - d \in \{1, 2, 3\}$, then $2 j, 2(L - j) \ge 4 > s$, so cleanliness at $u = a, b$ ($r(a) = d, r(b) = -d$) forces $2 j \ge s + 5$ and $2(L - j) \ge s + 5$, i.e., $\max(j, L - j) \le (L + d - 5)/2$; thus the $5$-point window stays strictly inside the wrap-around kink relative to every $x_m \in P$. Therefore on $P$, $(D w)_{x_k}$ equals $(2, -4, 2)$ supported strictly on $k \in \{j - 1, j, j + 1\}$. For every marked vertex $u \in V_{\mathrm{mark}}$, the break of $d(u, x_k)$ occurs at $k = (L + r(u))/2$, at distance $\ge 5/2$ from $j$ (or at a boundary point $0, L$ when $u \in \{a, b\}$ and $d = L$), so $k \mapsto d(u, x_k)$ is affine on the window and $(D w)_u = 0$. If $G$ has a pendant leaf $z$ attached to a marked vertex $u \in V_{\mathrm{mark}}$, then $d(z, x_k) = d(u, x_k) + 1$ is likewise affine on the window, so $(D w)_z = 0$.
2. **Action of $D w$ on every other marked core edge $Y = (y_0 = c, \dots, y_M = e)$**: Set $C_k := d(x_k, c)$ and $E_k := d(x_k, e)$. On the $5$-point window, $C_k$ and $E_k$ each have constant slope $\in \{+1, -1\}$, and globally on $[0, L]$ each is the lower envelope of a slope-$+1$ and a slope-$-1$ line. For every $y_t \in Y$,
   $$d(x_k, y_t) = \min(C_k + t,\; E_k + M - t) = \frac{C_k + E_k + M}{2} - |t - q(k)|, \qquad q(k) := \frac{M + E_k - C_k}{2}.$$
   If $C_k$ and $E_k$ have the same slope on the window, then $q(k)$ is constant on the window and $(D w)_{y_t} = 0$ for all $t$. If they have opposite slopes, swap $c, e$ so $C_k$ increases ($+1$) and $E_k$ decreases ($-1$) on the window; then $E$'s unique kink lies at or before $j - 2$ and $C$'s lies at or after $j + 2$ (allowing boundary kinks), so $q(k)$ is nonincreasing on $[0, L]$ with $q(j + h) = q(j) - h$ for $|h| \le 2$. By the triangle inequality $|E_k - C_k| \le M$, we have $0 \le q(k) \le M$ globally, forcing $q_0 := q(j) \in [2, M - 2]$.
3. **Exact contribution of $Y$ to $(D^2 w)_{x_k}$**: For integer $t$, $b_t := (D w)_{y_t}$ is the central fourth difference of $-|t - q_0|$:
   - if $q_0 \in \mathbb{Z}$, $b$ is $(-2, 4, -2)$ on $\{q_0 - 1, q_0, q_0 + 1\} \subseteq [1, M - 1]$;
   - if $q_0 \in \mathbb{Z} + \frac{1}{2}$ (forcing $q_0 \in [5/2, M - 5/2]$), $b$ is $(-1, 1, 1, -1)$ on $\{q_0 - \frac{3}{2}, q_0 - \frac{1}{2}, q_0 + \frac{1}{2}, q_0 + \frac{3}{2}\} \subseteq [1, M - 1]$.
   In both cases the support lies strictly in the interior of $Y$ (never double-counting endpoints), with $\sum b_t = 0$ and $\sum t b_t = 0$. Hence its contribution to $(D^2 w)_{x_k}$ equals $-\sum_t b_t |t - q(k)|$. Whenever $|k - j| \ge 2$, monotonicity gives $|q(k) - q_0| \ge 2$, placing the entire support of $b$ on one affine side of $q(k)$ and yielding **exact contribution $0$**. Direct evaluation at $k \in \{j - 1, j, j + 1\}$ gives $(0, 4, 0)$ for $q_0 \in \mathbb{Z}$ and $(1, 2, 1)$ for $q_0 \in \mathbb{Z} + \frac{1}{2}$. In particular, $(D^2 w)_{x_{j-1}}$ receives a **nonnegative** ($\ge 0$) contribution from every other marked edge $Y$, and $(D^2 w)_{x_k}$ receives $0$ from every other marked edge whenever $|k - j| \ge 2$.
4. **Rank-one contradiction**: The main-path block $(2, -4, 2)$ on $\{j - 1, j, j + 1\}$ contributes $0$ to $(D^2 w)_{x_k}$ at $k = j - 2$, $k = j - 1$, and every $k \in [0, L]$ with $|k - j| \ge 3$. Since $L \ge 7$, at least one of $k_0 \in \{1, L - 1\}$ satisfies $|k_0 - j| \ge 3$. At $x_{k_0}$, $w_{x_{k_0}} = (D w)_{x_{k_0}} = (D^2 w)_{x_{k_0}} = 0$, so $(Q w)_{x_{k_0}} = 0$; since $Q w = (\alpha^T w)\alpha$ and $\alpha > 0$, this forces $Q w = 0$ identically. Evaluating $(Q w)_{x_{j-2}} = 0$ gives $0 - 0 + p \cdot 1 = 0$, so $p = \mu\nu = 0$. Since $G$ is non-complete, picking any nonadjacent pair $u, v \in V(G)$ yields Rayleigh quotient
   $$\frac{(e_u - e_v)^T D (e_u - e_v)}{\|e_u - e_v\|^2} = -d_G(u, v) \le -2,$$
   hence $\nu \le -2$ (cf. `arXiv:2612.32925v1`, Lemma 2.2). Therefore $\mu = 0$ and $\sigma = \mu + \nu = \nu \le -2$. Evaluating $(Q w)_{x_{j-1}} = 0$ now gives
   $$0 = (D^2 w)_{x_{j-1}} - \sigma (D w)_{x_{j-1}} + 0 \ge 0 - 2 \nu \ge 4 > 0,$$
   a contradiction. $\square$

---

## 4. Topological Reduction and Valid Vertex Bound $n \le 133$

Let $G$ be a connected simple tricyclic graph with exactly three distinct distance eigenvalues. By `arXiv:2612.32925v1` Lemma 3.2, Cor. 3.3, and Lemma 3.4, $G$ has at most one pendant leaf, and if a leaf $z$ exists its support vertex has degree $\ge 3$. Deleting the unique leaf (if present) leaves a connected tricyclic **2-core** $M$ with $\delta(M) \ge 2$.

### Case 1: $M$ has a cut-vertex (Cut-Cycle Branch)
The block-cut tree of $M$ has at least two leaf blocks. No leaf block can be a bridge (its non-cut vertex would have degree $1$ in $M$), so every leaf block has cyclomatic number $\ge 1$. Total cyclomatic number $3$ prevents two leaf blocks from both having cyclomatic number $\ge 2$, so $M$ has a unicyclic leaf block $C_g$ attached at a cut-vertex $v_0$ to a connected bicyclic remainder $R$ ($|V(R)| \ge 4$, $e(R) = |V(R)| + 1$). By `arXiv:2612.32925v1` Lemma 3.6, the unique leaf $z$ of $G$ must exist and be attached to a non-cut vertex $y_r$ of $C_g$ ($1 \le r \le \lfloor g / 2 \rfloor$, labeling $C_g = (y_0 = v_0, y_1, \dots, y_{g-1})$). This covers all bridge chains, shared cut-vertices, and multi-cycle attachments without omission.

### Case 2: $M$ is 2-connected (Four Multigraph Homeomorphism Cores)
Suppressing all degree-$2$ vertices of the 2-connected tricyclic graph $M$ yields a loopless multigraph (a loop would give a cut-vertex) whose degree excess $\sum_v (\deg(v) - 2)$ equals $2(e - n) = 4$. Partitioning $4$ into positive integers:
- `4` (one vertex) and `3 + 1` (degrees $5, 3$) are impossible without loops;
- `2 + 2` gives the 2-vertex 4-parallel-edge core **$\Theta_4$**;
- `2 + 1 + 1` (degrees $4, 3, 3$) uniquely gives edge multiplicities $(2, 2, 1)$ across the three vertex pairs, i.e. the 3-vertex 5-edge core **$V_3$**;
- `1 + 1 + 1 + 1` (four degree-$3$ vertices): no parallel edges gives **$K_4$**; a triple edge would saturate two vertices and disconnect the graph; a double edge $uv$ forces the remaining edges from $u, v$ to go to distinct vertices $x, y$ (else the fourth vertex cannot reach degree $3$), which must then be joined by a double edge $xy$, uniquely giving **$\mathrm{Dbl}$**.

### Marked-Edge Length Bounds and $n \le 133$
Suppose a marked 2-connected core has $q \in \{2, 3, 4, 5\}$ marked vertices (at most $4$ branch vertices plus at most $1$ internal leaf-support vertex). On any marked edge $P$ of length $L$:
- If $L \ge 8$, Theorem A forces $L - d \le 3$ (isometric $d = L$ has $L - d = 0$; any shorter detour has $L + d \ge 9$).
- There are $L - 3$ internal candidates $j \in \{2, \dots, L - 2\}$. Each non-endpoint marked vertex blocks at most $5$ indices $j$; if $s = L - d \in \{1, 2, 3\}$, endpoints $a, b$ together block at most $4$ indices (at most $j \in \{2, 3, L - 3, L - 2\}$), whereas if $d = L$ endpoints are exempt.
- By Theorem B, $L - 3 \le 5(q - 2) + 4$ (and $\le 5(q - 2)$ when $d = L$), giving: $L \le 7$ ($q = 2$), $L \le 12$ ($q = 3$), $L \le 17$ ($q = 4$), and $L \le 22$ ($q = 5$, with **$L \le 18$** whenever $d = L$).

**Proposition 1 (Valid Vertex Bound $n \le 133$ for 2-Connected Cores).** *Every 2-connected tricyclic core $M$ (with or without a unique leaf) satisfying Theorems A and B has total graph order $n \le 133$.*

**Proof.** The largest case is a $4$-vertex, $6$-edge core ($K_4$ or $\mathrm{Dbl}$) with an internal leaf-support vertex splitting one edge into two, giving $q = 5$ marked vertices and $7$ marked edges of total length $T$, so $n = (T - 7) + 5 + 1 = T - 1$.
- If some non-isometric marked edge has a strictly shorter detour traversing at least two marked edges, two edges on that detour have sum $\le 21$ while the other $5$ edges have length $\le 22$, giving $T \le 21 + 5 \cdot 22 = 131$ ($n \le 130$).
- Otherwise every non-isometric marked edge has a strictly shorter **single parallel edge**. Subdividing one edge of $K_4$ or $\mathrm{Dbl}$ creates no triple edges and leaves at most two pairs of parallel edges, so at most $2$ of the $7$ marked edges are non-isometric while at least $5$ are isometric ($\le 18$). Hence $T \le 2 \cdot 22 + 5 \cdot 18 = 134$ and **$n \le 133$**. *(Note: this bound is safe rather than sharp—indeed in the second branch the shorter parallel partner is isometric $\le 18$, so Theorem A further bounds the longer partner by $21$, giving $T \le 132$ and $n \le 131$; the finite exhaustion in Section 6 safely covers the full domain $T \le 134$.)*
All cores with $q \le 4$ satisfy $n \le 101$. $\square$

---

## 5. Complete Elimination of All Cut-Cycle Tricyclic Graphs

Let $G$ be in Case 1: unicyclic leaf block $C_g = (y_0 = v_0, y_1, \dots, y_{g-1})$, unique leaf $z$ attached to $y_r$ ($1 \le r \le \lfloor g / 2 \rfloor$), and connected bicyclic remainder $R$ attached at $v_0$. Write $\delta_k := \min(k, g - k)$ (indices mod $g$), $S := \sum_{k=0}^{g-1} \delta_k = \lfloor g^2 / 4 \rfloor$, and $m := \lfloor g / 2 \rfloor$. Let $C := C_g \cup \{z\}$, $A := D(C)$, $\ell := (\delta_0, \dots, \delta_{g-1}, r + 1)^T$, and let $U$ be the $2 \times (g + 1)$ matrix with rows $\mathbf{1}^T$ and $\ell^T$. Denote coordinate basis vectors on $C$ by $e_k := e_{y_k}$ ($0 \le k \le g - 1$) and $e_z$, always extended by $0$ on $R \setminus \{v_0\}$.

### 5.1 Antipodal Leaf ($g$ even, $r = g / 2$)
Extend the cycle sine mode $v(y_k) = \sin(2\pi k / g)$ by $0$ outside $C_g$ (on $R \setminus \{v_0\}$ and $z$; note $v(y_0) = v(y_{g/2}) = 0$). Then $v$ is an eigenvector of $D(G)$ with eigenvalue $\lambda = -\csc^2(\pi / g) \le -2 < 1 - \sqrt{3} \le \mu$, forcing $\lambda = \nu$. Extending the matching cycle cosine mode $\cos(2\pi k / g)$ by $0$ **outside $C_g$** (leaving coordinate $1$ at $y_0 = v_0$) yields a vector whose Rayleigh quotient equals $\nu$, yet its $D(G)$-image on every $x \in R \setminus \{v_0\}$ equals $\lambda \cos 0 = \lambda \neq 0$, impossible for an eigenvector of the minimum eigenvalue $\nu$.

### 5.2 Non-Antipodal Leaf ($1 \le r < g / 2$) with Remainder Eccentricity $\max_{x \in R} d(x, v_0) \ge 2$
Define two explicit vectors supported on $C_g \cup \{z\}$ (zero on $R \setminus \{v_0\}$):
$$h_0 := e_z - e_r + e_0 - e_1, \qquad h_1 := e_{g-1} - e_1$$
(when $r = 1$, overlapping terms in $h_0$ add, giving $(h_0)_{y_0} = 1, (h_0)_{y_1} = -2, (h_0)_z = 1$). Directly checking moments:
- $\mathbf{1}^T h_0 = 1 - 1 + 1 - 1 = 0$, $\ell^T h_0 = (r + 1) - r + 0 - 1 = 0$;
- $\mathbf{1}^T h_1 = 1 - 1 = 0$, $\ell^T h_1 = \delta_{g-1} - \delta_1 = 1 - 1 = 0$.
Thus $U h_0 = U h_1 = 0$, and $h_0, h_1$ are linearly independent because only $h_0$ has nonzero $z$-coordinate. Computing $A h_0$ and $A h_1$ directly on $C$:
- For $h_0$: $(A h_0)_{y_k} = (\delta_{k-r} + 1) - \delta_{k-r} + \delta_k - \delta_{k-1} = 1 + \delta_k - \delta_{k-1}$ and $(A h_0)_z = 0 - 1 + (r + 1) - r = 0$. Summing over $k$ yields $A_0 := \mathbf{1}^T A h_0 = g$, while
  $$B_0 := \ell^T A h_0 = \sum_{k=0}^{g-1} \delta_k(1 + \delta_k - \delta_{k-1}) = S + \frac{1}{2}\sum_{k=0}^{g-1}(\delta_k - \delta_{k-1})^2 = S + m.$$
- For $h_1$: the cycle coordinates of $A h_1$ are antisymmetric under $k \mapsto -k \pmod g$, so both their sum and their $\delta$-weighted sum vanish; at the leaf $z$, $(A h_1)_z = (\delta_{r+1} + 1) - (\delta_{r-1} + 1) = c$, where
  $$c := \delta_{r+1} - \delta_{r-1} = \min(r + 1,\; g - r - 1) - (r - 1) > 0$$
  (specifically $c = 1$ if $g = 2m + 1$ and $r = m$, and $c = 2$ for every other non-antipodal pair $1 \le r < g / 2$). Hence $A_1 := \mathbf{1}^T A h_1 = c$ and $B_1 := \ell^T A h_1 = (r + 1) c$.

For every $x \in R \setminus \{v_0\}$, the distance row from $x$ to $C$ is $d(x, v_0)\mathbf{1}^T + \ell^T$. Hence $(D h_i)_x = 0$ on $R \setminus \{v_0\}$, while
$$(Q h_i)_x = (D^2 h_i)_x = d(x, v_0) A_i + B_i \qquad (i = 0, 1).$$
Since $\max_{x \in R} d(x, v_0) \ge 2$, a shortest path from $v_0$ in $R$ supplies two vertices $x_1, x_2 \in R \setminus \{v_0\}$ at distances $1$ and $2$ from $v_0$. Because the multiplier matrix $\left(\begin{smallmatrix} 1 & 1 \\ 2 & 1 \end{smallmatrix}\right)$ is invertible and $\operatorname{rank}(Q [h_0\;\; h_1]) \le \operatorname{rank}(Q) = 1$, we must have $A_0 B_1 - A_1 B_0 = 0$, i.e., $c \bigl(g(r + 1) - (S + m)\bigr) = 0$. Since $c > 0$, this forces $g(r + 1) = S + m$:
- For odd $g = 2m + 1$, $S + m = m^2 + 2m$ satisfies $4(m^2 + 2m) = (2m + 1)(2m + 3) - 3 \equiv -3 \pmod g$, leaving only $g = 3, r = 1$, where $g(r + 1) = 6 \neq 3 = S + m$, contradiction.
- For even $g = 2m$, $S + m = m^2 + m$, so $2m(r + 1) = m(m + 1) \implies m = 2r + 1$, forcing the **resonance line $g = 4 r + 2$**.

### 5.3 Complete Elimination of the Resonance Line $g = 4 r + 2$ ($\max_{x \in R} d(x, v_0) \ge 2$)
Take the long bare arc of $C_g$ from $v_0$ to $y_r$ of length $L = g - r = 3 r + 2$ with detour $d_* = r$. Whenever $r \ge 2$, we have $L - d_* = 2 r + 2 \ge 6 \ge 4$ and $L + d_* = g = 4 r + 2 \ge 10 \ge 9$, excluded immediately by **Theorem A**.
Only **$g = 6, r = 1$** remains. Indexing $(y_0, y_1, y_2, y_3, y_4, y_5, z)$, let $H := [h\;\; h']$ with
$$h := (1, -2, 1, 0, 0, 0, 0)^T, \qquad h' := (0, -1, 0, 0, 0, 1, 0)^T.$$
Direct integer arithmetic gives $U H = 0$ (so $(D H)_x = 0$ for all $x \in R \setminus \{v_0\}$), whereas
$$U A H = \begin{pmatrix} 2 & 2 \\ 2 & 4 \end{pmatrix}, \qquad \det(U A H) = 4 \neq 0.$$
Evaluating $Q H = D^2 H$ on two rows $x_1, x_2 \in R \setminus \{v_0\}$ at distances $1$ and $2$ from $v_0$ gives $\left(\begin{smallmatrix} 1 & 1 \\ 2 & 1 \end{smallmatrix}\right)(U A H)$ of determinant $-4 \neq 0$, so $\operatorname{rank}(Q) \ge \operatorname{rank}(Q H) \ge 2$, contradicting $\operatorname{rank}(Q) = 1$ for **every** bicyclic remainder $R$ with $\max_{x \in R} d(x, v_0) \ge 2$.

### 5.4 Complete Elimination of Unit-Eccentricity Remainders ($\max_{x \in R} d(x, v_0) = 1$)
**Lemma 2 (Universal Cut-Cycle Length Cap).** *For any cut-cycle tricyclic graph (arbitrary remainder $R$) with three distinct distance eigenvalues, the leaf cycle length satisfies $g \le 7$ if $g$ is odd and $g \le 10$ if $g$ is even.*

*Proof.* Let $A = D(C_g)$, let $W$ be the distance block from $C_g$ to $V(G) \setminus V(C_g)$, and let $P$ be orthogonal projection onto $\mathbf{1}^\perp \subset \mathbb{R}^g$. Restricting $Q = (D - \mu I)(D - \nu I) = \alpha \alpha^T$ to $C_g$ gives $(A - \mu I)(A - \nu I) = a a^T - W W^T$. Every column of $W$ for $R \setminus \{v_0\}$ equals $\delta_0 + \text{const}\cdot\mathbf{1}$, and the leaf column equals $\delta_r + \text{const}\cdot\mathbf{1}$, so $\operatorname{rank}(P W) \le 2$. Since $A$ commutes with $P$, the restriction of $(A - \mu I)(A - \nu I)$ to $\mathbf{1}^\perp$ has rank at most $1 + 2 = 3$. By the explicit distance spectrum of $C_g$ (`arXiv:2612.32925v1`, Lemma 3.5):
- For odd $g \ge 9$, frequencies $f = 1, \dots, (g - 1)/2$ give distinct double eigenvalues ($-1/[2(1-\cos(\pi f/g))] < -1/2$ for odd $f$, $-1/[2(1+\cos(\pi f/g))] > -1/2$ for even $f$, strictly monotone on each parity), yielding at least $4$ distinct double eigenvalues; cancelling at most two ($\mu, \nu$) leaves rank $\ge 4$, contradiction.
- For even $g \ge 12$, odd frequencies $f = 1, 3, 5 < g / 2$ give three distinct double eigenvalues all $\le -1 < 1 - \sqrt{3} \le \mu$, so at most one pair can equal $\nu$ and rank is $\ge 4$, contradiction. $\square$

When the root eccentricity in $R$ satisfies $\max_{x \in R} d(x, v_0) = 1$, $v_0$ is adjacent to every other vertex of $R$. Since $R$ is bicyclic ($e(R) = |V(R)| + 1$) and $\delta(M) \ge 2$, $R - v_0$ has exactly $2$ edges and no isolated vertices, so $R - v_0 \in \{P_3, 2 K_2\}$. Across both remainders and all $3 \le g \le 10$, $1 \le r \le \lfloor g / 2 \rfloor$, there are `48` explicit graphs (`24` per remainder; omitting $g = 9$ removes `4` per remainder, leaving **`40`** graphs under the Lemma 2 cap). Exact integer Faddeev-LeVerrier characteristic polynomials and square-free degrees over $\mathbb{Q}[x]$ certify that **all `48`** graphs have between `7` and `13` distinct distance eigenvalues (in particular $\ge 4$). Hence **no** cut-cycle tricyclic graph has at most $3$ distinct distance eigenvalues.

---

## 6. Exact Finite Exhaustion of All 2-Connected Tricyclic Cores

The finite 2-connected domain bounded by Proposition 1 ($T \le 134$) is closed by exact integer arithmetic (zero floating point):

### 6.1 Exact Spectral Rejection and Certification Criterion
1. **Unconditional 4-root rejection**: If for some vector $v$ the four Krylov columns $v, D v, D^2 v, D^3 v$ are linearly independent (for example, verified via full rank modulo the prime $p = 65521$, which is a rigorous sufficient condition for linear independence over $\mathbb{Q}$), then the minimal polynomial of the real symmetric matrix $D$ has degree $\ge 4$, proving unconditionally that $G$ has $\ge 4$ distinct distance eigenvalues. (For $n \le 133$, exact $3 \times 3$ integer minors also satisfy $|\det| < 6 \cdot 160^9 < 2^{127}$.)
2. **Exact certification of survivors**: A modular rank drop is **never** used as an acceptance criterion. Every matrix not rejected by the Krylov filter is evaluated via exact integer Faddeev-LeVerrier characteristic polynomial $\chi(x) \in \mathbb{Z}[x]$ (checked by Cayley-Hamilton) and exact $\mathbb{Q}[x]$-GCD square-free degree $\deg(\chi / \gcd(\chi, \chi'))$.
3. **Leaf-deletion 5-root filter for internal-leaf 4-vertex cores**: Adding a pendant leaf $z$ does not alter distances inside the bare core $M$, so restricting $Q = \alpha \alpha^T$ to $M$ gives $(D(M) - \mu I)(D(M) - \nu I) = x x^T - \eta \eta^T$ of rank $\le 2$; hence $D(M)$ has at most $4$ distinct eigenvalues. Therefore, if a 5-column Krylov block of $D(M)$ has full rank $5$ modulo $p = 65521$, it has full rank $5$ over $\mathbb{Q}$, proving unconditionally that **no** leaf attachment on $M$ can yield $3$ distinct distance eigenvalues. Every core with mod-$65521$ rank $< 5$ is explicitly expanded with its pendant leaf and tested by exact 4-root / square-free degree certification.

### 6.2 Complete Coverage Across All Cores and Leaf Placements
All ten rows below and the unfiltered $n \le 14$ enumeration are reproducibly generated by the standalone C++17 engine `tricyclic_exhaustive.cpp` (compiled with `g++ -O3 -std=c++17`) together with `nauty geng 2.9.3`:
1. **Unfiltered order-complete enumeration ($4 \le n \le 14$)**: Generating all connected simple tricyclic graphs ($e = n + 2$) via official `nauty geng 2.9.3` yields exactly **2,464,546** non-isomorphic graphs (`1, 4, 22, 107, 486, 2075, 8548, 33851, 130365, 489387, 1799700` for $n = 4, \dots, 14$), among which **only $K_4$ (2 roots, $\chi(x) = (x - 3)(x + 1)^3$) and $K_{2,4}$ (3 roots, $\chi(x) = (x + 2)^4(x^2 - 8x + 4)$)** have at most $3$ distinct distance eigenvalues.
2. **Full-length marked-core enumeration (all 2-connected cores except 4-vertex internal-leaf)**:
   - $\Theta_4$ branch-leaf / leafless ($L \le 7$, $q = 2$): `182` canonical tuples $\to$ `146` pass A $\to$ `142` pass A+B (`426` spectral trials); unique 3-root hit: **$K_{2,4}$** (lengths `(2, 2, 2, 2)`, leafless). *(For $\Theta_4$ with $L \le 4$: `25` bare cores, `114` non-isomorphic 0/1-leaf graphs, `255` raw vertex-placement trials.)*
   - $\Theta_4$ internal-leaf ($L \le 12$, $q = 3$, testing leafless baseline + designated leaf): `27,456` $\to$ `7,326` $\to$ `2,263` (`4,526` trials); $K_{2,4}$ recurs only on the leafless baseline, zero new hits.
   - $V_3$ branch-leaf / leafless ($L \le 12$, $q = 3$): `36,036` $\to$ `9,763` $\to$ `3,016` (`12,064` trials); zero hits.
   - $V_3$ internal-leaf on a double edge ($L \le 17$, $q = 4$): `12,695,192` $\to$ `3,214,742` $\to$ `145,573` (`291,146` trials); zero hits.
   - $V_3$ internal-leaf on the single edge ($L \le 17$, $q = 4$): `3,339,820` $\to$ `569,000` $\to$ `37,884` (`75,768` trials); zero hits.
   - $\mathrm{Dbl}$ branch-leaf / leafless ($L \le 17$, $q = 4$): `1,779,084` $\to$ `305,250` $\to$ `22,113` (`110,565` trials); zero hits.
   - $K_4$ branch-leaf / leafless ($L \le 17$, $q = 4$): `1,037,221` $\to$ `455,418` $\to$ `19,903` (`99,515` trials); unique $\le 3$-root hit: **$K_4$** (2 roots).
3. **Remaining internal-leaf 4-vertex cores ($K_4$ and $\mathrm{Dbl}$, $q = 5$, $L \le 22$, $T \le 134$)**:
   Fixing one distinguished edge $u v$ to host the internal leaf-support vertex (one edge orbit for $K_4$; two edge orbits—double edge and single edge—for $\mathrm{Dbl}$), the five unsplit edges are enumerated modulo the stabilizer of the distinguished edge, and every split $(S, t)$ with $1 \le t, S - t \le 22$, $T \le 134$ is tested against Theorems A and B across all $7$ marked edges (independently cross-checked against a generic $5$-vertex Floyd + brute-force index scan across `330,088` deterministic test geometries with zero discrepancy):
   - $K_4$ distinguished edge (canonical edge order $(02, 03, 12, 13, 23; 01)$ splitting $01$): `1,296,394` 5-edge orbits $\to$ `432,881` base cores with $\ge 1$ valid split (`1,731,620` valid raw split positions) $\to$ with Krylov root at vertex `2`, `432,870` eliminated by exact rank-5 mod-65521 filter and all `25` leaf placements on the `11` remaining cores eliminated by exact 4-root test. *(Note: the intermediate remainder `11 / 25` depends on vertex labeling and Krylov root choice—choosing root `0`, `1`, or `3` under the same canonical labeling yields `4/4`, `6/7`, or `5/8`, respectively, all with zero survivors.)*
   - $\mathrm{Dbl}$ distinguished double edge: `1,402,632` 5-edge orbits $\to$ `291,733` base cores (`1,196,042` positions) $\to$ all `291,733` eliminated by exact rank-5 filter (`0` survivors).
   - $\mathrm{Dbl}$ distinguished single edge: `701,316` 5-edge orbits $\to$ `137,732` base cores (`495,600` positions) $\to$ all `137,732` eliminated by exact rank-5 filter (`0` survivors).

Combining Section 4 (topological reduction and $n \le 133$), Section 5 (complete elimination of all cut-cycle tricyclic graphs), and Section 6 (exact finite closure of all 2-connected tricyclic cores with $0$ or $1$ leaf), **$K_{2,4}$ is the unique connected simple tricyclic graph with exactly three distinct distance eigenvalues**. $\square$

---

## References

1. P. Bijwe, *Hayat–Khan Problem 5.1: Tricyclic Graphs with Three Distance Eigenvalues*, GitHub repository `https://github.com/pranavbijwe/hayat-khan-tricyclic-distance-eigenvalues` (commit `011cd942a2b1590a7bb2c76069779c558c0385d2`, 24 December 2026).
2. S. Hayat, Asad Khan, and M. J. F. Alenazi, *On Some Distance Spectral Characteristics of Trees*, Axioms **13**(8) (2024), 494, doi:10.3390/axioms13080494.
3. S. Hayat and Murad ul Islam Khan, *Graphs with three distinct distance eigenvalues: two classifications and an infinite family*, preprint (20 December 2026), `arXiv:2612.32925v1 [math.CO]`.
4. H. C. Jung, *Connected Tricyclic Graphs with Exactly Three Distinct Distance Eigenvalues*, Zenodo v1.0.0 (25 December 2026), doi:10.5281/zenodo.25622521; v1.0.1 (26 December 2026), doi:10.5281/zenodo.25652039.
5. J. H. Koolen, S. Hayat, and Q. Iqbal, *Hypercubes are determined by their distance spectra*, Linear Algebra Appl. **505** (2016), 97–108; Corrigendum, Linear Algebra Appl. **506** (2016), 628–629.
6. B. D. McKay and A. Piperno, *Practical graph isomorphism, II*, J. Symbolic Comput. **60** (2014), 94–112 (`nauty geng` 2.9.3).
7. D. Stevanović and G. Indulal, *The distance spectrum and energy of the compositions of regular graphs*, Appl. Math. Lett. **22**(7) (2009), 1136–1140, doi:10.1016/j.aml.2008.11.007.
8. Y. Zhang and H. Lin, *Graphs with few distinct distance eigenvalues*, Appl. Math. Comput. **445** (2023), 127848, `arXiv:2112.10375`.

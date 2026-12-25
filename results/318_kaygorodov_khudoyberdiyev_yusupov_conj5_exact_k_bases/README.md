# Complete Proof of Kaygorodov-Khudoyberdiyev-Yusupov Question 5 and Conjecture 5: Finite-Dimensional Algebras with Exactly $k$ Multiplicative Bases (`arXiv:2612.38449v1`, Question 5 & Conjecture 5)

## Target Problem & Exact Scope

**Ivan Kaygorodov, Abror Khudoyberdiyev, and Ramziddin Yusupov (`arXiv:2612.38449v1`, 2026-12-23, pp. 2, 4, 9, 34, Question 5 & Conjecture 5)**:
A basis $\mathcal{B} = \{v_1, \dots, v_n\}$ of an algebra $A$ over $\mathbb{C}$ (or a field $F$) is *multiplicative* if for every ordered pair $(i, j)$ there exist $\lambda_{ij} \in F$ (possibly zero) and an index $r(i, j)$ such that $v_i v_j = \lambda_{ij} v_{r(i, j)}$. Two multiplicative bases of the same algebra $A$ are equivalent if they consist of the same $1$-dimensional lines (i.e., up to permutation and nonzero scalar rescaling of basis vectors, NOT quotienting by $\operatorname{Aut}(A)$), and $N(A)$ denotes the number of equivalence classes. Question 5 and Conjecture 5 ask whether every positive integer $k \ge 1$ equals $N(A)$ for some finite-dimensional algebra $A$ (noting even $k = 5$ was previously unknown).

*(Exact scope & boundary: We prove Question 5 and Conjecture 5 **unconditionally for EVERY positive integer $k \ge 1$ over EVERY field $F$ of characteristic $0$** (in particular $\mathbb{C}$), constructing an explicit $(k + 5)$-dimensional algebra $A_k$ with $N(A_k) = k$ exactly. The same construction also works in positive characteristic $p > \binom{k + 5}{2}$; small positive characteristics $p \le k + 4$ are outside the scope of this construction.)*

## Complete Proof

Fix any integer $k \ge 1$ and any field $F$ with $\operatorname{char}(F) = 0$. Define the $(k + 5)$-dimensional $F$-algebra $A_k$ on the reference basis $B = \{h, e_1, \dots, e_k, e_0, e_*, z, w\}$ by declaring the following nonzero basis products (all other basis products are $0$):
$$h^2 = h, \quad h e_i = (i + 1) e_i \; (1 \le i \le k), \quad h e_0 = (k + 2) e_0, \quad h e_* = (k + 3) e_*, \quad h z = (k + 4) z,$$
$$e_i z = e_0 \; (1 \le i \le k), \qquad w z = -e_0 + e_*.$$

1. **At least $k$ inequivalent multiplicative bases ($N(A_k) \ge k$)**:
   For each $r \in \{1, \dots, k\}$, set $\mathcal{B}_r := \{h, e_1, \dots, e_k, e_0, e_*, z, w + e_r\}$. Its transition matrix from $B$ is unitriangular, so $\mathcal{B}_r$ is a basis. The only nonzero products involving $v_r := w + e_r$ are $h v_r = (r + 1) e_r$ and $v_r z = (-e_0 + e_*) + e_0 = e_*$, both scalar multiples of single basis elements; all other products stay monomial. Since the $k$ lines $F(w + e_r)$ are pairwise distinct, $N(A_k) \ge k$.

2. **Exact spectral rigidity of $L_u$ and zero-trace cycle obstruction**:
   Let $\mathcal{V}$ be ANY multiplicative basis of $A_k$. Because $\mathcal{V}$ spans $A_k$, some basis vector has nonzero $h$-coordinate; rescaling gives a representative $u = h + \sum_{i=1}^k \beta_i e_i + \gamma_0 e_0 + \gamma_* e_* + \gamma_z z + \delta w$ lying on a line of $\mathcal{V}$. In the reference basis $B$, left multiplication $L_u$ agrees with $L_h$ on every vector except $z$, where $L_u(z) = (k + 4) z + c_0 e_0 + c_* e_*$ ($c_0 = \sum \beta_i - \delta, c_* = \delta$). Hence $L_u$ is triangular with $k + 5$ distinct eigenvalues $\{0, 1, 2, \dots, k + 4\}$, each $1$-dimensional; in particular, the $\lambda = 1$ eigenspace is exactly $Fh$.
   In the multiplicative basis $\mathcal{V}$, every column of the matrix of $L_u$ has at most one nonzero entry. Directing each column to its unique nonzero row decomposes $\mathcal{V}$ into trees (contributing only eigenvalue $0$) and disjoint directed cycles of lengths $\ell \ge 1$, each giving a subblock with characteristic polynomial $X^\ell - \mu$ ($\mu \ne 0$). If any cycle had length $\ell \ge 2$, its trace would be $0$, contradicting the fact that its eigenvalues form a nonempty subset of $\{1, 2, \dots, k + 4\}$ whose sum in $\operatorname{char}(F) = 0$ is $\ge 1 + 2 = 3 \ne 0$. Hence every cycle has length $1$ (self-loop), forcing every nonzero eigenspace of $L_u$ — in particular **$Fh$** — to appear as a line of $\mathcal{V}$.

3. **Forced coordinate lines via $L_h$ and unique classification of the remaining line**:
   Since $Fh$ is a line of $\mathcal{V}$, reapplying the exact same zero-trace argument to $L_h$ forces ALL $k + 4$ nonzero eigenlines of $L_h$,
   $$Fh,\; Fe_1, \dots, Fe_k,\; Fe_0,\; Fe_*,\; Fz,$$
   to belong to $\mathcal{V}$. The remaining $(k + 5)$-th line of $\mathcal{V}$ must have nonzero $w$-coordinate, hence has a unique representative
   $$v_n = w + a h + \sum_{i=1}^k c_i e_i + b_0 e_0 + b_* e_* + b_z z.$$
   - Evaluating $h v_n = a h + \sum_{i=1}^k (i + 1) c_i e_i + (k + 2) b_0 e_0 + (k + 3) b_* e_* + (k + 4) b_z z$ shows that $h v_n$ has zero $w$-coordinate and must lie on one of the $k + 4$ forced lines (or be $0$); since $1, \dots, k + 4$ are nonzero, **at most one** of $\{a, c_1, \dots, c_k, b_0, b_*, b_z\}$ is nonzero.
   - Evaluating $v_n z = (\sum_{i=1}^k c_i - 1) e_0 + e_* + (k + 4) a z$ shows the $e_*$-coordinate is identically $1 \ne 0$ while the $w$-coordinate is $0$, forcing $v_n z$ to lie on $Fe_*$, hence $a = 0$ and $\sum_{i=1}^k c_i = 1$.
   Combining single-support with $\sum c_i = 1$ uniquely forces $v_n = w + e_r$ for some $r \in \{1, \dots, k\}$. Thus $\mathcal{V} = \mathcal{B}_r$ up to permutation and rescaling, proving $N(A_k) = k$. $\square$

## Independent Zero-Float Verification

`verify_kaygorodov_conj5_exact_k_bases.py` certifies with exact integer/rational arithmetic (zero floats) for $k = 1, \dots, 8$: full bilinear multiplication-table check for all $k$ bases $\mathcal{B}_1, \dots, \mathcal{B}_k$, exact triangularity and distinct spectrum $\{0, 1, \dots, k + 4\}$ of generic $L_u$ with nonzero subset sums for all subsets of size $\ge 2$, exhaustive symbolic single-support branch classification across ALL $k + 4$ coordinate lines $w + T \cdot b_j$ (including $T = 0$) proving the unique solution set is precisely $\{w + e_1, \dots, w + e_k\}$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

# Unconditional Line-Graph Signature Upper Bound $f(c) \le c - 3$ ($c \ge 6$) and Exact Extremal Values $f(6) = 3, f(7) = 4$ (Paone-Paone 2026, Conjecture 5.4)

## Target Problem & Exact Scope

**Andrea Paone and Marco Paone (*Line-Graph Signature Beyond the 2-Core*, Zenodo 21706797 v1.3, 2026-07-30, §5 Definition 5.1 & Conjecture 5.4)**:
For a finite simple connected graph $G$ with cyclomatic number $c = |E(G)| - |V(G)| + 1$, let $s(L(G)) = n_+(A(L(G))) - n_-(A(L(G)))$ be the adjacency signature of its line graph $L(G)$. Conjecture 5.4 asserts $f(c) := \max\{s(L(G)) : c(G) = c\} = \lfloor(c + 1)/2\rfloor$.

*(Exact scope & boundary: We prove unconditionally for **every** finite simple connected graph $G$ of cyclomatic number $c \ge 6$—with **no restriction** on vertex order, subdivision lengths, pendant trees, or loops/multi-edges in the compressed core—that $s(L(G)) \le c - 3$. Combined with Paone-Paone Theorem 5.3 lower bounds, this settles two new complete parameter branches: **$f(6) = 3$ and $f(7) = 4$** (together with the corresponding $c = 6, 7$ branches of Conjectures 6.1 and 6.2). Prior merged public results (`mxym/math` PR #143 for $c \le 5$, PR #146 for cacti/simple cores, PR #150 for $K_4$-minor-free graphs) are explicitly excluded and surpassed: e.g. subdividing an edge of $K_4$ with $r = 3, 4$ bridge-attached triangles has a $K_4$-minor, looped compressed core, and $c = 6, 7$. Conjecture 5.4 for general $c \ge 8$—where a two-unit deficit allows a negative eigenvalue or two constraints—remains open.)*

## Proof Outline (One-Unit Deficit Decomposition & Six-Arm Schur Table)

1. **Reduction to compressed branch core**:
   With $M = Q(G) - 2I$ and $J J^\top = Q(G)$, $J^\top J = A(L(G)) + 2I$, the zero-eigenvalue multiplicity difference is $m - n = c - 1$, giving $s(L(G)) = \operatorname{sig}(M) - c + 1$. Peeling pendant trees by 2-adic Schur elimination ($x = -1 + \sum(1 - g_i) \in 1 + 2\mathbb{Z}_{(2)}$, never zero; rank-1 perturbation raises signature by at most $2$ even on singular hosts), eliminating consecutive leaf-tagged degree-2 vertices via $2I + A(P_j) > 0$ (whose $1$ through $j$ leading principal minors are $2, 3, \dots, j+1$ from $D_0 = 1$, giving PSD remainder $\frac{j}{j+1}(1, e)^\top(1, e)$), and compressing signed odd/even chains onto the $b$-vertex core ($b \le N := 2c - 2$, $N - b = \sum(d_v - 3)$) yields $\operatorname{sig}(M) \le \operatorname{sig}(B|_U) - h = b - r - h - z - 2q$ (where $r = b - \dim U$ is constraint rank, $h$ the number of surviving branch-vertex tags, and $z, q$ the zero/negative indices of $B|_U$).
2. **One-unit deficit & complete six-arm table**:
   If $s(L(G)) \ge c - 2$ for $c \ge 6$, then $\operatorname{sig}(M) \ge N - 1$, forcing
   $$(N - b) + h + r + z + 2q \le 1.$$
   Hence $q = 0$ (positive semidefinite). Choose a center $x$ whose deletion leaves a **strictly positive definite** integer matrix on $3$-regular untagged vertices (loop-leaves of diagonal $\le 3$ and ordinary vertices of diagonal $1$). Any two adjacent ordinary vertices must have matrix entry $0$ (by $2 \times 2$ PD minors), forcing exactly two cancelling opposite-sign parallel edges; hence each ordinary vertex has at most one ordinary neighbor, and topological components of $H - x$ fall into **exactly 6 arm types** with port count $p$, vertex count $a$, and triple Schur cost lower bound $k = \min(3 v^\top A^{-1} v)$:
   $$(p, a, k) \in \{(1,1,1),\ (1,3,9),\ (2,2,0),\ (3,1,3),\ (1,3,3),\ (2,2,6)\},$$
   every row satisfying $a \le 3p$ and $a \le p + \frac{2}{3}k$. Raising every loop-leaf diagonal to $3$ preserves PD and monotonically decreases $v^\top A^{-1} v$. Summing over arms at a center of degree $d$, tag $h_x$, and $\ell$ loops gives $P = d - 2\ell$, $b = 1 + \sum a$, and $K \le 3(d - 2 + 2h_x + 2\ell)$ (strict if PD), immediately forcing:
   - $d = 4, h_x = 0$ (PD) $\implies b < 9$;
   - $d = 3, h_x = 1$ (PD) $\implies b < 10$;
   - $d = 3, h_x = 0$ (PSD, $B - x > 0$) $\implies b \le 6$.
3. **Exhaustion of all five deficit patterns**:
   - **A ($N - b = 1$)**: one degree-4 center, $r = 0$, $B > 0 \implies b < 9$, contradicting $b = 2c - 3 \ge 9$.
   - **B ($b = N, r = 0$)**: if $h = 1$, choose the tagged vertex ($b < 10$); if $h = 0, z \le 1$, choose a nonzero coordinate of a kernel vector (when $z = 1$) so $B - x > 0$ ($b \le 6$); both contradict $b = N \ge 10$.
   - **C ($b = N, r = 1$)**: rank-1 constraint matrix $D$ has all nonzero columns proportional, so its support is either one vertex ($z_x = 0$ from a single even loop, $P = 1 \implies b \le 4$) or two vertices ($z_u = \varepsilon z_v$). Sign-flipping $v$ and topologically contracting the even chain into a degree-4 center $x$ produces a congruent PD matrix on $b' = N - 1 \ge 9$ vertices matching budget 1 ($b' < 9$), contradiction!
4. **Sharpness at $c = 6, 7$**:
   Starting from $C_5$ (inertia $(3, 0, 2)$), attaching the 11-edge square-pentagon gadget (charpoly $(1,0,-15,-6,74,42,-143,-68,123,22,-44,8)$, $(K^{-1})_{00} = 0$, inertia $(6,0,5)$) adds $(+2, +1)$ to $(c, s)$, while the 5-edge neutral square gadget ($K y = e_0, y_0 = 0$, inertia $(2,1,2)$) adds $(+1, 0)$, giving explicit simple graphs of $(27, 32)$ with inertia $(17, 1, 14)$ ($c = 6, s = 3$) and $(32, 38)$ with inertia $(21, 0, 17)$ ($c = 7, s = 4$). $\square$

## Independent Zero-Float Verification

`verify_paone_line_graph_signature_c6_c7.py` computes the exact rational Schur cost of all 6 arm types from actual small matrices, verifies $a \le 3p, a \le p + \frac{2}{3}k$ and all 3 center budgets (reproducing the exact multiset counts 12, 10, 7), builds the full $32 \times 32$ ($c = 6$) and $38 \times 38$ ($c = 7$) line-graph adjacency matrices and certifies their exact inertias $(17, 1, 14)$ and $(21, 0, 17)$ via exact rational congruence with $2 \times 2$ hyperbolic pivots and independent $Q - 2I$ cross-check, verifies the $K_4$-subdivision + bridge-triangle witness outside `PR #146/#150`, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

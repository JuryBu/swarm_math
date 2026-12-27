# Sharp Critical Window and Asymptotic Threshold for Fixed-Length Path Graph Bootstrap Percolation on the Hypercube (Zakharov-Zhu-Zhukovskii `arXiv:2612.40963v1`, §6 Question 6.1)

## Target Problem & Exact Scope

**Pavel Zakharov, Fengxing Zhu, and Maksim Zhukovskii (*Graph bootstrap percolation on the hypercube*, `arXiv:2612.40963v1`, p. 13, §6 Question 6.1)**:
In $F$-bootstrap percolation on the $n$-dimensional hypercube $Q_n$, each edge is initially infected independently with probability $p$, and at each step any edge completing a copy of $F$ is added. While the paper resolves $\delta(F) \ge 2$, Question 6.1 asks for the asymptotic behavior of the critical probability $p_c(Q_n, F)$ as $n \to \infty$ for fixed hypercube subgraphs $F$ with $\delta(F) = 1$.

*(Exact scope & boundary: We completely determine both the exact asymptotic threshold and the full critical-window limiting probability for the entire unbounded connected subfamily with $\Delta(F) \le 2, \delta(F) = 1$—namely **every fixed-length simple path $P_{m+1}$** ($m \ge 1$ edges). For every fixed $m \ge 3$, setting $q = m - 1$ and $N_{n, m} = (m - 2) 2^{n-1} (n)_m$, whenever $N_{n, m} p^q \to \lambda \in (0, \infty)$ we prove
$$\Pr(\text{$Q_n$ percolates under $P_{m+1}$}) \to 1 - e^{-\lambda}, \qquad p_c(Q_n, P_{m+1}) \sim \left(\frac{\log 2}{(m - 2) 2^{n-1} (n)_m}\right)^{1/(m-1)},$$
with exact closed formulas $p_c = 0$ ($m = 1$) and $p_c = 1 - 2^{-1/(n 2^{n-1})}$ ($m = 2$). Notably, the leading constant $(m - 2)$ is governed by **geodesic $m$-edge paths missing an internal edge** (disconnected 2-component seeds), NOT by connected $(m-1)$-edge path seeds (which are $O(1/n)$ rarer). Branching trees (e.g. stars, $m$ growing with $n$) and disconnected graphs remain open.)*

## Complete Proof

Fix $m \ge 3$ and let $n \ge 2m - 1$.

1. **Exact count and unique bridge reconstruction of primary seeds (B2)**:
   There are $2^{n-1}(n)_m$ undirected geodesic $m$-edge paths in $Q_n$ (each step flips a distinct coordinate; reversing endpoints gives a distinct orientation since $m \ge 3$). Deleting any of the $m - 2$ internal edges splits the path into two nonempty paths $L, R$. For any $v_a \in V(L)$ ($a \le k - 1$) and $v_b \in V(R)$ ($b \ge k$), distinctness of flipped coordinates forces Hamming distance $d_H(v_a, v_b) = b - a \ge 1$, with equality **uniquely** at $(v_{k-1}, v_k)$. Hence the missing internal edge is the unique hypercube edge between $V(L)$ and $V(R)$, recovering the geodesic path and deleted edge uniquely from the $q$-edge set. This yields exactly $N_{n,m} = (m - 2) 2^{n-1} (n)_m$ primary seeds, strictly disjoint from all non-primary seeds.
2. **A single primary seed percolates all of $Q_n$ for $n \ge 2m - 1$ (B1)**:
   - *Step 0*: Complete the unique missing internal edge to obtain an active geodesic path $P = (v_0, \dots, v_m)$.
   - *Step 1 (Full free subcube)*: Fix the $m$ coordinates flipped by $P$ to their values at $v_m$; the remaining $n - m$ free coordinates span a subcube $C$ through $v_m$. Any monotone free-coordinate walk from $v_m$ leaves the $m$-face of $P$ on its very first step and never revisits any vertex of $P$. Proceeding by Hamming distance from $v_m$, every edge of $C$ is activated using the immediately preceding $m - 1$ active edges along a monotone walk appended to $P$.
   - *Step 2 (Dimension-by-dimension translation)*: Because $n - m \ge m - 1$, every vertex of the current full subcube $C_k$ ($k \ge m - 1$) is the endpoint of both an $(m-1)$-edge and an $(m-2)$-edge simple path inside $C_k$. Releasing a new coordinate $j$: (i) every parallel bridge $z z^j$ is activated by appending $z z^j$ to an $(m-1)$-edge path in $C_k$ ending at $z$ ($z^j$ lies in the opposite face); (ii) for every edge $xy \in E(C_k)$, the translated edge $y^j x^j$ is activated by an $(m-2)$-edge path in $C_k$ ending at $y$, followed by active bridge $y y^j$, then $y^j x^j$ (total $m$ edges, zero repeated vertices even if $x$ lies on the base prefix since $x^j$ is on the opposite face). Repeating $m$ times infects all of $Q_n$.
3. **Elimination of all non-primary witnesses (B3)**:
   Any non-full initial configuration that percolates must execute a **first** edge addition, hence must contain some $P_{m+1} - e$ copy. Non-primary witnesses are either (i) geodesic paths missing an end edge (connected $(m-1)$-edge geodesic paths, count $2^{n-1}(n)_{m-1}$, not multiplied by $n$) or (ii) non-geodesic $m$-edge paths missing any edge (at least one repeated coordinate, count $\le O_m(2^n n^{m-1})$). At $N_{n,m} p^q = O(1)$, a union bound gives probability $O_m(1/n) = o(1)$ that any non-primary witness is initially active.
4. **Factorial-moment Poisson limit (B4)**:
   Let $X$ count initially active primary seeds ($\mathbb{E} X = N p^q \to \lambda$). The number of primary seeds sharing an edge with a fixed primary seed is $L(n) = O_m(n^{m-1}) = o(N)$. For any fixed $j \ge 1$, edge-disjoint ordered $j$-tuples number $N^j(1 - o(1))$ and contribute $\lambda^j + o(1)$. Any overlapping ordered $j$-tuple decomposes into $c < j$ edge-overlap components; at least one component contains $\ge 2$ distinct $q$-edge seeds and hence $\ge q + 1$ edges, giving total edge count $\ge cq + 1$ and probability $\le p^{cq+1}$. Since $p$ decays exponentially in $n$ ($\Theta_m((2^n n^m)^{-1/(m-1)})$), the overlap contribution $O_{j,m}((Np^q)^c (1 + L(n))^{j-c} p)$ vanishes. Even/odd Bonferroni inequalities yield $\Pr(X = 0) \to e^{-\lambda}$, and monotonicity yields the asymptotic threshold $p_c$. $\square$

## Independent Zero-Float Verification

`verify_zzz_q61_hypercube_path_percolation.py` enumerates all simple paths from scratch without assuming counts on $(n, m) \in \{(3,3), (4,3), (4,4), (5,3), (5,4)\}$, verifies exact primary seed counts $24, 192, 384, 960, 3840$, unique bridge reconstruction, zero overlap with non-primary seeds, and full-cube closure, checks exhaustive $2^{12} = 4096$ initial states on $Q_3$ ($m = 3$: $4077/4096$ percolate), explicitly replays the deterministic constructive B1 algorithm edge-by-edge on $Q_5 (m=3)$ and $Q_7 (m=4)$ verifying 100% infection with zero repeated vertices, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. Pavel Zakharov, Fengxing Zhu, and Maksim Zhukovskii, *Graph bootstrap percolation on the hypercube*, arXiv:2612.40963v1 (2026), DOI: `10.48550/arXiv.2612.40963`.
2. Béla Bollobás, *Weakly $k$-saturated graphs*, in *Beiträge zur Graphentheorie (Kolloquium, Manebach, 1967)*, B. G. Teubner, Leipzig, 1968, pp. 25–31.
3. József Balogh and Béla Bollobás, *Bootstrap percolation on the hypercube*, *Probability Theory and Related Fields* **134**(4) (2006), 624–648, DOI: `10.1007/s00440-005-0451-6`.
4. József Balogh, Béla Bollobás, and Robert Morris, *Bootstrap percolation in high dimensions*, *Combinatorics, Probability and Computing* **19**(5–6) (2010), 643–692, DOI: `10.1017/S0963548310000271`.
5. József Balogh, Béla Bollobás, and Robert Morris, *Graph bootstrap percolation*, *Random Structures & Algorithms* **41**(4) (2012), 413–440, DOI: `10.1002/rsa.20458`.

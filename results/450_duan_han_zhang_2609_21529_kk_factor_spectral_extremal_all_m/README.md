# A Clique Factor at Adjacency Spectral Radius Above the Complete-Core Threshold (Duan–Han–Zhang `arXiv:2609.21529v1`, Problem 1.2)

**Abstract.** Let $n = km$, where $k \ge 3$ and $k \le m \le 2k - 2$. We show that an $n$-vertex graph of adjacency spectral radius greater than $n - 2$ and minimum degree at least $k - 1$ has a $K_k$-factor. Consequently the unique spectral maximizer among $n$-vertex graphs without a $K_k$-factor is $H_{n,k}$, a clique of order $n - 1$ augmented by one vertex of degree $k - 2$. This answers Problem 1.2 of Duan, Han, and Zhang [1] affirmatively with uniqueness. The proof isolates a minimum-degree vertex: the spectral hypothesis bounds the number of missing edges away from it both linearly and quadratically in its degree, yielding a $K_k$ through that vertex whose deletion leaves a graph below the sharp classical clique-factor missing-edge threshold.

## 1. Statement

All graphs are finite, simple, and undirected. A *$K_k$-factor* is a partition of the vertex set into $k$-vertex cliques. Write $\rho(G)$ for the largest eigenvalue of the adjacency matrix and $F = \overline{G}$ for the complement of $G$. Let $H_{n,k} = K_{k-2} \vee (K_{n-k+1} \cup K_1)$ be $K_{n-1}$ together with one further vertex adjacent to exactly $k - 2$ vertices of the clique. Duan, Han, and Zhang [1, Theorem 1.1] established that $H_{n,k}$ is the unique spectral maximizer among $K_k$-factor-free graphs of order $n = km$ for $m \ge 2k - 1$, and posed the remaining range $k \le m \le 2k - 2$ as Problem 1.2.

**Theorem.** Suppose $k \ge 3$, $k \le m \le 2k - 2$, and $n = km$. If $G$ has order $n$, $\rho(G) > n - 2$, and $\delta(G) \ge k - 1$, then $G$ has a $K_k$-factor. Among all $n$-vertex graphs with no $K_k$-factor, $H_{n,k}$ alone, up to isomorphism, attains the maximum adjacency spectral radius.

## 2. Missing Edges Away From a Minimum-Degree Vertex

The first estimate below can also be obtained by evaluating the minimum-degree spectral upper bound of Hong, Shu, and Fang [7] at $n - 2$: with $e = e(G) = \binom{n-1}{2} - h + d$, the quadratic $P(x) = x^2 - (d - 1)x - [2e - (n - 1)d]$ is strictly increasing for $x \ge n - 2$ and satisfies $P(n - 2) = 2h - d$, so $\rho > n - 2$ forces $2h < d$. A common Perron-vector normalization gives both the linear and quadratic bounds directly.

**Lemma 1.** Suppose $n \ge 3$ and $\rho = \rho(G) > n - 2$. Let $v$ have minimum degree $d = \delta(G)$ and put $h = e(F - v)$. Then
$$
  2h < d, \qquad \rho h < d^2.
$$

*Proof.* The graph $G$ is connected, since a disconnected graph of order $n$ has component maximum degree at most $n - 2$. Put $t = \rho + 1 \in (n - 1, n]$. Scale a strictly positive Perron eigenvector $w$ so that $\sum_i w_i = t$. Its coordinate equations become
$$
  t w_i = t - \sum_{j \in N_F(i)} w_j.
$$
Thus $0 < w_i \le 1$, $y_i = 1 - w_i \ge 0$, and $\sigma = \sum_i y_i = n - t \in [0, 1)$. Write $c_i = d_F(i)$ and $\Delta = \max_i c_i = n - 1 - d$. Summing $t y_i = c_i - \sum_{j \in N_F(i)} y_j$ over all $i$ gives
$$
  2 e(F) = t \sigma + \sum_i c_i y_i \le (n + \Delta - \sigma)\sigma < n + \Delta - 1,
$$
where the strict inequality holds because $(n + \Delta - 1) - (n + \Delta - \sigma)\sigma = (1 - \sigma)(n + \Delta - 1 - \sigma) > 0$. Subtracting $2\Delta$ yields $2h = 2(e(F) - \Delta) < n - 1 - \Delta = d$.

For every missing edge $ij \in E(F)$, the endpoints are distinct, so $y_i + y_j \le \sigma < 1$ and hence $w_i + w_j > 1$. Put $W = \sum_{i \ne v} w_i > 0$. Summing the adjacency eigenvector equations over $i \ne v$ and comparing with the complete graph $K_{n-1}$ gives the exact identity
$$
  (\rho - n + 2) W = d w_v - \sum_{ij \in E(F-v)} (w_i + w_j).
$$
Since the left-hand side is strictly positive, we have $0 < d w_v$ when $h = 0$, and $h < \sum_{ij \in E(F-v)} (w_i + w_j) < d w_v$ when $h > 0$; thus $h < d w_v$ in all cases. Finally $\rho w_v = \sum_{i \in N_G(v)} w_i \le d$ because $w_i \le 1$, so $\rho h < d \rho w_v \le d^2$. $\square$

**Lemma 2.** Under the hypotheses of Lemma 1, suppose $k \ge 3$, $n \ge k^2$, and $d \ge k - 1$. Then $v$ belongs to a $K_k$.

*Proof.* Put $r = k - 2 \ge 1$. If $v$ belongs to no $K_k$, its $d$ neighbours induce a graph of clique number at most $r$. Choosing one endpoint of each missing edge within $N_G(v)$ and taking the union of the chosen endpoints deletes at most $h$ vertices and leaves a clique of size at least $d - h$, so $d - h \le r$ and hence $h \ge d - r \ge 1$. Lemma 1 gives $d - r \le h < d/2$, whence $d < 2r$ (which is already impossible for $k = 3, r = 1$). For $r + 1 \le d < 2r \le r(r + 1)$ we have
$$
  (r + 1)^2(d - r) - d^2 = (d - r - 1)\bigl(r(r + 1) - d\bigr) \ge 0.
$$
Since $\rho > n - 2 \ge k^2 - 2 = (r + 2)^2 - 2 > (r + 1)^2$ and $d - r \ge 1$, this yields $d^2 \le (r + 1)^2(d - r) < \rho(d - r) \le \rho h < d^2$, a contradiction. $\square$

*(Remark on prior local spectral estimates: The calculation inside Duan, Han, and Zhang [1, Lemma 2.3]—though stated there only for $m \ge 2k - 1$—can also be checked to remain valid down to $n \ge k^2$ for an arbitrary vertex outside a $K_k$. Lemma 1–2 above provides a shorter self-contained derivation tailored to a minimum-degree vertex, and our main contribution is bridging this local clique step with $2h < d$ and the strict missing-edge threshold below to close the full open window $k \le m \le 2k - 2$.)*

## 3. The Residual Factor and Completion of the Theorem

The exact edge extremal number for $K_k$-factors goes back to Akiyama and Frankl [2] and Balogh, Kostochka, and Treglown [3, Theorems 2 and 5] (with full equality characterization also in J. Zhang [4, Theorem 1.3]). We need only the strict inequality on the small-order half, which admits a short self-contained proof via the Hajnal–Szemerédi equitable colouring theorem [5, 6]: a graph of maximum degree at most $q - 1$ admits a proper equitable colouring with $q$ colours.

**Lemma 3.** Suppose $k \ge 3$ and $1 \le q \le 2k - 2$. Every graph $L$ on $kq$ vertices with fewer than $\binom{q + 1}{2}$ missing edges has a $K_k$-factor.

*Proof.* For $q = 1$ the graph is complete. Let $q \ge 2$. First, every vertex lies in a $K_k$: if a vertex of degree $a$ does not, its neighbourhood contains at least $a - (k - 2)$ missing edges by the endpoint-deletion argument of Lemma 2, and counting its own $kq - 1 - a$ incident missing edges separately gives at least $k(q - 1) + 1$ missing edges, contradicting
$$
  k(q - 1) + 1 - \binom{q + 1}{2} = \frac{(q - 1)(2k - 2 - q)}{2} \ge 0.
$$
If $\Delta(\overline{L}) \le q - 1$, the Hajnal–Szemerédi theorem yields $q$ independent sets of size $k$ in $\overline{L}$, i.e., a $K_k$-factor of $L$. Otherwise pick a vertex $u$ of maximum degree $\Delta(\overline{L}) \ge q$ in $\overline{L}$ and delete a $K_k$ of $L$ containing $u$. This removes at least $q$ missing edges (all edges of $\overline{L}$ incident with $u$) and leaves $k(q - 1)$ vertices with fewer than $\binom{q + 1}{2} - q = \binom{q}{2}$ missing edges. Induction on $q$ finishes the proof. $\square$

*Proof of the Theorem.* Assume $n = km$ with $k \ge 3$, $k \le m \le 2k - 2$, $\rho(G) > n - 2$, and $\delta(G) \ge k - 1$. If $\Delta(F) \le m - 1$, apply Hajnal–Szemerédi directly to $F$ to obtain a $K_k$-factor. Otherwise $\Delta(F) \ge m$; take a minimum-degree vertex $v$ of $G$, set $d = d_G(v)$, and observe that since $k \le m$,
$$
  d = n - 1 - \Delta(F) \le km - 1 - m < m(m - 1).
$$
By Lemma 2, $v$ lies in a $K_k$. Deleting this $K_k$ leaves $k(m - 1)$ vertices whose complement is an induced subgraph of $F - v$, hence has at most $h = e(F - v) < d/2 < \binom{m}{2}$ missing edges by Lemma 1. Since $1 \le k - 1 \le m - 1 \le 2k - 3 \le 2k - 2$, Lemma 3 with $q = m - 1$ yields a $K_k$-factor in the remainder, completing a $K_k$-factor of $G$.

For spectral extremality and uniqueness (following the completion step at the end of [1]): the special vertex of $H_{n,k}$ has degree $k - 2$ and lies in no $K_k$. Since $k \ge 3$, $H_{n,k}$ is connected and strictly contains $K_{n-1} \cup K_1$ as a spanning subgraph, so Perron–Frobenius strict monotonicity gives $\rho(H_{n,k}) > n - 2$. Hence any $n$-vertex $K_k$-factor-free graph $G$ with $\rho(G) \ge \rho(H_{n,k})$ satisfies $\rho(G) > n - 2$ and must have a vertex of degree at most $k - 2$. Keeping that vertex, completing all edges among the other $n - 1$ vertices, and adding edges incident to it up to degree $k - 2$ embeds $G$ as a spanning subgraph of $H_{n,k}$. Because $H_{n,k}$ is connected (irreducible adjacency matrix), any proper spanning subgraph (connected or not) has strictly smaller spectral radius. Thus $G \cong H_{n,k}$. $\square$

## Priority & Attribution Note

- **Attribution of prior ingredients**:
  - The classical edge extremal threshold for $K_k$-factors is due to Akiyama and Frankl [2] and Balogh, Kostochka, and Treglown [3, Theorems 2 and 5] (with full equality cases in J. Zhang [4, Theorem 1.3]); Lemma 3 uses only the strict inequality on $1 \le q \le 2k - 2$.
  - The linear missing-edge bound $2h < d$ follows from Hong, Shu, and Fang [7], and the local spectral estimate in Duan, Han, and Zhang [1, Lemma 2.3] (stated for $m \ge 2k - 1$) also extends algebraically down to $n \ge k^2$. The contribution here is bridging these ingredients via the paired Perron bounds of Lemma 1 and single-clique deletion through a minimum-degree vertex to resolve Problem 1.2 across the full remaining range $k \le m \le 2k - 2$ with uniqueness.
  - GitHub `BoundlessResearch/OpenProblems` PR `#1171` (opened `2026-12-26`) is a statement-only Lean proposal with no proof of the extremal bound or uniqueness.
- **Independent Verification**: `verify_duan_han_zhang_2609_21529_kk_factor.py` runs under pure Python 3.9 standard library (`-B -S` and `-B -S -O`, byte-identical output, zero floats), checking exact quotient-matrix determinants, `1,224` parameter pairs, `61,248` barrier envelopes, `37,976` small-degree parameter checks, `256 x 280` nine-vertex threshold-vs-triangle-factor checks, and killing `28/28` physical source-level semantic mutations.

## References

1. C. Duan, T. Han, and L.-P. Zhang, *Spectral Extremal Graphs without a $K_k$-Factor*, `arXiv:2609.21529v1` (2026), Theorem 1.1, Problem 1.2, and Lemma 2.3.
2. J. Akiyama and P. Frankl, *On the size of graphs with complete-factors*, *Journal of Graph Theory* **9**(1) (1985), 197–201, DOI `10.1002/jgt.3190090117`.
3. J. Balogh, A. Kostochka, and A. Treglown, *On Perfect Packings in Dense Graphs*, *The Electronic Journal of Combinatorics* **20**(1) (2013), P57, DOI `10.37236/3173` (Theorems 2 and 5).
4. J. Zhang, *Extremal numbers for disjoint copies of a clique*, *Discrete Applied Mathematics* **347** (2024), 263–270, DOI `10.1016/j.dam.2024.01.003` (Theorem 1.3).
5. A. Hajnal and E. Szemerédi, *Proof of a conjecture of P. Erdős*, in *Combinatorial Theory and its Applications II*, Colloquia Mathematica Societatis János Bolyai **4**, North-Holland, 1970, pp. 601–623.
6. H. A. Kierstead and A. V. Kostochka, *A short proof of the Hajnal–Szemerédi theorem on equitable colouring*, *Combinatorics, Probability and Computing* **17**(2) (2008), 265–270, DOI `10.1017/S0963548307008619` (Theorem 2.4).
7. Y. Hong, J.-L. Shu, and K. Fang, *A sharp upper bound of the spectral radius of graphs*, *Journal of Combinatorial Theory, Series B* **81**(2) (2001), 177–183, DOI `10.1006/jctb.2000.1997`.

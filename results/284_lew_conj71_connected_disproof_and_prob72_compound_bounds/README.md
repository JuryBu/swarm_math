# Disproof of Lew Conjecture 7.1 via Connected $C_4$-Free Bowtie & Path-Necklace Families and Exact Lower Bounds for Problem 7.2 (`arXiv:2601.17575v1`, Section 7)

## Target Problem & Exact Scope

**Lew (`arXiv:2601.17575v1`, pp. 6, 11, Conjecture 7.1 & Problem 7.2)**:
- **Conjecture 7.1**: Asks whether for every $H$-free graph $G$ and every $k$, the sum of the $k$ largest Laplacian eigenvalues $\varepsilon_k(G)$ satisfies $\varepsilon_k(G) \le \mathrm{ex}(k+1, H) + |E(G)|$ (or the corresponding forbidden-subgraph Turán excess bound).
- **Problem 7.2**: Studies $f(k) := \sup_G \lambda_{\max}(B_k(G))$ where $B_k(G) = L^{[k]}(G) - D_k(G) - |E(G)| I$ is the shifted $k$-th additive compound Laplacian operator.

*(Exact scope & boundary: We **disprove Conjecture 7.1** across multiple connected $H$-free families: the 5-vertex connected planar $C_4$-free bowtie graph $F_2 = K_1 \vee 2K_2$ ($\varepsilon_3 = 5 > 4 = \mathrm{ex}(4, C_4)$), friendship graphs $F_m$, and an **upgraded connected $K_{1,r}$-free necklace family** via block-constant trace compression reaching **even pure paths at $r = 3, m \ge 5$**, $r = 4, m \ge 3$, and $r \ge 5, m \ge 2$ (all with non-induced forbidden subgraphs). For Problem 7.2, we prove exact $(n-1)$-duality ($B_{n-1}(G)$ is sign-similar to the adjacency matrix $A(G)$), establish $f(1) = 1$, prove superadditivity $f(k + \ell) \ge f(k) + f(\ell)$, and **disprove $f(k) \le k$** via exact integer Rayleigh quotients ($f(2) > 531/250$, $f(3) > 331/100$, hence $\lim_{k \to \infty} f(k)/k = \sup_k f(k)/k > 331/300$). This does not determine exact $f(k)$ for $k \ge 2$, does not claim a full phase diagram for all $H$, and does not refute Brouwer's classical conjecture or the token-graph signless Laplacian conjecture.)*

## Proof Highlights

1. **Connected $C_4$-free disproof & upgraded connected $K_{1,r}$-free necklace bound**:
   - The 5-vertex bowtie $F_2 = K_1 \vee 2K_2$ is connected, planar, and $C_4$-free with exact Laplacian spectrum $(5, 3, 3, 1, 0)$ (so $\varepsilon_3(F_2) = 5 > 4 = \mathrm{ex}(4, C_4)$).
   - Connect $m$ copies of $K_r - e$ linearly by $m - 1$ bridges attached at the missing-edge endpoints (at most one bridge per endpoint). Then $\Delta(G) \le r - 1$ (so $G$ is connected and $K_{1,r}$-free) and $|E(G)| = m\binom{r}{2} - 1$. Set $k = m(r - 1)$. Restricting $L(G)$ to the $m$-dimensional orthonormal block-constant subspace $\mathrm{span}\{\mathbf{1}_{B_j}/\sqrt{r}\}$ gives trace $2(m - 1)/r$ (internal edges vanish; each bridge contributes $2/r$). Hence the sum of the $m$ smallest Laplacian eigenvalues is at most $2(m-1)/r$, so subtracting from $\mathrm{tr}(L) = 2|E(G)|$ and comparing against $\mathrm{ex}(k+1, K_{1,r}) \le \frac{(r-1)(k+1)}{2}$ yields
     $$\varepsilon_k(G) - \mathrm{ex}(k+1, K_{1,r}) \ge (m - 1)\!\left(\frac{r - 1}{2} - \frac{2}{r}\right) - 1 > 0$$
     for all $(r = 3, m \ge 5)$ (paths!), $(r = 4, m \ge 3)$, and $(r \ge 5, m \ge 2)$.
2. **Problem 7.2 duality, $f(1) = 1$, superadditivity & $f(k) > k$**:
   - At $k = n - 1$, indexing $(n-1)$-subsets by their omitted vertex $u$, $B_{n-1}(G)$ has zero diagonal and off-diagonal $(-1)^{u+v} A_{uv}$, hence is diagonally sign-similar to $A(G)$.
   - At $k = 1$, $B_1(G) = L(G) - |E(G)| I$; on the nontrivial connected component $C$ attaining $\lambda_{\max}(L)$, $\lambda_{\max}(L(C)) \le |C| \le |E(C)| + 1$ with equality on stars, so $f(1) = 1$.
   - Taking disjoint unions gives Kronecker sums on the corresponding compound blocks, proving $f(k + \ell) \ge f(k) + f(\ell)$ (hence $\lim f(k)/k = \sup f(k)/k$ by Fekete's lemma). Pure integer shifted-power Rayleigh witnesses on 4-, 5-, and 6-vertex graphs certify $f(2) > 531/250$ and $f(3) > 331/100$, hence $f(k)/k > 331/300$ asymptotically. $\square$

## Independent Zero-Float Verification

`verify_lew_conj71_and_prob72.py` exhaustively verifies $\mathrm{ex}(4, C_4) = 4$ across all $2^6 = 64$ 4-vertex graphs, verifies the exact algebraic necklace lower bound over $3 \le r \le 19, 2 \le m \le 14$, constructs exact $B_k(G)$ matrices for the 4-vertex Paw, 5-vertex $K_1$-extended Paw, and 6-vertex graph $H_3$, verifies $(n-1)$-duality to $A(G)$, certifies $f(2) > 531/250$ and $f(3) > 331/100$ via exact integer shifted power iteration from a basis vector, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

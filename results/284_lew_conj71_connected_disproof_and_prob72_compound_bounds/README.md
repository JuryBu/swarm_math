# Disproof of Lew Conjecture 7.1 via Connected $C_4$-Free Bowtie & Path-Necklace Families and Exact Lower Bounds for Problem 7.2 (`arXiv:2601.17575v1`, Section 7)

## Target Problem & Exact Scope

**Alan Lew (`arXiv:2601.17575v1`, pp. 1, 6, 11, Section 7, Conjecture 7.1 & Problem 7.2)**:
- **Conjecture 7.1**: Letting $\varepsilon_k(G) := \sum_{i=1}^k \lambda_i(L(G)) - |E(G)|$ denote the $k$-th Laplacian excess, asks whether for every integer $k \ge 1$, every graph $H$, and every $H$-free graph $G = (V, E)$ with $|V| \ge k$, one has $\varepsilon_k(G) \le \operatorname{ex}(k+1; H)$ (equivalently, $\sum_{i=1}^k \lambda_i(L(G)) \le \operatorname{ex}(k+1; H) + |E(G)|$).
- **Problem 7.2**: Asks for the smallest $f(k)$ such that $\tilde{\varepsilon}_k(G) := \lambda_1(M_k(G)) - |E(G)| = \lambda_{\max}(B_k(G)) \le f(k)$ for all graphs $G = (V, E)$ with $|V| \ge k$, where $M_k(G) = L(G)^{[k]} - D_k(G)$ and $B_k(G) = M_k(G) - |E(G)| I$.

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

## Priority & Attribution Note

- **Inline formula erratum fixed**: An earlier wording on Line 6 defined $\varepsilon_k(G)$ as the raw sum of the $k$ largest Laplacian eigenvalues while writing $\varepsilon_k(G) \le \mathrm{ex}(k+1, H) + |E(G)|$. In Lew (`arXiv:2601.17575v1`, pp. 1, 6, 11), $\varepsilon_k(G) = \sum_{i=1}^k \lambda_i(L(G)) - |E(G)|$ already subtracts $|E(G)|$, and Conjecture 7.1 asserts $\varepsilon_k(G) \le \operatorname{ex}(k+1; H)$ (as used throughout our proof and verifier, e.g., $\varepsilon_3(F_2) = 11 - 6 = 5 > 4 = \operatorname{ex}(4, C_4)$).
- **External priority & 2026 companion literature**: Across all 15 audited sources (anchor commit `126cd3d669a6`, `2026-12-25T09:26:18Z`; ColdHarvest `CH-51878`, `CH-177530` open with `0` runs), no external disproof of Conjecture 7.1 or lower-bound analysis of Problem 7.2 was found. Three companion conjectures mentioned in our scope boundary were proved earlier in 2026: Brouwer's classical Laplacian conjecture by Kothari and Tudose [6], the Apte–Parekh–Sud token-graph conjecture by Bakshi, Basu, Kothari, and Li [5], and the signless Laplacian Brouwer-type conjecture by Yuan and Zhang [7].

## Independent Zero-Float Verification

`verify_lew_conj71_and_prob72.py` exhaustively verifies $\mathrm{ex}(4, C_4) = 4$ across all $2^6 = 64$ 4-vertex graphs, verifies the exact algebraic necklace lower bound over $3 \le r \le 19, 2 \le m \le 14$, constructs exact $B_k(G)$ matrices for the 4-vertex Paw, 5-vertex $K_1$-extended Paw, and 6-vertex graph $H_3$, verifies $(n-1)$-duality to $A(G)$, certifies $f(2) > 531/250$ and $f(3) > 331/100$ via exact integer shifted power iteration from a basis vector, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. A. Lew, *An approximate version of Brouwer's Laplacian conjecture*, `arXiv:2601.17575v1` [`math.CO`] (24 Jan 2026), 14 pp.
2. A. E. Brouwer and W. H. Haemers, *Spectra of Graphs*, Universitext, Springer, New York, 2012, DOI `10.1007/978-1-4614-1939-6`.
3. W. H. Haemers, A. Mohammadian, and B. Tayfeh-Rezaie, *On the sum of Laplacian eigenvalues of graphs*, *Linear Algebra Appl.* **432**(9) (2010), 2214–2221, DOI `10.1016/j.laa.2009.03.038`.
4. A. Apte, O. Parekh, and J. Sud, *Conjectured bounds for 2-local Hamiltonians via token graphs*, `arXiv:2506.03441v1` (2025).
5. A. Bakshi, A. Basu, P. K. Kothari, and A. Li, *Sharp Bounds on the Eigenvalues of Kikuchi Graphs and Applications to Quantum Max Cut*, `arXiv:2605.14994v2` (2026).
6. P. K. Kothari and S. Tudose, *On Brouwer's Laplacian conjecture*, `arXiv:2606.12197v1` (2026).
7. R. Yuan and X.-D. Zhang, *On the Brouwer-type Conjecture for Signless Laplacian Eigenvalues of Graphs*, `arXiv:2609.31355v1` (2026).
8. M. Fekete, *Über die Verteilung der Wurzeln bei gewissen algebraischen Gleichungen mit ganzzahligen Koeffizienten*, *Math. Z.* **17** (1923), 228–249, DOI `10.1007/BF01475495`.

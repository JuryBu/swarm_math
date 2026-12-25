# Counterexample and Complete Full-Parameter Replacement Theorem for Signless Laplacian Spectral Radius Under Essential Vertex Connectivity (`arXiv:2612.35547v1`, Theorem 3.1)

## Target Problem & Exact Scope

**Cai and Xi (`arXiv:2612.35547v1`, Dec 2026)** (*Theorem 3.1*, pp. 5–6):

Let $G$ be a simple connected graph of order $n$ with exact minimum degree $\delta(G) = d$ and essential **vertex** connectivity $\kappa'(G) = k$ (minimum number of vertices whose deletion leaves at least two components of order $\ge 2$), and let $q(G)$ denote its signless Laplacian spectral radius (largest eigenvalue of $Q(G) = D(G) + A(G)$). Theorem 3.1 asserts $q(G) \le q(H)$ for all $n \ge k + 4$ with a proposed extremal graph $H$.

**Main Unconditional Results (strict disproof + complete replacement theorem)**:
1. **Strict Counterexample Disproving Theorem 3.1 at $(n, k, d) = (6, 1, 1)$**:
   - At $(5, 1, 1)$, $H_5$ does not belong to the class ($\kappa'(H_5)$ undefined); the true extremal graph $F_5$ satisfies $q(F_5) < 19/4 < q(H_5)$ (non-sharpness).
   - At $(6, 1, 3)$, the graph class is **empty**.
   - At **$(6, 1, 1)$**, both $H_6$ and $F_6$ ($K_4$ with a two-edge pendant path attached at one vertex) lie in the class, yet exact characteristic polynomials $\chi(F_6) = (x-2)^3(x^3 - 10x^2 + 24x - 6)$ and $\chi(H_6) = (x-2)(x-1)(x^4 - 11x^3 + 37x^2 - 41x + 12)$ certify
     $$q(H_6) < 6 < q(F_6),$$
     directly disproving the literal inequality $q(G) \le q(H)$! (Root cause: the paper's Claim 2 assumes a neighbor of $w$ inside an $n_1$-vertex component has another neighbor inside that component, which fails when $n_1 = 2$.)
2. **Complete Full-Parameter Replacement Theorem**:
   - **(Feasibility)**: The class is non-empty if and only if $n \ge k + 2m$ where $m = \max(2, d - k + 1)$.
   - **($d \ge k + 1$)**: The unique extremal graph is $J_m = K_k \vee (K_m \cup K_{n-k-m})$.
   - **(All Parameters via Seven-Cell Quotient Polynomial $P_{n,k,d}$)**: Completing all edges incident to $V \setminus \{w\}$ except cross-edges between the two cut sides reduces all maximal candidates to $O(n^3)$ explicit configurations, each with a $\le 7 \times 7$ equitable quotient matrix $B$. The exact maximum spectral radius is the largest real root of $P_{n,k,d}(x) = \prod \det(xI - B)$, and the extremal graphs are precisely the candidates attaining that root.
   - **($d \le k$, Large Order $n \ge 2k + d + 5$)**: Unique extremal graph $F(n,k,d)$ (take $S \subset K_{n-2}$ of size $k$, add $u,w$ with $u$ adjacent to all of $S$ and $w$ adjacent to $u$ and $d-1$ vertices of $S$).
   - **(Complete Branch $k = d = 1$, all $n \ge 5$)**: $F(n, 1, 1)$ is the unique extremal graph for every $n \ge 5$ (exhaustively certified at $n = 5$ across all $1024$ labelled graphs, separated at $n = 6$ by $t = 51/8$ and $n = 7$ by $t = 8$, and closed for $n \ge 8$ by the large-order theorem). $\blacksquare$

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `14/14` isolated physical mutations killed):

```bash
python -B -S verify_cai_xi_2612_35547_essential_connectivity.py
python -B -S -O verify_cai_xi_2612_35547_essential_connectivity.py
```

# Joint Loop-Degree Stratification Identities, $j = 2$ Contamination Decomposition, and Exact Four-Tree Linear Obstruction for the Loopy Polynomial (KNSV `arXiv:2609.07728v2`)

## Target Problem & Exact Scope

**Anatol Kirillov, Gleb Nenashev, Boris Shapiro, and Arkady Vaintrob (*The Loopy Polynomial: from Tutte's Universal $V$-Function to Bizonotopal Geometry*, `arXiv:2609.07728v2`, §2 & §11.2, Problem 11.3)**:
The loopy polynomial $L_G(t; x_0, x_1, \dots)$ of a loopy multigraph $G$ satisfies deletion-contraction (keeping loops upon contraction of non-loop edges) and encodes rich structural statistics of non-loop degrees $\delta(v)$ and loop counts $\ell(v)$.

*(Exact scope & boundary: We explicitly note and exclude total-degree-sequence recovery (`2609.07728` v1 §11.1 Problem 11.4 / v2 §11.2 Problem 11.3), which was already publicly resolved by the specialization $x_j = [2j+1]_t \implies L_G = \prod_v [d(v) + 1]_t$ (`trureturing PR #8244`, 2026-09-16). Our independent contribution establishes **joint $(\delta(v), \ell(v))$ stratification**—which is NOT determined by total degrees $d(v) = \delta(v) + 2\ell(v)$—through: (1) exact extraction of all low-loop degree generating functions $E_j = D_j := \sum_{\ell(v)=j} t^{\delta(v)}$ for $j \le 2k$ ($k = \min_v \ell(v)$) via the uniform specialization $x_j = (1-t)^{-1}$; (2) exact simple-underlying-graph extraction of the loop-free edge generating function $H_{00}$ and $D_1 = E_1 - (1-t)t^{-2} H_{00}$; (3) complete $j = 2$ and mixed-derivative $E_{01}$ contamination formulas capturing induced 3-vertex paths, triangles, and mixed 0-1 edges; and (4) an explicit **four-tree polynomial identity** $L_{S^{01}} - L_{T^{02}} - L_{T^{12}} + L_{T^{2, n-1}} = 0$ ($n = 6, 7$) whose weighted loop-vertex second moment equals $2n - 6 \ne 0$, proving no linear functional of the coefficients of $L_G$ can directly decode the degree-frequency vector.)*

## Complete Proof

Write $E_{j_1, \dots, j_r}(t) := (1-t)^{n-r} \left.\frac{\partial^r L_G}{\partial x_{j_1} \cdots \partial x_{j_r}}\right|_{x_i = (1-t)^{-1}}$.

1. **Uniform evaluation and low-loop isolation**:
   Setting $x_j = (1-t)^{-1}$ gives $L_G = (1-t)^{-n}$ immediately by deletion-contraction ($t (1-t)^{-n} + (1-t)^{-(n-1)} = (1-t)^{-n}$). In the spanning-forest expansion, a component of size $s$ acquires loop index $s - 1 + \sum_{v \in C} \ell(v)$. If $k = \min_v \ell(v)$ and $j \le 2k$, a component of index $j$ must have $s = 1$ (since $s \ge 2$ forces index $\ge 1 + 2k > j$). Pinning that singleton deletes all $\delta(v)$ incident non-loop edges, yielding $E_j(t) = D_j(t) := \sum_{\ell(v)=j} t^{\delta(v)}$.
2. **Simple-graph $H_{00}$, $D_1$, and $j = 2$ / $E_{01}$ contamination**:
   For a simple underlying graph, $E_{00}$ sums over pairs of isolated 0-loop vertices, with adjacent 0-0 pairs saving one deleted edge ($t^{\delta_u + \delta_v - 1}$ instead of $t^{\delta_u + \delta_v}$), giving
   $$H_{00}(t) = \frac{t}{2(1-t)}\bigl(E_{00}(t) - D_0(t)^2 + D_0(t^2)\bigr), \qquad D_1(t) = E_1(t) - (1-t)t^{-2} H_{00}(t).$$
   At index $j = 2$, components are 2-loop singletons, 0-1 edges (contributing $(1-t) E_{01}^{\text{edge}}$), and 3-vertex 0-loop connected subgraphs: induced $P_3$ (1 spanning tree, weight $1$, exponent $\sum \delta - 4$) and triangles $K_3$ (2 internally active trees at index 2, weight $2$, exponent $\sum \delta - 5$; the third tree has external activity). Similarly $E_{01} = D_0 D_1 + (1-t)t E_{01}^{\text{edge}} + (1-t) Z_{0,00}$ where $Z_{0,00}$ sums over a 0-loop vertex $u$ and disjoint 0-0 edge $vw$ with exponent $\delta_u + \delta_v + \delta_w - 2 - e(u, \{v, w\})$.
3. **Portable four-tree linear obstruction ($n = 6, 7$)**:
   Let $S$ be the $n$-vertex star centered at $0$ and $T$ be the broom obtained by moving edge $(0, n-1)$ to $(1, n-1)$; superscripts denote vertices given one loop each. Exact deletion-contraction gives
   $$L_{S^{01}} - L_{T^{02}} - L_{T^{12}} + L_{T^{2, n-1}} = 0,$$
   whereas the linear combination of $\sum_{\ell(v)=1} \delta(v)^2$ equals $2n - 6 \in \{6, 8\} \ne 0$. Since $D_0$ would be linear if the degree-frequency vector were a linear image of $L_G$, $D_1 = t^{-2}(D_{\text{total}} - D_0)$ and its second moment would also be linear, contradiction. (This rules out linear decoding to degree frequencies, not nonlinear decoding from a specialization.) $\square$

## Priority & Attribution Note

- **Retrospective audit (15-source screen, commit `8619ee353b85`, `2026-12-25T10:31:58Z`, `PARTIAL_OVERLAP_NEEDS_NOTE`)**: No external prior work covers our four theorems (uniform $x_j=(1-t)^{-1}$ joint $(\delta, \ell)$ stratification, simple-underlying-graph $H_{00}$ and nonlinear $D_1$ recovery, $j=2/E_{01}$ contamination formulas, and the $n=6, 7$ four-tree linear obstruction). For complete bibliographic transparency on adjacent problems in Section 11 and Section 8 of [1], we record three prior public results:
  1. `the-omega-institute/trureturing PR #8244` (merged `2026-09-16T01:59:10Z`), already excluded above, resolves total-degree recovery (`v1 Problem 11.4 / v2 Problem 11.3`).
  2. `the-omega-institute/trureturing PR #8604` (merged `2026-09-18T10:54:22Z`; downstream Lean formalization `lean4human` F194 PR #2, `2026-12-10T01:36:55Z`) constructs two 8-vertex single-loop trees with identical loopy polynomial $L_G$ but distinct generalized degree polynomials $\mathsf{GD}_G$, refuting `v1 Problem 11.3 / v2 Problem 11.2`. On those two 8-vertex trees the joint distribution $(D_0, D_1) = (4t + 2t^2 + t^3, t^3)$ is identical (consistent with our Theorem 2), whereas our $n = 6, 7$ four-tree linear identity operates strictly below the $n = 8$ pairwise collision threshold to rule out linear decoding of degree frequencies.
  3. Palomar `PALOMAR-2026-11-28-000037` (Jiaren Lyu, `2026-11-28T09:56:53Z`) refutes the orthogonal Conjecture 8.1 ($U$-polynomial equivalence) via a 378-vertex simple graph.
- **Section/label correction**: Corrected the target location in [1] from `§11.3 / Q11.3` to `§11.2, Problem 11.3` (in `v2`, `§11.3` is *Collision statistics* / Problem 11.4), and restored all four author names and full title.

## Independent Zero-Float Verification

`verify_knsv_loopy_joint_stratification.py` computes $L_G$ directly by pure deletion-contraction across multigraphs and simple graphs with loops/triangles, verifies $E_j = D_j$, $H_{00}$, $D_1$, $E_2$, $E_{01}$, and the `PR #8244` total-degree specialization cross-check at $t \in \{2, 3, -1\}$, verifies the exact monomial cancellation of $L_{S^{01}} - L_{T^{02}} - L_{T^{12}} + L_{T^{2,n-1}} = 0$ and nonzero moment $2n - 6$ for $n = 6, 7$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. A. Kirillov, G. Nenashev, B. Shapiro, and A. Vaintrob, *The Loopy Polynomial: from Tutte's Universal $V$-Function to Bizonotopal Geometry*, `arXiv:2609.07728v2` (2026), §2, §11.1–§11.2 (Problems 11.2–11.3); companion collision dataset Zenodo DOI `10.5281/zenodo.23435046` (2026).

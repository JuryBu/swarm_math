# Strict Maximum-Average-Degree Threshold Improvement for Mixed Forest and Bounded-Component-Order Forest Partitions via Merged-Part Coupling (Grzesik et al. `arXiv:2610.04645v1` + Choi-Kostochka-Yancey `arXiv:2505.17408v1`)

## Target Problem & Exact Scope

**Grzesik, Kopfova, Kucheriya, Li, and Prorok (`arXiv:2610.04645v1`, Corollary 2 & Theorem 4)** and **Choi, Kostochka, and Yancey (`arXiv:2505.17408v1`, Theorem 1.3, bounded-component-edge version)**:

Direct substitution into Corollary 2 of `arXiv:2610.04645v1` partitions vertices of a graph $G$ into $r$ induced forests and $k$ induced forests whose components have order at most $c_j$ whenever $\operatorname{mad}(G) < 2r + \sum_{j=1}^k \frac{2(c_j - 1)}{c_j}$ (or $\frac{2c_j}{c_j+1}$ under order $\le c_j$). By merging pairs consisting of one unrestricted forest and one bounded-order forest into a single super-part governed by Theorem 1.3 of `arXiv:2505.17408v1` (bounded component edges $D = c_j - 1$), we strictly increase the general mixed MAD partition budget.

*(Exact scope & attribution: This combines two published theorems via super-part coupling to yield a strictly larger general mixed MAD threshold than direct Corollary 2 substitution; it does not claim sharpness or an edge-intercept characterization, and explicitly uses the bounded-component-edge version of CKY Theorem 1.3 rather than the bounded-maximum-degree variant.)*

## Main Theorem

Let $G$ be a finite graph and consider partitioning $V(G)$ into $r$ unrestricted induced forests and $k$ bounded-order induced forests with maximum component edge counts $D_1, \dots, D_k \ge 1$ (component orders $\le D_j + 1$). Form $p \le \min(r, k)$ disjoint pairs $(F, \mathcal{F}_{D_j}^e)$ and define the coupled budget
$$B_D := \begin{cases} \dfrac{4D + 3}{D + 1}, & D \ge 1 \text{ odd}, \\[8pt] \dfrac{8D + 2}{2D + 1}, & D \ge 2 \text{ even}. \end{cases}$$
Whenever
$$\operatorname{mad}(G) < \sum_{j=1}^{p} B_{D_j} + 2(r - p) + \sum_{j=p+1}^{k} \frac{2(D_j + 1)}{D_j + 2},$$
$V(G)$ admits the desired mixed induced-forest partition. Each merged pair achieves a **strictly positive** threshold gain over direct Corollary 2 substitution:
$$\Delta_D = B_D - \left(2 + \frac{2(D + 1)}{D + 2}\right) = \begin{cases} \dfrac{D}{(D + 1)(D + 2)} > 0, & D \ge 1 \text{ odd}, \\[8pt] \dfrac{2(D - 1)}{(2D + 1)(D + 2)} > 0, & D \ge 2 \text{ even}. \end{cases}$$
For example, for one unrestricted forest plus two induced matchings ($r = 1, k = 2, D_1 = D_2 = 1$), the threshold strictly increases from $2 + 4/3 + 4/3 = 14/3$ to $7/2 + 4/3 = 29/6$ (gain $+1/6$).

## Proof Summary

Apply Corollary 2 of `arXiv:2610.04645v1` with super-part quotas $B_{D_1}, \dots, B_{D_p}$, remaining forest quotas $2$, and remaining bounded-forest quotas $2(D_j + 1)/(D_j + 2)$. Every resulting super-part $U_j$ satisfies $\operatorname{mad}(G[U_j]) < B_{D_j}$, hence every induced subgraph on $\ge 2$ vertices satisfies $|E(H)| \le \frac{1}{2} B_{D_j} |V(H)| < \frac{1}{2} B_{D_j} |V(H)| + b$ (with the positive intercept $b > 0$ of CKY Theorem 1.3), allowing an internal $(\mathcal{F}_{D_j}^e, \mathcal{F})$ partition of $U_j$. Remaining parts with quota $2$ or $2(D_j + 1)/(D_j + 2)$ are acyclic and (respectively) have no tree of $D_j + 2$ vertices.

## Independent Zero-Float Verification

`verify_grzesik_cky_merged_mad.py` verifies exact rational identities and strict positivity of $\Delta_D$ for all $D = 1 \dots 100$, checks the concrete $7/2 + 4/3 = 29/6 > 14/3$ upgrade, verifies the extremal clique capacity bound $K_{2r + s + 1}$ across $r = 0 \dots 30$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_grzesik_cky_merged_mad.py
python -B -S -O verify_grzesik_cky_merged_mad.py
```

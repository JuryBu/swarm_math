# Exact Maximum Spanning Trees in $K_r$-Free Diameter-$d$ Graphs for Surplus $w = n - d - 1 \in \{0, 1, 2\}$ and the Critical $r = 4$ Intra-Layer Deletion Phase Transition (`arXiv:2612.37954v1` Problem 6.1)

## Target Problem & Exact Scope

Problem 6.1 of **Ivan Damnjanovic, Jon A. Maccarello, and Zarko Randelovic** (`arXiv:2612.37954v1`, Dec 2026; *main.tex*, p. 21, lines 971-973; extending Problem 1.2 and Theorem 1.3 on p. 3 for the triangle-free case $r = 3$) asks, for every integer $r \ge 4$, $n \in \mathbb{N}$, and $2 \le d \le n - 1$, to determine $\max_{G \in \mathcal{G}_r(n, d)} \tau(G)$ over the class $\mathcal{G}_r(n, d)$ of connected $K_r$-free graphs of order $n$ and **exact** diameter $\operatorname{diam}(G) = d$, and to characterize all extremal graphs.

Let $\mathcal{K}(n_0, n_1, \dots, n_d)$ denote the layered clique chain on $n = \sum_{i=0}^d n_i$ vertices with layers $V_0, \dots, V_d$ ($|V_i| = n_i \ge 1$) where every $V_i \cup V_{i+1}$ is a clique (giving clique number $\omega = \max_{0 \le i < d}(n_i + n_{i+1})$ and exact diameter $d$ whenever $n_0 = n_d = 1$). Writing the surplus $w := n - d - 1$, we establish the exact maxima and unique extremal families across all $r \ge 4$, $d \ge 3$ for $w \in \{0, 1, 2\}$:

| Surplus $w$ | Clique Bound $r$ | Diameter $d$ | Exact $\max \tau$ | Non-Isomorphic Extremal Count | Unique Extremal Family |
| :---: | :---: | :---: | :---: | :---: | :--- |
| $0$ | $r \ge 4$ | $d \ge 3$ | **$1$** | $1$ | Path $P_{d+1} = \mathcal{K}(1^{(d+1)})$ |
| $1$ | $r \ge 4$ | $d \ge 3$ | **$8$** | $\lfloor d / 2 \rfloor$ | Single interior blow-up $\mathcal{K}(1^{(k)}, 2, 1^{(d-k)})$ ($1 \le k \le d - 1$; endpoint blow-up gives $\tau = 3$) |
| $2$ | $r \ge 5$ | $d \ge 3$ | **$100$** | $\lfloor (d - 1) / 2 \rfloor$ | Adjacent interior blow-up $\mathcal{K}(1^{(k)}, 2, 2, 1^{(d-1-k)})$ ($\omega = 4 < 5$; strictly beats $\mathcal{K}(1^{(k)}, 3, 1^{(d-k)})$ at $\tau = 75$, separated blow-ups at $\tau = 64$, and endpoint blow-ups $\mathcal{K}(2, 2, 1, 1)$ at $\tau = 40$) |
| $2$ | **$r = 4$** | **$d = 3$** ($n = 6$) | **$60$** | **$1$** | **Critical $K_4$-splitting transition**: $\mathcal{K}(1, 2, 2, 1) - e_{\mathrm{intra}}$ deleting an **intra-layer edge** $e_{\mathrm{intra}} \in E(V_1) \cup E(V_2)$ (note: deleting a cross-layer edge $e_{\mathrm{cross}} \in E(V_1, V_2)$ yields only **$\tau = 55 < 60$**!) |
| $2$ | **$r = 4$** | **$d \ge 4$** ($n = d + 3 \ge 7$) | **$64$** | $\lfloor (d - 2)^2 / 4 \rfloor$ | Separated interior blow-ups $\mathcal{K}(1^{(a)}, 2, 1^{(b)}, 2, 1^{(c)})$ with $a, b, c \ge 1$ and $a + b + c = d - 1$ ($\omega = 3 < 4$, $\tau = 8 \times 8 = 64 > 60$; modulo path reversal $(a, b, c) \leftrightarrow (c, b, a)$, yielding $1, 2, 4, 6, 9$ isomorphism classes for $d = 4, 5, 6, 7, 8$, e.g. unique $(1, 2, 1, 2, 1)$ at $d = 4, n = 7$) |

Every exact determinant is certified by fraction-free integer Bareiss Kirchhoff Matrix-Tree evaluation across $d \in \{3, 4, 5, 6\}$, together with an exhaustive diameter-$3$ BFS-layer search over **all** diameter-$3$ graphs on $n = 6$ vertices certifying exact uniqueness for both $\mathcal{G}_5(6, 3)$ ($\max \tau = 100$, unique graph) and $\mathcal{G}_4(6, 3)$ ($\max \tau = 60$, unique diamond-bridge graph $\mathcal{K}(1, 2, 2, 1) - e_{\mathrm{intra}}$, runner-up $55$). General surplus $w \ge 3$ remains open.

### Related Subsequent Work

In subsequent independent work posted on 27 December 2026, Zackary Loevseth (`https://hexagonmath.org/2612.09513v1`; companion Lean 4 repository `https://github.com/ZackaryLoevseth/q47-spanning-tree-cofactor-lean`) determined the maximum spanning-tree count for $K_4$-free graphs of fixed diameter $d = 3$ and arbitrary order $n \ge 6$, matching the $(n, d, r) = (6, 3, 4)$ threshold $\max \tau = 60$ (unique diamond-bridge extremal graph) and runner-up value $55$.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, fraction-free Bareiss integer determinant, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `10/10` isolated physical subprocess arithmetic mutations killed in both modes):

```bash
python -B -S verify_damnjanovic_2612_37954_kr_free_tau.py
python -B -S -O verify_damnjanovic_2612_37954_kr_free_tau.py
```

## References

1. Ivan Damnjanovic, Jon A. Maccarello, and Zarko Randelovic, *Maximum number of spanning trees in triangle-free graphs with a prescribed order and diameter*, arXiv:2612.37954v1 [math.CO] (2026), https://arxiv.org/abs/2612.37954v1, https://doi.org/10.48550/arXiv.2612.37954.
2. Gustav Kirchhoff, *Ueber die Aufloesung der Gleichungen, auf welche man bei der Untersuchung der linearen Vertheilung galvanischer Stroeme gefuehrt wird*, Annalen der Physik 148 (1847), no. 12, 497-508, https://doi.org/10.1002/andp.18471481202.
3. Aleksandr K. Kelmans and V. M. Chelnokov, *A certain polynomial of a graph and graphs with an extremal number of trees*, Journal of Combinatorial Theory, Series B 16 (1974), no. 3, 197-214, https://doi.org/10.1016/0095-8956(74)90065-3.
4. Louis Petingi and Jose Rodriguez, *A new technique for the characterization of graphs with a maximum number of spanning trees*, Discrete Mathematics 244 (2002), no. 1-3, 351-373, https://doi.org/10.1016/S0012-365X(01)00095-4.
5. S. Burcu Bozkurt, *Upper bounds for the number of spanning trees of graphs*, Journal of Inequalities and Applications 2012 (2012), Article 269, https://doi.org/10.1186/1029-242X-2012-269.
6. Shaohan Xu, Kexiang Xu, and Ivan Damnjanovic, *Maximum number of spanning trees and connectivity: Graphs with a prescribed order and diameter*, Discussiones Mathematicae Graph Theory 46 (2026), 507, https://doi.org/10.7151/dmgt.2614 (arXiv:2512.12308v1).
7. Shaohan Xu, Ivan Damnjanovic, and Kexiang Xu, *Maximum number of spanning trees in bipartite graphs with a prescribed order and diameter*, Chaos, Solitons & Fractals 213 (2026), 119387, https://doi.org/10.1016/j.chaos.2026.119387 (arXiv:2609.15502v1).
8. Zackary Loevseth, *Maximum spanning-tree counts of K4-free graphs of diameter three*, HexagonMath 2612.09513v1 (2026), https://hexagonmath.org/2612.09513v1.

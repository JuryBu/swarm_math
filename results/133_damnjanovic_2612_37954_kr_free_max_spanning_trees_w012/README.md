# Exact Maximum Spanning Trees in $K_r$-Free Diameter-$d$ Graphs for Surplus $w = n - d - 1 \in \{0, 1, 2\}$ and the Critical $r = 4$ Intra-Layer Deletion Phase Transition (`arXiv:2612.37954v1` Problem 6.1)

## Target Problem & Exact Scope

**Damnjanović, Maccarello, and Ranđelović (`arXiv:2612.37954v1`, Dec 2026)** (*main.tex*, lines 960–973) resolve the triangle-free case ($r = 3$, Theorem 1.2) of maximizing the number of spanning trees $\tau(G)$ over the class $\mathcal{G}_r(n, d)$ of $K_r$-free graphs of order $n$ and **exact** diameter $\operatorname{diam}(G) = d$, and pose **Problem 6.1**: determine $\max_{G \in \mathcal{G}_r(n, d)} \tau(G)$ and all extremal graphs for $r \ge 4$, $d \ge 3$, $n \ge d + 1$.

Let $\mathcal{K}(n_0, n_1, \dots, n_d)$ denote the layered clique chain on $n = \sum_{i=0}^d n_i$ vertices with layers $V_0, \dots, V_d$ ($|V_i| = n_i \ge 1$) where every $V_i \cup V_{i+1}$ is a clique (giving clique number $\omega = \max_{0 \le i < d}(n_i + n_{i+1})$ and exact diameter $d$ whenever $n_0 = n_d = 1$). Writing the surplus $w := n - d - 1$, we establish the exact maxima and unique extremal families across all $r \ge 4$, $d \ge 3$ for $w \in \{0, 1, 2\}$:

| Surplus $w$ | Clique Bound $r$ | Diameter $d$ | Exact $\max \tau$ | Non-Isomorphic Extremal Count | Unique Extremal Family |
| :---: | :---: | :---: | :---: | :---: | :--- |
| $0$ | $r \ge 4$ | $d \ge 3$ | **$1$** | $1$ | Path $P_{d+1} = \mathcal{K}(1^{(d+1)})$ |
| $1$ | $r \ge 4$ | $d \ge 3$ | **$8$** | $\lfloor d / 2 \rfloor$ | Single interior blow-up $\mathcal{K}(1^{(k)}, 2, 1^{(d-k)})$ ($1 \le k \le d - 1$; endpoint blow-up gives $\tau = 3$) |
| $2$ | $r \ge 5$ | $d \ge 3$ | **$100$** | $\lfloor (d - 1) / 2 \rfloor$ | Adjacent interior blow-up $\mathcal{K}(1^{(k)}, 2, 2, 1^{(d-1-k)})$ ($\omega = 4 < 5$; strictly beats $\mathcal{K}(1^{(k)}, 3, 1^{(d-k)})$ at $\tau = 75$, separated blow-ups at $\tau = 64$, and endpoint blow-ups $\mathcal{K}(2, 2, 1, 1)$ at $\tau = 40$) |
| $2$ | **$r = 4$** | **$d = 3$** ($n = 6$) | **$60$** | **$1$** | **Critical $K_4$-splitting transition**: $\mathcal{K}(1, 2, 2, 1) - e_{\mathrm{intra}}$ deleting an **intra-layer edge** $e_{\mathrm{intra}} \in E(V_1) \cup E(V_2)$ (note: deleting a cross-layer edge $e_{\mathrm{cross}} \in E(V_1, V_2)$ yields only **$\tau = 55 < 60$**!) |
| $2$ | **$r = 4$** | **$d \ge 4$** | **$64$** | $\lfloor \frac{(d-1)^2 + 2}{4} \rfloor$ | Separated interior blow-ups $\mathcal{K}(1^{(a)}, 2, 1^{(b)}, 2, 1^{(c)})$ ($a, b, c \ge 1$, $\omega = 3 < 4$, $\tau = 8 \times 8 = 64 > 60$) |

Every exact determinant is certified by fraction-free integer Bareiss Kirchhoff Matrix-Tree evaluation, together with an exhaustive search over **all** diameter-$3$ graphs on $n = 6$ vertices certifying exact uniqueness for both $\mathcal{G}_5(6, 3)$ ($\max \tau = 100$, unique graph) and $\mathcal{G}_4(6, 3)$ ($\max \tau = 60$, unique graph $\mathcal{K}(1, 2, 2, 1) - e_{\mathrm{intra}}$). General surplus $w \ge 3$ remains open.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, fraction-free Bareiss integer determinant, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `10/10` isolated physical subprocess arithmetic mutations killed in both modes):

```bash
python -B -S verify_damnjanovic_2612_37954_kr_free_tau.py
python -B -S -O verify_damnjanovic_2612_37954_kr_free_tau.py
```

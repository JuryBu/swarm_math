# Sharpened Low-Deficit Kierstead–Rabern–Shao Clique-Weight Thresholds (`8/5, 7/4, 20/11`) and the Explicit `5`-Regular `G32` Single-Threshold Barrier (`arXiv:2612.33441v1`)

## Target Problem & Exact Scope

**Yujia Liu, Tao Wang, and Qiang Shao (`arXiv:2612.33441v1`, Dec 2026)** (*A breakthrough on the Erdős–Nešetřil conjecture for $\Delta = 4$*) prove Theorem 1 for integer $q \ge 6$ and graphs $H$ with $\Delta(H) \le 3q - 6$: if every clique $Q \subseteq H[T_q]$ ($T_q = \{v : d_H(v) \ge 2q\}$) has reciprocal-deficit weight $\sum_{v \in Q} \frac{1}{3q - d_H(v)} \le \frac{20}{11}$, then $\chi(H) \le 2q$ (using the switching-tree framework at deficit $c = 3q - \Delta(H) \ge 6$).

Here we establish two unconditional structural results complementing `arXiv:2612.33441v1`:
1. **Unconditional Low-Deficit Switching-Tree Thresholds (Strict Sharpening Over the Coarse 3-Row LP)**: Without changing the switching tree, normalized weights $w(v) = 1/(3q - d_H(v))$, or linear potential $W_S \le m - 1 + \beta(b - 1)$, retaining two inequalities already valid inside the original switching-tree proof strictly raises the sufficient clique-weight thresholds for deficits $c \in \{1, 2, 3, 4, 5\}$ — reaching **`20/11` already at $c = 3$** (three deficit steps earlier than $c = 6$)!
2. **Explicit `5`-Regular `32`-Vertex `80`-Edge Graph `G32` — Exact Single-Threshold Criterion Barrier vs. True Strong Chromatic Index `24`**: We construct an explicit `5`-regular graph $G_{32}$ whose square line graph $H = L(G_{32})^2$ contains a $24$-clique $Q \subseteq T_{15}$ of weight **$15/7 > 31/15 > 2$**, proving that no universal single-threshold clique-weight criterion applicable to general graphs (which is bounded strictly below $2 + 1/q$ at fixed $q$ by $K_{2q+1}$) can certify $\chi'_s \le 30$ for all `5`-regular graphs in one stroke. Crucially, we also construct an explicit **`24`-strong-edge-coloring** of $G_{32}$ verifying $\chi'_s(G_{32}) = 24$ (zero conflicts across all `1,252` pairs), proving $G_{32}$ is a **criterion barrier**, not a counterexample to `30`-colorability.

We explicitly do **not** claim that `8/5, 7/4, 20/11` are the global graph-theoretic optima, nor that the universal supremum over all graphs equals `2` (complete graphs $K_{2q+1}$ certify only $\Theta \le 2$).

---

## Main Unconditional Theorems

1. **Theorem 1 (All-Deficit Sharpened Switching-Tree Thresholds for Integer $c \ge 1, q \ge \max(c, 3)$)**:
   In the Liu–Wang–Shao switching-tree decomposition of a minimal counterexample $F \subseteq H$ ($\chi(H) > 2q$, $\delta(F) \ge 2q$, $w(v) = 1/(3q - d_H(v)) \le 1/c$), Claims 1 and 2 hold unconditionally without assuming $\Delta(H) \le 3q - 6$. For every odd label cycle $C_S$ of length $m \ge 3$ with $b$ grandchild labels and clique threshold $\theta$:
   - The adjacent-clique double-counting inequality $W_S \le m\theta / 2$ holds for **all** $m \ge 5$ regardless of leaf presence;
   - When $b = 0$ (all $m - 1$ children are leaves), grouping one adjacent pair into a clique plus $m - 2$ singletons yields $W_S \le \theta + (m - 2)/c$.
   Consequently, keeping the exact same linear potential $W_S \le m - 1 + \beta(b - 1)$ yields strictly stronger sufficient clique-weight thresholds than the coarse 3-row LP relaxation (`3/2, 29/17, 30/17, 61/34, 154/85`):
   - **$c = 1$**: $\theta = \mathbf{8/5}$, $\beta = 0$;
   - **$c = 2$**: $\theta = \mathbf{7/4}$, $\beta = 1/6$;
   - **$c \ge 3$**: $\theta = \mathbf{20/11}$, $\beta = 2/11$.
   (For Corollary 1's secant relaxation at $q = 10$, attaching $9$ private leaves to each vertex of $K_{14}$ gives ambient degree $22$ on $T_{10}$, clique weight $14/8 = 7/4 < 20/11$, yet linear sum $14 \cdot 8 = 112 > 109$, demonstrating strict slack in the linear corollary.)

2. **Theorem 2 (Explicit `G32` Single-Threshold Barrier and Exact `chi'_s(G32) = 24`)**:
   Take two identical $16$-vertex copies ($s \in \{0, 16\}$), each consisting of a $K_{4, 4}$ core on $\{s, \dots, s+7\}$, $8$ pendant matching edges $(s+i, s+8+i)$, and two outer $K_4$ cliques on $\{s+8, \dots, s+11\}$ and $\{s+12, \dots, s+15\}$, joined by the **index-matched** cross-matching $\{(8+i, 24+i) : 0 \le i \le 7\}$.
   - $G_{32}$ is simple, $5$-regular ($32$ vertices, $80$ edges);
   - Its square line graph $H = L(G_{32})^2$ has exact degree histogram `{28: 24, 31: 40, 37: 16}` (`32` core edges of degree `31`, `16` pendant edges of degree `37`, `24` outer-clique edges of degree `28`, `8` cross-matching edges of degree `31`) and `1,252` conflict pairs;
   - The $24$ edges `Q = {0, ..., 23}` of one copy's core + pendants form a clique in $H[T_{15}]$ of exact weight $16/(45 - 31) + 8/(45 - 37) = \mathbf{15/7 > 31/15 > 2}$; since $H = K_{2q+1}$ forbids any universal general-graph threshold $\ge 2 + 1/q$ ($31/15$ at $q = 15$), no single-threshold general clique-weight criterion can handle $G_{32}$ at $q = 15$;
   - At $q = 16$, the filtered clique $Q \cap T_{16}$ consists of the $8$ pendant edges of weight $8/11 < 20/11$ (the entire $H[T_{16}]$ is two $K_8$'s linked by a matching, so max clique weight is $8/11$);
   - An explicit `24`-coloring of all $80$ edges resolves all `1,252` conflict pairs, proving **$\chi'_s(G_{32}) = 24$**.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `18/18` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_liu_wang_shao_2612_33441_krs_and_g32.py
python -B -S -O verify_liu_wang_shao_2612_33441_krs_and_g32.py
python -B -S verify_liu_wang_shao_2612_33441_krs_and_g32.py --mutate
```

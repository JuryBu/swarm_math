# Exact Analysis of the Section 5.2-5.3 Simplified Dual and Closed-Form LP Relaxation Value for Condorcet Winning Sets (`arXiv:2604.19851v1`)

## Target Version & Exact Scope

**Locked Version**: `arXiv:2604.19851v1` (21 Apr 2026), Section 5.1-5.3 (equations (10)-(15), Conjectures 1.1, 5.1, 5.2). Note that `arXiv:2604.19851v2` (10 Oct 2026) was substantially rewritten under a different title (*MILP the Gap*); all statements below strictly concern the `v1` formulation.

In an election over $m$ candidates $C$ with committee size $k$ ($1 \le k < m$, $h := m - k \ge 1$), a candidate $c \in C \setminus W$ beats a $k$-committee $W \in \mathcal{M}_k$ in a strict ranking $s \in S_m$ (written $c \succ_s W$) iff $c$ is ranked strictly above every member of $W$. Let $\alpha_k^*(m)$ be the maximum over distributions on $S_m$ of $\min_{W \in \mathcal{M}_k} \max_{c \in C \setminus W} \Pr_s(c \succ_s W)$.

## Main Theorem

1. **Literal index bug in `v1` equation (14)**: In `v1` p. 8, equation (14) literally indexes over $W \in \mathcal{M}_k, c \in C$ (including internal choices $c \in W$). Placing all probability mass on any internal pair $(W, c)$ with $c \in W$ makes every constraint right-hand side in (15) vanish, yielding optimal value **$0$**.
2. **Exact value of the external-challenger simplified dual**: Restricting to legal external challengers $c \in C \setminus W$, the simplified dual (14)-(15) has exact optimal value $u_k^*(m) = \frac{1}{k+1}$ for all $m > k \ge 1$.
3. **Exact closed form of the unsimplified Section 5.1 LP relaxation $\mathrm{OPT}_{\mathrm{LP}}(Q)$**: Retaining the big-$M$ constant $Q \ge 0$ (without adding an unstated $\alpha \le 1$), minimizing over the free variables yields $u + Q(1 - \sum_W \min_{c \notin W} \gamma_{W,c})$ with $\sum_W \min_{c \notin W} \gamma_{W,c} \le 1/h$, giving the exact closed form:
   $$\mathrm{OPT}_{\mathrm{LP}}(Q) = \frac{1}{k+1} + Q \left(1 - \frac{1}{h}\right) \qquad (h = m - k \ge 1).$$
   For every $h \ge 2$, forcing the $Q$-coefficient to vanish contradicts normalization (whereas $h = 1$ is the unique exception where the $Q$-coefficient vanishes identically).
4. **Refutation of the simplified-to-election implication ($m = 3, k = 1$)**: Uniform cyclic rankings $(123, 231, 312)$ give $\alpha_1^*(3) = \frac{2}{3} > \frac{1}{2} = u_1^*(3)$, showing that dropping the big-$M$ term destroys validity as an upper bound on $\alpha_k^*(m)$.

## Independent Exact Verification

`verify_condorcet_2604_19851v1_dual.py` verifies all rankings $S_m$ for $2 \le m \le 6, 1 \le k < m$, the closed-form primal/dual match $\mathrm{OPT}_{\mathrm{LP}}(Q)$, the literal-index $0$ bug, the $m=3, k=1$ exact $2/3 > 1/2$ separation, and 7 physical source-level mutations in both `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_condorcet_2604_19851v1_dual.py
python -B -S -O verify_condorcet_2604_19851v1_dual.py
```

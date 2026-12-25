# Sharp CFSG-Free Harmonic-Order Bounds $1200/337$ and $7200/1961$ for Finite Groups with $A_5$ or $S_5$ Quotients (`arXiv:2612.36923v1`)

## Target Problem & Exact Scope

**Mehmood (`arXiv:2612.36923v1`)** (*manuscript_nonsolv-hm-v1.tex*, lines 145–153, 301–302, 351–359, 384–412, 526–528, 562–564) studies the harmonic mean of element orders $h(G) = |G| / m(G)$ where $m(G) = \sum_{g \in G} 1/o(g)$ for finite nonsolvable groups. For groups $G \neq A_5$ admitting an $A_5$-quotient, the general bound in the paper yields $3600/1063$, while the sharper value $1200/337$ is verified computationally only for $|G| \le 1500$.

We establish a completely **CFSG-free**, elementary proof of the exact sharp lower bounds and complete equality classifications for all finite groups with nontrivial solvable radical $R(G) \neq 1$ and quotient $A_5$ or $S_5$ (explicitly **not** claiming the third-smallest value among all nonsolvable groups, as other simple quotients remain separate):

1. **Reduction to Minimal Elementary Abelian Quotient Kernel**:
   - For any normal subgroup $K \trianglelefteq G$, $m(G) = |K| m(G/K) - \sum_X \delta(X)$ with $\delta(X) = \sum_{y \in X}(1/e - 1/o(y)) \ge 0$ strictly positive whenever $K \neq 1$. Passing to $G/M$ for a maximal proper $G$-normal subgroup $M < R(G)$ yields an elementary abelian $p$-group minimal normal subgroup $N = R(G/M)$ of order $r = p^a$.
   - The target bound $h(G) \ge 1200/337$ reduces to normalized deficit $\sum \delta / r \ge 187/60$ (since $m(A_5) = 599/30$).
2. **Exact Deficit Dichotomy & Explicit Sylow Transfer Retraction**:
   - **Odd prime $p$**: Every involution in $A_5$ lifts to an involution $t$ (via $y^p$). The Klein four-group blocks $T = -I$, so $|N^T| \ge p$ and every involution coset contributes deficit at least $(1 - 1/p)^2 r / 2 \ge 2r/9$; combined with the identity coset deficit $(r-1)(1-1/p) \ge 4r/9$, total deficit is at least $34r/9 > 187r/60$.
   - **Characteristic $2$, nontrivial action**: The action of $A_5$ is faithful; two conjugate involutions whose product has order $5$ satisfy $\operatorname{rank}(TU - I) \ge 4$ over $\mathbb{F}_2$ (since $\operatorname{ord}_5(2) = 4$), forcing $\dim N \ge 4$ and $\operatorname{rank}(T - I) \ge 2$ for every involution. Any coset lift equation $(vg)^2 = (I+T)v + w_0$ has at most $r/4$ solutions, giving total deficit at least $(15/32 + 15 \cdot 3/16) r = 105r/32 > 187r/60$.
   - **Central kernel ($N = C_2 = \langle z \rangle$) & Equality**: Odd-order cosets plus identity yield exact deficit $187/30 = (187/60)r$. Equality forces all $15$ involution cosets to consist exclusively of involutions, making the Sylow $2$-subgroup $P$ (preimage of $V_4$) elementary abelian of order $8$. The explicit group transfer $V: G \to P$ satisfies $V(z) = z^{[G:P]} = z^{15} = z$; composing with any linear functional $P \to C_2$ nonzero on $z$ yields a direct-product retraction $G \cong C_2 \times A_5$, without invoking Schur multipliers or extension tables.
3. **Sharp $S_5$-Quotient Extension ($7200/1961$)**:
   - Letting $H$ be the index-$2$ preimage of $A_5$, $R(H) = R(G) = N$ inherits the exact same normalized deficit $\ge 187|N|/60$ on $H$, while odd cosets contribute $\ge 0$. Since $m(S_5) = 179/5$, we obtain $h(G) \ge 120 / (179/5 - 187/60) = 7200/1961$, with equality if and only if $H = C_2 \times A_5$ and every transposition lifts to an involution, yielding $G = [H,H]\langle s \rangle \times N \cong C_2 \times S_5$.

---

## Independent Verification

Run in standard-library Python 3.9+ (exact permutation order distributions for $A_5, S_5, A_6$, exact rational harmonic means $1200/337, 7200/1961, 2700/761$, exhaustive odd-prime and $\mathbb{F}_2^4$ affine-lift verification, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `11/11` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_mehmood_2612_36923_sharp_bounds.py
python -B -S -O verify_mehmood_2612_36923_sharp_bounds.py
```

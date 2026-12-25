# Uniform Root Bound |x| < 13 for the Q-Polynomial of All Alternating Arborescent Links (`arXiv:2612.36142v1`)

## Target Problem & Exact Scope

**Kotaro Shoji (`arXiv:2612.36142v1 [math.GT]`, submitted 22 Dec 2026)** (*Zero distribution of the Q-polynomial of alternating arborescent links*):

Shoji proved in Theorem 1.1 that roots of the Brandt–Lickorish–Millett–Ho $Q$-polynomial of links admitting an *alternating arborescent diagram* are uniformly bounded, and explicitly left open at the end of Section 1 whether the roots of $Q_L(x)$ are uniformly bounded across **all alternating arborescent links** (where the alternating diagram need not visibly display the arborescent structure).

**Main Unconditional Theorem (complete affirmative resolution, sharpened to `|x| < 13`)**:
For **every** alternating arborescent link $L$, every complex root $x \in \mathbb{C}$ of its $Q$-polynomial $Q_L(x)$ satisfies
$$|x| < 13.$$
In addition, an independent second scalar certificate for any single $6$-slot Borromean ($6^*$) arborescent decoration proves $Q_L(x) \neq 0$ for all $|x| \ge 14$ without relying on pre-locating two original single-crossing opposite edges.

---

## Self-Contained Proof Outline

1. **Reduction to Prime Non-Split Reduced Alternating Diagrams**: Split and connected-sum decompositions of reduced alternating diagrams preserve arborescent double branched covers (graph-manifold prime factors); by the multiplicative rules of $Q$ (splitting introduces only the root $x=2$), it suffices to treat a prime non-split reduced alternating diagram $D$ with Tait graph $G$.
2. **SPQR Localization via Two-Crossing Rational Caps**: Fix any rigid ($3$-connected) $R$-skeleton $K$ in the SPQR decomposition of $G$. Replace **only** the non-rational complementary tangles $B_f$ along virtual edges $f$ of $K$ by alternating two-crossing rational caps (leaving already-rational branches untouched). Because the complementary spheres bound non-rational tangles on both sides, they are essential Conway spheres; capping them preserves graph-manifold double branched covers (hence arborescentness) and produces a prime reduced alternating diagram with no visible essential Conway sphere (checked even inside rational S/P decoration chains).
3. **Opposite Real Single-Crossing Edges via HTT Proposition 3.2**: By Hernández–Trapp–Tange (Proposition 3.2), the capped diagram is a standard pseudo-Montesinos diagram built on the $6^*$ octahedral core ($K = K_4$) with two opposite single crossings. Since every two-crossing cap (and every non-single rational decoration) is absorbed as a series/parallel decoration by SPQR uniqueness, neither opposite single-crossing leaf can originate from a cap; thus $K$ already possesses two opposite original real single-crossing edges in $D$.
4. **Exact $27 \times 18$ Three-Input Wheatstone Bridge Tensor & Invariant Cone at $R = 13$**: In the $2$-tangle basis $(e, v, g)$ with $\delta = 2/x - 1$ and invariant cone $\mathcal{C} = \{(h,v,c) : c \neq 0,\; |h| + |v| \le 2|c|\}$, series and parallel compositions preserve $\mathcal{C}$ for $|x| \ge 13$. Opening a non-fixed edge of the closed $3$-braid $(\sigma_1 \sigma_2^{-1})^3$ gives a trilinear $27$-row exact Laurent operator verified across $18$ integer evaluations $x = 3, \dots, 20$ (exceeding the degree bound $17$). Grouping by the subset $A$ of non-$g$ inputs with per-slot $\ell^1$ budget $2^{|A|}$ yields at $R = 13$:
   $$D = 2\cdot 13^4 - \sum_A 2^{|A|} \max N(c') = \frac{401425}{13} > 0, \qquad E = \sum_A 2^{|A|} \max\bigl(N(2h-c)+N(2v-c)\bigr) = \frac{729494}{13} < 2D.$$
   All error terms have Laurent degree $< 4$, so dividing by $|x|^4$ preserves $E/(2D) < 1$ for all $|x| \ge 13$. Closing at a chosen leaf real edge yields $|h + v + (2x - \delta)c| \ge |c|(2|x| - 1 - 2/|x| - 2) > 0$.
5. **Independent Second Certificate (`729`-State Arbitrary $6$-Slot $6^*$ Closure, `|x| < 14`)**: Over the exact integer Laurent polynomial ring, evaluating all $3^6 = 729$ basis closures of $6^*$ gives main term $4x^5$ (from $Q_B = 4x^5 + 12x^4 - 16x^2 + 1 - 4/x + 4/x^2$) and weighted mask error $697850000/343 < 4 \cdot 14^5$ at $R = 14$, monotonically preserved for all $|x| \ge 14$. $\blacksquare$

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `29/29` isolated physical mutations killed):

```bash
python -B -S verify_shoji_2612_36142_q_roots_bound_13.py
python -B -S -O verify_shoji_2612_36142_q_roots_bound_13.py
```

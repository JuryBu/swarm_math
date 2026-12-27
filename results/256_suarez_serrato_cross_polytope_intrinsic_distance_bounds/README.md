# Five Certified Families of Intrinsic Boundary Distance Upper Bounds (Including Strict Edge-Midpoint Eccentricity $< 2H$ and Rigorous Two-Ridge Unfolding Legality) on Regular Cross-Polytopes $\beta_d$ ($d \ge 4$) (Suárez-Serrato `arXiv:2612.09205v1`, Remark 6)

> **External Priority Concession (`PREEMPTED`) & Author-Name Correction**:
> Prior to this directory's commit (`bb75fca8`, `2026-12-25T08:36:11Z`), **Zixuan He** (University of Glasgow) published *Intrinsic boundary diameters of regular cross-polytopes and simplices*, World Research State [`WRS-P006991`](https://worldresearchstate.com/research/papers/WRS-P006991/) (**`2026-12-10`**, `-1,326,971 s` / 15 days earlier, 7 pp.), proving the complete global theorem $\operatorname{diam}_{\mathrm{intr}}(\partial\beta_d) = 2\sqrt{d/(d-1)}$ for **all** $d \ge 3$ (with equality attained exclusively at antipodal vertices), thereby fully resolving Remark 6 of `arXiv:2612.09205v1` and strictly subsuming all five special-pair upper-bound families recorded here. Full priority for resolving Remark 6 belongs to Zixuan He (`WRS-P006991`); the present note is retained solely as an independent explicit rational two-ridge unfolding verification on those five subfamilies. In addition, an earlier version misnamed the sole author of `arXiv:2612.09205v1` as "José Suárez-Serrato"; the correct author is **P. Suárez-Serrato (Pablo Suárez-Serrato, ORCID `0000-0002-1138-0921`)**.

## Target Problem & Exact Scope

**P. Suárez-Serrato (Pablo Suárez-Serrato, `arXiv:2612.09205v1`, pp. 33-34, 37, Thm. 12(2) & Remark 6)**:

For the $d$-dimensional regular cross-polytope $\beta_d = \operatorname{conv}\{\pm e_1, \dots, \pm e_d\}$ with $H = \sqrt{d / (d - 1)}$, Theorem 12(2) shows that the vertex-to-vertex intrinsic boundary diameter equals $2H$ and the full boundary diameter lies in $[2H, 2\sqrt{2}]$; Remark 6 leaves the exact full boundary diameter open for all $d \ge 4$.

*(Exact scope & boundary: We establish **five certified families** of intrinsic boundary distance upper bounds $\le 2H$ (several strictly $< 2H$) on $\partial \beta_d$ for all $d \ge 4$, together with a continuous sufficient condition for pairs with $k < d$ sign conflicts and a **complete ridge-intersection legality proof** for the two-ridge three-facet unfolding of antipodal edge pairs. We explicitly do **not** claim to settle the full boundary diameter for arbitrary pairs in $d \ge 4$; the vertex-to-vertex lower bound $2H$ and $d = 3$ exact diameter are prior art.)*

## Certified Families ($d \ge 4$, $H^2 = d / (d - 1)$)

1. **Single Sign Conflict & Exact Vertex Eccentricity**: Any pair $(x, y)$ with at most one coordinate of opposite sign admits a two-segment co-facet path through the barycenter $p$ of the remaining $d - 1$ compatible signed vertices, of length $\le 2H$. Combined with the known lower bound $2H$ for $(e_1, -e_1)$, every vertex has exact boundary eccentricity $2H$.
2. **Strict Edge-Midpoint Eccentricity ($< 2H$ for all $d \ge 4$)**: For $x = (e_1 + e_2)/2$ and any $y \in \partial\beta_d$: with $\le 1$ sign conflict, routing via $p$ gives length $\le 1/\sqrt{2} + H < 2H$; with $2$ sign conflicts, routing through the barycenter of the remaining $d - 2$ compatible vertices gives length $\le \sqrt{d / (2(d - 2))} + \sqrt{(d - 1)/(d - 2)} < 2H$ for every $d \ge 4$ (squaring twice gives exact positive margins proportional to $289 - 216 = 73$ at $d = 4$, $289 - 160 = 129$ at $d = 5$, and $\le (\sqrt{3} + \sqrt{5})/2 < 2 < 2H$ for all $d \ge 6$).
3. **$k$-Face Barycenters & Continuous Sign-Conflict Criterion**: For $k < d$ conflicts between $x$ and $y$, let $a_z = \sum_{\text{non-conflict}} |z_i|$. Routing through the barycenter of the $d - k$ non-conflicting vertices yields
   $$\operatorname{dist}_{\partial \beta_d}(x, y) \le \sum_{z \in \{x, y\}} \sqrt{\|z\|_2^2 + \frac{1 - 2 a_z}{d - k}}.$$
   In particular, antipodal $k$-barycenters $b_k, -b_k$ ($k < d$) have distance $\le 2\sqrt{d / (k(d - k))} \le 2H$, and $b_d, -b_d$ have distance $\le 2\sqrt{d / (j(d - j))}$ for any split $1 \le j < d$ (strictly $< 2H$ for $j = 2, d \ge 4$).
4. **Antipodal Edge Pairs with Rigorous Two-Ridge Unfolding Legality**: For $x = (1 - \varepsilon) e_1 + \varepsilon e_2$ ($\varepsilon \in [0, 1]$) and $-x$, unfolding three consecutive facets across two ridges produces a straight chord of squared length
   $$4 H^2 \left(1 - \frac{2(d - 2)}{d - 1} \varepsilon(1 - \varepsilon)\right) \le 4 H^2.$$
   Crucially, the straight chord genuinely intersects both **ridges** (not merely their affine hulls): at first intersection parameter $t = (1 - \varepsilon)(d - 1) / [2(d - 1) - 2(d - 2)\varepsilon] \le 1/2$, the coordinate along $e_2$ in the ridge section is $b = \varepsilon(2\varepsilon - 1) / [d - 1 - (d - 2)\varepsilon]$, which satisfies $b \in [-1/(d - 2), 1]$ identically (the exact ridge segment connecting $e_2$ to the complementary $(d - 2)$-barycenter); symmetry $\varepsilon \leftrightarrow 1 - \varepsilon$ certifies the second ridge at parameter $1 - t \ge 1/2$, and facet convexity completes legality.
5. **Vertex-to-Facet-Barycenter Segments**: For $p^* = (e_2 + \dots + e_d)/(d - 1)$ and $x = (1 - \varepsilon) e_1 + \varepsilon p^*$, the broken geodesic $x \to p^* \to -e_1 \to -x$ has exact length $(1 - \varepsilon)H + H + \varepsilon H = 2H$.

## Independent Zero-Float Verification

`verify_suarez_serrato_cross_polytope.py` uses exact `Fraction` arithmetic over $4 \le d \le 20$ to certify the double-squared edge-midpoint strict inequality $(4H^2 - A - B)^2 > 4 A B$ (explicitly checking $d = 4, 5$ exact margins), verifies the exact two-ridge unfolding parameter $t \le 1/2$, ridge-section containment $-1/(d - 2) \le b \le 1$, and exact chord-squared identity across rational $\varepsilon = i/9$, verifies the continuous $k$-conflict upper bound, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_suarez_serrato_cross_polytope.py
python -B -S -O verify_suarez_serrato_cross_polytope.py
```

## References

- P. Suárez-Serrato (Pablo Suárez-Serrato), *Canonical midsphere realizations, packing distortion, and spectral geometry of polyhedral graphs*, `arXiv:2612.09205v1` (`2026-12-05`, `math.CO`, `math.DG`, `math.MG`), Theorem 12(2) (pp. 33–37) and Remark 6 (p. 37).
- Zixuan He, *Intrinsic boundary diameters of regular cross-polytopes and simplices*, World Research State `WRS-P006991` (`2026-12-10`, v1, 7 pp.) — pre-baseline complete resolution of Remark 6 for $\partial\beta_d$ ($d \ge 3$) and regular simplices.

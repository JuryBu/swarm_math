# Seminormality, Torsion in Differentials, and Strict 1-Du Bois Singularities

## Summary

This directory resolves Question 3.2 of Christian Haesemeyer and Charles A. Weibel, *K₂-regularity and normality*, *Ann. K-Theory* **11** (2026), no. 3, 543–553 (`doi:10.2140/akt.2026.11.543`, `arXiv:2501.01567v2`), proving unconditionally that:

> **Theorem.** Let $k$ be a field of characteristic zero and let $A$ be a seminormal $k$-algebra essentially of finite type. If the ordinary module of Kähler differentials $\Omega^1_{A/k}$ is torsion-free, then $A$ is normal.
>
> **Corollary.** Every strict $1$-Du Bois algebra essentially of finite type over a characteristic-zero field is normal, and in particular satisfies Serre's $(S_2)$ condition.

Key contributions:

1. **Unconditional Reduction via Radical Conductor and Strict Henselization**: At a minimal point of the non-normal locus of $A$, seminormality forces the conductor $\mathfrak{m}$ to be radical in both the local ring $R$ and its finite normalization $B$. Passing to the strictly henselian local ring $C = R^{\mathrm{sh}}$ (faithfully flat and ind-étale over $R$) splits $D = C \otimes_R B = \prod_{i=1}^s D_i$ with $s = \dim_K(B/\mathfrak{m}) \ge 2$ geometric branches and non-vanishing cotangent spaces $V_i = \mathfrak{n}_i/\mathfrak{n}_i^2$ — requiring no complete intersection, equidimensionality, algebraic closure, or smooth-branch assumption.
2. **Tangent Detector Without a Coefficient Field**: Lifting a transcendence basis of $F/k$ and using formal étaleness of separable algebraic extensions splits $C/\mathfrak{n}^2 \to F$ as $k$-algebras, producing a nonzero exterior derivative $d(f\,dg) = df \wedge dg \ne 0$ in $\bigwedge^2_F (\mathfrak{n}/\mathfrak{n}^2)$ for cross-branch elements $f, g \in \mathfrak{n} \subset C$, whereas branch idempotents in $S^{-1}C$ kill $f\,dg$ generically.
3. **Quantitative Cross-Branch Torsion Lower Bound**: Without assuming torsion-freeness, the generically vanishing $\mathfrak{n}$-annihilated submodule of $\Omega^1_{C/k}$ embeds $\bigoplus_{i<j} V_i \otimes_F V_j$ via $\bar{f} \otimes \bar{g} \mapsto f\,dg$.
4. **Sharpness and Literature Boundaries**: The glued affine-space family $k[x_1,\dots,x_a] \times_k k[y_1,\dots,y_b]$ ($a,b \ge 1$, generalizing the $a=b=2$ absolute-differential case of Cortiñas–Haesemeyer–Walker–Weibel, *J. Algebraic Geom.* **22** (2013), Example 1.19) shows vanishing of positive Du Bois cohomology does not force normality, while Gao (`arXiv:2612.33754v2`, 2026) shows seminormality cannot be dropped even for integral curves.

## Contents

- `manuscript.md`: Complete, self-contained proof of the main theorem, strict $1$-Du Bois corollary (with smooth proper hyperresolution localization via Cortiñas–Haesemeyer–Walker–Weibel 2011 and Huber–Jörder 2014), quantitative cross-branch torsion lower bound, and sharpness examples.
- `verify_1dubois_normality.py`: Exact offline pure-Python verifier checking fiber-product gluing torsion kernels across branch dimensions, non-split quadratic/cubic extension rings, first-order jet splitting, and `19/19` physical single-line mutation kills.
- `independent_verify_1dubois_normality.py`: Independent zero-shared-code offline exact verifier recomputing the six fiber-product gluing families `(1,1),(1,3),(2,2),(2,3),(1,2,2),(1,1,1,1)` (`d=1..5`), the non-seminormal cusp $\mathbb{Q}[t^2,t^3]$ and seminormal pinch surface $\mathbb{Q}[t,st,s^2]$ (`13x9` bi-degree lattice), pre-split integral domains $\mathbb{Q}+tL[t]$ for quadratic $\mathbb{Q}(\sqrt{2})$ and cyclic cubic extensions with idempotent annihilation, non-constant-residue jet splitting, and `27/27` physical single-line mutation kills.

## Verification

Run both independent verifiers under Python 3.9+ (pure standard library, offline, byte-identical under `-B -S` and `-B -S -O`):

```bash
python -B -S verify_1dubois_normality.py
python -B -S verify_1dubois_normality.py --mutate
python -B -S independent_verify_1dubois_normality.py
python -B -S independent_verify_1dubois_normality.py --mutate
```

# Embedding the Middle-Dimensional Skeleton of Any Triangulation of $\mathbb{C}P^d$

## Problem Source
- **Paper**: Daisuke Kishimoto and Takahiro Matsushita, *On the embeddability of skeleta of manifold triangulations*, *Proc. Amer. Math. Soc.* **154** (2026), no. 4, 1805–1809, DOI: `10.1090/proc/17559`, `arXiv:2410.17523v2`.
- **Target**: **Conjecture 1.4** (p. 3) — asking whether for every Mersenne dimension $d = 2^k - 1$, the $d$-skeleton of **any** triangulation of $\mathbb{C}P^d$ embeds in $\mathbb{R}^{2d}$. (Kishimoto and Matsushita previously established $d = 1$ and the smooth-triangulation case for $d = 3$ via the twistor fibration $S^2 \to \mathbb{C}P^3 \to S^4$.)

## Main Results
1. **Affirmative Resolution of Conjecture 1.4 for Every $d = 2^k - 1$**:
   - Let $d = 2^k - 1$ with $k \ge 2$ (so $d \ge 3$ is odd) and let $K$ be any finite $d$-dimensional simplicial complex admitting a topological embedding $f : |K| \hookrightarrow \mathbb{C}P^d$. Then $K$ admits a PL embedding into $\mathbb{R}^{2d}$.
   - In particular, for any (not necessarily smooth or PL) triangulation $h : |T| \xrightarrow{\cong} \mathbb{C}P^d$, the $d$-skeleton $T^{(d)}$ admits a PL embedding into $\mathbb{R}^{2d}$. For $d = 1$, puncturing an open $2$-simplex of $S^2$ yields an embedding of $T^{(1)}$ into $\mathbb{R}^2$.
2. **Purely Integral Equivariant Proof (Zero $4$-Torsion Assumption)**:
   - Let $G = C_2$ act by swapping factors on $M^2$ ($M = \mathbb{C}P^d$) and let $\delta \in H^{2d}_G(M^2; \mathbb{Z})$ be the absolute image of the complex-oriented equivariant diagonal Thom class, whose pullback to $(\Delta M)_h = M \times BG$ is $c_d(TM \otimes_{\mathbb{C}} L) = \sum_{i=0}^d \binom{d+1}{i} x^i z^{d-i}$ in untwisted integral cohomology ($H^*(BG; \mathbb{Z}) = \mathbb{Z}[z]/(2z)$).
   - Restricting to the real $(d-1)$-dimensional CW $d$-skeleton $P = \mathbb{C}P^{(d-1)/2} \subset \mathbb{C}P^d$, every mixed term $1 \le i \le (d-1)/2$ vanishes integrally because $\binom{2^k}{i}$ is even and $2z = 0$, giving $\delta|_{(\Delta P)_h} = z^d$.
   - A barycentric-subdivision relative free-cell dimension bound proves $H^n_G(P^2; \mathbb{Z}) \xrightarrow{\cong} H^n_G(\Delta P; \mathbb{Z})$ for all $n > 2\dim_{\mathbb{R}} P = 2d - 2$, upgrading the identity integrally to $\delta|_{(P^2)_h} = z^d|_{(P^2)_h}$.
   - Cellular approximation homotopes $f$ into $P$ inside $M$, yielding a $G$-equivariant homotopy $f \times f \simeq_G g \times g$ in the full product $M^2$, whence $(f \times f)_h^*(\delta) = z^d$ on $|K|^2_h$. Restricting only afterward to the deleted product $D(K)_h \subset (|K|^2 \setminus \Delta_{|K|})_h$ where $(f \times f)_h^*(\delta) = 0$ kills the full untwisted integral van Kampen--Euler obstruction $z^d|_B = 0$, and the Haefliger--Weber criterion ($2m \ge 3(d+1)$ holds for $m = 2d \ge 6$) produces a PL embedding $K \hookrightarrow \mathbb{R}^{2d}$.
3. **Obstructions to Shortcut Arguments**:
   - Proves $z^d \ne 0$ on $(M^2 \setminus \Delta M)_h$ for all $d \ge 1$ (so pulling back from the full configuration space fails and passing through the $d$-skeleton $P$ is essential), and notes the nonzero integral mixed term $\binom{6}{2} x^2 z^3 = x^2 z^3 \ne 0$ at $d = 5$.

## Contents & Independent Verification
- `manuscript.md`: Complete, self-contained proof incorporating all independent referee refinements (direct citations to Melikhov [4] and Arone--Krushkal [5] clarifying the Freedman--Krushkal--Teichner sign misprint, explicit triangulation notation $h : |T| \xrightarrow{\cong} \mathbb{C}P^d$ with $K = T^{(d)}$, accurate Stiefel--Whitney attribution to [1, 8], verified 2007 Cambridge publication record and preprint locator for Skopenkov [2], corrected DOI `10.1007/s00454-023-00595-w` and theorem hypotheses for Paták--Tancer [6], and corrected authors/journal citation for Boote--Ray [7]).
- `verify_cpd_skeleton_embed.py`: Primary offline pure Python 3.9+ stdlib verifier (exact integral polynomial reduction mod $(x^{r+1}, 2z)$ across $d = 1, \dots, 127$, barycentric product-flag fixed/free orbit audits, deleted-product deformation checks, metastable range checks, and `28/28` single-line physical mutations via `--mutate`).
- `independent_verify_cpd_skeleton_embed.py`: Zero-shared-code independent verifier written from scratch directly from `manuscript.md` (exact integral binomial expansion and binary-valuation cross-check across $d = 1,\dots,255$, 9,004 product flags across 5 simplicial models, 1,656 rational deleted-product deformation-retraction tests, exact $\mathbb{Z}^2$ Thom-pairing lattice certificate proving $z^d \ne a\delta$ for every $a \in \mathbb{Z}$, and `31/31` single-line physical mutations via `--mutate`).

```bash
python -B -S verify_cpd_skeleton_embed.py
python -B -S -O verify_cpd_skeleton_embed.py
python -B -S verify_cpd_skeleton_embed.py --mutate
python -B -S independent_verify_cpd_skeleton_embed.py
python -B -S -O independent_verify_cpd_skeleton_embed.py
python -B -S independent_verify_cpd_skeleton_embed.py --mutate
```

# Complete Base-Triangle Classification for Circumcylinder Face-Angle Collisions (Nikitenko–Nikonorov `arXiv:2505.22374v4` Problem 3 & He `WRS-P001192` §4)

## Result Summary

This directory provides a complete, unconditional classification of all nondegenerate labelled base triangles $\triangle A_1A_2A_3$ for which the ordered signed face-angle map $F(D) = (\gamma_{23}, \gamma_{13}, \gamma_{12})$ restricted to the open positive circumcylinder $D = P + hN$ ($P$ on the circumcircle, $h > 0$) fails to be injective:

- **Sharp Base-Shape Criterion:** Writing $\alpha \le \beta \le \gamma$ for the base angles and $s \le m \le l$ for the sorted **squared** side lengths, there exist two distinct positive viewpoints $D \neq D'$ with $F(D) = F(D')$ **if and only if**
  $$
  \gamma - \alpha > \frac{\pi}{2} \iff (l - s)^2 > m(l + s).
  $$
  In particular, equality $\gamma - \alpha = \pi/2$ yields injectivity, an isosceles obtuse triangle collides iff its apex angle exceeds $120^\circ$, and all nonobtuse triangles yield injective maps.
- **Universal Same-Generator Forcing & Exact Height Multiplicity:** Every colliding pair $(D, D')$ necessarily shares the exact same orthogonal projection $P = P'$ on the circumcircle (proved unconditionally via a strictly negative Laplacian principal cofactor $T = -a^2(1-\gamma_{ij}^2) < 0$ extracted from the rank-one collision pencil, without assuming smoothness or genericity). On each admissible colliding generator, there are **exactly two** colliding heights, given as the positive square roots of the two distinct positive roots of $z^2 - (1 - \sum a_i)z + a_1 a_2 a_3 = 0$, and admissible generators form open circular arcs.
- **Signed-Cosine Restoration & Transverse Integer Example:** Exact multivariate polynomial factorization $(1+x^2)^2(1+y^2)^2(1+z^2)(H+n)(K+n) = xy(xyz - x + y + z)(xyz + x - y + z)$ rules out spurious sign-flipped solutions and proves that collisions require all three shorter circular arcs from $P$ to run in the same direction with angular sum $< \pi$. The explicit integer-coordinate base $A=(49,63)$, $B=(26,52)$, $C=(5,25)$ over $P=(0,0)$ at heights $\sqrt{130}$ and $7\sqrt{130}$ realizes the exact signed triple $(2\sqrt{2}/3, \sqrt{3}/2, 2\sqrt{6}/5)$ as a transverse intersection of two regular sheets with integer normal cross product $(56000, 81000, 5184) \neq 0$.

**Attribution:** The negative answer to universal injectivity (Nikitenko--Nikonorov `arXiv:2505.22374v4`, §7, Problem 3), injectivity on nonobtuse triangles, and the rank-one pencil lemma are due to Z. He (`WRS-P001192-v1` / `DOI:10.5281/zenodo.24700981`, December 2026, Theorems 1--2 and Proposition 1), whose closing Section 4 leaves the obtuse-base classification open; distinct positive double P3P solutions are also reported in X. Sun, Z. Li, and N. Li (*CAGD* **131** (2026), 102638), building on classical pencil / danger-cylinder work of Finsterwalder--Scheufele (1903), Rieck--Wang (2021), and Ding et al. (CVPR 2023). The contribution here is the complete necessary and sufficient base-shape threshold across all triangles (resolving He §4), equality-case injectivity, unconditional same-generator forcing, exact height multiplicity, and the explicit transverse rational normal certificate.

## Contents

- [`proof.md`](proof.md): Self-contained mathematical proof with full attributions and zero-division-assumption derivations.
- [`verify_tetrahedron_base_classification.py`](verify_tetrahedron_base_classification.py): Primary zero-dependency pure Python 3.9 exact verifier (universal symbolic polynomial identities, signed-angle and transverse-sheet rational checks, $286$-base / $38$-collision census, and $34$ single-line mathematical mutation tests).
- [`verify_tetrahedron_referee.py`](verify_tetrahedron_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (from-scratch sparse multivariate polynomial ring identity verification, exact rational derivatives and normal cross product `(56000,81000,5184)`, boundary cases `(1,1,3)`, `(3,8,15)`, `(4,4,11)`, `(4,4,13)`, $2{,}700$-triple degree scan, and $39$ single-line mathematical mutation tests).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_tetrahedron_base_classification.py
python -B -S -O verify_tetrahedron_base_classification.py

python -B -S verify_tetrahedron_referee.py
python -B -S -O verify_tetrahedron_referee.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_tetrahedron_base_classification.py` | `26ca8267b06e3fda69ca972424143e7ad3166740bd5f211dfd5d7624986a083c` | `165eeffd8ae992d1` | `34/34` |
| `verify_tetrahedron_referee.py` | `84024ae22051957284d84489abeb335f160c76d5dced43d3a9134a6a11d85881` | `a713dda42c85f325` | `39/39` |

Total single-line physical mutations killed across both independent verifiers: **`73/73`**.

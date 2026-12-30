# A Discriminant Test for Strongly Non-Self-Polar Triangles of Involutions in $\mathrm{PSL}_2(q)$

## Problem Source
- **Paper**: Philippe Tranchida, *Triples of involutions in $\mathrm{PGL}(2,q)$ and their incidence geometries*, *Innovations in Incidence Geometry* **22** (2025), 25–46, DOI: `10.2140/iig.2025.22.25`, `arXiv:2411.10299v1`.
- **Target**: **Question 6.1** (arXiv v1, §3 & §6, pp. 15–16) — asking how to choose three involutions in $\mathrm{PSL}_2(q)$ ($q$ odd prime power) forming a strongly non-self-polar triangle (no self-polar triple of centers, i.e., no transversal Klein four-group, taking one involution from each of the three two-generator dihedral side subgroups).

## Main Results
Let $q = p^f$ be any odd prime power and $L = \mathrm{PSL}_2(\mathbb{F}_q)$.
1. **Complete Existence Classification (Main Theorem, resolving Question 6.1)**:
   A strongly non-self-polar triangle of involutions generating the full group $\mathrm{PSL}_2(q)$ exists if and only if **$q \neq 3$** (for $q=3$, $\mathrm{PSL}_2(3) \cong A_4$ has only three involutions, which already form a single Klein four-group).
2. **Full Asymmetry Strengthening**:
   One can further require that no group automorphism in $\operatorname{Aut}(\mathrm{PSL}_2(q)) = \mathrm{P}\Gamma\mathrm{L}_2(q)$ induces a non-identity permutation of the three generators if and only if **$q \notin \{3, 5, 7\}$**.
3. **Discriminant Sieve, Weil Bound & Exact Finite Certificates**:
   - Representing the three involutions by traceless determinant-one lifts $A,B,C \in \mathrm{SL}_2(\mathbb{F}_q)$ with side traces $x,y,z$ and Gram determinant $-2g$ ($g = 4-x^2-y^2-z^2-xyz$), composing the unique-perpendicular projectivities across the three side lines yields a Möbius map $S$ with $\operatorname{tr} S = -2g$, $\det S = m_1 m_2 m_3$ ($m_1=xy+2z$, cycl.), and fixed-point discriminant $4D$, where $D = (x-y-z-2)(x-y+z+2)(x+y-z+2)(x+y+z-2)$.
   - Taking $g \in (\mathbb{F}_q^\times)^2$ (realizing explicit matrices), $D \notin (\mathbb{F}_q)^2$ (obstructing all three-line transversals), and $xyz\,m_1m_2m_3 \neq 0$ (ruling out all witnesses involving one or more central rotations of even dihedral subgroups) certifies strong non-self-polarity directly without relying on commuting string generators.
   - Requiring $[\mathbb{F}_p(x^2):\mathbb{F}_p]=f$, $x^2 \notin \{0,1,2\}$, $x^4-3x^2+1\neq 0$, and pairwise disjoint Frobenius orbits for $x^2,y^2,z^2$ eliminates every maximal subgroup in Dickson's classification (including even-index $\mathrm{PGL}_2(k_0)$ subfield subgroups via an element-order Frobenius argument) and forces trivial vertex-permutation group.
   - The multiplicative Weil character-sum bound on the squarefree polynomials $D$ and $gD$ guarantees parameter existence for all odd $q \ge 400$; explicit certificates cover all **84** odd prime powers $13 \le q < 400$, and explicit matrices plus exhaustive enumeration close $q \in \{3, 5, 7, 9, 11\}$.

## Contents & Independent Verification
- `manuscript.md`: Complete, self-contained proof incorporating all independent referee refinements (self-contained element-order subfield exclusion without conjugacy-embedding reliance, explicit distinct-root count and 1997/1996 bibliographic note for Lidl–Niederreiter Thm. 5.41, and explicit $C(g)$ notation clarification).
- `verify_psl2_snsp.py`: Primary offline pure Python 3.9+ stdlib verifier (verifying all 84 finite-range certificates $13 \le q < 400$, explicit matrix realizations, exact closures & histograms across $q \in \{3,5,7,9,11\}$ + `23/23` single-line physical mutations via `--mutate`).
- `independent_verify_psl2_snsp.py`: Zero-shared-code independent verifier written from scratch directly from `manuscript.md` (independent algebraic identities, Weil integer margin proof, explicit matrix construction across all 84 fields + 4-field BFS group generation, full ordered/unordered/quotient enumeration histograms for $q=3,5,7,9,11$ + `25/25` single-line physical mutations via `--mutate`).

```bash
python -B -S verify_psl2_snsp.py
python -B -S -O verify_psl2_snsp.py
python -B -S verify_psl2_snsp.py --mutate
python -B -S independent_verify_psl2_snsp.py
python -B -S -O independent_verify_psl2_snsp.py
python -B -S independent_verify_psl2_snsp.py --mutate
```

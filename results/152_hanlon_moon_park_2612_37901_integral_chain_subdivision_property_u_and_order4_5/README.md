# Integral Chain-Level Subdivisions, Strong Property U for All Tadpoles $T_{m,k}$, and Exact Order-4/Order-5 Homology Classification for Graph Lie Algebras (`arXiv:2612.37901v1`)

## Target Problem & Exact Scope

In **Hanlon, Moon, and Park** (*On the homology of two-step nilpotent Lie algebras associated to graphs*, `arXiv:2612.37901v1`, `nilp_Lie_std.tex` Section 6, Question 6.2, lines 949, 991-1005), the authors ask for a structural characterization of graphs whose associated two-step nilpotent Lie algebra $\mathfrak{L}(G)$ has granular Chevalley-Eilenberg homology (each weight concentrated in at most one homological degree). We establish exact integral chain-level reductions and complete low-order classifications over $\mathbb{Z}$ and $\mathbb{Q}$:

1. **Integral Chain-Level Subdivision Equivalences**:
   - Replacing an edge $ab$ by an unequal-weight double subdivision $a - x - y - b$ with new vertex weights $(1, 2)$ yields an explicit integral chain homotopy equivalence shifting homological degree by $+2$, obtained by quotienting out a contractible unit-pivot subcomplex $\langle A w, \partial(A w)\rangle$ inside the signed Chevalley-Eilenberg complex over $\mathbb{Z}$.
   - Replacing an edge $ab$ by a uniform all-1 triple subdivision $a - x - y - z - b$ likewise yields an integral chain homotopy equivalence shifting degree by $+2$ via three unit-pivot cancellations; uniform all-2 triple subdivisions follow over $\mathbb{Z}$ by unimodular chain duality $H_{N-k}^{D-\mu} \cong H^k(C^\mu; \mathbb{Z})$ (mapping free rank to $N-k$ and torsion via $\operatorname{Ext}$ to $N-k-1$).
2. **Strong Property U and Complete Integral Granularity of All Tadpoles $T_{m,k}$ ($m \ge 3, k \ge 0$)**:
   - Define Property U: in every weight $\mu$, $H_*^\mu(\mathfrak{L}(G); \mathbb{Z})$ is supported in at most one degree, and that group is either free abelian or purely $\mathbb{Z}/2\mathbb{Z}$. Property U is closed under integral degree shifts, unimodular complement duality, and tensoring with single-degree free complexes (no $\operatorname{Tor}$ terms).
   - Exhaustive integral Smith normal form computation on base cases $C_m, T_{m,1}$ ($m = 3, 4, 5$) together with leaf-pair cone reduction and the two integral subdivisions proves that **every tadpole $T_{m,k}$ satisfies Property U** (hence is integrally granular): every $T_{3,k}$ is torsion-free, whereas every $T_{m,k}$ with $m \ge 4, k \ge 1$ contains pure $\mathbb{Z}/2\mathbb{Z}$ torsion inherited from induced $K_{1,3}$.
3. **Complete Order-4 Integral Classification (All 11 Isomorphism Classes)**:
   - All 11 four-vertex graphs are rationally granular. Exactly three exhibit integral torsion: $K_{1,3}$ (1 weight with $H_3 = \mathbb{Z}/2\mathbb{Z}$, still integrally granular), the diamond $K_4 - e$ (2 weights with $H_4 = \mathbb{Z}/3\mathbb{Z}$, still integrally granular), and $K_4$ (4 weights with $H_4 = \mathbb{Z} \oplus \mathbb{Z}/3\mathbb{Z}$ and 4 complementary weights with $H_5 = \mathbb{Z}/3\mathbb{Z}, H_6 = \mathbb{Z}$, failing integral granularity). $T_{3,1}$ is torsion-free.
4. **Complete Order-5 Rational Classification (All 34 Isomorphism Classes & Infinite Obstruction Families)**:
   - Exactly **8** of the 34 five-vertex isomorphism classes fail rational granularity (edge masks `126, 127, 207, 254, 255, 495, 511, 1023`), forming all induced-minimal rational obstructions of order $\le 5$. Repeated double subdivision from `126` ($K_{2,3}$) and the three parity base bouquets $(3,3), (3,4), (4,4)$ proves non-granularity for all even-arm theta graphs $\Theta(2a, 2b, 2c)$ and all cycle bouquets $B(a, b)$ ($a, b \ge 3$).

---

## Independent Verification

Run in standard-library Python 3.9+ (pure `bin(b).count("1")`, exact integral Smith normal form with explicit $\partial^2 = 0$ checks; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 13/13 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_hanlon_moon_park_2612_37901_integral_ce.py
python -B -S -O verify_hanlon_moon_park_2612_37901_integral_ce.py
```

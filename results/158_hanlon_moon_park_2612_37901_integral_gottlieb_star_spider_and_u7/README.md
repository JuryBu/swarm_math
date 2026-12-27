# Integral Gottlieb-Wilson Star Torsion Formula, Leaf-on-Leaf Cone Over $\mathbb{Z}$, 3- vs 4-Arm Spider Separation, and Genuine 7-Vertex Unicyclic 3-Torsion (`arXiv:2612.37901v1`)

## Target Problem & Exact Scope

Complementing `Dir 152` on **Philip Hanlon, Alex Moon, and GaYee Park**, *On the Homology of 2-Step Nilpotent Lie Algebras Indexed by Trees* (`arXiv:2612.37901v1`, Section 6, Problems 6.1 and 6.2), we establish the complete integral ($\mathbb{Z}$) torsion spectrum of star graphs via the classical Gottlieb-Wilson inclusion-matrix diagonalization [2, 3], integral spider granularity over $\mathbb{Z}$ versus $\mathbb{Z}[1/2]$, and explicit 6- and 7-vertex chord-star / unicyclic torsion witnesses. *(Prior-art disclosure: prior to our commit, **Constantin Mihai-Valentin**, `mihai14feb/granular-trees-and-cycles`, 24 December 2026, independently proved field-level leaf-on-leaf reduction, non-granularity of $K_{1, 2p-1}$ over characteristic-$p$ fields, and absence of 3-torsion on $G_6 \cong C_3$ with three pendant leaves at one vertex. Our net-new contributions here are the integral/arbitrary-commutative-ring mapping-cone formulation, the complete prime-power torsion direct-sum formula for $K_{1, 2k-1}$ over $\mathbb{Z}$, the pure-$\mathbb{Z}$ separation between 3-arm and 4-arm spiders, and the exact Smith invariant factors `1^13, 2^4, 6^1` of the 7-vertex unicyclic graph $U_7$.)*

1. **Integral Leaf-on-Leaf Mapping Cone (Arbitrary Commutative Ring)**:
   - On a pendant path $0 - 1 - 2$ with $G' = G \setminus \{0\}$ and $G'' = G \setminus \{0, 1\}$, every weight $\mu_0 = 2$ strips $x_0, e_0$ and shifts degree by $+2$; for $\mu_0 = 1$, the contraction cross-differential $c$ is basis-surjective when $\mu_1 = 1$ (quasi-isomorphic to shifted $\ker c$ on $G''$) and basis-injective when $\mu_1 = 2$ (quasi-isomorphic to shifted $\operatorname{coker} c$ on $G''$). Quotienting out identity mapping cones proves leaf-on-leaf granularity inheritance over $\mathbb{Z}$ (and every commutative ring) without field splitting.
2. **Signed Star Differential & Exact Integral Gottlieb-Wilson Diagonalization (All Prime Torsion)**:
   - Fixing the slot basis for $h$ weight-1 leaves and center residual weight $t$, the signed Chevalley-Eilenberg differential carries uniform sign $(-1)^{h-1}$ independent of leaf index, reducing up to global row sign to the subset inclusion matrix $W_{h, t-1, t}^T$.
   - Calling $A = \{a_1 < \dots < a_i\} \subseteq \{1, \dots, h\}$ *admissible* if $a_j \ge 2j$, the upward sums $u_A^r = \sum_{S \supseteq A, |S| = r} S$ ($|A| \le \min(r, h-r)$) form an exact $\mathbb{Z}$-basis on which the raising operator acts diagonally with entries $k - i$ and multiplicities $d_i = \binom{h}{i} - \binom{h}{i-1}$.
   - Consequently, for the middle star $K_{1, 2k-1}$ at weight $(k; 1, \dots, 1)$,
     $$H_{2k} = 0, \qquad H_{2k-1}(\mathfrak{L}(K_{1, 2k-1}); \mathbb{Z}) \cong \bigoplus_{i=0}^{k-1} \bigl(\mathbb{Z}/(k-i)\mathbb{Z}\bigr)^{d_i},$$
     producing genuine integral $\ell$-torsion for **every prime $\ell$** (taking $k = \ell$ yields a single $\mathbb{Z}/\ell\mathbb{Z}$ summand).
3. **Exact 3-Arm vs 4-Arm Spider Separation**:
   - Every 3-arm spider (arbitrary arm lengths) is integrally granular over $\mathbb{Z}$ (the sole non-unit base block is $K_{1,3}$ at $t=2$, with diagonal $(1,1,2)$ and zero kernel), fails in characteristic $2$, and holds over $\mathbb{Z}[1/2]$.
   - 4-arm spiders fail integral granularity over $\mathbb{Z}$ (for $K_{1,4}$ at $t=3$, the $4 \times 6$ inclusion block has rank $4$, free kernel rank $2$, and cokernel torsion $\mathbb{Z}/2\mathbb{Z}$ simultaneously), while holding over $\mathbb{Z}[1/2]$ and every odd-characteristic field.
4. **Explicit 6-Vertex Chord-Star Killing 3-Torsion ($G_6$) and Genuine 7-Vertex Unicyclic 3-Torsion ($U_7$)**:
   - Adding a single chord $(1, 2)$ to $K_{1,5}$ gives $G_6$: exhaustive exact rational vs mod-3 rank checks across all **1,458 realizable weights** confirm zero 3-torsion everywhere on $G_6$.
   - Adding chord $(1, 6)$ to $K_{1,6}$ gives the connected unicyclic 7-vertex graph $U_7$: at the genuine basic weight $\mu = (4, 1, 1, 1, 1, 1, 1)$, the $19 \times 20$ integral boundary $C_7 \to C_6$ has exact Smith invariant factors **`1` (13 times), `2` (4 times), `6` (1 time)**, proving $H_6$ contains a genuine $\mathbb{Z}/3\mathbb{Z}$ summand.

## Independent Verification

Run in standard-library Python 3.9+ (dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 6/6 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_hanlon_moon_park_2612_37901_star_u7.py
python -B -S -O verify_hanlon_moon_park_2612_37901_star_u7.py
```

## References

1. Philip Hanlon, Alex Moon, and GaYee Park, *On the Homology of 2-Step Nilpotent Lie Algebras Indexed by Trees*, arXiv:2612.37901v1 [math.CO], 22 December 2026. https://arxiv.org/abs/2612.37901v1
2. Daniel H. Gottlieb, *A certain class of incidence matrices*, Proceedings of the American Mathematical Society **17** (1966), 1233-1237. https://doi.org/10.1090/S0002-9939-1966-0204305-2
3. Richard M. Wilson, *A diagonal form for the incidence matrices of $t$-subsets vs. $k$-subsets*, European Journal of Combinatorics **11** (1990), no. 6, 609-615. https://doi.org/10.1016/S0195-6698(13)80045-5
4. Constantin Mihai-Valentin, *Granular trees and cycles* (`paper/src/granular-trees-and-cycles.typ`, `lean/Granular/StarChar.lean`, `results/classification/homology_list.txt`), GitHub repository `mihai14feb/granular-trees-and-cycles`, 24 December 2026. https://github.com/mihai14feb/granular-trees-and-cycles

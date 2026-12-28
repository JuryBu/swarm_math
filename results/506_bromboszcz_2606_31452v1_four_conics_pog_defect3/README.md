# Bromboszcz (arXiv:2606.31452v1, Problem 3.11): Four Smooth Conics with a Plus-One Generated Union of Defect Three

## Problem Statement

In Artur Bromboszcz, *On homological properties of conic-line arrangements with simple singularities* (`arXiv:2606.31452v1`, Problem 3.11), a reduced plane curve $C: f = 0$ of degree $d$ with minimal Jacobian syzygy degrees $(d_1, d_2, d_3)$ is *plus-one generated* (POG) if $d_1 + d_2 = d$, with *defect* $\nu(C) = d_3 - d_2 + 1$. For arrangements of $k = 4$ smooth conics ($d = 8$) with only nodes ($A_1$), ordinary tacnodes ($A_3$), and ordinary triple points ($D_4$), POG defect $3$ forces exponents $(4, 4, 6)$, total Tjurina number $\tau(C) = 34$, and five numerically admissible weak combinatorics $(n_2, t_3, n_3) \in \{(4,10,0),(3,9,1),(2,8,2),(1,7,3),(0,6,4)\}$. Problem 3.11 asks two questions:
1. *Does there exist an arrangement $C \subset \mathbb{P}^2_{\mathbb{C}}$ of four smooth conics with only nodes, tacnodes, and ordinary triple points that is POG with defect $\nu(C) = 3$?*
2. *In particular, for the geometrically realizable weak combinatorics $(n_2, t_3, n_3) = (3, 9, 1)$, does its realization space contain a point with $\operatorname{mdr}(C) = 4$ and minimal Jacobian syzygies of degrees $(4, 4, 6)$?*

## Main Result (`proof.md`)

We resolve **both** parts of Problem 3.11 completely and unconditionally over $\mathbb{C}$:

- **Polar-Vector & Rank-Two Bundle Dichotomy (Lemma)**: For any four smooth conics with only $A_1, A_3, D_4$ singularities and $\tau(C) = 34$, $\dim \mathrm{AR}(f)_4 = 1 + \dim W \in \{1, 2\}$, where $W$ is the space of compatible constant polar vectors $(v_0, v_1, v_2, v_3) \in (\mathbb{C}^3)^4 / \Delta(\mathbb{C}^3)$ subject to the tacnode and triple-point constraints. Via the length-three zero scheme $Z$ of a quartic section of the rank-two bundle $E(4)$ (and exactness of global sections across twists from $H^1(\mathcal{O}(t)) = 0$), the complete minimal free resolution of $M(f)$ has either exponents $(4, 4, 6)$ (POG, $\nu = 3$, $\dim W = 1$, collinear $Z$) or exponents $(4, 5, 5, 5)$ ($4$-syzygy, $W = 0$, non-collinear $Z$).
- **Part 1 — Affirmative Answer (Explicit Witness in $(0, 6, 4)$)**: Over the quartic number field $\mathbb{Q}(h)$ defined by $h^4 - 4h^3 + 10h^2 - 4h + 1 = 0$ (a non-Galois quartic extension of $\mathbb{Q}$, with $h = 2A$, $2C = h^{-1}$, $B^2 = -1$, $A + C = 1 - B$, $AC = 1/4$), the four smooth conics with circulant polar matrix $(0, A, B, C)$ on the projective frame $p_0, p_1, p_2, p_3$ realize **exact** singularity counts $(n_2, t_3, n_3) = (0, 6, 4)$ ($\tau = 34$) with an order-four **geometric** cyclic symmetry $g$. The $g$-equivariant polar space has dimension $3$, triple and adjacent-tacnode constraints impose at most $2$ conditions, and opposite-edge constraints vanish automatically by half-turn sign opposition, forcing $\dim W = 1$, $\dim \mathrm{AR}(f)_4 = 2$, minimal syzygy degrees $(4, 4, 6)$, and POG defect $\nu(C) = 3$.
- **Part 2 — Negative Answer on ALL of $(3, 9, 1)$**: Every complex realization of $(3, 9, 1)$ normalizes to $Q: z^2 - xy = 0$, $P = (0:0:1)$, and three bitangent inner conics $l_i^2 - q$ ($l_i = z + m_i$). The six outer bitangencies, triple point $P$, and three inner mutual tacnodes yield at least two independent polar orthogonality equations $x w_y + y w_x = 0$, forcing $W = 0$ identically and minimal syzygy degrees $(4, 5, 5, 5)$ across the entire $(3, 9, 1)$ realization space.

## Provenance and Literature Attribution

- **Bromboszcz** (`arXiv:2606.31452v1`, Prop. 3.8) established geometric realizability of $(3, 9, 1)$ via one $\mathbb{Q}(i)$ realization; **Bromboszcz–Jarosławski–Pokora** (`arXiv:2507.23024v4`, *Geom. Dedicata*, `doi:10.1007/s10711-025-01063-w`, Prop. 4.3) previously observed the $4$-syzygy degree sequence $(4, 5, 5, 5)$ on a symmetric family in the distinct stratum $(4, 10, 0)$.
- **Dimca–Sernesi** (*J. Éc. Polytech. Math.* 1 (2014), `doi:10.5802/jep.10`) and **Dimca–Sticlaru** (*Geom. Dedicata* 207 (2020), `doi:10.1007/s10711-019-00485-7`) supply the Arnold-exponent lower bound $\operatorname{mdr}(f) \ge 4$ and POG syzygy framework.
- **New Contribution**: The explicit $(0, 6, 4)$ four-conic POG defect-$3$ arrangement with exponents $(4, 4, 6)$ (answering Problem 3.11 affirmatively), the polar-vector vector-bundle dichotomy, and the complete negative resolution across the entire complex $(3, 9, 1)$ realization space.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code audit returned **`0 P0`, `0 P1`, and `3 P2`** (`MINOR_REVISION`), all three P2 items fully absorbed in `proof.md`:
- **P2-1**: Explicitly stated exactness of $\bigoplus_t H^0(-, t)$ from $H^1(\mathcal{O}(t)) = 0$ and displayed both complete shifted minimal graded free resolutions of $M(f)$, emphasizing that the length-three zero-scheme proof rules out all higher-degree generators unconditionally.
- **P2-2**: Explicitly distinguished the order-four **geometric** cyclic symmetry $g$ of the arrangement from the **non-Galois** (non-cyclic) quartic coefficient field $\mathbb{Q}(h)$, and included explicit unreduced characteristic-zero tacnode coordinates for pairs $02$ and $13$ showing directly that they share a common tangent line while remaining distinct points.
- **P2-3**: Explicitly credited Bromboszcz [1, Prop. 3.8] for the single $(3, 9, 1)$ geometric witness and Bromboszcz–Jarosławski–Pokora [4, Prop. 4.3] for the $(4, 5, 5, 5)$ sequence on the distinct $(4, 10, 0)$ stratum, adding [4] to References.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib checkers operating directly in exact characteristic-zero arithmetic over $\mathbb{Q}[h]/(h^4 - 4h^3 + 10h^2 - 4h + 1)$ are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_bromboszcz_2606_31452v1_four_conics.py` | 9,809 | `0117e346957cfb712e01721b677bf04edacea5de324983b122e07c72bb26fc30` | Exact $\mathbb{Q}(h)$ construction of the four smooth conics, all $6$ tacnodes, $4$ ordinary triple points, polar constraint rank $8$, exact $\dim \mathrm{AR}(f)_4 = 2$ (`111 B`, SHA-256 `47817440f8468673...`) + **`28/28`** physical single-line mathematical mutants killed |
| `verify_bromboszcz_2606_31452v1_referee.py` | 14,732 | `dd68aaf018d2e585409cb112c3197fa471c0151c8c465fd491aba48707248ed8` | Clean-room $\mathbb{Q}(h)$ pencil factorization, Bézout exhaustion ($1+1+2=4$ on all $6$ pairs), exact polar rank $8/12$ & cyclic rank $2/3$, full degree $0..6$ Jacobian Gaussian elimination over $\mathbb{Q}(h)$ confirming ranks `[3, 9, 18, 30, 43, 57, 71]`, nullities `[0, 0, 0, 0, 2, 6, 13]`, quartic-multiple ranks `[2, 6, 12]`, extra minimal generators `(0, 1)` in degrees $(5, 6)$ (`472 B`, SHA-256 `779a5b4b2abd835d...`) + **`26/26`** physical single-line mutants killed |

Total independent dual-mode physical single-line mathematical mutations killed across both verifiers: **`54 / 54`** (`0` survivors).

```sh
python -B -S verify_bromboszcz_2606_31452v1_four_conics.py
python -B -S -O verify_bromboszcz_2606_31452v1_four_conics.py
python -B -S verify_bromboszcz_2606_31452v1_referee.py
python -B -S -O verify_bromboszcz_2606_31452v1_referee.py
```

# Kalai's $3^d$ Conjecture in Dimension $6$ for $\min(f_0, f_5) \le 18$: Unconditional Farkas Certificates, Full-Flag Apportionment, Local Gale Conics, and Unified Skew-Stress Readouts

## Abstract

Kalai's $3^d$ conjecture (Conjecture A, 1989) asserts that every centrally symmetric $d$-dimensional convex polytope $P \subset \mathbb{R}^d$ has at least $3^d$ non-empty faces, with equality if and only if $P$ is affinely equivalent to a $d$-dimensional Hanner polytope. Let $s(P) := 1 + \sum_{i=0}^{d-1} f_i(P)$ denote the number of non-empty faces of $P$ (including $P$ itself and excluding the empty face), and let $L(P)$ denote its number of complete flags. Combining the central hyperplane reduction of De Loera–Fang–Guo–Lu–Morales–Yao–Zheng (`arXiv:2612.32282v1`, covering $d \le 5$ and $\min(f_0, f_5) \le 14$ in $d = 6$) with toric $h$-vector identities, skew-symmetric infinitesimal stress spaces, a complete four-class classification of $6$-vertex $4$-ridges, $3$-dimensional link Euler apportionment, local Gale flat and rank-$1$ stress conic budgets, a realization-independent non-equidistant double-$5$-line sign classification, and a unified $16$-bar skew-stress readout map, we establish low-vertex and low-facet truncations of Kalai's conjecture in dimension $d = 6$.

To maintain strict transparency between purely combinatorial/polyhedral arguments and external volumetric/flag inputs, our results split explicitly into an **unconditional theorem** and a **flag-bound conditional theorem**:

1. **Theorem 1 (Unconditional — zero Mahler or full-flag volume input)**:
   - *(a) Sixteen vertices or facets*: Every centrally symmetric $6$-polytope $P \subset \mathbb{R}^6$ with $\min(f_0(P), f_5(P)) \le 16$ satisfies $s(P) \ge 3^6 = 729$, with equality if and only if $P$ is affinely equivalent to a $6$-dimensional Hanner polytope. On the sparse-hyperplane reduction branch, an exact affine Farkas identity yields $s(P) \ge 3677/5 > 729$, tightened by a four-branch stress stratification to $s(P) \ge 823$.
   - *(b) Restricted nine-pair subclass*: If $P$ (or its polar $P^\circ$) has $f_0 = 18$ and every $5$-facet on that $9$-pair side has at most $7$ vertices, then unconditionally (with zero Mahler or full-flag volume input) $s(P) \ge 729$, with equality if and only if $P$ is affinely equivalent to a $6$-dimensional Hanner polytope (via A'Campo-Neuen's bound $g_3(P) \ge 5$, giving the sparse-hyperplane floor $s(P) \ge 1497/2 > 729$).
2. **Theorem 2 (Conditional on the $6$-dimensional symmetric Mahler bound $|P||P^\circ| \ge 4^6 / 6!$, or more weakly on $L(P) \ge 2^6 \cdot 6! = 46{,}080$ on the sparse $9$-pair branch)**:
   - Assuming the $6$-dimensional symmetric Mahler inequality $|P||P^\circ| \ge 4^6 / 6!$ for $0$-symmetric convex bodies (or, more weakly, the complete-flag lower bound $L(P) \ge 2^6 \cdot 6! = 46{,}080$ on the sparse-hyperplane $9$-pair reduction branch), every centrally symmetric $6$-polytope $P \subset \mathbb{R}^6$ (centered at $0$) with $\min(f_0(P), f_5(P)) \le 18$ satisfies $s(P) \ge 729$, with equality if and only if $P$ is affinely equivalent to a $6$-dimensional Hanner polytope. On the sparse-hyperplane $9$-pair branch, full-flag apportionment and deficit compensation yield the exact rational floor
     $$s(P) \;\ge\; 733 + 8t - \frac{64}{30} - \frac{2N}{3} \;\ge\; \frac{10963}{15} \;=\; 729 + \frac{28}{15} \;>\; 729.$$

Two recent unrefereed preprint routes supply the external input $L(P) \ge 46{,}080$: **(Route A)** Winter's volume–flag inequality (`arXiv:2610.09990v1`, Cor. 2: $|P||P^\circ| \le 2^d L(P)/(d!)^2$) combined with the September 22, 2026 OpenAI Math symmetric Mahler preprint (`github.com/openai/math`, Thm. 1.1; distinct from Xie's methodology survey `arXiv:2610.17090v1`), and **(Route B)** Fradelizi–Lin (`arXiv:2612.35348v1`, Dec 21, 2026, Thm. 1.1 at $\tau = 0$ giving $|P||P^\circ| \ge 4^d/d!$, and $\tau = 1 - e^{-R}$ combined with the Funk-ball flag-volume asymptotic of Faifman–Vernicos–Walsh, *Geom. Topol.* **29**, 2025, Thm. 1.2, directly yielding $L(P) \ge 2^d d!$). Both routes are cited transparently as recent preprints not yet journal-refereed, and no local recompilation of external Lean formalizations is claimed.

**Honest Scope Boundaries**:
- The regime $\min(f_0(P), f_5(P)) \ge 20$ in dimension $d = 6$ remains **open**; Section 1.4 documents the exact structural obstructions (up to $7$-vertex $4$-ridges, $2$-dimensional affine dependence spaces, and parallel Gale points) that prevent a direct extrapolation of the $9$-pair framework.
- The strict numerical floors $823$, $1497/2$, and $10963/15$ hold **only** on the sparse-hyperplane reduction branch (after eliminating polytopes admitting a central hyperplane missing at most two antipodal pairs). They do **not** apply to arbitrary non-Hanner $6$-polytopes; indeed, the split-graph Hansen family of Freij–Henze–Schmitt–Ziegler (`arXiv:1201.5790`) attains $s(P) = 3^6 + 16 = 745$.
- Mechanical verification via [`verify_kalai_d6_min_f0_f5_le18.py`](verify_kalai_d6_min_f0_f5_le18.py) certifies all finite exact integer/rational kernels, Gale sign classifications, affine Farkas identities, rigidity ranks, readout maps, and five exact coordinate $6$-polytope specimens; it is not a full Lean formalization of the underlying continuous polyhedral theorems. No universal or priority claim is made.

---

## 1. Main Theorems, Dependency Architecture, and Literature Boundaries

Throughout this monograph, $P \subset \mathbb{R}^6$ is a centrally symmetric $6$-dimensional convex polytope centered at the origin ($P = -P$), with $f$-vector $(f_0, f_1, f_2, f_3, f_4, f_5)$, antipodal vertex-pair count $p := f_0 / 2$, facet count $m := f_5$, non-empty face count
$$s(P) := 1 + \sum_{i=0}^{5} f_i(P),$$
and complete flag count $L(P)$ (the number of chains $F_0 \subset F_1 \subset \dots \subset F_5$ of faces of $P$ with $\dim F_i = i$). A **$d$-dimensional Hanner polytope** is built recursively from the $1$-dimensional interval $[-1, 1]$ by Cartesian products $Q_1 \times Q_2$ and free sums $Q_1 \oplus Q_2 := \operatorname{conv}((Q_1 \times \{0\}) \cup (\{0\} \times Q_2))$ (equivalently, taking polars $(Q_1 \times Q_2)^\circ = Q_1^\circ \oplus Q_2^\circ$). Since $s(Q_1 \times Q_2) = s(Q_1) s(Q_2)$, $s(Q^\circ) = s(Q)$, and $s([-1, 1]) = 3$, every $d$-dimensional Hanner polytope satisfies $s(P) = 3^d$ (and $L(P) = 2^d d!$).

### 1.1 Main Results

**Theorem 1 (Unconditional Low-Vertex and Low-Facet Truncations in Dimension $6$).**
*Let $P \subset \mathbb{R}^6$ be a centrally symmetric $6$-polytope centered at the origin. Without invoking the symmetric Mahler inequality or any complete-flag volume lower bound:*
1. *(Sixteen vertices or facets)* *If $\min(f_0(P), f_5(P)) \le 16$, then $s(P) \ge 3^6 = 729$, with equality if and only if $P$ is affinely equivalent to a $6$-dimensional Hanner polytope. Specifically, under the contradiction hypothesis that $P$ is non-Hanner with $s(P) \le 729$, the central hyperplane reduction excludes $\min(f_0, f_5) \le 14$, while on the remaining sparse-hyperplane $f_0 = 16$ branch an exact affine Farkas identity yields $s(P) \ge 3677/5 > 729$, tightened via four-branch stress stratification to $s(P) \ge 823$.*
2. *(Restricted nine-pair subclass)* *If $P$ has $f_0(P) = 18$ and every $5$-facet of $P$ has at most $7$ vertices (or dually, if $P^\circ$ satisfies this condition on its $f_0(P^\circ) = f_5(P) = 18$ side), then $s(P) \ge 729$, with equality if and only if $P$ is affinely equivalent to a $6$-dimensional Hanner polytope. On the sparse-hyperplane branch, A'Campo-Neuen's inequality $g_3(P) \ge 5$ yields $s(P) \ge 1497/2 = 748.5 > 729$.*

**Theorem 2 (Conditional Nine-Pair Truncation in Dimension $6$).**
*Assume the $6$-dimensional symmetric Mahler inequality $|P||P^\circ| \ge 4^6 / 6!$ for $0$-symmetric convex bodies $P \subset \mathbb{R}^6$ (or, more weakly, assume the complete-flag bound $L(P) \ge 2^6 \cdot 6! = 46{,}080$ on the sparse-hyperplane $9$-pair reduction branch). Then every centrally symmetric $6$-polytope $P \subset \mathbb{R}^6$ centered at $0$ with $\min(f_0(P), f_5(P)) \le 18$ satisfies*
$$s(P) \;\ge\; 3^6 \;=\; 729,$$
*with equality if and only if $P$ is affinely equivalent to a $6$-dimensional Hanner polytope. On the sparse-hyperplane $9$-pair branch, $s(P) \ge 10963/15 = 729 + 28/15 > 729$.*

### 1.2 Dependency Architecture

```text
  Centrally symmetric 6-polytope P = -P in R^6, assume P non-Hanner and s(P) <= 729
     |
     +--[Polar duality: s(P) = s(P^o), swaps f_0 <-> f_5]---> WLOG f_0(P) = 2p <= 18
     |
     +--[De Loera et al. Lemma 2.7 + higher-dim remark + d<=5 Kalai & equality]
     |       ==> Sparse-hyperplane condition: every central hyperplane misses >= 3 pairs
     |       ==> Any rank-r (r<=5) set has <= p+r-8 pairs; any j-face (j<=4) has <= p+j-7 verts
     |
     +---> p <= 7 (f_0 <= 14):  IMPOSSIBLE immediately (any 5 pairs lie in a central hyperplane)
     |
     +---> p = 8 (f_0 = 16)  [UNCONDITIONAL — ZERO MAHLER INPUT]:
     |       All 4-ridges are 4-simplices ==> D = E_3 = E_4 = K = 0
     |       Exact Farkas identity (Karu g_3 >= 0, Whiteley rigidity f_1 >= 84, polar m >= 16):
     |         5s = 3677 + 92(f_1-84) + 16(m-16) + 24 g_3 + 2(3U-2V) >= 3677  ==>  s >= 3677/5 > 729
     |       Stratified by j = max k_F in {0,1,2,3}: s >= 823 on sparse-hyperplane branch
     |
     +---> p = 9 (f_0 = 18):  4-ridges have <= 6 verts ==> 5 exact types (T, A, B, C, J)
             Stanley (1987) toric h-vector recursion ==> Eq. (1) & Eq. (2)
             3D link Euler apportionment (3*ell/2 + 1) ==> s >= 4e' - 35 + sum_F W_F
             |
             +---> All 5-facets have n <= 7  [UNCONDITIONAL — ZERO MAHLER INPUT]:
             |       Coarser A-bill W'_F / (1+u+k) >= 17/4 + A'Campo-Neuen g_3 >= 5
             |       ==> s >= 349 + (17/4)*94 = 1497/2 > 729
             |
             +---> General 9-pair sparse branch  [CONDITIONAL ON L(P) >= 46,080]:
                     External flag input L(P) >= 2^6 * 6! = 46,080
                       Route A: Winter Cor. 2 + OpenAI Math (2026-09-22) symmetric Mahler
                       Route B: Fradelizi-Lin (2026-12-21) Thm. 1.1 + Faifman-Vernicos-Walsh Thm. 1.2
                     ==> Eq. (3):  s >= 733 + 8t + sum_F Z_F
                     Local Gale flat budgets + rank-1 stress conic Bezout bound J <= (0,1,2,4,5,8,12)_k
                       + 36 non-equidistant double-5-line sign table (min Z = 1)
                       ==> Only two negative Z_F types exist:
                             (i)  n=9, q=1: Z >= -1/30  (at most 2^6 = 64 full 9-facets)
                             (ii) n=8, q=2: Z =  -2/3   (N <= min(36, 2^t) via 16-bar readout S_- -> R^8)
                     Unified budget 2N/3 <= 8t ==> s >= 733 - 64/30 = 10963/15 > 729.
```

### 1.3 External Attribution for the Complete-Flag Lower Bound $L(P) \ge 46{,}080$

Theorem 2 uses the single external quantitative inequality $L(P) \ge 2^6 \cdot 6! = 46{,}080$ (contributing $46{,}080 / 120 = 384$ in Equation (3)) on the sparse-hyperplane $9$-pair branch; it does **not** invoke the equality characterization of the Mahler conjecture. Two recent public preprint routes provide this inequality:

- **Route A (Winter volume–flag inequality + symmetric Mahler preprint)**:
  - **M. Winter** (`arXiv:2610.09990v1`, October 7, 2026), *Theorem 1* treats difference bodies $P - P$, whereas **Corollary 2** gives the centrally symmetric bound
    $$|P|\,|P^\circ| \;\le\; \frac{2^d}{(d!)^2}\,L(P)$$
    for every centrally symmetric $d$-polytope $P$ (explicitly separating its own geometric proof from the Mahler lower bound in §1.1, without requiring equality cases).
  - Combining Winter Corollary 2 with **Theorem 1.1** of the September 22, 2026 **OpenAI Math preprint**, *The symmetric Mahler conjecture and its equality cases* (`github.com/openai/math`, author Lean formalization scope documented in `lean/docs/087.md`), which states $|P||P^\circ| \ge 4^d / d!$ for all $0$-symmetric convex bodies $P \subset \mathbb{R}^d$, immediately yields $L(P) \ge 2^d d!$ ($46{,}080$ for $d = 6$).
  - *Transparency note*: That September 22, 2026 preprint has not undergone journal peer review here, we have not locally recompiled its Lean code, and we explicitly do **not** conflate it with **Xie's** methodology survey (`arXiv:2610.17090v1`), which is not the primary Mahler proof manuscript.
- **Route B (Fradelizi–Lin Funk-ball / Mahler preprint + Faifman–Vernicos–Walsh flag asymptotic)**:
  - **M. Fradelizi and C. Lin** (`arXiv:2612.35348v1`, December 21, 2026), **Theorem 1.1**, establishes a one-parameter family of sharp volume inequalities indexed by $\tau \in [0, 1)$. At $\tau = 0$, Theorem 1.1 directly yields the symmetric Mahler bound $|P||P^\circ| \ge 4^d / d!$.
  - Moreover, setting $\tau = 1 - e^{-R}$ as $R \to \infty$, combining Theorem 1.1 with the exact flag-count asymptotic for Funk-ball volume growth of **D. Faifman, C. Vernicos, and C. Walsh** (*Geom. Topol.* **29** (2025), no. 7, Theorem 1.2) and the elementary limit $4\operatorname{arctanh}(1 - e^{-R})/R \to 2$ (as noted in Fradelizi–Lin §1) yields $L(P) \ge 2^d d!$ directly.
  - *Transparency note*: Fradelizi–Lin (`arXiv:2612.35348v1`) is likewise a recent unrefereed arXiv preprint that explicitly absorbs and generalizes prior ideas (§1); consequently, Route B should be viewed transparently as a second public preprint derivation rather than an independent peer-reviewed certification.

In particular, neither cd-index positivity (Karu, `math/0509220`) nor $5$-dimensional Hanner-section lifts (Wu–Peng, `2611.01416v1`) substitute for the flag lower bound $L(P) \ge 46{,}080$ on the general $9$-pair branch.

### 1.4 Prior-Art Boundaries and Open Frontier ($f_0, f_5 \ge 20$)

We delineate precisely what is drawn from prior literature and where the delimited contribution of this monograph begins and ends:

| Primary Source | Exact Established Scope | Boundary Relative to This Monograph |
|---|---|---|
| **De Loera–Fang–Guo–Lu–Morales–Yao–Zheng** (`arXiv:2612.32282v1`, Dec 19, 2026) | Thm. 1.1: $d = 5$ Kalai $s(P) \ge 243$ with Hanner equality. §2.2 Lemma 2.7: central hyperplane missing $\le 2$ pairs, followed immediately by the remark *"applies to higher dimensions as well"*. §2.1 Prop. 2.6: two-local-stress comparison paradigm. §2.2 Cor. 2.8 & §2.3 Lemma 2.9: $5$-dimensional $f_0 = 16$ analysis using $5$-dimensional $E = f_1 + f_3$ and $4$-facets. | We **directly credit** Lemma 2.7 and its higher-dimensional remark for eliminating $\min(f_0, f_5) \le 14$ in $d = 6$ and providing the sparse-hyperplane condition for $f_0 = 16, 18$, as well as Prop. 2.6 as the two-stress paradigm. Their Lemma 2.9 is $5$-dimensional and does not establish the $6$-dimensional $f_0 = 16$ Farkas certificate or the $f_0 = 18$ proof. |
| **Kitamura** (`github.com/KitaKen1/kalai-three-pow-five`) | Independent resolution of Kalai's conjecture in dimension $d = 5$. | Dimension $d = 5$; does not cover the $6$-dimensional $f_0 = 16$ or $18$ cases. |
| **W. Whiteley (1984)** (*Trans. AMS* **285**, 431–465) | Static rigidity of triangulated $2$-spheres in $\mathbb{R}^3$ ($3V-6$ bars, zero self-stress), and **Theorem 8.6** (p. 462): static rigidity of naturally realized triangulated $2$-skeleta of convex $d$-polytopes for $d \ge 4$ (not merely generic rigidity). | Foundational input in §2. We explicitly separate the $3$-dimensional polyhedral boundary theorem from Theorem 8.6 ($d \ge 4$). |
| **R. P. Stanley (1987)** (*Adv. Stud. Pure Math.* **11**, 187–213, `pubfiles/69.pdf`) | Generalized (toric) $h$- and $g$-vector recursion $h_P(x) = \sum_{R < P} g_R(x)(x-1)^{d-1-\dim R}$ for Eulerian posets and generalized Dehn–Sommerville symmetry $h_i = h_{d-i}$ for arbitrary (non-simplicial) polytopes. | Essential foundation for Eq. (1), Eq. (2), and non-simplicial $g_2(F)$ throughout §§2–4. Distinct from Stanley's simplicial CS bound below. |
| **R. P. Stanley (1987)** (*Graphs Combin.* **3**, 55–66, `pubfiles/74.pdf`) | Lower bound $h_i - h_{i-1} \ge \binom{d}{i} - \binom{d}{i-1}$ for centrally symmetric **simplicial** polytopes. | Applies strictly to simplicial CS polytopes; never misapplied to non-simplicial $5$-facets here. |
| **K. Karu** (`math/0112087`, Thm. 0.1; `math/0509220`) | Hard Lefschetz for complete (including non-rational) projective fans, yielding $g_i(P) \ge 0$ ($0 \le i \le \lfloor d/2 \rfloor$) for arbitrary real convex polytopes; non-negativity of the cd-index. | Supplies $g_3(P) \ge 0$ in §3 without rationality assumptions. The cd-index alone does not establish $s(P) \ge 729$. |
| **A. A'Campo-Neuen** (`math/0301303`, Thm. 4.2) | Symmetry and unimodality of $h_P(x) - (1+x)^d$ for arbitrary (including non-rational) centrally symmetric $d$-polytopes; in $d = 6$, yields $g_3(P) \ge \binom{6}{3} - \binom{6}{2} = 5$. | Supplies $g_3 \ge 5$ for the unconditional $n \le 7$ subclass (Theorem 1(b)) and specimen checks without rationality assumptions. |
| **Sanyal–Werner–Ziegler** (`0708.3661`), **Freij–Henze–Schmitt–Ziegler** (`1201.5790`) | $d = 4$ Kalai theorem and triangulated $2$-skeleton stresses; counterexamples to stronger Conjectures B/C; split-graph Hansen family with $s(P) = 3^d + 16$ ($745$ in $d=6$). | Motivates the $2$-skeleton stress method and sets the exact scope warning: the sparse-hyperplane bounds $823$ and $10963/15$ do not hold for all non-Hanner $6$-polytopes. |
| **Sanyal–Winter** (`2308.02909`), **Chambers–Portnoy** (*EJC* 2026), **Wu–Peng** (`2611.01416v1`), **Jiménez Cuevas** (`2612.27953`), **Faifman et al.** (`2507.22284`) | Unconditional / locally anti-blocking polytopes, coordinate-hyperplane reflection symmetry, sections of Hanner polytopes, zonotopes / low-dimensional equality cases, and locally anti-blocking flag bounds. | Restricted symmetry or ambient-class results; cannot replace arbitrary central inversion $P = -P$ in $\mathbb{R}^6$. |
| **Bondarenko–Poliakova** (`arXiv:2612.40105v1`, Dec 24, 2026) | General polynomial inequalities relating complete flags and face numbers, giving an exponential lower bound $(3\sqrt{3}\,\pi)^{d/4}$. | Too weak in $d = 6$ to reach $729$. |
| **Fukuda–Miyata–Moriyama** (`1204.0645`, Thm. 1.2(b)), **Padrol** (`1503.04129`) | Exact census of $5$-dimensional $9$-vertex polytopes ($47{,}923$ combinatorial types, of which only $322$ are simplicial); $d+2$-vertex and few-vertex enumerations. | Confirms why enumerating only simplicial types is invalid; our proof uses realization-independent Gale budgets rather than an external database. |
| **Klee–Nevo–Novik–Zheng** (`1706.03447`), **Novik–Zheng** (`2008.12503`, `2407.19693`) | Simplicial CS $g_2$-equality, higher-order stress rigidity, and facet vertex transversals. | Adjacent simplicial/combinatorial stress theory; not used for non-simplicial equality here. |
| **Brandenburg–De Loera–Meroni** (`2304.14239`), **combinatorial slicing** (`2609.16195`), **Padrol–Philippe–Santos** (*Math. Ann.* 2024), **Symplectic Balls** (OpenAI Math, 2026-09-22), **Padrol–Poullot** (`2512.05307`) | Section-number optimization, slicing reconstruction, combinatorial type counts, alternative symplectic route to symmetric Mahler, and edge-dependency graphs for Minkowski decomposability. | Adjacent literature surveyed to avoid conflation or double-counting; none resolves the $d = 6$ low-vertex truncations. |

**Why $f_0, f_5 \ge 20$ Remains Open**: At $p = 10$ ($f_0 = 20$), the sparse-hyperplane rank cap permits $4$-ridges with up to $7$ vertices and $2$-dimensional affine dependence spaces, as well as $5$-facets with up to $10$ vertices whose $4$-dimensional Gale transforms admit parallel vectors and higher-codimension circuit interactions. Consequently, neither the four-class $6$-vertex $4$-ridge decomposition in Equation (2) nor the single-circuit local Gale tables of Section 5 carry over directly.

---

## 2. Centrally Symmetric Triangulated $2$-Skeleton, Rigidity, and Skew-Stress Splitting

### 2.1 Antipodally Paired Triangulation Without New Vertices

Since $P = -P \subset \mathbb{R}^6$ is centered at $0$, every proper face $F \subsetneq P$ is supported by a linear functional $\ell(x) = 1$ (with $\ell(P) \subset [-1, 1]$), so $F \cap (-F) = \emptyset$. For each antipodal pair of $2$-faces $\{Q, -Q\}$, choose an arbitrary triangulation of the convex polygon $Q$ using no new vertices (adding $f_0(Q) - 3$ diagonals), and triangulate $-Q$ by the negated diagonals. Let $G = (V, E')$ be the resulting centrally symmetric graph on the $v := f_0(P)$ vertices of $P$, with
$$D := \sum_{\dim Q = 2} \bigl(f_0(Q) - 3\bigr) = f_{02}(P) - 3 f_2(P), \qquad e' := |E'| = f_1(P) + D.$$

**Lemma 2.1 (Uniqueness of Diagonals and Restriction to Faces).**
*No added diagonal coincides with an original edge of $P$ or with a diagonal from another $2$-face. Moreover, for every face $F \subset P$, the induced subgraph $G[V(F)]$ equals the triangulated $1$-skeleton $G_F$ obtained by restricting the chosen $2$-face triangulations to the $2$-faces contained in $F$.*

*Proof.* Every proper face of $P$ is the unique minimal face containing the relative interior of any segment inside it. Each added diagonal of a $2$-face $Q$ has its relative interior contained in $\operatorname{relint}(Q)$, so it cannot lie in any $1$-face (original edge) or in any other $2$-face $Q' \neq Q$ (since relative interiors of distinct faces are disjoint). If both endpoints of an edge or diagonal $e \in E'$ lie in a face $F$, then by convexity the entire closed segment $e$ lies in $F$; hence its relative interior meets $F$, forcing the unique minimal face $Q$ containing $\operatorname{relint}(e)$ to satisfy $Q \subseteq F$. $\square$

### 2.2 Static Rigidity and Local Toric $g_2$

Let $R$ be the rigidity matrix of a straight-line bar-and-joint framework $(V_0, E_0)$ in $\mathbb{R}^d$, mapping a velocity assignment $u : V_0 \to \mathbb{R}^d$ to edge-length derivatives $(R u)_{ij} = (p_i - p_j) \cdot (u_i - u_j)$. An **equilibrium self-stress** is a vector $\omega \in \ker(R^T)$ satisfying $\sum_{j : ij \in E_0} \omega_{ij}(p_i - p_j) = 0$ at every vertex $i$. Embedding a framework affinely from an affine subspace $H \subset \mathbb{R}^6$ into $\mathbb{R}^6$ leaves the row rank of $R$ and the self-stress space $\ker(R^T)$ unchanged, because every force vector $p_i - p_j$ lies in the direction subspace of $H$.

We apply **W. Whiteley (1984)** (*Trans. Amer. Math. Soc.* **285**, 431–465), carefully separating dimensions:
- **Dimension $2$**: Any convex polygon triangulated without new vertices is built by ear-clipping (a $2$-dimensional Henneberg sequence) and has zero self-stress.
- **Dimension $3$**: By Whiteley's $3$-dimensional static rigidity theorem for triangulated convex $2$-spheres (1984, §§2–5), the triangulated $1$-skeleton of any $3$-polytope in its natural realization is statically rigid with $3V - 6$ bars, hence carries **zero** self-stress ($\dim \ker R^T = 0$).
- **Dimensions $d \ge 4$**: By **Whiteley (1984, Theorem 8.6, p. 462)**, the triangulated $2$-skeleton of any convex $d$-polytope in its natural realization in $\mathbb{R}^d$ is statically rigid, so $\operatorname{rank} R = d V - \binom{d+1}{2}$ (this holds for the actual realization, not merely generically).

In particular, for any $4$-ridge $R_4$ or $5$-facet $F$ of $P$, its self-stress space has exact dimension
$$g_2(R_4) = e'(R_4) - 4 f_0(R_4) + 10, \qquad k_F := g_2(F) = e'(F) - 5 f_0(F) + 15.$$
By **R. P. Stanley (1987)** (*Generalized $h$-vectors, intersection cohomology of toric varieties, and related results*, Adv. Stud. Pure Math. **11**, 187–213, `pubfiles/69.pdf`), the toric $h$-vector recursion gives $g_2(Q) = f_1(Q) + D(Q) - (\dim Q) f_0(Q) + \binom{\dim Q + 1}{2}$ for every polytope $Q$ of dimension $\ge 4$ (see Section 4.2); thus $k_F = g_2(F)$ unconditionally without assuming that $F$ is simplicial.

### 2.3 Parity Decomposition of Infinitesimal Displacements and Skew-Symmetric Stresses

Because $G = (V, E')$ is centrally symmetric with no fixed vertices and no antipodal edges (every edge lies in a proper face $F$ with $F \cap (-F) = \emptyset$), the involution $\iota(x) = -x$ acts freely on both $V$ and $E'$. The **vector space** of infinitesimal displacements $u : V \to \mathbb{R}^6$ (not the Lie group $\mathrm{SE}(6)$ itself, but its tangent space of infinitesimal Euclidean motions and general vertex velocities) decomposes into even and odd eigenspaces:
$$U_+ := \{u : u(-p) = u(p)\}, \qquad U_- := \{u : u(-p) = -u(p)\}, \qquad \dim U_+ = \dim U_- = 3v.$$
Similarly, the edge-valuation space $\mathbb{R}^{E'}$ splits into symmetric and skew-symmetric subspaces $W_+ := \{\omega : \omega(-e) = \omega(e)\}$ and $W_- := \{\omega : \omega(-e) = -\omega(e)\}$, each of dimension $e'/2$. For any edge $e = \{p, q\}$ and its antipode $-e = \{-p, -q\}$:
$$(R u)_{-e} = (-p + q) \cdot \bigl(u(-p) - u(-q)\bigr) = \begin{cases} -(R u)_e & \text{if } u \in U_+, \\ +(R u)_e & \text{if } u \in U_-. \end{cases}$$
Thus $R$ restricts to two uncoupled linear maps $R_{\mathrm{even}} : U_+ \to W_-$ and $R_{\mathrm{odd}} : U_- \to W_+$. Since $G$ is statically rigid in $\mathbb{R}^6$ (Whiteley Thm. 8.6), $\ker(R)$ is precisely the $21$-dimensional vector space of infinitesimal Euclidean motions of $\mathbb{R}^6$, which splits cleanly by parity:
- **Infinitesimal translations** $u(p) = c$ ($c \in \mathbb{R}^6$) satisfy $u(-p) = u(p)$, so $\ker(R_{\mathrm{even}})$ has dimension $6$.
- **Infinitesimal rotations** $u(p) = A p$ ($A^T = -A \in \mathfrak{so}(6)$) satisfy $u(-p) = -u(p)$, so $\ker(R_{\mathrm{odd}})$ has dimension $\binom{6}{2} = 15$.

Taking orthogonal complements of the images in $W_-$ and $W_+$, the space of global equilibrium self-stresses $S := \ker(R^T) = S_- \oplus S_+$ satisfies
$$t := \dim S_- = \frac{e'}{2} - (3v - 6) = \frac{e' - 6v + 12}{2}, \qquad \dim S_+ = \frac{e'}{2} - (3v - 15) = \frac{e' - 6v + 30}{2}. \tag{2.1}$$
In particular, $t \ge 0$ yields $e' \ge 6v - 12$ ($e' \ge 84$ for $v = 16$ and $e' \ge 96$ for $v = 18$, with $e' = 96 + 2t$).

### 2.4 Zero-Extension Local Stress Bounds and the $B_4 / H_{20}$ Boundary Witness

For any $5$-facet $F$ of $P$, extending a local stress $\omega \in S(F)$ by zero to $E'$, and subtracting its antipodal copy $\iota^*\omega$ supported on $-F$ (which is disjoint from $F$), produces a linear injection $\Phi_F : S(F) \hookrightarrow S_-$. Hence **$t \ge k_F$** unconditionally for every single facet $F$.

**Proposition 2.2 (Two-Pair Skew-Stress Bounds; cf. De Loera et al. Prop. 2.6).**
*Let $\{F, -F\}$ and $\{G, -G\}$ be two distinct antipodal pairs of $5$-facets of $P$.*
1. *If $\dim(F \cap G) \le 3$ and $\dim(F \cap (-G)) \le 3$, then $t \ge k_F + k_G$.*
2. *If $P$ lies in the $v = 18$ sparse-hyperplane branch (so every $5$-facet has $\le 9$ vertices and every $4$-ridge has $\le 6$ vertices), then unconditionally (even when $F$ and $\pm G$ share a $4$-ridge) $t \ge k_F + k_G - 1$.*

*Proof.*
1. Consider the zero-extension subspace $V_F := S(F) \oplus S(-F) \subset S$ and $V_G := S(G) \oplus S(-G) \subset S$. Any stress $\omega \in V_F \cap V_G$ is supported on $(F \cup (-F)) \cap (G \cup (-G))$, the union of the four faces $F \cap G$, $F \cap (-G)$, $(-F) \cap G$, and $(-F) \cap (-G)$. These four faces are pairwise vertex-disjoint: if two distinct ones shared a vertex $x$, then $x$ would belong to either $F \cap (-F)$ or $G \cap (-G)$, which are empty. Therefore $\omega$ restricts to an independent equilibrium stress on each of the four faces. By Lemma 2.1 and Section 2.2, every face of dimension $\le 3$ carries zero equilibrium self-stress. Hence $\omega = 0$, so $V_F \cap V_G = \{0\}$, and restricting to the skew-symmetric subspace $S_-$ gives $\Phi_F(S(F)) \cap \Phi_G(S(G)) = \{0\}$, i.e., $t \ge k_F + k_G$.
2. In the $v = 18$ sparse-hyperplane branch, a $4$-ridge carries nonzero stress only if it is a $6$-vertex $J$-ridge (Section 4.1), which has $g_2(R) = 1$. For fixed $F$, the intersections $F \cap G$ and $F \cap (-G)$ are vertex-disjoint faces of $F$, and $f_0(F) \le 9 < 12$, so **at most one** of $F \cap G$ and $F \cap (-G)$ can have $6$ vertices. The remaining two intersections are their antipodal copies, and in the skew-symmetric subspace $S_-$ a stress on $(-F) \cap (-G)$ is uniquely fixed as the negative of the stress on $F \cap G$. Hence $\dim(\Phi_F(S(F)) \cap \Phi_G(S(G))) \le 1$, proving $t \ge k_F + k_G - 1$. $\square$

**Remark 2.3 (Exact Rigidity Boundary: $B_4$ and $H_{20}$).**
One must **not** assume that a union of statically rigid zero-stress subpolytopes is automatically stress-free when three or more blocks interact. Consider the $4$-dimensional cross-polytope $B_4 = \operatorname{conv}(\pm e_1, \pm e_2, \pm e_3, \pm e_4) \subset \mathbb{R}^4$: its $1$-skeleton has $24$ bars (all pairs from distinct axes) and rigidity matrix rank $22$ (equilibrium at $\pm e_i$ forces all four bars between axes $i, j$ to carry equal weight $w_{ij}$, with $\sum_{j \neq i} w_{ij} = 0$, leaving a $2$-parameter family $(a, b, -a-b, -a-b, b, a)$ on the $6$ axis pairs). Taking the union of the four $3$-simplices with sign patterns $(+,+,+,+)$, $(-,-,-,-)$, $(+,+,-,-)$, and $(-,-,+,+)$ yields a subframework $H_{20}$ of $20$ bars (missing the four bars between $\{+e_1, +e_2\}$ and $\{-e_3, -e_4\}$ and their antipodes) with exact rigidity rank $19$: the missing edges force $a = 0$, leaving a $1$-dimensional equilibrium self-stress even though each individual $3$-simplex is stress-free. Importantly, $H_{20}$ refutes only the naive claim that a union of zero-stress pieces is stress-free; it does **not** construct a failure of three-pair facet stress direct sums in $\mathbb{R}^6$.

---

## 3. Hyperplane Reduction and the Unconditional $f_0 \le 16$ Theorem (Theorem 1(a))

### 3.1 The Sparse-Hyperplane Reduction

Assume for contradiction that $P \subset \mathbb{R}^6$ is a centrally symmetric **non-Hanner** $6$-polytope with $s(P) \le 729$. By polar duality $s(P^\circ) = s(P)$ (and $P$ is Hanner iff $P^\circ$ is Hanner), replacing $P$ by $P^\circ$ if needed we may assume $f_0(P) = \min(f_0(P), f_5(P)) = 2p$.

**Proposition 3.1 (Sparse-Hyperplane Condition; De Loera et al. `arXiv:2612.32282v1`, §2.2 Lemma 2.7 & Higher-Dimensional Remark).**
*Under the contradiction hypothesis ($P$ non-Hanner, $s(P) \le 729$), every central hyperplane $H \subset \mathbb{R}^6$ misses at least three antipodal vertex pairs of $P$ (i.e., $H$ contains at most $p - 3$ pairs). Consequently:*
1. *Every set of antipodal vertex-pair representatives spanning a linear subspace of dimension $r \le 5$ has cardinality at most $p + r - 8$.*
2. *Every proper $j$-face $F \subset P$ ($0 \le j \le 4$) has at most $p + j - 7$ vertices.*
3. *The same statements hold for $P^\circ$; in particular, $p \ge 8$ ($f_0(P) \ge 16$) and $m = f_5(P) \ge 16$.*

*Proof.* By De Loera et al. (`arXiv:2612.32282v1`, Lemma 2.7 and the remark immediately following its proof: *"applies to higher dimensions as well"*), given Kalai's $3^d$ theorem and its Hanner equality characterization in all dimensions $\le 5$ (established in Theorem 1.1 of that paper), if a central hyperplane $H$ contains all but at most two antipodal pairs of $P$, then slicing by $H$ (for $1$ missing pair) or combining the section $P \cap H$ with a projection merging the two missing pairs yields $s(P) \ge 3^6 = 729$, with equality forcing $P$ to be Hanner. Hence every central hyperplane contains at most $p - 3$ pairs.
1. Given a subset $S$ of representatives of linear rank $r \le 5$, extend $S$ iteratively by adding $5 - r$ linearly independent representatives to obtain a rank-$5$ subset lying in a central hyperplane $H$. Since $H$ contains at most $p - 3$ representatives, $|S| + (5 - r) \le p - 3$, i.e., $|S| \le p + r - 8$.
2. A proper $j$-face $F$ ($j \le 4$) lies on an affine hyperplane $\ell(x) = 1$ avoiding the origin, so its vertices span a linear subspace of dimension $r = j + 1 \le 5$ and contain at most one vertex from each antipodal pair. Applying (1) gives $f_0(F) \le p + (j + 1) - 8 = p + j - 7$.
3. Any $5$ antipodal pairs span a subspace of dimension $\le 5$ and therefore lie in a central hyperplane, forcing $5 \le p - 3$, i.e., $p \ge 8$. Applying the exact same argument to $P^\circ$ yields $m = f_5(P) = f_0(P^\circ) \ge 16$. $\square$

In particular, Proposition 3.1 immediately rules out $\min(f_0(P), f_5(P)) \le 14$, attributing that case directly to De Loera et al. (`arXiv:2612.32282v1`).

### 3.2 Proof of Theorem 1(a): Exact Affine Farkas Certificate for $f_0 = 16$

Now assume $v = f_0(P) = 16$ ($p = 8$) on the sparse-hyperplane branch. By Proposition 3.1(2), every $j$-face with $j \le 4$ has at most $8 + j - 7 = j + 1$ vertices, so **every $2$-face, $3$-face, and $4$-ridge is a simplex**. Thus $D = 0$, $e' = f_1$, and every $5$-facet $F$ has a **simplicial boundary** (while $F$ itself may have $n_F \in \{6, 7, 8\}$ vertices—it need not be a $5$-simplex).

For each $5$-facet $F$, write $u_F := n_F - 6 \in \{0, 1, 2\}$ and $k_F := g_2(F) = f_1(F) - 5 n_F + 15$, and set
$$U := \sum_F u_F, \qquad V := \sum_F k_F.$$
Because $\partial F$ is a simplicial $4$-sphere with $f_0(F) = 6 + u_F$ and $f_1(F) = 15 + 5 u_F + k_F$, the classical $5$-dimensional Dehn–Sommerville equations on $\partial F$ determine its entire face vector in terms of $(u_F, k_F)$:
$$f_2(F) = 20 + 10 u_F + 4 k_F, \qquad f_3(F) = 15 + 10 u_F + 5 k_F, \qquad f_4(F) = 6 + 4 u_F + 2 k_F.$$
Global incidence counting across the $6$-polytope $P$ gives three exact relations:
1. Every $4$-ridge lies in exactly $2$ facets: $2 f_4 = \sum_F f_4(F) = 6m + 4U + 2V$, so
   $$f_4 = 3m + 2U + V. \tag{3.1}$$
2. Each $4$-ridge is a $4$-simplex containing $5$ three-faces, so the number of $(3\text{-face}, 4\text{-ridge})$ incidences is $5 f_4$. On the other hand, around every $3$-face $T$, its link in $\partial P$ is a convex polygon, so the number of $4$-ridges containing $T$ equals the number of $5$-facets containing $T$. Summing over all $3$-faces $T$ gives $\sum_F f_3(F) = 5 f_4$ (consistent with (3.1), since $15m + 10U + 5V = 5(3m + 2U + V)$).
3. Around each $2$-face (triangle) $Q$, its link in $\partial P$ is a $3$-polytope whose vertices, edges, and facets correspond to $3$-faces, $4$-ridges, and $5$-facets containing $Q$. Since each $3$-face is a tetrahedron ($4$ triangles) and each $4$-ridge is a $4$-simplex ($10$ triangles), summing Euler's relation $v_Q - e_Q + f_Q = 2$ over all $f_2$ triangles yields
   $$4 f_3 - 10 f_4 + \sum_F f_2(F) = 2 f_2. \tag{3.2}$$
4. Finally, Euler's formula for $\partial P$ (a $5$-sphere) gives $16 - f_1 + f_2 - f_3 + f_4 - m = 0$.

Solving the linear system formed by (3.1), (3.2), and Euler's formula expresses $(f_2, f_3, f_4)$ uniquely in terms of $(f_1, m, U, V)$:
$$f_2 = 2 f_1 + m + U + V - 32, \qquad f_3 = f_1 + 3m + 3U + 2V - 16, \qquad f_4 = 3m + 2U + V. \tag{3.3}$$
Summing $s(P) = 1 + 16 + f_1 + f_2 + f_3 + f_4 + m$ yields
$$s(P) = 4 f_1 + 8m + 6U + 4V - 31. \tag{3.4}$$

Next, because every face of dimension $\le 4$ is a simplex, the first four entries of Stanley's toric $h$-vector (Stanley 1987, `pubfiles/69.pdf`) coincide with the simplicial formulas:
$$h_0 = 1, \qquad h_1 = f_0 - 6 = 10, \qquad h_2 = f_1 - 5 f_0 + 15 = f_1 - 65, \qquad h_3 = f_2 - 4 f_1 + 10 f_0 - 20 = f_2 - 4 f_1 + 140.$$
Substituting $f_2$ from (3.3) gives
$$g_3(P) := h_3 - h_2 = m + U + V - 3 f_1 + 173 \;\ge\; 0, \tag{3.5}$$
where $g_3(P) \ge 0$ holds for **every** real convex $6$-polytope (rational or not) by **K. Karu** (`math/0112087`, Thm. 0.1).

We now assemble four unconditional non-negative quantities:
1. $f_1 - 84 \ge 0$ from skew-symmetric rigidity $t = (f_1 - 84)/2 \ge 0$ (Equation (2.1)).
2. $m - 16 \ge 0$ from polar hyperplane reduction (Proposition 3.1(3)).
3. $g_3(P) \ge 0$ from Karu's Hard Lefschetz theorem (Equation (3.5)).
4. $3U - 2V \ge 0$: for each $5$-facet $F$, $f_1(F) \le \binom{n_F}{2}$, so $k_F = f_1(F) - 5 n_F + 15 \le \binom{u_F + 1}{2}$. For $u_F \in \{0, 1, 2\}$, we have $\binom{u_F + 1}{2} \in \{0, 1, 3\}$, whence $3 u_F - 2 k_F \ge 0$ pointwise on every facet, and summing gives $3U - 2V \ge 0$.

Eliminating coefficients directly yields the **exact affine Farkas identity**:
$$5\,s(P) \;=\; 3677 + 92\,(f_1 - 84) + 16\,(m - 16) + 24\,g_3(P) + 2\,(3U - 2V). \tag{3.6}$$
Every bracketed term on the right-hand side is non-negative, giving $s(P) \ge \frac{3677}{5} = 735.4 > 729$, contradicting $s(P) \le 729$ and completing the unconditional proof of Theorem 1(a).

**Stratified Tightening on the Sparse-Hyperplane Branch ($s \ge 823$).**
Let $j := \max_F k_F \in \{0, 1, 2, 3\}$ (since $u_F \le 2 \implies k_F \le \binom{3}{2} = 3$). By Section 2.4, $t \ge j$, so $f_1 = 84 + 2t \ge 84 + 2j$. Define
$$\lambda_j := \min_{\substack{0 \le u \le 2 \\ 0 \le k \le \min\bigl(j, \binom{u+1}{2}\bigr)}} \frac{8 + 6u + 4k}{1 + u + k}.$$
Then $8m + 6U + 4V = \sum_F (8 + 6u_F + 4k_F) \ge \lambda_j (m + U + V) \ge \lambda_j (3 f_1 - 173)$ by (3.5), whence $s(P) \ge 4 f_1 - 31 + \lambda_j (3 f_1 - 173)$. Evaluating the four branches $j = 0, 1, 2, 3$ yields:
- $j = 0$: $\lambda_0 = 20/3$ ($u=2, k=0$), $f_1 \ge 84 \implies s \ge 2495/3 \approx 831.67$.
- $j = 1$: $\lambda_1 = 6$ ($u=2, k=1$), $f_1 \ge 86 \implies s \ge 823$.
- $j = 2$: $\lambda_2 = 28/5$ ($u=2, k=2$), $f_1 \ge 88 \implies s \ge 4153/5 = 830.6$.
- $j = 3$: $\lambda_3 = 16/3$ ($u=2, k=3$), $f_1 \ge 90 \implies s \ge 2539/3 \approx 846.33$.

Hence $s(P) \ge 823$ on the sparse-hyperplane $f_0 = 16$ branch (again, strictly restricted to this reduction branch, not to arbitrary non-Hanner $6$-polytopes).

---

## 4. Nine Antipodal Pairs ($f_0 = 18$): Four-Class $4$-Ridge Classification, Toric Identity, and Link Apportionment

From now on, assume $v = f_0(P) = 18$ ($p = 9$) on the sparse-hyperplane branch ($P$ non-Hanner, $s(P) \le 729$). By Proposition 3.1:
- Every set of representatives of linear rank $r \le 5$ has size at most $r + 1$.
- Every proper $j$-face ($0 \le j \le 4$) has at most $j + 2$ vertices:
  - $2$-faces are triangles ($3$ vertices) or quadrilaterals ($4$ vertices);
  - $3$-faces have $4$ or $5$ vertices (tetrahedra, square pyramids, or triangular bipyramids);
  - $4$-ridges have $5$ or $6$ vertices;
  - $5$-facets have $n_F \in \{6, 7, 8, 9\}$ vertices (since every $5$-facet contains at least $6$ vertices and at most $1$ vertex from each of the $9$ antipodal pairs).

### 4.1 Complete Four-Class Classification of $6$-Vertex $4$-Ridges

Let $R$ be a $d$-polytope with $d + 2$ vertices ($d \in \{2, 3, 4\}$). Its homogeneous vertex matrix has nullity $1$, giving a unique (up to nonzero scalar) affine dependence $\sum_{i=1}^{d+2} \alpha_i x_i = 0$ with $\sum \alpha_i = 0$. Let $(p_+, p_-, p_0)$ be the counts of positive, negative, and zero coefficients (up to swapping $p_+$ and $p_-$). Because no vertex lies in the convex hull of the others, $p_+ \ge 2$ and $p_- \ge 2$; each zero-coefficient vertex is an independent pyramid apex. After deleting the $p_0$ pyramid apices, the remaining $(p_+ + p_-)$-vertex base is a free sum of a $(p_+ - 1)$-simplex and a $(p_- - 1)$-simplex (equivalently, its facets are obtained by deleting one positive-sign vertex and one negative-sign vertex; cf. Padrol `1503.04129`, §1). Thus the facets of $R$ are precisely:
- the $p_0$ subconfigurations obtained by deleting one zero-coefficient vertex, and
- the $p_+ p_-$ subconfigurations obtained by deleting one positive-sign vertex and one negative-sign vertex.

For $d = 3$ ($5$ vertices), the only partitions $(p_+, p_-, p_0)$ are $(2, 2, 1)$ (square pyramid, $L = 32$) and $(2, 3, 0)$ (triangular bipyramid, $L = 36$), complementing the tetrahedron ($L = 24$).

For $d = 4$ ($6$ vertices), there are **exactly four** combinatorial types of $6$-vertex $4$-ridges (together with the $5$-vertex $4$-simplex $T$). Crucially, the two pyramidal classes ($A$ and $B$) cannot be discarded—and indeed class $A$ occurs concretely in the coordinate specimen `Q18` of Section 7:

| Type | $(p_+, p_-, p_0)$ | Polyhedral Description | Non-Simplicial $3$-Faces | Quad $2$-Faces | Toric $g_2(R)$ | Complete Flags $L(R)$ |
|---|---|---|---|---:|---:|---:|
| $T$ | $(0, 0, 5)$ | $4$-simplex ($5$ vertices) | $0$ | $0$ | $0$ | $120$ |
| $A$ | $(2, 2, 2)$ | Twofold pyramid over a quadrilateral | $2$ square pyramids | $1$ | $0$ | $160$ |
| $B$ | $(2, 3, 1)$ | Pyramid over a triangular bipyramid | $1$ triangular bipyramid | $0$ | $0$ | $180$ |
| $C$ | $(2, 4, 0)$ | Bipyramid over a tetrahedron ($2+4$) | $0$ | $0$ | $0$ | $192$ |
| $J$ | $(3, 3, 0)$ | Cyclic polytope $C_4(6) = \Delta_2 \oplus \Delta_2$ ($3+3$) | $0$ | $0$ | $1$ | $216$ |

*Flag-count verification*: Taking a pyramid over a $k$-polytope multiplies its complete flag count by $k + 2$ (the apex can be inserted at any of the $k + 2$ levels, or equivalently summing over the base and the pyramid facets). Specifically: $T$ has $5! = 120$; $A$ is a twofold pyramid over a quadrilateral ($8$ flags), giving $8 \times 4 \times 5 = 160$; $B$ is a pyramid over a triangular bipyramid ($36$ flags), giving $36 \times 5 = 180$; $C$ has $8$ tetrahedral facets, giving $8 \times 24 = 192$; and $J = C_4(6)$ has $9$ tetrahedral facets, giving $9 \times 24 = 216$. For $g_2(R) = e'(R) - 4 f_0(R) + 10$: only $J$ has $K_6$ as its $1$-skeleton ($15$ edges, $D = 0 \implies g_2(J) = 15 - 24 + 10 = 1$), whereas $A, B, C$ each have $e'(R) = 14$ ($g_2 = 0$).

### 4.2 General Toric $h$-Vector Identity (Stanley 1987) and Facet Flag Decomposition

Following **R. P. Stanley (1987)** (*Generalized $h$-vectors, intersection cohomology of toric varieties, and related results*, Adv. Stud. Pure Math. **11**, 187–213, `pubfiles/69.pdf`), for any $d$-polytope $Q$ the toric $h$-polynomial $h_Q(x) = \sum_{i=0}^d h_i(Q) x^i$ and truncated $g$-polynomial $g_Q(x) = \sum_{i=0}^{\lfloor d/2 \rfloor} g_i(Q) x^i$ (with $g_0 = 1$, $g_i = h_i - h_{i-1}$) are defined recursively by $g_\emptyset(x) = 1$ and
$$h_Q(x) \;=\; \sum_{R < Q} g_R(x)\,(x - 1)^{d - 1 - \dim R},$$
where the sum runs over all proper faces $R$ of $Q$ (including the empty face $\emptyset$ of dimension $-1$). Generalized Dehn–Sommerville symmetry gives $h_i(Q) = h_{d-i}(Q)$ for all $0 \le i \le d$.

For any $j$-face $R$ of our $9$-pair $6$-polytope $P$ ($j \le 5$), direct recursion gives $g_R(x)$:
- $\dim R \le 1$: $g_R(x) = 1$.
- $\dim R = 2$: $g_R(x) = 1 + (f_0(R) - 3) x$.
- $\dim R = 3$: $g_R(x) = 1 + (f_0(R) - 4) x$.
- $\dim R = 4$: $g_R(x) = 1 + (f_0(R) - 5) x + g_2(R) x^2$.
- $\dim R = 5$: $g_F(x) = 1 + u_F x + k_F x^2$, where $u_F = f_0(F) - 6$ and $k_F = g_2(F) = e'(F) - 5 f_0(F) + 15$.

Define the global defect totals
$$D := \sum_{\dim R = 2} (f_0(R) - 3), \quad E_3 := \sum_{\dim R = 3} (f_0(R) - 4), \quad E_4 := \sum_{\dim R = 4} (f_0(R) - 5), \quad K := \sum_{\dim R = 4} g_2(R),$$
and $U := \sum_F u_F$, $V := \sum_F k_F$. Comparing the top two coefficients of $h_P(x)$ yields $g_1(P) = v - 7$ and $g_2(P) = e' - 6v + 21$. Now evaluate Stanley's recursion for $P$ ($d = 6$) at $x = 1$ and $x = 2$:
- At **$x = 1$**, only $5$-facets survive on the right-hand side ($d - 1 - \dim R = 0$), while generalized Dehn–Sommerville symmetry $h_i = h_{6-i}$ gives $h_P(1) = 7 + 5 g_1 + 3 g_2 + g_3$:
  $$7 + 5 g_1(P) + 3 g_2(P) + g_3(P) \;=\; \sum_F g_F(1) \;=\; m + U + V. \tag{4.1}$$
- At **$x = 2$**, $(x - 1)^{5 - \dim R} = 1$ for every proper face $R$ (including $\emptyset$, which contributes $1$, matching the whole polytope $P$ in $s(P)$!), so the right-hand side equals $s(P) + 2(D + E_3 + E_4 + U) + 4(K + V)$. On the left-hand side, symmetry $h_i = h_{6-i}$ gives $h_P(2) = 127 + 62 g_1 + 28 g_2 + 8 g_3$.

Eliminating $g_3(P)$ via $h_P(2) - 8 h_P(1) = 71 + 22 g_1 + 4 g_2$ and substituting $g_1 = v - 7$, $g_2 = e' - 6v + 21$ (so $71 + 22(v-7) + 4(e'-6v+21) = 4e' - 2v + 1$) yields the exact master identity:
$$s(P) \;=\; 4e' - 2v + 1 + \sum_F (8 + 6 u_F + 4 k_F) - 2D - 2E_3 - 2E_4 - 4K. \tag{1}$$

Applying the exact same $x = 1$ evaluation to a single $5$-facet $F$ (with $d = 5$, $h_F(1) = 6 + 4 u_F + 2 k_F$) and counting its $4$-ridges by the five classes $(T_F, A_F, B_F, C_F, J_F)$—whose values $g_R(1)$ are $1, 2, 2, 2, 3$ respectively—along with decomposing $L_F$ by the penultimate face ($4$-ridge) gives the exact local pair of identities:
$$T_F + 2(A_F + B_F + C_F) + 3 J_F \;=\; 6 + 4 u_F + 2 k_F, \qquad L_F \;=\; 120 T_F + 160 A_F + 180 B_F + 192 C_F + 216 J_F, \tag{2}$$
with $\sum_F L_F = L(P)$.

### 4.3 Three-Dimensional Link Euler Apportionment Lemma

For each $5$-facet $F$ of $P$, let $q_F$ be the number of quadrilateral $2$-faces contained in $F$, and define the apportioned facet weight and flag-adjusted residual:
$$W_F := 8 + 6 u_F + 4 k_F - \frac{3}{2} A_F - q_F - \frac{4}{3} B_F - C_F - 3 J_F, \qquad Z_F := W_F - \frac{L_F}{120}. \tag{4.2}$$

**Lemma 4.1 (Apportionment Lemma).**
*For every $6$-polytope $P$ on the $v = 18$ sparse-hyperplane branch,*
$$s(P) \;\ge\; 4e' - 35 + \sum_F W_F. \tag{4.3}$$

*Proof.* Starting from Equation (1) with $v = 18$ ($-2v + 1 = -35$), it suffices to show that the global defect bill $2D + 2E_3 + 2E_4 + 4K$ is bounded above by $\sum_F \bigl(\frac{3}{2} A_F + q_F + \frac{4}{3} B_F + C_F + 3 J_F\bigr)$. Because every $2$-face has $\le 4$ vertices, every $3$-face has $\le 5$ vertices, and every $4$-ridge has $\le 6$ vertices, the global defect bill splits cleanly into four disjoint combinatorial families:
1. **Quadrilaterals, square pyramids, and $A$-ridges**: Fix any quadrilateral $2$-face $Q$ of $P$. Its link $H_Q$ in $\partial P$ is a $3$-polytope whose vertices, edges, and faces correspond bijectively to the $3$-faces (all square pyramids), $4$-ridges (all $A$-ridges), and $5$-facets containing $Q$. Let $v_H, e_H, f_H$ be the vertex, edge, and face counts of $H_Q$. Each square pyramid contains a unique quadrilateral ($Q$), and each $A$-ridge contains a unique quadrilateral ($Q$); hence the contribution of $Q$ and all incident square pyramids and $A$-ridges to $2D + 2E_3 + 2E_4$ is exactly $2(1 + v_H + e_H)$.
   Now charge each face of $H_Q$ (i.e., each $5$-facet $F \supset Q$) of polygon length $\ell$ the amount $\frac{3}{2}\ell + 1$. Summing over all $f_H$ faces of $H_Q$ gives total payment $\frac{3}{2}(2 e_H) + f_H = 3 e_H + f_H$. Using Euler's formula $v_H - e_H + f_H = 2$ and the minimum-degree inequality $2 e_H \ge 3 v_H$ for the $3$-polytope $H_Q$:
   $$(3 e_H + f_H) - 2(1 + v_H + e_H) \;=\; e_H + f_H - 2 v_H - 2 \;=\; (e_H + (2 + e_H - v_H)) - 2 v_H - 2 \;=\; 2 e_H - 3 v_H \;\ge\; 0.$$
   For a fixed $5$-facet $F$, the sum of $\ell$ over all quadrilaterals $Q \subset F$ equals the number of $(Q, R_4)$ pairs with $Q \subset R_4 \subset F$, which is precisely $A_F$ (since every $A$-ridge contains a unique quadrilateral), while the sum of $1$ over all $Q \subset F$ is $q_F$. Thus $\sum_F (\frac{3}{2} A_F + q_F)$ pays for all quadrilaterals, all square pyramids, and all $A$-ridges.
2. **Triangular bipyramids and $B$-ridges**: Fix any triangular bipyramid $3$-face $M$ of $P$. Its link in $\partial P$ is a convex polygon with $\ell_M \ge 3$ vertices (which are $B$-ridges containing $M$). Each $B$-ridge contains a unique triangular bipyramid ($M$), so charging each $B$-ridge $2 + \frac{2}{\ell_M} \le 2 + \frac{2}{3} = \frac{8}{3}$ pays for the $2$ from $2E_4$ on the $B$-ridge and its share $2/\ell_M$ of $2E_3$ on $M$. Splitting $\frac{8}{3}$ equally between the two $5$-facets containing each $B$-ridge yields $\frac{4}{3} B_F$ per facet.
3. **$C$-ridges**: Each $C$-ridge has only simplicial proper faces ($g_2 = 0$), contributing $2$ to $2E_4$, split equally as $1$ to each of its two incident $5$-facets ($\sum_F C_F$).
4. **$J$-ridges**: Each $J$-ridge has only simplicial proper faces and $g_2(J) = 1$, contributing $2 + 4 = 6$ to $2E_4 + 4K$, split equally as $3$ to each of its two incident $5$-facets ($\sum_F 3 J_F$).

Summing all four disjoint families proves (4.3). $\square$

### 4.4 Proof of Theorem 1(b) (Unconditional $n_F \le 7$ Subclass) and Conditional Injection (Eq. (3))

**Proof of Theorem 1(b) (Unconditional — zero Mahler input).**
Suppose $v = 18$ on the sparse-hyperplane branch and every $5$-facet $F$ of $P$ has $n_F \le 7$ vertices (so $u_F \in \{0, 1\}$). Whenever $q_F \ge 1$, Section 5.1 shows $q_F = 1$ and $A_F = 3$ (the unique $7$-vertex facet with a quadrilateral has $3$ incident $A$-ridges), so $\frac{3}{2} A_F + q_F = \frac{11}{2} = \frac{11}{6} A_F$; when $q_F = 0$, $A_F = 0$ and both sides are $0$. Thus $W_F \ge W'_F := 8 + 6 u_F + 4 k_F - \frac{11}{6} A_F - \frac{4}{3} B_F - C_F - 3 J_F$.

For $n_F = 6$, $(u_F, k_F, A_F, B_F, C_F, J_F) = (0, 0, 0, 0, 0, 0)$, giving $W'_F / (1 + u_F + k_F) = 8$. For $n_F = 7$, the single affine circuit of $F$ has size $4, 5, 6,$ or $7$ (Section 5.1), yielding only five possible ridge tuples $(A_F, B_F, C_F, J_F) \in \{(3,0,0,0), (0,2,0,0), (0,0,1,0), (0,0,0,1), (0,0,0,0)\}$ with $k_F \in \{0, 1\}$ ($k_F = 0$ when $A_F=3, B_F=2$, or $C_F=1$ by missing-edge budget). Checking all finite pairs gives
$$\min_{n_F \le 7} \frac{W'_F}{1 + u_F + k_F} \;=\; \frac{17}{4},$$
attained at $(n_F, k_F, A_F, B_F, C_F, J_F) = (7, 0, 3, 0, 0, 0)$ where $W'_F = 14 - \frac{11}{2} = \frac{17}{2}$ and $1 + u_F + k_F = 2$.

Now invoke **A. A'Campo-Neuen** (`math/0301303`, Thm. 4.2): for every centrally symmetric $6$-polytope (rational or not), $g_3(P) \ge \binom{6}{3} - \binom{6}{2} = 5$. Since $v = 18$ gives $g_1(P) = 11$ and $g_2(P) = e' - 87 = 9 + 2t$, Equation (4.1) gives
$$m + U + V \;=\; 7 + 5(11) + 3(9 + 2t) + g_3(P) \;\ge\; 89 + 6t + 5 \;=\; 94 + 6t.$$
Substituting into Lemma 4.1 with $e' = 96 + 2t$ yields
$$s(P) \;\ge\; 4(96 + 2t) - 35 + \frac{17}{4}(94 + 6t) \;=\; 349 + \frac{799}{2} + \frac{67}{2} t \;=\; \frac{1497}{2} + \frac{67}{2} t \;\ge\; \frac{1497}{2} \;>\; 729,$$
contradicting $s(P) \le 729$ with **zero** Mahler or flag-volume input. Polar duality handles the $f_5 = 18$ side. $\square$

**Conditional Flag-Bound Injection (Equation (3)).**
For general $9$-pair polytopes on the sparse-hyperplane branch (where $n_F \in \{6, 7, 8, 9\}$), substituting $W_F = Z_F + L_F / 120$, $e' = 96 + 2t$ ($4 \cdot 96 - 35 = 349$), and the external complete-flag lower bound $\sum_F L_F = L(P) \ge 2^6 \cdot 6! = 46{,}080$ ($46{,}080 / 120 = 384$) into Lemma 4.1 gives the master conditional inequality:
$$s(P) \;\ge\; 349 + 8t + \frac{46{,}080}{120} + \sum_F Z_F \;=\; 733 + 8t + \sum_F Z_F. \tag{3}$$

---

## 5. Realization-Independent Local Gale Certificates and the Complete Double-$5$-Line Table

We now lower-bound $Z_F$ for **every** geometrically realizable $5$-facet $F$ ($n := f_0(F) \in \{6, 7, 8, 9\}$) on the sparse-hyperplane $9$-pair branch, without enumerating the $47{,}923$ combinatorial types of $5$-dimensional $9$-vertex polytopes (Fukuda–Miyata–Moriyama `1204.0645`).

### 5.1 Gale Transform, Missing-Edge Budget, and Short-Flat Budgets

Let $X \in \mathbb{R}^{6 \times n}$ be the homogeneous vertex matrix of a $5$-facet $F$ (columns $(1, p_i)$ for $i = 1, \dots, n$; note $\operatorname{rank} X = 6$, and because $F$ lies in an affine hyperplane $\ell(x) = 1$, affine dependencies among the vertices of $F$ coincide with linear dependencies among their position vectors in $\mathbb{R}^6$). Choose any basis of $\ker(X)$ as the columns of an $n \times (n - 6)$ Gale matrix $G$ with rows $g_1, \dots, g_n \in \mathbb{R}^{n-6}$. For any subset $I \subseteq \{1, \dots, n\}$, projecting $\ker(X) \to \mathbb{R}^I$ has kernel $\ker(X_{I^c})$, giving the complementary rank identity
$$\operatorname{rank} G_I \;=\; |I| - 6 + \operatorname{rank} X_{I^c}. \tag{5.1}$$
Because $P$ lies in the $9$-pair sparse-hyperplane branch, every subset of $7$ vertices of $F$ spans a linear space of dimension $6$ (a rank-$5$ subset has at most $5 + 1 = 6$ vertices). Consequently:
- For $n = 8$: every $1$-element subset $I = \{i\}$ has $|I^c| = 7$, $\operatorname{rank} X_{I^c} = 6$, so $\operatorname{rank} G_{\{i\}} = 1$ (**no zero Gale row**).
- For $n = 9$: every $2$-element subset $I = \{i, j\}$ has $|I^c| = 7$, $\operatorname{rank} X_{I^c} = 6$, so $\operatorname{rank} G_{\{i, j\}} = 2$ (**every two Gale rows are linearly independent**—no zero rows and no parallel/antiparallel rows in $\mathbb{R}^3$).

A subset $S \subset \{1, \dots, n\}$ is the vertex set of a proper face of $F$ if and only if there exists a non-negative affine functional vanishing exactly on $S$, which holds if and only if its complement $S^c$ supports a strictly positive linear dependence among the rows of $G$. Hence the complements of the $4$-ridges of $F$ are precisely the **minimal positive circuits** of the Gale rows $\{g_1, \dots, g_n\}$ (no general-position hypothesis is needed).

We now derive four realization-independent necessary constraints on $(n, k, q, A, B, C, J)$ for any facet $F$:

1. **Evenness of $B$ and missing-edge budget**: Inside the $5$-facet $F$, every $3$-face lies in exactly two $4$-ridges, and every $B$-ridge contains a unique triangular bipyramid $3$-face; hence $z := B / 2 \in \mathbb{Z}_{\ge 0}$ is the exact number of triangular bipyramid $3$-faces in $F$. Each quadrilateral $2$-face (its unchosen diagonal), each triangular bipyramid $3$-face (the segment joining its two apices), and each $C$-ridge (the segment joining its two apices) supplies a distinct non-edge of the triangulated $1$-skeleton $G_F$: the unique minimal face containing the relative interior of the segment is that quadrilateral, triangular bipyramid, or $C$-ridge itself, so no two can coincide. Since $G_F$ has $5n - 15 + k$ edges out of $\binom{n}{2}$ pairs,
   $$q + z + C \;\le\; \binom{n}{2} - (5n - 15 + k) \;=\; \binom{n - 5}{2} - k, \qquad 0 \le k \le \binom{n - 5}{2}. \tag{5.2}$$
2. **Quadrilateral bounds ($q \le 2$ and $3 \le A \le n - 4$ when $q = 1$)**: For a quadrilateral $Q \subset F$, its link inside $\partial F$ is a convex polygon with $\ell \ge 3$ vertices, corresponding to $\ell$ square-pyramid $3$-faces containing $Q$. Each such pyramid adds a distinct vertex from $V(F) \setminus V(Q)$ (of size $n - 4$). Thus $q = 0 \implies A = 0$, and $q = 1 \implies 3 \le A \le n - 4$.
   Next, each quadrilateral $Q$ supports a $4$-element affine circuit. Two distinct $4$-element linear circuits among the $9$ antipodal representative vectors cannot intersect: if two distinct $4$-element circuits overlapped, their union would have size $\le 7$ and nullity $\ge 2$, hence linear rank $\le 5$, contradicting the $9$-pair rank cap (every rank-$5$ subset has size $\le 6$). Therefore any two $4$-element circuits in $P$ have **disjoint** $4$-pair supports! Within a single $5$-facet $F$ ($n \le 9$), a given $4$-element support yields at most one quadrilateral, so **$q \le 2$** unconditionally.
3. **Short-flat pairing budgets**: Every non-simplicial core face in $F$—a quadrilateral ($q$), a triangular bipyramid ($z$), a $C$-ridge, or a $J$-ridge—is the unique minimal face supported on a distinct affine circuit of size $4, 5, 6,$ or $6$ respectively. The complement of a circuit of size $c_0$ is the **exact set** of all Gale rows lying in the hyperplane $w^\perp \subset \mathbb{R}^{n-6}$ determined by the circuit relation $\lambda = G w$:
   - For $n = 6$: $A = B = C = J = q = k = 0$.
   - For $n = 7$: $\dim \ker X = 1$, so $F$ has a single affine circuit of size $4, 5, 6,$ or $7$ (or none of size $\le 6$), giving $(A, z, C, J) \in \{(3,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1), (0,0,0,0)\}$.
   - For $n = 8$: the Gale rows lie in $\mathbb{R}^2 \setminus \{0\}$. Complements of $4, 5, 6$-circuits are $1$-dimensional subspaces containing $4, 3, 2$ Gale rows respectively. Distinct $1$-dimensional subspaces share no nonzero rows, so
     $$4q + 3z + 2(C + J) \;\le\; 8. \tag{5.3}$$
   - For $n = 9$: projectivizing the $9$ pairwise independent Gale rows gives $9$ distinct points in $\mathbb{RP}^2$. Complements of $4, 5, 6$-circuits are projective lines containing exactly $5, 4, 3$ of the $9$ points respectively. Any two distinct lines share at most one point, so counting unordered pairs of points on these lines (out of $\binom{9}{2} = 36$) gives
     $$10 q + 6 z + 3(C + J) \;\le\; 36. \tag{5.4}$$
     Moreover, four $4$-point lines cover at least $4 + 3 + 2 + 1 = 10 > 9$ points, and one $5$-point line plus two $4$-point lines cover at least $5 + 3 + 2 = 10 > 9$ points; hence
     $$z \;\le\; 3, \qquad \text{and} \qquad q = 1 \;\Longrightarrow\; z \;\le\; 1. \tag{5.5}$$

### 5.2 Rank-$1$ Stress Conic Bézout Bound on $J$

The linear bound $J \le k$ is **false** in general, because several $J$-ridges can have linearly dependent stress matrices; conversely, ignoring the stress rank constraint allows invalidly large $J$ at small $k$ (for instance, relaxing $J \le 1$ to $J \le 2$ at $k = 1$ drops the local minimum from $-1/30$ to $-13/30$). We establish a clean, realization-independent upper bound $J \le (0, 1, 2, 4, 5, 8, 12)_k$ for $k = 0, \dots, 6$.

**Proposition 5.1 (Rank-$1$ Stress Conic Bound).**
*For every $5$-facet $F$ on the $v = 18$ sparse-hyperplane branch with $k = g_2(F) \in \{0, 1, \dots, 6\}$, the number $J$ of $C_4(6)$-type $4$-ridges in $F$ satisfies*
$$J \;\le\; (0, 1, 2, 4, 5, 8, 12)_k.$$

*Proof.* Every $J$-ridge $R \subset F$ has $1$-skeleton $K_6$ on its $6$ vertices, and its unique (up to scale) affine dependence $\lambda = G w \in \ker(X)$ vanishes identically outside $V(R)$. Define edge weights $\omega_{ij} := -\lambda_i \lambda_j$ for $i \neq j$ (nonzero only on edges of $R$). At every vertex $i$, the force balance is
$$\sum_{j \neq i} (-\lambda_i \lambda_j)(p_i - p_j) \;=\; -\lambda_i \biggl(p_i \sum_{j=1}^n \lambda_j - \sum_{j=1}^n \lambda_j p_j\biggr) \;=\; 0,$$
because $\mathbf{1}^T \lambda = 0$ and $\sum \lambda_j p_j = 0$ ($\lambda \in \ker X$). The diagonal entry of the symmetric rank-$1$ matrix $\lambda \lambda^T$ is $\lambda_i^2 = -\sum_{j \neq i} \lambda_i \lambda_j$, so $\lambda \lambda^T = G (w w^T) G^T$ is a legitimate equilibrium stress matrix of $F$. Since the space of all equilibrium self-stresses of $F$ has dimension $k$ and $G$ has full column rank $n - 6$ (so $M \mapsto G M G^T$ has a left inverse), the symmetric rank-$1$ matrices $\{w_r w_r^T : r = 1, \dots, J\}$ span a subspace of dimension at most $k$ inside $\operatorname{Sym}^2(\mathbb{R}^{n-6})$. Distinct $J$-ridges have distinct $6$-element supports, hence distinct $3$-point complementary lines, hence **distinct projective points** $[w_r] \in \mathbb{RP}^{n-7}$.

- For $n \le 7$, Section 5.1 already lists all five possibilities ($J \le 1$, and $J = 1 \implies k = 1$).
- For $n = 8$, $[w_r] \in \mathbb{RP}^1$ and $\dim \operatorname{Sym}^2(\mathbb{R}^2) = 3$. Any $3$ distinct points on $\mathbb{RP}^1$ have linearly independent squares $w_r w_r^T$ (for any fixed point, the product of two linear forms vanishing at the other two points separates it), so $J \le k$ for $k \le 2$, while $2J \le 8 \implies J \le 4$ for $k = 3$ (Eq. (5.3)).
- For $n = 9$, $[w_r] \in (\mathbb{RP}^2)^\vee$ lies in the dual projective plane, and $\dim \operatorname{Sym}^2(\mathbb{R}^3) = 6$.
  First, observe that **any projective line $\ell^\vee \subset (\mathbb{RP}^2)^\vee$ contains at most $4$ points $[w_r]$**: by duality, $\ell^\vee$ corresponds to a point $p_0 \in \mathbb{RP}^2$, and each $[w_r] \in \ell^\vee$ corresponds to a $3$-point Gale line through $p_0$. If $p_0$ is one of the $9$ Gale points, each such line consumes $2$ of the remaining $8$ Gale points, allowing at most $8/2 = 4$ lines; if $p_0$ is not one of the $9$ Gale points, each such line consumes $3$ of the $9$ Gale points, allowing at most $9/3 = 3$ lines.
  Now evaluate $k = 0, 1, \dots, 6$ in turn:
  - $k = 0$: $\operatorname{span}\{w_r w_r^T\} = \{0\} \implies J = 0$.
  - $k = 1, 2$: Any $3$ distinct points in $\mathbb{RP}^2$ have linearly independent squares $w_r w_r^T$ (for any one of the $3$ points, pick a line through the second missing the first and a line through the third missing the first; their product defines a quadratic form nonzero at the first and zero at the other two). Hence $J \le k$ for $k \in \{1, 2\}$.
  - $k = 3$: If $\{[w_r]\}$ contains $3$ non-collinear points, changing coordinates places them at $[1:0:0], [0:1:0], [0:0:1]$, whose squares span the $3$-dimensional space of diagonal $3 \times 3$ matrices; no other rank-$1$ matrix is diagonal, so $J = 3$. Otherwise all $[w_r]$ are collinear, giving $J \le 4$.
  - $k = 4$: Since $\dim \operatorname{Sym}^2(\mathbb{R}^3) = 6$, the orthogonal complement in quadratic forms has dimension $\ge 2$, so there exist two linearly independent real ternary quadrics $Q_1, Q_2$ vanishing on all $[w_r]$. If $Q_1$ and $Q_2$ share no common component over $\mathbb{C}$, Bézout's theorem over $\mathbb{CP}^2$ gives at most $4$ common points (multiplicity only lowers the count of distinct points). They cannot share an irreducible conic (which would make them proportional), nor a non-real complex line (since $Q_1, Q_2$ have real coefficients, they would also share its complex conjugate line and hence be proportional). Thus the only reducible case is a common real line $L$ plus two distinct residual real lines $L_1, L_2$: $L$ contains at most $4$ points $[w_r]$, and $L_1 \cap L_2$ contributes at most $1$ additional point, yielding $J \le 4 + 1 = 5$.
  - $k = 5$: There exists a nonzero real ternary quadric $Q$ vanishing on all $[w_r]$. If $Q$ factors over $\mathbb{R}$ into two lines (possibly coincident), the line bound gives $J \le 4 + 4 = 8$. If $Q$ is a pair of conjugate non-real lines, its only real point is their intersection ($J \le 1$). If $Q$ is irreducible over $\mathbb{C}$, each of the $9$ dual lines corresponding to the $9$ original Gale points intersects the irreducible conic $Q$ in at most $2$ points; since each $[w_r]$ corresponds to a $3$-point Gale line, each $[w_r]$ lies on exactly $3$ of these $9$ dual lines, giving $3J \le 9 \cdot 2 = 18$, i.e., $J \le 6 \le 8$.
  - $k = 6$: The pair-counting budget (5.4) directly gives $3J \le 36 \implies J \le 12$. $\square$

### 5.3 Exact Local Outer-Approximation Table for $q \in \{0, 1\}$

Enumerating all integer tuples $(k, A, z, C, J)$ subject to the necessary constraints (5.2)–(5.5), Proposition 5.1, the $n \in \{6, 7\}$ exact classifications, and $T = 6 + 4(n-6) + 2k - 2(A + 2z + C) - 3J \ge 0$, and minimizing $Z = W - L/120$ gives the exact outer-approximation lower bounds below (parenthetical tuples $(k, A, z, C, J, T)$ exhibit one integer minimizer of the outer-approximation system; we do **not** claim that every outer-approximation minimizer is geometrically realizable):

| $n = f_0(F)$ | $\min Z_F$ for $q = 0$ (outer minimizer $(k, A, z, C, J, T)$) | $\min Z_F$ for $q = 1$ (outer minimizer $(k, A, z, C, J, T)$) |
|---:|---|---|
| $6$ | $2$ \quad $(0, 0, 0, 0, 0, 6)$ | *(impossible)* |
| $7$ | $7/3$ \quad $(0, 0, 1, 0, 0, 6)$ | $1/2$ \quad $(0, 3, 0, 0, 0, 4)$ |
| $8$ | $31/15$ \quad $(0, 0, 2, 1, 0, 4)$ | $0$ \quad $(0, 4, 1, 0, 0, 2)$ |
| $9$ | $6/5$ \quad $(0, 0, 3, 3, 0, 0)$ | **$-1/30$** \quad $(0, 5, 1, 2, 0, 0)$ |

Thus, across all $q \in \{0, 1\}$ facets, $Z_F$ is non-negative **except** possibly on full $9$-vertex facets with $q = 1$, where $Z_F \ge -1/30$.

### 5.4 Two-Quadrilateral Facets ($q = 2$): Affine Join ($n = 8$) and the Complete Labeled $6 \times 6$ Double-$5$-Line Table ($n = 9$)

There are two distinct regimes when $q = 2$ (two quadrilaterals on disjoint $4$-element supports $I, J$):

**Case 1: $n = 8, q = 2$ (Affine join of two quadrilaterals).**
The two disjoint $4$-element supports $I, J$ each have affine rank $3$ (planar quadrilaterals), and their union $I \cup J$ has affine rank $6$ (spanning the $5$-facet $F$). Therefore $F$ is combinatorially and affinely the **join** of two convex quadrilaterals: its $4$-ridges are the $4 + 4 = 8$ twofold pyramids obtained by joining one edge of either quadrilateral to the entire opposite quadrilateral (all $8$ of type $A$, so $T = B = C = J = 0, A = 8$), and its $1$-skeleton consists of the $4 + 4$ quadrilateral edges plus all $16$ cross-edges ($24$ original edges plus $2$ triangulation diagonals $\implies e'(F) = 26$, so $k_F = 26 - 40 + 15 = 1$). Evaluating (4.2) directly yields
$$L_F = 8 \times 160 = 1280, \qquad W_F = 8 + 12 + 4 - 12 - 2 = 10, \qquad Z_F = 10 - \frac{1280}{120} = -\frac{2}{3}. \tag{5.6}$$

**Case 2: $n = 9, q = 2$ (Two $5$-point Gale lines — non-equidistant invariance and exact $6 \times 6$ census).**
When $n = 9$ and $q = 2$, the two quadrilateral complements form two distinct $5$-point lines in the Gale projective plane $\mathbb{RP}^2$. Since $5 + 5 - 1 = 9$, these two lines must intersect at the $9$th Gale point and exhaust all $9$ points. Any third line in $\mathbb{RP}^2$ meets each of these two lines in at most one point, so it contains at most $2$ of the $9$ Gale points; hence there are **no** $4$-point or $3$-point lines, forcing $B = C = J = 0$.

**Proposition 5.2 (Non-Equidistant Chirotope Invariance and Positivity of $Z_F$ for $n = 9, q = 2$).**
*For every geometrically realizable $9$-vertex $5$-facet with $q = 2$ on the sparse-hyperplane branch, its oriented matroid (chirotope) and face lattice depend solely on the pair of balanced sign patterns on the two lines—**not** on equal spacing or cross-ratios of the coordinates along either line. Across all $6 \times 6 = 36$ labeled sign pairs, $24$ yield valid polytopal face lattices containing all $9$ vertices and both quadrilaterals, $12$ are rejected, exactly $8$ profiles $(A, k)$ occur, and every valid case satisfies*
$$Z_F \;=\; 6 + 2k - \frac{5}{6} A \;\ge\; 1 \;>\; 0.$$

*Proof.* Choose projective coordinates in $\mathbb{R}^3$ placing the intersection point (the $9$th Gale row) at $(0, 0, 1)$ (scaling the Gale basis so its actual row is positive) and the two $5$-point lines in the planes $y = 0$ and $x = 0$. After positive rescaling of each row (which preserves the oriented matroid and all positive circuits) and relabeling the four non-intersection points on each line by strictly increasing parameter order $t_1 < t_2 < t_3 < t_4$ and $u_1 < u_2 < u_3 < u_4$, the $9$ Gale rows take the canonical form
$$g_i = \epsilon_i (1, 0, t_i) \quad (1 \le i \le 4), \qquad g_{4+j} = \eta_j (0, 1, u_j) \quad (1 \le j \le 4), \qquad g_9 = (0, 0, 1),$$
with $\epsilon_i, \eta_j \in \{\pm 1\}$. Projecting along the normal to the second line ($x$-coordinate) recovers the unique $2 + 2$ affine circuit of the opposite quadrilateral, so $\epsilon = (\epsilon_1, \epsilon_2, \epsilon_3, \epsilon_4)$ contains exactly two $+1$'s and two $-1$'s; symmetrically $\eta = (\eta_1, \eta_2, \eta_3, \eta_4)$ contains exactly two $+1$'s and two $-1$'s ($6$ choices each, $36$ ordered pairs in total).

Compute every $3 \times 3$ determinant $\det(g_a, g_b, g_c)$ ($a < b < c$):
- Three rows on the same $5$-point line: $\det = 0$.
- Two rows from the first line ($i < i'$) and one non-intersection row from the second line ($4 + j$):
  $$\det\bigl(\epsilon_i(1, 0, t_i),\, \epsilon_{i'}(1, 0, t_{i'}),\, \eta_j(0, 1, u_j)\bigr) \;=\; \epsilon_i \epsilon_{i'} \eta_j (t_{i'} - t_i),$$
  whose sign depends **only** on $\epsilon_i \epsilon_{i'} \eta_j$ (since $t_{i'} - t_i > 0$).
- Symmetrically, one row from the first line and two rows from the second line ($j < j'$) give $\pm \epsilon_i \eta_j \eta_{j'} (u_{j'} - u_j)$, depending only on $\epsilon_i \eta_j \eta_{j'}$.
- One non-intersection row from each line plus $g_9 = (0, 0, 1)$ gives $\epsilon_i \eta_j$, independent of all $t_i, u_j$.

Notice that **$t_i - u_j$ never appears**, nor does any cross-ratio! The entire oriented chirotope (all $\binom{9}{3} = 84$ determinant signs, as well as the signs of all $2 \times 2$ minors on rank-$2$ triples) is identically invariant under arbitrary strictly increasing perturbations of $(t_1, t_2, t_3, t_4)$ and $(u_1, u_2, u_3, u_4)$. Setting $t_i = i - 1$ and $u_j = j - 1$ therefore loses zero generality.

For each of the $36$ sign pairs $(\epsilon, \eta)$, we determine all minimal positive circuits of size $3$ (collinear triples with strictly same-sign alternating $2 \times 2$ minors in a non-degenerate coordinate projection) and size $4$ (coplanar-free quadruples with strictly same-sign alternating $3 \times 3$ cofactors), form the intersection closure of their complements, and retain all patterns in which all $9$ singletons and both quadrilateral supports $\{1,2,3,4\}$ and $\{5,6,7,8\}$ appear as faces. For every retained face lattice, $B = C = J = 0$, $T = 18 + 2k - 2A$, $L_F / 120 = 18 + 2k - \frac{2}{3} A$, $W_F = 24 + 4k - \frac{3}{2} A$, and hence $Z_F = 6 + 2k - \frac{5}{6} A$.

**Complete Labeled $6 \times 6$ Double-$5$-Point-Line Sign Table.**
Indexing both rows ($\epsilon$) and columns ($\eta$) by the two positive-sign positions in $\{1, 2, 3, 4\}$ (so `12` denotes $(+,+,-,-)$, `13` denotes $(+,-,+,-)$, `14` denotes $(+,-,-,+)$, `23` denotes $(-,+,+,-)$, `24` denotes $(-,+,-,+)$, `34` denotes $(-,-,+,+)$), each entry reports `A/k` for accepted patterns and `-` for patterns rejected by the face-lattice condition:

| $\epsilon \backslash \eta$ | `12` | `13` | `14` | `23` | `24` | `34` |
|---|---|---|---|---|---|---|
| **`12`** | `-` | `9/2` | `8/3` | `8/3` | `7/4` | `-` |
| **`13`** | `9/2` | `10/4` | `9/4` | `9/4` | `8/4` | `-` |
| **`14`** | `8/3` | `9/4` | `8/3` | `8/3` | `7/2` | `-` |
| **`23`** | `8/3` | `9/4` | `8/3` | `8/3` | `7/2` | `-` |
| **`24`** | `7/4` | `8/4` | `7/2` | `7/2` | `6/0` | `-` |
| **`34`** | `-` | `-` | `-` | `-` | `-` | `-` |

Summary of the $36$ labeled entries: **$24$ accepted**, **$12$ rejected** (`-`), yielding **exactly $8$ realized $(A, k)$ profiles**:

| Profile $(A, k)$ | Multiplicity (out of $24$) | Simplex ridges $T = 18 + 2k - 2A$ | Exact $Z_F = 6 + 2k - \frac{5}{6} A$ |
|---|---:|---:|---:|
| $(6, 0)$ | $1$ (`24,24`) | $6$ | **$1$** (true minimum) |
| $(7, 2)$ | $4$ | $8$ | $25/6$ |
| $(7, 4)$ | $2$ | $12$ | $49/6$ |
| $(8, 3)$ | $8$ | $8$ | $16/3$ |
| $(8, 4)$ | $2$ | $10$ | $22/3$ |
| $(9, 2)$ | $2$ | $4$ | $5/2$ |
| $(9, 4)$ | $4$ | $8$ | $13/2$ |
| $(10, 4)$ | $1$ (`13,13`) | $6$ | $17/3$ |

Every valid $(n=9, q=2)$ facet therefore satisfies $Z_F \ge 1$ (strictly stronger than the $Z_F \ge 0$ needed for Equation (3)). Note that we do not need every retained combinatorial profile to be realized inside a centrally symmetric $6$-polytope; covering all realizable inputs suffices. $\square$

---

## 6. Global Deficit Compensation, Unified $16$-Bar Skew-Stress Readout, and Proof of Theorem 2

By Sections 5.3 and 5.4, the **only** $5$-facets of $P$ that can carry $Z_F < 0$ are:
1. Full $9$-vertex facets with $q = 1$, each contributing $Z_F \ge -1/30$; and
2. Eight-vertex double-quadrilateral facets ($n = 8, q = 2$, affine joins), each contributing $Z_F = -2/3$.

Let $M_9$ be the number of full $9$-vertex facets of $P$, and let $N$ be the number of $(n = 8, q = 2)$ facets of $P$.

### 6.1 Global Bound on Full $9$-Vertex Facets ($M_9 \le 64$)

**Lemma 6.1.** *Every centrally symmetric $6$-polytope $P$ with $9$ antipodal vertex pairs has at most $2^6 = 64$ full $9$-vertex facets.*

*Proof.* Fix one representative $v_1, \dots, v_9 \in \mathbb{R}^6$ from each antipodal pair. Every $5$-facet $F$ is uniquely determined by its normalized supporting linear functional $a_F \in (\mathbb{R}^6)^*$ satisfying $a_F(x) = 1$ for $x \in F$ and $|a_F(v_i)| \le 1$ for all $i = 1, \dots, 9$. If $F$ has $9$ vertices, it selects exactly one vertex $\pm v_i$ from each pair, so the evaluation vector $\bigl(a_F(v_1), \dots, a_F(v_9)\bigr)$ belongs to the intersection $E \cap \{\pm 1\}^9$, where $E := \{(a(v_1), \dots, a(v_9)) : a \in (\mathbb{R}^6)^*\} \subset \mathbb{R}^9$ is a $6$-dimensional linear subspace. Any $6$-dimensional subspace of $\mathbb{R}^9$ projects injectively onto some $6$ coordinate axes; hence $|E \cap \{\pm 1\}^9| \le |\{\pm 1\}^6| = 64$. Because $a_F$ is uniquely determined by its evaluation on the full-rank set $\{v_1, \dots, v_9\}$, distinct $9$-vertex facets yield distinct sign vectors in $E \cap \{\pm 1\}^9$, proving $M_9 \le 64$. $\square$

### 6.2 Unified $16$-Bar Skew-Stress Readout Map $S_- \to \mathbb{R}^8$ ($N \le \min(36, 2^t)$)

**Proposition 6.2 (Unified $16$-Bar Skew-Stress Readout).**
*On the $v = 18$ sparse-hyperplane branch, the number $N$ of $(n = 8, q = 2)$ double-quadrilateral facets of $P$ satisfies*
$$N \;\le\; \min(36,\, 2^t) \quad (t \ge 1), \qquad t = 0 \implies N = 0, \qquad \text{and hence} \qquad \frac{2}{3} N \;\le\; 8t \quad \text{for all } t \ge 0. \tag{6.1}$$

*Proof.* If $N = 0$, the claim is trivial. Suppose $N \ge 1$, and pick any $(n = 8, q = 2)$ facet $F_0$. Its two quadrilaterals determine two disjoint $4$-element supports $I, J \subset \{1, \dots, 9\}$ of minimal linear circuits among the $9$ antipodal representatives $\{v_1, \dots, v_9\}$. By Section 5.1(2), any two distinct $4$-element linear circuits among $\{v_1, \dots, v_9\}$ are disjoint; since $9 < 12$, there cannot exist a third $4$-element support distinct from $I$ and $J$. Therefore **every** $(n = 8, q = 2)$ facet $F$ of $P$ uses the **exact same** pair of disjoint $4$-element supports $I = \{1, 2, 3, 4\}$ and $J = \{5, 6, 7, 8\}$ (leaving the $9$th pair $\{v_9, -v_9\}$ unused).

Fix once and for all two nonzero linear circuit vectors $c = (c_1, c_2, c_3, c_4) \in (\mathbb{R} \setminus \{0\})^4$ and $d = (d_1, d_2, d_3, d_4) \in (\mathbb{R} \setminus \{0\})^4$ satisfying
$$\sum_{i=1}^4 c_i v_i = 0, \qquad \sum_{j=1}^4 d_j v_{4+j} = 0.$$
Now let $F$ be **any** $(n = 8, q = 2)$ facet of $P$. Its $8$ vertices are $x_i := \sigma_i v_i$ ($i = 1, \dots, 4$) and $y_j := \tau_j v_{4+j}$ ($j = 1, \dots, 4$) for a unique sign vector $(\sigma, \tau) \in \{\pm 1\}^4 \times \{\pm 1\}^4$. Setting $a_i := c_i \sigma_i$ and $b_j := d_j \tau_j$, we have
$$\sum_{i=1}^4 a_i x_i = \sum_{i=1}^4 c_i v_i = 0, \qquad \sum_{j=1}^4 b_j y_j = \sum_{j=1}^4 d_j v_{4+j} = 0.$$
Because $F$ lies on an affine supporting hyperplane $\ell(x) = 1$, applying $\ell$ to both identities yields
$$\sum_{i=1}^4 a_i = 0, \qquad \sum_{j=1}^4 b_j = 0.$$
Since each $4$-element circuit is minimal and $x_1, \dots, x_4$ are vertices of a convex quadrilateral, the four nonzero scalars $a_i = c_i \sigma_i$ must have exactly two positive and two negative entries (the $2 + 2$ quadrilateral relation); similarly, $b_j = d_j \tau_j$ has two positive and two negative entries. Thus there are at most $\binom{4}{2} = 6$ possibilities for $\sigma$ and at most $6$ for $\tau$. Because the $8$ vertices of $F$ span its $5$-dimensional supporting affine hyperplane, distinct facets $F$ have distinct sign vectors $(\sigma, \tau) \in \{\pm 1\}^8$. This proves **$N \le 6^2 = 36$**.

To control small $t$, we embed each $(n = 8, q = 2)$ facet $F$ into the **same** global skew-symmetric stress space $S_-$ of $P$ and read out $(\sigma, \tau)$ via a **single facet-independent linear map** $\Psi : S_- \to \mathbb{R}^8$:
1. **Construction of $\omega^{(F)} \in S_-$**: Because $F$ is the affine join of its two quadrilaterals, all $16$ cross-bars $\{x_i, y_j\}$ ($1 \le i, j \le 4$) are original edges of $F$ (and hence of $P$), and by central symmetry all $16$ antipodal bars $\{-x_i, -y_j\}$ are original edges of $-F$ (disjoint from $F$). Assign the mixed skew-symmetric stress weights
   $$\omega^{(F)}(x_i, y_j) := a_i b_j = (c_i \sigma_i)(d_j \tau_j), \qquad \omega^{(F)}(-x_i, -y_j) := -a_i b_j,$$
   and zero on every other bar of $G = (V, E')$. Notice $\omega^{(F)}$ is nonzero (since $a_i b_j \neq 0$) and strictly skew-symmetric ($\omega^{(F)}(-e) = -\omega^{(F)}(e)$). At each vertex $x_i$ of $F$, the net force is
   $$\sum_{j=1}^4 a_i b_j (x_i - y_j) \;=\; a_i \biggl(x_i \sum_{j=1}^4 b_j - \sum_{j=1}^4 b_j y_j\biggr) \;=\; 0;$$
   symmetrically, the net force vanishes at every $y_j$, at every antipodal vertex $-x_i, -y_j$, and trivially at $\pm v_9$ (incident to zero weighted bars). Hence $\omega^{(F)} \in S_- \setminus \{0\}$. In particular, **$t = 0 \implies N = 0$**.
2. **Single fixed-coordinate linear readout map $\Psi : S_- \to \mathbb{R}^8$**: On the fixed global graph $G = (V, E')$, for any global skew-symmetric stress $\omega \in S_-$ and any indices $1 \le i, j \le 4$, let $X^+_{ij}(\omega)$ denote the weight of $\omega$ on the edge $\{+v_i, +v_{4+j}\}$ ($0$ if absent) and $X^-_{ij}(\omega)$ denote the weight on $\{+v_i, -v_{4+j}\}$ ($0$ if absent). Evaluate $X^+_{ij}$ and $X^-_{ij}$ on $\omega^{(F)}$:
   - If $\sigma_i = +1$, then $+v_i = x_i \in F$, so the unique active bar incident to $+v_i$ on the $(i, j)$-pair connects $+v_i$ to $y_j = \tau_j v_{4+j}$ with weight $a_i b_j = (+c_i)(d_j \tau_j) = c_i d_j \tau_j$.
   - If $\sigma_i = -1$, then $+v_i = -x_i \in -F$, so the unique active bar incident to $+v_i$ on the $(i, j)$-pair connects $+v_i$ to $-y_j = (-\tau_j) v_{4+j}$ with weight $-a_i b_j = -(-c_i)(d_j \tau_j) = c_i d_j \tau_j$.
   In **both** cases, the unique nonzero entry among $\{X^+_{ij}(\omega^{(F)}), X^-_{ij}(\omega^{(F)})\}$ lies at sign $\sigma_i \tau_j$ and takes the exact value $c_i d_j \tau_j$! Therefore, unconditionally for every $1 \le i, j \le 4$:
   $$\frac{X^+_{ij}(\omega^{(F)}) + X^-_{ij}(\omega^{(F)})}{c_i d_j} \;=\; \tau_j, \qquad \frac{X^+_{ij}(\omega^{(F)}) - X^-_{ij}(\omega^{(F)})}{c_i d_j} \;=\; \sigma_i. \tag{6.2}$$
   Fixing a single reference index $i_0 = 1, j_0 = 1$, define the **facet-independent linear map** $\Psi : S_- \to \mathbb{R}^8$ by
   $$\Psi(\omega) \;:=\; \Biggl(\frac{X^+_{i,1}(\omega) - X^-_{i,1}(\omega)}{c_i d_1}\Biggr)_{i=1}^4 \;\oplus\; \Biggl(\frac{X^+_{1,j}(\omega) + X^-_{1,j}(\omega)}{c_1 d_j}\Biggr)_{j=1}^4.$$
   Crucially, $\Psi$ depends only on the global graph $G$ and the fixed constants $c, d$—**never** on $F$, and we never need to superimpose stresses from different facets. By (6.2), $\Psi(\omega^{(F)}) = (\sigma, \tau) \in \{\pm 1\}^8$ for every $(n=8, q=2)$ facet $F$, so $\Psi(S_-) \cap \{\pm 1\}^8$ contains at least $N$ distinct hypercube vertices. Because $\dim \Psi(S_-) \le \dim S_- = t$, projecting $\Psi(S_-)$ injectively onto $t$ coordinate axes yields **$N \le 2^t$**.

Finally, combining $N = 0$ ($t = 0$), $N \le 2^t$ ($t = 1, 2$, giving $\frac{2}{3}N \le \frac{4}{3}, \frac{8}{3} \le 8, 16$), and $N \le 36$ ($t \ge 3$, giving $\frac{2}{3} N \le 24 \le 8t$) proves $\frac{2}{3} N \le 8t$ for all $t \ge 0$. $\square$

### 6.3 Proof of Theorem 2

Substituting Lemma 6.1 ($M_9 \le 64$, each with $Z_F \ge -1/30$), Proposition 6.2 ($\frac{2}{3} N \le 8t$), and Sections 5.3–5.4 ($Z_F \ge 0$ on all other facets) into Equation (3) yields
$$s(P) \;\ge\; 733 + 8t - \frac{64}{30} - \frac{2}{3} N \;\ge\; 733 - \frac{32}{15} \;=\; \frac{10963}{15} \;=\; 729 + \frac{28}{15} \;>\; 729.$$
This contradicts $s(P) \le 729$. Thus no non-Hanner centrally symmetric $6$-polytope with $f_0(P) \le 18$ can satisfy $s(P) \le 729$. By polar duality ($s(P^\circ) = s(P)$, swapping $f_0 \leftrightarrow f_5$ and preserving the Hanner class), the same conclusion holds whenever $\min(f_0(P), f_5(P)) \le 18$. Every $6$-dimensional Hanner polytope achieves $s(P) = 3^6 = 729$, completing the proof of Theorem 2. $\square$

---

## 7. Exact Coordinate $6$-Polytope Specimens, Mechanically Verified Arithmetic Core, and Reproducibility

### 7.1 Five Exact Coordinate $6$-Polytope Specimens

To regression-test every structural identity (Eqs. (1)–(2), A'Campo-Neuen's $g_3 \ge 5$, the $A$-ridge phenomenon, and the single-graph $16$-bar readout map) on concrete $6$-polytopes built directly from integer coordinates without any floating-point hull library, we construct five exact antipodal representative families in $\mathbb{Z}^6$:

1. **`H16` ($C_3 \oplus C_3$, $16$ vertices, Hanner)**: Free sum of two $3$-cubes, with $8$ antipodal representatives $(1, a, b, 0, 0, 0)$ and $(0, 0, 0, 1, a, b)$ for $a, b \in \{-1, 1\}$.
2. **`H18` ($(B_4 \times [-1, 1]) \oplus [-1, 1]$, $18$ vertices, Hanner)**: Free sum of a prism over the $4$-dimensional cross-polytope $B_4$ with a segment, given by $9$ representatives $(e_i, \pm 1, 0)$ ($i = 1, \dots, 4$) and $(0, 0, 0, 0, 0, 1)$.
3. **`Q18` ($18$ vertices, non-Hanner sparse-branch witness)**: Scale the $8$ representatives of `H16` by $5$ and adjoin the $9$th representative $(1, 2, 4, 2, 4, 3)$. All $\binom{9}{7} = 36$ seven-representative subsets have full linear rank $6$ (so `Q18` satisfies the exact rank cap of the sparse $9$-pair branch). Directly from coordinates, `Q18` exhibits:
   - $6$-vertex $A$-type $4$-ridges (twofold pyramids over quadrilaterals) with exact complete flag count $160$—confirming concretely that pyramidal $6$-vertex $4$-ridges cannot be omitted from the classification;
   - exactly **$N = 24$** shared-support $(n = 8, q = 2)$ double-quadrilateral facets on the **single actual graph** of `Q18`, with $t = 15$, $M_9 = 4$ full $9$-vertex facets, and $D = 12$ quadrilateral $2$-faces. For every one of these $24$ facets, all $16$ mixed bars and their $16$ antipodes exist in $E(\text{Q18})$, the constructed skew stress achieves exact zero force at all $18$ vertices, and the single fixed-coordinate linear readout map $\Psi : S_- \to \mathbb{R}^8$ recovers $24$ pairwise distinct sign vectors in $\{\pm 1\}^8$.
4. **`M16` and `M18` (Centrally symmetric moment polytopes, $16$ and $18$ vertices)**: Representatives $v_i = (1, i, i^2, i^3, i^4, i^5)$ for $i = 1, \dots, p$ ($p = 8, 9$). Their explicit rational Gale kernel columns are $g^{(h)}_i = i^h / \prod_{j \neq i} (i - j)$ for $0 \le h < p - 6$ (verified by Lagrange's leading-coefficient identity).

Exact face vectors, toric invariants, non-empty face counts $s(P)$, and complete flag counts $L(P)$ computed directly from integer Bareiss determinants and face-lattice intersection closure:

| Specimen | $f$-vector $(f_0, f_1, f_2, f_3, f_4, f_5)$ | $s(P)$ | Complete flags $L(P)$ | $D$ | $e'$ | $t$ | $(E_3, E_4, K)$ | $(U, V)$ | $g_3$ |
|---|---|---:|---:|---:|---:|---:|---|---|---:|
| **`H16`** | $(16, 88, 204, 240, 144, 36)$ | $729$ | $46{,}080$ | $12$ | $100$ | $8$ | $(96, 144, 0)$ | $(72, 36)$ | $17$ |
| **`H18`** | $(18, 88, 200, 240, 146, 36)$ | $729$ | $46{,}080$ | $24$ | $112$ | $8$ | $(112, 182, 4)$ | $(108, 8)$ | $15$ |
| **`Q18`** | $(18, 114, 308, 412, 268, 68)$ | $1{,}189$ | $78{,}240$ | $12$ | $126$ | $15$ | $(102, 174, 0)$ | $(100, 38)$ | $27$ |
| **`M16`** | $(16, 106, 348, 580, 464, 142)$ | $1{,}657$ | $111{,}360$ | $0$ | $106$ | $11$ | $(0, 0, 0)$ | $(12, 14)$ | $23$ |
| **`M18`** | $(18, 128, 436, 746, 614, 194)$ | $2{,}137$ | $147{,}360$ | $0$ | $128$ | $16$ | $(0, 0, 0)$ | $(10, 12)$ | $31$ |

All five specimens satisfy Equation (1) and A'Campo-Neuen's $g_3 \ge 5$ identically; on both non-Hanner $9$-pair specimens (`Q18`, `M18`), every single $5$-facet satisfies the per-facet flag identity (2) and the global apportionment inequality (4.3).

### 7.2 Scope of Mechanical Verification and Execution Record

The standalone verifier [`verify_kalai_d6_min_f0_f5_le18.py`](verify_kalai_d6_min_f0_f5_le18.py) uses only the Python 3.9 standard library with exact integer and `Fraction` arithmetic (pure 7-bit ASCII, pure LF, maximum line width $107 \le 115$ columns, no shebang, zero floats, zero bare `assert`, zero `ast.Div`, zero `Path.write_text`, Python 3.9 AST-validated, with `sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))` and `sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))` as the first two statements of `main()`). It independently verifies seven exact algebraic/combinatorial modules plus a physical source-mutation test suite:

1. `rigidity`: Exact integer row-rank verification of $B_4$ ($24$ bars, rank $22$) and $H_{20}$ ($20$ bars, rank $19$).
2. `ridges`: Face-lattice generation from sign-partition facet rules for all $5$ four-ridge types $(T, A, B, C, J)$, certifying exact flags $(120, 160, 180, 192, 216)$, toric $g_2$ $(0, 0, 0, 0, 1)$, quad/pyramid/bipyramid counts, and unit-increment flag formulas.
3. `farkas`: Affine-basis verification of the $f_0 = 16$ Farkas identity (3.6) at $0$ and all $4$ standard basis vectors, the $4$-branch stratified bounds $(2495/3, 823, 4153/5, 2539/3)$ with minimum $823$, the unconditional $n \le 7$ floor $1497/2 > 729$, and the conditional $9$-pair global arithmetic $733 - 64/30 = 10963/15 > 729$.
4. `local`: Exhaustive integer outer-approximation table for $n \in \{6, 7, 8, 9\}, q \in \{0, 1\}$ confirming minima $(2, 7/3, 31/15, 6/5)$ and $(\text{none}, 1/2, 0, -1/30)$, the $n \le 7$ ratio minimum $W'/(1+u+k) = 17/4$, the join facet score $-2/3$, and the binary-rank inequality $\frac{2}{3}\min(36, 2^t) \le 8t$ ($t = 1, \dots, 24$).
5. `double`: Complete $36$-pattern double-$5$-line Gale census verifying exact chirotope invariance under two independent non-equidistant strictly increasing spacings, exact match of all $36$ cells of the labeled $6 \times 6$ table ($24$ accepted, $12$ rejected), exact $8$-profile multiplicities, exact formula $Z_F = 6 + 2k - \frac{5}{6}A$, and true minimum $\min Z = 1$.
6. `readout`: All $36$ abstract $18$-vertex skew-stress patterns (two orthogonal $3$-spaces plus $9$th pair), verifying exact $6$-coordinate zero force at all $18$ vertices and injectivity of the fixed-coordinate linear readout map.
7. `sample`: Direct coordinate construction via exact Bareiss determinants (with divisibility checks) for all five specimens (`H16`, `H18`, `Q18`, `M16`, `M18`), certifying Lagrange Gale kernels for `M16`/`M18`, exact $f$-vectors, $s(P)$, $L(P)$, Eq. (1), $g_3 \ge 5$, per-facet Eq. (2) and Eq. (4.3) on `Q18`/`M18`, plus the complete single-graph census of `Q18` ($N = 24$ balanced distinct readouts, $t = 15$, $M_9 = 4$, $D = 12$, $36/36$ rank-$6$ seven-tuples, and $160$-flag $A$-ridge witness).

**Verified Execution Record (Windows x86-64, CPython 3.9.13 and CPython 3.12.5, `PYTHONUTF8=0` and `PYTHONUTF8=1`)**:
- Source file `verify_kalai_d6_min_f0_f5_le18.py`: `27,278` bytes (`678` lines, max line width `107`), SHA-256 `98e102cba83b1f78e2bc5469325a6a24aa00c576641f42e379532679435ba98d`.
- Across all $8$ execution configurations (`CPython 3.9.13` / `CPython 3.12.5` $\times$ `PYTHONUTF8=0` / `1` $\times$ `-B -S` / `-B -S -O`): exit code `0`, `0` bytes on `stderr`, `34/34` physical temporary-file source mutants killed cleanly in **both** `-B -S` and `-B -S -O` modes (`68` child process rejections with exit code `23`, empty `stdout`, and exact `FAIL <tag>` diagnostics on `stderr`), and byte-identical `370`-byte ASCII/LF `stdout`:
  - `stdout` SHA-256: `5b89ccf25e3b822457f7983c453c830d2eb1b91420da4ad898195ec394fd5215`.

**Honest Verification Boundary**: Finite exact arithmetic regression tests certify the finite algebraic identities, Gale tables, rigidity ranks, readout maps, coordinate specimens, and mutant sensitivity; they do not replace the continuous polyhedral and external theorems cited in Sections 1–6 (Whiteley static rigidity, Karu Hard Lefschetz, A'Campo-Neuen unimodality, De Loera et al. hyperplane reduction, and the external flag-count input for Theorem 2).

---

## References

1. G. Kalai, *The number of faces of centrally-symmetric polytopes*, Graphs Combin. **5** (1989), 389–391.
2. J. A. De Loera, E. Fang, S. Guo, J. Lu, S. Morales, Y. Yao, and H. Zheng, *A Short Certified Proof of Kalai's $3^d$ Conjecture in Dimension Five* (v1, submitted 2026-12-19), `arXiv:2612.32282v1` (Thm. 1.1, §2.1 Prop. 2.6, §2.2 Lemma 2.7 & higher-dimensional remark, Cor. 2.8, §2.3 Lemma 2.9).
3. M. Winter, *A relation between Mahler volume and flag number for convex polytopes* (v1, submitted 2026-10-07), `arXiv:2610.09990v1` (Thm. 1, Cor. 2, §1.1).
4. OpenAI Math, *The symmetric Mahler conjecture and its equality cases* (preprint, September 22, 2026), `https://github.com/openai/math/tree/main/preprints/The-symmetric-Mahler-conjecture-and-its-equality-cases-September-22-2026` (Thm. 1.1; author Lean formalization notes at `https://github.com/openai/math/blob/main/lean/docs/087.md`; unrefereed preprint, distinct from `arXiv:2610.17090v1`).
5. M. Fradelizi and C. Lin, *On the symmetric Mahler conjecture in Funk geometry* (v1, submitted 2026-12-21), `arXiv:2612.35348v1` (Thm. 1.1 at $\tau = 0$ and $\tau = 1 - e^{-R}$, §1; unrefereed preprint).
6. D. Faifman, C. Vernicos, and C. Walsh, *Volume growth of Funk geometry and the flags of polytopes*, Geom. Topol. **29** (2025), no. 7, 3773–3811, `doi:10.2140/gt.2025.29.3773` (Thm. 1.2).
7. R. P. Stanley, *Generalized $h$-vectors, intersection cohomology of toric varieties, and related results*, in *Commutative Algebra and Combinatorics* (Kyoto, 1985), Adv. Stud. Pure Math. **11** (1987), 187–213, `https://math.mit.edu/~rstan/pubs/pubfiles/69.pdf` (Eulerian poset toric $h$/$g$-vector recursion and generalized Dehn–Sommerville symmetry).
8. R. P. Stanley, *On the number of faces of centrally-symmetric simplicial polytopes*, Graphs Combin. **3** (1987), 55–66, `doi:10.1007/BF01788529` (simplicial CS lower bounds).
9. W. Whiteley, *Infinitesimally rigid polyhedra. I. Statics of frameworks*, Trans. Amer. Math. Soc. **285** (1984), 431–465, `doi:10.1090/S0002-9947-1984-0752486-6` ($3$-dimensional triangulated spheres §§2–5; natural $d \ge 4$ static rigidity Thm. 8.6, p. 462).
10. K. Karu, *Hard Lefschetz theorem for nonrational polytopes*, Invent. Math. **157** (2004), 419–447, `arXiv:math/0112087` (Thm. 0.1).
11. K. Karu, *Lefschetz decomposition and the cd-index of fans*, Compos. Math. **142** (2006), 701–718, `arXiv:math/0509220v1`.
12. A. A'Campo-Neuen, *On toric $h$-vectors of centrally symmetric polytopes*, Arch. Math. (Basel) **87** (2006), no. 3, 217–226, `doi:10.1007/s00013-006-1139-6` (preprint *Lower Bounds for the Generalized $h$-Vectors of Centrally Symmetric Polytopes*, `arXiv:math/0301303v1`; Thm. 4.2: symmetry and unimodality of $h_P(x) - (1+x)^d$, giving $g_3 \ge 5$ in $d = 6$).
13. R. Sanyal, A. Werner, and G. M. Ziegler, *On Kalai's conjectures concerning centrally symmetric polytopes*, Discrete Comput. Geom. **41** (2009), 183–198, `arXiv:0708.3661` ($d = 4$, §2 triangulated $2$-skeleton stresses, counterexamples to Conjectures B/C).
14. R. Freij, M. Henze, M. W. Schmitt, and G. M. Ziegler, *Face numbers of centrally symmetric polytopes from split graphs*, Electron. J. Combin. **20** (2013), no. 1, Paper 32, `arXiv:1201.5790v1` (Hansen family attaining $3^d + 16$).
15. K. Fukuda, H. Miyata, and S. Moriyama, *Complete enumeration of small realizable oriented matroids*, Discrete Comput. Geom. **49** (2013), 359–381, `arXiv:1204.0645` (Thm. 1.2(b): $47{,}923$ combinatorial types of $5$-dimensional $9$-vertex polytopes, $322$ simplicial).
16. A. Padrol, *Polytopes with few vertices and few facets*, `arXiv:1503.04129` (§1 classification of $d + 2$ vertex polytopes).
17. S. Klee, E. Nevo, I. Novik, and H. Zheng, *A lower bound theorem for centrally symmetric simplicial polytopes*, Discrete Comput. Geom. **61** (2019), 541–561, `arXiv:1706.03447`.
18. I. Novik and H. Zheng, *The stresses on centrally symmetric complexes and the lower bound theorems*, `arXiv:2008.12503v4` (and *Transversal numbers of simplicial polytopes, spheres, and pure complexes*, `arXiv:2407.19693v2`).
19. R. Sanyal and M. Winter, *Kalai's $3^d$-conjecture for unconditional and locally anti-blocking polytopes*, `arXiv:2308.02909`.
20. G. Chambers and E. Portnoy, *A Note on Kalai's $3^d$ Conjecture*, Electron. J. Combin. **33** (2026), `doi:10.37236/13956`.
21. K. Kitamura, *Five-dimensional Kalai's $3^d$ conjecture repository*, `https://github.com/KitaKen1/kalai-three-pow-five`.
22. P. Wu and Q. Peng, *Central Hyperplane Sections of Hanner Polytopes and Kalai's $3^d$ Conjecture* (v1), `hexagon:2611.01416v1` (Thm. 1.1, Cor. 1.2, §§2–3; see also their December 2026 preprints `doi:10.5281/zenodo.24991430` and `doi:10.5281/zenodo.25255614`).
23. A. Bondarenko and D. Poliakova, *Flags, faces and Kalai's $3^d$ conjecture* (v1, submitted 2026-12-24), `arXiv:2612.40105v1`.
24. D. M. Jimenez Cuevas, *Boundary Covering Rigidity, Zonotope Characterization, and the Complete Resolution of Winter's Flag-Volume Equality Conjecture in Dimensions $d \le 4$*, `arXiv:2612.27953v1` (see also A. Chor, *Kalai's flag conjecture for locally anti-blocking polytopes*, `arXiv:2507.22284v2`).
25. Adjacent surveyed literature: M.-C. Brandenburg, J. A. De Loera, and C. Meroni (`arXiv:2304.14239`); A. Birkemeyer, A. E. Brose, M.-C. Brandenburg, and N. Prün (`arXiv:2609.16195v1`); A. Padrol, E. Philippe, and F. Santos, *Many regular triangulations and many polytopes*, Math. Ann. **389** (2024), no. 1, 745–763, `doi:10.1007/s00208-023-02652-4`; OpenAI Math, *Symplectic Balls in Symmetric Polar Products* (September 22, 2026), `https://github.com/openai/math/tree/main/preprints/Symplectic-Balls-in-Symmetric-Polar-Products-September-22-2026`; A. Padrol and G. Poullot (`arXiv:2512.05307`); and Y. Xie, *What the Machine Invented: Mining New Mathematical Instruments from OpenAI's October 2026 Release of AI-Generated Mathematics* (`arXiv:2610.17090v1`, explicitly not the primary Mahler proof preprint).

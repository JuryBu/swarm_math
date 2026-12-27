# Kalai's $3^d$ Conjecture in Dimension $6$ for $\min(f_0, f_5) \le 18$: Unconditional Farkas Certificates, Full-Flag Apportionment, Local Gale Conics, and Unified Skew-Stress Readouts

## Problem Statement, Explicit Dependency Split, Attribution, and Scope

- **Target Problem**: **G. Kalai**, *The number of faces of centrally-symmetric polytopes*, Graphs Combin. **5** (1989), 389–391 (Conjecture A). Every centrally symmetric $d$-polytope $P \subset \mathbb{R}^d$ (centered at $0$) should satisfy $s(P) := 1 + \sum_{i=0}^{d-1} f_i(P) \ge 3^d$, with equality iff $P$ is affinely equivalent to a $d$-dimensional Hanner polytope. Here we treat dimension **$d = 6$** ($3^6 = 729$) under the low-vertex / low-facet truncation **$\min(f_0(P), f_5(P)) \le 18$**.
- **Explicit Split Between Unconditional and Flag-Bound Conditional Theorems**:

| Theorem / Regime | External Mahler / Flag Input? | Main Statement & Sparse-Hyperplane Rational Floor |
|---|---|---|
| **Theorem 1(a)** ($\min(f_0, f_5) \le 16$) | **NONE (Unconditional)** | $s(P) \ge 729$, equality iff $P$ is Hanner. Hyperplane reduction eliminates $\le 14$; exact affine Farkas identity gives $s \ge 3677/5 > 729$, tightened by $4$-branch stress stratification to $s \ge 823$ on the sparse-hyperplane branch. |
| **Theorem 1(b)** ($f_0 = 18$ or $f_5 = 18$, every $5$-facet on that $9$-pair side has $\le 7$ vertices) | **NONE (Unconditional)** | $s(P) \ge 729$, equality iff $P$ is Hanner. Coarser $A$-bill $W'_F/(1+u+k) \ge 17/4$ + A'Campo-Neuen's $g_3 \ge 5$ gives $s \ge 1497/2 = 748.5 > 729$ on the sparse-hyperplane branch. |
| **Theorem 2** ($\min(f_0, f_5) \le 18$, general $9$-pair case) | **YES (Conditional)** on 6D symmetric Mahler $|P||P^\circ| \ge 4^6/6!$, or more weakly on $L(P) \ge 2^6 \cdot 6! = 46{,}080$ on the sparse $9$-pair branch | $s(P) \ge 729$, equality iff $P$ is Hanner. Full-flag apportionment + local Gale conic budgets + non-equidistant double-$5$-line census ($\min Z = 1$) + unified $16$-bar readout ($N \le \min(36, 2^t)$) give $s \ge 10963/15 = 729 + 28/15 > 729$ on the sparse-hyperplane branch. |

- **Transparent External Attribution for $L(P) \ge 46{,}080$ (Theorem 2 only)**:
  - **Route A**: **M. Winter** (`arXiv:2610.09990v1`, Oct 7, 2026, Corollary 2 for centrally symmetric bodies: $|P||P^\circ| \le 2^d L(P)/(d!)^2$, distinct from Thm. 1 for difference bodies) combined with the September 22, 2026 **OpenAI Math symmetric Mahler preprint** (`github.com/openai/math`, Thm. 1.1: $|P||P^\circ| \ge 4^d/d!$; author Lean notes in `lean/docs/087.md`). Transparently noted: that preprint has not undergone journal peer review here, its Lean code is not recompiled here, and it is explicitly **not** conflated with Xie's methodology survey `arXiv:2610.17090v1`.
  - **Route B**: **M. Fradelizi and Y. Lin** (`arXiv:2612.35348v1`, Dec 21, 2026, Thm. 1.1 at $\tau = 0$ giving $|P||P^\circ| \ge 4^d/d!$, and $\tau = 1 - e^{-R}$ combined with the Funk-ball flag-volume asymptotic of **Faifman–Vernicos–Walsh**, *Geom. Topol.* **29**, 2025, Thm. 1.2, directly yielding $L(P) \ge 2^d d!$). Transparently noted: this is also a recent unrefereed arXiv preprint absorbing/generalizing prior ideas.
- **Delimited Prior-Art Attribution**:
  - **De Loera–Fang–Guo–Lu–Morales–Yao–Zheng** (`arXiv:2612.32282v1`, Dec 19, 2026) is explicitly credited for $d = 5$ (Thm. 1.1), the general central hyperplane reduction (Lemma 2.7 + higher-dimensional remark *"applies to higher dimensions as well"*, directly covering $\min(f_0, f_5) \le 14$ in $d = 6$), and the two-local-stress paradigm (Prop. 2.6), while its Cor. 2.8 and Lemma 2.9 ($f_0 = 16$) are $5$-dimensional.
  - **R. P. Stanley (1987)** (*Adv. Stud. Pure Math.* **11**, 187–213, `pubfiles/69.pdf`) supplies the general non-simplicial Eulerian poset toric $h$/$g$-vector recursion and generalized Dehn–Sommerville symmetry (separately from Stanley's simplicial CS bound `pubfiles/74.pdf`); **W. Whiteley (1984)** supplies both $3$-dimensional triangulated-sphere static rigidity and Theorem 8.6 ($d \ge 4$); **K. Karu** (`math/0112087`, Thm. 0.1) supplies $g_3 \ge 0$ and **A. A'Campo-Neuen** (`math/0301303`, Thm. 4.2) supplies $g_3 \ge 5$ without rationality assumptions.
- **Honest Scope Boundaries**:
  - The regime $f_0(P), f_5(P) \ge 20$ in dimension $6$ remains **open** (up to $7$-vertex $4$-ridges, $2$-dimensional affine relations, and parallel Gale points).
  - The numerical floors $823$, $1497/2$, and $10963/15$ hold **only** on the sparse-hyperplane reduction branch, **not** for arbitrary non-Hanner $6$-polytopes (cf. the Freij–Henze–Schmitt–Ziegler split-graph Hansen family achieving $3^6 + 16 = 745$).
  - Mechanical verification covers the finite exact arithmetic/combinatorial kernels and coordinate specimens, not a full Lean formalization. No universal or priority claim is made.

## Main Technical Components (`proof.md`)

1. **Skew-Symmetric Stress Decomposition & $B_4/H_{20}$ Rigidity Boundary (`proof.md`, §2)**:
   - Antipodally paired triangulation of $2$-faces without new vertices; parity split of infinitesimal displacements yields $t := \dim S_- = (e' - 6v + 12)/2$ and $\dim S_+ = (e' - 6v + 30)/2$.
   - Single-pair bound $t \ge k_F$, non-adjacent two-pair bound $t \ge k_F + k_G$, and universal sparse-$9$-pair two-pair bound $t \ge k_F + k_G - 1$. Explicit $B_4$ ($24$ bars, rank $22$) and $H_{20}$ ($20$ bars, rank $19$) rigidity boundary witness.
2. **Unconditional $f_0 \le 16$ Affine Farkas Certificate (`proof.md`, §3)**:
   - On the sparse-hyperplane $f_0 = 16$ branch, all $4$-ridges are $4$-simplices ($D = E_3 = E_4 = K = 0$), yielding
     $$5\,s(P) = 3677 + 92(f_1 - 84) + 16(m - 16) + 24\,g_3(P) + 2(3U - 2V) \;\ge\; 3677,$$
     tightened across $j = \max_F k_F \in \{0, 1, 2, 3\}$ to $s(P) \ge \min(2495/3, 823, 4153/5, 2539/3) = 823$.
3. **Four-Class $6$-Vertex $4$-Ridge Classification & $3$-Dimensional Link Apportionment (`proof.md`, §4)**:
   - Complete $5$-type classification of $\le 6$-vertex $4$-ridges ($T, A, B, C, J$) with flag counts $(120, 160, 180, 192, 216)$ and toric $g_2$ $(0, 0, 0, 0, 1)$, proving pyramidal classes $A$ and $B$ cannot be dropped.
   - Stanley (1987) toric master identity (Eq. (1)), facet flag identity (Eq. (2)), and $3$-dimensional quadrilateral-link Euler apportionment ($3\ell/2 + 1$, surplus $2e_H - 3v_H \ge 0$), giving both the unconditional $n \le 7$ bound $1497/2$ and the conditional master inequality $s(P) \ge 733 + 8t + \sum_F Z_F$ (Eq. (3)).
4. **Local Gale Budgets, Rank-$1$ Stress Conic Bézout Bound, and Labeled $6 \times 6$ Double-$5$-Line Table (`proof.md`, §5)**:
   - Missing-edge and short-flat budgets ($4q + 3z + 2(C+J) \le 8$ for $n=8$; $10q + 6z + 3(C+J) \le 36$, $z \le 3$, $q=1 \Rightarrow z \le 1$ for $n=9$).
   - Rank-$1$ stress matrix conic Bézout proof of $J \le (0, 1, 2, 4, 5, 8, 12)_k$, producing the exact outer-approximation table ($q = 0$: $2, 7/3, 31/15, 6/5$; $q = 1$: none, $1/2, 0, -1/30$).
   - Non-equidistant chirotope invariance and full labeled $6 \times 6$ table for $(n = 9, q = 2)$: $24$ accepted, $12$ rejected, $8$ profiles $(A, k) \in \{(6,0),(7,2),(7,4),(8,3),(8,4),(9,2),(9,4),(10,4)\}$, exact formula $Z_F = 6 + 2k - 5A/6$, and true minimum $\min Z_F = 1$ (stronger than $0$).
5. **Global Compensation & Unified $16$-Bar Skew-Stress Readout (`proof.md`, §6)**:
   - At most $2^6 = 64$ full $9$-vertex facets ($Z_F \ge -1/30$).
   - Fixed-coordinate linear readout map $\Psi : S_- \to \mathbb{R}^8$ on the $16$ mixed cross-bars of shared supports $I, J$, proving $N \le \min(36, 2^t)$ ($t = 0 \Rightarrow N = 0$), $\frac{2}{3}N \le 8t$, and $s(P) \ge 733 - 64/30 = 10963/15 > 729$.
6. **Five Exact Coordinate $6$-Polytope Specimens (`proof.md`, §7)**:
   - Exact Bareiss-determinant constructions for `H16` ($s=729, L=46{,}080$), `H18` ($s=729, L=46{,}080$), `Q18` ($s=1{,}189, L=78{,}240$, with $N = 24$ single-graph balanced readouts, $t = 15$, $4$ full $9$-facets, $12$ quads, and $160$-flag $A$-ridges), `M16` ($s=1{,}657, L=111{,}360$), and `M18` ($s=2{,}137, L=147{,}360$).

## Files & Reproducible Verification

| File | Description |
|---|---|
| [`proof.md`](proof.md) | Complete self-contained research monograph (Abstract, Sections 1–7, dependency architecture diagram, prior-art boundaries table, complete labeled $6 \times 6$ double-$5$-line Gale sign table, coordinate specimen census, and 25-entry primary bibliography) |
| [`verify_kalai_d6_min_f0_f5_le18.py`](verify_kalai_d6_min_f0_f5_le18.py) | Standalone Python 3.9+ stdlib-only exact integer/`Fraction` verifier (pure 7-bit ASCII, pure LF, $\le 115$ cols, no shebang, zero floats, zero bare `assert`, zero `ast.Div`, zero `Path.write_text`) with 34 physical source-mutation tests |

### Verification Commands

```sh
PYTHONUTF8=0 python -B -S verify_kalai_d6_min_f0_f5_le18.py
PYTHONUTF8=0 python -B -S -O verify_kalai_d6_min_f0_f5_le18.py
```

**Verified Execution Record (Windows x86-64, CPython 3.9.13 and CPython 3.12.5, `PYTHONUTF8=0` and `PYTHONUTF8=1`)**:
- Source file `verify_kalai_d6_min_f0_f5_le18.py`: `27,278` bytes (`678` lines, max width `107` cols), SHA-256 `98e102cba83b1f78e2bc5469325a6a24aa00c576641f42e379532679435ba98d`.
- Across all $8$ interpreter/flag/encoding combinations (`-B -S` and `-B -S -O`, `PYTHONUTF8=0` and `1`, Python 3.9.13 and 3.12.5): exit code `0`, `0` bytes on `stderr`, `34/34` physical temporary-file source mutants killed cleanly in both modes (`68` child process rejections with exit code `23` and exact `FAIL <tag>` diagnostics), and byte-identical `370`-byte ASCII/LF `stdout`:
  - `stdout` SHA-256: `5b89ccf25e3b822457f7983c453c830d2eb1b91420da4ad898195ec394fd5215`.

## Priority & Attribution Note

- **External Audit Window & Non-Preemption**: Audited through `2026-12-27` against commit `fabfc81430cf1851722621ba122a2fefa64722b4` (`2026-12-25T21:16:33Z`) across all 14 academic, preprint, and formalization registries (including ColdHarvest open card `conjecture-bench:cb-0064` and MathDB `icdea08a4445`). No external paper or repository proves Kalai's $3^6 = 729$ conjecture in dimension $d = 6$ for $\min(f_0(P), f_5(P)) \le 18$ (unconditional for $\le 16$ and for $\le 7$-vertex facets at $18$; conditional on $L(P) \ge 46{,}080$ in general at $18$).
- **Concurrent Late-2026 Literature Delineation**:
  - **Dimension $d = 5$ ($3^5 = 243$)**: Treated independently by K. Kitamura (`github.com/KitaKen1/kalai-three-pow-five`, Oct 2026), Peiwei Wu and Qian Peng (`10.5281/zenodo.25255614`, Dec 15, 2026, *Kalai's $3^d$ conjecture in dimension five: an unconditional toric proof, flag thresholds, and Mahler-volume obstructions*), and Jesús A. De Loera, Ethan Fang, Shengtao Guo, Junwei Lu, Santiago Morales, Yuan Yao, and Hailun Zheng (`arXiv:2612.32282v1`, Dec 19, 2026, *A Short Certified Proof of Kalai's $3^d$ Conjecture in Dimension Five*, whose two-pair central hyperplane Lemma 2.7 covers $\min(f_0, f_5) \le 14$ in $d = 6$).
  - **Asymptotic, Flag-Volume, and Hanner-Section Bounds**: Andriy Bondarenko and Daria Poliakova (`arXiv:2612.40105v1`, Dec 24, 2026, *Flags, faces and Kalai's $3^d$ conjecture*) prove the general-dimension bound $(3\sqrt{3}\pi)^{d/4} > 2.01^d$ ($\approx 66.2$ at $d = 6$); Peiwei Wu and Qian Peng establish Hanner hyperplane-section bounds (`hexagon:2611.01416v1`, Nov 30, 2026) and superpolynomial bounds (`10.5281/zenodo.24991430`, Dec 9, 2026); Daniel Martin Jimenez Cuevas (`arXiv:2612.27953v1`, Dec 17, 2026) classifies equality cases of Martin Winter's flag-volume inequality (`arXiv:2610.09990v1`) in dimensions $d \le 4$; and Matthieu Fradelizi and Cheng Lin (`arXiv:2612.35348v1`, Dec 21, 2026, *On the symmetric Mahler conjecture in Funk geometry*) together with Dmitry Faifman, Constantin Vernicos, and Cormac Walsh (*Geom. Topol.* **29** (2025), 3773–3811) supply Route B for the conditional flag input in Theorem 2.

# Local Angle Deficit, Exact Connectivity, Classical 3/4 Spatial Comparison, and Small-Order 2-Factor Complement Genera (`arXiv:2612.38167v1`)

## Target Problem & Exact Scope

In Section 9 of **Ulrigg and Metzger** (`arXiv:2612.38167v1`, `main.tex` lines 2916-2942), the authors ask whether for every sufficiently large $n$ and every 2-factor $F$, the complement $K_n - E(F)$ attains the Euler orientable genus lower bound, and cite the Mohar-Thomassen minimum-degree threshold problem for orientable triangular embeddings (alongside Sun's Problem 2.4 in `arXiv:2412.16606v1`, `octa.tex` lines 34-38 and 100-103). We establish rigorously verified structural facts and explicit small-order witnesses while clearly delineating classical threshold boundaries:

1. **Local Disk Angle-Deficit Lemma (with Same-Face Case Split)**: Let $v$ be a vertex in a simple graph of minimum degree $\ge 2$ whose open neighborhood partitions into two nonempty sets $A, B$ with no cross-edges. Around a small disk at $v$, any cellular embedding exhibits at least two cross-color corners, neither lying in a triangular face. If the two bad corners belong to distinct faces, each contributes deficit $\ge 1$; if they lie on the same face boundary, the two $v$-to-$v$ subwalks each have length $\ge 3$ (no length-1 or length-2 facial boundary in a simple graph with $\delta \ge 2$), giving face deficit $\ge 6 - 3 = 3$. Hence total face deficit satisfies $D = 2m - 3f \ge 2$ unconditionally (irrespective of orientability), and for orientable embeddings with $m \equiv 3n \pmod 6$, $6 \mid D$ forces $D \ge 6$ and $g \ge (m - 3n + 6)/6 + 1$.
2. **Exact Vertex Connectivity $\kappa = a + 1$ of the $c < 2/3$ Family & Classical $3/4$ Spatial Threshold**: For $a = 2k$ ($k \equiv 1, 3 \pmod 6$), the $n = 3a + 1$ graph with $v$ adjacent to disjoint $a$-cliques $A, B$ and a universal $a$-clique $C$ (excluding $v$) satisfies $m = (7a^2 + a)/2 \equiv 3n \pmod 6$, $\delta = 2a$, and exact vertex connectivity $\kappa = a + 1$ (deleting $C \cup \{v\}$ disconnects $A$ from $B$, whereas any cut of size $\le a$ leaves the graph connected). While $\delta/n = 2a/(3a+1) \to 2/3$, we note transparently that the classical fractional triangle-decomposition spatial obstruction ($K_{b,b}$ plus $r = b/2 - 1$ regular factors on each side, $6 \mid b$, giving $b^2 > 2br$ and $\delta/n = 3/4 - 1/(2b)$) already rules out $c < 3/4$ for both orientable and nonorientable triangular embeddings; thus the $2/3$ family contributes local angle/connectivity rigidity rather than a new minimum-degree threshold.
3. **Small-Order 2-Factor Complements ($n = 6, 7, 9$)**:
   - $n = 6$: $K_6 - C_6$ is the planar triangular prism ($g = 0$); $K_6 - 2C_3 = K_{3,3}$ has orientable genus $g = 1$.
   - $n = 7$: both $K_7 - (C_3 \cup C_4)$ (containing $K_{3,4}$) and $K_7 - C_7$ (contracting edge $04$ yields a $K_{3,3}$ minor) are nonplanar subgraphs of toroidal $K_7$, hence have exact orientable genus $g = 1$.
   - $n = 9$: $K_9 - 3C_3 = K_{3,3,3}$ admits an explicit rotation system on $(\mathbb{Z}/3\mathbb{Z})^2$ with 6 cyclic directions yielding 18 triangular faces and orientable genus $g = 1$ (matching White's complete tripartite genus formula).

---

## Independent Verification

Run in standard-library Python 3.9+ (all checks exact integers, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 8/8 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_ulrigg_metzger_2612_38167_genus.py
python -B -S -O verify_ulrigg_metzger_2612_38167_genus.py
```

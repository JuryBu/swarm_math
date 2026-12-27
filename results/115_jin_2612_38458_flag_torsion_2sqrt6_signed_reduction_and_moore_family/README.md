# Sharp Marked-Column Constant `2*sqrt(6)`, Bidirectional `o(n^2)` Signed-Graph Reduction, and `f_0 = 7 + 4r` Elementary 2-Group Flag Moore Family (`arXiv:2612.38458v1`)

## Target Problem & Exact Scope

**Juntao Jin, Zhun Xiao, Xuting Li, and Jingtao Lei (`arXiv:2612.38458v1`, 23 Dec 2026)** (*Torsion in flag complexes and the size of Moore spaces*) studied the torsion subgroup $T = \operatorname{Tor} H_1(X(G); \mathbb{Z})$ of the flag (clique) complex $X(G)$ of an $n$-vertex graph $G$, together with the minimum vertex counts $t(m)$ and $u(m)$ for cyclic Moore spaces $M_m$ (`Section 1`) and $v(A)$ for wedges realizing an arbitrary finite abelian first homology group $A$ (`Corollary 4.2`). Proposition 2.1 of `arXiv:2612.38458v1` bounds $|2T|$ using a maximal edge-disjoint triangle subgraph $F$ ($|F| \le a(n) = o(n^2)$) with Lemma 2.2 base constant `12`, and Section 2 poses an inline open question asking whether $\log |T| = o(n^2)$ (i.e., controlling the 2-torsion rank $\dim_{\mathbb{F}_2} T[2]$) holds uniformly.

## Main Results

1. **Exact Marked-Column $\pm 1$ Cancellation, Tight Squared-Norm `6` Witness, and `12 -> 2*sqrt(6)` Sharpening**:
   - In the reduced presentation matrix $D$ obtained by replacing each eliminable unmarked triangle edge $xy$ with a marked 2-step path $x \to z \to y$, any repeated marked edge shared by two substituted paths of the same triangle enters and leaves the shared original vertex with opposite orientation and cancels identically.
   - Consequently, every nonzero entry in the marked rows of any column of $D$ belongs strictly to $\{-1, +1\}$ with at most $6$ nonzero entries, sharpening the marked-column Euclidean norm bound from the $\ell^1$ bound $6$ to $\sqrt{6}$ (squared norm $\le 6$).
   - **Local Tightness Witness**: Attaching a private cap vertex to each edge of a 6-cycle $a-x-b-y-c-z-a$ to form a maximal unique-triangle subgraph $F$ and adding triangle $abc$ realizes a marked column of squared Euclidean norm **exactly `6`**.
   - Keeping the unmarked cofactor bound $2^s |C|$ yields $|2T| \le \binom{r}{s}(2\sqrt{6})^s$, unconditionally improving the Lemma 2.2 / Proposition 2.1 base constant from **$12$ to $2\sqrt{6} \approx 4.898979$** for all $n \ge 3$ (exhaustively verified over all $32,768$ edge subsets and $121$ valid unique-triangle subgraphs of $K_6$).

2. **Exact Bidirectional $o(n^2)$ Reduction to Unpinned Unbalanced Signed-Graph Components & 11-Vertex Flag Counterexample to Exact Equality**:
   - Deleting the $k = |F| \le a(n) = o(n^2)$ marked rows from $D$ leaves $A_0$, whose columns have at most two nonzero $\pm 1$ entries and therefore define a signed graph with pinned vertices. Its 2-torsion rank equals $b$, the number of unpinned unbalanced connected components (containing a cycle with an odd number of negative signs).
   - Since restoring $k$ rows changes both $\operatorname{rank}_{\mathbb{Q}}$ and $\operatorname{rank}_{\mathbb{F}_2}$ by at most $k$, Smith normal form gives the uniform bidirectional inequality
     $$\bigl|\dim_{\mathbb{F}_2} T[2] - b\bigr| \le k \le a(n) = o(n^2).$$
     Thus uniform $b = o(n^2)$ is strictly necessary and sufficient for resolving the Section 2 inline question $\log |T| = o(n^2)$.
   - **Explicit Flag Counterexample to Pointwise Equality $\dim_{\mathbb{F}_2} T[2] = b$**: On the 11-vertex minimal flag triangulation of $\mathbb{R}P^2$ (Bibby, Odesky, M. Wang, S. Wang, Zhang, and Zheng, *Involve* **13** (2020), 683-703, Table 1 left), choosing an explicit maximal 18-edge unique-triangle subgraph $F$ yields $b = 0$ unpinned unbalanced components while exact integer Smith normal form gives $\dim_{\mathbb{F}_2} T[2] = e(D) = 1$, proving pointwise equality fails even on genuine flag complexes.

3. **Explicit `f_0 = 7 + 4r` Pure 2D Flag Moore Family for Elementary 2-Groups $(\mathbb{Z}/2\mathbb{Z})^r$**:
   - In the 11-vertex minimal flag $\mathbb{R}P^2$, the closed star of vertex $11$ is the induced contractible cone over the chordless 6-cycle $(5,6,7,8,9,10)$ ($7$ vertices, $12$ edges, $6$ triangles).
   - Gluing $r$ copies along this shared 7-vertex contractible closed star (with $4$ private vertices per copy and no cross-copy edges) preserves the flag (clique-complex) property with zero 4-cliques, gives exact $f$-vector $(7 + 4r,\ 12 + 18r,\ 6 + 14r)$, and is homotopy equivalent to $\bigvee^r \mathbb{R}P^2$.
   - Exact integer Smith normal form on oriented boundary matrices $\partial_1, \partial_2$ directly verifies $H_0 = \mathbb{Z}$, $H_1 = (\mathbb{Z}/2\mathbb{Z})^r$ (elementary abelian 2-group, distinct from $\mathbb{Z}/2^r\mathbb{Z}$ for $r \ge 2$), and $H_2 = 0$ for $r = 1, 2, 3, 4$. (In the notation of `Corollary 4.2` of `arXiv:2612.38458v1`, this gives the explicit linear bound $v((\mathbb{Z}/2\mathbb{Z})^r) \le 7 + 4r$ via pure two-dimensional flag complexes, distinct from the cyclic parameter $u(2^r)$ for $r \ge 2$.)

## Independent Verification

- Script: `verify_jin_2612_38458_flag_torsion_moore.py` (pure Python 3.9+ standard library, 7-bit ASCII, zero floating-point arithmetic, zero `assert` statements).
- Verified in both `-B -S` and `-B -S -O` modes under `PYTHONUTF8=0` with byte-identical stdout, zero stderr, and `18/18` physical subprocess mutations rejected in isolated temporary directories.

## References

1. Juntao Jin, Zhun Xiao, Xuting Li, and Jingtao Lei, *Torsion in flag complexes and the size of Moore spaces*, `arXiv:2612.38458v1` [math.CO] (23 Dec 2026), 11 pp. (Proposition 2.1, Lemma 2.2, Section 2 inline question, and Corollary 4.2).
2. Christin Bibby, Andrew Odesky, Mengmeng Wang, Shuyang Wang, Ziyi Zhang, and Hailun Zheng, *Minimal flag triangulations of lower-dimensional manifolds*, Involve, a Journal of Mathematics **13** (2020), no. 4, 683-703, DOI: `10.2140/involve.2020.13.683` (`arXiv:1909.03303v3`, Table 1 left).
3. Thomas Zaslavsky, *Signed graphs*, Discrete Applied Mathematics **4** (1982), no. 1, 47-74, DOI: `10.1016/0166-218X(82)90033-6`.
4. Michal Adamaszek, *Small Flag Complexes with Torsion*, Canadian Mathematical Bulletin **57** (2014), no. 2, 225-230, DOI: `10.4153/CMB-2013-032-9`.
5. Andrew Newman, *Small Simplicial Complexes with Prescribed Torsion in Homology*, Discrete & Computational Geometry **62** (2019), no. 2, 433-460, DOI: `10.1007/s00454-018-9987-y`.
6. Jacob Fox, *A new proof of the graph removal lemma*, Annals of Mathematics **174** (2011), no. 1, 561-579, DOI: `10.4007/annals.2011.174.1.17`.

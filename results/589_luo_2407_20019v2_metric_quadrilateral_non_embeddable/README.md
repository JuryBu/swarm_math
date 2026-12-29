# A Compact Planar-Topology Metric Quadrilateral with No Planar Bi-Lipschitz Embedding

## Problem Statement

Following X. Luo, M. Romney, and A. L. Tao (*Bi-Lipschitz embedding metric triangles in the plane*, *Anal. Geom. Metr. Spaces* **14** (2026), article 20250030, [doi:10.1515/agms-2025-0030](https://doi.org/10.1515/agms-2025-0030); [arXiv:2407.20019v2](https://arxiv.org/abs/2407.20019v2), Definition 2.4 & Question 1.5), a **metric quadrilateral** is the union of four isometric images of compact real intervals joined in cyclic order. Question 1.5 asks:

> *Is every metric quadrilateral bi-Lipschitz embeddable in $\mathbb{R}^2$?*

## Main Result

We answer Question 1.5 **in the negative** ([proof.md](proof.md)):

1. **Single compact counterexample with planar finite-graph topology:** Equip the compact four-rail graph $X$ (four copies of $[0,1]$ sharing poles $o$ and $v$) with the itinerary metric induced by periodic isolated dyadic jumps of cost $e_n = h_n^2 = 4^{-n}$ at heights $h_n = 2^{-n}$ cycling over all six unordered pairs of distinct rails. The metric $d$ is the exact restriction of a compact ambient length-space metric on $Y = X \cup \bigcup_{n \ge 1} I_n$, preserves arc length globally on all four rails, and induces the ordinary planar finite-graph topology on $X$.
2. **Local non-embeddability via a $K_5$ graph minor:** For any putative $L$-bi-Lipschitz planar embedding of a neighborhood of $o$, six consecutive dyadic heights below $\min(r, 1/(8L^2))$ yield six pairwise disjoint Euclidean straight chords avoiding the non-designated arcs and $f(o)$. Trimming each chord to an interior-disjoint connector and deleting the outer arc tails produces a planarly embedded $13$-vertex, $18$-edge graph that contracts along eight rail edges to $K_5$ ($10 > 9 = 3 \cdot 5 - 6$), a contradiction.
3. **Four distinct polygon vertices:** Wedging two unit-edge circles at $o$ (with vertices $q_1, q_3$) and two at $v$ (with vertices $q_2, q_4$) yields a compact planar-topology metric quadrilateral $(\widetilde{X}, \tilde{d})$ with four distinct cyclic vertices and four global $[0,3]$-geodesic sides whose restriction to $X$ preserves $d$ and hence the local obstruction at $o$.
4. **Honest scope boundary:** The counterexample is topologically planar and non-intrinsic; the stronger question for metric quadrilaterals carrying an intrinsic length metric (or nonplanar underlying topology) remains open.

## Independent Exact Verification

Two independent, zero-shared, 100% offline pure Python 3.9 standard-library exact integer verifiers check finite truncated models (exact Dijkstra on integer-scaled dyadic grids, bridge-restriction isometry, four-distinct-vertex wedge extension, exact cross-multiplied isolation bounds, all $6! = 720$ pair orders and $(3!)^4 = 1{,}296$ local attachment orders, explicit 8-edge contraction to $K_5$, and single-line physical mathematical mutations):

| Script | SHA-256 | `-B -S` & `-B -S -O` stdout (byte-identical) | `--mutate` physical kills |
|---|---|---|---|
| [verify_luo_metric_quadrilateral_embedding.py](verify_luo_metric_quadrilateral_embedding.py) | `8bdcab352fc1e066...` | `230 B`, SHA-256 `30c9681fcbc726f0...` | `30/30` (`-B -S` / `-O` byte-identical, `0 B` stderr) |
| [verify_independent_luo_quadrilateral.py](verify_independent_luo_quadrilateral.py) | `075153300e6f103b...` | `101 B`, SHA-256 `fba452ff5a8c575a...` | `27/27` (`-B -S` / `-O` byte-identical, `0 B` stderr) |

```bash
python -B -S verify_luo_metric_quadrilateral_embedding.py --mutate
python -B -S verify_independent_luo_quadrilateral.py --mutate
```

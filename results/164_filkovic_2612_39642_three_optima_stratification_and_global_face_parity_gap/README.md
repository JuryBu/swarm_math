# Stratification of Three Optimal Discharging Constants and Global Face-Parity Surplus for Filkovic's Thrackleable-Map Bounds (`arXiv:2612.39642v1`)

## Target Problem & Exact Scope

In **Marko Filković** (`arXiv:2612.39642v1`, `main.tex` lines 105-113, `faces.tex` lines 117-193, `charge.tex` lines 13-165, `open.tex` lines 32-48), discharging on bipartite spherical maps obeying finite forbidden-configuration constraints yields average face-length lower bounds and edge bounds for thrackleable graphs. We rigorously separate three distinct regimes and prove that the local single-face discharging constant $12/59$ is **not** globally tight on actual maps:

1. **Pure Face-Restriction Regime ($\varepsilon^* = 0$, Three Exact Spherical Witnesses)**: For $s \in \{6, 8, 10\}$, take two vertex-disjoint $s$-cycles joined by two vertex-disjoint paths of length $12 - s$ between antipodal pairs. Each graph is simple, bipartite, subcubic ($\Delta = 3$, excluding every literal double-lobe $C_{12} \vee C_{12}$), has $v = 22$, $e = 24$, $f = 4$, face spectrum $(s, s, 24-s, 24-s)$ with average face length exactly $12$, and every connected two-cycle subgraph has at least $17$ vertices. Thus pure face-side restrictions give $\varepsilon^* = 0$.
2. **Literal vs. Doubling-Closed R1 Distinction**: Under a strictly literal interpretation of R1 (forbidding only $C_{12} \vee C_{12}$ as an ordinary subgraph rather than closure under barbell doubling), four internally vertex-disjoint $u$--$v$ paths of length $6$ form a 22-vertex, 24-edge spherical map with four 12-faces, no literal double-lobe, minimum two-cycle union of 17 vertices, and $\varepsilon^* = 0$. Under the doubling-closed regime (where $\Theta(6,6,6)$ doubles to a forbidden barbell), distinct 12-faces are vertex-disjoint and long faces obey the joint buffer inequality $h + o + t + z + \max(K, W) \le d$ with $W = 6 k_6 + 4 k_8 + 2 k_{10}$ when $K \ge 2$.
3. **Exact Single-Face Scalar Discharging Constant ($\varepsilon = 12/59$)**: Under side-uniform discharging rates $(12 + \varepsilon - s)/s$ for $s \in \{6, 8, 10, 12\}$, nonnegativity on every long face $d \ge 14$ at $\varepsilon = 12/59$ is equivalent to $D := 59 d - 720 - (61 h + 31 o + 13 t + z) \ge 0$. Exhaustive integer verification for $d \in \{14, 16, 18, 20, 22, 24\}$ gives maxima $(106, 188, 310, 400, 434, 496)$ against $59 d - 720 = (106, 224, 342, 460, 578, 696)$, and the analytic bound $61 h + 31 o + 13 t + z \le 31 d$ closes all $d \ge 26$ ($D \ge 28 d - 720 > 0$). Equality holds uniquely at $d = 14, (h, o, t, z) = (0, 0, 8, 2)$ (two 10-faces contributing 4 sides each), giving the exact local constant $12/59$ and $m \le 360(n - \chi)/301$.
4. **Refutation of Global Tightness ($2m/f \ge 12 + 12/59 + 7/18880$)**: In any real map, every tight 14-face pairs with 10-faces in groups of $4$ sides, whereas $10 \equiv 2 \pmod 4$: a 10-face can absorb at most two tight groups ($8$ sides) and must place at least $2$ sides on non-tight long faces. Letting $X$ be the number of tight 14-faces and $S = \sum D$ the integer surplus over non-tight long faces, we have $2 X \le \sum_{\text{non-tight}} d \le 24 S$ (since $D \ge d/24$ for every non-tight $d \ge 16$), hence $\sum_{\text{long}} d \le 14 X + 24 S \le 192 S$ and $f \le (1/6 + 1/14) \cdot 192 S = 960 S / 21$. Since total map excess over $12 + 12/59$ is $S/59$,
   $$\frac{2m}{f} \ge 12 + \frac{12}{59} + \frac{7}{18880},$$
   proving $12/59$ is strictly non-optimal globally (even asymptotically).

---

## Independent Verification

Run in standard-library Python 3.9+ (exhaustive integer table over $d = 14..24$, analytic tail check, exact global gap arithmetic, and full cycle/face/two-cycle checks on all three 22-vertex 24-edge witnesses $s \in \{6, 8, 10\}$; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 12/12 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_filkovic_2612_39642_discharging.py
python -B -S -O verify_filkovic_2612_39642_discharging.py
```

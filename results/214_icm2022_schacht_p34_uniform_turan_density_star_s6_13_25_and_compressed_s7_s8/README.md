# Exact Uniform Turan Density of the 6-Leaf Star $\pi_{\therefore}(S_6) = 13/25$ and Ultra-Compressed Independent Certificates for $S_7$ ($7/12$) and $S_8$ ($31/49$) (ICM 2022 Mathias Schacht Problem 3.4)

## Target Problem & Exact Scope

**Mathias Schacht (ICM 2022, *Proc. ICM 2022*, Vol. 6, pp. 4646–4658, DOI `10.4171/ICM2022/193`, Problem 3.4 on p. 4650 / chapter PDF p. 5)** & **Hao Lin & Wenling Zhou (`arXiv:2510.12576v2`, Conjecture 5.1)**:

Let $S_k$ be the 3-uniform $k$-leaf star ($k+1$ vertices, $\binom{k}{2}$ hyperedges; the link of the center is $K_k$). For a 3-uniform hypergraph $F$, let $\pi_{\therefore}(F)$ denote its **vertex-triple uniform Turan density** (every triple of linear-size vertex sets $X, Y, Z$ spans at least $d|X||Y||Z| - o(|V|^3)$ ordered hyperedges). By Lamaison's palette theorem (`arXiv:2408.09643`, Theorem 1.1), $\pi_{\therefore}(F)$ equals the supremum of densities of finite $F$-bad palettes.

Setting $n = k - 1$ and $L(n) = (n^2 - 3n + 3)/n^2$, the modular palette on $\mathbb{Z}/n\mathbb{Z}$ with allowed triples $\{(i, j, l) : i \ne j,\, j \ne l,\, l \ne i + 1\}$ yields the standard lower bound $\pi_{\therefore}(S_k) \ge L(n)$. Lamaison–Wu (`arXiv:2409.03699`) proved equality for $k \ge 48$, and Lin–Zhou (`arXiv:2510.12576v2`, Theorems 1.2 & 2.7) proved equality for all $k \ge 9$, leaving $4 \le k \le 8$ as Conjecture 5.1. In Directory `205`, we established $\pi_{\therefore}(S_8) = 31/49$ (1,325 leaves) and $\pi_{\therefore}(S_7) = 7/12$ (14,077 leaves).

## Main Theorem (Computer-Assisted Exact Rational Proof)

$$\pi_{\therefore}(S_6) = \frac{13}{25}, \qquad \pi_{\therefore}(S_7) = \frac{7}{12}, \qquad \pi_{\therefore}(S_8) = \frac{31}{49}.$$

This resolves the **$k = 6$** case of ICM 2022 Schacht Problem 3.4 / Lin–Zhou Conjecture 5.1 to exact equality (closing the gap from the baseline upper bound $16/25$ all the way down to the conjectured lower bound $13/25$), and simultaneously provides an independent, dramatically compressed certification for **$k = 7$** (**72 leaves**, a **195.5x** reduction from 14,077 leaves) and **$k = 8$** (**14 leaves**, a **94.6x** reduction from 1,325 leaves). Cases $k = 4, 5$ remain outside the theorem.

## Key New Proof Ingredients

Given any finite $S_k$-bad palette with uniform density $> U \ge L(n)$, maximizing the homogeneous cubic Lagrangian $\Lambda = \sum_{(i,j,l) \in A} p_i p_j p_l$ on the probability simplex, restricting to the positive support $\operatorname{supp}(p)$, and **re-projecting** all directed pair projections yields the exact Euler KKT identity $W_1(v) + W_2(v) + W_3(v) = 3\Lambda > 3U$ for every supported color $v$, together with three weighted exponential-clock reciprocal bounds on the two-layer $T_{n+1}$-free auxiliary digraph ($r = (n-1)/n$):
$$E[(1-x)^{-1}] \le n, \qquad E[(1-y)^{-1}] \le n, \qquad E[(2-y-s)^{-1} + (2-x-t)^{-1}] \le n,$$
and the second-order Bonferroni bound $\Lambda \le 1 + E[f(a,s) + f(b,c) + f(d,t)]$ where $f(v,w) = vw - (v+w)/2$ and $(a,b,c,d,s,t) = (e_{32}, e_{23}, e_{21}, e_{12}, e_{31}, e_{13})$, $x = \max(a,b)$, $y = \max(c,d)$.

Three new mechanisms break the $s = 0$ barrier that blocked $k = 6$:
1. **Same-Layer Rectangle Intersection-Defect Lemma**: For any loopless $T_{n+1}$-free directed relation $D$ on the color space and any two subsets $S, T$ of masses $v, w$, restricting and normalizing $p$ to the intersection $I = S \cap T$ (mass $i \ge (v + w - 1)_+$) forces at least $i^2 / n$ missing arc weight inside $I \times I$, hence
   $$(p \otimes p)(D \cap (S \times T)) \le C_n(v, w) := \min\!\left\{r,\; vw - \frac{[(v + w - 1)_+]^2}{n}\right\}.$$
   Applying $C_n$ strictly within each loopless single layer gives $W_3 \le C_n(a, s) \le C_n(x, s)$ (via $P_{12}$) and $W_1 \le C_n(d, t) \le C_n(y, t)$ (via $P_{23}$), while keeping $W_2 \le bc \le xy$ without touching $P_{13}$ or subtracting twice.
2. **Exact Zero-Mean Six-Degree Flow Transfer & Eight Strict-Excess Masks**: Using exact in/out mass conservation $E[a] = E[b]$ and $E[d] = E[c]$ under the same positive weight $p$, set $\eta = 3/25$ and $\tau = 1/2 + \eta = 31/50$, and add the zero-mean term $\eta(a - b + d - c)$ to decompose the integrand into three transferred pieces with 8 mutually exclusive excess masks $(l, m, z) \in \{0, 1\}^3$:
   - On mask `000`, the $\eta$-terms cancel pointwise and the residual $R_U - F_0$ is controlled analytically via exact square-completion (global G and local T criteria).
   - On masks with $m = 1$, the middle term obeys the truncated AM-GM envelope $g_\tau(M) = v - 2\tau\sqrt{v}$ ($v = \min(M, \tau^2)$), verified in the independent rational replayer purely by exact sign-checked squaring without floating point.
3. **Monotone KKT Coordinate Contraction & 16-Corner Multi-Affine Tangent Certification**: On every closed box in $[0, 1]^4$, monotone rational bisection tightens lower coordinate bounds using $C_n(x, s) + xy + C_n(y, t) > 3U$, followed by convex tangent lower bounds $1/z_j \ge (2d_j - z_j)/d_j^2$ evaluated purely as affine expressions at all 16 box corners.

## Independent Exact Certificate Summary

| Star | Target $U$ | Leaves | Max Depth | Exact Volume | Unresolved | Independent Preorder Tree SHA-256 |
|---:|---:|---:|---:|---:|---:|---|
| $S_8$ | **`31/49`** | **14** | 10 | 1 | 0 | `f37ffb0b74acaeb4561daa117d27294115610006d0d5e8f4b87700f474e76dcc` |
| $S_7$ | **`7/12`** | **72** | 17 | 1 | 0 | `94882fdfc084d7993faa10e668b2cfe4d7c33eb366aad7221919217b681ab778` |
| $S_6$ | `3/5` | 10 | 8 | 1 | 0 | `229c2563c3278d79405309751e62efe350f586b388a0546a1b5411f4cf7d48f7` |
| $S_6$ | `14/25` | 76 | 16 | 1 | 0 | `b22a72e259f2ebd1e7d068d5190d1067d9f604be95b52e22f0d0be16e41519a9` |
| $S_6$ | `53/100` | 468 | 21 | 1 | 0 | `0a78813f6e33a68b407bd7a5ec983764811f57e1e6c519db1f9de9d9c77a2120` |
| $S_6$ | **`13/25`** | **2,038** | 29 | 1 | 0 | `c61ebe65d223000060df580505d02c87885385c5e42cb6558fc9d0a171364430` |

## Independent Zero-Float Verification & Physical Mutation Suite

`verify_schacht_p34_s6_s7_s8_compressed.py` (`22,425 B`, pure Python 3.9+ standard library, zero floats, zero third-party packages) contains an integer fixed-point generator, a completely decoupled `fractions.Fraction` replayer, negative controls (`U = 519/1000` rejected by the explicit modular palette density `65/125`; fake root leaf rejected), and **36 physical source-level mutations x 2 interpreter modes = 72 isolated subprocess rejections**. Verified byte-identically (`969 B` stdout, SHA-256 `b22ec96587c3e086950bf1128ef963e0dd5af978035aa0933d39edef1fc4114a`, `0 B` stderr) across Linux CPython 3.9/3.12 and native Windows CPython 3.9 in both `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_schacht_p34_s6_s7_s8_compressed.py
python -B -S -O verify_schacht_p34_s6_s7_s8_compressed.py
```

## Bibliographic & Post-Baseline Concurrent Work Note

- **Subsequent Lean 4 Formalization**: The exact rational tree certificates here ($S_6$: `2,038` leaves; $S_7$: `72` leaves; $S_8$: `14` leaves) are formalized end-to-end in pure `Init` Lean 4.34.1 in [`results/313_icm2022_schacht_s6_s7_s8_pure_lean4_e2e`](../313_icm2022_schacht_s6_s7_s8_pure_lean4_e2e/README.md) (`+17,025 s`).
- **Post-Baseline Concurrent Work**: Independently, `46.71 h` (`+168,170 s`) **after** this directory's initial commit (`6c6132ba`, `2026-12-25T06:25:33Z`), HexagonMath published `hexagon:2612.09054v1` (`2026-12-27T05:08:23Z`, *Uniform Turan densities of stars*), claiming $\pi_{\therefore}(S_k) = \pi_{\dot{-}}(S_k) = (k^2 - 5k + 7)/(k - 1)^2$ for all $k \ge 3$.

## References

1. Mathias Schacht, *Restricted problems in extremal combinatorics*, in *Proceedings of the International Congress of Mathematicians 2022*, Vol. 6, EMS Press, Berlin, 2023, pp. 4646–4658, DOI: `10.4171/ICM2022/193` (Problem 3.4, p. 4650).
2. Christian Reiher, Vojtěch Rödl, and Mathias Schacht, *On a Turán problem in weakly quasi-random $3$-uniform hypergraphs*, Journal of the European Mathematical Society **20** (2018), no. 5, 1139–1159, DOI: `10.4171/JEMS/784`.
3. Ander Lamaison, *Palettes determine uniform Turán density*, `arXiv:2408.09643v1` (2024), Theorem 1.1.
4. Ander Lamaison and Zhuo Wu, *The uniform Turán density of large stars*, `arXiv:2409.03699v1` (2024), Theorem 1.1.
5. Hao Lin and Wenling Zhou, *Turán density of stars in uniformly dense hypergraphs*, `arXiv:2510.12576v2` (2026), Theorems 1.2 & 2.7 and Conjecture 5.1.

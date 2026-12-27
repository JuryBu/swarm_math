# Complete Realizable Missing-Triangle Spectrum at $(f_0, f_1) = (10, 40)$ via Explicit Integral Convex Simplicial 4-Polytopes (Novik-Zheng `arXiv:2505.20699v2`, Problem 5.8)

## Target Problem & Exact Scope

**Isabella Novik and Hailun Zheng (*Israel Journal of Mathematics*, to appear; `arXiv:2505.20699v2`, p. 14, Problem 5.8)**:

Problem 5.8 asks which integers $m_2$ (the number of missing triangles: vertex triples whose three edges lie in the 1-skeleton while the triple itself is not a 2-face) are realizable by 3-dimensional simplicial spheres (or boundaries of simplicial 4-polytopes) with a prescribed $(f_0, f_1)$, highlighting the concrete instance $(f_0, f_1) = (10, 40)$ where the general upper bound is $U = 30$.

*(Exact scope & attribution: For the general upper-tail forbidden gap on the missing-edge graph $H$, taking $(n - 2)$-element complements identifies $\Phi(H) = \sum_v \binom{d_v}{2} - t(H)$ with the small-shadow spectrum of $t = e$ sets of size $n - 2$ characterized by Jerrold R. Griggs, Thomas Kalinowski, Uwe Leck, Ian T. Roberts, and Michael Schmitz (*Order* **40** (2023), no. 3, 537–574, `doi:10.1007/s11083-022-09622-6`; `arXiv:2106.02226v3`, Thm. 2, Eq. (2), p. 3), so the graph-theoretic necessary condition $m_2 \in B + I(e)$ is attributed to that prior shadow theorem rather than claimed as new. For $(f_0, f_1) = (10, 40)$, we establish the **complete exact realizable spectrum** by combining the exact exclusion of $m_2 \in \{28, 29\}$ with nine explicit, self-contained 10-vertex integral 4-dimensional point configurations whose convex hulls are simplicial 4-polytopes realizing every remaining value $h \in \{20, 21, 22, 23, 24, 25, 26, 27, 30\}$. No classification of all 10-vertex triangulated 3-spheres or all $f$-vectors is claimed.)*

## Main Theorem

For every 3-dimensional simplicial sphere (and in particular every boundary complex of a simplicial 4-polytope) with $(f_0, f_1) = (10, 40)$ (automatically $(f_2, f_3) = (60, 30)$ by Dehn-Sommerville), the number of missing triangles $m_2$ satisfies:

$$m_2 \in \{20, 21, 22, 23, 24, 25, 26, 27, 30\}.$$

Conversely, **every** integer in $\{20, 21, 22, 23, 24, 25, 26, 27, 30\}$ is realized by the boundary of an explicit **convex simplicial 4-polytope** with integral vertex coordinates in $\mathbb{Z}^4$; in particular, $28$ and $29$ are unrealizable while all nine values $20 \dots 27$ and $30$ are polytopally realizable.

## Proof Summary

1. **Exact Inclusion-Exclusion Identity**: Let $n = f_0$ and $e = \binom{n}{2} - f_1$ be the number of missing edges, forming the missing-edge graph $H$. Using $2f_2 = 4f_3$ and Euler's relation $f_0 - f_1 + f_2 - f_3 = 0$, inclusion-exclusion over triples containing at least one missing edge gives
   $$m_2 = B + \Phi(H), \qquad B = \binom{n}{3} - e(n - 2) - 2\left(\binom{n}{2} - e - n\right), \qquad \Phi(H) = \sum_v \binom{d_v}{2} - t(H).$$
2. **Upper-Tail Obstruction ($28, 29$ Impossible)**: Complementing each edge of $H$ inside $[n]$ maps $\Phi(H)$ to the small-shadow spectrum $I(e) = \{\binom{a}{2} + \binom{b}{2} + c : a \ge b \ge c \ge 0,\; 1 \le a + b \le e\}$ (and directly via deleting a maximum-degree vertex $D$, $\Phi(H) \le \binom{e - r}{2} + \binom{r + 1}{2} \le \binom{e - 1}{2} + 1$ for any non-star with $r = e - D \ge 1$). At $n = 10, e = 5$, $B = 20$ and $I(5) = \{0, 1, 2, 3, 4, 5, 6, 7, 10\}$, excluding $28$ and $29$.
3. **Zero-Float Convex Simplicial 4-Polytope Witnesses**: Nine explicit 10-point configurations in $\mathbb{Z}^4$ (for $h = 20$, $\{\pm e_1, \dots, \pm e_4, \pm(1, 1, 1, 1)\}$; for $h = 30$, nine integer points on the 4D moment curve plus one point beyond an end facet; and seven explicit integer configurations for $h = 21 \dots 27$) are certified purely by exact $4 \times 4$ integer orientation determinants over all $\binom{10}{5} = 252$ quintuples and all $\binom{10}{4} = 210$ candidate facets, proving full dimensionality, strict simpliciality (no 5 coplanar supporting vertices), vertex-exhaustiveness, and exact $(f_0, f_1, f_2, f_3, m_2) = (10, 40, 60, 30, h)$.

## Independent Zero-Float Verification

`verify_novik_zheng_10_40_polytopes.py` certifies $I(5) = \{0 \dots 7, 10\}$, verifies the upper-tail gap $t - 2$ for $t = 4 \dots 40$, certifies all nine 10-point convex simplicial 4-polytopes via exact $4 \times 4$ integer determinants with zero floating point or external hull libraries, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_novik_zheng_10_40_polytopes.py
python -B -S -O verify_novik_zheng_10_40_polytopes.py
```

## Priority & Attribution Note

- **Repository Priority Anchor**: First committed in this repository (`5abefb2a125124a51fb710bccff3f985fd9e044e`) on `2026-12-25T07:57:53Z` (Unix `1798185473`).
- **Prior-Art & Neighbor Disambiguation**: The necessary shadow-spectrum exclusion $m_2 \in 20 + I(5) = \{20, 21, 22, 23, 24, 25, 26, 27, 30\}$ (ruling out $m_2 \in \{28, 29\}$) reduces via $(n-2)$-complements of missing edges to Theorem 2 of Griggs, Kalinowski, Leck, Roberts, and Schmitz (*Order* **40** (2023), 537–574). Our new contribution resolves the concrete $(f_0, f_1) = (10, 40)$ instance highlighted in Problem 5.8 of Novik and Zheng (`arXiv:2505.20699v2`, p. 14) by providing nine explicit, determinant-certified simplicial convex 4-polytopes in $\mathbb{Z}^4$ realizing every admissible value. Neighboring works citing `arXiv:2505.20699` address disjoint problems: John Seamons (`doi:10.5281/zenodo.24811523`, `2026-12-04T03:48:26Z`) studies one-point extensions of 16-vertex neighborly 4-polytopes, and Pranav Bijwe (`github.com/pranavbijwe/novik-zheng-neighborly-missing-gap`, `2026-12-25T23:00:29Z`) resolves Part 1 of Novik–Zheng's Section 6 conjecture on even-dimensional neighborly $2k$-spheres ($k \ge 2$).

## References

1. Isabella Novik and Hailun Zheng, *Missing faces of neighborly and nearly neighborly polytopes and spheres*, *Israel Journal of Mathematics* (to appear), `arXiv:2505.20699v2` [math.CO] (revised September 23, 2025), Section 5, Problem 5.8 (p. 14).
2. Jerrold R. Griggs, Thomas Kalinowski, Uwe Leck, Ian T. Roberts, and Michael Schmitz, *The Saturation Spectrum for Antichains of Subsets*, *Order* **40** (2023), no. 3, 537–574, `doi:10.1007/s11083-022-09622-6` (`arXiv:2106.02226v3` [math.CO], Theorem 2 & Eq. (2), p. 3).

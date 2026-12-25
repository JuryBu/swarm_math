# Minimal $n = 4$ Counterexample to Scoville Conjecture 28 on Generalized Morse Complexes ($\tilde{\chi} = -1728$ vs $62592$, `arXiv:2604.18172v1`)

## Target Problem & Exact Scope

**Scoville (`arXiv:2604.18172v1`, pp. 17, 19-20, Conjecture 28)**:
Conjectures that for $n \ge 2$, the generalized Morse complex $\mathrm{GM}(\Delta^n)$ (all matchings on the Hasse diagram of nonempty faces of the $n$-simplex, without acyclicity restriction) is homotopy equivalent to $\mathrm{GM}(\partial\Delta^n)$.

*(Exact scope & boundary: We **disprove Conjecture 28 at the minimal dimension $n = 4$** by computing the exact reduced Euler characteristics via two completely independent zero-float integer algorithms (bipartite subset dynamic programming and inclusion-exclusion over all $2^{14}$ subsets of the even-cardinality side of the link): $\tilde{\chi}(\mathrm{GM}(\Delta^4)) = -1728 \ne +62592 = \tilde{\chi}(\mathrm{GM}(\partial\Delta^4))$, with link polynomial $p(\mathrm{lk}) = -12864$ satisfying $p(\Delta^4) = p(\partial\Delta^4) - 5\,p(\mathrm{lk})$. We explicitly credit Scoville Propositions 25-26 & 9 for the cone cover, link decomposition, and $n = 2, 3$ cases, carefully distinguish failure of the natural inclusion map from failure of abstract homotopy equivalence (at $n = 3$, the link has $\mathbb{Z}^2$ homology in degrees 3 and 4, yet both complexes are homotopy equivalent to $\bigvee_{39} S^4$), do NOT touch Conjecture 23 for acyclic Morse complexes $\mathrm{MP}$ in higher dimensions, and note an open zero-comment pre-registration issue `#20492` containing no proof or counterexample.)*

## Exact Integer Proof at $n = 4$

Label the $2^5 - 1 = 31$ nonempty faces of $\Delta^4$ by bitmasks $1, \dots, 31$, with top simplex $H = 31$ and codimension-1 face $F = 30$. Edges of the Hasse diagram connect pairs whose XOR is a power of $2$, making the Hasse diagram bipartite between odd- and even-cardinality faces. Every matching of $\Delta^4$ uses at most one edge incident to $H$, so the signed matching polynomial $p(G) := \sum_M (-1)^{|M|}$ satisfies
$$p(\Delta^n) = p(\partial\Delta^n) - (n + 1)\,p(\partial\Delta^n \setminus \{F\}), \qquad \tilde{\chi}(\mathrm{GM}(G)) = -p(G).$$
1. **Path 1 (Exact bipartite subset DP)**: Processing the odd-cardinality vertices sequentially and tracking the exact signed sum $D_i(S)$ of matchings occupying subset $S$ of the even-cardinality side yields
   $$p(\Delta^4) = 1728, \qquad p(\partial\Delta^4) = -62592, \qquad p(\partial\Delta^4 \setminus \{F\}) = -12864,$$
   satisfying $-62592 - 5(-12864) = 1728$.
2. **Path 2 (Independent inclusion-exclusion on the 14-vertex right side $R$ of the link)**: Setting $c_u(S) := |N(u) \cap S|$ for each left vertex $u$,
   $$p(\mathrm{lk}) = \sum_{S \subseteq R} (-1)^{|S|} \sum_{j=|S|}^{14} \binom{14 - |S|}{j - |S|} [t^j] \prod_u (1 + c_u(S) t) = -12864.$$

Therefore $\tilde{\chi}(\mathrm{GM}(\Delta^4)) = -1728 \ne 62592 = \tilde{\chi}(\mathrm{GM}(\partial\Delta^4))$, so $\mathrm{GM}(\Delta^4)$ and $\mathrm{GM}(\partial\Delta^4)$ are not homotopy equivalent. Since $n = 2, 3$ satisfy Conjecture 28, $n = 4$ is the exact minimal counterexample. $\square$

## Independent Zero-Float Verification

`verify_scoville_conj28_n4_disproof.py` executes both independent integer paths (subset DP for all three graphs and full $2^{14} = 16{,}384$-subset inclusion-exclusion for the link), also verifies exact $f$-vectors and $\mathbb{F}_2$ reduced Betti numbers of the small links for $n = 2, 3$ (confirming the $n = 3$ link has $f = (21, 162, 570, 924, 612, 116)$ and nonvanishing reduced homology while $p(\Delta^3) = p(\partial\Delta^3) - 4 p(\mathrm{lk})$ holds), and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

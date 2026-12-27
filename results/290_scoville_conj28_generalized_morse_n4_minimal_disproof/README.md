# Minimal $n = 4$ Counterexample to Scoville Conjecture 28 on Generalized Morse Complexes ($\tilde{\chi} = -1728$ vs $62592$, `arXiv:2604.18172v1`)

## Target Problem & Exact Scope

**Nicholas A. Scoville (*The complex of discrete Morse matchings of the $n$-simplex: homotopy types and structural results*, `arXiv:2604.18172v1` [`math.AT`, `math.CO`], pp. 6–7, 17–20, Proposition 9, Conjecture 23, Theorem 24, Proposition 25, Corollary 26, Proposition 27 & Conjecture 28)**:
Conjectures that for $n \ge 2$, the generalized Morse complex $\mathrm{GM}(\Delta^n)$ (all matchings on the Hasse diagram of nonempty faces of the $n$-simplex, without acyclicity restriction) is homotopy equivalent to $\mathrm{GM}(\partial\Delta^n)$.

*(Exact scope & boundary: We **disprove Conjecture 28 at the minimal dimension $n = 4$** by computing the exact reduced Euler characteristics via two completely independent zero-float integer algorithms (bipartite subset dynamic programming and inclusion-exclusion over all $2^{14}$ subsets of the even-cardinality side of the link): $\tilde{\chi}(\mathrm{GM}(\Delta^4)) = -1728 \ne +62592 = \tilde{\chi}(\mathrm{GM}(\partial\Delta^4))$, with link polynomial $p(\mathrm{lk}) = -12864$ satisfying $p(\Delta^4) = p(\partial\Delta^4) - 5\,p(\mathrm{lk})$. We explicitly credit Scoville Proposition 9, Theorem 24, Proposition 25, Corollary 26, and Proposition 27 for the cone cover, collapsible-link criterion, and $n = 2, 3$ cases, carefully distinguish failure of vertex-link collapsibility from failure of abstract homotopy equivalence (at $n = 3$, Proposition 27 shows the link has $\mathbb{Z}^2$ reduced homology in degrees 3 and 4, yet Theorem 24 proves both complexes are homotopy equivalent to $\bigvee_{39} S^4$), do NOT touch Conjecture 23 for pure acyclic Morse complexes $\mathrm{M}_P$ in higher dimensions, and record the open zero-comment pre-registration issue `the-omega-institute/trureturing#20492` containing no proof or counterexample.)*

## Exact Integer Proof at $n = 4$

Label the $2^5 - 1 = 31$ nonempty faces of $\Delta^4$ by bitmasks $1, \dots, 31$, with top simplex $H = 31$ and codimension-1 face $F = 30$. Edges of the Hasse diagram connect pairs whose XOR is a power of $2$, making the Hasse diagram bipartite between odd- and even-cardinality faces. Every matching of $\Delta^4$ uses at most one edge incident to $H$, so the signed matching polynomial $p(G) := \sum_M (-1)^{|M|}$ satisfies
$$p(\Delta^n) = p(\partial\Delta^n) - (n + 1)\,p(\partial\Delta^n \setminus \{F\}), \qquad \tilde{\chi}(\mathrm{GM}(G)) = -p(G).$$
1. **Path 1 (Exact bipartite subset DP)**: Processing the odd-cardinality vertices sequentially and tracking the exact signed sum $D_i(S)$ of matchings occupying subset $S$ of the even-cardinality side yields
   $$p(\Delta^4) = 1728, \qquad p(\partial\Delta^4) = -62592, \qquad p(\partial\Delta^4 \setminus \{F\}) = -12864,$$
   satisfying $-62592 - 5(-12864) = 1728$.
2. **Path 2 (Independent inclusion-exclusion on the 14-vertex right side $R$ of the link)**: Setting $c_u(S) := |N(u) \cap S|$ for each left vertex $u$,
   $$p(\mathrm{lk}) = \sum_{S \subseteq R} (-1)^{|S|} \sum_{j=|S|}^{14} \binom{14 - |S|}{j - |S|} [t^j] \prod_u (1 + c_u(S) t) = -12864.$$

Therefore $\tilde{\chi}(\mathrm{GM}(\Delta^4)) = -1728 \ne 62592 = \tilde{\chi}(\mathrm{GM}(\partial\Delta^4))$, so $\mathrm{GM}(\Delta^4)$ and $\mathrm{GM}(\partial\Delta^4)$ are not homotopy equivalent. Since $n = 2, 3$ satisfy Conjecture 28, $n = 4$ is the exact minimal counterexample. $\square$

## Priority & Attribution Note

- **Retrospective audit (15-source screen, commit `c3f31d24669e`, `2026-12-25T09:39:59Z`)**: No prior external disproof of Conjecture 28 appeared before our commit. GitHub issue `the-omega-institute/trureturing#20492` (opened `2026-10-23T00:21:21Z`, updated `2026-12-20T16:11:34Z`, `OPEN`, `0` comments) is a statement-only pre-registration explicitly noting `"No solution is claimed"`, and `ClosedMath` (`2604.18172-02`) and `ColdHarvest` (`CH-125667`, `CH-125668`) list the problem as open. The citing preprint `arXiv:2609.06844v1` (6 Sep 2026) studies *strong* discrete Morse matching complexes rather than $\mathrm{GM}(\Delta^n)$.
- **Label & bibliographic corrections**: Qualified `#20492` to `the-omega-institute/trureturing#20492`, corrected `Propositions 25-26` to `Proposition 25` and `Corollary 26` under the paper's shared counter (with explicit attribution to `Theorem 24` and `Proposition 27`), and added full author name and title.

## Independent Zero-Float Verification

`verify_scoville_conj28_n4_disproof.py` executes both independent integer paths (subset DP for all three graphs and full $2^{14} = 16{,}384$-subset inclusion-exclusion for the link), also verifies exact $f$-vectors and $\mathbb{F}_2$ reduced Betti numbers of the small links for $n = 2, 3$ (confirming the $n = 3$ link has $f = (21, 162, 570, 924, 612, 116)$ and nonvanishing reduced homology while $p(\Delta^3) = p(\partial\Delta^3) - 4 p(\mathrm{lk})$ holds), and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. N. A. Scoville, *The complex of discrete Morse matchings of the $n$-simplex: homotopy types and structural results*, `arXiv:2604.18172v1` [`math.AT`, `math.CO`] (20 Apr 2026), pp. 6–7, 17–21, Proposition 9, Conjecture 23, Theorem 24, Proposition 25, Corollary 26, Proposition 27, and Conjecture 28.

# Sharp CFSG-Free Minimum and Rigidity of the Harmonic Mean of Element Orders for All Finite Groups with $G/R(G) \cong A_5$ and $R(G) \ne 1$ (`arXiv:2612.36923v1`, Remarks 5.4 & 6.8)

## Target Problem & Exact Scope

For a finite group $G$, let $m(G) = \sum_{g \in G} 1/o(g)$ (including the identity element) and $\mathrm{hm}(G) = |G| / m(G)$. In **Khawar Mehmood** (*Nonsolveable groups and the harmonic mean of element orders*, `arXiv:2612.36923v1`, 22 pp., submitted `2026-12-22T12:34:21Z`), Proposition 5.3 (pp. 9--10) already establishes the $\ge 187/60 \cdot r$ normalized deficit for three of the four minimal-normal branches (central/faithful odd characteristic at $10/3 \cdot r$ and central characteristic $2$ at $187/60 \cdot r$) while Remark 5.4 computes $\mathrm{hm}(C_2 \times A_5) = 1200/337$ and $\mathrm{hm}(\mathrm{SL}_2(5)) = 600/131$, leaving open the faithful characteristic-$2$ upgrade (from $75/32 \cdot r$ to $> 187/60 \cdot r$) and equality rigidity on $G/R(G) \cong A_5$ with $R(G) \ne 1$ (Remarks 5.4 and 6.8, where uniqueness was verified computationally only for $|G| \le 1500$).

We completely resolve the $G/R(G) \cong A_5 \ne G$ branch **without using the Classification of Finite Simple Groups (CFSG)** (strictly scoped to this branch, without claiming the global third-smallest value across all nonsolvable groups):

- **Sharp Lower Bound & Rigidity Theorem**: For every finite group $G$ with $G/R(G) \cong A_5$ and $R(G) \ne 1$,
  $$\mathrm{hm}(G) \ge \frac{1200}{337} > \frac{1764}{499} = \mathrm{hm}(\mathrm{PSL}_2(7)) > \frac{3600}{1063},$$
  with equality **if and only if** $G \cong C_2 \times A_5$.
- **Proof Architecture (CFSG-Free)**:
  1. Strict quotient monotonicity ($K \lhd H, K \ne 1 \implies \mathrm{hm}(H) > \mathrm{hm}(H/K)$) reduces to a minimal normal elementary abelian $p$-subgroup $V = R/K \cong \mathbb{F}_p^d$ on which $Q = E/V \cong A_5$ acts either trivially ($d = 1$, central) or faithfully and irreducibly, requiring total normalized reciprocal defect $\sum_{g \in A_5} \Delta(g) \ge 599/30 - 60 \cdot (337/1200) = 187/60$.
  2. **Odd Characteristic ($p \ge 3$)**: Every involution in $A_5$ has a nonzero fixed vector (a faithful scalar $-I$ would be central, impossible in $A_5$), so the $15$ involution fibers alone contribute $\ge (15/2)(1 - 1/p)^2 \ge 10/3 > 187/60$.
  3. **Characteristic $2$, Faithful**: Since $5 \nmid |\mathrm{GL}_3(2)| = 168$, $d \ge 4$. The three conjugate involutions $(23)(45), (24)(35), (12)(45)$ generate $A_5$, so their fixed-subspace codimension $c$ satisfies $3c \ge d \ge 4 \implies c \ge 2$, giving total defect $\ge 15(1 - 2^{-c})/4 + (1 - 2^{-d})/2 \ge 105/32 > 187/60$.
  4. **Characteristic $2$, Central ($V = C_2$)**: Identity, order-3, and order-5 fibers already contribute $1/4 + 20/12 + 24/20 = 187/60$; equality forces every involution in $A_5$ to lift to involutions. Lifting the $(2, 3, 5)$ triangle presentation $A_5 = \langle a, b \mid a^2 = b^3 = (ab)^5 = 1 \rangle$ (adjusting $A \mapsto Az$ if $(AB)^5 = z$) constructs a splitting section, forcing $E \cong C_2 \times A_5$ (while the non-split central cover $\mathrm{SL}_2(5)$ strictly gives $600/131 > 1200/337$).

## Verification

Run `python -B -S verify_mehmood_2612_36923_a5_harmonic_mean.py` and `python -B -S -O verify_mehmood_2612_36923_a5_harmonic_mean.py` (standard library only, exact rational arithmetic, 12 physical source-level mutations verified and rejected).

## Priority, Intra-Repo Deduplication & Attribution Note

- **Primary source credit (`Proposition 5.3` & submission date)**: Submission date corrected to `22 Dec 2026` (`2026-12-22T12:34:21Z`; zero AI disclosure in source). Mehmood's Proposition 5.3 (pp. 9--10) and Remark 5.4 (p. 10) already cover odd characteristic ($10/3 \cdot r$) and central characteristic $2$ ($187/60 \cdot r$) as well as $\mathrm{hm}(C_2 \times A_5) = 1200/337$ and $\mathrm{hm}(\mathrm{SL}_2(5)) = 600/131$; the new closure here is the faithful characteristic-$2$ upgrade ($75/32 \to 105/32 > 187/60$) and CFSG-free splitting rigidity at equality.
- **Intra-repository deduplication (`Dir 146`, `-8,143 s`)**: Earlier sibling [Dir 146](../146_mehmood_2612_36923_a5_s5_quotient_sharp_harmonic_bounds/README.md) (commit `5c09bed75508d125ceb4cab33ffee349379657fe`, `2026-12-25T00:42:01Z`, `8,143 s` prior to this entry `94afd6f8`, `2026-12-25T02:57:44Z`) independently proved the same $\mathrm{hm}(G) \ge 1200/337 \iff G \cong C_2 \times A_5$ theorem (plus the $S_5$-quotient bound $7200/1961$) via Sylow transfer. This directory should be counted as an alternative $(2,3,5)$-presentation splitting proof and explicit $\mathrm{SL}_2(5)$ matrix verification rather than a separate theorem count. Zero external collisions found.

## References

1. Khawar Mehmood, *Nonsolveable groups and the harmonic mean of element orders*, `arXiv:2612.36923v1` [math.GR], submitted 22 Dec 2026 (22 pp.), DOI: [`10.48550/arXiv.2612.36923`](https://doi.org/10.48550/arxiv.2612.36923) (Proposition 5.3, pp. 9--10; Remark 5.4, pp. 10, 13; Remark 6.8, p. 13).
2. Iulia Catalina Plesca and Marius Tarnauceanu, *Finite groups with integer harmonic mean of element orders*, Journal of Algebra and Its Applications **24** (2025), no. 03, 2550083, DOI: [`10.1142/S0219498825500835`](https://doi.org/10.1142/S0219498825500835).
3. Iulia Catalina Plesca and Marius Tarnauceanu, *A criterion for solvability of a finite group by the harmonic mean of element orders*, Beitrage zur Algebra und Geometrie / Contributions to Algebra and Geometry (2026), DOI: [`10.1007/s13366-026-00862-w`](https://doi.org/10.1007/s13366-026-00862-w).
4. Alireza Khalili Asboei, *Solvability criteria and the characterization of $A_5$ via the harmonic mean of element orders*, Beitrage zur Algebra und Geometrie / Contributions to Algebra and Geometry (2026), DOI: [`10.1007/s13366-026-00878-2`](https://doi.org/10.1007/s13366-026-00878-2).
5. Tushar Halder and Sachin Ballal, *The harmonic mean of element orders and the solvability of finite groups*, `arXiv:2612.18452v1` [math.GR], 2026, DOI: [`10.48550/arXiv.2612.18452`](https://doi.org/10.48550/arxiv.2612.18452).
6. Timothy C. Burness and Stuart D. Scott, *On the number of prime order subgroups of finite groups*, Journal of the Australian Mathematical Society **87** (2009), no. 3, 329--357, DOI: [`10.1017/s1446788709000226`](https://doi.org/10.1017/s1446788709000226).
7. Thomas J. Laffey, *The number of solutions of $x^p = 1$ in a finite group*, Mathematical Proceedings of the Cambridge Philosophical Society **80** (1976), no. 2, 229--231, DOI: [`10.1017/s0305004100052865`](https://doi.org/10.1017/s0305004100052865).

# Non-Clique Portal Wiring and Rooted Gadget Obstructions for Remark 8 (`hexagon:2612.07341v1`, 11-Regular Linial Counterexamples)

## Target Problem & Exact Scope

In **Anh Luong**, *Explicit Counterexamples to Linial's Conjecture for All $\delta \ge 9$* (`hexagon:2612.07341v1`, `PALOMAR-2026-12-24-000107`, Dec 2026), Section 2 proves a portal-block connected domination wiring lemma assuming the portal set $P$ induces a clique, and Remark 8 leaves open the existence of $11$-regular counterexamples to Linial's conjecture (Section 5.2 provides only a minimum-degree $11$ gadget on $20$ vertices).

We establish three exact structural results (explicitly leaving the global existence of $11$-regular counterexamples **open**, and noting that the author's companion repository already generalizes the number of portals to $p \ge 1$):

1. **Clique-Free Portal Wiring Formula**:
   Let $B = P \sqcup S \sqcup W$ be a finite connected simple graph with $|P| = p \ge 2$, $S, W \neq \emptyset$, complete bipartite adjacency between $P$ and $S$, and no edges between $P$ and $W$ (**with NO clique assumption on $B[P]$ and arbitrary $B[S]$**). Wiring $L \ge 2$ disjoint copies of $B$ along any connected loopless $p$-regular multigraph $T$ yields a connected simple graph $G_T$ with exact connected domination number
   $$\gamma_c(G_T) = (\gamma_c(B'; q) + 1) L - 2,$$
   where $B' = B - (P \setminus \{q\})$ for any $q \in P$ (since any valid non-portal part $A_i^*$ must intersect $S_i$, which automatically dominates all unselected portals in $P_i$).
2. **Template-Free Exclusion of All $t = 4$, $w \le 16$ Rooted Gadgets**:
   For **any** finite simple graph $W$ of order $w \le 16$ with a distinguished root $a$ and every non-root vertex having degree $\ge 11$ (no regularity or template restriction), $\gamma_c(W; a) \le 3$. Indeed, pick $y \in N(a)$, let $U = V(W) \setminus (N[a] \cup N[y])$ and $C = N(y) \setminus \{a\}$ ($|C| \ge 10$). Putting $d = w - 12 \le 4$, we have $|U| \le d$, and each $z \in U$ is non-adjacent to at most $d - 2$ vertices in $C$ (having already spent $a, y$ among its $\le d$ non-neighbors), so at most $d(d - 2) \le 8 < 10$ candidates in $C$ are vetoed; any remaining $x \in C$ makes $\{a, y, x\}$ a rooted connected dominating set of size $3$. Thus no $t = 4$ rooted gadget can cross the Linial slope threshold $w \le 4t$.
3. **Exact Parity and Erd\H{o}s-Gallai Obstructions on the 20-Vertex Section 5.2 Gadget**:
   - **Template-free handshaking parity**: Any $20$-vertex graph with root degree $p = 2$ and all $19$ non-root vertices of degree $11$ has odd degree sum $2 + 19 \cdot 11 = 211$, hence cannot exist.
   - **Local edit Erd\H{o}s-Gallai obstruction**: Raising the root degree of the Section 5.2 gadget (degrees $2, 14, 14, 12, 11^{\times 16}$) from $2$ to $3$ by adding one missing root edge and deleting non-root edges to make all non-root degrees $11$ forces deletion degree sequences $(4, 3, 1)$, $(3, 3, 2)$, or $(3, 3, 1, 1)$, all three of which fail the $k = 2$ Erd\H{o}s-Gallai inequality (giving margins $-4, -2, -2$). (The bare target degree sequence $(11^{\times 19}, 3)$ itself is graphic, so global $11$-regular existence with full rewiring or larger gadgets remains open.)

## Verification

Run `python -B -S verify_luong_2612_07341v1_remark8.py` and `python -B -S -O verify_luong_2612_07341v1_remark8.py` (standard library only, exact bitmask and integer verification, 15 physical source-level mutations verified and rejected in both modes).

## Priority & Attribution Note

- **Identifier Disambiguation (HexagonMath vs. arXiv)**: The source preprint for this note is **HexagonMath `hexagon:2612.07341v1`** (published December 24, 2026; updated to `hexagon:2612.07341v2` on December 26, 2026 solely to add a contact email) and **Palomar `PALOMAR-2026-12-24-000107`**, **not** `arXiv:2612.07341v1` (which is an unrelated fluid-dynamics paper on drop friction).
- **Companion Lean 4 Formalization Scope**: In the companion repository (`luong-anh/linial-counterexamples`, `LinialCounterexamples/Structural/Wiring.lean`), the block-wiring formalization generalizes Lemma 2 (p. 2) from $p \in \{2, 3\}$ to $p \ge 1$ portals while retaining the `portal_clique` hypothesis on $B[P]$; Claim 1 above removes the clique hypothesis on $B[P]$ entirely.
- **Subsequent Resolution of Global 11-Regular Existence**: After this result was committed (`2026-12-25T03:33:54Z`), leaving global $11$-regular counterexample existence open while excluding all $t = 4$, $w \le 16$ rooted gadgets and local edge deletions on the $20$-vertex Section 5.2 gadget, **Hanyong Wang** (`2026-12-25T09:07:51Z`, https://doi.org/10.5281/zenodo.25625535) constructed connected simple $11$-regular counterexamples on $182h + 38$ vertices with maximum leaf number $135h + 30$ (limiting leaf ratio $135/182 < 3/4$) by bridge-joining complete graphs to a $19$-vertex rooted gadget ($w = 19 > 16$, consistent with Claim 2 and Claim 3 above). Independently, **YuWen Li** (`2026-12-26T14:23:32Z`, `hexagon:2612.08427v1`) constructed $\delta = 8$ counterexamples.

## References

1. Anh Luong (sponsor; `no-human-author-claimed`), *Explicit Counterexamples to Linial's Conjecture for All $\delta \ge 9$*, HexagonMath `hexagon:2612.07341v1` (December 24, 2026; `v2` December 26, 2026), https://hexagonmath.org/abs/2612.07341v2; Palomar Registry `PALOMAR-2026-12-24-000107`, https://palomar-registry.org/entry?id=PALOMAR-2026-12-24-000107&version=1; companion repository: https://github.com/luong-anh/linial-counterexamples
2. Hanyong Wang, *Few leaves in spanning trees of 11-regular graphs*, Zenodo preprint, December 25, 2026 (`2026-12-25T09:07:51Z`). https://doi.org/10.5281/zenodo.25625535
3. YuWen Li, *Counterexamples to Linial's Conjecture for Minimum Degree 8*, HexagonMath `hexagon:2612.08427v1`, December 26, 2026. https://hexagonmath.org/abs/2612.08427v1

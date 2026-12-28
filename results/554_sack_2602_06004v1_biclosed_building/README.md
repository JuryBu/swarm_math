# Conjecture 9.4 of Sack (`arXiv:2602.06004v1`): Biclosed Graphical Ornamentations Form a Lattice Under Reachability Joins

## Result Summary

This directory contains a complete proof of **Conjecture 9.4** of Andrew Sack, *Lattices from Pointed Building Sets: Generalized Ornamentation Lattices* (`arXiv:2602.06004v1`), together with an extension to symmetrically attainable pointed building sets, an explicit meet-discrepancy counterexample on the four-vertex path $P_4$, and an exact interval-counting recurrence:

- **Formal Root-Vector Definition & Resolution of Conjecture 9.4:** Working under Sack's formal root-vector definition ([Ex. 3.2, Defs. 9.1–9.2], where $\Phi_G = \{e_z - e_x : x \ne z,\ x,z \text{ in the same component}\}$ excludes the zero vector), for every finite undirected graph $G$ (including disconnected graphs, isolated vertices, and the empty graph), the inclusion poset of biclosed graphical ornamentations is a **lattice**.
  - The join of any family $\mathcal{F}$ is the reflexive transitive closure $J$ of the union of its relations: reachability preserves graph-connected rows (each step $v_t R_t v_{t+1}$ absorbs the entire connected row $R_t(v_t)$ into $J(x)$) and preserves root coclosure $xJz \Rightarrow xJy \lor yJz$ for distinct $x,y,z$ in the same component (by splitting the first nontrivial step $xRv$ of a witnessing walk at $y$).
  - The empty join is the diagonal bottom element, and the meet of $R, S$ is the join of all their common lower bounds.
  - Note on `Paper.tex` L1382: the informal reformulation immediately after Def. 9.2 omits $i \ne k$; taken literally, it would reject the diagonal relation on $K_2$ (whose selected root set is empty) and destroy the lattice property on $K_2$. Under the formal root-vector definition—which agrees with the complete-graph quasitrivial-semigroup interpretation of [Rem. 9.3]—Conjecture 9.4 holds unconditionally.
- **Extension to Symmetrically Attainable Pointed Building Sets:** For any finite pointed building set $\mathsf{B}$ whose attainability preorder $A$ is symmetric, biclosed ornamentations again form a lattice with reachability joins (via saturation under the pointed union axiom $(C,x),(T,v) \mapsto (C \cup T, x)$).
- **Ambient Embeddings & $P_4$ Meet Discrepancy:** On a connected graph, the biclosed graphical poset embeds as an induced join-subsemilattice of the complete-graph lattice (and on a disconnected graph, into the product over connected components, or via component-ordered cross arrows preserving nonempty joins), yet meets need not agree with the ambient complete-graph lattice: on $P_4$ with edges $01, 03, 12$, the pair $R=(0,01,012,013)$, $S=(0,01,0123,03)$ has ambient $K_4$-meet $T=(0,01,02,03)$ but graphical $P_4$-meet equal to the diagonal $(0,1,2,3)$.
- **Ordered-Block Interval Recurrence:** Using the equivalence-class / ordered-partition characterization (nonsingleton blocks marked full or empty internally), a prefix-set recurrence counts admissible elements in any interval $[L, H]$ without enumerating quadratic pair tables, identifying Hasse covers by count $= 2$.

**Attribution:** Reachability joins for *unrestricted* ornamentations of pointed building sets are proved in Sack (`2602.06004v1`, Theorem 4.8). Chain-splitting coclosure arguments have direct precedents in Hetyei–Krattenthaler (*Eur. J. Comb.* **32**, 2011, Proposition 4.2, for bipartitional relations on $X^2$; in fact, lifting off-diagonal relations to $C^2$ via ordered blocks, applying Prop. 4.2, and projecting back recovers the coclosure half directly) and Abram–Bastidas–Gélinas–Pilaud–Sack (`2508.01606v1`, Proposition 4.17; *Math. Z.* 2026, for biclosed reorientations of directed trees). Complete-graph / full type-A lattice structure is attributed to an unpublished manuscript of Dyer as cited in Wang–Wang (*Comm. Algebra* **54**, 2026, Remark 3.9) and Sack (`2602.06004v1`, Remark 9.3), and the ordered-block description corresponds to associative quasitrivial semigroups (Couceiro–Devillet–Marichal, *Semigroup Forum* **98**, 2019). The contribution here is identifying and proving simultaneous stability of connected rows and root coclosure under reachability for all finite undirected graphs and symmetrically attainable pointed building sets, the explicit $P_4$ meet discrepancy, and the interval recurrence.

## Contents

- [`proof.md`](proof.md): Self-contained proof of Conjecture 9.4 (including the formal root-vector clarification against `Paper.tex` L1382, transparent prior-work attribution and diagonal-projection reduction to Hetyei–Krattenthaler Prop. 4.2 + Sack Thm. 4.8, pointed building set extension, $P_4$ meet discrepancy, and interval recurrence).
- [`verify_sack_biclosed_building.py`](verify_sack_biclosed_building.py): Primary zero-dependency pure Python 3.9 exact verifier (exhaustive all graphs on $n \le 4$, targeted disconnected/non-tree/pointed building set checks, $P_4$ ambient vs graphical meet, Sack Fig. 8 directed non-join check, interval recurrence vs direct enumeration, and `33` single-line physical mathematical mutation tests).
- [`verify_sack_biclosed_referee.py`](verify_sack_biclosed_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier from raw integer root vectors (exhaustive all `1,100` labeled graphs on $n = 0 \dots 5$ across `53` isomorphism orbits representing `137,154,320` labeled-graph unordered pairs on $n=5$, plus $C_6$, $K_{2,3}$, $K_{2,3}\sqcup K_1$, $K_{3,3}$ (`33,739,005` pairs), triangular prism (`23,505,796` pairs), 6-vertex fork tree, $P_3\sqcup P_3$, all `173` pointed building sets on $n=3$ (`68` symmetric / `5,635` pairs), `6,281` interval-recurrence checks for $n \le 4$, Sack Fig. 8 directed diamond (`17` elements, `2` minimal upper bounds), and `31` single-line physical mathematical mutation tests).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_sack_biclosed_building.py
python -B -S -O verify_sack_biclosed_building.py

python -B -S verify_sack_biclosed_referee.py
python -B -S -O verify_sack_biclosed_referee.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_sack_biclosed_building.py` | `90e2a2af079e80241daded7e14fcac391f1a3994a7d8e49ba30d778d413f717d` | `df0e5871ce9d8e3b` | `33/33` |
| `verify_sack_biclosed_referee.py` | `651181d31d617fe3939dae217449c97edde5a713aed659daed1c97d1551688f4` | `c4002f88c32c92b1` | `31/31` |

Total single-line physical mutations killed across both independent verifiers: **`64/64`**.

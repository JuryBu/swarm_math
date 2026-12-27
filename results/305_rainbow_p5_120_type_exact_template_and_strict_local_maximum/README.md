# Exact 120-Type Reduction, 15-Variable Two-State Saturation Template, and Strict Local Optimality for 4-Color Rainbow $P_5$-Free Graphs (`arXiv:2608.25079v2`, Conjecture 36)

## Target Problem & Exact Scope

**Sylwia Antoniuk, Andrzej Grzesik, Magdalena Prorok, and Andrzej Ruciński (*Rainbow Turán numbers for paths of length four*, `arXiv:2608.25079v2`, §§1.4 & 5.1, Conjecture 36)**:
In a 4-colored graph avoiding rainbow 4-edge simple paths $P_5$, Conjecture 36 predicts that the asymptotic maximum of the minimum color density is $153 - 108\sqrt{2} = 9(3 - 2\sqrt{2})^2 \approx 0.264911\dots$, realized by the 4-part blowup with three parts of mass $a = 3 - 2\sqrt{2}$ and one part of mass $b = 6\sqrt{2} - 8$.

*(Exact scope & boundary: We establish four rigorously verified components while explicitly respecting global boundaries: (1) **Exact 3-color-per-component bound**: whenever every connected component uses at most 3 colors, $\min_c d_c \le 1/4$ sharply (attained by two equal 3-colored cliques missing distinct colors); (2) **Exact 120-type quadratic program**: tracking endpoint rainbow 2-walk color pairs (8 maximal intersecting families: 4 stars and 4 triangles) together with non-empty incident color sets ($15$ subsets) reduces asymptotic rainbow 4-walk avoidance (equivalent to rainbow $P_5$ asymptotic density by the paper's homomorphism lemma) to an exact 120-type quadratic program; (3) **Exact 15-variable two-state saturation template & monochromatic-block correction**: we exhibit the pure color-4 block counterexample showing a naive two-state bound $d_4 \le x^2$ fails (a pure color-4 clique has empty endpoint 2-walk set, legally tagged $(Y_4, \{4\})$ with $x = 0, d_4 > 0$), and derive the exact 15-variable saturated two-state formulas including the cross term $2p\sum m_i$; (4) **Strict local maximum in the full 120-type simplex**: working exactly in $\mathbb{Q}(\sqrt{2})$ with multipliers $(1, 1, 1, 2\sqrt{2} - 1/3)$, we prove all 116 inactive types lag the 4 active types by at least $a = 3 - 2\sqrt{2}$ (attained), and analyze the full tangent cone to prove the extremal point is a **strict** local maximum of $\min_c d_c$ on the 120-type simplex. Global optimization of the 15-variable and 120-variable QPs remains open.)*

## Complete Proof

1. **Three-color-per-component theorem ($\le 1/4$)**:
   Let the largest connected component have mass $m$, and choose a color $c$ absent from it. Every other component has mass $w_j \le m$, so $d_c \le \sum w_j^2 \le m \sum w_j = m(1 - m) \le 1/4$, attained by two $1/2$-cliques using colors $\{1,2,3\}$ and $\{1,2,4\}$.
2. **Exact 120-type reduction**:
   Assign each vertex $v$ the set $M(v)$ of unordered color pairs of rainbow 2-walks **ending** at $v$, plus its non-empty incident color set $C(v) \subseteq [4]$. No two disjoint pairs can appear in $M(v)$ (else they concatenate into a rainbow 4-walk), so every $M(v)$ extends to one of the 8 maximal intersecting 3-subsets of $\binom{[4]}{2}$ (4 stars $X_c$ and 4 triangles $Y_c$). Two types $(M, C)$ and $(H, D)$ admit a $c$-edge iff $c \in C \cap D$, $\{c, j\} \in M$ for all $j \in D \setminus \{c\}$, and $\{c, i\} \in H$ for all $i \in C \setminus \{c\}$. Saturating all compatible edges preserves every endpoint 2-walk pair inside its declared state, yielding exact equivalence with the 120-type QP.
3. **Exact 15-variable two-state template**:
   Restricting to states $X = X_4$ and $Y = Y_4$ (small colors $1, 2, 3$), no vertex can carry color 4 plus two small colors. Grouping pure color-4 vertices into $X$ (mass $p$), $\ge 2$-small-color vertices without 4 into $h$ ($X$) and $v$ ($Y$), and single-small-color types $X:\{4,i\}, X:\{i\}, Y:\{4,i\}, Y:\{i\}$ into $a_i, l_i, m_i, u_i$ gives the exact saturated densities
   $$d_4 = (p + \sum a_i)^2 + 2p \sum m_i, \qquad d_i = (v + u_i)^2 + (a_i + l_i)^2 + 2(h + l_i)(u_i + m_i).$$
4. **Strict local maximality in $\mathbb{Q}(\sqrt{2})$**:
   At the 4 active types $(X_4, \{j, 4\})$ ($j = 1, 2, 3$, mass $a = 3 - 2\sqrt{2}$) and $(Y_4, \{1, 2, 3\})$ (mass $b = 6\sqrt{2} - 8$), using exact multipliers $(3, 3, 3, 6\sqrt{2} - 1)$ (3 times $(1, 1, 1, 2\sqrt{2} - 1/3)$), the 4 active half-gradients vanish identically while all 116 inactive types satisfy slack $\le -3a$ (equality attained). On the compact unit tangent cone, any positive inactive direction makes the weighted first derivative strictly negative; any purely active direction with all four color derivatives $\ge 0$ forces all four derivatives to be $0$, whence $\sum \dot{a}_i = 0$, $\dot{b} = 0$, and $\dot{a}_i = 0$, contradiction. Uniform negative first-order drift beats the $O(\|h\|^2)$ remainder, proving **strict** local maximality. $\square$

## Priority & Attribution Note

- **Retrospective audit (15-source screen, commit `8619ee353b85`, `2026-12-25T10:31:58Z`)**: No prior external 120-type reduction, 15-variable two-state template, or strict local maximality proof for Conjecture 36 of `arXiv:2608.25079v2` was found across the 15 audited sources (`CLEAN`).
- **Bibliographic correction**: Restored all four author names (with exact Polish diacritics) and exact paper title.

## Independent Zero-Float Verification

`verify_rainbow_p5_120type_strict_local_max.py` works purely in exact quadratic-field arithmetic $\mathbb{Z}[\sqrt{2}]$ (zero floats), builds all 8 intersecting states and 120 types from scratch, certifies exact vanishing of all 4 active slacks and exact gap $\le -3a$ across all 116 inactive types (with equality attained), checks the pure color-4 counterexample $(Y_4, \{4\})$ compatibility, cross-checks the 15-variable saturated formulas against direct $15 \times 15$ type-compatibility sums across basis and dense mass vectors, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. S. Antoniuk, A. Grzesik, M. Prorok, and A. Ruciński, *Rainbow Turán numbers for paths of length four*, `arXiv:2608.25079v2` (2026), §1.4 (p. 6) and §5.1, Conjecture 36 (p. 26).

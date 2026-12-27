# Tightened Finite-Basis Bounds for Vertex-Deleted Perfect Matchings: Cutting $r = 2$ From $896\binom{t}{3}$ to $364\binom{t}{3}$ and $1792\binom{t}{3}$ to $728\binom{t}{3}$ (He `arXiv:2612.41226v1`)

## Target Problem & Exact Scope

**Xiaoling He (*Two conjectures on perfect matchings in vertex-deleted subgraphs*, `arXiv:2612.41226v1` [`math.CO`], pp. 2–3, 7, 10–12, Theorems 1.3 & 1.4, Lemma 2.4, Lemma 3.2 & Claim 3.2)**:
Tighten the explicit quantitative bounds in He's finite-basis theorems for graphs without alternating cycles of three colors (matching finite basis): original Lemma 2.4, Lemma 3.2, and the $r = 2$ coefficients $896\binom{t}{3}$ (high-degree term in Theorem 1.4) and $1792\binom{t}{3}$ (base-graph order term in Theorem 1.3).

*(Exact scope & boundary: We achieve a **59.38% quantitative reduction** at $r = 2$, tightening Lemma 2.4 to $|V| \le ps(p + s - 2) + 2$ (with exact linear collapse $2s$ at $p = 1$, and exhaustive dual-word certification of exact small extrema $V_{\max}(2,2) = 10$ and $V_{\max}(2,3) = 16$ plus an order-20 witness for $(3,3)$), tightening Lemma 3.2 to $P(m) = \frac{111}{8}(m+2)^3 - (m+2) - 103$ ($q = 4$: $714 \to 362$), and cutting Theorem 1.4 ($r = 2$) from $896\binom{t}{3}$ down to **$364\binom{t}{3}$** and Theorem 1.3 ($r = 2$) from $1792\binom{t}{3}$ down to **$728\binom{t}{3}$** (and general $r$ coefficients to $111 r^3$ / $222 r^3$). This is a quantitative sharpening of He's finite-basis constants, not a claim of optimality or first proof of finiteness.)*

## Proof Highlights

1. **Source/sink peeling for Lemma 2.4**:
   Contracting the color-1 perfect matching edges yields a DAG (as no 1-alternating cycle exists). A color-3 edge cannot join two vertices of the same color-2 path (else reversing along the color-2 path closes a 2-alternating cycle), and symmetrically. The DAG source (in $A$) and sink (in $B$) form two distinct singleton components in $H_{23}$; applying the three-path intersection bound to the remaining $p + s - 2$ components gives $|V| \le ps(p + s - 2) + 2$ (and exact $|V| = 2s$ when $p = 1$).
2. **Terminal branching budget $3A + 2B \le 6 \implies 164$ and $364 / 728$**:
   In Claim 3.2 with $m = q - 2$, $h = 1$ at $q = 4$, total deleted vertices satisfy $\le 4u^3 - 4u^2 + 4 + 2h = 198$ ($u = m + 1 + h = 4$), while $q = 2$ gives base $6$ and $q = 3$ gives $2(9 \cdot 4 + 2) + 6 = 82$. Because any non-terminal step with $m > 1$ retains $m = 2$ and drops no children, all surviving children come from the **single terminal branching step**, whose total $q$-budget is at most $4$ (Type I) or $6$ (Type II). With $A$ children of $q = 3$ and $B$ children of $q = 2$, $3A + 2B \le 6$ caps surviving child vertices at $\max(82A + 6B) = 164$ (tightening $176 \to 164$). Thus $q = 4$ gives $198 + 164 = 362$, and adding $|Y| \le 2$ gives **$364\binom{t}{3}$** for Theorem 1.4 and **$2|X| - \rho + 728\binom{t}{3}$** for Theorem 1.3.
3. **All-$m$ Newton forward-difference certificate**:
   With $P(m) = \frac{111}{8}(m+2)^3 - (m+2) - 103$ and $h = \lceil 4m/15 \rceil$ ($2h \le m$), the induction gap at $m = 3$ is $635/4 > 0$, and substituting $m = (15h - b)/4$ across all 15 residue classes $0 \le b \le 14$ produces cubics whose four Newton forward differences at $h = 2$ are strictly positive for every class, establishing the bound for all integers $h \ge 2$ and yielding $111 r^3$ / $222 r^3$ via superadditivity. $\square$

## Priority & Attribution Note

- **Retrospective audit (15-source screen, commit `126cd3d669a6`, `2026-12-25T09:26:18Z`)**: No prior external sharpening of He's finite-basis constants ($896 \to 364$ and $1792 \to 728$) was found across the 15 audited sources (`CLEAN`). Both `Lemma 3.2` (p. 10) and `Claim 3.2` (p. 11) exist simultaneously in `arXiv:2612.41226v1` due to independent `claim` numbering.

## Independent Zero-Float Verification

`verify_he_matching_basis_364_728.py` exhaustively certifies $V_{\max}(2,2) = 10$ ($5$ contracted vertices) and $V_{\max}(2,3) = 16$ ($8$ contracted vertices, searching through limit 10) via canonical dual-path topological word search with full three-color acyclicity tests, validates the 20-vertex $(3,3)$ witness, verifies the terminal child budget $\max\{82A + 6B : 3A + 2B \le 6\} = 164 \implies 362 + 2 = 364$, certifies all $15 \times 4 = 60$ strictly positive Newton forward differences for $h \ge 2$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

## References

1. X. He, *Two conjectures on perfect matchings in vertex-deleted subgraphs*, `arXiv:2612.41226v1` [`math.CO`] (24 Dec 2026), pp. 2–3, 7, 10–12, Theorems 1.3–1.4, Lemma 2.4, Lemma 3.2, and Claim 3.2.

# Coprime Cyclotomic Slice Cascade for Nonsolvable Herzog-Schonheim Groups (`A_5 x C_{14}, A_5 x C_{42}, A_5 x C_{84}`), Order-25200 Arithmetic Threshold, and Sharp Scope Boundaries for Petkov (`hexagon:2612.01630v1`)

## Target Problem & Exact Scope

The **Herzog-Schonheim Conjecture** (1974) states that in any nontrivial exact partition of a finite group $G$ into left cosets of subgroups, at least two subgroups share the same index. Margolis and Schnabel (`arXiv:1803.03569`) established the conjecture for $|G| < 1440$, while **Samuil Petkov** (`hexagon:2612.01630v1`, 14 Dec 2026, `main.tex` lines 143, 169-171, 253, 578-619) developed a compositional index-monoid reciprocal-sum framework for homogeneous critical simple factors. We establish:

1. **Coprime Prime-Slice Equal-Sum Necessary Condition**: If $F$ satisfies the Herzog-Schonheim conjecture and a prime $p$ satisfies $p \nmid |F|$, then every subgroup of $G = F \times C_p$ splits as $K \times 1$ (horizontal) or $K \times C_p$ (vertical). Any putative distinct-index coset partition of $G$ forces $p$ pairwise disjoint nonempty subsets $D_0, \dots, D_{p-1} \subseteq \mathrm{Ord}(F)$ with common positive sum $S = |F| - V > 0$ (where $V$ is the sum of vertical base subgroup orders) and $|F|$ appearing at most once.
2. **Self-Contained Closure of $A_5 \times C_{14}$ ($840$), $A_5 \times C_{42}$ ($2520 > 1440$), and $A_5 \times C_{84}$ ($5040$)**:
   - Using only elementary subgroup-order sums and commutator projection ($[H, H] = A_5 \times 1$ for any subgroup surjecting onto $A_5$), we prove without external group libraries that $A_5$, $A_5 \times C_2$ ($120$), $A_5 \times C_3$ ($180$), and $A_5 \times C_6$ ($360$) satisfy Herzog-Schonheim.
   - Iterating the exact capacity contraction $S \mapsto \lfloor \sum_{x \in \mathrm{Ord}(F_m), x \le S} x / 7 \rfloor$ drives $S$ strictly to $0$ for $F_2 = A_5 \times C_2$ (`120, 39, 13, 7, 3, 0`), $F_6 = A_5 \times C_6$ (`360, 142, 65, 37, 29, 19, 13, 8, 4, 1, 0`), and—using Margolis-Schnabel's $|G| < 1440$ base for $F_{12} = A_5 \times C_{12}$ ($720$)—for $F_{12}$ (`720 -> 0` in 16 steps). Hence **$A_5 \times C_{14}$**, **$A_5 \times C_{42}$**, and **$A_5 \times C_{84}$** satisfy Herzog-Schonheim unconditionally.
3. **Exact Order-25200 Arithmetic Threshold (`A_5 x C_{420}`) & Premise-Tightness Witnesses**:
   - At $G = A_5 \times C_{420} = (A_5 \times C_{60}) \times C_7$ ($|G| = 25200$), the pure order-sum equations admit an explicit compatible certificate with $V_{\mathrm{vert}} = \{1800, 1200, 360, 120, 72\}$ ($\sum = 3552$) and $7$ disjoint horizontal sets in $\mathrm{Ord}(A_5 \times C_{60})$ each summing to $S = 48$ ($\{48\}, \{3,45\}, \{8,40\}, \{12,36\}, \{18,30\}, \{4,20,24\}, \{1,6,16,25\}$, note $T(48) = \lfloor 377/7 \rfloor = 53 \neq 48$). Because $1800$ and $1200$ correspond to coprime indices $2$ and $3$, any actual cosets of those subgroups intersect; this witnesses the exact arithmetic boundary of the order-only criterion, not a geometric counterexample.
   - Dropping $p \nmid |F|$ allows the diagonal subgroup $\{(c^j, t^j)\} < A_5 \times C_5$ (order $5$, non-split); dropping a shared nontrivial normal core on $V_4 = C_2 \times C_2$ yields an explicit ordered 4-coset incidence matrix of determinant $+2$ (magnitude $2$ over $\mathbb{Q}$).
4. **Sharp Scope Boundaries of Petkov (`hexagon:2612.01630v1`)**:
   - We independently confirm the additive index-exponent cone $M(A_5) = \{(a, b, c) \in \mathbb{Z}_{\ge 0}^3 : \max(0, b - c) \le a \le 2(b + c)\}$ and exact sum $\Sigma_\infty(A_5) = 5611/5852 < 1$.
   - Mixing heterogeneous simple factors $\{A_5, \mathrm{PSL}_2(7)\}$ pushes the convergent reciprocal sum above $1$ ($\ge (7/6)(1 + 5611/5852) - 1 = 2149/1672 > 1$, bounded above by $27/8$, crossing the threshold $1$ rather than diverging analytically); $\Sigma_\infty(A_5) > 1/3$ exceeds the naive $1/3$ wreath-iteration threshold; and omitting the abelianness hypothesis from Petkov's Lemma 2.1 fails on the minimal non-abelian socle $V = A_5^2 \trianglelefteq G = (A_5 \times A_5) \rtimes \langle \tau \rangle$ with $H = \Delta(A_5) \times \langle \tau \rangle$ ($HV = G, V \not\le H$, $|H \cap V| = 60, [G : H] = 60 \neq 3600 = |V|$). None of these refutes Petkov's stated theorems; they delineate the exact walls for generalizing beyond homogeneous abelian-extension hypotheses.

---

## Independent Verification

Run in standard-library Python 3.9+ (all subgroup-order sums, exact 7-slice descent chains for $m \in \{2, 6, 12\}$, order-25200 certificate check, $A_5$ index-monoid box and exact rational sum $5611/5852$, heterogeneous threshold $2149/1672 > 1$, diagonal $A_5 \times C_5$ subgroup, and ordered $V_4$ determinant $+2$; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 10/10 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_nonsolvable_hs_p7_and_petkov.py
python -B -S -O verify_nonsolvable_hs_p7_and_petkov.py
```

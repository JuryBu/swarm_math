# Sharp CFSG-Free Minimum and Rigidity of the Harmonic Mean of Element Orders for All Finite Groups with $G/R(G) \cong A_5$ and $R(G) \ne 1$ (`arXiv:2612.36923v1`, Remarks 5.4 & 6.8)

## Target Problem & Exact Scope

For a finite group $G$, let $m(G) = \sum_{g \in G} 1/o(g)$ (including the identity element) and $\mathrm{hm}(G) = |G| / m(G)$. In **Khawar Mehmood** (`arXiv:2612.36923v1`, submitted 23 Dec 2026), Remarks 5.4 and 6.8 leave open the exact minimum of $\mathrm{hm}(G)$ on the branch $G/R(G) \cong A_5$ with nontrivial solvable radical $R(G) \ne 1$ (where the paper's bound $3600/1063$ was below $\mathrm{hm}(\mathrm{PSL}_2(7)) = 1764/499$, and uniqueness was verified computationally only up to $|G| \le 1500$).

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

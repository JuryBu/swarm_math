# Recursive Coprime-Scaling Tree Closure Without `(1.1)`, Pairwise-Coprime Leaf Bases, and Strictly Nonlinear Codimension-5 Sharp Equality (`arXiv:2612.39030v1`)

## Target Problem & Exact Scope

Complementing `Dir 151` (single-defect removal of `(1.1)`) on **Puyang Yu** (`arXiv:2612.39030v1`, `Effective_non_vanishing_for_quasi_smooth_WCIs.tex` lines 168-204, 240-316), we prove an orthogonal multi-block recursive closure allowing **arbitrarily many** degrees to violate condition `(1.1)` ($d_j \notin \langle a \rangle$) across arbitrary codimension $c \ge 4$ for $h = 1$, while explicitly demarcating the leaf-base requirement:

1. **Exact Two-Block Coprime Frobenius Splitting**:
   - Let $A, B$ be integer lists ($\ge 2$, $\gcd(A) = \gcd(B) = 1$) with Frobenius numbers $f = F(A), g = F(B)$, and let $m, v \ge 2$ satisfy $\gcd(m, v) = 1$. Then $F(mA \sqcup vB) \le m v + m f + v g$, with exact equality whenever $v > f$ and $m > g$.
2. **Recursive Regularity-Gluing Lemma (Arbitrary Codimension $1 \le c < |A| + |B|$)**:
   - Let $C_A = f + \sum A$, $C_B = g + \sum B$. Assume $\gcd(m, v) = 1$, $\gcd(m, b) = 1$ ($\forall b \in B$), $\gcd(v, a) = 1$ ($\forall a \in A$), $v \ge 2 C_A$, and $m \ge 2 C_B$. If $A$ and $B$ each satisfy $\delta(D; \cdot) \ge F(\cdot)$ for all $1$-regular degree lists of length one less than their weight count, then $m A \sqcup v B$ satisfies $\delta(d; m A \sqcup v B) \ge F(m A \sqcup v B)$ for **every** $1$-regular degree list $d$ of length $1 \le c \le |A| + |B| - 1$ **without assuming `(1.1)`**.
   - Proof: Testing regularity at $q = m, v$ forces at least one common multiple $mv$ among $d_j$. Two common multiples or a multiple $\ge 2mv$ immediately pays $2mv \ge mv + m C_A + v C_B$; a single common multiple equal to $mv$ forces exact partition into $(D_A, D_B)$ inheriting $1$-regularity on all divisors $q > 1$ via parent tests at $m q$ and $v q$.
3. **Self-Contained Pairwise-Coprime Leaf Bases & Reverse-Reduction Guardrail**:
   - Every list $A$ of $\ge 2$ pairwise coprime integers $\ge 2$ satisfies the leaf base unconditionally by a pigeonhole assignment of weights to $|A| - 1$ degrees (producing a product $uw$ with $uw - u - w = F(u, w) \ge F(A)$). Recursively gluing certified blocks builds arbitrarily deep trees (whose upper nodes need **not** be pairwise coprime) covering arbitrary codimensions and arbitrarily many `(1.1)`-violating degrees (e.g., $A = B = (2, 3, 5), m = 23, v = 29, d = (30mv, 30mv, 30mv, 1, 1)$).
   - **Guardrail**: Assuming only global $\gcd(U) = 1$ on an uncertified leaf $U$ reduces back to the general open codimension-$(|U|-1)$ problem via gluing $U$ with $(2, 3)$, yielding $\delta - F = m(\delta(D; U) - F(U))$.
4. **Strictly Nonlinear Codimension-5 Sharp Equality Witness**:
   - Gluing $(2, 3)$ with $(2, 3)$ via $(13, 17)$ and then gluing the result $(26, 39, 34, 51)$ with $(2, 3)$ via $(13, 809)$ produces the 6-weight, 5-degree pair $a = (338, 507, 442, 663, 1618, 2427)$, $d = (2873, 1014, 1326, 10517, 4854)$ with $a \cap d = \varnothing$, full composite $1$-regularity, and exact equality $\delta(d; a) = F(a) = 14{,}589$.

---

## Independent Verification

Run in standard-library Python 3.9+ (400 coprime-gluing conductor verifications, multi-defect witnesses, and depth-2 codimension-5 sharp witness `14589`; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 7/7 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_yu_2612_39030_multiblock_tree.py
python -B -S -O verify_yu_2612_39030_multiblock_tree.py
```

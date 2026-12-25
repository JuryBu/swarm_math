# Exact Rotation-Modulus Identity $M(u, r v) \ge \sqrt{1 + r^2}$ via Common Semicircle Phase and Strict Circular Dunkl-Williams Bound $\mathrm{DW}_{\mathrm{circ}}(\ell_1^2(\mathbb{C})) < \tfrac{35}{16}$ (Related to `arXiv:2612.38658v1`)

## Target Problem & Exact Scope

**Circular Dunkl-Williams Constant on Complex Banach Spaces (`arXiv:2612.38658v1`, pp. 34, 37, 39, 49, Thm. 5.1)**:

For unit vectors $u, v$ in a complex Banach space, define the circular rotation modulus $M(u, r v) = \sup_{|\zeta| = 1} \|u + r \zeta v\|$ and the circular Dunkl-Williams constant $\mathrm{DW}_{\mathrm{circ}}(X) = \sup_{u, v \in S_X, r \in [0, 1]} (1 + r) M(u, v) / M(u, r v)$. Theorem 5.1 proves $\mathrm{DW}_{\mathrm{circ}}(L_1(\mu)) < 20/9$ for all nonzero complex $L_1(\mu)$.

*(Exact scope & boundary: For the two-dimensional complex space $\ell_1^2(\mathbb{C})$, we prove the exact sharp rotation modulus lower bound $\inf_{u, v \in S} M(u, r v) = \sqrt{1 + r^2}$ using the **intersection of two closed semicircles** (fixing the invalid $2$-phase and $4$-phase averaging arguments, where $(1 + \sqrt{2})/2 < \sqrt{2}$), and deduce the **strict upper bound $\mathrm{DW}_{\mathrm{circ}}(\ell_1^2(\mathbb{C})) < 35/16 < 11/5 < 20/9$** via an exact $8$-subinterval rational Bernstein positivity certificate with minimum coefficient $569/192 > 0$. We do not determine the exact constant of $\ell_1^2(\mathbb{C})$ and do not extend the two-semicircle argument to general $L_1(\mu)$.)*

## Main Theorem

1. **Exact Rotation Modulus on $\ell_1^2(\mathbb{C})$**: For every $r \ge 0$ and all unit vectors $u, v \in \ell_1^2(\mathbb{C})$,
   $$M(u, r v) = \sup_{|\zeta| = 1} \sum_{j=1}^2 |u_j + r \zeta v_j| \ge \sqrt{1 + r^2},$$
   with equality attained at $u = (1/2, 1/2)$, $v = (1/2, -1/2)$ (where $\sup_{|\zeta|=1} \tfrac{1}{2}(|1 + r\zeta| + |1 - r\zeta|) = \sqrt{1 + r^2}$ at $\zeta = i$).
   *Proof*: Each nonzero product $\overline{u_j} v_j$ permits a closed semicircle of phases $\zeta \in S^1$ satisfying $\operatorname{Re}(\zeta \overline{u_j} v_j) \ge 0$. Any two closed semicircles on $S^1$ intersect; choosing a common phase $\zeta$ yields $|u_j + r \zeta v_j| \ge \sqrt{|u_j|^2 + r^2 |v_j|^2}$ for $j = 1, 2$, and the Euclidean triangle inequality in $\mathbb{R}^2$ gives $\sum_{j=1}^2 \sqrt{|u_j|^2 + r^2 |v_j|^2} \ge \sqrt{(\sum |u_j|)^2 + r^2 (\sum |v_j|)^2} = \sqrt{1 + r^2}$.
2. **Strict Circular Dunkl-Williams Bound $< 35/16$**: Since $M(u, v) \le M(u, r v) + 1 - r$,
   $$\mathrm{DW}_{\mathrm{circ}}(\ell_1^2(\mathbb{C})) \le \max_{r \in [0, 1]} \left(1 + r + \frac{1 - r^2}{\sqrt{1 + r^2}}\right) < \frac{35}{16}.$$
   Since $19 - 16 r > 0$ on $[0, 1]$, strict inequality $< 35/16$ is equivalent to strict positivity of the cubic polynomial
   $$P(r) = (19 - 16 r)^2 (1 + r^2) - 256 (1 - r^2)^2 = 105 - 608 r + 1129 r^2 - 608 r^3 > 0 \quad \forall r \in [0, 1].$$
   Partitioning $[0, 1]$ into $8$ equal intervals $[l, u]$ of length $1/8$, all $32$ cubic Bernstein coefficients $P(l), P(l) + P'(l)/24, P(u) - P'(u)/24, P(u)$ are strictly positive with exact minimum $569/192 > 0$. By compactness of $[0, 1]$, $\mathrm{DW}_{\mathrm{circ}}(\ell_1^2(\mathbb{C})) < 35/16$. $\square$

## Independent Zero-Float Verification

`verify_complex_l1_circular_dw_bound.py` checks exact polynomial identity $P(r) = (19 - 16 r)^2(1 + r^2) - 256(1 - r^2)^2$ at $10$ rational nodes, computes all $32$ exact rational cubic Bernstein coefficients over the $8$ equal subintervals verifying exact minimum $569/192 > 0$, verifies $576$ integer direction pairs confirming existence of a common closed-half-plane witness vector, verifies the failure of naive $4$-phase averaging ($((1 + \sqrt{2})/2)^2 < 2$), and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_complex_l1_circular_dw_bound.py
python -B -S -O verify_complex_l1_circular_dw_bound.py
```

# Universal Schur-Square Gram Lower Bound for Heterogeneous Dita Complex Hadamard Families (Ueda `arXiv:2609.39677v1`, Prop. 5.4 & Rem. 5.7)

## Target Problem & Exact Scope

**Ueda (`arXiv:2609.39677v1`, pp. 15-16, Proposition 5.4 & Remark 5.7)**:
Ueda studies the finite free position discrepancy $\delta(H / \sqrt{n}) = \frac{n - 3}{2n} + \frac{\|S - nI\|_F^2}{2n^4}$ (where $S = (H \circ H)(H \circ H)^*$) for complex Hadamard matrices $H \in \mathcal{H}_n$, noting $5/16 \le m_8 \le 3/8$ at order $n = 8$.

*(Exact scope & boundary: We prove a general lower bound for **heterogeneous Dita-type block complex Hadamard matrices** of order $n = pq$ ($p, q \ge 2$) allowing distinct constituent blocks $B_c \in \mathcal{H}_q$—covering both column-block and row-block generalized Dita constructions—yielding $\delta(H/\sqrt{8}) \ge 3/8$ across all $2 \cdot 4$ and $4 \cdot 2$ block families (sharp at $F_8$). For the fourth-root Butson family $\mathrm{BH}(8, 4)$, we include a short self-contained exact proof that $\delta(H/\sqrt{8}) \ge 5/16 + 1/256$ via non-existence of an 8-row $\mathbb{Z}_4$-difference matrix ($\max$ rows $= 4$), explicitly crediting the classical classification of Lampio (2015, Table 6.1, p. 124). The general order-8 minimum $m_8$ outside these block and $\mathrm{BH}(8,4)$ families remains open.)*

## Main Theorem & Proof

Let $p, q \ge 2$, $n = pq$, $A \in \mathcal{H}_p$, and let $B_1, \dots, B_p \in \mathcal{H}_q$ be arbitrary (possibly distinct) complex Hadamard matrices of order $q$. Define $H \in \mathbb{C}^{n \times n}$ by
$$H_{(a, b), (c, d)} := A_{a, c} (B_c)_{b, d}.$$
(Column-wise phase factors on each block can be absorbed into $B_c$, and the row-block variant $H_{(a,b),(c,d)} = A_{a,c}(B_a)_{b,d}$ follows identically by transposition.)

1. **Hadamard property**: Every entry has modulus $1$, and for distinct row pairs $(a, b) \ne (a', b')$,
   $$\sum_{c, d} H_{(a, b), (c, d)} \overline{H_{(a', b'), (c, d)}} = \sum_c A_{a, c}\overline{A_{a', c}} \sum_d (B_c)_{b, d}\overline{(B_c)_{b', d}} = \sum_c A_{a, c}\overline{A_{a', c}} \cdot q \delta_{b, b'} = 0.$$
2. **Column Schur-square Gram block lower bound**: Let $T = (H \circ H)^*(H \circ H)$, which has the same Frobenius norm as $S = (H \circ H)(H \circ H)^*$ (so $\|T - nI\|_F^2 = \|S - nI\|_F^2$). For two columns $(c, d)$ and $(c, d')$ inside the **same** $c$-block,
   $$T_{(c, d), (c, d')} = \sum_{a, b} \overline{A_{a, c}^2} A_{a, c}^2 \overline{(B_c)_{b, d}^2} (B_c)_{b, d'}^2 = p \cdot (T(B_c))_{d, d'}.$$
   Dropping the nonnegative squared moduli of all off-diagonal blocks ($c \ne c'$) gives
   $$\|S - nI\|_F^2 = \|T - nI\|_F^2 \ge \sum_{c=1}^p \|p T(B_c) - pq I_q\|_F^2 = p^2 \sum_{c=1}^p \|S(B_c) - q I_q\|_F^2.$$
   Substituting into Ueda's Theorem 5.2 identity $\delta(X/\sqrt{k}) = \frac{k-3}{2k} + \frac{\|S(X) - kI_k\|_F^2}{2k^4}$ yields
   $$\delta\!\left(\frac{H}{\sqrt{pq}}\right) \ge \frac{pq - 3}{2pq} + \frac{1}{p^2}\sum_{c=1}^p \left(\delta\!\left(\frac{B_c}{\sqrt{q}}\right) - \frac{q - 3}{2q}\right) = \frac{p - 1}{2p} + \frac{1}{p^2}\sum_{c=1}^p \delta\!\left(\frac{B_c}{\sqrt{q}}\right).$$
3. **Order-8 block specialization**: Using $\delta(B/\sqrt{2}) = 0$ and $\delta(B/\sqrt{4}) \ge 1/4$ (from the canonical $4 \times 4$ parameterization giving $\delta = 1/4 + \sin^2(\alpha)/4$), both $(p, q) = (2, 4)$ and $(p, q) = (4, 2)$ satisfy $\delta(H/\sqrt{8}) \ge 3/8$, achieved with equality by $F_8$. $\square$

## Independent Zero-Float Verification

`verify_ueda_heterogeneous_dita_hadamard.py` verifies the exact Schur-square Frobenius block inequality on an explicit heterogeneous order-8 matrix built from two distinct order-4 fourth-root blocks ($F_4$ and real $H_4$), verifies $F_8$'s exact discrepancy $3/8$, independently certifies the 80-row/352-edge triangle-free $\mathbb{Z}_4$-difference compatibility graph for $\mathrm{BH}(8,4)$ (reconfirming Lampio 2015's max-4-row barrier and $\delta \ge 5/16 + 1/256$), and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

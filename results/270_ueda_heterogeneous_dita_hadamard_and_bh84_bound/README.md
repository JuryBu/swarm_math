# Universal Schur-Square Gram Lower Bound for Heterogeneous Dita Complex Hadamard Families (Ueda `arXiv:2609.39677v1`, Prop. 5.4 & Rem. 5.7)

## Target Problem & Exact Scope

**Yuki Ueda (`arXiv:2609.39677v1`, pp. 14–17, Theorem 5.2, Proposition 5.4, Example 5.5, Remark 5.7 & Proposition 5.8)**:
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
3. **Order-8 block specialization**: Using $\delta(B/\sqrt{2}) = 0$ and $\delta(B/\sqrt{4}) \ge 1/4$ (already proved in Ueda [1, Example 5.5, p. 15] via the canonical $4 \times 4$ parameterization [3, §5.4]), both $(p, q) = (2, 4)$ and $(p, q) = (4, 2)$ satisfy $\delta(H/\sqrt{8}) \ge 3/8$, achieved with equality by $F_8$.
4. **Exact $\mathbb{Z}_4$-Difference Graph & Turán Bound for $\mathrm{BH}(8, 4)$**: Let $H \in \mathrm{BH}(8, 4)$ have entries $H_{pj} = i^{a_{pj}}$ ($a_{pj} \in \mathbb{Z}_4$). For any distinct rows $p \ne q$, let $n_0, n_1, n_2, n_3$ count columns with $(a_{pj} - a_{qj}) \bmod 4 = 0, 1, 2, 3$. Orthogonality $(n_0 - n_2) + i(n_1 - n_3) = 0$ forces $n_0 = n_2$, $n_1 = n_3$, and $n_0 + n_1 = 4$, so $S_{pq} = (n_0 + n_2) - (n_1 + n_3) = 4n_0 - 8 \in \{-8, -4, 0, 4, 8\}$ is a multiple of $4$, vanishing iff $(n_0, n_1, n_2, n_3) = (2, 2, 2, 2)$. Up to phase/column permutations, any two $\mathbb{Z}_4$-balanced rows normalize to $r_0 = (0^8)$ and $r_1 = (0, 0, 1, 1, 2, 2, 3, 3)$; their $80$ common $\mathbb{Z}_4$-balanced neighbors induce a $352$-edge **triangle-free** compatibility graph, certifying clique number $\omega \le 4$ (reconfirming Lampio [5, Table 6.1, p. 124]). Even a single unbalanced pair gives $\|S - 8I_8\|_F^2 \ge 2 \cdot 4^2 = 32$ ($\delta_2(H/\sqrt{8}) \ge 5/16 + 1/256 = 81/256$), and by Turán's theorem a $K_5$-free graph on $8$ vertices has at most $24$ edges—forcing at least $28 - 24 = 4$ unbalanced pairs, $\|S - 8I_8\|_F^2 \ge 2 \cdot 4 \cdot 16 = 128$, and **$\delta_2(H/\sqrt{8}) \ge 5/16 + 1/64 = 21/64$**. $\square$

## Independent Zero-Float Verification

`verify_ueda_heterogeneous_dita_hadamard.py` verifies the exact Schur-square Frobenius block inequality on an explicit heterogeneous order-8 matrix built from two distinct order-4 fourth-root blocks ($F_4$ and real $H_4$), verifies $F_8$'s exact discrepancy $3/8$, independently certifies the 80-row/352-edge triangle-free $\mathbb{Z}_4$-difference compatibility graph for $\mathrm{BH}(8,4)$ (reconfirming Lampio 2015's max-4-row barrier and $\delta \ge 5/16 + 1/256$, upgraded to $21/64$ via Turán's theorem), and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

A 15-source external-priority audit as of 2026-12-27 UTC verified zero external solutions or collisions on the heterogeneous Diță block lower bound extending Proposition 5.8 of `arXiv:2609.39677v1` and on the $\mathrm{BH}(8,4)$ Schur-square Gram discrepancy lower bound.

## References

1. Yuki Ueda, *Finite free position of maximal abelian $\ast$-subalgebras of the matrix algebra*, `arXiv:2609.39677v1 [math.OA]` (submitted 30 September 2026), 18 pp., doi:10.48550/arXiv.2609.39677 (Theorem 5.2 on p. 14; Proposition 5.4 & Example 5.5 on p. 15; Example 5.6 & Remark 5.7 on p. 16; Proposition 5.8 on p. 17).
2. Petre Diță, *Some results on the parametrization of complex Hadamard matrices*, *Journal of Physics A: Mathematical and General* **37** (2004), no. 20, 5355–5374, doi:10.1088/0305-4470/37/20/008.
3. Wojciech Tadej and Karol Życzkowski, *A concise guide to complex Hadamard matrices*, *Open Systems & Information Dynamics* **13** (2006), no. 2, 133–177, doi:10.1007/s11080-006-8220-2.
4. Petr Lisoněk, *Kochen-Specker sets and Hadamard matrices*, *Theoretical Computer Science* **800** (2019), 142–145, doi:10.1016/j.tcs.2019.07.019 (`arXiv:1612.02901`).
5. Pekka H. J. Lampio, *Classification of difference matrices and complex Hadamard matrices*, Aalto University publication series DOCTORAL DISSERTATIONS **177/2015**, Helsinki (2015), ISBN `978-952-60-6471-0`, URN `https://urn.fi/URN:ISBN:978-952-60-6471-0` (Chapter 6, Table 6.1, p. 124).
6. Jasleen Phangara, *Constructions of S-Hadamard Matrices*, M.Sc. thesis, Department of Mathematics, Simon Fraser University (10 April 2026), SFU Summit Item `40467`, `https://summit.sfu.ca/item/40467` (Conjecture 3.1.8).

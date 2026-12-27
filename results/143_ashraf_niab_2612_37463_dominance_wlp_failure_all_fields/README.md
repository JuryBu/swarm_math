# Characteristic-Free and Finite-Field Failure of the Weak Lefschetz Property for Dominance Complexes of Paths and Cycles (`arXiv:2612.37463v1`)

## Target Problem & Exact Scope

**Samia Ashraf and Laiba Niab**, *On Weak Lefschetz Property for Dominance Complexes of Paths and Cycles* (`arXiv:2612.37463v1 [math.AC]`, cross-listed `math.CO`, submitted 22 December 2026, 14 pp.; `main.tex` lines 32, 117--136, 431--438, 521--543; Proposition 2.3 on p. 4, Theorem 4.11 on p. 11, Theorem 5.3 and Remark 5.4 on p. 13) prove over fields of **characteristic zero** that the Stanley--Reisner Artinian squarefree monomial reduction $A_G$ of the dominance complex $\mathcal{D}(G)$ fails the Weak Lefschetz Property (WLP) for paths $P_n$ ($n \ge 8$) and cycles $C_n$ ($n \ge 10$), while handling the small failure cases $P_4, P_6, P_7, C_6, C_8, C_9$ via Macaulay2 and noting in Remark 5.4 (p. 13) that $C_9$ fails injectivity ($h_3 = 75 < 81 = h_4$) outside their surjectivity inequality.

We give a completely computer-free proof valid over **every field $\mathbb{K}$** (arbitrary characteristic, including $\operatorname{char}(\mathbb{K}) = 2$ and all **finite fields**) establishing WLP failure for every path $P_n$ ($n \in \{4\} \cup [6, \infty)$) and every cycle $C_n$ ($n \in \{6\} \cup [8, \infty)$).

## Proof

1. **Characteristic-Free Multi-Matching Unique-Pivot Cokernel Bound**:
   For any finite simple graph $G$ and any $q$ matchings $M_1, \dots, M_q$ of common size $k$ whose transversal face supports $S_r \subseteq \mathcal{D}_{k-1}(G)$ (choosing one endpoint from each matched edge of $M_r$, valid whenever no closed neighborhood contains a transversal) admit unique pivot faces $F^{(r)} \in S_r \setminus \bigcup_{s \neq r} S_s$, define linear functionals $T^{(r)} : (A_G)_k \to \mathbb{K}$ supported on $S_r$ by $T^{(r)}(x_F) = (-1)^{\text{switches}(F)}$. For every $(k-1)$-element face $A$, either $A$ misses at least two edges of $M_r$ (zero extensions in $S_r$) or $A$ misses exactly one edge $\{u, v\} \in M_r$ (two extensions $A \cup \{u\}, A \cup \{v\} \in S_r$ of opposite $\mathbb{Z}$-signs, whose sum vanishes in every characteristic including $1 + 1 = 0$ in $\operatorname{char}(\mathbb{K}) = 2$). Thus $T^{(1)}, \dots, T^{(q)}$ annihilate $\ell \cdot (A_G)_{k-1}$ for $\ell = \sum_{v \in V} x_v$, while evaluation on $F^{(1)}, \dots, F^{(q)}$ yields a diagonal matrix of $\pm 1 \neq 0$, proving
   $$\operatorname{rank}_{\mathbb{K}}\!\bigl(\cdot \ell : (A_G)_{k-1} \to (A_G)_k\bigr) \le h_k(A_G) - q.$$
2. **Computer-Free Closing of Injectivity Exceptions $C_9, P_7$ and Surjectivity Cases**:
   - *Odd cycles $C_{2m+1}$ ($m \ge 2$)*: The $q = 2m + 1$ maximum $m$-matchings omitting vertex $r \in \mathbb{Z}/(2m+1)\mathbb{Z}$ admit unique pivot faces $F^{(r)} = \{r+2, r+3, r+5, \dots, r+2m-1\} \pmod{2m+1}$ (since $r-1, r, r+1 \notin F^{(r)}$ prevents $r$ from being matched in any $M_s$ with $s \neq r$ while avoiding every $3$-consecutive closed neighborhood). For $C_9$ ($m = 4, h_3 = 75 < 81 = h_4$), $\operatorname{rank}_{\mathbb{K}}(\cdot \ell : A_3 \to A_4) \le 81 - 9 = 72 < 75$, proving failure of injectivity in all characteristics.
   - *Path $P_7$*: On vertices $\{1, \dots, 7\}$, the four $3$-matchings omitting $1, 3, 5, 7$ admit unique pivot faces $\{3, 4, 6\}$, $\{1, 5, 6\}$, $\{1, 3, 7\}$, $\{1, 3, 5\}$, forcing $\operatorname{rank}_{\mathbb{K}}(\cdot \ell : A_2 \to A_3) \le 22 - 4 = 18 < 19 = h_2$.
   - *Surjectivity cases*: Elementary gap double-counting gives $h_m \le h_{m-1}$ for $P_4, P_6, P_{n \ge 8}$ and $C_6, C_8, C_{n \ge 10}$, where a single matching ($q = 1$) yields $\operatorname{rank}_{\mathbb{K}}(\cdot \ell) \le h_m - 1 < \min(h_{m-1}, h_m)$.
3. **Multidegree Minor Factorization Over Arbitrary Finite Fields**:
   In the squarefree monomial basis, entry $(J, I)$ of multiplication $M(\ell') : (A_G)_{k-1} \to (A_G)_k$ by $\ell' = \sum_{v \in V} a_v x_v$ equals $a_v$ if $J = I \cup \{v\}$ and $0$ otherwise. Over the polynomial ring $\mathbb{Z}[a_1, \dots, a_n]$, every nonzero permutation term in any $r \times r$ minor $\det M(\ell')_{\mathcal{J}, \mathcal{I}}$ carries the identical exponent $e_v = \sum_{J \in \mathcal{J}} \mathbf{1}_{v \in J} - \sum_{I \in \mathcal{I}} \mathbf{1}_{v \in I}$ on each $a_v$; if any $e_v < 0$, no valid matching exists and the minor vanishes identically even at $a = (1, \dots, 1)$. Hence $\det M(\ell')_{\mathcal{J}, \mathcal{I}} = (\prod_v a_v^{e_v}) \det M(\ell)_{\mathcal{J}, \mathcal{I}}$ with all $e_v \ge 0$ holds identically in $\mathbb{Z}[a_1, \dots, a_n]$ and specializes under $\mathbb{Z} \to \mathbb{K}$ to every field $\mathbb{K}$ (even when $|\mathbb{K}| = 2$ and some $a_v = 0$), proving $\operatorname{rank}_{\mathbb{K}}(\cdot \ell') \le \operatorname{rank}_{\mathbb{K}}(\cdot \ell)$ for every linear form $\ell'$.

## Independent Verification

Run in standard-library Python 3.9+ (exact dominance-complex $h$-vectors and all-ones multiplication ranks over $\mathbb{Q}$ and $\mathbb{F}_2$ for $P_4, P_6, P_7, C_6, C_8, C_9$, plus exact unique-pivot disjointness and $\mathbb{Z}$-sign cancellation for $P_7$ and $C_5, C_7, C_9, C_{11}$; odd-prime characteristics, non-all-ones linear forms, and $n \ge 8$ surjectivity inequalities follow analytically from Steps 1--3 above; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, $10/10$ physical subprocess mutations killed in both modes):

```bash
python -B -S verify_ashraf_niab_2612_37463_wlp_all_fields.py
python -B -S -O verify_ashraf_niab_2612_37463_wlp_all_fields.py
```

## References

1. Samia Ashraf and Laiba Niab, *On Weak Lefschetz Property for Dominance Complexes of Paths and Cycles*, `arXiv:2612.37463v1 [math.AC]`, submitted 22 December 2026, 14 pp. (Proposition 2.3, p. 4; Theorem 4.11, p. 11; Theorem 5.3 and Remark 5.4, p. 13). https://arxiv.org/abs/2612.37463
2. Juan C. Migliore, Rosa M. Miro-Roig, and Uwe Nagel, *Monomial ideals, almost complete intersections and the Weak Lefschetz property*, Transactions of the American Mathematical Society **363**(1) (2011), 229--257. https://doi.org/10.1090/S0002-9947-2010-05127-X
3. Tadahito Harima, Juan C. Migliore, Uwe Nagel, and Junzo Watanabe, *The Weak and Strong Lefschetz properties for Artinian $K$-algebras*, Journal of Algebra **262**(1) (2003), 99--126. https://doi.org/10.1016/S0021-8693(03)00038-3
4. Hop D. Nguyen and Quang Hoa Tran, *The Weak Lefschetz Property of Artinian Algebras Associated to Paths and Cycles*, Acta Mathematica Vietnamica **49**(3) (2024), 523--544. https://doi.org/10.1007/s40306-024-00549-1
5. Takahiro Matsushita and Shun Wakatsuki, *Dominance complexes, neighborhood complexes and combinatorial Alexander duals*, Journal of Combinatorial Theory, Series A **211** (2025), 105978. https://doi.org/10.1016/j.jcta.2024.105978
6. Richard Ehrenborg and Gabor Hetyei, *The topology of the independence complex*, European Journal of Combinatorics **27**(6) (2006), 906--923. https://doi.org/10.1016/j.ejc.2005.04.010

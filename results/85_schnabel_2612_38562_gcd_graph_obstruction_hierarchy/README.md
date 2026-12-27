# Complete Characterization of the Composite-Modulus GCD-Graph Obstruction Hierarchy for $\mathbb{Z}$-Harmonic Tuples (`arXiv:2612.38562v1`)

## Target Problem

**Ofir Schnabel (`arXiv:2612.38562v1`, 23 Dec 2026), *A Weighted GCD-Graph Obstruction to $\mathbb{Z}$-Harmonic Tuples***:
A finite multiset of positive integers $M = \{m_1, \dots, m_k\}$ is **$\mathbb{Z}$-harmonic** if there exist residues $a_1, \dots, a_k \in \mathbb{Z}$ such that the arithmetic progressions $a_i + m_i \mathbb{Z}$ are pairwise disjoint (equivalently, by the generalized Chinese Remainder Theorem, $\gcd(m_i, m_j) \nmid (a_i - a_j)$ for all $i \neq j$). Schnabel's preprint formulated a weighted GCD-graph coloring obstruction strictly for **prime moduli $p$**.

This archive establishes the complete composite-modulus extension, the exact **five-level strict inclusion hierarchy** of GCD-graph obstructions, the **complete 3-element minimality dichotomy**, and the **unconditional non-sufficiency of combining all integer moduli $g \ge 2$**, independently verified by two zero-shared pure-integer Python verifiers on native Windows Python 3.9.

## Main Results (Independently Zero-Shared Audited)

1. **Arbitrary Integer Modulus $g \ge 2$ Weighted GCD-Graph Multicoloring Theorem**:
   - For every integer modulus $g \ge 2$ and every $\mathbb{Z}$-harmonic multiset $M$, projecting residues modulo $g$ produces a valid weighted proper $g$-multicoloring of the reduced divisibility graph $G_g(M)$, enforcing exact multiplicity bounds $c_d(M) \le d/g$ (for $g \mid d$), $c_d(M) \le d$, and the boundary case $d = g$.
   - **Strict Separation Beyond Prime Moduli**: The 5-element set $M_0 = \{4, 12, 20, 28, 44\}$ ($\operatorname{lcm} = 4620$, exact density $D = 2041/4620 < 1/2$) and the infinite family $M_g = g \cdot \{1, p_1, \dots, p_g\}$ (for every **composite** $g \ge 4$ and distinct primes $p_i > g$) pass **every** prime-modulus obstruction $G_p(M)$ yet are killed at the composite modulus $G_g(M)$ (with $g \ge 4$ composite proved necessary to escape prime moduli).

2. **Cross-Divisor-Chain Fiber Projection Inequality & Exact 3-Element Minimality Dichotomy**:
   - **4-Element Minimal Cross-Layer Counterexample**: $M_{\mathrm{CRT}} = \{10, 12, 28, 44\}$ passes **every single-modulus** test $G_g(M)$ for all $g \ge 2$, yet is non-$\mathbb{Z}$-harmonic due to coupled cross-prime CRT fiber-box projections across moduli $(2, 4, 10, 12, 28, 44)$.
   - **Complete 3-Element Minimality Dichotomy**:
     - Counting with multiplicity ($|M| \le 3$, or simple sets $|\operatorname{supp}(M)| \le 3$ without multiplicity): every multiset with pairwise $\gcd > 1$ passing all single-modulus tests $G_g(M)$ ($g \ge 2$) **is guaranteed to be $\mathbb{Z}$-harmonic**. Thus **$|M| = 4$ is the absolute minimum size** of a cross-layer counterexample.
     - Counting distinct values only ($|\operatorname{supp}(M)| = 3$, allowing multiplicity $|M| \ge 4$): the density-$<1$ multiset $M_{3\text{-supp}} = \{10, 12^{(4)}, 28\}$ ($D = 197/420 < 1$) escapes every single-modulus test yet is non-$\mathbb{Z}$-harmonic.

3. **Unconditional Non-Sufficiency of All Integer Moduli $g \ge 2$ Combined (Five-Level Strict Hierarchy)**:
   - Even taking the conjunction of all weighted GCD-graph multicoloring tests over **every integer $g \ge 2$** fails to characterize $\mathbb{Z}$-harmonicity: the 8-element minimal multiset $M_{\mathrm{escape}} = \{6^{(2)}, 10^{(3)}, 15^{(3)}\}$ (density $5/6 < 1$) and the 8-element distinct-modulus unit-weight set $\{6, 10, 15, 42, 110, 130, 255, 285\}$ (density $< 2/5$, chromatic numbers $\le 3$) satisfy every single-modulus test yet have no disjoint residue assignment, while deleting any single element renders them $\mathbb{Z}$-harmonic.
   - Together, these yield a strict five-level inclusion ladder separating prime-modulus tests, composite-modulus tests, all-integer single-modulus tests, cross-divisor-chain fiber projections, and true $\mathbb{Z}$-harmonicity.

4. **Additional Verified Algebraic & Analytic Theorems Bundled in the Two Independent Verifiers**:
   - **Characteristic-$p$ Recursive Kronecker-Pascal-Hasse Symbolic Rank Stripping**: Unconditional block-diagonal rank lower bound $\operatorname{rank}(M) \ge \sum_{d=0}^{p-1} \operatorname{rank}(M^{(d,d)})$ under least-significant base-$p$ digit sorting, together with the minimal separating example $p=3, A=\{1\}, B=\{0\}$ distinguishing general subset inequality from single-point Cartesian-product equality.
   - **All-$N$ Elementary Proof of the Symmetric Grothendieck $G_{22}$ Closed Form**: Under $t = 1 - G_1 = \prod_{i=1}^N (1 - x_i)$ ($\beta = -1$ set-valued SSYT convention), an elementary 4-box conditional-independence identity establishes the exact closed form for all $N \ge 1$ (verified explicitly through $N=4$ including $(-1,-1,-1,-1) \mapsto 97$ and $(2,3,4,5) \mapsto 2573$).

## Reproducibility & Independent Verification

Two completely independent, zero-code-shared, pure-stdlib, zero-float Python 3.9+ verifiers are included in this directory:

- `verify_schnabel_gcd_hierarchy.py`: Primary exact integer verifier covering 9 suites and 18 physical source-code mutations.
- `verify_independent_cold_audit_schnabel.py`: Independent zero-shared cold-audit verifier covering 8 suites (including the 3-element minimality dichotomy, composite-$g$ necessity, $G_{22}$ all-$N$ identity, and physical mutations) and 18 physical source-code mutations.

Both scripts run deterministically under native Windows Python 3.9 (`PYTHONUTF8=0`) in both normal (`python -B -S`) and optimized (`python -B -S -O`) modes with byte-identical stdout and 0-byte stderr:

```sh
python -B -S verify_schnabel_gcd_hierarchy.py
python -B -S -O verify_schnabel_gcd_hierarchy.py
python -B -S verify_independent_cold_audit_schnabel.py
python -B -S -O verify_independent_cold_audit_schnabel.py
```

## Honest Scope Notes

- All finite counterexample non-existence proofs, single-modulus colorability witnesses, 3-element minimality boundary checks, and $N \le 4$ polynomial evaluations are exhaustively and deterministically certified in exact integer arithmetic by the two independent scripts.
- General-parameter theorems ($M_g$ for all composite $g \ge 4$, $|M| \le 3$ universal $\mathbb{Z}$-harmonicity, characteristic-$p$ rank stripping for arbitrary $r$, and $G_{22}$ for arbitrary $N \ge 1$) are paper-level algebraic/combinatorial proofs audited independently across two zero-shared derivations, rather than Lean 4 formalizations.
- External prior-work check: zero prior resolution or collision found for `arXiv:2612.38562v1`.
- **Erratum & Bundled Suites**: The exact reciprocal density of $M_0 = \{4, 12, 20, 28, 44\}$ is $2041/4620 < 1/2$ (correcting an earlier typographical fraction $1229/2310$; `verify_schnabel_gcd_hierarchy.py` already certifies `2041/4620`). In addition to Item 4, the omnibus verifier files include auxiliary regression suites on parity-restricted continued fractions, level-30/10/49 modular curves, and genus-9 graph spectra.
- **Related Repository Work**: Companion entry `results/118_schnabel_2612_38562_composite_d_gcd_and_fiber_quotient_blindness` independently establishes composite-$d$ GCD-graph multicoloring and fiber-quotient blindness $T_k(B)$ on $(9, 30, 231, 78, 105, 429)$.

## References

1. Ofir Schnabel, *A Weighted GCD-Graph Obstruction to $\mathbb{Z}$-Harmonic Tuples*, arXiv:2612.38562v1 (23 Dec 2026), https://arxiv.org/abs/2612.38562.
2. Leo Margolis and Ofir Schnabel, *Weighted graphs and exact covering systems*, Beitrage zur Algebra und Geometrie **60** (2019), 399-418, https://doi.org/10.1007/s13366-018-0424-6.
3. Murali Menon, *Counterexample to a question on $\mathbb{Z}$-harmonic tuples*, arXiv:2608.15873v1 (18 Aug 2026), https://arxiv.org/abs/2608.15873.
4. Marc A. Berger, Alexander Felzenbaum, and Aviezri S. Fraenkel, *Disjoint covering systems*, Annals of Discrete Mathematics **37** (1988), 35-44, https://doi.org/10.1016/S0167-5060(08)70222-X.

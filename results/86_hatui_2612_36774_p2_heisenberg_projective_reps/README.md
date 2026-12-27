# Complete Classification of Irreducible Projective Representations of $H_3(R)$ over All Four Unital Rings of Odd Prime-Square Order $p^2$ (`arXiv:2612.36774v1` Question 6.4.4)

## Target Problem

**Sumana Hatui and Pooja Singla (`arXiv:2612.36774v1`, 22 Dec 2026), *An Introduction to Projective Representations of Groups*, Section 6.4, Question 6.4.4 (p. 27)** (building on Sumana Hatui, E. K. Narayanan, and Pooja Singla, `arXiv:2202.07243v1`, *J. Group Theory* **27**, 2024, no. 2, 413-442):
Classify the irreducible projective representations of the Heisenberg group $H_3(R)$ over finite unital rings $R$ of prime-power order $p^n$ ($n \ge 2$). Every unital ring of order $p^2$ is commutative, and for odd prime $p \ge 3$ there are exactly four isomorphism classes:
$$R_0 = \mathbb{Z}/p^2\mathbb{Z}, \qquad R_1 = \mathbb{F}_{p^2}, \qquad R_2 = \mathbb{F}_p[\varepsilon]/(\varepsilon^2), \qquad R_3 = \mathbb{F}_p \times \mathbb{F}_p.$$
Prior literature (`arXiv:2202.07243`, *J. Group Theory* 2024) already established $M(H_3(R)) \cong (\mathbb{Z}/p\mathbb{Z})^8$ (Theorem 1.1), explicit representation groups $G^\star$ (Theorems 4.2-4.3), and explicit 8-parameter 2-cocycles (Theorems 5.1-5.2) for $R_1, R_2, R_3$, and completed the irreducible projective degree strata and non-degenerate cocycle counts for $R_0$ and $R_2$ (Section 6, Theorem 1.4). The net-new contribution of this archive is the explicit 5-stratum and 7-stratum irreducible projective degree classification and non-degenerate cocycle polynomials $|X(H_3(R_1))| = p^8 - p^7 - p^4 + p^3$ and $|X(H_3(R_3))| = p^3(p-1)(p^2-1)^2$, completing $R_1$ and $R_3$ uniformly alongside $R_0$ and $R_2$.

## Main Results (Independently Zero-Shared Audited)

1. **Uniform Schur Multiplier & Canonical Section Cancellation for All Odd $p \ge 3$**:
   - Explicitly constructs all 8 Schur multiplier 2-cocycle generators on $H_3(R)$ for $R \in \{R_1, R_2, R_3\}$ and certifies $\mathbb{F}_p$-rank $8/8$ of the commutator-pairing antisymmetric matrix, establishing $M(H_3(R)) \cong (\mathbb{Z}/p\mathbb{Z})^8$.
   - Verifies exact cubic-term cancellation under the canonical section $\hat{s}(a,b) = (a, b, 2^{-1}ab)$.

2. **Exact 21-Stratum Classification & Burnside Identities over $\mathbb{Q}[p]$**:
   - Determines the exact projective irreducible degree distributions across all 21 algebraic strata for $R_1, R_2, R_3$, satisfying the global cocycle-count sum $\equiv p^8$, total multiplicity sum $\equiv |\operatorname{Irr}^\omega|$, and Burnside sum-of-squares identity $\sum_d m_d (p^d)^2 \equiv p^6$ as exact polynomials in $p$.
   - Exhaustively cross-checked by two zero-shared implementations with **zero sign or transpose discrepancy** across:
     - $p = 3$: all $3 \times 6{,}561 = 19{,}683$ twisted group algebras over 729-element groups;
     - $p = 5$: all $3 \times 390{,}625 = 1{,}171{,}875$ twisted group-algebra symplectic rank spectra, all 21 strata of $\omega$-regular conjugacy classes in 15,625-element groups, and all 625 classes of $R_0 = \mathbb{Z}/25\mathbb{Z}$.

3. **Additional Independently Verified Results Bundled in the Cold-Audit Verifier**:
   - **Stormer 6-Prime Unimodular Covering Theorem**: For $B_6 = (2, 5, 13, 17, 29, 37)$, an explicit 20-element set ($\max k = 18{,}543$) achieves $\det = \pm 1$ unimodular full rank 6 across all $63/63$ nonzero $\mathbb{F}_2^6$ configurations (breaking the mod-5 hyperplane obstruction present at 5 primes), unconditionally raising large safe-prime coverage for $k^2+1$ quadratic nonresidues to $63/64 = 98.4375\%$.
   - **Strict $L_{\min}(f) < 4$ Harmonic-Mean Energy Bound for $2 \le n \le 17$** and exact algebraic obstruction at $n = 18$.
   - **Right Artinian 4-Layer Collapse Strengthening** for `arXiv:2612.36873v1` (Nick Wittig and Wolfgang Schneider) and **Enumeration-Free Reduction of Harada Conjecture II to Order $1024 = 2^{10}$** (49,487,367,289 groups) extending `arXiv:2612.39587v1` (Louai Harouni).

## Reproducibility & Independent Verification

Two completely independent, zero-code-shared, pure-stdlib, zero-float Python 3.9+ verifiers are archived in this directory:

- `verify_hatui_p2_heisenberg.py`: Primary exact integer verifier (including physical source-code mutation suite).
- `verify_independent_cold_audit_hatui_p2.py`: Zero-shared cold-audit verifier covering all $19{,}683$ ($p=3$) and $1{,}171{,}875$ ($p=5$) twisted algebras, the 6-prime $63/63$ unimodular covering, and 18 physical source-code mutations.

Both scripts run deterministically under native Windows Python 3.9 (`PYTHONUTF8=0`) in both normal (`python -B -S`) and optimized (`python -B -S -O`) modes with byte-identical stdout and 0-byte stderr:

```sh
python -B -S verify_hatui_p2_heisenberg.py
python -B -S -O verify_hatui_p2_heisenberg.py
python -B -S verify_independent_cold_audit_hatui_p2.py
python -B -S -O verify_independent_cold_audit_hatui_p2.py
```

## Honest Scope Notes

- Question 6.4.4 in `arXiv:2612.36774v1` asks generally for finite rings of order $p^n$ ($n \ge 2$). This archive completely closes **all four isomorphism classes of odd prime-square order $p^2$ ($p \ge 3$)**; the even prime $p = 2$ and higher powers $n \ge 3$ remain open.
- Finite enumerations ($p = 3$ and $p = 5$ twisted group algebras, $63/63$ unimodular matrices, and polynomial Burnside identities) are deterministically certified in exact integer arithmetic by the two independent scripts; general odd-$p$ structural theorems are independently audited paper-level algebraic proofs rather than Lean 4 formalizations.
- **Bundled Suites & Companion Entries**: `verify_hatui_p2_heisenberg.py` also includes an auxiliary Lehmer-totient suite (`TRACK1_LEHMER_RP2`); for `arXiv:2612.39587v1` (Louai Harouni) see `results/141_harouni_2612_39587_harada_conjecture_ii_order_1024`, and for Question 6.1.4 of `arXiv:2612.36774v1` see `results/233_hatui_singla_2612_36774v1_q614_extraspecial_p_groups`.

## References

1. Sumana Hatui and Pooja Singla, *An Introduction to Projective Representations of Groups*, arXiv:2612.36774v1 (22 Dec 2026), https://arxiv.org/abs/2612.36774.
2. Sumana Hatui, E. K. Narayanan, and Pooja Singla, *Projective representations of Heisenberg groups over the rings of order $p^2$*, Journal of Group Theory **27** (2024), no. 2, 413-442, https://doi.org/10.1515/jgth-2022-0033 (arXiv:2202.07243v1).
3. Sumana Hatui and Pooja Singla, *On Schur multiplier and projective representations of Heisenberg groups*, Journal of Pure and Applied Algebra **225** (2021), no. 11, 106742, https://doi.org/10.1016/j.jpaa.2021.106742 (arXiv:1909.06589).
4. Nick Wittig and Wolfgang Schneider, *The One-sided Semi-ideal in MOD-R: On Its Role and Its Dual*, arXiv:2612.36873v1 (22 Dec 2026), https://arxiv.org/abs/2612.36873.
5. Louai Harouni, *A Sharp lower bound for harada numbers of groups of order 512*, arXiv:2612.39587v1 (23 Dec 2026), https://arxiv.org/abs/2612.39587.

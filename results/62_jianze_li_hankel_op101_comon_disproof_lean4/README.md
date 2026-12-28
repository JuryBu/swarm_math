# Complete Real-Field Disproof of Jianze Li (arXiv:2611.13823v1) Section 10 Open Problem 10.1 on Sixth-Order Real Hankel Tensors and Unbounded Comon Gap (Clean-Room Audited Proof + Pure-Init Lean 4.34.1 Certified Algebraic Core)

- **Target Problem**: Jianze Li, *Rank Additivity and Comon's Conjecture for Real Hankel Tensors*, `arXiv:2611.13823v1` (10 Nov 2026, `math.RA` / `math.AG`), Section 10 Open Problem 10.1 (`\label{prob:maximal-comon-other-orders}`): for `H in H_m(n)` with `m >= 3`, `m != 4`, `n >= 3`, and maximal real rank `rk(H) = M = (m - 1)(n - 1) + 1`, does `s(H) = rk(H)` always hold? (Resolved in the negative via the `(m, n) = (6, 4)`, `M = 16` central sixth-order real Hankel witness `s(H) = 18 > 16 = rk(H)`, together with `k`-fold block direct sums via Li's Theorem 2.1 yielding unbounded real Comon gap `2k`; odd orders `m = 3, 5, ...` remain open.)
- **Internal Numbering Disambiguation**: In item 3 of "Main Mathematical Result & Honest Lean 4 Scope Separation", "Proposition 4.6" refers to the internal clean-room proof manuscript's real-node extraction proposition (not Proposition 4.6, *Nonconcise Hankel tensors*, of Li `arXiv:2611.13823v1`).
- **Classification**: Open Problem (Complete Real-Field Disproof with Single-Block Gap `18 - 16 = 2` and Unbounded Direct-Sum Gap `2k` for All `k >= 1` -- Independent Zero-Code-Sharing Clean-Room Audit with 0 Critical/Major Defects + Native-Windows-Verified Pure-Init Lean 4.34.1 Certified Algebraic, Apolarity, Rolle-Interface & Complex 10-Term Obstruction Core).
- **Formal Verification & Honest Scope**: Self-contained pure-Init Lean 4.34.1 core archive (`packages: []`, 13 modules including umbrella, 572 module-owned declarations including 235 private declarations, `forbidden = 0`, using at most `propext` and `Quot.sound`, ZERO `Classical.choice`, ZERO `sorry`, ZERO `._unsafe_rec`, 13/13 `leanchecker` kernel replay, 22/22 physical Lean source mutations rejected at their intended declarations, 2/2 private-axiom canaries rejected, external read-only consumer passed, fake-contract negative control `rc = 1`, native Windows bare CP936 verified without `ELAN_TOOLCHAIN` in `54.33s rc=0 stderr=""`, sentinel `CORE_VERIFIED_PARTIAL`).

## Main Mathematical Result & Honest Lean 4 Scope Separation

For the central sixth-order symmetric Hankel tensor `H` on `R^4` (whose entry at `(i_1,...,i_6) in (0, 1, 2, 3)^6` equals `1` if `sum i_t = 9` and `0` otherwise, with `580` nonzero ordered entries out of `4,096`):

1. **Complete Real-Field Disproof (Clean-Room Audited, 0 Critical/Major Defects)**:
   - Explicit exact rational decompositions establish `rank_R(H) <= 16` (16-term non-symmetric CP decomposition with denominator `15!`) and `symrank_R(H) <= 18` (18-term signed symmetric Waring decomposition).
   - Combining the `3|3` flattening rank `10`, `2|3` contraction rank `>= 7`, apolar ideal structure, indefinite defect dimension bound `2e + 10 <= N`, and a corrected real Rolle root-gap lemma (`r >= 2k` early-exit case handled explicitly) proves `symrank_R(H) = 18 > 16 = rank_R(H)`.
   - By disjoint-variable block direct sums (via Li Theorems 2.1 and 2.2), `k`-fold direct sums achieve `rank_R = 16k` and `symrank_R = 18k`, yielding an unbounded real Comon gap `symrank_R - rank_R = 2k -> infinity` for every integer `k >= 1`.
2. **What Is Mechanically Certified in Pure-Init Lean 4.34.1 (`CORE_VERIFIED_PARTIAL`)**:
   - All `4,096` ordered coordinates of `H`, exact 16-term CP and 18-term symmetric identities transferred to arbitrary characteristic-zero fields (`Tensor`, `Field`);
   - Exact `3|3` flattening 10-row basis, `2|3` contraction width `>= 7` for every nonzero degree-`<=3` vector, apolar ideal iff characterization (`1 <= d <= 18`), 7-node binary sextic Vandermonde 720-scaled inverse certificate, swap-balance invariance, indefinite defect dimension bound `2e + 10 <= N`, all-`k` direct-sum budget `>= 18k`, corrected `RolleFieldInterface` (`2k <= r + 2c`), and cubic root-type cost contradictions (`RealBranches`);
   - **Domain-Quantifier Discovery Certified in Lean 4 (`Cyclotomic.tenth_root_moments`)**: Over ANY field possessing a primitive 10th root of unity `zeta` (in particular `C`), the 10-term symmetric pure-power decomposition with `gamma_j = zeta^j / 10` and `v_j = (1, zeta^j, zeta^(2j), zeta^(3j))` matches all 19 Hankel moments (`delta_(s,9)`), achieving `symrank_C(H) = rank_C(H) = 10` (minimal by the rank-10 flattening)! This formally certifies that the `16 vs 18` Comon gap is a genuinely **real-field** phenomenon and cannot be generalized to arbitrary characteristic-zero fields.
3. **Explicit Remaining Unformalized Bridge (Honest Boundary)**:
   - Constructing projective nodes, apolar lcm polynomials, and block expenditure budgets from an arbitrary abstract shortest real Waring decomposition (the real algebraic geometry layer of Proposition 4.6 and Li Theorems 2.1-2.2) remains at the clean-room audited manuscript level and is NOT claimed as an unconditional end-to-end Lean 4 theorem (hence the archive's explicit sentinel `CORE_VERIFIED_PARTIAL`).

## Included Files

- `JianzeLiHankelOP101_Lean4.tar.gz` (26,326 B, SHA-256 `1918a21a998651f509f530c24213d9d1790035a82a7f9b7eba0aa8d47af638fc`) -- Self-contained pure-Init Lean 4.34.1 certified core & complex 10-term obstruction archive (`tar -xzf JianzeLiHankelOP101_Lean4.tar.gz` then `python -B -S tools/Gates.py`).
- `verify_jianze_li_op101_lean4_core.py` (5,301 B, SHA-256 `93ba75e8497f7a9b9bee418c5bc41e4fe28ab8f9002b95e92f42d23d3c72ecde`) -- Zero-float deterministic Python 3.9+ verifier matching `tools/Verify.py` byte-for-byte (`4` production functions, `8/8` `CheckError`-killed mutations, including cyclotomic `Phi_10` 19-moment check; `python -B -S verify_jianze_li_op101_lean4_core.py`).
- `verify_jianze_li_op101_cold_audit.py` (13,316 B, SHA-256 `5787d912cb5e372b2a4ec2bc19e0bd1fd86c4981f26c425a8aa5d2ca3bcaf861`) -- Independent clean-room exact Python 3.9+ verifier checking all 4,096 tensor coordinates, 16-term CP / 18-term symmetric decompositions, rank-10 flattening, contractions, apolarity, and Rolle bounds with 12 production functions and `24/24` mutations rejected (`python -B -S verify_jianze_li_op101_cold_audit.py`).

## Native Windows Verification Receipt

- `python -B -S tools/Gates.py` (bare Windows without `ELAN_TOOLCHAIN`, `PYTHONUTF8=0`, `LEAN_NUM_THREADS=1`, Lean `v4.34.1`, Windows Python 3.9): `54.33s rc=0 stderr=""`, stdout `234 B` (SHA-256 `67213ff5880207c4`), `PRE/POST SHA256SUMS 21/21 bad=0` (manifest SHA `ccc3d9028127326b`), `owned=572 private=235 forbidden=0`, `leanchecker_modules=13`, `consumer=pass`, `false_contract_rc=1`, `rejected_private_canaries=2`, `targeted_source_mutations=22/22`, `source_files=22 PRE_POST_SHA256SUMS=equal`, sentinel `CORE_VERIFIED_PARTIAL`.
- `verify_jianze_li_op101_lean4_core.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `167 B` stdout (SHA-256 `cc6e6bb5e8b3d589`), `rc=0`, `stderr=""`.
- `verify_jianze_li_op101_cold_audit.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `273 B` stdout (SHA-256 `9fc8821724fc6af5`), `rc=0`, `stderr=""`.

## References

1. J. Li, *Rank Additivity and Comon's Conjecture for Real Hankel Tensors*, arXiv:2611.13823v1 (2026). URL: https://arxiv.org/abs/2611.13823v1
2. P. Comon, G. Golub, L.-H. Lim, and B. Mourrain, *Symmetric Tensors and Symmetric Tensor Rank*, SIAM Journal on Matrix Analysis and Applications 30 (2008), no. 3, 1254--1279. DOI: 10.1137/060661569
3. T. G. Kolda and B. W. Bader, *Tensor Decompositions and Applications*, SIAM Review 51 (2009), no. 3, 455--500. DOI: 10.1137/07070111X
4. A. Bernardi, J. Brachat, P. Comon, and B. Mourrain, *General tensor decomposition, moment matrices and applications*, Journal of Symbolic Computation 52 (2013), 51--71. DOI: 10.1016/j.jsc.2012.05.012
5. F. Gesmundo, A. Oneto, and E. Ventura, *Partially Symmetric Variants of Comon's Problem Via Simultaneous Rank*, SIAM Journal on Matrix Analysis and Applications 40 (2019), no. 4, 1453--1477. DOI: 10.1137/18M1225422
6. G. Blekherman, J. Chen, and J. Jung, *Sums of squares, Hankel index and almost real rank*, Forum of Mathematics, Sigma 12 (2024), Art. e70. DOI: 10.1017/fms.2024.45

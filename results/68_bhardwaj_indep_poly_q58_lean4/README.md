# Bhardwaj et al. (arXiv:2607.08480v1) Question 5.8, Remark 4.4 & Remark 5.12 - Complete Pure-Init Lean 4.34.1 Resolution

## Target Open Problems
- **Source**: Om Prakash Bhardwaj, Trung Chau, Sayeed Ikram, Gargi Lather, Vasudeva Nanjangud, and Chitra Venugopal, *Multiplicity of negative one of independence polynomials of graphs*, `arXiv:2607.08480v1`.
- **Targets**:
  1. **Question 5.8**: Does every connected finite simple graph $G$ on $n \ge 2$ vertices satisfy $\operatorname{mult}_{-1}(P_G) \le \lceil n/2 \rceil - 1$?
  2. **Remark 4.4**: When $\operatorname{mult}_{-1}(P_G) = \alpha(G) - 3$, is the quadratic coefficient $b$ of the cubic cofactor $P_G(x)/(1+x)^m = 1 + a x + b x^2 + c x^3$ always positive, and does positivity of $b$ guarantee unimodality of $P_G(x)$?
  3. **Remark 5.12**: Exact coordinate formula for diagonal equality points in Proposition 5.11.

## Related Prior & Concurrent Work
- **Prior qualitative refutation of Question 5.8**: `the-omega-institute/trureturing#34431` (merged `2026-11-26T08:45:08Z`) and `lean4human/L4H-20261210-070958-1592-bhardwaj-connected-graph-root-multiplicity-bound` (PR #3, `2026-12-11T06:05:08Z`) formalized a 12-vertex, 12-edge $K_3$-corona counterexample ($\alpha = 9, m = 6 > 5$) in `Mathlib` Lean 4.
- **Prior qualitative refutation of Remark 4.4 ($b \le 0$ and non-unimodality)**: `FlareZ123/sniper#4196` (`2026-12-08T00:59:38Z`), `lean4human/L4H-20261211-055740-7F4B-CubicIndependenceQuotientHasPositiveQuadraticCoefficient` (PR #2, `2026-12-19T02:23:42Z`), and Zixuan He (`WRS-P012048-v1`, `2026-12-22T00:25:02Z`) constructed clique-join counterexamples $K_{(r-1)^4} \vee 4 K_r$.
- **Distinct net-new contributions of this directory**: (1) the exact diagonal coordinate correction for Remark 5.12 ($((k^2-4k+3)/8, (k^2-4k+11)/8)$ realized by $P_4$ at $k=5$), (2) two-way decoupling of $b$ and unimodality (including $b = -430$ unimodal at $(m,r) = (2,6)$), exact `iff` non-unimodality cutoffs $r \ge 4, 8, 9, 16, 21, 40$ for $m = 1..6$, and unconditional unimodality for all $m \ge 7, r \ge 2$ in the lifted equal-clique family, (3) formalized $\sup(m/n) = 1$ via $T_{s,k}$ and the smaller-independence-number ($\alpha = 8$) 13-edge diamond witness $H_{12}$, all in zero-`Mathlib` pure-`Init` Lean 4.34.1.

## Complete Resolution Summary
All three targets are settled unconditionally in a self-contained, zero-custom-axiom pure-`Init` Lean 4.34.1 formalization (ZERO `Mathlib`, ZERO `sorry`, ZERO `native_decide`, ZERO `._unsafe_rec`):

1. **Question 5.8 - Complete Disproof & Exact Supremum `1`**:
   - **Minimal 12-Vertex Connected Counterexample (`H12_connected`, `H12_fac`, `H12_refutes`)**: Explicit 12-vertex, 13-edge connected graph $H_{12}$ with $\alpha(H_{12}) = 8$, exact quotient $[1, 6, 2]$ nonzero at $-1$ ($-3$), and $\operatorname{mult}_{-1}(P_{H_{12}}) = 6 > 5 = \lceil 12/2 \rceil - 1$.
   - **Unbounded Linear Excess Family (`Hfact`, `H_order`, `H_alpha`, `H_excess`, `d_connected`)**: For every $r \ge 1$, connected graph $H^{(r)}$ has $n = 5r + 4$, $m = 3r + 1$, $\alpha = 5r$, giving excess $m - (\lceil n/2 \rceil - 1) = \lfloor r/2 \rfloor \to \infty$.
   - **Exact Ratio Supremum `1` (`global_upper`, `T_connected`, `T_order`, `witnessD`, `near_one`, `supremum_integer`)**: Universal upper bound $m \le n - 1$ for every connected graph on $n \ge 2$ vertices, paired with explicit connected twin-clique family $T_{s,k}$ ($s,k \ge 2$) achieving $m/n \to 1$ (explicit integer witness $s = 4D+4, k = s^2$ for every $D \ge 1$, establishing $\sup m/n = 1$ without claiming attainment).
2. **Remark 4.4 - Complete Two-Way Refutation & Complete Exact Unimodality Thresholds**:
   - **Three Concrete Connected Counterexamples (`G72_poly`, `G97_poly`, `G113_poly`, `G72_data`, `G97_data`, `G113_data`)**:
     - $G_{72}$ ($[1, 72, 48, 64]$, $m = 0, b = 48 > 0$, **non-unimodal**): disproves "$b > 0 \implies P_G$ unimodal".
     - $G_{97}$ ($[1, 97, 96, 256, 256]$, $m = 1, b = 0$, non-unimodal) and $G_{113}$ ($[1, 113, 107, 295, 300]$, $m = 1, b = -5 < 0$, non-unimodal): disproves "$b > 0$". Exhaustive check over all `245` sorted four-tuples of family order $\le 113$ certifies $(3,4,5,5)$ as the unique negative-coefficient tuple in that family (`size245`, `unequalMinimal`).
   - **Unbounded Negative $b$ & Complete Exact Unimodality Classification (`Realized`, `realizedCoeffs`, `b_tends_negative`, `neg_unimodal`, `cutoff1`-`cutoff6`, `newton_m_i`, `P_unimodal`, `alwaysGraphUnimodal`)**:
     - Iteratively lifted equal-clique family realizes $b = -r^4 + 4r^3 + 2(m-1) \to -\infty$ for every fixed $m \ge 1$; $(m,r) = (2,6)$ gives $b = -430$ with unimodal $[1, 651, 869, 1086, 2164, 1297]$.
     - Exact `iff` non-unimodality cutoffs for $m = 1..6$ ($r \ge 2$): $r \ge 4, 8, 9, 16, 21, 40$, proved for all offsets $t \ge 0$ via 49 degree-4 signed Newton forward-difference certificates (`49 x 5` matrix, not finite sampling).
     - Complete positive regime: for **every $m \ge 7$ and every $r \ge 2$**, the realized connected graph independence polynomial is unconditionally unimodal (`P_unimodal`, `alwaysGraphUnimodal`).
3. **Remark 5.12 - Exact Diagonal Coordinate Correction (`coord_eq`, `coord_odd`, `coord5`, `P4_pair`, `P4_connected`)**:
   - Under Proposition 5.11 equality ($8n = k^2 + 7$, $2a = 2n - 1 - k$), the exact coordinates are $((k^2 - 4k + 3)/8,\ (k^2 - 4k + 11)/8)$ (correcting the printed denominator $2$ and second numerator $+5$); for $k = 5$ this yields $(1, 2)$, explicitly realized by the connected 4-vertex path $P_4$.

## Formal Verification Summary
- **Toolchain**: Pinned `leanprover/lean4:v4.34.1`, `packages: []` (pure `Init` only; zero `Mathlib`, zero external dependencies).
- **Modules & Kernel Audit**: `25` pure-`Init` math modules (`360` source theorems), full cold `lake build` + `lake env leanchecker` replay (`25/25`), `PRE/POST SHA256SUMS.txt` (`35/35 bad=0`, manifest SHA-256 `612046d987b2ee5f`), `OwnerScan binary_owners=1493 custom=0 standard_choice=84 forbidden=0` (all 1,493 binary owners strictly inside Lean 4's three standard core axioms `propext`, `Quot.sound`, `Classical.choice`; 1,409 including all seven Newton rows, six cutoffs, and all-$m \ge 7$ polynomial unimodality use at most `propext, Quot.sound`; zero `._unsafe_rec`), `2/2` private-axiom canaries, external typed consumer OK + false-contract `rc=1`, `32/32` targeted physical Lean source mutations rejected at intended declarations, and independent exact integer finite cross-checks (`FINITE_OK H12 H-r=8 Twin=16 clique=3 ordered=245 Newton=49x5 prefixes=all P4`).
- **Native Windows Bare CP936 Triple Verification** (`PYTHONUTF8=0`, no `PYTHONIOENCODING`, no `ELAN_TOOLCHAIN`, `LEAN_NUM_THREADS=1`, Python 3.11.6):
  - `python -B -S tools/Accept.py`: `rc=0`, `86.157s`, `stdout=373 B` (SHA-256 `0f4bb75a61e5d217`), `stderr=0 B`, sentinel `BHARDWAJ_INDEP_POLY_Q58_VERIFIED`.
  - `python -B -S -O tools/Accept.py`: `rc=0`, `82.562s`, `stdout=373 B` (SHA-256 `0f4bb75a61e5d217`), `stderr=0 B`, **byte-for-byte identical**.
  - Isolated `python -B -S verify_bhardwaj_indep_poly_q58.py`: `rc=0`, `83.218s`, `stdout=373 B` (SHA-256 `0f4bb75a61e5d217`), `stderr=0 B`, **byte-for-byte identical across all three runs**.

## Archived Files
- `BhardwajIndepPolyQ58_R2_Lean4.tar.gz` (61,844 B, SHA-256 `995c8b87e6bc2f03...`) - Extract with `tar -xzf BhardwajIndepPolyQ58_R2_Lean4.tar.gz` and run `python -B -S tools/Accept.py`.
- `verify_bhardwaj_indep_poly_q58.py` (3,662 B, SHA-256 `9e4bdf2bb799b379...`) - Run `python -B -S verify_bhardwaj_indep_poly_q58.py` in the directory containing `BhardwajIndepPolyQ58_R2_Lean4.tar.gz`.

## References
- O. P. Bhardwaj, T. Chau, S. Ikram, G. Lather, V. Nanjangud, and C. Venugopal, "Multiplicity of negative one of independence polynomials of graphs", arXiv:2607.08480v1 [math.CO], 9 Jul 2026. https://arxiv.org/abs/2607.08480
- J. Keilson and H. Gerber, "Some Results for Discrete Unimodality", Journal of the American Statistical Association 66(334) (1971), 386-389. https://doi.org/10.1080/01621459.1971.10482273
- M. Chudnovsky, A. Scott, P. Seymour, and S. Spirkl, "Proof of the Kalai-Meshulam conjecture", Israel Journal of Mathematics 238(2) (2020), 639-661. https://doi.org/10.1007/s11856-020-2034-8
- A. D. Scott and A. D. Sokal, "The Repulsive Lattice Gas, the Independent-Set Polynomial, and the Lovasz Local Lemma", Journal of Statistical Physics 118(5-6) (2005), 1151-1261. https://doi.org/10.1007/s10955-004-2055-4
- R. Woodroofe, "Matchings, coverings, and Castelnuovo-Mumford regularity", Journal of Commutative Algebra 6(2) (2014), 287-304. https://doi.org/10.1216/jca-2014-6-2-287
- M. Chudnovsky and P. Seymour, "The roots of the independence polynomial of a clawfree graph", Journal of Combinatorial Theory, Series B 97(3) (2007), 350-357. https://doi.org/10.1016/j.jctb.2006.06.001
- Z. He, "Negative quotient coefficients and failure of unimodality at independence defect three", World Research State preprint WRS-P012048-v1, 22 Dec 2026. https://worldresearchstate.com/research/papers/WRS-P012048/v/1/

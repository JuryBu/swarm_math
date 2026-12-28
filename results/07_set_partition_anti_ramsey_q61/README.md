# Deductive Lean 4 Certificates for Set-Partition Anti-Ramsey Numbers at r = 5, 6 and Supporting Lemmas for Question 6.1

- **Target Problem**: Ivan Janjic, Nina Kamcev, and Tadej Petar Tukara (arXiv:2612.30376v1) Question 6.1
- **Classification**: Preempted on Exact Finite Values r = 5, 6 (Standalone Pure-Init Lean 4.34.1 Formalization of r = 5, 6 and Partial Induction Lemmas; r >= 7 Upper Bound Open Here)
- **Formal Verification**: Lean 4.34.1 pure Init math modules (955 decls, 755 theorems, 371 zero-axiom, 0 custom axioms; external audit tool `tools/OwnerScan.lean` uses Lean compiler reflection)
- **Initial Timestamp**: 2026-12-22T00:58:50Z (commit `0e6ccb255ca0`, Unix `1797901130`)

## Summary

Provides a standalone pure-Init Lean 4.34.1 deductive formalization (`Q61.exact5`, `Q61.exact6`) confirming the exact set-partition anti-Ramsey values `ar*(5) = 5` (52-partition deductive case split) and `ar*(6) = 11` (15-merge reduction), together with the general lower bound `ar*(r) >= C(r-1, ceil(r/2)) + c(ceil(r/2))` (`Q61.all_lower`, formalizing Theorem 1.2 / Theorem 4.2 of arXiv:2612.30376v1), prime-power evaluation `power_c`, shadow bounds (`shadow_bound`, `S_full`), pair-budget uniqueness (`charge_unique`), and binomial tail inequalities (`tail_all`).

## Priority, Scope, and Honest Boundaries

1. **Scope Correction**: Contrary to an earlier outer summary draft, this archive does **not** prove the Question 6.1 upper bound `ar*(r) <= C(r-1, ceil(r/2)) + c(ceil(r/2))` for `r >= 7`. As documented in `SetPartitionAntiRamseyQ61Core_Lean4/README.md`, the inductive `Q(2k-1) -> Q(2k)` closure for `k >= 3` (old-color, missing-block, and sparse-shadow case splits) and the analytic bridges (stratified randomization, EKR, Kneser spectrum, and star deviation) are not completed or formalized in this package.
2. **External Priority Disclosure (`PREEMPTED` on `r = 5, 6`)**:
   - The universal lower bound `ar*(r) >= C(r-1, ceil(r/2)) + c(ceil(r/2))` and manual confirmation of `ar*(5) = 5` and `ar*(6) = 11` already appear in the source preprint by Ivan Janjic, Nina Kamcev, and Tadej Petar Tukara (`arXiv:2612.30376v1`, `2026-12-18T09:25:12Z`, `Delta_t = -315,218 s`, Section 1 p. 3 and Section 4.2 p. 11).
   - Prior to initial commit `0e6ccb255ca0` (`2026-12-22T00:58:50Z`), Lluis Eriksson (`AIRR: ARR-2026-5YBTM56ZCY8G1TST`, v1 deposited `2026-12-21T13:44:22Z`, `Delta_t = -40,468 s`) certified `ar*(4) = 4`, `ar*(5) = 5`, `ar*(6) = 11`, and `ar*(7) = 17` unconditionally via zero-float-checked LRAT unsatisfiability certificates, alongside `H(1/4)` asymptotic upper bounds for even `r >= 28` (`r in {20, 24}`) and defect-tolerant conditional rigidity for `r >= 7`.
   - Subsequent external works postdating `0e6ccb255ca0` established `ar*(7) = 17` (MingKai Su, `aiXiv:2612.09094v1`, `2026-12-23T03:10:14Z`, `Delta_t = +94,284 s`), `ar*(8) = 37`, `ar*(9) = 58`, `ar*(10) = 128` (Yang-Guang Yang, `hexagon:2612.07030`, v1 `2026-12-24T06:38:12Z`, `Delta_t = +193,162 s`; v2 `2026-12-27`), and a general proof for all `r >= 5` (Sarvesh Kapre, author preprint v1, `2026-12-26T18:54:22Z`, `Delta_t = +410,132 s`).
   - The unpreempted contribution of this directory is the zero-axiom pure-Init Lean 4.34.1 deductive kernel proof of `ar*(5) = 5`, `ar*(6) = 11`, `Q61.all_lower`, and the supporting combinatorial budget/tail lemmas.

## Verification Artifacts

- `SetPartitionAntiRamseyQ61Core_R2_Lean4.tar.gz` (50,218 B, SHA-256 `9db63d8d9ef6db4459cbda890fe0ed44bb129d65a04e365354b0ce478525e198`) -- Pure-Init Lean 4.34.1 verification core and deterministic Python replay (`python -B -S python/verify_an internal pre-publication audit identifier_cb09_q61_core.py`).

## References

1. Ivan Janjic, Nina Kamcev, and Tadej Petar Tukara, *Anti-Ramsey problems for matchings, partitions and linear equations*, preprint (18 Dec 2026), `arXiv:2612.30376v1` [math.CO], https://arxiv.org/abs/2612.30376v1 (Question 6.1, Theorem 1.2, and Section 4).
2. Bela Bollobas, *Sperner systems consisting of pairs of complementary subsets*, Journal of Combinatorial Theory, Series A **15** (1973), no. 3, 363-366, DOI: `10.1016/0097-3165(73)90086-1`.
3. Lale Ozkahya and Michael Young, *Anti-Ramsey number of matchings in hypergraphs*, Discrete Mathematics **313** (2013), no. 20, 2359-2364, DOI: `10.1016/j.disc.2013.06.015`.
4. Peter Frankl and Andrey Kupavskii, *Two problems on matchings in set families -- In the footsteps of Erdos and Kleitman*, Journal of Combinatorial Theory, Series B **138** (2019), 286-313, DOI: `10.1016/j.jctb.2019.02.004`.
5. Erin Bevilacqua, Samuel King, Jurgen Kritschgau, Michael Tait, Suzannah Tebon, and Michael Young, *Rainbow numbers for x_1 + x_2 = k x_3 in Z_n*, Integers **20** (2020), Paper No. A50, 27 pp.
6. Mingyang Guo, Hongliang Lu, and Xing Peng, *Anti-Ramsey Number of Matchings in 3-Uniform Hypergraphs*, SIAM Journal on Discrete Mathematics **37** (2023), no. 3, 1970-1987, DOI: `10.1137/22m1503178`.
7. Lluis Eriksson, *Exponentially Improved Upper Bounds, Robust Conditional Rigidity, and Exact Values for Anti-Ramsey Partitions*, AIRR working paper `ARR-2026-5YBTM56ZCY8G1TST` v1 (deposited `2026-12-21T13:44:22Z`), https://airr.science/papers/ARR-2026-5YBTM56ZCY8G1TST/.
8. Sarvesh Kapre, *The exact anti-Ramsey number for set partitions*, author preprint v1 (26 Dec 2026), https://sarveshkapre.com/papers/rainbow-partitions/rainbow-partitions.pdf (`alphaXiv: 2612.exact-anti-ramsey-set-partitions`).

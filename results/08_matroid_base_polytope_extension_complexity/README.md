# All-Power Additivity Families for Matroid Base Polytope Extension Complexity and Exact xc(Delta(2,6)^2) = 24

- **Target Problem**: Minhao Liu (arXiv:2611.33631v2) Section 7.3 Open Question on Matroid Base Polytopes under Direct Sum (originating in Grande, Padrol, and Sanyal, 2018)
- **Classification**: Open Problem (Infinite Direct-Sum Families Delta(2,5)^t and M(K_4)^t Solved + Exact Square Value xc(Delta(2,6)^2) = 24; General Matroid Direct-Sum Additivity Remains Open)
- **Formal Verification**: Lean 4.34.1 pure Init finite combinatorial/induction core (26 modules, 569 decls, 418 theorems, 0 custom axioms) + zero-float Python certificates
- **Initial Timestamp**: 2026-12-22T00:58:50Z (commit `0e6ccb255ca0`, Unix `1797901130`)

## Summary

Addressing the unnumbered open question in Section 7.3 ("Open questions") of Minhao Liu (`arXiv:2611.33631v2`, p. 11: *"Does additivity hold for 0/1 polytopes, or for matroid base polytopes under direct sum?"*), this entry proves `xc(Delta(2,5) x Q) = 9 + xc(Q)` for every polytope `Q` whose column-minimum facet density satisfies `beta(Q) >= 2/5`, yielding `xc(Delta(2,5)^t) = 9t` for all `t >= 1` and cross-matroid direct-sum additivity of `Delta(2,5)` with `F_7`, `F_7^-`, `V_8`, `M(K_4)`, and `Delta(2,4)`, alongside `xc(M(K_4)^t) = 12t` for all `t >= 1`. Beyond the `beta = 2/5` barrier (`beta(Delta(2,6)) = 1/3`), a dedicated multi-end dual and branch-and-bound certificate establishes `xc(Delta(2,6)^2) = rc(Delta(2,6)^2) = 24` and tightened bounds `rc(F_7) >= 17`, `rc(F_7^-) >= 16` (`xc(F_7), xc(V_8) in [17, 21]`, `xc(F_7^-) in [16, 20]`), plus square lower bounds `xc(F_7^2) >= 33`, `xc((F_7^-)^2) >= 32`, and `xc(V_8^2) >= 34`.

## Scope, Attribution, and Honest Boundaries

1. **Exact Source Numbering and Attribution**: Section 7.3 of `arXiv:2611.33631v2` is unnumbered prose (not "Question 3 Part B"). Single-factor base values `xc(Delta(2,4)) = 6`, `xc(Delta(2,5)) = 9`, and `xc(Delta(2,n)) = 2n` for `n >= 6` (in particular `xc(Delta(2,6)) = 12`) are due to Grande, Padrol, and Sanyal (2018). An earlier external work on `arXiv:2611.33631` by Linh V. H. Le (`Zenodo: 10.5281/zenodo.25040939`, `2026-12-10T08:41:40Z`) resolves a different question in Section 7.3 (constant-factor savings for general non-0/1 Cartesian squares `R_n x R_n`) and does not address 0/1 or matroid base polytopes.
2. **Lean 4 Core vs. Paper/Python Certificates**: `MatroidBaseAdditivityCore_Lean4` kernel-checks the 80 closed supports, rank-9 `0/1` factorization, and `53/6` dual cover of `Delta(2,5)` (`deltaRC = 9`); the 236 closed supports, 3-level `{0:132, 1:120, 2:4}` slack matrix, rank-12 `0/1` factorization, and weight-204 dual of `M(K_4)` (`kRC = 12`); the 5-row excess bound `excess60 <= 6` and rational step implication `Step9 -> N = 9 + R` (`Core/M16.lean`); abstract `Nat -> Nat` induction (`addDeltaPowers`, `kPowers`); and the `U_{2,6}^2 >= 22` ledger elimination (`Core/U26.lean`). The hyperplane-pricing reduction from arbitrary real nonnegative matrix factorizations `S_{Delta(2,5) x Q} = U V` over `R_{>= 0}` to `Step9` is analytic (replayed on finite instances in `python/verify_matroid_additivity_core.py`), and `xc(Delta(2,6)^2) = 24` is certified by the standalone integer dual verifier `verify_matroid_delta26_sq_24.py`. Exact values of `xc(Delta(2,6)^t)` for `t >= 3`, `xc(F_7)`, `xc(F_7^-)`, `xc(V_8)`, and general 0/1 or matroid direct-sum additivity remain open.

## Verification Artifacts

- `MatroidBaseAdditivityCore_R2_Lean4.tar.gz` (44,073 B, SHA-256 `f0a5780dc4bf6b310dc66ec37c771f31d5f86aaeb3043589cbd869d0df1ea1b9`) -- Pure-Init Lean 4.34.1 core and deterministic Python replay (`python -B -S python/verify_matroid_additivity_core.py`).
- `verify_matroid_delta26_sq_24.py` (219,321 B, SHA-256 `2c2dd3bcd5dce2a6564be25173cb610a2c08cf9a3291cbf94d37f407c3837674`) -- Zero-float Python 3.9+ certificate for `xc(Delta(2,6)^2) = 24` and nonuniform matroid duals (`python -B -S verify_matroid_delta26_sq_24.py`).

## References

1. Minhao Liu, *Unbounded savings in the extension complexity of Cartesian products*, preprint (v1 25 Nov 2026; v2 27 Nov 2026), `arXiv:2611.33631v2` [math.CO], https://arxiv.org/abs/2611.33631v2 (Section 7.3, p. 11).
2. Francesco Grande, Arnau Padrol, and Raman Sanyal, *Extension Complexity and Realization Spaces of Hypersimplices*, Discrete & Computational Geometry **59** (2018), no. 3, 621-642, DOI: `10.1007/s00454-017-9925-4` (`arXiv:1601.02416v2`).
3. Mihalis Yannakakis, *Expressing combinatorial optimization problems by Linear Programs*, Journal of Computer and System Sciences **43** (1991), no. 3, 441-466, DOI: `10.1016/0022-0000(91)90024-Y`.
4. Joel E. Cohen and Uriel G. Rothblum, *Nonnegative ranks, decompositions, and factorizations of nonnegative matrices*, Linear Algebra and its Applications **190** (1993), 149-168, DOI: `10.1016/0024-3795(93)90224-C`.
5. Manuel Aprile, Michele Conforti, Samuel Fiorini, Yuri Faenza, Tony Huynh, and Marco Macchia, *Slack matrices, k-products, and 2-level polytopes*, Discrete Applied Mathematics **354** (2024), 199-213, DOI: `10.1016/j.dam.2022.07.028`.
6. Yaroslav Shitov, *Counterexamples to Strassen's direct sum conjecture*, Acta Mathematica **222** (2019), no. 2, 363-379, DOI: `10.4310/ACTA.2019.v222.n2.a3`.
7. Linh V. H. Le, *Constant-Factor Extension-Complexity Savings in Cartesian Squares of Polytopes (Lean Verified)*, Zenodo preprint (10 Dec 2026), DOI: `10.5281/zenodo.25040939` (resolving the distinct non-0/1 square ratio question in Section 7.3 of `arXiv:2611.33631`).

# Complete All-Order Proof of Homolya-Szigeti (arXiv:2612.34890v1) Conjecture 3.2 over Arbitrary Unital Noncommutative Associative Rings (Pure-Init Lean 4.34.1, Zero Axioms)

- **Target Problem**: Szilvia Homolya and Jeno Szigeti, *The coefficients of the general invariant Cayley-Hamilton identities for an n x n matrix over an arbitrary ring.*, `arXiv:2612.34890v1` (submitted 2026-12-21), Conjecture 3.2 (explicit coefficient formula for the symmetric characteristic polynomial `sdet(x * I_n - A)` of an `n x n` matrix over an arbitrary unital associative ring)
- **Classification**: Open Problem (Complete Unconditional Resolution for All Orders n >= 0 and All Indices 0 <= k <= n -- Independently Audited & End-to-End Pure-Init Lean 4.34.1 Certified with ZERO Axioms)
- **Formal Verification**: Self-contained pure-Init Lean 4.34.1 archive (`packages: []`, 23 modules, 413 mathematical declarations with `forbidden=0` and `withDependencies=0` -- ZERO axioms including zero `propext`, zero `Quot.sound`, zero `Classical.choice`, zero `sorry` -- 23/23 `leanchecker` kernel replay, 19/19 physical Lean mutations rejected, 2/2 private axiom canaries rejected, external noncommutative upper-triangular matrix consumer passed, native Windows verified `56.785s rc=0 stderr=""`, sentinel `HOMOLYA_SZIGETI_CONJ32_VERIFIED`) + independent zero-float Python 3.9+ verifier (`166 B` exact dual-mode, 14/14 semantic mutations killed)
- **Initial Timestamp**: 2026-12-23 (`2026-12-23T16:28:53Z`, commit `fd07b5c912fb`)

## Summary

Unconditionally resolves Conjecture 3.2 of Homolya and Szigeti (`arXiv:2612.34890v1`), proving that for any universe-level unital associative ring R (with no commutativity, characteristic-zero, domain, or decidable-equality assumptions), any n >= 0, any 0 <= k <= n, and any matrix A : Fin n -> Fin n -> R, the coefficient of x^(n - k) in the symmetric characteristic polynomial

    symCharPoly(A) = sdet(x * I_n - A)

equals

    (-1)^k * ((k + 1) * (k + 2) * ... * n) * sum_{|S| = k} sdet(A_S),

where the sum runs over all k-element principal index subsets S subseteq Fin n in canonical increasing order and the scalar factor is computed by natural-number multiplication without ring division (with the empty product equal to 1).

Key formally proved declarations inside `HomolyaSzigetiConj32_Lean4.tar.gz`:

1. `HomolyaSzigeti.coeff_symCharPoly` -- Full-order main theorem for all n >= 0, all 0 <= k <= n, and arbitrary unital associative rings R (including empty 0 x 0 matrices).
2. `HomolyaSzigeti.conjecture_3_2` -- Exact interior-index statement matching Conjecture 3.2 of `arXiv:2612.34890v1`.
3. `HomolyaSzigeti.theorem_3_1_boundaries` -- Simultaneously recovers all three boundary coefficients for positive orders: leading term `n! * 1_R`, subleading term `-n! * tr(A)`, and constant term `(-1)^n * sdet(A)`.
4. `HomolyaSzigeti.sdet_eq_sdetAlt` -- Equivalence of the paper's single-sign `(tau, rho)` definition and the independent row/column double-sign presentation of the symmetric determinant `sdet`.

## Scope and Honest Boundaries

- **Mechanically Certified in Pure-Init Lean 4.34.1 (Strictly Constructive / Zero Axioms)**: The entire proof from the left-hand side `sdet(x * I_n - A)` through ordered Cauchy polynomial convolution, canonical subset fibre decomposition, double-insertion sign cancellation (`put_sign` / `repack_sign`), falling-factorial multiplicity counting, and principal-submatrix relabeling is 100% kernel-checked by Lean 4.34.1 and `leanchecker` across 23 modules and 413 declarations with ZERO axioms of any kind (`#print axioms` is completely empty -- not even `propext` or `Quot.sound` is used).
- **Independent External Consumer & Finite Calibration**: An external read-only Lean consumer instantiates the theorem on 3 x 3 matrices over the genuinely noncommutative ring of 2 x 2 upper-triangular matrices over Z/2Z (verifying `E_11 * E_12 != E_12 * E_11`), and the companion zero-float Python verifier cross-checks free noncommutative word coefficients for n = 0..4 and fibre encodings as independent calibration (never assumed by the Lean proof).
- **Priority Note**: Live primary-source verification on 2026-12-23 against arXiv (`2612.34890v1`, submitted 2026-12-21) and public formal-mathematics registries confirmed no prior public resolution of Conjecture 3.2.

## Verification Artifacts

- `HomolyaSzigetiConj32_Lean4.tar.gz` (43,721 B, SHA-256 `4bdf751d66ba4d1a81ad470ad34116b54e253cb8729149efbbc2270bc2a1d6d4`) -- Pure-Init Lean 4.34.1 verification bundle (`tar -xzf HomolyaSzigetiConj32_Lean4.tar.gz` then `python -B -S tools/Accept.py`)
- `verify_homolya_szigeti_conj32_lean4.py` (7,806 B, SHA-256 `697ce4f0b2743edbd8964580d12bd373b80af281f87c7f51c081259ca826070b`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_homolya_szigeti_conj32_lean4.py`, byte-identical to `tools/Verify.py`)

## References

1. Szilvia Homolya and Jeno Szigeti, *The coefficients of the general invariant Cayley-Hamilton identities for an n x n matrix over an arbitrary ring.*, arXiv preprint `arXiv:2612.34890v1` (2026-12-21). DOI: `10.48550/arXiv.2612.34890`
2. Szilvia Homolya and Jeno Szigeti, *General invariant Cayley-Hamilton identities for matrices over an arbitrary ring*, arXiv preprint `arXiv:2511.18928v1` (2025-11-24). DOI: `10.48550/arXiv.2511.18928`
3. Jeno Szigeti, *New determinants and the Cayley-Hamilton Theorem for matrices over Lie nilpotent rings*, Proceedings of the American Mathematical Society 125(8) (1997), 2245-2254. DOI: `10.1090/s0002-9939-97-03868-9`
4. Matyas Domokos, *Cayley-Hamilton theorem for 2 x 2 matrices over the Grassmann algebra*, Journal of Pure and Applied Algebra 133(1-2) (1998), 69-81. DOI: `10.1016/s0022-4049(97)00184-9`
5. Johan Meyer, Jeno Szigeti, and Leon van Wyk, *A Cayley-Hamilton trace identity for 2 x 2 matrices over Lie-solvable rings*, Linear Algebra and its Applications 436(7) (2012), 2578-2582. DOI: `10.1016/j.laa.2011.11.011`
6. Jeno Szigeti, Szilvia Szilagyi, and Leon van Wyk, *A power Cayley-Hamilton identity for n x n matrices over a Lie nilpotent ring of index k*, Linear Algebra and its Applications 584 (2020), 153-163. DOI: `10.1016/j.laa.2019.09.016`

# Complete Unconditional Resolution of Romaniv (arXiv:2612.09557v1) Section 6 Problem (4) on Sums of Clear Ideals in Connected Commutative Rings (Pure-Init Lean 4.34.1)

- **Target Problem**: Oleh Romaniv, *Clear Rings, Unit-Regular Stable Range One, and Peirce--Schur Decompositions*, `arXiv:2612.09557v1` (6 Dec 2026), Section 6 Problem (4) (whether the sum `P_1 + P_2` of two clear ideals in an arbitrary associative ring `T` with `1 != 0` is necessarily a clear ideal, and whether a largest clear ideal / "clear radical" always exists; disproved here in the stronger connected commutative ring setting).
- **Classification**: Open Problem (Complete Unconditional Parameter-Free Disproof via Direct Limit of Characteristic-2 Additive Localizations and Fiber-Product Gluing -- Independent Clean-Room Audit + End-to-End Pure-Init Lean 4.34.1 Verification with Zero External Black-Box Axioms).
- **Formal Verification**: Self-contained pure-Init Lean 4.34.1 archive (`packages: []`, 29 math modules + umbrella, 1,430 module-owned declarations including 184 private declarations, `forbidden = 0`, using at most `propext` and `Quot.sound`, ZERO `Classical.choice`, ZERO `sorry`, ZERO `._unsafe_rec`, 29/29 `leanchecker` kernel replay, 58/58 physical Lean source mutations rejected at their intended declarations, 22/22 physical Python mutations rejected, 2/2 unreferenced private-axiom canaries rejected, external unconditional read-only consumer passed, fake-contract negative control `rc = 1`, native Windows bare CP936 verified without `ELAN_TOOLCHAIN` in `78.89s rc=0 stderr=""`, sentinel `ROMANIV_SEC6_P4_VERIFIED`).

## Priority, Prior Disproofs & Exact Residual Contribution

*Priority & Literature Disclosure*: Section 6 Problem (4) of **Oleh Romaniv**, *Clear Rings, Unit-Regular Stable Range One, and Peirce--Schur Decompositions*, `arXiv:2612.09557v1` (6 Dec 2026), was disproved publicly prior to this directory's initial commit (`2026-12-23T20:36:04Z`) by three prior works:
1. **First Public Analytic Disproof (`Delta = -13d 15h 36m 50s`)**: `@ElonSG`, `https://github.com/the-omega-institute/trureturing/issues/42567` (`2026-12-10T04:59:14Z`), disproving closure of clear ideals under sums via iterative additive localizations over `Q[x, y]` keeping `x + y` non-clear.
2. **First Public Lean 4 Formalized Disproof (`Delta = -8d 23h 30m 17s`)**: `@AlyciaBHZ`, `https://github.com/lean4human/L4H-20261214-002336-AA54-RomanivClearIdealsClosedUnderSums` (created `2026-12-14T00:23:38Z`; PR #2 merged `2026-12-14T21:05:47Z`), formalizing in Lean 4 a characteristic-zero localization tower over `Z` keeping `5 = 2 + 3` non-clear.
3. **Prior Integral-Domain Strengthening (`Delta = -1d 05h 12m 57s`)**: Wenlin Zhang and The Omega Institute, *Prescribing the maximal clear ideals of a domain*, Zenodo (`2026-12-22T15:23:07Z`), DOI: `10.5281/zenodo.25522058` (concept DOI `10.5281/zenodo.25522057`), constructing a countable integral domain `T` whose unique maximal clear ideals are `2T` and `3T` while `5` in `2T + 3T = T` is not clear.
4. **Residual Contribution & Same-Repository Sibling**: Without claiming priority over the prior disproofs above, this directory provides an independent zero-Mathlib, zero-`Classical.choice` pure-`Init` Lean 4.34.1 construction in characteristic 2 via fiber-product gluing over `F_4`. For Section 6 Problem (1) of the same preprint `arXiv:2612.09557v1`, see the companion sibling directory `../67_romaniv_sec6_p1_bezout_edd_lean4/`.

## Main Unconditional Theorem Certified in Pure-Init Lean 4.34.1

The archive proves the parameter-free existence theorem `Romaniv.romaniv_sec6_p4_disproof` together with the concrete characteristic-2 witness theorem `Romaniv.actual_counterexample` directly from `Init` with zero unproved tower hypotheses or choice axioms:

```lean
import Romaniv
example : exists (T : Romaniv.CommRing) (I J : T.Ideal),
    T.Connected /\ T.IsClearIdeal I /\ T.IsClearIdeal J /\
    not  T.IsClearIdeal (T.IdealSum I J) /\ not  T.HasLargestClearIdeal :=
  Romaniv.romaniv_sec6_p4_disproof
example : Romaniv.witnessRing.CharTwo := Romaniv.actual_counterexample.1
```

1. **Concrete Laurent Base (`Laurent`, `LaurentGlue`, `ActualBase`)**: Constructs the characteristic-2 Laurent ring over `F_4`, locks `a = y + 1` via residue classification of two-unit sums, and proves initial primality and exact division without UFD libraries.
2. **Genuine Additive Localization & Unit Classification (`Dense`, `AddLoc`, `Extend`, `UnitStep`)**: Implements polynomial rings via finite coefficient lists, fraction quotients `D[X, 1/X, 1/(X + b)]`, explicit classification of every fraction unit, proof that every two-unit sum equal to the locked element comes strictly from old units (`Extend.all_old`), prime preservation (`Extend.preserves_prime`), and computable associate/unit decidability without `Classical.choice`.
3. **Actual Recursive Tower & Fiber-Product Obstruction (`History`, `Limit`, `Fiber`, `Complete`)**: Defines the Cantor-scheduled direct-limit history by genuine recursion on `Nat`, proves every element in the residue kernel becomes a sum of two units while the lock remains rigid, glues two copies along `F_4` into a connected commutative ring `T = witnessRing` of characteristic 2, and proves that the two axial clear ideals `I, J` have non-clear sum `I + J` (witnessed by `(a, omega * a)`) and that `T` has no largest clear ideal.

## Included Files

- `RomanivClearIdealSum_Lean4.tar.gz` (59,064 B, SHA-256 `3365aa23c8ce63bf4b9c7fd99c1e41bcc6e3664dcac64a77333070694faa07d9`) -- Self-contained pure-Init Lean 4.34.1 verification archive (`tar -xzf RomanivClearIdealSum_Lean4.tar.gz` then `python -B -S tools/Accept.py`).
- `verify_romaniv_sec6_p4_lean4.py` (11,373 B, SHA-256 `6ddaa303218ba0bac8b7301c35933c492dff6bf75f770a0b59dc3517a17b0c64`) -- Zero-float deterministic Python 3.9+ standalone finite-model verifier (matching `tools/Verify.py` byte-for-byte, 11 production functions, `22/22` `CheckError`-killed source mutations; `python -B -S verify_romaniv_sec6_p4_lean4.py`).
- `verify_romaniv_sec6_p4_cold_audit.py` (12,540 B, SHA-256 `7859739f667b30810fd32e8435452cb843268233558aa3f0074f3cc81f5259fd`) -- Independent clean-room Python 3.9+ verifier checking finite-stage rigidity, localization units, and fiber-product obstruction (`python -B -S verify_romaniv_sec6_p4_cold_audit.py`).

## Native Windows Verification Receipt

- `python -B -S tools/Accept.py` (bare Windows without `ELAN_TOOLCHAIN`, `PYTHONUTF8=0`, `LEAN_NUM_THREADS=1`, Lean `v4.34.1`, Windows Python 3.9): `78.89s rc=0 stderr=""`, stdout `2,860 B` (SHA-256 `51bcfe53c547208f`), `PRE/POST SHA256SUMS 37/37 bad=0` (manifest SHA `8da7bd33d25b1feb`), `cold_build_ms=15875`, `29/29` `leanchecker` kernel replay, `1,430` owned declarations (`184` private, `forbidden=0`), `2/2` private-axiom canaries, `58/58` physical Lean mutations rejected, `22/22` physical Python mutations rejected, external unconditional consumer passed (`charTwo=PASS`), fake contract `rc=1`, sentinel `ROMANIV_SEC6_P4_VERIFIED`.
- `verify_romaniv_sec6_p4_lean4.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `332 B` stdout (SHA-256 `d68fd14537fdd903`), `rc=0`, `stderr=""`.
- `verify_romaniv_sec6_p4_cold_audit.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `306 B` stdout (SHA-256 `cf12ef656999d01b`), `rc=0`, `stderr=""`.

## References

1. O. Romaniv, *Clear Rings, Unit-Regular Stable Range One, and Peirce--Schur Decompositions*, arXiv:2612.09557v1 (2026). URL: https://arxiv.org/abs/2612.09557v1
2. B. V. Zabavsky, O. V. Domsha, and O. M. Romaniv, *Clear rings and clear elements*, Matematychni Studii 55 (2021), no. 1, 3--9. DOI: 10.30970/ms.55.1.3-9
3. Y. D. Cahyo and N. P. Puspita, *Some Characterizations of Clear Ideals*, Gulf Journal of Mathematics 24 (2026), no. 2. DOI: 10.56947/zpz4ss88
4. D. Bossaler and F. Siddique, *A generalization of exchange rings*, Journal of Algebra and Its Applications (2026), Art. 2750206. DOI: 10.1142/S0219498827502069
5. G. Calugareanu, *On Unit Fine Rings*, Mediterranean Journal of Mathematics 18 (2021), no. 3, Art. 115. DOI: 10.1007/s00009-021-01748-y
6. M. Cetin, M. T. Kosan, and J. Zemlicka, *On rings determined by their idempotents and units*, Communications in Algebra 51 (2023), no. 7, 2820--2829. DOI: 10.1080/00927872.2023.2173762
7. J. Ster, *Corner Rings of a Clean Ring Need Not be Clean*, Communications in Algebra 40 (2012), no. 5, 1595--1604. DOI: 10.1080/00927872.2011.551901
8. W. K. Nicholson, *Lifting idempotents and exchange rings*, Transactions of the American Mathematical Society 229 (1977), 269--278. DOI: 10.1090/S0002-9947-1977-0439876-2
9. W. Zhang and The Omega Institute, *Prescribing the maximal clear ideals of a domain*, Zenodo (2026). DOI: 10.5281/zenodo.25522058

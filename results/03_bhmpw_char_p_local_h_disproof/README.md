# All-Prime, All-Rank Disproof of Characteristic-p Local h-Polynomial Unimodality

- **Target Problem**: Tom Braden, June Huh, Jacob P. Matherne, Nicholas Proudfoot, and Botong Wang, *The parity module of a matroid* (arXiv:2610.20234v1, Section 1, inline question preceding Theorem 1.12 / `\ref{Kahler}`)
- **Classification**: Open Question Resolved (Negative Answer for Every Prime p and Every Rank d >= 4)
- **Formal Verification**: Lean 4.34.1 pure Init (49 math + 2 probe/tool .lean files; 805 math source declarations and 607 source theorems/lemmas; 1,378 kernel-owned constants in owner.txt; 0 custom axioms)
- **Initial Timestamp**: 2026-12-22 (2026-12-22T00:58:50Z, commit 0e6ccb255ca05c31ee0a4f92f3e13d2bd5b489a5)

## Summary

Constructs an explicit projective-restriction family refuting unimodality of characteristic-p local h-polynomials `_p l_phi(t)` for every prime p and every ambient rank d >= 4: choosing prime power q = 3 for p = 2 and q = 2^(p - 1) for odd primes p (so p does not divide q and q == 1 mod p by Fermat's Little Theorem), restricting `PG(d - 1, q)` to the punctured affine chart `AG(d - 1, q) \ {0}` produces a 1-dimensional mod-p kernel collapse yielding non-unimodal palindromic local h-vectors (such as `(0, 1, 0, 1, 0)` on `PG(3, 3)` at p = 2 versus `(0, 1, 13, 1, 0)` in characteristic 0).

## Scope and Honest Boundaries

The pure-Init Lean 4 core verifies the Fermat prime-power selector `q == 1 (mod p)`, finite projective/affine chart kernel collapse (`UniversalInfiniteFamily.lean`), explicit `PG(3, 3)` RREF flat geometry and 9-cap minimality, `AG(2, 3)` cap bounds, and `F_2` / `F_3` pairing rank certificates. As stated in the archive's internal README, the identification between the Chow/Mobius multiplication kernel in good characteristic (`p \nmid q`, non-p-resonant `PG(d - 1, q)`) and the BHMPW parity module invokes Theorem 1.11 and Proposition 3.5 of Braden-Huh-Matherne-Proudfoot-Wang (arXiv:2610.20234v1) as an external bridge.

## Verification Artifacts

- `BHMPWCharPLocalHDisproofCore_R2_Lean4.tar.gz` (82,729 B, SHA-256 `b87e1d13a7f272dfa288b5c01590083cfa1dcddecca794bdc5baa78c03bcb358`) -- Pure-Init Lean 4.34.1 verification core (`tar -xzf BHMPWCharPLocalHDisproofCore_R2_Lean4.tar.gz`, then the bundled Python verification script inside the archive, or `python3 tools/Accept.py` with Lean 4.34.1 on PATH).

## References

- T. Braden, J. Huh, J. P. Matherne, N. Proudfoot, and B. Wang, "The parity module of a matroid," preprint (2026-10-14), arXiv:2610.20234v1 (`10.48550/arXiv.2610.20234`).
- T. Braden, J. Huh, J. P. Matherne, N. Proudfoot, and B. Wang, "A semi-small decomposition of the Chow ring of a matroid," *Adv. Math.* 409 (2022), Art. 108646. DOI: `10.1016/j.aim.2022.108646`.
- R. P. Stanley, "Subdivisions and local h-vectors," *J. Amer. Math. Soc.* 5 (1992), no. 4, 805-851. DOI: `10.2307/2152711`.
- K. Adiprasito, J. Huh, and E. Katz, "Hodge theory for combinatorial geometries," *Ann. of Math.* (2) 188 (2018), no. 2, 381-452. DOI: `10.4007/annals.2018.188.2.1`.
- D. Juteau, C. Mautner, and G. Williamson, "Parity sheaves and tilting modules," *Ann. Sci. Ec. Norm. Super.* (4) 49 (2016), no. 2, 257-277. DOI: `10.24033/asens.2282`.

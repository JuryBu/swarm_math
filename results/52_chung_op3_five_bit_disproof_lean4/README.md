# Complete Disproof of Chung (arXiv:2612.11603v1) Open Problem 3 via Explicit Five-Bit Counterexamples (Pure-Init Lean 4.34.1)

- **Target Problem**: Chan-Liang Chung, *On the greatest common divisor of central binomial coefficients with coprime lower and upper indices*, `arXiv:2612.11603v1` (submitted 2026-12-07), Section 5, unnumbered Open Problem, Question 3 (p. 11: whether `delta_q(n) <= 2` for all admissible `n` and all primes `q`)
- **Classification**: Mechanized Formal Verification & Explicit Threshold-Free Witness (Pure-Init Lean 4.34.1 Mechanization + Explicit PNT-Free Five-Bit Witness + All-Two-Bit Sharp Upper Bound; Mathematical Disproof Priority Held by Zixuan He, `WRS-P008139-v1`, 2026-12-12)
- **Formal Verification**: Self-contained pure-Init Lean 4.34.1 archive (`packages: []`, 22 modules, 180 public theorems using at most `propext`/`Quot.sound`, ZERO `Classical.choice`, ZERO `sorry`, 22/22 `leanchecker` kernel replay, 22/22 physical source mutations rejected, native Windows verified `31.275s rc=0 stderr=""`, sentinel `CHUNG_OP3_DISPROOF_VERIFIED`) + independent zero-float Python 3.9+ verifier (18/18 semantic mutations killed)
- **Initial Timestamp**: 2026-12-23

## Summary

Unconditionally disproves Open Problem 3 of arXiv:2612.11603v1, which asks whether for every admissible even integer n, its maximal odd prime power P < n, and every prime q, the 2-adic valuation excess delta_q := nu_q(G(n, P)) - nu_q(n * P) is at most 2, where G(n, P) = gcd{C(n, k) : n - P < k < P, gcd(n, k) = 1}.

We construct an explicit five-bit even integer

    n = 2^a + 2^(a-2) + 2^c + 2^d + 2
    (a = 2119209038633195241, c = 1785506382694190304, d = 1154835568142107617)

together with an explicit odd prime power witness 3^(e_0) (e_0 = 1337072036511247097) inside (2^a, 5*2^a/4) verified purely by integer outward-rounding interval bounds, and prove end-to-end inside Lean 4.34.1 (`Init` only) that:

1. `Chung.notClaim : not  Chung.claim` -- directly negates the universal <= 2 claim on actual binomial gcd and 2-adic valuation.
2. `Chung.exactDelta` -- for the explicit five-bit row n and every genuine maximal prime power representation P < n, nu_2(G) = 4, nu_2(n*P) = 1, and delta_2 = 3.
3. `Chung.infinitelyMany` -- using a CRT congruence family with modulus M = 1931276303779542720 and two explicit integer power-ratio certificates (up-step 3^81639478722275478132 / 2^(67M) in (1, 17/16) and down-step 3^3655499047266066185 / 2^(3M) in (15/16, 1)), there exist infinitely many admissible even rows with delta_2 = 3, proved purely by discrete integer induction without real logarithms or analytic prime-distribution axioms.
4. `Chung.twoBitCeiling` -- proves the matching sharp upper bound delta_2 <= 2 for every two-bit even row n = 2 + 4*2^s (s >= 1, including n = 10).
5. `Chung.finitePrimeInterval` & `Chung.fourBitBandPatch` -- verifies a 35-prime ladder covering 24 <= m <= 29818 and conditional four-bit band transfer.

## Scope and Honest Boundaries

- **Mechanically Certified in Pure-Init Lean 4.34.1**: The unconditional negation `Chung.notClaim`, the explicit witness evaluation `Chung.exactDelta`, the infinite counterexample subfamily `Chung.infinitelyMany`, the all-two-bit upper bound `Chung.twoBitCeiling`, and the finite 35-prime ladder / conditional band patch are 100% kernel-checked by Lean 4.34.1 and `leanchecker` with zero `Mathlib`, zero `Classical.choice`, and zero `sorry`.
- **Explicitly Outside the Lean 4 Kernel Scope**: A general analytic/elementary Chebyshev proof of prime existence in (m, 5m/4) for all m >= 24 and a universal Lean ceiling for all three- and four-bit even rows are NOT formalized inside this Lean package and are NOT assumed by `Chung.notClaim`, `Chung.exactDelta`, or `Chung.infinitelyMany`.

### Priority Note (Updated)

- **Prior Mathematical Disproof**: Zixuan He (University of Glasgow), *An infinite family with excess three in a central binomial gcd*, WorldResearchState `WRS-P008139-v1` (`https://worldresearchstate.com/research/papers/WRS-P008139/v/1/paper.pdf`, PDF timestamp `2026-12-12T12:31:39Z`, 11 days prior to this directory's initial commit on `2026-12-23T15:32:56Z`), previously disproved Question 3 of Chung's Section 5 Open Problem by constructing an infinite five-bit even CRT family `n = 2 + sum_{i=1}^4 2^(A_i + s*D)` with central odd witness `k_* = (n - 2^(a_1))/2`, `nu_2(G(n)) = 4`, and `delta_2(n) = 3` for all sufficiently large `s` via the Prime Number Theorem.
- **Distinct Contributions of This Directory**: This package provides (1) the first formal kernel-checked proof (`Chung.notClaim`, `Chung.exactDelta`, `Chung.infinitelyMany`) in self-contained pure-`Init` Lean 4.34.1 with zero `Mathlib`, zero `Classical.choice`, and zero `sorry`; (2) an explicit unconditional threshold-free integer counterexample using `3^(e_0) in (2^a, 5*2^a/4)` (`a = 2119209038633195241`, `e_0 = 1337072036511247097`) and discrete power-ratio steps that eliminate analytic prime-gap theorems entirely; and (3) a mechanized proof of the sharp ceiling `delta_2(n) <= 2` for every two-bit even row `n = 2 + 4*2^s` (`Chung.twoBitCeiling`).

## Verification Artifacts

- `ChungOP3FiveBitDisproof_Lean4.tar.gz` (49,829 B, SHA-256 `4d9d2fc993ebe10e...`) -- Pure-Init Lean 4.34.1 verification bundle (`tar -xzf ChungOP3FiveBitDisproof_Lean4.tar.gz` then `python -B -S tools/Accept.py`)
- `verify_chung_op3_five_bit_disproof.py` (8,157 B, SHA-256 `8d61a249160e2516...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_chung_op3_five_bit_disproof.py`, byte-identical to `tools/Verify.py`)

## References

1. Chan-Liang Chung, *On the greatest common divisor of central binomial coefficients with coprime lower and upper indices*, arXiv preprint `arXiv:2612.11603v1` (2026-12-07). DOI: `10.48550/arXiv.2612.11603`
2. Zixuan He, *An infinite family with excess three in a central binomial gcd*, WorldResearchState `WRS-P008139-v1` (2026-12-12), `https://worldresearchstate.com/research/papers/WRS-P008139/v/1/`
3. Chan-Liang Chung, Tse-Chung Yang, and Kanglun Zhou, *The Greatest Common Divisor of Sets of Binomial Coefficients with Restrictions*, Contemporary Mathematics 6(1) (2025), 971-985. DOI: `10.37256/cm.6120255017`
4. Shaofang Hong, *The greatest common divisor of certain binomial coefficients*, Comptes Rendus Mathematique 354(8) (2016), 756-761. DOI: `10.1016/j.crma.2016.06.001`
5. Formal Conjectures Contributors, *FormalConjectures/Arxiv/2612.11603/CentralBinomialGcd.lean*, `https://github.com/google-deepmind/formal-conjectures` (commit `a605bc81dcba`, 2026-12-14).

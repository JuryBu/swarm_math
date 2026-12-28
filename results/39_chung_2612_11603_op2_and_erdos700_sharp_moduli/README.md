# Erdos #700 Sharp Progression Moduli (M*(12) = 36 and R != 6 Carry Automaton) and Non-Priority Reproofs on Chan-Liang Chung (arXiv:2612.11603v1)

- **Target Problems**: Erdos Problem #700 (`f(n) = gcd_{1 < k <= n/2} C(n,k)` composite progression moduli); Chan-Liang Chung (`arXiv:2612.11603v1`, Section 5 Open Problem 2 and odd-integer conjecture -- both externally preempted)
- **Classification**: Partial Extension on Open Erdos #700 & Non-Priority Reproofs on Chung `arXiv:2612.11603v1` (with Multi-Problem Bundled Verification Script)
- **External Priority Status**: PREEMPTED on Chung OP 2 (`@loning` `trureturing@04381bab` `-1,207,293 s` & `iis:2612.01171` `-1,046,448 s`) and bundled Chung-odd disproof (Scott Brown `PALOMAR-2026-12-21-000068` `-175,284 s`); PARTIAL_OVERLAP on Erdos #700
- **Initial Commit Timestamp**: 2026-12-22T14:31:24Z (commit `6fb70c3d31e50c17682e6a8d61a5e01f502e992c`; attribution update `cac4475eaff070db4a215190bc71dac4e6536fa3` at `2026-12-22T14:34:09Z`)

## Summary

1. **Erdos Problem #700 Sharp Progression Moduli (`CASE_A_ERDOS700`)**: Building on prior partial digit-classification and progression analyses by **Yi Yu** (`10.5281/zenodo.24733426`), **Jonathan Agustin** (`10.5281/zenodo.25105217` v1 / `10.5281/zenodo.25118987` v2), and **Ethan Cowan** (`ecowan/erdos-700-lean`, crediting Onishi 2026-11-20), verifies that for `P(n)^2 | n` equality `f(n) = n/P(n)` holds only at prime squares (`4, 9, 25, 49, 121, 169, 289` for `n <= 320`), sharpens the minimal prime-progression modulus for `n = 12*q` (`q > 12` prime) achieving `f(12*q) = 12` from Agustin's `72` (and naive Kummer `864`) to `M*(12) = 36` (`q == -1 mod 36`), and proves an exact finite carry-automaton 2-adic drop criterion across all odd `r` for nine residue classes (`R in {12,14,28,30,60,62,124,126,252}`) while isolating the counterexample `R = 6` (`q = 17`, `f(102) = 3 < 6`). Note: while Erdos #700 part (ii) (`f(n) > sqrt(n)` infinitely often) is solved, the main part (i) (`f(n) = n/P(n)` for infinitely many non-prime-square composite `n`) **remains open**.
2. **Non-Priority Reproofs on Chan-Liang Chung (`arXiv:2612.11603v1`)**:
   - **Section 5 Open Problem 2** (*"Are there infinitely many even non-prime-power `n` not of the form `2^r + 2` with `gcd B_1(n) != n*p`?"*): **Full priority belongs externally** to (a) `@loning` / TrureTuring (`the-omega-institute/trureturing@04381babe019ea5fedd5b1f763512b3abfc10ef7`, `2026-12-08T15:09:51Z`, `-1,207,293 s`; Lean4Human `L4H-20261208-161223-48EC` and `L4H-20261208-164028-68D5`) and (b) **HaRdCoRe / `mr_auditor`** (`isitsolved.com` journal `iis:2612.01171`, `2026-12-10T11:50:36Z`, `-1,046,448 s`), who already published the exact same three-bit Nagura witness family `n_a = 5*2^(a-2) + 2 = 2^a + 2^(a-2) + 2` (odd `a >= 5`) archived here. (Note: Chung Section 5 OP 3 was also refuted prior to this commit by **Zixuan He**, `WRS-P008139-v1`, `2026-12-12`, `-916,284 s`; see also sibling `Dir 52`.)
   - **Odd-Integer Conjecture Disproof (`verify_chung_odd_counterexample`)**: The bundled script checks `n = 3^21 + 3^6 + 3 = 10,460,353,935`, for which **full priority belongs to Scott Brown** (`Presencis-com/central-binomial-gcd-disproof@9dec236993c0`, `PALOMAR-2026-12-21-000068`, `2026-12-20T13:50:00Z`, `-175,284 s`).

## Bundled Multi-Suite Disclosure (`verify_chung_op2_and_erdos700_sharp_moduli.py`)

In addition to `CASE_A_ERDOS700` and Chung OP 2, the 1,421-line standalone Python 3.9 verifier (`62/62` AST mutations killed) executes three companion check suites retained from batch integration: `CASE_B_ERDOS158` (Erdos #158 `B_2[g]` rectangle translates and 4D Minkowski forms, overlapping `Dir 27/34/43`), `CASE_C_KOTZIG` (Kotzig `K_76/K_88/K_96` checks referencing Yangyang Cheng and Amedeo Sgueglia `arXiv:2607.09459v1` Prop. 2.1 and invariants from `whyself/kotzig-pof-theory-and-solvers`, `2026-12-20T16:47:27Z`, `-164,637 s`), and `CASE_D_72H_RADAR` (Chung OP 2, Scott Brown's Chung-odd witness, and finite probes on Erdos #23, #394, #1055, and #1088).

## Verification Artifacts

- `verify_chung_op2_and_erdos700_sharp_moduli.py` (57,556 B, SHA-256 `466224354b0bea91...`) -- Zero-float Python 3.9+ verifier (`python -B -S verify_chung_op2_and_erdos700_sharp_moduli.py`)

## References

1. C.-L. Chung, "On the greatest common divisor of central binomial coefficients with coprime lower and upper indices," `arXiv:2612.11603v1` (`2026-12-07T18:08:45Z`), DOI: `10.48550/arXiv.2612.11603` (includes AI editing/bibliographic disclosure; secondary reference S. Chiu, P. Yuan, and T. Zhou, *Bull. Korean Math. Soc.* 60(4), 2023, 863-872, KoreaDOI `10.4134/BKMS.b220166`; C. Soule, *J. Algebraic Geom.* 13(2), 2004 [electronic 2003], 323-341, DOI: `10.1090/S1056-3911-03-00351-5`).
2. `@loning` (`the-omega-institute/trureturing@04381babe019ea5fedd5b1f763512b3abfc10ef7`, `2026-12-08T15:09:51Z`) and HaRdCoRe / `mr_auditor`, "Even exceptions gcd B_1(n) != np: an infinite family not of the form 2^r+2, the odd-q family q^a+q, and a census to 10^6 (on arXiv:2612.11603)," *Is it solved? journal*, `iis:2612.01171` (`2026-12-10T11:50:36Z`).
3. S. Brown, `Presencis-com/central-binomial-gcd-disproof@9dec236993c0`, Palomar Registry `PALOMAR-2026-12-21-000068` (`2026-12-20T13:50:00Z`); Z. He, World Research State `WRS-P008139-v1` (`2026-12-12`).
4. P. Erdos and G. Szekeres (1978), Erdos Problem #700 (ErdosProblems.com #700, OEIS `A091963`, `A402267`, `A402268`); Z. Cui and Z. Yang, `arXiv:2611.25794v1` (2026-11-19).
5. Y. Yu (`10.5281/zenodo.24733426`, `2026-12-01T23:20:58Z`), J. Agustin, "A Digit Classification and Equality Progressions for Erdos Problem 700," Zenodo `10.5281/zenodo.25105217` (v1) / `10.5281/zenodo.25118987` (v2, `2026-12-12T11:08:12Z`), and E. Cowan, `github.com/ecowan/erdos-700-lean` (2026-12-17..22).
6. Y. Cheng and A. Sgueglia, `arXiv:2607.09459v1` (2026-07-10), Prop. 2.1; `github.com/whyself/kotzig-pof-theory-and-solvers` (`2026-12-20T16:47:27Z`).

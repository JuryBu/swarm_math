# Complete Resolution of Kalita-Saikia (arXiv:2612.30858v1) Conjecture 6.1 on k-Colored Overpartition Differences (Pure-Init Lean 4.34.1)

> **External Priority & Preemption Disclosure**: Prior to commit `8477fc2e88f5` (`2026-12-23T18:49:01Z`), Conjecture 6.1 of Gitartha Kalita and Manjil P. Saikia (`arXiv:2612.30858v1`, 18 December 2026) was already resolved independently by two public preprints: (1) **Lluis Eriksson**, AIRR working paper `ARR-2026-1Z4T93JHVG8MYA1J` (`2026-12-21T15:01:06Z` / deposit `15:02:13Z`, `-186,475 s` / `-186,408 s` earlier, proving both clauses, modulus sharpness, and the mod-`2^(nu_2(k)+5)` classification covering all `4 | k`, with core algebraic lemmas in Lean 4.36.0); and (2) **Haijun Li**, `arXiv:2612.39719v1` (`2026-12-23T18:44:39Z`, `-262 s` earlier). We claim **no external mathematical priority** on resolving Conjecture 6.1; this directory is retained as an independent, self-contained 37-module (`2,015`-declaration) zero-Mathlib pure-`Init` Lean 4.34.1 formalization constructed end-to-end from signed Ferrers overpartition tuples (`Ferrers.signed_tuples`). See also subsequent repository extensions `Dir 132`, `Dir 174`, and `Dir 262`.

- **Target Problem**: Gitartha Kalita and Manjil P. Saikia, *On the Parity Bias of Missing Integers in Overpartition k-Tuples*, `arXiv:2612.30858v1` (18 December 2026), Conjecture 6.1 (congruences modulo 32 and modulo 128 for the missing-integer parity-bias difference `M_k(4N) - M_k(N)` across positive integers `k, N`).
- **Classification**: Open Problem (Complete All-`k, N` Resolution of Both Clauses + Strengthened Part 2 for Every `4 | k` + Sharpness Witnesses Proving Neither Modulus Can Be Uniformly Doubled -- Independent Clean-Room Audit + End-to-End Pure-Init Lean 4.34.1 Machine Verification).
- **Formal Verification**: Self-contained pure-Init Lean 4.34.1 archive (`packages: []`, 37 math modules / 5,098 lines, 2,015 declarations including 1,100 private declarations, `forbidden = 0`, using at most `propext` and `Quot.sound`, ZERO `Classical.choice`, ZERO `sorry`, ZERO `._unsafe_rec`, 37/37 `leanchecker` kernel replay, 36/36 physical Lean source mutations rejected at their intended declarations, 2/2 private-axiom canaries rejected, external read-only consumer passed, fake-contract negative control `rc = 1`, native Windows bare CP936 verified `66.75s rc=0 stderr=""`, sentinel `KALITA_SAIKIA_CONJ61_VERIFIED`).

## Main Theorems Certified in Pure-Init Lean 4.34.1

All public theorems are stated directly for the original signed overpartition tuple coefficient `M k n` (`Ferrers.signed_tuples` proves `Ferrers.weight (Ferrers.tuples k n) = M k n`) with zero numerical search bounds on `k` or `N` and zero unproved representation-number axioms:

1. **Clause 1 (`KalitaSaikia.conjecture_6_1_part1`)**: For all positive integers `k, N` with `k = 1 (mod 4)` and `N = 3` or `5 (mod 8)`,
   $$32 \mid \bigl(M(k, 4N) - M(k, N)\bigr).$$
2. **Strengthened Clause 2 (`KalitaSaikia.conjecture_6_1_part2_generalized`)**: For all positive integers `k, N` with `4 | k` and `N = 5 (mod 8)`,
   $$128 \mid \bigl(M(k, 4N) - M(k, N)\bigr).$$
3. **Original Clause 2 (`KalitaSaikia.conjecture_6_1_part2_original`)**: Immediate corollary for all positive integers `k = 4 (mod 8)` and `N = 5 (mod 8)`.
4. **Modulus Sharpness Witnesses (`part1_sharp_mod32`, `part2_sharp_mod128`)**: Neither congruence modulus can be uniformly doubled over the stated residue classes: at `(k, N) = (1, 5)`, `M(1, 20) - M(1, 5) = 224` is not divisible by `64`; at `(k, N) = (12, 5)`, `M(12, 20) - M(12, 5) = 178416322944` is not divisible by `256`.

## Proof Overview (End-to-End Formalized Without Mathlib)

- **Gauss Theta & Triangular Products (`Gauss.theta_square`, `Triangular.psi_cleared`, `F_eq_TC`)**: Stabilizes centered finite q-binomial Gaussian rectangles via q-Pascal recurrences to prove both the bilateral Jacobi triple product and `T = 1 + 2P`, `E(q)psi(q) = E(q^2)^2`, and the exact generating factorization `F = T * C`.
- **Single Cleared Lambert Kernel, Three Specializations (`Moments`, `OddCounts`, `Binary`, `Octic`)**: Reindexes finite-support bilateral convolutions to derive `[q^m]psi^4 = sigma(2m + 1)` (four odd squares), and evaluates the same cleared kernel at `y = -1` and `y = i` (via Gaussian integer real parts with 4-periodic weights) to obtain exact odd-index binary-form identities retaining axis contributions (`N = 1` not dropped).
- **Division-Free Integer Newton Lifting (`Newton.integer_newton`, `correction_mod64`, `correction_mod128`)**: Tracks `2 e_2 = e_1^2 - p_2` and factor fourth powers modulo `128` over `Int` (never dividing by `2` in a modular ring) to lift scalar base cases `k = 1, 5` (Part 1) and the four-color base `k = 4` (Part 2) unconditionally to all `k = 1 (mod 4)` and all `4 | k`.

## Included Files

- `KalitaSaikiaConj61_Lean4.tar.gz` (82,372 B, SHA-256 `6eca79a394dd0348d8bc3627910cb33b57c866abac399c47b8d555a9b1e69df4`) -- Self-contained pure-Init Lean 4.34.1 verification archive (`tar -xzf KalitaSaikiaConj61_Lean4.tar.gz` then `python -B -S tools/Accept.py`).
- `verify_kalita_saikia_conj61_lean4.py` (8,818 B, SHA-256 `3c49416f7cb656655f1ea3e636de1f2c505b716a3a40c156586f5a0d8de51fec`) -- Zero-float deterministic Python 3.9+ standalone verifier (`11,584` exact coefficient slots for `k = 1..64, n = 0..180` cross-checked against an independent integer logarithmic-derivative recurrence, `288` primary domain witnesses, 6 production functions with `12/12` `CheckError`-killed source mutations; `python -B -S verify_kalita_saikia_conj61_lean4.py`).

## Native Windows Verification Receipt

- `python -B -S tools/Accept.py` (`PYTHONUTF8=0`, `LEAN_NUM_THREADS=1`, Lean `v4.34.1`, Windows Python 3.9): `66.75s rc=0 stderr=""`, stdout `271 B` (SHA-256 `8746b9ee839eed3da0c479d06d3bfb1e7c1a642d3cee893e91dd451a4a90457d`, byte-identical to Linux baseline), `PRE/POST SHA256SUMS 45/45 bad=0`, `37/37` kernel replay, `2,015` declarations (`1,100` private, `forbidden=0`), `2/2` canaries, `36/36` physical Lean mutations rejected, fake contract `rc=1`, external read-only consumer passed, sentinel `KALITA_SAIKIA_CONJ61_VERIFIED`.
- `verify_kalita_saikia_conj61_lean4.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `257 B` stdout (SHA-256 `bf1afb90d17226060d012d64a5bea40bf218dbdfac49f29267b91fe1851ed54c`), `rc=0`, `stderr=""`.

## References

1. Gitartha Kalita and Manjil P. Saikia, *On the Parity Bias of Missing Integers in Overpartition k-Tuples*, arXiv:2612.30858v1 [math.NT], 18 December 2026. https://arxiv.org/abs/2612.30858
2. Lluis Eriksson, *Resolution of the Kalita-Saikia 4N-Congruence Conjecture and Complete Mod-2^(alpha+5) Classification of Overpartition k-Tuple Missing-Integer Parity Biases*, AIRR Working Paper `ARR-2026-1Z4T93JHVG8MYA1J` (v1), 21 December 2026 (15:02:13 UTC). https://airr.science/papers/ARR-2026-1Z4T93JHVG8MYA1J/
3. Haijun Li, *Proof of a conjecture on missing integers in overpartition k-tuples*, arXiv:2612.39719v1 [math.NT], 23 December 2026 (18:44:39 UTC). https://arxiv.org/abs/2612.39719
4. Bipul Kumar Sarmah and Gitartha Kalita, *Higher 2-adic Congruences for the parity bias of missing Integers in Overpartitions*, arXiv:2612.14686v1 [math.NT], 9 December 2026. https://arxiv.org/abs/2612.14686
5. Sylvie Corteel and Jeremy Lovejoy, *Overpartitions*, Transactions of the American Mathematical Society 356(4) (2004), 1623-1635. https://doi.org/10.1090/S0002-9947-03-03328-2
6. Subhash Chand Bhoria, Pramod Eyyunni, and Subhrangsu Santra, *On the number of missing integers in partitions*, International Journal of Number Theory (2026), 1-19. https://doi.org/10.1142/S1793042126501496
7. Michael D. Hirschhorn, *The number of representations of a number by various forms*, Discrete Mathematics 298(1-3) (2005), 205-211. https://doi.org/10.1016/j.disc.2004.08.045
8. Michael D. Hirschhorn, *The Power of q: A Personal Journey*, Developments in Mathematics, vol. 49, Springer, Cham (2017). https://doi.org/10.1007/978-3-319-57762-3
9. Zixuan He, *Missing-size partition parity: higher congruences and colored cancellation*, WorldResearchState `WRS-P007632-v1`, 12 December 2026. https://worldresearchstate.com/research/papers/WRS-P007632/v/1/

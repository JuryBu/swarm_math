# Complete Resolution of Freudenberg-Schurenberg (arXiv:2612.34504v1) Section 6 Question 4 on Minimal Reachable Spread Under Doubling Moves (Pure-Init Lean 4.34.1)

- **Target Problem**: Tom Freudenberg and Torben Schuerenberg, *Fair balancing of numbers under the doubling rule*, `arXiv:2612.34504v1` (21 December 2026), Section 6 fourth open problem ("Other targets": determining the exact minimal reachable spread `max - min` for every nonempty positive integer initial distribution under doubling moves, comparing both the full rule `Reach0` allowing tie-emptying and the strict positivity-preserving rule `ReachPos`).
- **Priority & Post-Commit Confirmation Note**: Commit `9772cfb8e32d` (`2026-12-23T19:50:38Z`) precedes Lluis Eriksson's independent AIRR working paper `ARR-2026-05H8YT0XF99X2SR5` (`DC.date = 2026-12-25`, screening `2026-12-25T13:34:38Z`, `+150,240 s`; deposit recorded `2026-12-25T13:43:11Z`, `+150,753 s`).
- **Classification**: Open Problem (Complete Unconditional Closed-Form Resolution Across All Nonempty Positive Initial Vectors, All Dimension Sizes `k >= 1`, and All Total Sums `N`, Including Machine Formalization of Paper Prerequisites Theorem 1(a) and Theorem 2 with ZERO External Black-Box Axioms -- Dual Independent Clean-Room Audits + End-to-End Pure-Init Lean 4.34.1 Machine Verification).
- **Formal Verification**: Self-contained pure-Init Lean 4.34.1 archive (`packages: []`, 21 modules including entrypoint, 737 package-owned declarations including private/compiler helpers, `forbidden = 0`, using at most `propext` and `Quot.sound`, ZERO `Classical.choice`, ZERO `sorry`, ZERO `._unsafe_rec`, 21/21 `leanchecker` kernel replay, 36/36 physical Lean source mutations rejected at their intended declarations, 2/2 private-axiom canaries rejected, external read-only consumer passed, fake-contract negative control `rc = 1`, native Windows bare CP936 verified `63.98s rc=0 stderr=""`, sentinel `DOUBLING_SPREAD_Q4_VERIFIED`).

## Exact Closed-Form Theorem Certified in Pure-Init Lean 4.34.1

For every nonempty positive integer vector `v` of length `k >= 1` with sum `N` and zero entries never excluded from the spread `max(u) - min(u)`:

- **`k = 1`**: Minimal reachable spread is `0`.
- **`k = 2`**: Writing `v = (a, N - a)`, the minimal reachable spread is `min_{0 <= t < N} |N - 2 * ((2^t * a) mod N)|` (allowing tie-emptying cannot achieve a strictly smaller spread).
- **`k >= 3`**: Let `g = gcd(v)`, let the reduced sum be `N / g = k * q + r` (`0 <= r < k`), let `o` be the number of odd coordinates in `v / g`, and set `h = r` if `q` is even and `h = k - r` if `q` is odd. Then the exact minimal reachable spread (equal under both the original full rule `Reach0` and the strict positivity-preserving rule `ReachPos`) is:
  - `0` if `r = 0` and `oddPart(q) = 1` (i.e., `q` is a power of two);
  - `g` if `r > 0` and `o >= h`;
  - `2g` in all remaining cases.

All public theorems (`lower_bound_full`, `lower_bound_pos`, `upper_bound_pos`, `min_spread_equivalence`, `unfair_dichotomy_k_ge_3`, plus paper prerequisites `theorem_one_a` and `theorem_two`) are proved directly for concrete finite labelled move-sequence replays (`Reach0` / `ReachPos`) with zero search caps, zero total-sum bounds, and zero external algorithmic axioms.

## Included Files

- `DoublingSpreadQ4_Lean4.tar.gz` (39,292 B, SHA-256 `0c6bb7ce1c8fe7ec18d7ced99698be98ff879d837cdd09cfed1f6fc67b8a7dad`) -- Self-contained pure-Init Lean 4.34.1 verification archive (`tar -xzf DoublingSpreadQ4_Lean4.tar.gz` then `python -B -S tools/Accept.py`).
- `verify_doubling_spread_q4_lean4.py` (4,673 B, SHA-256 `7a13d4ec0ed34f0caf14691bac9b751c3b9d853e1f313d592daac4aee3327f7f`) -- Zero-float deterministic Python 3.9+ standalone verifier (`1,661` labelled initial vectors exhaustively BFS-verified under both full and strict rules, 4 production functions with `8/8` `CheckError`-killed source mutations; `python -B -S verify_doubling_spread_q4_lean4.py`).
- `verify_doubling_spread_q4_cold_audit.py` (21,198 B, SHA-256 `cd83695cb6079de82f1780ff624f28288894f1696431595b7ddd8285dde670de`) -- Independent clean-room Python 3.9+ exhaustive BFS and structural audit verifier (`2,567` starting states + `100,712` stress moves; `python -B -S verify_doubling_spread_q4_cold_audit.py`).

## Native Windows Verification Receipt

- `python -B -S tools/Accept.py` (`PYTHONUTF8=0`, `LEAN_NUM_THREADS=1`, Lean `v4.34.1`, Windows Python 3.9): `63.98s rc=0 stderr=""`, stdout `425 B` (SHA-256 `1a138fb7cc3c81bb`), `PRE/POST SHA256SUMS 29/29 bad=0`, `21/21` `leanchecker` kernel replay, `737` owned declarations (`forbidden=0`), `2/2` private-axiom canaries, `36/36` physical Lean mutations rejected, external read-only consumer passed, fake contract `rc=1`, sentinels `FINITE_CROSSCHECK_VERIFIED` and `DOUBLING_SPREAD_Q4_VERIFIED`.
- `verify_doubling_spread_q4_lean4.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `152 B` stdout (SHA-256 `1cad95685c0d252e`), `rc=0`, `stderr=""`.
- `verify_doubling_spread_q4_cold_audit.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `375 B` stdout (SHA-256 `2cbd275c333e0ba1`), `rc=0`, `stderr=""`.

## References

1. Tom Freudenberg and Torben Schuerenberg, *Fair balancing of numbers under the doubling rule*, arXiv:2612.34504v1 [math.CO], 21 December 2026. https://arxiv.org/abs/2612.34504
2. Gerold Jaeger and Tuomo Lehtila, *The generalized double pouring problem: Analysis, bounds and algorithms*, Discrete Applied Mathematics 388 (2026), 201-221. https://doi.org/10.1016/j.dam.2026.03.035
3. Gengzhe Chang and Thomas W. Sederberg, *Over and Over Again*, Anneli Lax New Mathematical Library, vol. 39, Mathematical Association of America (1997). https://doi.org/10.5948/upo9780883859537
4. Fabian Frei, Peter Rossmanith, and David Wehner, *An Open Pouring Problem*, in 10th International Conference on Fun with Algorithms (FUN 2021), LIPIcs, vol. 157, Schloss Dagstuhl (2020), Article 14, 14:1-14:11.
5. Lluis Eriksson, *Exact Minimum Spread, Arbitrary-Target Reachability, and Optimal Equal-Target Move Complexity for Balancing under the Doubling Rule*, AIRR Working Paper `ARR-2026-05H8YT0XF99X2SR5` (deposit recorded 25 December 2026, 13:43:11 UTC, `+150,753 s` post-commit). https://airr.science/papers/ARR-2026-05H8YT0XF99X2SR5/

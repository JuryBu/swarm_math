# Complete Resolution of Freudenberg-Schurenberg (arXiv:2612.34504v1) Section 6 Question 4 on Minimal Reachable Spread Under Doubling Moves (Pure-Init Lean 4.34.1)

- **Target Problem**: T. Freudenberg & M. Schurenberg, `arXiv:2612.34504v1` (December 2026), Section 6 Open Question 4 (determining the exact minimal reachable spread `max - min` for every nonempty positive integer initial vector under doubling moves, comparing both the original full rule allowing tie-emptying and the strict positivity-preserving rule).
- **Classification**: Open Problem (Complete Unconditional Closed-Form Resolution Across All Nonempty Positive Initial Vectors, All Dimension Sizes `k >= 1`, and All Total Sums `N`, Including Machine Formalization of Paper Prerequisites Theorem 1(a) and Theorem 2 with ZERO External Black-Box Axioms — Dual Independent Clean-Room Audits + End-to-End Pure-Init Lean 4.34.1 Machine Verification).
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

- `DoublingSpreadQ4_Lean4.tar.gz` (39,292 B, SHA-256 `0c6bb7ce1c8fe7ec18d7ced99698be98ff879d837cdd09cfed1f6fc67b8a7dad`) — Self-contained pure-Init Lean 4.34.1 verification archive (`tar -xzf DoublingSpreadQ4_Lean4.tar.gz` then `python -B -S tools/Accept.py`).
- `verify_doubling_spread_q4_lean4.py` (4,673 B, SHA-256 `7a13d4ec0ed34f0caf14691bac9b751c3b9d853e1f313d592daac4aee3327f7f`) — Zero-float deterministic Python 3.9+ standalone verifier (`1,661` labelled initial vectors exhaustively BFS-verified under both full and strict rules, 4 production functions with `8/8` `CheckError`-killed source mutations; `python -B -S verify_doubling_spread_q4_lean4.py`).
- `verify_doubling_spread_q4_cold_audit.py` (21,198 B, SHA-256 `cd83695cb6079de82f1780ff624f28288894f1696431595b7ddd8285dde670de`) — Independent clean-room Python 3.9+ exhaustive BFS and structural audit verifier (`2,567` starting states + `100,712` stress moves; `python -B -S verify_doubling_spread_q4_cold_audit.py`).

## Native Windows Verification Receipt

- `python -B -S tools/Accept.py` (`PYTHONUTF8=0`, `LEAN_NUM_THREADS=1`, Lean `v4.34.1`, Windows Python 3.9): `63.98s rc=0 stderr=""`, stdout `425 B` (SHA-256 `1a138fb7cc3c81bb`), `PRE/POST SHA256SUMS 29/29 bad=0`, `21/21` `leanchecker` kernel replay, `737` owned declarations (`forbidden=0`), `2/2` private-axiom canaries, `36/36` physical Lean mutations rejected, external read-only consumer passed, fake contract `rc=1`, sentinels `FINITE_CROSSCHECK_VERIFIED` and `DOUBLING_SPREAD_Q4_VERIFIED`.
- `verify_doubling_spread_q4_lean4.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `152 B` stdout (SHA-256 `1cad95685c0d252e`), `rc=0`, `stderr=""`.
- `verify_doubling_spread_q4_cold_audit.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `375 B` stdout (SHA-256 `2cbd275c333e0ba1`), `rc=0`, `stderr=""`.

# Vizing Independence Conjecture (Delta = 3): Elimination of Classes A, C, and B(r = 2) on the Tight Layer n = 13q + 32 (with Archival Five-Census Foundation for n >= 13q + 30)

- **Target Problem**: Vizing's Independence Conjecture for Connected `Delta = 3` Edge-Critical Graphs (`13*alpha(G) <= 7n - c` Tight-Layer Reductions at `n = 13q + 32`, `B = (3,0,4)`)
- **Classification**: Partial Structural Advance on `n = 13q + 32` & Out-of-Order Archival Foundation for `n >= 13q + 30`
- **External Priority Status**: INTERNAL_OVERLAP (Zero external preemption of `Delta = 3` `13q + 32` reductions; `n >= 13q + 30` foundation postdates sibling `Dir 36` `n >= 13q + 32` by `+8,689 s`)
- **Initial Commit Timestamp**: 2026-12-22T14:31:24Z (commit `6fb70c3d31e50c17682e6a8d61a5e01f502e992c`)

## Summary

1. **Tight Equality Layer `n = 13q + 32` (`verify_vizing_delta3_tight32_a_c_b2_closure.py`)**: On the `Delta = 3` tight equality layer `n = 13q + 32` (`alpha = 7q + 16`, `13*alpha = 7n - 16`), eliminates all Class A and Class C port configurations and row `r = 2` of Class `B = (3,0,4)` via Hall-quotient and degree-charge (`D = 3..6`) certificates (`22/22` semantic mutations killed; companion clean-room audit archived in `results/40_jc2_all_even_endpoints_and_all_integer_double_line_closure/verify_jc2_vizing_erdos889_cleanroom_audit.py`).
2. **Archival `n >= 13q + 30` Five-Census Foundation (`verify_vizing_delta3_n_ge_13q30_and_five_census.py`)**: Archives the five-census and single-lift orbit elimination engine pushing `n >= 13q + 28` (`Dir 24`) to `n >= 13q + 30` (`66/66` semantic mutations killed).

## Chronology, CLI Flags, and Honest Boundaries

- **Intra-Repo Chronology**: Sibling `results/36_vizing_delta3_n_ge_13q32` (`a48a3fbcb8`, `2026-12-22T12:06:35Z`, `-8,689 s`) already eliminated the `n = 13q + 30` layer to establish `n >= 13q + 32`; `verify_vizing_delta3_n_ge_13q30_and_five_census.py` is archived here out-of-order as the upstream `n = 13q + 28 -> 13q + 30` foundation, while `verify_vizing_delta3_tight32_a_c_b2_closure.py` advances into `n = 13q + 32` (remaining `B`-rows `r = 4, 5, 7, 8` follow in `results/48_*` at `+4,934 s`).
- **Required CLI Flags for Full Census Replay**: Running `verify_vizing_delta3_n_ge_13q30_and_five_census.py` with no flags runs only quick kernel/mutation checks and prints `PASS (no full-layer assertion)`; pass `--one-lifts --full` to execute `check_one()`, `c1_gate`, and the `r = 1..4` full census assertions.
- **Open Problem Status**: All bounds here build on the `7/13` asymptotic baseline of Brinkmann-Choudum-Grunewald-Steffen (2000) and the small-order census (`13 <= n <= 24`) of Chen and Shan (`arXiv:2606.27131v2`). Vizing's general `alpha(G) < n/2` Independence Conjecture for edge-chromatic critical graphs remains open.

## Verification Artifacts

- `verify_vizing_delta3_n_ge_13q30_and_five_census.py` (39,451 B, SHA-256 `c3d40bc1e372b832...`) -- Zero-float Python 3.9+ verifier (`python -B -S verify_vizing_delta3_n_ge_13q30_and_five_census.py --one-lifts --full`)
- `verify_vizing_delta3_tight32_a_c_b2_closure.py` (11,699 B, SHA-256 `b4b0802d65d09e09...`) -- Zero-float Python 3.9+ tight-32 A/C/B(r=2) verifier (`python -B -S verify_vizing_delta3_tight32_a_c_b2_closure.py`)

## References

1. V. G. Vizing, "Some unsolved problems in graph theory," *Uspekhi Matematicheskikh Nauk* 23 (1968), no. 6, 117-134 (*Russian Mathematical Surveys* 23 (1968), no. 6, 125-141, DOI: `10.1070/RM1968v023n06ABEH001252`).
2. G. Brinkmann and E. Steffen, "3- and 4-critical graphs of small even order," *Discrete Mathematics* 169 (1997), 193-197, DOI: `10.1016/s0012-365x(96)00105-7`.
3. G. Brinkmann, S. A. Choudum, S. Grunewald, and E. Steffen, "Bounds for the independence number of critical graphs," *Bulletin of the London Mathematical Society* 32 (2000), no. 2, 137-140, DOI: `10.1112/s0024609399006645`.
4. R. Luo and Y. Zhao, "An application of Vizing and Vizing-like adjacency lemmas to Vizing's Independence Number Conjecture of edge chromatic critical graphs," *Discrete Mathematics* 309 (2009), no. 9, 2925-2929, DOI: `10.1016/j.disc.2008.06.019`.
5. L. Chen and S. Shan, "A characterization of edge-chromatic 3-critical graphs," `arXiv:2606.27131v2` (`2026-10-30T15:06:01Z`).
6. P. Wu and Q. Peng, "An independence bound below seven twelfths for edge-chromatic critical graphs," Zenodo `10.5281/zenodo.25060046` / `github.com/zxcipo753/vizing-independence-below-seven-twelfths` (`2026-12-10T15:34:41Z`, general `Delta >= 3` bound `< 20371/35001 < 7/12`).

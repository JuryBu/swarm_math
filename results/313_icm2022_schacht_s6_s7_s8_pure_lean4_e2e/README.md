# Pure `Init` Lean 4.34.1 Kernel Certification of the Exact Finite-Palette Turan Optimum for All Three Ordered Stars $S_6, S_7, S_8$ ($13/25, 7/12, 31/49$) — Dual-Platform Verified (Linux x86_64 & Native Windows x64) (ICM 2022 Mathias Schacht, Problem 3.4)

## Target Problem & Exact Scope

**Mathias Schacht (ICM 2022 Plenary Lecture, *Restricted problems in extremal combinatorics*, Proc. ICM 2022 Vol. 6, pp. 4646–4658, DOI `10.4171/ICM2022/193`, Problem 3.4 [PDF p. 5, p. 4649]: Uniform Turan Densities of 3-Uniform Stars $S_k$)**:
Using Lamaison's palette characterization, the uniform Turan density $\pi_{\therefore}(S_k)$ of the $3$-uniform star $S_k$ (equivalently ordered $k$-star in $3$-graphs) reduces to the supremum of the cubic density of finite color palettes avoiding every ordered $S_k$-realization.

*(Exact scope & boundary: This frozen Lean 4.34.1 archive certifies **unconditionally in the Lean kernel, using ONLY core `Init` (zero Mathlib, zero `sorry`, zero custom `axiom`, zero `unsafe`, zero `._unsafe_rec`, zero `native_decide`, zero `@[extern]`, `BLACKBOX_FIELDS = 0`)**, the complete finite-palette optimality theorems `Stars.exact6`, `Stars.exact7`, and `Stars.exact8`:
- Every finite $S_6$-free palette has equal-weight (and arbitrary nonnegative rational-weighted) cubic density $\le 13/25$, sharply attained by `modPalette 5` ($65$ ordered allowed triples);
- Every finite $S_7$-free palette has cubic density $\le 7/12$, sharply attained by `modPalette 6` ($126$ ordered allowed triples);
- Every finite $S_8$-free palette has cubic density $\le 31/49$, sharply attained by `modPalette 7` ($217$ ordered allowed triples).
The main theorems impose NO positive-support hypothesis, NO extremizer-existence hypothesis, and NO external KKT/box-certificate axioms; all finite sampling reciprocal bounds, rectangle missing-arc deductions, zero-mean transfer identities, 8-mask tangent-plane box closures across $2{,}038 + 72 + 14 = 2{,}124$ closed dyadic leaves, clone amplification, and zero-weight pruning are formally proved end-to-end. The kernel boundary is the finite-palette side of Lamaison's equivalence; general hypergraph sequence uniform densities are not formalized inside this archive and should be cited separately via Lamaison's theorem.)*

## Kernel Interface (`namespace Stars`)

```lean
def PaletteOptimum (k : Nat) (u : Rat) : Prop :=
  (∀ P : Palette, BadPalette k P → density P ≤ u) ∧ ∃ P : Palette, BadPalette k P ∧ density P = u

theorem exact6 : PaletteOptimum 6 (13/25)
theorem exact7 : PaletteOptimum 7 (7/12)
theorem exact8 : PaletteOptimum 8 (31/49)
```

Also formally certified with identical transitive axioms `{Classical.choice, Quot.sound, propext}`: `upper6/7/8`, `attain6/7/8`, `weighted6/7/8`, `positive6/7/8`, and `real6/7/8` (rational Cauchy limsup formulation without real-completeness axioms).

## Frozen Archive & Certificate Tree Inventory

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `SchachtP34_S6S7S8_Lean4_E2E.tar.gz` | 163,431 | `013c2945ab3749a0edf5bca70f175abd5fd83d991c7f663df20b7ed4a0906bc1` |
| `verify_schacht_s6_s7_s8_lean4_e2e.py` | 12,291 | `21e960435c05bbde418062307a70b0a48e06907f88b89f430bff4601fcd86698` |
| `certificates/S6.tree` (2,038 leaves, depth 29) | 4,075 | `c61ebe65d223000060df580505d02c87885385c5e42cb6558fc9d0a171364430` |
| `certificates/S7.tree` (72 leaves, depth 17) | 143 | `94882fdfc084d7993faa10e668b2cfe4d7c33eb366aad7221919217b681ab778` |
| `certificates/S8.tree` (14 leaves, depth 10) | 27 | `f37ffb0b74acaeb4561daa117d27294115610006d0d5e8f4b87700f474e76dcc` |

- **Production Lean 4.34.1 modules**: **101** modules (0 Mathlib imports; pure `Init` + package-internal imports only).
- **Kernel environment ownership scan**: **4,547** project-owned declarations (including **72** private declarations), **0** forbidden axioms, **0** `unsafe`, **0** `._unsafe_rec`, **`BLACKBOX_FIELDS = 0`**, **2,695** allowed `Classical.choice` references.
- **Physical source-level negative controls**: **31 / 31** semantic proof-body mutations rejected strictly inside the mutated theorem by the Lean 4.34.1 kernel (syntax/timeout/missing-name failures rejected).

## Dual-Platform Cold Verification Receipts (Linux x86_64 & Native Windows x64)

Both platforms unpacked the byte-identical archive into clean temporary directories (no pre-existing `.lake`), ran full `lake build --no-cache --wfail` (103 jobs, **0 warnings**), official `lake env leanchecker -v` replay on all **101 / 101** modules, full kernel environment ownership audit, and all **31 / 31** physical source mutations under both `-B -S` (`normal`) and `-B -S -O` (`optimized`) Python modes (Windows tested natively under bare `CP936`, `PYTHONUTF8=0`, without manually setting `ELAN_TOOLCHAIN`, `SCHACHT_THREADS=1`):

| Evidence Artifact | Bytes | Linux x86_64 SHA-256 (`-B -S` = `-B -S -O`) | Native Windows x64 SHA-256 (`-B -S` = `-B -S -O`) | Match |
|---|---:|---|---|---|
| `stdout` (`stderr = 0 B`) | 277 | `d5f89fc8b71d467cbc507815ed3d495c781247daf17fa3a5a5b93e2672725271` | `d5f89fc8b71d467cbc507815ed3d495c781247daf17fa3a5a5b93e2672725271` | Exact byte-for-byte |
| `owners.log` (`cr = 0`, 4,547 decls) | 282,116 | `629f24aa2994348a9cf969581606c111a74d26f1e2b72659712c9ee94d1a519d` | `629f24aa2994348a9cf969581606c111a74d26f1e2b72659712c9ee94d1a519d` | Exact byte-for-byte |
| `mutations.json` (31 / 31 killed) | 7,288 | `8844aab89b427636ca98f91875fd7b27162d61b51a66dd67b66e2aefeb9dfdf6` | `8844aab89b427636ca98f91875fd7b27162d61b51a66dd67b66e2aefeb9dfdf6` | Exact byte-for-byte |
| `replay.log` (sorted 101 / 101 lines) | 2,602 | `21acf0f3c540743e10e67269f81199cfd4ac551a597af7283787200048f19d10` | `21acf0f3c540743e10e67269f81199cfd4ac551a597af7283787200048f19d10` | Exact set & byte count |

*(Unsorted `replay.log` differs solely in worker-sharded line order between Linux `7dafe59f...` and Windows `SCHACHT_THREADS=1` `439eb46d...`; both contain the exact same 101 lines of 2,602 bytes with identical sorted SHA-256 `21acf0f3c540743e10e67269f81199cfd4ac551a597af7283787200048f19d10`. Total dual-mode runtime on native Windows: `normal` 660.5s + `optimized` 591.2s = 1,252.4s; `rc = 0`, `stderr = 0 B`, `0` warnings.)*

Exact verified stdout (277 bytes, identical on Linux and Windows):

```text
Lean 4.34.1; cold build, module positives and kernel replays 101
Owned declarations 4547 private 72
Forbidden 0; unsafe_rec 0; BLACKBOX_FIELDS=0
Physical source mutations rejected 31
S6 2038 depth29; S7 72 depth17; S8 14 depth10; 2124 closed leaves
R26_A855_FINITE_PALETTE_E2E
```

## Independent Verification Commands

1. **Full Lean 4.34.1 cold build + official `leanchecker` replay + 31 physical source mutations** (requires Lean 4.34.1 `lean`, `lake`, `leanchecker` on `PATH`):
   ```text
   python -B -S verify_schacht_s6_s7_s8_lean4_e2e.py SchachtP34_S6S7S8_Lean4_E2E.tar.gz normal
   python -B -S -O verify_schacht_s6_s7_s8_lean4_e2e.py SchachtP34_S6S7S8_Lean4_E2E.tar.gz optimized
   ```
2. **Instant zero-dependency archive & tree integrity verifier** (runs in `< 1s` without Lean installed, checking exact archive/verifier SHA-256, pure-`Init` & zero-forbidden-token audit across all 101 `.lean` sources, exact binary tree leaf/depth parsing for `S6/S7/S8`, and 6 source-level semantic mutations):
   ```text
   python -B -S verify_schacht_s6_s7_s8_archive_integrity.py
   ```

## Priority & Attribution Note

**Target Problem & Bibliographic Correction**: Mathias Schacht, *"Restricted problems in extremal combinatorics"*, *Proceedings of the International Congress of Mathematicians 2022* (EMS Press, 2023), Vol. 6, pp. 4646–4658, DOI `10.4171/ICM2022/193`, **Problem 3.4** (PDF p. 5, proceedings p. 4649: uniform Turán densities $\pi_{\therefore}(S_t)$ of $3$-uniform stars $S_t$ for $t \ge 4$; *erratum*: an earlier header wrote "Problem 3.7", which on PDF p. 6 instead concerns complete $3$-graphs $K_t^{(3)}$), together with **Hao Lin and Wenling Zhou**, *"Turán density of stars in uniformly dense hypergraphs"*, `arXiv:2510.12576v2` (2026-05-07), **Conjecture 5.1** ($4 \le k \le 8$). Reduction from hypergraph uniform Turán density to finite palettes uses **Ander Lamaison**, *"Palettes determine uniform Turán density"*, `arXiv:2408.09643v1` (2024-08-19), Theorem 1.1. Related finite-palette endpoint results referenced in the bundled audit report (`arXiv:2606.03520v2`, 2026-07-15) are due to **Jiangdong Ai, Bin Chen, Ming Chen, Zilong Yan, and Tianxiao Zhao**. (Internal lineage: builds on `results/205_*` and `results/214_*`; tracked as open with 0 external solutions on MathDB `#370963` / `oa61123c229d` and ColdHarvest `#113130`.)

# F02 Verification Bundle: Restricted-Killing-Radical Triple Massey Obstructions and Exact dim TC = 17 on SL_4(4_1)

## Artifact Manifest (Exact On-Disk SHA-256)

| File | Bytes | SHA-256 |
|---|---:|---|
| `verify_f02_sl4_massey_kuranishi.py` | 23205 | `153b85fe7efc7202a748c121a2fe46f3829d9d48d8b757495137c4285ce47f20` |
| `verify_f02_second_proof_dim17.py` | 54104 | `7e42dee0e6b7a4b05ba04504441c76d077323880891ea2c9e8be7b31a81c47a1` |
| `F02MasseyLean4_r2.tar.gz` | 20968 | `2b122be430772028feaff11839b97c005cd16f2e8bc7757a0d5243435478fcb6` |
| `verify_receipt_F02MasseyLean4_r2.json` | 16905 | `21b840e42f8563e5a2d09ffe2008894241b0df9150e667ea976d0946d83a3a95` |

## Python Dual-Mode Stdlib Verification (`-B -S` and `-B -S -O`)

Both Python verifiers use strictly the Python standard library (`fractions.Fraction`, zero external packages, zero floats, zero `assert`, zero binary true-division AST nodes, pure ASCII with LF endings, rejecting any CLI argument with `CLI_USAGE` and exit code `2`). Both were executed under both Python 3.9 and Python 3.12 in normal (`-B -S`) and optimized (`-B -S -O`) modes, producing byte-identical LF stdout and `0` bytes stderr across all four runs:

1. `python -B -S verify_f02_sl4_massey_kuranishi.py` (and with `-O`):
   - Exit code: `0`, stderr: `0` bytes, stdout: `4301` bytes, stdout SHA-256: `58625a11d6840fb780debc7afbf641378874f0384c15997ee5b72bfedc62fcf5`.
   - Verifies Proof I (`W1..W4`, `19/19` polar cycles, `0/912` gauge pairings, `126`-node quartic simplex, off-chart `-12` vs `-6`) and `41/41` unique target-locked AST-distinct physical mutants (buffering all diagnostics until full pass so every mutant emits strictly exact whole-stream `REJECT:<label>\n`, zero prefix lines, `0` stderr).
2. `python -B -S verify_f02_second_proof_dim17.py` (and with `-O`):
   - Exit code: `0`, stderr: `0` bytes, stdout: `3005` bytes, stdout SHA-256: `fa1a38eff7bd1e20815c329d9fe22e5e3a682e0dceb58489d9b06976a85c16cd`.
   - Verifies Proof II (zero-exponential polynomial jet `PSI_R3=-6`, Arnold–Sylvester slice `DET_L12=400`, all 6 Koszul quartics `SYZ_RANK=4`, `F_UPPER_U=-6`, exact 2-variable `(m, z)` and 3-variable `(m, p, q)` Laurent Riley identities, exact Hensel `Q(sqrt(5))[[t]]/(t^13)` Riley–Jordan collision `MOD_T13=PASS`, exact 5-parameter velocity linearity on `eta != 0`, `H_A` codimension-2 independence, joint rank `RK_B1=12`, `RK_VEL=5`, `RK_JOINT=17`, plus `W4b` `10/11` & `11/12` with `det=1 mod t^3` and `W3` dual-presentation + single-block `u_a, u_b` `26/26` checks) and `28/28` unique target-locked AST-distinct physical mutants (buffering all diagnostics until full pass so every mutant emits strictly exact whole-stream `REJECT:<label>\n`, zero prefix lines, `0` stderr).

## Lean 4.34.1 Clean-Room Verification Summary (Strict Provenance Separation)

- **Archive (`F02MasseyLean4_r2.tar.gz`)**: `40` regular files, flat Lake root, pure `Init` (no Mathlib).
  - `lean-toolchain`: `leanprover/lean4:v4.34.1`.
  - Declarative `lakefile.toml` sets `moreLeanArgs = ["-DautoImplicit=false", "-DwarningAsError=true", "-Dwarn.sorry=true", "-j1"]` and defines libraries `F02MasseyCore` and `Challenge`.
- **Recorded Fields in `verify_receipt_F02MasseyLean4_r2.json`**:
  - `verdict`: `LEAN4_NATIVE_PASS`
  - `lean_toolchain`: `leanprover/lean4:v4.34.1`
  - `tree_sha256`: `0c161ea93fe9c53c564dac076a2d3be14f287d349fa1742710d803ff3479f5da`
  - `errors`: `[]`, `warnings`: `[]`, `static_audit`: `code_hits = []`, `raw_comment_hits_count = 0`
  - `mathlib.required`: `false`
  - `total_elapsed_sec`: `35.829`
  - `steps.build` (`lake --wfail build F02MasseyCore Challenge`): `rc = 0`, `elapsed_sec = 26.844`, `peak_ws_mb = 275.3`, `peak_commit_mb = 252.0`
  - `challenge_check` (`lake --wfail build Challenge`): `rc = 0`, `elapsed_sec = 0.172`, `peak_ws_mb = 57.2`, `peak_commit_mb = 19.7`
  - `steps.leanchecker.F02MasseyCore` (`lake env leanchecker -v F02MasseyCore`): `rc = 0`, `elapsed_sec = 7.953`, `peak_ws_mb = 245.7`, `peak_commit_mb = 235.4`
  - `steps.leanchecker.Challenge` (`lake env leanchecker -v Challenge`): `rc = 0`, `elapsed_sec = 0.797`, `peak_ws_mb = 103.0`, `peak_commit_mb = 112.1`
  - `axioms_by_theorem`: `47` public theorems checked (`39` with empty axiom set `[]`, `8` with `[propext]`; `0` `Classical.choice`, `0` `Quot.sound`).

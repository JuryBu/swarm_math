# F01 Verification Bundle: 3D Char-0 Keller Maps (deg <= 6 / E != 0 deg <= 10) and Char-2 4D Anick Obstructions

## Artifact Manifest (Exact On-Disk SHA-256)

| File | Bytes | SHA-256 |
|---|---:|---|
| `verify_f01_keller3d_anick_char2.py` | 17050 | `0de26c3a2b65f6933a30d104a3eef6c1b58a9e886b42a03d0b64261f89e0326b` |
| `verify_f01_phase2_frontier.py` | 21122 | `8cff7ba7c979d75656b08af4a75bd9aa318b7362807088b780f613cdc915f60d` |
| `F01KellerAnickLean4_r2.tar.gz` | 21907 | `5f46f049bf5df249145e978d4090ba3672ddaa27ba1301a0c3ba876fbfdf6d28` |
| `verify_receipt_F01KellerAnickLean4_r2.json` | 15992 | `14190628320f67bffebb3b46ee23d7e5542f445f2bdff10197b4b1e45db6a86e` |

## Python Dual-Mode Stdlib Verification (`-B -S` and `-B -S -O`)

Both Python verifiers use strictly the Python standard library (`fractions.Fraction`, zero external packages, zero floats, zero `assert`, zero binary true-division AST nodes, pure ASCII with LF endings, rejecting any CLI argument with non-zero exit code). Both were executed under both Python 3.9 and Python 3.12 in normal (`-B -S`) and optimized (`-B -S -O`) modes, producing byte-identical LF stdout and `0` bytes stderr across all four runs:

1. `python -B -S verify_f01_keller3d_anick_char2.py` (and with `-O`):
   - Exit code: `0`, stderr: `0` bytes, stdout: `2524` bytes, stdout SHA-256: `74526a8237943e376cba065aa528da6a57063a1232d3e26f000be2b2c0645a57`.
   - Verifies the 4 universal jet identities (`iia1/iia0/iib1/iib0`), cleared quadratic collapse, 77 Beta monomials and 24-step recurrence, char-2 involution split and 6-factor stabilization, 8-factor nilpotent Whitehead (`k = 1..13`), 512 axis-labelled ANF quadratic shear descriptions (509 distinct maps) vs. 3-transposition Anick parity on 16 points (prior object-specific finite-field sign attributed to Hakuta 2017, `DOI:10.5539/jmr.v9n4p23`, §3 `Main Thm. 2`), symplectic polar rank 4 vs. 8 separated 3-variable forms, and `25/25` unique target-locked AST-distinct physical mutants (enforcing exact whole-stdout `REJECT:<label>\n`).
2. `python -B -S verify_f01_phase2_frontier.py` (and with `-O`):
   - Exit code: `0`, stderr: `0` bytes, stdout: `5656` bytes, stdout SHA-256: `ae5d1080b47eb37395eb69b26175c3fdf3549e5505382a6164139f4704eca616`.
   - Verifies Cartier flux on Anick (`B(A) = t*omega_1 + z*omega_2`), all `4 x 35 = 140` degree-<=4 elementary shear monomials (extending to all polynomial combinations by shear additivity and linearity of Cartier descent), explicit 2-mixed-cubic witness `F_2cub` (exact 4-slot Cartier flux `omega_1..omega_4` with `I_B = (z, t)` and even parity), Alpoge's deg-(7,6,4) counterexample (`det = -2`, 3-point common fiber), all `21/21` pairs `1 <= d1 < d2 <= 7` of the localized `H_2(s)` numerator (including the `gcd(P', Q') = s` stress test `(s^2+1, s^3)`), unified 9-factor pointwise simulation across all 5 finite rings (extending beyond Hakuta 2017 `Lemma 3`'s finite-field 4-shear simulation to the non-reduced nilpotent rings `F_2[eps]/(eps^2)` and `F_2[eps]/(eps^3)`) plus `2^20` binary-coefficient degree-<=3 shear histograms, `Z/4Z` lifts, dual-number normal linearization, and `31/31` unique target-locked and diagnostic-locked AST-distinct physical mutants (exact whole-stdout `REJECT: <label>\n`). Both Python scripts serve as reproducible computational verification of the paper's explicit identities and finite checks rather than an independent second proof.

## Lean 4.34.1 Clean-Room Verification Summary (Strict Provenance Separation)

- **Archive (`F01KellerAnickLean4_r2.tar.gz`)**: `30` regular files (`28` `.lean` files + `lakefile.toml` + `lean-toolchain`), flat Lake root, pure `Init` (no Mathlib).
  - `lean-toolchain`: `leanprover/lean4:v4.34.1`.
  - Declarative `lakefile.toml` sets `moreLeanArgs = ["-DautoImplicit=false", "-DwarningAsError=true", "-Dwarn.sorry=true", "-j1"]` and defines libraries `F01Core` and `Challenge`.
- **Recorded Fields in `verify_receipt_F01KellerAnickLean4_r2.json`**:
  - `verdict`: `LEAN4_NATIVE_PASS`
  - `lean_toolchain`: `leanprover/lean4:v4.34.1`
  - `tree_sha256`: `cadcb35cf98861c9e1a43b23039a540abbf22f0c036f414038a8b502714d9f99`
  - `errors`: `[]`, `warnings`: `[]`, `static_audit`: `code_hits = []`, `raw_comment_hits_count = 0`
  - `mathlib.required`: `false`
  - `total_elapsed_sec`: `22.531`
  - `steps.build` (`lake --wfail build F01Core Challenge`): `rc = 0`, `elapsed_sec = 17.078`, `peak_ws_mb = 359.7`, `peak_commit_mb = 331.8`
  - `challenge_check` (`lake --wfail build Challenge`): `rc = 0`, `elapsed_sec = 0.156`, `peak_ws_mb = 56.9`, `peak_commit_mb = 16.9`
  - `steps.leanchecker.F01Core` (`lake env leanchecker -v F01Core`): `rc = 0`, `elapsed_sec = 4.469`, `peak_ws_mb = 317.6`, `peak_commit_mb = 302.3`
  - `steps.leanchecker.Challenge` (`lake env leanchecker -v Challenge`): `rc = 0`, `elapsed_sec = 0.797`, `peak_ws_mb = 146.4`, `peak_commit_mb = 139.6`
  - `axioms_by_theorem`: `37` public theorems checked (`7` with empty axiom set `[]`, `19` with `[propext]`, `11` with `[Quot.sound, propext]`; `0` `Classical.choice`).

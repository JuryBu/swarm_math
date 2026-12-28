# Vitaliy Dolgorukov (arXiv:2612.30854v1) Conjecture 1 - Complete Pure-Init Lean 4.34.1 Resolution

## Target Open Problem
- **Source**: Vitaliy Dolgorukov, *Two consecutive coalition announcements can do more than one* (`arXiv:2612.30854v1`, 18 Dec 2026), **Conjecture 1**.
- **Question**: In two-agent S5 Coalition Announcement Logic (CAL, containing both public announcements and coalition announcements whose announcements are epistemic logic `EL` formulas), does the two-step coalition modality `<[a]><[a]>phi -> <[a]>phi` (matching Dolgorukov's `\cdia{a}` macro and `Dolgorukov/Core.lean` `.cdia ca`) hold validly on every pointed two-agent S5 model with at most 4 worlds, and is the threshold 4 sharp?

## Priority & Subsequent Convergent Confirmation
- No prior external resolution existed at initial commit (`2026-12-23T23:41:10Z`). A post-dated non-Lean finite computer check (`AMR-2026-186` in `jacksundaynature/discrete-notes`, commit `678cf2d2`, `2026-12-26T08:13:36Z`, `+203,546` seconds later) independently confirmed the $|W| \le 4$ case.

## Complete Resolution Summary
Completely formalized in a self-contained, zero-custom-axiom pure-`Init` Lean 4.34.1 project (`packages: []`, ZERO `Mathlib`, ZERO `sorry`, ZERO `native_decide`, ZERO `partial`, ZERO `._unsafe_rec`), proving **both** the arbitrary-atom all-formula positive theorem for $|W| \le 4$ AND the sharp 5-state counterexample directly in the Lean kernel (never replacing the theorem with finite enumeration):

1. **Universal All-Formula Positive Theorem (`Dolgorukov.conjecture_1_valid_le4`)**:
   - Quantifies over an **arbitrary** propositional atom type `P : Type u`, **arbitrary** two-agent S5 frame `M : Frame W P` (reflexive, symmetric, transitive per agent), **arbitrary** covering list `states : List W` with `states.length <= 4` and `forall v, v in states` (no duplicate-free assumption needed), **arbitrary** pointed world `w : W`, and **arbitrary** CAL formula `phi : CAL P` of unbounded nesting depth (with arbitrary interleavings of public and coalition announcements).
   - Proves genuine subtype induced-model equivalence (`Dolgorukov.induced_truth`), finite modal-block isolation & definability (`Dolgorukov.definable_iff_blocks`, `admissible_iff_blocks` without enumerating atoms), one-way inner-to-outer PAL lifting (`Dolgorukov.pal_lift`), and a structural contradiction on the four forced roles (`CaseA`, `CaseB`) showing that whenever coalition `{a}` can enforce `phi` in two rounds, it can already enforce `phi` in one round.
2. **Sharp 5-State Counterexample (`Dolgorukov.sharp_5_state_counterexample`)**:
   - Explicitly formalizes the paper's 5-world 1-atom model `M5` at `World5.w1` (a-classes `{1,2},{3,4},{5}`, b-classes `{1,4,5},{2,3}`, `p` true at `{2,4,5}`) and goal formula `phi5` ("`a` considers `p` possible iff `b` considers `p` possible"), proving both two-round achievability (`sat M5 w1 (.cdia ca (.cdia ca phi5))`) and one-round impossibility (`not sat M5 w1 (.cdia ca phi5)`), including genuine EL-formula induction for the 4-state swap symmetry.

## Formal Verification Summary
- **Toolchain**: Pinned `leanprover/lean4:v4.34.1`, `packages: []` (pure `Init` only; zero `Mathlib`, zero external dependencies).
- **Modules & Kernel Audit**: `12` pure-`Init` Lean modules, full cold `lake build` + `lake env leanchecker` replay (`12/12`), `PRE/POST SHA256SUMS.txt` (`18/18 bad=0`, manifest SHA-256 `cfbf7748ef32a9d9`), `OwnerScan owners=11 declarations=489 private=92 generated=64 forbidden=0` (standard Lean core axioms only; ZERO custom axioms; ZERO `._unsafe_rec`), `2/2` private-axiom canaries, typed external consumer `rc=0` + false-contract `rc=1`, and **`36/36` physical Lean source mutations rejected at intended declarations**.
- **Independent Finite Cross-Check**: Exhaustive integer bitset kernel over all `13,892` pointed 1-to-4-world model/profile combinations (`3,462,066` pointed terminal goal assignments, zero 2-round-only wins) plus `M5` (`alpha=15`, `beta=25`, 2-round win / 1-round loss) and `12/12` targeted `CheckError` AST mutations.
- **Native Windows Bare CP936 Verification** (`PYTHONUTF8=0`, no `PYTHONIOENCODING`, no `ELAN_TOOLCHAIN`, `LEAN_NUM_THREADS=1`, Python 3.11.6):
  - `python -B -S tools/Accept.py`: `rc=0`, `49.125s`, `stdout=1,479 B` (SHA-256 `e34c56bf3862d456`), `stderr=0 B`, sentinel `DOLGORUKOV_CAL_CONJ1_VERIFIED`.
  - `python -B -S -O tools/Accept.py`: `rc=0`, `48.360s`, `stdout=1,479 B` (SHA-256 `e34c56bf3862d456`), `stderr=0 B`, **byte-for-byte identical**.
  - Isolated standalone replay `python -B -S verify_dolgorukov_cal_conj1.py` and `-B -S -O`: `rc=0`, `48.265s / 49.156s`, `stdout=1,533 B` (SHA-256 `c7103d0f6fc1996e`, **byte-for-byte identical across Linux & native Windows and across `-B -S` & `-B -S -O`**), `stderr=0 B`.

## Archived Files
- `DolgorukovCalConj1_Lean4.tar.gz` (19,553 B, SHA-256 `1d0f8de791f512fb...`) - Extract (`tar -xzf DolgorukovCalConj1_Lean4.tar.gz`) and run `python -B -S DolgorukovCalConj1_Lean4/tools/Accept.py`.
- `verify_dolgorukov_cal_conj1.py` (3,502 B, SHA-256 `c4023169a9ebb974...`) - Standalone pinned-digest replay entry point (`python -B -S verify_dolgorukov_cal_conj1.py` or `--finite-only`).

## References
- V. Dolgorukov, "Two consecutive coalition announcements can do more than one", arXiv:2612.30854v1 [cs.LO], 18 Dec 2026. https://arxiv.org/abs/2612.30854
- T. Agotnes and H. van Ditmarsch, "Coalitions and announcements", Proceedings of the 7th International Joint Conference on Autonomous Agents and Multiagent Systems (AAMAS 2008), IFAAMAS (2008), 673-680.
- T. Agotnes, P. Balbiani, H. van Ditmarsch, and P. Seban, "Group announcement logic", Journal of Applied Logic 8(1) (2010), 62-81. https://doi.org/10.1016/j.jal.2008.12.002
- R. Galimullin and N. Alechina, "Coalition and group announcement logic", arXiv:1810.02769 [cs.LO], 2018. https://arxiv.org/abs/1810.02769
- R. Galimullin, Coalition announcements, PhD thesis, University of Nottingham, 2019.
- R. Galimullin, "Coalition and Relativised Group Announcement Logic", Journal of Logic, Language and Information 30(3) (2021), 451-489. https://doi.org/10.1007/s10849-020-09327-2

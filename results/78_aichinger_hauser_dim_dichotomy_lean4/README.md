# E. Aichinger & H. Hauser (arXiv:2612.36666v1) — Complete All-Dimension Rigidity vs. Maximal-Box Dichotomy (Pure-Init Lean 4.34.1, Zero `Classical.choice`)

## Target Open Problem
- **Source**: Erhard Aichinger and Herwig Hauser, `arXiv:2612.36666v1`, concerning the equivalence between monomial-order rigidity (`Rigid P`: all admissible monomial orders yield the same standard staircase of the vanishing ideal of a finite point set $P \subset K^n$) and the maximal-box pair condition (`pairCondition P`) across dimensions $n \ge 1$.
- **Question**: Does `Rigid P <-> pairCondition P` hold in low dimensions $1 \le n \le 3$, and does it fail in every higher dimension $n \ge 4$?

## Complete Resolution Summary (`AH.aichinger_hauser_dim_dichotomy`)
Completely formalized in a self-contained pure-`Init` Lean 4.34.1 project (`packages: []`, ZERO `Mathlib`, ZERO `sorry`, ZERO `Classical.choice`, ZERO `native_decide`, ZERO `partial`, ZERO `._unsafe_rec`), publicly exported via `AH.aichinger_hauser_dim_dichotomy` over an arbitrary field `AH.Field K` (with explicit `[DecidableEq K]` for the low-dimensional algorithms; `AH.high_unconditional` and `AH.line_dichotomy` require no decidable equality):

1. **Low Dimensions ($1 \le n \le 3$, Both Directions Proved Unconditionally)**:
   - `AH.dim_le_3_dichotomy` (`AH.line_dichotomy`, `AH.Two.two_dichotomy`, `AH.three_dichotomy`): proves `AH.Rigid P <-> AH.pairCondition P` for every finite point list `P : List (Point K n)` (including empty sets and duplicate entries), quantifying over all compatible, well-founded, zero-minimal monomial orders and all arbitrary-predicate maximal boxes (`AH.MaxBox`) without importing Gröbner basis or literature sufficiency axioms.
   - **Vanishing Ideal to Arbitrary Monomial Orders**: `AH.Interp.root_bound` & `lagrange_exact` (Horner root bounds and multivariate Lagrange point indicators), `AH.Slice.coefficient_ideal` (fiberwise coefficient-ideal equivalence), `AH.Layers.lex_slice` & `AH.Axis.all_lex_compression`, and `AH.Normal.all_lex_iff_rigid` (showing identical coordinate lex staircases imply identical staircases for all admissible monomial orders constructively without global choice).
   - **Low-Dimensional Combinatorial Bridges**: `AH.Shape.same_iff_chain` & `AH.Rectangle.noChess_iff_pair` ($n=2$), `AH.Mix.mixed_chain`, `AH.Tower.six_iff_all`, `AH.Six.contract_six`, `AH.Boxes3.six_iff_pairs` ($n=3$ contraction and constructive factorwise saturation to maximal boxes), and `AH.Chart.rigid_iff_all` / `AH.MaxTransfer.pairs_chart` (transferring back to arbitrary field point lists and arbitrary predicate factors).
2. **All Higher Dimensions ($n \ge 4$, Constructive Counterexample Family)**:
   - Proves for every $n \ge 4$ that the explicit finite point set $P_n$ is rigid (`AH.Rigid`), has two explicitly constructed maximal subboxes incomparable along axes 2 and 3, and whose union $U = E_1 \cup E_4$ is non-rigid with explicit lex staircases (`AH.Path.union_staircase`, `AH.Path.dual_kronecker`, `AH.high_unconditional`).
3. **Honest Scope Note**: Proves the complete dimension dichotomy ($1 \le n \le 3$ bidirectional equivalence and all $n \ge 4$ counterexamples); does not claim the sufficiency direction of arbitrary-dimensional Theorem 8.4.

## Native Windows & 6-Way Cold Verification Receipt (2026-12-24)
- **Archive**: `AichingerHauserDimDichotomy_Phase2_Lean4.tar.gz` (`57,273` bytes, SHA-256 `1f44b61ea886ec5499d4263c56b042822f31a85ba415d435c288f5687511d7db`, `42` files / `31` Lean 4 modules, `SHA256SUMS.txt 41/41 bad=0` SHA-256 `b7bce79494ccb100...`, `CR = 0`, `TAR_PRIVACY_HITS = 0`).
- **Native Windows Clean Build (CP936, Python 3.11.6, `PYTHONUTF8=0`, `LEAN_NUM_THREADS=1`, Lean `v4.34.1`)**:
  - `python -B -S tools\Accept.py` (`82.157s`) and `python -B -S -O tools\Accept.py` (`84.421s`): both `rc=0`, `stderr=0 B`, byte-identical `239 B` stdout (SHA-256 `bbd59e62e5baf106...`).
  - **Kernel & Audit Metrics**: `COLD_BUILD_ZERO_WARNINGS; LEANCHECKER=31`; `OWNER_SCAN owners=1228 closure=3526 forbidden=0 choice=0 unsafeRec=0` (only `{propext, Quot.sound}` — **ZERO `Classical.choice`**); `PRIVATE_AXIOM_CANARIES=2/2`; `EXTERNAL_CONSUMERS=2/2`; `PHYSICAL_MUTATIONS_REJECTED=50`; final sentinel `AICHINGER_HAUSER_DIM_DICHOTOMY_VERIFIED_WINDOWS`.
  - Isolated archive wrapper dual-mode cold replay (4 additional full cold builds): `162.985s / 160.406s`, `rc=0`, `stderr=0 B`, byte-identical `637 B` stdout (SHA-256 `86bafbf31f7aa474...`).

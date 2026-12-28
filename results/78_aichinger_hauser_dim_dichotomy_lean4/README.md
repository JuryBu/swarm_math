# Erhard Aichinger & Niklas Hauser (arXiv:2612.36666v1) - All-Dimension Dichotomy (Lean 4.34.1)

## Target Open Problem
- **Source**: Erhard Aichinger and Niklas Hauser (Institute for Algebra, Johannes Kepler
  University Linz), *Finite Point Sets with Invariant Grobner Staircases*, arXiv:2612.36666v1
  (submitted 22 Dec 2026; 24 pp.; original orthography *Gr\"{o}bner*), **Theorem 8.4**,
  **Corollary 8.5**, and **Example 8.6** (`union51.tex`, lines 2428-2506, PDF pp. 22-23).
- **Problem & Source Coverage**: For a finite point set $P \subseteq K^n$ over a field $K$,
  Corollary 8.5 (`union51.tex`, line 2469, PDF p. 23) proves that if the union of every pair
  of maximal Cartesian subgrids of $P$ is Grobner-rigid (equivalently via Theorem 8.4, at most
  one coordinate factor is incomparable per maximal-subgrid pair), then $P$ is Grobner-rigid.
  The source paper proves the converse holds in dimension $n = 2$ (`union51.tex`, lines
  2498-2506, PDF p. 23) and gives a counterexample in dimension $n = 6$ (Example 8.6,
  `union51.tex`, line 2484, PDF p. 23), leaving the sharp dimension threshold ($n = 3$ and $n
  \in \{4, 5\}$) unresolved.
- **Source Disclosure**: `union51.tex` (lines 2522-2543, PDF p. 23) includes a formal AI
  declaration disclosing interactive use of OpenAI ChatGPT (model GPT-5.6 Terra) for
  motivating counterexamples, terminology, and preliminary proof ideas.

## Priority & Literature Note
- **Initial Repository Commit**: `bc0de07e2f4bfbc333cc17f089efe83ac74ed1d4`
  (`2026-12-24T05:50:11Z`).
- **External Literature Status**: Aside from passive preprint mirrors (including
  `https://aixiv.online/abs/2612.09652`, ingested `2026-12-23T11:21:01Z`, mirroring
  `arXiv:2612.36666` PDF without new results), no external proof of the $n = 3$ equivalence or
  of the $n \in \{4, 5\}$ counterexamples was found across literature databases, preprint
  registries, or formalization repositories as of 28 Dec 2026 UTC.

## Verification Scope Note
- Self-contained constructive pure-`Init` Lean 4.34.1 package
  (`AichingerHauserDimDichotomy_Phase2_Lean4.tar.gz`, `57,273` bytes, SHA-256
  `1f44b61ea886ec5499d4263c56b042822f31a85ba415d435c288f5687511d7db`, `31` library modules,
  zero `Mathlib`, zero `sorry`, **zero `Classical.choice`**, axiom closure `{propext,
  Quot.sound}`).
- Proves the sharp all-dimension dichotomy `AH.aichinger_hauser_dim_dichotomy`: bidirectional
  equivalence `Rigid P <-> pairCondition P` for all $1 \le n \le 3$ (`AH.dim_le_3_dichotomy`,
  resolving $n = 3$ affirmatively) and explicit rigid $(n+1)$-point Hamming-path
  counterexamples `AH.Path.path n` failing the maximal-box pair condition in every dimension
  $n \ge 4$ (`AH.high_unconditional`, resolving $n = 4, 5$ and all $n \ge 4$). Does not claim
  a formalization of the arbitrary-dimension sufficiency direction of Theorem 8.4 for $n \ge
  4$.

## Complete Resolution Summary (`AH.aichinger_hauser_dim_dichotomy`)
Completely formalized in a self-contained pure-`Init` Lean 4.34.1 project (`packages: []`, ZERO `Mathlib`, ZERO `sorry`, ZERO `Classical.choice`, ZERO `native_decide`, ZERO `partial`, ZERO `._unsafe_rec`), publicly exported via `AH.aichinger_hauser_dim_dichotomy` over an arbitrary field `AH.Field K` (with explicit `[DecidableEq K]` for the low-dimensional algorithms; `AH.high_unconditional` and `AH.line_dichotomy` require no decidable equality):

1. **Low Dimensions ($1 \le n \le 3$, Both Directions Proved Unconditionally)**:
   - `AH.dim_le_3_dichotomy` (`AH.line_dichotomy`, `AH.Two.two_dichotomy`, `AH.three_dichotomy`): proves `AH.Rigid P <-> AH.pairCondition P` for every finite point list `P : List (Point K n)` (including empty sets and duplicate entries), quantifying over all compatible, well-founded, zero-minimal monomial orders and all arbitrary-predicate maximal boxes (`AH.MaxBox`) without importing Grobner basis or literature sufficiency axioms.
   - **Vanishing Ideal to Arbitrary Monomial Orders**: `AH.Interp.root_bound` & `lagrange_exact` (Horner root bounds and multivariate Lagrange point indicators), `AH.Slice.coefficient_ideal` (fiberwise coefficient-ideal equivalence), `AH.Layers.lex_slice` & `AH.Axis.all_lex_compression`, and `AH.Normal.all_lex_iff_rigid` (showing identical coordinate lex staircases imply identical staircases for all admissible monomial orders constructively without global choice).
   - **Low-Dimensional Combinatorial Bridges**: `AH.Shape.same_iff_chain` & `AH.Rectangle.noChess_iff_pair` ($n=2$), `AH.Mix.mixed_chain`, `AH.Tower.six_iff_all`, `AH.Six.contract_six`, `AH.Boxes3.six_iff_pairs` ($n=3$ contraction and constructive factorwise saturation to maximal boxes), and `AH.Chart.rigid_iff_all` / `AH.MaxTransfer.pairs_chart` (transferring back to arbitrary field point lists and arbitrary predicate factors).
2. **All Higher Dimensions ($n \ge 4$, Constructive Counterexample Family)**:
   - Proves for every $n \ge 4$ that the explicit finite point set $P_n$ is rigid (`AH.Rigid`), has two explicitly constructed maximal subboxes incomparable along axes 2 and 3, and whose union $U = E_1 \cup E_4$ is non-rigid with explicit lex staircases (`AH.Path.union_staircase`, `AH.Path.dual_kronecker`, `AH.high_unconditional`).
3. **Honest Scope Note**: Proves the complete dimension dichotomy ($1 \le n \le 3$ bidirectional equivalence and all $n \ge 4$ counterexamples); does not claim the sufficiency direction of arbitrary-dimensional Theorem 8.4.

## Native Windows & 6-Way Cold Verification Receipt (2026-12-24)
- **Archive**: `AichingerHauserDimDichotomy_Phase2_Lean4.tar.gz` (`57,273` bytes, SHA-256 `1f44b61ea886ec5499d4263c56b042822f31a85ba415d435c288f5687511d7db`, `42` files / `31` Lean 4 modules, `SHA256SUMS.txt 41/41 bad=0` SHA-256 `b7bce79494ccb100...`, `CR = 0`, `TAR_PRIVACY_HITS = 0`).
- **Native Windows Clean Build (CP936, Python 3.11.6, `PYTHONUTF8=0`, `LEAN_NUM_THREADS=1`, Lean `v4.34.1`)**:
  - `python -B -S tools\Accept.py` (`82.157s`) and `python -B -S -O tools\Accept.py` (`84.421s`): both `rc=0`, `stderr=0 B`, byte-identical `239 B` stdout (SHA-256 `bbd59e62e5baf106...`).
  - **Kernel & Audit Metrics**: `COLD_BUILD_ZERO_WARNINGS; LEANCHECKER=31`; `OWNER_SCAN owners=1228 closure=3526 forbidden=0 choice=0 unsafeRec=0` (only `{propext, Quot.sound}` - **ZERO `Classical.choice`**); `PRIVATE_AXIOM_CANARIES=2/2`; `EXTERNAL_CONSUMERS=2/2`; `PHYSICAL_MUTATIONS_REJECTED=50`; final sentinel `AICHINGER_HAUSER_DIM_DICHOTOMY_VERIFIED_WINDOWS`.
  - Isolated archive wrapper dual-mode cold replay (4 additional full cold builds): `162.985s / 160.406s`, `rc=0`, `stderr=0 B`, byte-identical `637 B` stdout (SHA-256 `86bafbf31f7aa474...`).

## References
1. Erhard Aichinger and Niklas Hauser, *Finite Point Sets with Invariant Grobner Staircases*,
   arXiv:2612.36666v1 (2026), https://arxiv.org/abs/2612.36666v1
2. Erhard Aichinger, John Schmitt, and Henry Zhan, *Structured and Punctured
   Nullstellensatze*, The Electronic Journal of Combinatorics 33 (2026),
   https://doi.org/10.37236/15104
3. Eduardo Marques de Sa, *Algebraic notes on testing sets for lower and upper grids*, Linear
   Algebra and its Applications 723 (2025), 78-98, https://doi.org/10.1016/j.laa.2025.05.022
4. Noga Alon, *Combinatorial Nullstellensatz*, Combinatorics, Probability and Computing 8(1-2)
   (1999), 7-29, https://doi.org/10.1017/S0963548398003411
5. Thomas Becker and Volker Weispfenning, *Grobner Bases: A Computational Approach to
   Commutative Algebra*, Graduate Texts in Mathematics, vol. 141, Springer-Verlag, New York
   (1993), https://doi.org/10.1007/978-1-4612-0913-3

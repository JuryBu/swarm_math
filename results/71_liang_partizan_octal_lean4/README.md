# Kai Liang (arXiv:2612.33204v1) Partizan Octal Games - Complete Pure-Init Lean 4.34.1 Resolution

## Target Open Problems
- **Source**: Kai Liang, *The Budgetary Hierarchy of Partizan Octal Games*, `arXiv:2612.33204v1` (20 Dec 2026), unnumbered observation immediately following **Proposition 6.3** (the game `0.72:0.31`) and **Problem 8.2 / Problem 8.1(iii)** (the four explicitly named 1-counter games `0.45:0.22`, `0.45:0.23`, `0.47:0.22`, `0.47:0.23`, plus shifted benchmark `0.57:0.33` (`stats 3`)).
- **Scope Boundary**: Completely resolves the all-heap exact game-value law for `0.72:0.31` and all four named 1-counter recognition problems in Problem 8.2 (establishing alternative (iii) of Problem 8.1 for those four games). Does not classify the remaining 41 games of Problem 8.1 or claim a general SPA decision algorithm.

## Priority & Subsequent Convergent Confirmation
- No prior external resolution existed at initial commit (`2026-12-23T23:36:30Z`). A post-dated independent preprint by Zixuan He (`WRS-P012611-v1`, 27 Dec 2026, PDF compiled `2026-12-26T20:39:13Z`, `+248,563` seconds later) independently confirmed the same all-heap value formula for `0.72:0.31` (without Lean 4 formalization or Problem 8.2).

## Complete Resolution Summary
Completely formalized in a self-contained, zero-custom-axiom pure-`Init` Lean 4.34.1 project (`packages: []`, ZERO `Mathlib`, ZERO `sorry`, ZERO `native_decide`, ZERO `partial`, ZERO `._unsafe_rec`):

1. **Exact All-Heap Value Formula for `0.72:0.31` (`Liang.Heaps.even_values`, `Liang.Heaps.odd_values`, `Liang.Base.heap_one..heap_five`)**:
   - Constructs the finite recursive short normal-play game calculus (`ShortGame.le_spec`, `le_refl`, `le_trans`, `add_cancel`, `neg_le`, `plus_assoc`, `plus_neg`) with mutual comparison semantics (not literal equality of unreduced trees).
   - Proves for every $m \ge 2$: $G(2m) = (2m - 4)U$ and $G(2m+1) = (2m - 3)U + *$, together with base cases $G(1) = *$, $G(2) = -U$, $G(3) = X$, $G(4) = 0$ - with no lookup-table definition and no maximum heap size.
   - Certifies recursively reduced canonical forms, up-shift structure, exact nonzero support excluding size 4, and strict inequalities $* < X < B_1$ and $0 < 2X < 2U$.
2. **Exact 1-Counter Recognition & Non-Regularity for Problem 8.2 (`Liang.Native.all_rectangle`, `all_shifted`, `rectangle_no_DFA`, `shifted_no_DFA`, `modelB_rectangle`, `modelB_shifted`, `unrank_rank`, `rank_unrank`)**:
   - Connects the raw bit-defined octal move relation and native alternating minimax winning predicates on every finite position list to the exact census law across all four rectangle games (`0.45:0.22`, `0.45:0.23`, `0.47:0.22`, `0.47:0.23`) and the shifted benchmark (`0.57:0.33`, matching `Liang/Octal.lean` and `Liang/Native.lean`), including full bisimulation under arbitrary reordering of inert heaps (`Octal.bisim`, `Multisets.perm_bisim`).
   - Proves Myhill-Nerode non-regularity (`no_DFA`) and rules out mixed supports with no assumed automaton-size cutoff.
   - Constructs explicit 1-counter automata (`SPA.modelA_exact`, `SPA.modelB_all_words`) recognizing the exact winning languages over all finite strings (including strict malformed-string rejection), with finite-state cardinalities (`21` and `25`) certified by explicit bijections (`unrank_rank`, `rank_unrank`).

## Formal Verification Summary
- **Toolchain**: Pinned `leanprover/lean4:v4.34.1`, `packages: []` (pure `Init` only; zero `Mathlib`, zero external dependencies).
- **Modules & Kernel Audit**: `50` pure-`Init` Lean modules, full cold `lake build` + `lake env leanchecker` replay (`50/50`), `PRE/POST SHA256SUMS.txt` (`61/61 bad=0`, manifest SHA-256 `0fd70cc0cda034d1`), `OwnerScan roots=381 forbidden=0` (standard Lean core axioms `{propext, Quot.sound, Classical.choice}` only; ZERO custom axioms; ZERO `._unsafe_rec`), `2/2` private-axiom canaries, typed external contract `pass` + intentionally false contract `rc=1`, and **`44/44` physical implementation mutations rejected at intended witnesses**.
- **Independent Finite Cross-Check**: `13,570` native minimax comparisons (five games, partitions of totals $0..20$), `16,382` binary stream/automaton cases (all strings up to length 12), and `20` raw/canonical Conway heap comparisons using pure integer/stdlib arithmetic with explicit `CheckError` checks.
- **Native Windows Bare CP936 Verification** (`PYTHONUTF8=0`, no `PYTHONIOENCODING`, no `ELAN_TOOLCHAIN`, `LEAN_NUM_THREADS=1`, Python 3.11.6):
  - `python -B -S tools/Accept.py`: `rc=0`, `96.110s`, `stdout=396 B` (SHA-256 `7cb1f4c06c0e2e7b`), `stderr=0 B`, sentinel `LIANG_PARTIZAN_OCTAL_VERIFIED`.
  - `python -B -S -O tools/Accept.py`: `rc=0`, `73.359s`, `stdout=396 B` (SHA-256 `7cb1f4c06c0e2e7b`), `stderr=0 B`, **byte-for-byte identical**.
  - Isolated standalone replay `python -B -S verify_liang_partizan_octal.py`: `rc=0`, `172.015s`, `stdout=475 B`, `stderr=0 B` (first 8 lines byte-identical to `Accept.py`, final line confirms `stdout_sha256=7cb1f4c06c0e2e7b...`).

## Archived Files
- `LiangPartizanOctal_Lean4.tar.gz` (40,321 B, SHA-256 `e44b66ce2859ff64...`) - Flat archive; extract into a fresh directory (`mkdir LiangPartizanOctal && tar -xzf LiangPartizanOctal_Lean4.tar.gz -C LiangPartizanOctal`) and run `python -B -S tools/Accept.py`.
- `verify_liang_partizan_octal.py` (2,560 B, SHA-256 `4b402cfcb72b89a2...`) - Standalone pinned-digest archive verifier running dual-mode `-B -S` and `-B -S -O` acceptance checks.

## References
- K. Liang, "The Budgetary Hierarchy of Partizan Octal Games", arXiv:2612.33204v1 [math.CO], 20 Dec 2026. https://arxiv.org/abs/2612.33204
- K. Liang, "A Finite Automaton Approach to Combinatorial Games", arXiv:2608.13273v2 [math.CO], 29 Aug 2026. https://arxiv.org/abs/2608.13273
- R. K. Guy and C. A. B. Smith, "The G-values of various games", Mathematical Proceedings of the Cambridge Philosophical Society 52(3) (1956), 514-526. https://doi.org/10.1017/S0305004100031509
- A. S. Fraenkel and A. Kotzig, "Partizan octal games: Partizan subtraction games", International Journal of Game Theory 16(2) (1987), 145-154. https://doi.org/10.1007/BF01780638
- E. R. Berlekamp, J. H. Conway, and R. K. Guy, Winning Ways for your Mathematical Plays, Academic Press, London, 1982.
- A. N. Siegel, Combinatorial Game Theory, Graduate Studies in Mathematics 146, American Mathematical Society, Providence, RI, 2013.
- T. E. Plambeck and A. N. Siegel, "Misere quotients for impartial games", Journal of Combinatorial Theory, Series A 115(4) (2008), 593-622. https://doi.org/10.1016/j.jcta.2007.07.008
- Z. He, "Exact cancellation and positive remainders in two partizan octal games", World Research State preprint WRS-P012611-v1, 27 Dec 2026. https://worldresearchstate.com/research/papers/WRS-P012611/v/1/

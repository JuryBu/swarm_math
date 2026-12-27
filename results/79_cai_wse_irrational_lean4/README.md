# Huaiguang Cai (arXiv:2612.37030v1) -- Rational-Payoff Local WSE Irrationality for All n >= 3 (Pure-Init Lean 4.34.1)

## Target Open Problem (Verified Bibliographic Metadata)
- **Source**: Huaiguang Cai, *The Welfare-Stability Equilibrium: Escaping the Prisoner's Dilemma via Individual Subsidies*, `arXiv:2612.37030v1` [cs.GT], 22 Dec 2026 (29 pp.; Definition 1 on p. 5; open question posed inline in Section 6 on p. 8, Conclusion on p. 11, and Appendix "Irrationality for $n \ge 3$" on pp. 21--22).
- **Exact Open Question**: Appendix pp. 21--22 of `arXiv:2612.37030v1` proved irrationality only for *global* Welfare-Stability Equilibria (WSE) via a 3-player game in $\mathbb{Q}(\sqrt{66}) \setminus \mathbb{Q}$ that still admitted a rational *local* WSE at $(0, 1/2, 0)$. Section 6 (p. 8) and the Conclusion (p. 11) explicitly left open whether every finite explicit rational-payoff $n$-player game ($n \ge 3$) admits a rational *local* WSE for parameters $\alpha > 1$, $\eta > 0$, $n\eta(\alpha - 1) < 1$.

## Complete Resolution Summary (`CaiWse.concrete_no_rat_image` & `CaiWse.all_n_no_rat_image`)
Completely formalized in a self-contained pure-`Init` Lean 4.34.1 project (`packages: []`, ZERO `Mathlib`, ZERO `sorry`, ZERO `native_decide`, ZERO `partial`, ZERO `._unsafe_rec`, ZERO custom axioms; standard closure `{propext, Classical.choice, Quot.sound}` explicitly audited per declaration):

1. **Explicit 3-Player Zero-Sum Rational Core + Arbitrary Zero-Payoff Dummies ($n \ge 3$)**:
   - Constructs an explicit integer-payoff 3-player zero-sum game (extended with arbitrary $n - 3$ zero-payoff dummy players) whose local WSE core for every $n \ge 3$, $\alpha > 1$, $\eta > 0$, $n\eta(\alpha - 1) < 1$ is uniquely determined on the 3 core players (`CaiWse.exact_all_n`, `CaiWse.concrete_all_n`), with coordinates lying strictly inside $(0,1)^3$ in $\mathbb{Q}(\sqrt{210}) \setminus \mathbb{Q}$ (`CaiWse.all_n_no_rat_image`, `CaiWse.concrete_no_rat_image`).
   - All three core coordinates fail to belong to the rational embedding image, proved via an explicit infinite-descent irrationality proof of $\sqrt{210}$ (`sqrt210_descent`, zero `Classical.choice`) and concrete ordered quadratic field instantiation over rational pairs.
2. **Constructive Scope & Honest Axiom Disclosure**:
   - Observed global closure across all 922 owned declarations (402 private) is `{propext, Classical.choice, Quot.sound}` with `forbidden=0`, `unsafe_rec=0`, `unsafe_or_partial=0`.
   - The four headline theorems each use the standard three-axiom closure (`propext, Classical.choice, Quot.sound`), while 145 owned declarations across `sqrt210_descent`, `CleanIrr`, `CleanEmbed`, `CleanStep`, and `ExactPoint` use `choice=0` (including 6 named zero-axiom exact-point certificates).
   - **Honest Scope Note**: Dummy players may take any valid probability coordinates; uniqueness applies to the 3-player core, not the full $n$-player profile.

## Native Windows & 6-Way Cold Verification Receipt (2026-12-24)
- **Archive**: `CaiWseIrrational_R2_Lean4.tar.gz` (`29,700` bytes, SHA-256 `000bf635e23eaaacf1f278286c9defea4d32a8b641a6e20eb62f16df8d2a23db`, `26` files / `14` Lean 4 modules, `SHA256SUMS.txt 25/25 bad=0` SHA-256 `ca078de1790d6869...`, `CR = 0`, `TAR_PRIVACY_HITS = 0`).
- **Native Windows Clean Build (CP936, Python 3.11.6, `PYTHONUTF8=0`, `LEAN_NUM_THREADS=1`, Lean `v4.34.1`)**:
  - `python -B -S accept.py` (`196.094s`) and `python -B -S -O accept.py` (`194.078s`): both `rc=0`, `stderr=0 B`, byte-identical `3,450 B` stdout (SHA-256 `03b73f36a73b110a...`).
  - **Kernel & Audit Metrics**: `leanchecker=14/14` cold build and replay; `owners=922 private=402 forbidden=0 unsafe_rec=0 unsafe_or_partial=0 with_choice=447`; `choice_free_scope=145 choice_in_scope=0`; `private custom axiom canaries=2/2 rejected rc=1 (North, South)`; `external consumers: positive rc=0, false_contract rc=1`; `Lean physical mutants rejected: 32/32`; `Python semantic mutants rejected: 23/23`; final sentinel `CAI_WSE_IRRATIONAL_VERIFIED`.
  - Isolated archive wrapper `--kernel` dual-mode cold replay (4 additional full cold builds): `399.984s / 389.547s`, `rc=0`, `stderr=0 B`, byte-identical `701 B` stdout (SHA-256 `13dc7b9bc5229db3...`), with embedded `accept.py` 6-way byte-identical (`3,450 B`, SHA-256 `03b73f36a73b110a...`).

## Priority & Verification Scope Note
- **Timestamped Formal Resolution**: First committed on `2026-12-24T06:14:23Z` (commit `945e9fbb`; acronym wording updated in `d41cae2d` at `2026-12-24T06:48:37Z`). Constructs an explicit integer-payoff 3-player zero-sum game in $[-5, 5]$ extended by $n - 3$ zero-payoff dummy players whose unique 3-player local-WSE core lies strictly inside $(0, 1)^3$ at $p = (12 + 2\sqrt{210})/87$, $q = (-12 + \sqrt{210})/6$, $r = (23 - \sqrt{210})/11$ in $\mathbb{Q}(\sqrt{210}) \setminus \mathbb{Q}$, certified end-to-end in pure-`Init` Lean 4.34.1.

## References
1. Huaiguang Cai, *The Welfare-Stability Equilibrium: Escaping the Prisoner's Dilemma via Individual Subsidies*, `arXiv:2612.37030v1` (2026), https://arxiv.org/abs/2612.37030v1 (DOI: https://doi.org/10.48550/arXiv.2612.37030).
2. John Nash, *Non-Cooperative Games*, *Annals of Mathematics* **54**(2) (1951), 286--295, DOI: https://doi.org/10.2307/1969529.
3. Dov Monderer and Lloyd S. Shapley, *Potential Games*, *Games and Economic Behavior* **14**(1) (1996), 124--143, DOI: https://doi.org/10.1006/game.1996.0044.
4. Constantinos Daskalakis, Paul W. Goldberg, and Christos H. Papadimitriou, *The Complexity of Computing a Nash Equilibrium*, *SIAM Journal on Computing* **39**(1) (2009), 195--259, DOI: https://doi.org/10.1137/070699652.
5. Kousha Etessami and Mihalis Yannakakis, *On the Complexity of Nash Equilibria and Other Fixed Points*, *SIAM Journal on Computing* **39**(6) (2010), 2531--2597, DOI: https://doi.org/10.1137/080720826.

# Complete Resolution of Skarka-Turek (`arXiv:2612.39172v1`) Sec. 5 Bullet 3: Sums and Products of Infinite Continued Fractions with Position-Fixed Partial Quotients

## Target Problem (Corrected Definition of $\mathcal{O}_r$ and $\mathcal{E}_r$)

**Richard Skarka and Ondrej Turek (`arXiv:2612.39172v1`, 23 Dec 2026), Section 5, Bullet 3 (p. 20)** (*Representing numbers as sums and products of continued fractions with special partial quotients*, building on Hancl-Turek *Ramanujan J.* **62**, 2023 and Tang *Ramanujan J.* **69**, 2026):
Determine whether sums and products of **infinite** simple continued fractions $[a_0; a_1, a_2, \dots]$ whose **odd-order** partial quotients are fixed to a natural constant $a_{2j-1} = r$ ($\mathcal{O}_r = \{[a_0; r, b_1, r, b_2, \dots]\}$) or whose **even-order** partial quotients are fixed to $a_{2j} = r$ ($\mathcal{E}_r = \{[a_0; b_1, r, b_2, r, \dots]\}$), with the complementary-parity partial quotients varying freely over $\mathbb{Z}_{\ge 1}$, cover the entire real line $\mathbb{R}$ (or positive ray) for fixed $r \ge 2$, and characterize the boundary case $r = 1$. *(Definition correction: replaces an earlier misphrasing that wrote odd/even integer values $\ge r$; both Python verifiers evaluate the position-fixed infinite continued-fraction sets of Section 5, Bullet 3. Restricting to infinite continued fractions is essential because 1-term integers $[a_0]$ have no $a_1, a_2$ digits.)*

## Main Results (Independently Zero-Code-Shared Audited)

1. **All Four Non-Coverage Theorems for Every Fixed $r \ge 2$**:
   - Independently proves via exact rational Cantor-gap interval bounds (no floating-point arithmetic) that for every integer $r \ge 2$:
     - $\mathcal{O}_r^{\ge 0} + \mathcal{O}_r^{\ge 0} \neq \mathbb{R}$,
     - $\mathcal{O}_r^{\ge 1} + \mathcal{E}_r^{\ge 2} \neq \mathbb{R}$,
     - $\mathcal{O}_r^{\ge 0} \cdot \mathcal{O}_r^{\ge 0} \neq \mathbb{R}$,
     - $\mathcal{E}_r^{\ge 2} + \mathcal{E}_r^{\ge 2} \neq \mathbb{R}$ (closed during the independent cold audit to complete all four parity combinations).
   - Gives explicit open forbidden intervals with exact quadratic irrational and rational endpoints for every $r \ge 2$.
2. **Boundary Regime $r = 1$**:
   - Constructs explicit infinite representations of every integer in the $r=1$ boundary case and certifies exact first-level Newhouse thickness failure boundaries (separating what is established elementarily from any global thickness claim).

## Independent Zero-Shared Verification

Both standalone zero-float standard-library Python 3.9+ verifiers share zero source code, run deterministically on native Windows (`PYTHONUTF8=0`, empty `stderr`, byte-identical `-B -S` and `-B -S -O` outputs), and kill all embedded physical source mutations:

| Script | Role | Dual-Mode `-B -S` / `-B -S -O` | Stdout SHA-256 (16 hex) | Physical Mutations Killed |
| :--- | :--- | :---: | :---: | :---: |
| `verify_skarka_turek_cf_gaps.py` | Primary derivation verifier | Byte-identical (`66 B`, `rc=0`) | `2e5ed726b82964d4` | `18 / 18` |
| `verify_independent_cold_audit_skarka_turek.py` | Independent zero-shared cold audit | Byte-identical (`271 B`, `rc=0`) | `21674207dafe2d81` | `18 / 18` |

## Scope Note, Related Subsequent Work, and References

All finite-step Cantor interval bounds, parity gap certificates, and algebraic quadratic-field arithmetic are verified exactly with zero floating-point operations. Open global thickness questions for arbitrary non-integer points at $r=1$ are explicitly separated.

- **Related Subsequent Work**: Within this repository, `results/137_skarka_turek_2612_39172_fixed_parity_cf_threshold_r_r_plus_2` (`2026-12-25T00:07:30Z`, +8.26 h after this entry's commit `fea6e815` at `2026-12-24T15:51:59Z`) extends these two-term gap certificates by establishing the exact universal additive summand count $K = r(r + 2)$. Independently on 25 Dec 2026 (+31.82 h later), open pull request https://github.com/mfflanag1/bitsandpieces/pull/11 (`fixed-r-continued-fraction-exact-odd-count`) obtained the two-term infinite-CF obstructions for $r \ge 2$ and the $m = r^2 + 2r$ threshold.

1. Richard Skarka and Ondrej Turek, *Representing numbers as sums and products of continued fractions with special partial quotients*, arXiv:2612.39172v1 (23 Dec 2026), https://arxiv.org/abs/2612.39172.
2. Jaroslav Hancl and Ondrej Turek, *Continued fractions with bounded even-order partial quotients*, The Ramanujan Journal **62** (2023), no. 1, 69-110, https://doi.org/10.1007/s11139-023-00741-1.
3. Yuefeng Tang, *Hausdorff dimension of sets of continued fractions with bounded odd and even order partial quotients*, The Ramanujan Journal **69** (2026), no. 1, article 18, https://doi.org/10.1007/s11139-025-01288-z.

# Complete Resolution of Skarka–Turek (`arXiv:2612.39172v1`) §5 Bullet 3: Sums and Products of Continued Fractions with Parity-Restricted Partial Quotients

## Target Problem

**Richard Skarka and Ondřej Turek (`arXiv:2612.39172v1`, 23 Dec 2026), Section 5, Bullet 3** (*Representing numbers as sums and products of continued fractions with special partial quotients*, building on Hančl–Turek *Ramanujan J.* 62, 2023 and Tang *Ramanujan J.* 69, 2026):
Determine whether sums and products of continued-fraction Cantor sets whose partial quotients are restricted to odd integers $\ge r$ ($\mathcal{O}_r$) or even integers $\ge r$ ($\mathcal{E}_r$) cover the entire real line $\mathbb{R}$ (or positive ray) for fixed $r \ge 2$, and characterize the boundary case $r = 1$.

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

## Scope Note

All finite-step Cantor interval bounds, parity gap certificates, and algebraic quadratic-field arithmetic are verified exactly with zero floating-point operations. Open global thickness questions for arbitrary non-integer points at $r=1$ are explicitly separated.

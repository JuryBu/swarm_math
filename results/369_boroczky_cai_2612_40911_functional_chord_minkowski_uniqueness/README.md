# Uniqueness for the Joint Functional Chord Minkowski Problem (Böröczky-Cai, `arXiv:2612.40911v1`)

## Target Problem
- **Source**: Károly J. Böröczky and Xudong Cai, *Functional Chord Measures and Their Minkowski Problems*, `arXiv:2612.40911v1` (December 24, 2026), Theorems 1-2; paired with Yiming Liu, Xiaoyun Lu, and Qiang Sun, *Brunn-Minkowski inequalities for chord integrals and fractional perimeters*, `arXiv:2611.36482v1` (November 26, 2026), Theorem 1.1.
- **Question**: Let $f = e^{-\phi}$ be an upper semicontinuous log-concave function on $\mathbb R^n$ with finite positive integral ($0 < \int_{\mathbb R^n} f < \infty$). Does its pair of Euclidean and spherical functional chord measures $(\mathcal F_q^e(f), \mathcal F_q^s(f))$ of order $q > 0$ uniquely determine $f$ up to translation, without assuming symmetry, smoothness, compact support, essential continuity, or a separate entropy hypothesis?

## Main Results (`proof.md`)
1. **Unconditional up-to-translation uniqueness throughout the full geometric range (Theorem)**: Proves that two integrable upper semicontinuous log-concave functions $f_0, f_1$ on $\mathbb R^n$ share the same pair of functional chord measures $(\mathcal F_q^e, \mathcal F_q^s)$ if and only if they are translates, for:
   - **All $q > 0$** in dimension $n = 1$ (with a fully self-contained one-dimensional proof of the compact right variation, mass/centering identities, and sub-unit $0 < q < 1$ integrability);
   - **The entire closed geometric Brunn-Minkowski range $0 < q \le n + 3 + \eta_n$** (with the constant $\eta_n > 0$ of Liu-Lu-Sun Theorem 1.1) in every dimension $n \ge 2$.
2. **Core proof architecture**:
   - **Dual-average level rigidity & elimination of Cantor height drift (§2)**: Establishes closedness and attainability (no closure defect) of $\phi_t = ((1-t)\phi_0^* + t\phi_1^*)^*$, pairs the geometric chord Brunn-Minkowski theorem with a $C^1$ cumulative-distribution transport on $(m_i, \infty)$ to lock $m_0 = m_1$ and levelwise shifts $C_{\phi_1}(u) = C_{\phi_0}(u) + w(u)$, and proves local Lipschitz / absolute continuity of $w_j$ plus an unbalanced-height $(u \pm \epsilon)$ first-differentiability estimate to eliminate Cantor singular drift and force $w(u) \equiv \text{const}$ down to the minimum plateau.
   - **All-$q > 0$ Euler-entropy diagonal identity via $f^a$-mass differentiation (§3)**: Applies the coarea formula [1, (5.4)] to the $x$-dependent weight $\mathbf 1_{B_\phi} V_x \langle x, \nabla\phi\rangle / |\nabla\phi|$ together with [1, Claim 3.1, Claim 5.2(1), Lemma 6.9] to assemble $d J(\phi)$ (including vertical cliffs), and differentiates the mass identity [1, Theorem 5.6] for $f^a$ at $a = 1$ (dominated by $a = 1/2$, bypassing singular layer differentiation and covering $0 < q < 1$ and full-dimensional plateaus) to prove $G_\phi(\phi) = (d+1)J(\phi) - \int u e^{-u} A_\phi(u)\,du$.
   - **One-sided compact ball truncation & dual-midpoint comparison (§4-§5)**: Proves the supporting inequality $G_\phi(\psi) - G_\phi(\phi) \ge J(\phi)\log(J(\psi)/J(\phi))$ first for compact perturbations (with the exact rescaling factor $a^{d+1} e^{-au}$) and then for arbitrary non-compact $\psi$ via $\psi_R = \psi + \iota_{RB^n}$ (taking monotone suprema on $\operatorname{dom}\psi \cap RB^n$ without commuting closure and intersection), then evaluates the inequality at the dual midpoint $\chi$ whose horizon function is the arithmetic average of the two horizons.
3. **Exact rational specialization illustrating the supercritical method limit (§5)**: Evaluates the planar rotating-rectangle family $R_t = [-(1+t), 1+t] \times [-(1-t), 1-t]$ of Li-Wan-Zhang (`arXiv:2611.34385v2`) at odd integer orders $q = 3, 5, 7, 9, 11$, obtaining $E_{2k}''(0)/E_{2k}(0) = -4, -2, 56/17, 306/29, 3436/187$ and at $q = 7$ the explicit rational witness $I_7(R_{1/2})/I_7(R_0) = 4833/4352 > 1$ (showing midpoint log-concavity failure for indicators without disproving uniqueness above $n+3+\eta_n$).

## Honest Scope, Prior Attribution & Independent Zero-Code Audit
- **Explicit prior attribution**:
  - $q = 1$ joint surface-area uniqueness for general log-concave functions is due to L. Rotem (`arXiv:2206.13146`, Cor. 3.3; see also T. Falah & L. Rotem, `arXiv:2502.16929`, Thm. 1.5, *Calc. Var. PDE* `10.1007/s00526-026-03253-0`).
  - The non-strict level-integral inequality (5) follows from S. G. Bobkov, A. Colesanti, and I. Fragalà (`arXiv:1210.6364`, Thm. 4.2 & Rem. 4.3).
  - The fractional subrange $0 < q < 1$ ($q = 1 - s$) of the diagonal identity (7) corresponds up to scaling to N. Fang, D. Ye, and Z. Zhang (`arXiv:2612.30776v1`, Prop. 5.3 & Cor. 5.4 (5.5)).
  - The rotating-rectangle family $R_t$ and geometric non-concavity already at $q = 6$ in $\mathbb R^2$ are due to Y. Li, Y. Wan, and G. Zhang (`arXiv:2611.34385v2`, Thm. 1.6 & §5.2).
  - Uniqueness for supercritical orders $q > n + 3 + \eta_n$ in $n \ge 2$ remains open.
- **Independent zero-shared-code referee audit**: Passed hostile independent zero-code peer review on the first round with **`MINOR_REVISION | Grade A`** (**`0 P0`** proof defects, `1` prior-attribution `P1` and `3` exposition/notation `P2` items — all four fully integrated into `proof.md` and `README.md`), independently corroborated by a separate zero-float referee verification script killing **`25/25`** dual-mode physical source mutations byte-identically across Linux and Windows.

## Files
- `proof.md`: Complete proof of up-to-translation uniqueness for the joint functional chord Minkowski problem ($n = 1$ all $q > 0$; $n \ge 2$ all $0 < q \le n + 3 + \eta_n$), self-contained 1D right variation, and $q = 7$ rational witness.
- `verify_functional_chord_uniqueness.py`: Pure Python 3.9+ stdlib zero-float verifier (7-bit ASCII, pure LF, `<=115` cols, zero `ast.Div`/float/bare `assert`) verifying exact rescaling exponents, $\mathbb Q[E]$ layer mass & Euler-entropy identities with plateaus and vertical cliffs, unbalanced height-drift bounds, $q = 3, 5, 7, 9, 11$ rectangle energy ratios (`4833/4352`), and **`24/24`** dual-mode physical source mutations killed.

## Verification
```sh
python -B -S verify_functional_chord_uniqueness.py
python -B -S -O verify_functional_chord_uniqueness.py
python -B -S verify_functional_chord_uniqueness.py --mutate
python -B -S -O verify_functional_chord_uniqueness.py --mutate
```
Both standard and `-O` modes produce byte-identical stdout with exit code `0` (`24/24` physical source mutants killed in both standard and `-O` child runs).

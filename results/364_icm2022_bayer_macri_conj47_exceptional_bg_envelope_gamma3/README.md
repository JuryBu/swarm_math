# Sharp Generalized Bogomolov–Gieseker Envelopes on Exceptional-Support Tilt-Semistable Objects, Staggered $B$-Field Positive Lifts, and Universal Codimension-$3$ Vanishing for Multi-Point Blowups of $\mathbb{P}^n$

## Target Problem, Contribution Stratification, and Scope

- **Target Problem**: **A. Bayer and E. Macrì**, ICM 2022 Invited Lecture (*Proc. ICM 2022*, Vol. 3, EMS Press, pp. 2172–2195, `doi:10.4171/ICM2022/80`; `arXiv:2201.03654v1`, **§§4.1–4.2, eq. (4.1), Definition 4.5, and Conjecture 4.7**). On a smooth connected complex projective polarized variety $(X, H)$ of dimension $n \ge 3$, Conjecture 4.7 asks whether there exist a twisting class $\gamma = e^{-B}(1, 0, -\Gamma, \gamma_3, \dots)$ with $H^{n-2}\Gamma = 0$ and an upper semicontinuous function $f \colon \mathbb{R} \to \mathbb{R}$ such that the third-order quadratic form $Q_{A, \beta}(v^\gamma(F)) \ge 0$ holds for every tilt-semistable object $F \in \mathrm{Coh}^\gamma_{H, \beta}(X)$ whenever $A > \max(\beta^2/2, f(\beta))$ (writing $A = \beta^2/2 + t$, $t > 0$).
- **Explicit Stratification of Results**:
  1. **Layer I — Core Original Results** (`proof.md`, §§3–4): On $X = \mathrm{Bl}_{p_1, \dots, p_k}\mathbb{P}^n_{\mathbb{C}}$ ($n \ge 3$, $k \ge 1$) with very ample polarization $H = a h - \sum_{i=1}^k E_i$ ($a > k$, $V = a^n - k$), rational $B$-field ($B_0 := H^{n-1}B$, $B|_{E_i} = b_i L$), and $H$-orthogonal $\Gamma$ ($g_i := H^{n-3}\Gamma e_i$), under phase integrality $B_0 + V(\frac{1}{2} - b_i) \in \mathbb{Z}$ for all $i$:
     - **Theorem 3.2 (Exact Pointwise Third-Order BG Envelope)**: At every $(\beta, t) \in \mathbb{R} \times \mathbb{R}_{>0}$, $Q_{\beta^2/2 + t, \beta}(v^\gamma(F)) \ge 0$ holds for **every** ambient tilt-semistable object $F \in \mathrm{Coh}^\gamma_{H, \beta}(X)$ whose cohomological set-theoretic support lies in $\bigcup_{i=1}^k E_i$ (covering arbitrary possibly non-reduced thick supports via global scheme-theoretic reduction $I_{E_i}M = 0$, arbitrary generic ranks via Koseki's counterexample restriction lemma, and lower-dimensional supports) **if and only if**
       $$t \;\ge\; L_{B, g}(\beta) \;:=\; \max_{1 \le i \le k}\left(\frac{1}{8} - \frac{d_*(\beta + b_i)^2}{2} - 3 g_i\right), \qquad d_*(y) := \operatorname{dist}\!\left(y,\, \mathbb{Z} + \tfrac{1}{2}\right),$$
       with equality attained pointwise by actual ambient tilt-semistable exceptional line-bundle pushforwards $T_{i, m} = i_{i*}\mathcal{O}_{E_i}(m)$.
     - **Corollary 4.1 (Exact $\Gamma$-Restoration Cone)**: On this exceptional-support class with fixed $B$, the critical parabola $t > 0$ holds everywhere if and only if $H^{n-3}\Gamma e_i \ge 1/24$ for all $i$, with sharpest nonnegative constant lift $\max(0, \frac{1}{8} - 3\min_i g_i)$ and explicit $H$-orthogonal realization $\Gamma(g) = \frac{\sum g_i}{a^{n-2}} h^2 + \sum_{i=1}^k g_i e_i^2$ (e.g., $\Gamma_* = \frac{1}{216}h^2 + \frac{1}{24}e_1^2$ on $\mathrm{Bl}_p\mathbb{P}^4$ with $a = 3, V = 80$).
     - **Corollary 4.2 (All-Dimension Untwisted Counterexamples)**: For $B = \Gamma = \gamma_3 = 0$, $a > k$, $a \equiv k \pmod 2$, $Q_{3/16, 1/2}(v(T_{i, 0})) = -1/16 < 0$ refutes the untwisted critical parabola for the full category in every dimension $n \ge 3$ and every $k \ge 1$.
     - **Corollary 4.3 (Staggered Non-Parallel $B$-Field Everywhere-Positive Lift)**: For $k \ge 2$, $a = 3k$, $b_i = (i-1)/k$, $B = \frac{\sum b_i}{a^{n-1}}h - \sum_{i=1}^k b_i e_i$, and fixed $\Gamma = 0$, **every** full-category candidate bound $f$ satisfies $\inf_{\beta \in \mathbb{R}}(f(\beta) - \beta^2/2) \ge (1 - k^{-2})/8 > 0$ ($3/32$ for $k = 2$), sharp on the exceptional-support class (allowing $\Gamma$ to vary with $g_i = 1/24$ restores $t > 0$ on the exceptional-support class).
  2. **Layer II — Consequences of Existing General Theory (with Self-Contained Proofs) & Structural Identities** (`proof.md`, §§1.3, 2, 5):
     - **All-Dimensional Tilt Foundation & Coordinate Dictionary (`proof.md`, §1.3)**: Replaces 3D-only citations ([BMT14], [BMS16]) with **Liu–Mao** (`arXiv:2605.13808v1`, §7.1, Theorems 9.8–9.9 — including rank-$0$ walls Thm. 9.9(b) — and Lemma 9.12) and **Li–Liu–Perry–Zhao** (`arXiv:2610.18595v1`, §2.2, Proposition 2.7(a,b) and Lemma 2.8 for arbitrary real divisor $B$, $n \ge 3$, $\varepsilon = 0$ in characteristic zero), giving the exact coordinate conversion: fixed divisor $B$ (not $B_0$), effective twist $B + \beta H$, $\alpha^2 = 2t$, slope shift $\nu^{\mathrm{LLPZ}}_{\alpha, \beta} = \nu_{A, \beta} - \beta$, and parallel-shift invariance of $\Delta$.
     - **Proposition 2.1 (All-Half-Plane Semistability of $T_{i, m}$)**: Explicitly noted as a one-step corollary of central-ray lattice semistability plus semicircular propagation (**Li–Liu–Perry–Zhao**, Lemma 2.8) and $\mathcal{O}_X(mH)$-twisting, accompanied by a self-contained rank-untruncated all-integer wall-elimination proof and the non-integrality radius bound $D \le \frac{1}{4 V^2 R^2}$ ($R \neq 0$, with $R = 0$ treated separately as a wall-free parallel class).
     - **Proposition 5.3 (Universal Pairing Vanishing $H^{n-3}\gamma_3 = 0$)**: Applies the structure-sheaf stability already recorded in **Bayer–Macrì** (ICM 2022, Remark 4.8) — with a self-contained verification retained at $\beta = \pm 1/V$ — to show that on any smooth connected complex projective $n$-fold ($n \ge 3$) with $B = 0$ or $B \in \mathbb{Q}H$, any finite full-category bound $f$ forces the numerical pairing $H^{n-3}\gamma_3 = 0$ (regardless of $H$-orthogonal $\Gamma$; this does not assert $\gamma_3 = 0$ in $\mathrm{CH}^3_{\mathrm{num}}$ when $n \ge 4$).
     - **Propositions 5.1–5.2 & Remark 5.4**: Exact linear variation under orthogonal $(\Gamma, \gamma_3)$, parallel $H$-shift covariance, common-slope $Q/d$ additivity and $\Delta$-variance monotonicity, and the delimited $4$-component truncated kernel threshold $1 < K < 3s$ ($s > 1/3$) together with the $n \ge 4$ skyscraper obstruction.
  3. **Delimited Prior-Art Attribution & Honest Scope Boundaries** (`proof.md`, §6.1):
     - Explicitly credits **Schmidt** (`1602.05055`) and **Martinez–Schmidt** (`1708.08567`) for threefold blowup/contraction counterexamples, **Bayer–Macrì** (`0912.0043`, Lemma 3.1) and **Bousseau** (`1909.02985`) for the conceptual precedent of negative-normal scheme-theoretic support reduction on local $\mathbb{P}^2$ ($\mathcal{O}(-3)$), **Koseki** (`2008.09799v2`, Def. 3.2, Lemmas 3.1 & 3.3) for the minimal-discriminant counterexample restriction lemma, and **Cheng–Feyzbakhsh** (`2607.04788`, Thm. 1.2, Cor. 1.3) for threefold double-tilting and inverse-normal-Todd weak BMT inequalities beyond existence alone.
     - Explicitly states that general Conjecture 4.7 remains open (positive-rank objects, transverse torsion sheaves, arbitrary polarizations, and full-category sufficiency of $\Gamma_*$ are not claimed), and that absence of a match in public literature searches is not a proof of absolute priority.

## Files & Reproducible Verification

**Honest separation of proofs and finite certificates**: All categorical, wall-chamber, restriction-lemma, thick-support ideal-annihilation, and cohomological arguments reside in [`proof.md`](proof.md). The standalone script [`verify_bayer_macri_conj47_exceptional_bg.py`](verify_bayer_macri_conj47_exceptional_bg.py) certifies all finite exact rational, Chow/Todd/HRR, Koszul/GRR, multivariate polynomial coefficient, staggered-mesh covering, and boundary-axis identities.

| File | Description |
|---|---|
| [`proof.md`](proof.md) | Complete self-contained research paper (Abstract, Sections 1–6, explicit contribution hierarchy, all-dimensional ICM–LLPZ coordinate dictionary, complete proofs of Lemma 1.1, Proposition 2.1, Lemma 3.1, Theorem 3.2, Corollaries 4.1–4.3, Propositions 5.1–5.3, Remark 5.4, primary-source comparison table, and 23-entry bibliography) |
| [`verify_bayer_macri_conj47_exceptional_bg.py`](verify_bayer_macri_conj47_exceptional_bg.py) | Standalone offline Python 3.9+ stdlib-only exact rational & multivariate polynomial verifier (pure 7-bit ASCII, pure LF, $\le 107$ cols, no shebang, zero floats, zero `ast.Div`, zero bare `assert`, zero `Path.write_text`) with `--mutate` executing `60` physical single-site semantic source mutations in isolated temporary files and subprocesses |

### Verification Commands

```sh
PYTHONUTF8=0 python -B -S verify_bayer_macri_conj47_exceptional_bg.py
PYTHONUTF8=0 python -B -S -O verify_bayer_macri_conj47_exceptional_bg.py
PYTHONUTF8=0 python -B -S verify_bayer_macri_conj47_exceptional_bg.py --mutate
PYTHONUTF8=0 python -B -S -O verify_bayer_macri_conj47_exceptional_bg.py --mutate
```

### Verified Execution Record

Tested on Windows x86-64 under **CPython 3.9.13** (`PYTHONUTF8=0`), comparing `-B -S` and `-B -S -O` byte-for-byte:

- **Script file**: `verify_bayer_macri_conj47_exceptional_bg.py` — `25,334` bytes (`678` lines, max width `107 <= 115`, pure 7-bit ASCII, pure LF, Python 3.9 AST validated with `0` floats, `0` `ast.Div`, `0` `ast.Assert`, `0` `Path.write_text`), SHA-256 `cffe54f91f4dd9a464714e5092246daa8727a424ba07adde3e4b6606da9fba25`.
- All four runs exited with code `0`, `0` bytes on `stderr`, and byte-identical ASCII/LF `stdout` between `-B -S` and `-B -S -O`:

| Command Mode | `stdout` Bytes | Shared Dual-Mode `stdout` SHA-256 |
|---|---:|---|
| Default (no flags) | `189` | `40fd9eecb5e70dd7e8fca9222e034da217e19015239393cfb9fdf602a90aa36f` |
| `--mutate` (`60/60` physical source mutants killed) | `238` | `071f74d23c4fd352d786321652a4ae9d256f41453c262d842013b7caa6bb5472` |

Exact `--mutate` `stdout` (identical in `-B -S` and `-B -S -O`, trailing LF):

```text
Blowup Chow/Todd/HRR/Koszul (n=3..9): OK
Formal Q/LLPZ/shift/Gamma/wall/GRR/star/Koseki/additivity/kernel identities: OK
Walls/parity/Bl_pP4/Gamma-cone/staggered B-mesh raw-Q (k=1..12): OK
Physical semantic source mutations: 60/60 killed
```

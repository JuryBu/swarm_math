# Diagonal Elements on Bi-Lipschitz Curve Fragments in Lipschitz-Free Spaces

## Problem Source
- **Paper**: Ramón J. Aliaga, Eva Pernecká, and Richard J. Smith, *A solution to the extreme point problem and other applications of Choquet theory to Lipschitz-free spaces*, *Transactions of the American Mathematical Society* (electronically published 19 November 2026), DOI: `10.1090/tran/9778`, `arXiv:2412.04312v2`.
- **Target**: **Question 1** (p. 12) — whether every bi-Lipschitz curve fragment $K = \phi(E)$ (with $E \subset \mathbb{R}$ compact, $|E| > 0$) admits an element of $\mathcal{F}(K)$ that is not a convex integral of molecules — and **Question 2** (p. 12) — whether every complete metric space $M$ whose Lipschitz-free space $\mathcal{F}(M)$ fails the Radon–Nikodým property admits a norm-attaining functional $f \in \mathrm{Lip}_0(M)$ that is not strongly norm-attaining.

## Main Results
For every complete pointed metric space $(M, o)$ containing a bi-Lipschitz image of a compact $E \subset \mathbb{R}$ with $|E| > 0$:
1. **Unconditional existence of calibrated diagonal elements (Main Theorem)**: There exist $0 \neq m \in \mathcal{F}(M)$ and $f \in \mathrm{Lip}_0(M)$ with $\|f\|_{\mathrm{Lip}} = 1$, $\langle f, m \rangle = \|m\|$, and $|f(x) - f(y)| < d(x, y)$ for **every** pair of distinct points $x \neq y$ in $M$. Consequently every optimal de Leeuw representation $\pi$ of $m$ satisfies $\pi(\widetilde{M}) = 0$, so $m$ is diagonal and not a convex integral of molecules.
2. **Self-contained mechanism**:
   - Affine gap interpolation of $\delta \circ \phi$ in $\mathcal{F}(M)$ followed by arc-length reparametrization yields a $1$-Lipschitz path $W: [0, S] \to \mathcal{F}(M)$ of metric speed $1$ a.e. that preserves chord lengths on $E' = \ell(E)$.
   - On a positive-measure compact Egorov piece $H_0 \subset E'$ of uniform metric speed $1$, removing periodic open strips of period $h_j = r_{j+1}/8$ and density $p_j = 2^{-j-2}$ at Tonelli-averaged phases leaves a compact $D \subset H_0$ ($|D| \ge \frac{3}{4}|H_0| > 0$) satisfying $|D \cap [s, t]| < \|W(t) - W(s)\|$ for all $s < t$ in $D$.
   - Averaging the clipped upper/lower McShane envelopes $G_q(x) = \max(l(x), \min(q, u(x)))$ against a full-support probability law on $\mathbb{R}$ extends $g(\psi(t)) = |D \cap [0, t]|$ to a globally strictly short $1$-Lipschitz calibration $G$ on all of $M$, without needing any heredity or separability assumption.
   - A contractive step-function extension $T: L^1[0, S] \to \mathcal{F}(M)$ defines $m = T\mathbf{1}_D$ directly without Banach-valued differentiation, yielding $|D| = \langle f, m \rangle = \|m\| > 0$.
3. **Complete resolution of Questions 1 & 2**: Together with [1, Theorem 4.1] and [4, Theorem C, Corollary 1.12], for every complete pointed metric space $M$, every element of $\mathcal{F}(M)$ is a convex integral of molecules if and only if $M$ is purely $1$-unrectifiable, and whenever $\mathcal{F}(M)$ fails the Radon–Nikodým property, $f$ is norm-attaining but not strongly norm-attaining.

## Contents & Independent Verification
- `manuscript.md`: Complete, self-contained proof (all referee refinements incorporated, including Chiclana low-density attribution, Čech-completeness Borel note for nonseparable $M$, completeness quantifier in the corollaries, and full bibliographic citation for [4]).
- `verify_lipschitz_free_diagonal.py`: Primary offline pure Python 3.9+ stdlib verifier (`7,375` exact finite checks across arc length, gap interpolation, phase averaging, strict McShane extension, step-operator contraction, and calibration optimality + `24/24` single-line mathematical mutations via `--mutate`).
- `independent_verify_lipschitz_free_diagonal.py`: Zero-shared-code independent verifier written from scratch directly from `manuscript.md` (`13` polyline samples, `1,585` bent chord pairs including `520` gap-crossing pairs, `22`-point `37`-probe strict McShane average, `256` signed step inputs + `26/26` single-line physical mutations via `--mutate`).

```bash
python -B -S verify_lipschitz_free_diagonal.py
python -B -S -O verify_lipschitz_free_diagonal.py
python -B -S verify_lipschitz_free_diagonal.py --mutate
python -B -S independent_verify_lipschitz_free_diagonal.py
python -B -S -O independent_verify_lipschitz_free_diagonal.py
python -B -S independent_verify_lipschitz_free_diagonal.py --mutate
```

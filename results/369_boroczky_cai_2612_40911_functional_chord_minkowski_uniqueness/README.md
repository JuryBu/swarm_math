# Complete Well-Posedness for the Joint Functional Chord Minkowski Problem: Translation Rigidity, All-Order Unbounded Euler–Entropy Identity, and Sharp First-Moment $L^1$ Inverse Continuity (Böröczky–Cai, `arXiv:2612.40911v1`)

## Target Problem
- **Source**: Károly J. Böröczky and Xiaxing Cai, *Functional Chord Measures and Their Minkowski Problems*, `arXiv:2612.40911v1` (December 24, 2026), Theorems 1–2; paired with Yude Liu, Xinbao Lu, and Qiang Sun, *Brunn-Minkowski inequalities for chord integrals and fractional perimeters*, `arXiv:2611.36482v1` (November 26, 2026), Theorem 1.1, and Haizhong Li, Yao Wan, and Yijia Zhang, `arXiv:2611.34385v2`, Theorems 1.1 & 1.6.
- **Question**: Let $f = e^{-\phi}$ be an upper semicontinuous log-concave function on $\mathbb R^n$ with finite positive integral ($0 < \int_{\mathbb R^n} f < \infty$). Without assuming symmetry, boundary regularity, compact support, or strict log-concavity:
  1. Does the pair of Euclidean and spherical functional chord measures $(\mathcal F_q^e(f), \mathcal F_q^s(f))$ uniquely determine $f$ up to translation?
  2. When admissible data pairs $(\mu_j, \nu_j)$ converge weakly to an admissible limit $(\mu, \nu)$, what is the exact necessary and sufficient condition for the barycenter-normalized inverse solutions $f_j$ to converge in $L^1(\mathbb R^n)$ to the prescribed limit solution $f$?

## Main Results (`proof.md` — Complete Well-Posedness In-Place Upgrade)

1. **Unconditional Translation Identification Across the Full Geometric Range (Theorem 1)**: Two positive-integral upper semicontinuous log-concave functions $f_0, f_1$ share the same pair $(\mathcal F_q^e, \mathcal F_q^s)$ if and only if $f_1(x) = f_0(x - x_0)$ for a unique $x_0 \in \mathbb R^n$, for:
   - **All $q > 0$** in dimension $n = 1$ (self-contained signed interval variations and existence without higher-dimensional black boxes);
   - **All $0 < q \le n + 3 + \eta_n$** in every dimension $n \ge 2$ (with exact order-by-order dependency tracking: Liu–Lu–Sun for $0 < q < 1$ and $n+1 < q \le n+3+\eta_n$; classical Brunn–Minkowski / Falah–Rotem for $q = 1$; Li–Wan–Zhang or Liu–Lu–Sun for $1 < q \le n+1$).
2. **All-$q > 0$ Unbounded Diagonal Euler–Entropy Identity & One-Sided Ball-Cutoff Monotonicity (Theorem 2)**: Independently of geometric Brunn–Minkowski inequalities, proves for *every* $n \ge 1$ and *every* $q > 0$ that $G_\phi(\phi) = (d+1)J(\phi) - \int_{\mathbb R} u e^{-u} A_\phi(u)\,du$ holds with finite absolute moments (including plateaus and vertical cliffs), and for all sufficiently large radii $R$ ($RB^n \cap \operatorname{int}\operatorname{dom}\phi \neq \varnothing$) the closed-ball cutoffs $\phi_R = \phi + \iota_{RB^n}$ satisfy $G_\phi(\phi_R) \le E_q(\phi)$ increasing to equality as $R \to \infty$ (generalizing Colesanti–Fragalà Prop. 3.11 / Rotem Thm. 1.5 / Falah–Rotem Prop. 6.1 from $q = 1$ to all $q > 0$).
3. **Cosmic Hemispherical Inverse Continuity & Sharp Necessary-and-Sufficient First-Moment Criterion (Theorem 3)**:
   - Establishes uniform directional nondegeneracy, uniform lower cones, epi-compactness, varying-test Portmanteau, and compactly supported recovery sequences on the compactified data hemisphere $H$ to prove continuity of the barycenter-normalized inverse map into $L^1(\mathbb R^n)$ under cosmic weak convergence.
   - Under separate narrow convergence $\mu_j \Rightarrow \mu$ and $\nu_j \Rightarrow \nu$ to an admissible limit, proves that the barycenter-normalized solutions converge in $L^1(\mathbb R^n)$ to the prescribed limit solution **if and only if** the Euclidean absolute first moments are uniformly integrable ($\lim_{R\to\infty}\sup_j \int_{|y|>R} |y|\,d\mu_j = 0$), proving necessity via two-sided parallel/erosion ball perturbations ($K + tB$ and $K \ominus |t|B$) and log-concavity secant sandwiching.
   - **Sharp admissible counterexample to mere moment boundedness (§6)**: Constructs explicit centered admissible one-dimensional data at $q = 1$ ($\phi_j(x) = |x|$ on $[-a,a]$ with $a = \log 2$, slope $j$ outside) whose Euclidean absolute first moments are identically $2$ while the narrow limit has moment $1$: the actual $L^1$ limit $k(x) = e^{-|x|}\mathbf{1}_{[-a,a]}$ differs from the prescribed limit solution $h(x) = e^{-|x|}/2$ by $\|k - h\|_1 = 1$ (so $\|g_j - h\|_1 \to 1$; e.g. $3/4$ at $j = 2$), showing uniform first-moment boundedness alone fails even when every approximating pair and the separate limit are admissible.
4. **Method Boundaries (§7)**: Exact rational witnesses for the planar rotating-rectangle family $R_t$ of Li–Wan–Zhang ($I_7(R_{1/2})/I_7(R_0) = 4833/4352 > 1$) and the levelwise $p = 2$ Firey sum non-log-concavity ($5, 7, 11$ with $2\cdot 7 < 5 + 11$), illustrating method barriers without claiming nonuniqueness.

## Honest Scope, Prior Attribution & Independent Zero-Code Audits

- **Explicit prior attribution**:
  - Existence for general non-even admissible data is Theorem 2 of Károly J. Böröczky and Xiaxing Cai (`arXiv:2612.40911v1`);
  - Order-$1$ uniqueness, closed-ball tests, diagonal entropy, cosmic directional estimates, and continuity are due to Colesanti–Fragalà (*Adv. Math.* 244 (2013), Prop. 3.11), Rotem (`arXiv:2206.13146`, Thm. 1.5 & Cor. 3.3), and Falah–Rotem (`arXiv:2502.16929`, *Calc. Var. PDE* `10.1007/s00526-026-03253-0`, Prop. 6.1, Lem. 6.3, Ex. 1.6, Thms. 1.5, 1.9–1.10);
  - Non-strict level inequality (5) follows from Bobkov–Colesanti–Fragalà (`arXiv:1210.6364`, Thm. 4.2 & Rem. 4.3); fractional $0 < q < 1$ diagonal identity matches Fang–Ye–Zhang (`arXiv:2612.30776v1`, Prop. 5.3 & Cor. 5.4); rotating rectangles $R_t$ are due to Li–Wan–Zhang (`arXiv:2611.34385v2`, Thm. 1.6 & §5.2).
  - Uniqueness for supercritical orders $q > n + 3 + \eta_n$ in $n \ge 2$ remains open.
- **Independent zero-shared-code referee audits**:
  - **Round 1 (Uniqueness core)**: Passed independent zero-code audit with `0 P0`, `1` attribution P1, `3` P2 (all integrated; `25/25` referee mutations killed).
  - **Round 2 (Complete well-posedness & sharp iff $L^1$ stability upgrade)**: Passed independent zero-code audit with **`MINOR_REVISION`, `0 P0`, `0 P1`, `4 P2`** — all 4 P2 refinements integrated verbatim into [`proof.md`](proof.md) (sufficiently large cutoff radii in Theorem 2, explicit order-$1$ diagonal/cutoff and cosmic stability citations including Colesanti–Fragalà / Rotem / Falah–Rotem Lemma 6.3 & Exercise 1.6 distinction, exact $\|g_j - h\|_1 \to 1$ vs finite-$j$ gap $3/4$, and explicit separation of subsequential vs eventual whole-sequence lower cones), independently corroborated by a referee script killing `22/22` (`44/44` dual-mode) physical source mutations.

## Files
- `proof.md`: Complete standalone manuscript proving Theorems 1–3 (identification, all-$q>0$ unbounded diagonal/cutoff, cosmic inverse continuity & sharp iff uniform-integrability criterion, truncated-Laplace counterexample, and method-boundary witnesses).
- `verify_functional_chord_uniqueness.py`: Original pure Python 3.9+ stdlib zero-float verifier (`24/24` dual-mode physical source mutations killed).
- `verify_functional_chord_wellposedness.py`: Upgraded pure Python 3.9+ stdlib zero-float verifier (7-bit ASCII, pure LF, zero `ast.Div`/float/bare `assert`, covering truncated-Laplace moment escape $2\to 1$ & $L^1$ gap $1$, tilted cone $3/2>5/4$, smooth shear $+59/4000$, asymmetric plateau/cliff 1D Euler identity, two-sided parallel/erosion ball secants, cosmic hemispherical lift, $4833/4352$, Firey $5,7,11$, and **`24/24` (`48/48` dual-mode)** physical source mutations killed).

## Verification
```sh
python -B -S verify_functional_chord_uniqueness.py
python -B -S verify_functional_chord_uniqueness.py --mutate
python -B -S -O verify_functional_chord_uniqueness.py --mutate

python -B -S verify_functional_chord_wellposedness.py
python -B -S verify_functional_chord_wellposedness.py --mutate
python -B -S -O verify_functional_chord_wellposedness.py --mutate
```
Both standard and `-O` modes produce byte-identical stdout with exit code `0`.

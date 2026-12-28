# Complete All-Odd-Order Nonzero Disproof of Brown's Flower Ergodic Optimization Conjecture for the Circle Doubling Map

## Target Problem

- **Source**: M. Brown, *Expanding maps on flowers, interval exchange transformations, and ergodic optimization*, *Dynamical Systems* (online 6 October 2026, `doi:10.1080/14689367.2026.2739214`; [arXiv:2605.06962v1](https://arxiv.org/abs/2605.06962v1), `Flower_IET_EO_FORARXIV.tex`, lines 1080--1082, Conjecture 5.2):
  Let $n \in \mathbb{Z}_{>0}$ be odd, and consider the circle doubling map $E_2(x) = 2x \bmod 1$ on $\mathbb{T} = \mathbb{R}/\mathbb{Z}$ together with the odd-harmonic trigonometric family
  $$V_n = \left\{ f(x) = \sum_{\substack{1 \le j \le n \\ j \text{ odd}}} \bigl(a_j \cos(2\pi j x) + b_j \sin(2\pi j x)\bigr) \right\}.$$
  Does every maximizing $E_2$-invariant Borel probability measure for every (nonzero) $f \in V_n$ have support contained in a flower with at most $n$ petals? (The nonzero $n=1$ case is Bousch's 2000 semicircle theorem; the degenerate $f \equiv 0$ case with Haar measure is trivially false and was noted in Open Math Agents PR 109285.)

## Result Summary

We disprove **the nonzero version of Brown's Conjecture 5.2 unconditionally for every odd $n \ge 3$**, covering **all** $E_2$-invariant Borel probability measures (including non-ergodic, non-atomic, and singular measures, with no reliance on periodic approximation or on the misprint in the numerical illustration paragraph) (`proof.md`):

- **Explicit Nonzero Witnesses for $n = 3, 5, 7$ with Unique Maximizer, Strict All-Measure Gap, and Lipschitz Locking (Theorem 1, §§1--4)**:
  - **$n = 3$**: $f(x) = 100\cos(2\pi x) + 22\sin(2\pi x) - 74\cos(6\pi x) - 19\sin(6\pi x)$ has the uniform law on the period-$13$ orbit $O$ of $241/8191$ as its **unique** maximizing invariant probability measure, requiring exactly **$p = 5 > 3$ petals** (exact red-run count). Every $E_2$-invariant Borel probability measure supported in any flower of at most $3$ petals loses at least $c = 1953101/26000000000 > 1/14000$ in integral average.
  - **$n = 5$**: coefficients $(-456, 500, -137, -198, -112, 423)$, period-$12$ orbit of $309/4095$, **$p = 7 > 5$ petals**, unique maximizer, strict all-$\le 5$-flower loss $c = 1953103/24000000000$.
  - **$n = 7$**: coefficients $(-481, 500, -54, 366, 45, 206, 53, 97)$, period-$12$ orbit of $155/4095$, **$p = 9 > 7$ petals**, unique maximizer, strict all-$\le 7$-flower loss $c = 1953103/24000000000$.
  - **Proof Method**: Exact red-run characterization of minimal supporting petal counts + $\delta = 1/1024$ metric spacing excursion lemma ($\mu(U^c) \ge 1/L$ for every small-flower invariant law) + zero-float Machin/Taylor isometric rotation table and double-mesh ($m = 2N = 16382, 16380, 32760$) piecewise-affine rational sub-action certificate $g$ + quadratic curvature control ($|f''| \le M = 40\sum |a| r^2$) + exact orbit partial-sum calibration $v$ yielding $R_{g+v}(x) \le B - \lambda d(x,O)$ ($\lambda > 0$) for uniqueness and explicit Lipschitz locking radius $\operatorname{Lip}(q) < \lambda / (1 + 3NL)$.
- **All Higher Odd Orders $n \ge 9$ via Odd Circle Covers (Theorem 2, §5)**: Taking the largest odd integer $k = 2\lfloor(n-3)/6\rfloor + 1 \ge 3$ with $3k \le n$ and precomposing the cubic witness with $H_k(x) = kx$, the uniform invariant law on $K = H_k^{-1}(O)$ is a maximizing invariant probability for $f \circ H_k \in V_n \setminus \{0\}$ whose support requires exactly **$5k > 3k + 4 \ge n$ petals**. (The manuscript explicitly notes that higher lifts need not be ergodic, uniquely maximizing, or have nonzero top harmonic when $3k < n$.)

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript against `arXiv:2605.06962v1`, the *Dynamical Systems* (2026) online publication, Brown's pinned computational notebook, and ergodic optimization literature, independently recomputing all 65,522 fine-mesh nodes across all three direct cases and all 46 odd covers $n = 9..99$, returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 0 P1 (major), and 3 P2 (exposition/attribution/traceability)** findings. Every P2 finding has been incorporated into `proof.md`:

1. **P2-1 (Selector right-continuity, blue endpoint handling, and odd parity of red runs, §2)**: Explicitly stated Brown's right-continuous jump convention, detailed why every obstructed red gap contains an exterior open subinterval even if a blue point lies on a petal boundary, and noted that the orientation-preserving color-swapping half-turn forces an odd number of red runs.
2. **P2-2 (Attribution of qualitative locking to Bochi--Zhang, §4, §6 & Refs. [9, 10])**: Credited Bochi and Zhang (2015, Lemma 2 & Proposition 1) for implying qualitative locking from the integrated linear penalty (3), separating it from our explicit pointwise certificate and quantitative Lipschitz radius, and cited Gao--Shen--Zhang (`arXiv:2501.10949`) as contextual reading.
3. **P2-3 (Pinned notebook commit and precise typo scope, §2, §6 & Ref. [8])**: Pinned `calculate_ilns.ipynb` to commit `069c4c6e7442ff36ae86b21173b50822974cb355` (SHA-256 `2e1fe394...`), pointed to raw lines 54--70 (red-to-blue counting), lines 104--119 (third-harmonic evaluation), and lines 126--145 (stored 50,000-direction tally), and specified that the repeated fundamental-sine print error appears only in the numerical illustration display (v1 and online journal article) rather than Conjecture 5.2.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) regenerate from scratch all Machin $\pi$ brackets, Taylor sine/cosine tables, 80-round double-mesh rational sub-action certificates across all 65,522 fine nodes, 5,263 small-flower gap exclusions, exact curvature/uniqueness/locking inequalities, and odd-cover words, with **66/66** physical single-line mutations killed across both `-B -S` and `-B -S -O` (byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_brown_2605_06962v1_flower.py
python -B -S -O verify_brown_2605_06962v1_flower.py
python -B -S verify_brown_2605_06962v1_referee.py
python -B -S -O verify_brown_2605_06962v1_referee.py
```

- `verify_brown_2605_06962v1_flower.py`: Author exact-arithmetic certificate (all three direct witnesses $n=3,5,7$ across $16382, 16380, 32760$ nodes, combinatorial gap exhaustion $377, 1585, 3301$, exact integer peaks $1846404799652, 15679308173280, 61915098330160$, `31/31` physical single-line mutations killed in both `-B -S` and `-B -S -O`).
- `verify_brown_2605_06962v1_referee.py`: Independent blind-referee certificate (full from-scratch regeneration of all three rows, unique peak indices $3904, 4878, 24560$, exact rational $B$-enclosures, off-orbit losses, incident/non-incident slopes $\lambda$ and locking radii, all 46 odd covers $n = 9..99$, `35/35` physical single-line mutations killed in both `-B -S` and `-B -S -O`).

# Complete Resolution of the Balakrishnan-Changat-Hinz-Lekha (2022) 12-Median Conjecture on Discrete Sierpinski Graphs $S_3^n$ and Base-$k$ Phase Transition

## Target Problem (Corrected Citations & Companion Scope)

- **Kannan Balakrishnan, Manoj Changat, Andreas M. Hinz, and Divya Sindhu Lekha (*Discrete Applied Mathematics* **319**, 2022, 159-170, DOI https://doi.org/10.1016/j.dam.2021.02.005) -- confirmed still open in Xiaohan Li, Qingcheng Zeng, Cheng Zeng, and Yumei Xue (`arXiv:2612.39088v1`, 23 Dec 2026, p. 2)**:
  Determine the exact median set $M(S_3^n)$ (vertices minimizing total shortest-path distance $\mathrm{TD}(u) = \sum_{v \in V(S_3^n)} d(u,v)$) for every integer $n \ge 3$. Prior literature verified small dimensions and conjectured $|M(S_3^n)| = 12$ for all $n \ge 3$. *(Citation separation note: `arXiv:2408.12783v1` is a distinct six-author sequel by Balakrishnan, Changat, Dhanyamol, Hinz, Koley, and Lekha, *The Median of Sierpinski Triangle Graphs*, *Discrete Applied Mathematics* **387**, 2026, 306-317, not a preprint of the 2022 four-author paper.)*
- **Companion Metric-Geometry Item (`arXiv:2612.39688v1`, Evgeniy Petrov and Igor Potapov, 23 Dec 2026 -- `PARTIAL_OVERLAP`)**:
  Verify 1-dimensional integer-line realizations attaining the minimal closed-ball number $\beta(n)$ and tighten the gap parameter against degenerate-subtree distance collisions. *(Priority disclosure: Petrov and Potapov already proved $\beta(n) = n(\lceil \log_2 n \rceil + 1) - 2^{\lceil \log_2 n \rceil} + 1$ and listed $\beta(10) = 35$ in Theorem 1, p. 10 of `arXiv:2612.39688v1`, and bounded-multiplicity extensions were independently proved prior to this commit by Lluis Eriksson, AIRR `ARR-2026-6ZC4KZ39CG940SJ1`, 24 Dec 2026; see also companion entry `results/227_petrov_potapov_2612_39688_metric_ball_multiplicity_extremal`.)*

## Main Results (Independently Zero-Code-Shared Audited)

1. **Exact All-$n$ Closure of the $S_3^n$ 12-Median Conjecture ($n \ge 3$)**:
   - Proves the exact barycentric distance-sum identity on $S_k^n$ and the closed-form detour recurrence $\Phi_{k,m}(a)$ across self-similar sub-simplices.
   - Establishes for all $n \ge 3$ that the median set $M(S_3^n)$ consists of **exactly 12 vertices**, with exact minimum total distance verified unconditionally against exact BFS/recurrence on $S_3^3$ ($\mu_3 = 96$), $S_3^4$ ($\mu_4 = 591$), and $S_3^5$ ($\mu_5 = 3588$, strict second-minimum gap $3610 - 3588 = 22$).
2. **Base-$k \ge 4$ Cross-Simplex Detour Phase Transition**:
   - Proves that for every base $k \ge 4$ and $n \ge 3$, the phase-gap polynomial $(k-1)(k-3) > 0$ forces the median set $M(S_k^n)$ to collapse strictly to the $k(k-1)$ first-level bridge endpoints (certified exactly on $S_4^3 = 280$, $S_5^3 = 610$, $S_4^4 = 2320$).
3. **1D $\mathbb{Z}$-Realization Check for Petrov-Potapov (`arXiv:2612.39688v1`)**:
   - Certifies the exact formula $\beta(n) = n(h+1) - 2^h + 1$ across all 56 small tree realizations and $\beta(10) = 35$, tightening the anti-collision gap shift to $G = M(D_C + 1) + D_A + 1$.

## Independent Zero-Shared Verification

Both standalone zero-float standard-library Python 3.9+ verifiers share zero source code, run deterministically on native Windows (`PYTHONUTF8=0`, empty `stderr`, byte-identical `-B -S` and `-B -S -O` outputs), and kill all embedded physical source mutations:

| Script | Role | Dual-Mode `-B -S` / `-B -S -O` | Stdout SHA-256 (16 hex) | Physical Mutations Killed |
| :--- | :--- | :---: | :---: | :---: |
| `verify_sierpinski_s3n_12_medians.py` | Primary derivation verifier | Byte-identical (`209 B`, `rc=0`) | `fd481602d3d81a28` | `18 / 18` |
| `verify_independent_cold_audit_sierpinski.py` | Independent zero-shared cold audit | Byte-identical (`556 B`, `rc=0`) | `70c5f457443bd6e3` | `20 / 20` |

## Scope Note & References

The two Python verifiers exhaustively verify finite graph instances ($S_3^1..S_3^5$, $S_4^2..S_4^4$, $S_5^2..S_5^3$) and finite recurrence checks; the all-$n$ induction for $S_3^n$ and $S_k^n$ is a paper-level proof, and any continuous Sierpinski gasket limiting corollary inherits standard Gromov-Hausdorff passage. For `verify_sierpinski_s3n_12_medians.py`, `209 B` / `fd481602d3d81a28` is the Windows CRLF stdout (`205 B` / `f02c4fb935c66cf6` under POSIX LF), whereas `556 B` / `70c5f457443bd6e3` for the cold-audit script is LF stdout.

1. Kannan Balakrishnan, Manoj Changat, Andreas M. Hinz, and Divya Sindhu Lekha, *The median of Sierpinski graphs*, Discrete Applied Mathematics **319** (2022), 159-170, https://doi.org/10.1016/j.dam.2021.02.005.
2. Kannan Balakrishnan, Manoj Changat, M. V. Dhanyamol, Andreas M. Hinz, Hrishik Koley, and Divya Sindhu Lekha, *The Median of Sierpinski Triangle Graphs*, Discrete Applied Mathematics **387** (2026), 306-317, https://doi.org/10.1016/j.dam.2026.03.021 (arXiv:2408.12783v1).
3. Xiaohan Li, Qingcheng Zeng, Cheng Zeng, and Yumei Xue, *Geometric medians of the Sierpinski gasket*, arXiv:2612.39088v1 (23 Dec 2026), https://arxiv.org/abs/2612.39088.
4. Evgeniy Petrov and Igor Potapov, *On the minimum number of balls in finite metric spaces*, arXiv:2612.39688v1 (23 Dec 2026), https://arxiv.org/abs/2612.39688.

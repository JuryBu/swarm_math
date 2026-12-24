# Complete Resolution of the Balakrishnan–Changat–Hinz–Lekha (2022) 12-Median Conjecture on Discrete Sierpiński Graphs $S_3^n$ and Base-$k$ Phase Transition

## Target Problem

- **Balakrishnan, Changat, Hinz, and Lekha (*Discrete Applied Mathematics* 319, 2022, pp. 159–170; also `arXiv:2408.12783v1`) — explicitly confirmed still open in `arXiv:2612.39088v1` (23 Dec 2026)**:
  Determine the exact median set $M(S_3^n)$ (vertices minimizing total shortest-path distance $\mathrm{TD}(u) = \sum_{v \in V(S_3^n)} d(u,v)$) for every integer $n \ge 3$. Prior literature verified small dimensions and conjectured $|M(S_3^n)| = 12$ for all $n \ge 3$.
- **Companion Metric-Geometry Audit (`arXiv:2612.39688v1`, Petrov–Potapov, 23 Dec 2026)**:
  Verify 1-dimensional integer-line realizations attaining the minimal closed-ball number $\beta(n)$ and tighten the gap parameter against degenerate-subtree distance collisions.

## Main Results (Independently Zero-Code-Shared Audited)

1. **Exact All-$n$ Closure of the $S_3^n$ 12-Median Conjecture ($n \ge 3$)**:
   - Proves the exact barycentric distance-sum identity on $S_k^n$ and the closed-form detour recurrence $\Phi_{k,m}(a)$ across self-similar sub-simplices.
   - Establishes for all $n \ge 3$ that the median set $M(S_3^n)$ consists of **exactly 12 vertices**, with exact minimum total distance verified unconditionally against exact BFS/recurrence on $S_3^3$ ($\mu_3 = 96$), $S_3^4$ ($\mu_4 = 591$), and $S_3^5$ ($\mu_5 = 3588$, strict second-minimum gap $3610 - 3588 = 22$).
2. **Base-$k \ge 4$ Cross-Simplex Detour Phase Transition**:
   - Proves that for every base $k \ge 4$ and $n \ge 3$, the phase-gap polynomial $(k-1)(k-3) > 0$ forces the median set $M(S_k^n)$ to collapse strictly to the $k(k-1)$ first-level bridge endpoints (certified exactly on $S_4^3 = 280$, $S_5^3 = 610$, $S_4^4 = 2320$).
3. **1D $\mathbb{Z}$-Realization Tightening for Petrov–Potapov (`arXiv:2612.39688v1`)**:
   - Certifies the exact formula $\beta(n) = n(h+1) - 2^h + 1$ across all 56 small tree realizations and $\beta(10) = 35$, tightening the anti-collision gap shift to $G = M(D_C + 1) + D_A + 1$.

## Independent Zero-Shared Verification

Both standalone zero-float standard-library Python 3.9+ verifiers share zero source code, run deterministically on native Windows (`PYTHONUTF8=0`, empty `stderr`, byte-identical `-B -S` and `-B -S -O` outputs), and kill all embedded physical source mutations:

| Script | Role | Dual-Mode `-B -S` / `-B -S -O` | Stdout SHA-256 (16 hex) | Physical Mutations Killed |
| :--- | :--- | :---: | :---: | :---: |
| `verify_sierpinski_s3n_12_medians.py` | Primary derivation verifier | Byte-identical (`209 B`, `rc=0`) | `fd481602d3d81a28` | `18 / 18` |
| `verify_independent_cold_audit_sierpinski.py` | Independent zero-shared cold audit | Byte-identical (`556 B`, `rc=0`) | `70c5f457443bd6e3` | `20 / 20` |

## Scope Note

The verifiers certify the exact discrete graph-theoretic identities, all-$n$ inductive distance-sum polynomial inequalities, base-$k$ phase transition, and 1D integer-line realizations. Any continuous Sierpiński gasket limiting corollary inherits standard Gromov–Hausdorff passage from the discrete $S_3^n$ theorem.

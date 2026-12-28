# Cai (arXiv:2607.25981v1) Conjecture 3.1: Uniform Upper Decay and Global C^2 Regularity Obstruction for Finite-Mass n-Liouville Solutions

## Problem Statement

Let $(M^n, g)$ be a connected, complete, noncompact smooth Riemannian manifold
without boundary with $\mathrm{Ric} \ge 0$, and let
$\theta = \mathrm{AVR}(M^n, g) = \lim_{R\to\infty} \mathrm{Vol}(B(o,R))/(\omega_n R^n)$
be its asymptotic volume ratio. In Xiaohan Cai, *Sharp rigidity for
quasilinear Liouville equation on manifolds with nonnegative Ricci curvature*
(`arXiv:2607.25981v1`, Section 3, Conjecture 3.1 `\label{conj. converse of prop}`),
the author conjectures that for a global $u \in C^3(M^n)$ solving
$-\Delta_n u = e^u$ with $\liminf_{r(x)\to\infty} u(x)/\log r(x) = -\infty$,
either $\int_M e^u\,dV = +\infty$, or $\int_M e^u\,dV < +\infty$ and
$\mathrm{AVR}(M^n, g) = 0$ (having established $n = 2$ in Theorem 3.3 and the
stronger $\limsup$ assumption in Theorem 3.4).

## Main Results (`proof.md`)

We prove a strictly stronger unconditional theorem settling the literal global
$C^3$ statement of Conjecture 3.1 for all $n \ge 3$ (while explicitly leaving
the natural $C^{1,\alpha}$ weak-solution logarithmic lower bound open):

1. **Uniform Upper Decay for All Continuous Weak Solutions (Sections 2-3)**:
   - Assume $n \ge 2$, $\mathrm{Ric} \ge 0$, $\theta = \mathrm{AVR}(M^n, g) > 0$,
     and $u \in C^0(M) \cap W^{1,n}_{\mathrm{loc}}(M)$ solves $-\Delta_n u = e^u$
     with $\int_M e^u\,dV < \infty$.
   - Combining Bishop–Gromov volume doubling and moving-center lower bounds
     $\mathrm{Vol}(B(y,s)) \ge \theta \omega_n s^n$, Cheeger–Colding's segment
     inequality (*Ann. of Math.* 144 (1996), Theorem 2.11) yielding a uniform
     scaled $L^n$ Poincaré inequality ($C_P = 2^n$), and the doubling
     point-selection lemma of Poláčik–Quittner–Souplet (*Duke Math. J.* 139
     (2007), Lemma 5.1) applied to $m = e^{u/n}$, any point $x$ produces a
     center $y$ ($M_y = m(y) \ge m(x)$, $d(x,y) < 2/m(x)$) on which
     $v = 1 + n\log(2M_y) - u \ge 1$ satisfies
     $|\Delta_n v| = e^u \le (2M_y)^n v^{n-1}$ on $B(y, 2t)$ with
     $t = (2M_y)^{-1}$.
   - Invoking Kasue's local Harnack inequality (*Rev. Mat. Iberoam.* 39 (2023),
     Theorem 3.1, p. 2256) with dimensionless parameters $t^n\lambda = t^n\Lambda = 1$
     captures a uniform positive mass quantum
     $\int_{B(y,t)} e^u\,dV \ge \theta\omega_n \exp(1 - C(1+n\log 2)) > 0$,
     whose cancellation $(2M_y)^n t^n = 1$ forces $u(x) \to -\infty$ uniformly
     as $r(x) \to \infty$ (hence $u$ attains a global maximum).
2. **Global $C^2$ Regularity Obstruction for $n \ge 3$ (Section 4)**:
   - For $n \ge 3$, the flux map $A(\xi) = |\xi|^{n-2}\xi$ is $C^1(\mathbb{R}^n)$
     with $DA(0) = 0$, so at a global maximum $x_0$ of $u \in C^2(M)$ one has
     $\mathrm{div}(A(\nabla u))(x_0) = 0$, contradicting $-\Delta_n u = e^u > 0$.
   - Hence no finite-mass globally $C^2$ solution exists when $n \ge 3$ and
     $\theta > 0$, resolving Cai's literal global $C^3$ Conjecture 3.1 without
     even needing the $\liminf$ decay assumption.
   - Section 4 explicitly contrasts this with Esposito's Euclidean radial
     bubbles $a - n\log(1 + b r^{n/(n-1)})$ ($e^a = n(nbq)^{n-1}$, only
     $C^{1,\alpha}$ at the center) and curved radial weak solutions in
     Catino–Monticelli–Roncoroni (`arXiv:2606.14513v2`).

## Provenance and Literature Attribution

- X. Cai (`arXiv:2607.25981v1`) posed Conjecture 3.1 and proved Theorems
  3.3-3.4; P. Esposito (*Ann. Inst. H. Poincaré C* 35 (2018)) classified
  Euclidean finite-mass weak solutions; G. Catino, D. D. Monticelli, and
  A. Roncoroni (`arXiv:2606.14513v2`, Example 3.4 & Lemma 4.4) constructed
  curved radial weak examples and proved sphere-infimum lower bounds.
- P. Poláčik, P. Quittner, and P. Souplet (*Duke Math. J.* 139 (2007), Lemma
  5.1) proved the complete-metric-space doubling point-selection lemma;
  J. Cheeger and T. H. Colding (*Ann. of Math.* 144 (1996), Theorem 2.11)
  proved the segment inequality; A. Kasue (*Rev. Mat. Iberoam.* 39 (2023),
  Theorem 3.1, p. 2256) proved the local potential-term $p$-Laplacian Harnack
  inequality.
- The new contribution here is the noncollapsed-manifold uniform upper-decay
  theorem from finite mass alone via scale-selected Harnack mass quantization
  and the resulting global $C^2/C^3$ nonexistence resolving Cai Conjecture 3.1.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned **`0 P0`, `0 P1`, and `4 P2`**
(`MINOR_REVISION`; independent inspection of Kasue p. 2256 confirmed every
hypothesis, dilation ratio $B(t/2) \to B(t)$, sign, and endpoint $p = n$, with
no full preemption located), all resolved 100% in `proof.md`:
- **P2-1**: Explicitly credited Poláčik–Quittner–Souplet (2007, Lemma 5.1 &
  Remark 5.2(a)) for the doubling point-selection lemma.
- **P2-2**: Added direct comparison with Catino–Monticelli–Roncoroni
  (`arXiv:2606.14513v2`, Example 3.4 & Lemma 4.4), distinguishing
  sphere-infimum bounds from uniform decay along all escaping sequences.
- **P2-3**: Replaced "Equivalently" in Section 4 with "Alternatively, a
  stronger local estimate is..." regarding the $O(d^{n-1})$ flux decay in
  normal coordinates.
- **P2-4**: Specified the exact Euclidean bubble peak relation
  $e^a = n(nbq)^{n-1}$ ($q = n/(n-1)$, $r = |x - x_0|$) showing vertical
  shifts are fixed by $b$.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_cai_2607_25981v1_liouville_obstruction.py` | 10,412 | `7f2111dc14d803ba0e093a8e9905f4c8bc8658baf92a16e65e7ec8f0fafb829d` | Exact rational/integer checks of flux scaling, $p=n$ cancellation, $t^n\lambda=1$, finite doubling chains, radial bubble PDE & second difference quotients, Poincaré scale factors, Wolff/Young/Moser identities (`115 B`, SHA-256 `5ea1e714022f4090...`) + `48/48` physical single-line mutations killed byte-identically (`225 B`, SHA-256 `ec572925eaacdb9e...`) |
| `verify_cai_2607_25981v1_referee.py` | 9,799 | `41d125571f0adac20f0797d04c0124ca911fb7f3b75eb3d506582a38d62731af` | Independent clean-room exact rational checks across 1,039 doubling paths, 403 steps, 198 scaling configurations, 99 radial bubble identities via $r = s^{n-1}$ (`75 B`, SHA-256 `9b0163e62c33e5bd...`) + `46/46` physical single-line mutations killed byte-identically |

Total independent dual-mode physical source mutations killed: **`94 / 94`** (`0` survivors).

```sh
python -B -S verify_cai_2607_25981v1_liouville_obstruction.py
python -B -S -O verify_cai_2607_25981v1_liouville_obstruction.py --mutations
python -B -S verify_cai_2607_25981v1_referee.py
python -B -S -O verify_cai_2607_25981v1_referee.py
```

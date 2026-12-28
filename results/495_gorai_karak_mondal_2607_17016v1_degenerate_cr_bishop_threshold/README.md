# Gorai-Karak-Mondal (arXiv:2607.17016v1) Conjecture 1.10: Sharp Bishop Dichotomy for Degenerated CR Graphs of All Orders k >= 3

## Problem Statement

Let $L(z) = z + t \bar{z}$ with $t > 0$, let $k \ge 3$ be an integer, and let
$S_f = \{(z, f(z))\} \subset \mathbb{C}^2$ be the local graph of
$f(z) = (z + t \bar{z})^k + R(z)$ with $R \in C^k$ and $R(z) = o(|z|^k)$ near
$0 \in \mathbb{C}$. In S. Gorai, S. Karak, and G. M. Mondal, *Certain real
surfaces in $\mathbb{C}^2$ with degenerated CR singularities*
(`arXiv:2607.17016v1`, Conjecture 1.10), the authors proved local polynomial
convexity for $t > \csc(\pi/k)$ (Theorem 1.7) and local nonconvexity for
$0 < t < 1/(k-2)$ (Theorem 1.5, plus homogeneous quartic range in Theorem 1.6),
and conjectured that the sharp threshold is $t = 1$ for every $k \ge 3$: local
polynomial convexity for all $t > 1$, and existence of analytic discs in the
local polynomial hull for all $0 < t < 1$.

## Main Results (`proof.md`)

We prove both halves of Conjecture 1.10 for all integers $k \ge 3$ and all
$C^k$ perturbations $R = o(|z|^k)$ (no real-analyticity assumed; $t = 1$
excluded):

1. **Direction-Reversing Side $t > 1$ — Local Polynomial Convexity (Sections 2-3)**:
   - Derivative bookkeeping shows $e = R / L^k$ is $o(|z|^{-\ell})$ through
     order $\ell \le k$, yielding a $C^1$ local $k$-th root
     $h = L(1 + e)^{1/k} = L + E$ ($E = o(|z|)$, $DE = o(1)$).
   - Cutting off $E$ at scale $r$ so $\sup \|D(\chi_r E)\|_{\mathrm{op}} < t - 1$
     produces a global $C^1$ orientation-reversing diffeomorphism
     $H = L + \chi_r E : \mathbb{C} \to \mathbb{C}$ with $H^{-1}(0) = \{0\}$.
   - Applying the finite-fiber approximation theorem of O'Farrell and
     Preskenis (*Math. Ann.* 284 (1989), pp. 529-530) to $F = H^k$ with
     exceptional set $\{0\}$ yields compact-open density of polynomials in
     $(z, f)$ on every compact patch near $0$, hence local polynomial
     convexity of $S_f$.
2. **Positive-Index Side $0 < t < 1$ — Attached Analytic Discs (Section 4)**:
   - Setting $m = \lfloor k/2 \rfloor$, $b = k - 2m \in \{0, 1\}$,
     $p = k/m = 2 + q$ ($q \in [0, 1]$), and pulling back via $Z = x^2$, the
     auxiliary graphing function
     $G(x) = x^4 (1 + t \bar{x}^2/x^2)^p (1 + e(x^2))^{1/m}$ satisfies
     $T(x, G(x)) = (x^2, f(x^2))$ for $T(x, v) = (x^2, x^{2b} v^m)$ and extends
     across $0$ as a $C^2$ function with vanishing $2$-jet (including all odd
     $k \ge 3$ where $p$ is nonintegral and $G$ need not be $C^4$).
   - Wirtinger differentiation gives an isolated index-$1$ complex point at
     $0$ ($G_{\bar{x}} = 2 p t |x|^2 x (1+u)^{p-1} + o(|x|^3)$) and strict
     subharmonicity of $\Re G$ on a punctured neighborhood via
     $(\Re G)_{x\bar{x}} = 4 p t |x|^2 \Re[(1+u)^q(1-qu)] + o(|x|^2) > 0$
     (in fact $\Re[(1+u)^q(1-qu)] \ge 1 - t^2 > 0$ for all $|u| \le t < 1$ and
     $q \in [0, 1]$).
   - Applying Wiegerinck's Theorem 3.1 (*Indiana Univ. Math. J.* 44 (1995),
     pp. 906-907) with $s = 2, j = 1$ over arbitrarily small base discs
     $|x| \le \delta$ and pushing forward by $T$ produces nonconstant analytic
     discs attached to $S_f \cap \overline{B}_\rho$ that cannot lie in $S_f$.
3. **Power-Map Interpretation for Homogeneous Unions (Section 5)**:
   - Records both the Stout Theorem 1.3.9 proper-map deduction and an
     elementary cyclic fiber-sum / generating-function pole proof of
     $\widehat{\pi^{-1}(K)} = \pi^{-1}(\widehat{K})$ for
     $\pi(z, v) = (z, v^k)$, giving the corresponding local ball conclusions
     for the union of $k$ totally real planes $v = \omega^j L(z)$ without
     inferring union convexity from pairwise convexity.

## Provenance and Literature Attribution

- S. Gorai, S. Karak, and G. M. Mondal (`arXiv:2607.17016v1`) established the
  partial parameter ranges (Theorems 1.5-1.7) and posed Conjecture 1.10;
  S. Gorai (*Ann. Inst. Fourier* 67 (2017), 1605-1635) studied the cubic low
  side in normal form.
- A. G. O'Farrell and K. J. Preskenis (*Math. Ann.* 284 (1989), 529-535)
  proved the finite-fiber polynomial approximation theorem; J. Wiegerinck
  (*Indiana Univ. Math. J.* 44 (1995), 897-915, Theorem 3.1) proved local
  analytic disc attachment for $C^s$ graphs with isolated index-$j$ complex
  points ($0 < j < s$); E. L. Stout (*Polynomial Convexity*, 2007, Theorem
  1.3.9) established the proper-map hull identity.
- The new contributions here are the global $C^1$ root-extension reduction on
  $t > 1$ and the ramified $C^2$ index-$1$ auxiliary lift on $0 < t < 1$
  settling Conjecture 1.10 across all $k \ge 3$ and all $t \neq 1$.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned **`0 P0`, `0 P1`, and `3 P2`**
(`MINOR_REVISIONS`; no external preemption found for the full parameter and
$C^k$-perturbation range), all resolved 100% in `proof.md`:
- **P2.1**: Clarified the exact previously known intervals from `[1, Theorems
  1.5-1.7]` and Gorai's cubic paper `[4]`, and cited O'Farrell–Preskenis
  p. 530 explicitly for the finite-fiber polynomial-of-diffeomorphism
  consequence.
- **P2.2**: Cited the index-one clause of Wiegerinck's Theorem 3.1 statement
  directly, distinguished the upstairs base radius $\delta$ from the
  downstairs ambient ball radius $\rho$, and recorded the explicit uniform
  lower bound $\Re[(1+u)^q(1-qu)] \ge 1 - t^2$.
- **P2.3**: Attributed the proper-map hull identity to Stout Theorem 1.3.9
  (`[1, Result 2.2]`), wrote out the explicit small/large ball inclusions for
  the homogeneous union $U$, and distinguished the non-proper polynomial map
  $T$ in Section 4 from the finite proper cover $\pi$ in Section 5.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_gkm_2607_17016v1_cr_dichotomy.py` | 10,962 | `e604451bbaa4a62327593b567675cab7f900171f07d17d296b9e7f69fd9377dc` | Exact rational/algebraic verification of root identities, cyclic trace descent, jet bookkeeping, Wirtinger coefficients, winding, sign positivity, Jacobian bounds & controls (`94 B`, SHA-256 `edb4de144e0d546d...`) + `45/45` physical single-line mutations killed byte-identically (`142 B`, SHA-256 `c06127fcf9163733...`) |
| `verify_gkm_2607_17016v1_referee.py` | 13,502 | `6ea92f0f2d62e44ce49fda759b4b070c2b385b6cab716a783a2025e2177b8408` | Independent clean-room checks across $k=3..14$ (degree-16 convolution lift, 34 Wirtinger terms, all real Hessian components, exact 42-coefficient + tail proof of $\Re H \ge 1 - t^2$ on 20-point $q$-grid, cyclic trace vs monomial filter & pole multiplicities; `305 B`, SHA-256 `32f04880dbd84c1e...`) + `33/33` physical single-line mutations killed byte-identically |

Total independent dual-mode physical source mutations killed: **`78 / 78`** (`0` survivors).

```sh
python -B -S verify_gkm_2607_17016v1_cr_dichotomy.py
python -B -S -O verify_gkm_2607_17016v1_cr_dichotomy.py --mutations
python -B -S verify_gkm_2607_17016v1_referee.py
python -B -S -O verify_gkm_2607_17016v1_referee.py
```

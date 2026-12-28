# Forman-Szoke (arXiv:2609.15673v1) Conjecture 12.2: Exact Sharpness n <= 2, Four-Linear Obstruction S*S = 0, and Structural Separation of Entire Quadratic Flows

## Problem Statement

Let `M = C^n` and let `F(x) = x * x` be a homogeneous quadratic vector field
with unique symmetric bilinear polarization `x * y` (the Markus algebra on
`M`). Denote by `H_n` (`CHQ_n` in Forman-Szoke) the class of complex-complete
homogeneous quadratic vector fields whose integral curves from every complex
initial point extend holomorphically to all `t in C`, and by `C_n` the
splitting class of Proposition 12.1 (existence of a linear splitting
`M = W + V` with `im(F) subset V` and `V * V = 0`).

In *Polarization complete left invariant connections* (`arXiv:2609.15673v1`,
Section 12.1, p. 45), B. Forman and R. Szoke prove `C_n subset H_n`
(Proposition 12.1), prove equality for nonzero planar fields (Theorem 12.3),
and ask (**Conjecture 12.2**, TeX lines 1615-1616):

> Does `C_n = CHQ_n` hold for every dimension `n >= 1`?

## Main Results (`proof.md`)

1. **Coordinate-Free Four-Linear Criterion & Sharp Refutation for All `n >= 3` (Theorem 1)**:
   Let `S = M^2 = span{x * y}`. Then `F in C_n` if and only if `S * S = 0`,
   equivalently `(x * y) * (u * v) = 0` for all four arguments. Using this
   `GL(n, C)`-invariant obstruction, `C_n = H_n` holds **if and only if
   `n in {1, 2}`**: for every `n >= 3`, the explicit chain field
   `(0, x^2, y^2, 0, ..., 0)` has an entire polynomial flow
   `(a, b + a^2 t, c + b^2 t + b a^2 t^2 + a^4 t^3 / 3, ...)` yet violates
   `(e_1 * e_1) * (e_1 * e_1) = e_3 != 0`, so no simultaneous linear change of
   coordinates can place it in `C_n`. Moreover, the 6-dimensional Veronese
   field `(0, 0, x^2, xy, y^2, ac - b^2)` satisfies `F(F(x)) = 0` identically
   while `e_a * e_c = e_d / 2 != 0`, proving that the single-input test
   `F o F = 0` cannot replace the four-linear identity.
2. **Fiber Polynomial-Flow Criterion & 4-Cell Separation at `n >= 3` (Proposition 2)**:
   For `F in C_n` decomposed along `x = w + v` with `v' = q(w) + L(w) v`,
   the flow is polynomial (`F in P_n`) if and only if `L(w)^r = 0` (`r = dim V`)
   for every `w`. Already in dimension 3, all four cells of `(in/out of C_n) x
   (in/out of P_n)` inside `H_n` are nonempty: `(0, x^2, 0)`, `(0, xy, 0)`,
   `(0, x^2, y^2)`, and `(0, x^2, yz)` (whose entire non-polynomial flow has
   third coordinate `c exp(b t + a^2 t^2 / 2)`). In addition, derived squaring
   depth `k` (`2 <= k <= n - 1`), ordinary nonassociative nilpotency index
   (`2^k + 1` on chains; arbitrary `2 <= r <= n + 1` via `u C[u]/(u^r)`, with
   separation iff `r >= 5`), and polynomial-flow time degree are cleanly
   separated.
3. **Exact Low-Dimensional Equivalence `P_3 = T_3` vs. `T_n subsetneq P_n` for `n >= 5` (Proposition 3)**:
   Let `T_n` be the class linearly conjugate to a strictly triangular system,
   detected by the strong-nilpotence flag `R_0 = M, R_{j+1} = M * R_j, R_n = 0`.
   Combining Freudenburg's low-degree rank theorem on `C[x, y, z]` with an
   explicit `x = 1` affine-slice divergence-free ODE degree elimination proves
   `P_3 = T_3`. Conversely, for every `n >= 5`, applying the Suttles-type
   5-dimensional nilpotent pencil `Lh = (aq, bp + ar, -bq)^t` yields an
   explicit field in `(C_n cap P_n) \ T_n` (`L^3 = 0` yet `R_j != 0` for all
   `j`). The four-dimensional question `T_4 = P_4` is explicitly left open.

## Provenance and Literature Attribution

This entry is archived as a concise refutation of Forman-Szoke Conjecture 12.2
together with a structured comparison of the classes `C_n`, `P_n`, `T_n`, and
`H_n`; all classical and prior algebraic ingredients are explicitly credited:
- Chain evolution multiplication tables and ordinary nilpotency index `2^k + 1`:
  Casas-Ladra-Omirov-Rozikov (*Linear Algebra Appl.* 439 (2013), `arXiv:1208.1709v2`,
  Theorems 3.6-3.7).
- Planar nonzero orbit list and no-idempotent Jordan pole example:
  Abate-Tovena (2011), Forman-Szoke (2026, Theorem 12.3; zero field counted
  separately per Section 12.1), and Bromberg-Medina (2005, Section 5).
- Five-dimensional Suttles-type polynomial non-triangularizable field and
  strong-nilpotence flag equivalence: Umirbaev (`arXiv:1412.2365v1`, Section 4,
  p. 9), Guo-de Bondt-Du-Sun (`arXiv:1106.0792`, Remark 3.10), and
  van den Essen-Hubbers (1997, Theorem 1.6).
- Harmonic-oscillator example `(0, -xz, xy)` in `C_3`: Forman
  (`arXiv:2610.10937v1`, Section 4, eq. (4.4)), which addresses `i R`-polarizations
  and does not retract or disprove Conjecture 12.2.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned `0 P0`, `1 P1`, and `2 P2`
(`MINOR_REVISION`), all 100% resolved in `proof.md`:
- **P1-1**: Explicitly attributed the 5-dimensional pencil `(aq, bp + ar, -bq)^t`
  to Umirbaev (`arXiv:1412.2365v1`, Sec. 4, p. 9, via `(x,y,z,s,t)=(p,q,-r,a,b)`)
  and Guo-de Bondt-Du-Sun (`arXiv:1106.0792`, Rem. 3.10), and attributed the
  `R_n = 0` triangularity flag to van den Essen-Hubbers (Thm. 1.6).
- **P2-1**: Cited Forman (`arXiv:2610.10937v1`, Sec. 4, (4.4)) for the
  oscillator example `(0, -xz, xy)` while clarifying it does not address
  Conjecture 12.2.
- **P2-2**: Explicitly separated the zero field from the two nonzero orbits of
  Theorem 12.3 and distinguished Proposition 12.7(b)'s real `i R` statement
  from its complex-plane linear-ODE extension mechanism.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_forman_szoke_2609_15673v1.py` | 13,652 | `80e0c6728f284420f7b9fc88d6f6b2d6cb5ee827ab8d3aac4b2895d7feb37b9a` | Symbolic sparse-polynomial polarization, `S*S` obstruction, 6D Veronese control, cleared-denominator ODE flows (`k = 1..4`), ordinary nilindex (`r = 2..10`), 3D slice elimination, and 5D pencil (`257 B`, SHA-256 `35424eefd043a10f...`) + `49/49` physical mutations killed byte-identically (`338 B`, SHA-256 `9daa2e9dcecbd3dc...`) |
| `verify_forman_szoke_2609_15673v1_referee.py` | 13,659 | `90bdb2bd724d6f967f0adfaa4a140e7b7201bdf1b8ff3c967cd3dc2b8a1a5b22` | Independent rational sparse-polynomial engine verifying all ODE/flow-composition identities, planar Jordan pole, slice divergence & acceleration, symbolic 5D `L^3 = 0` & mixed-word non-nilpotence, chain depths `k = 1..6`, truncated algebras `r = 2..11`, and **`41/41`** physical mutations killed byte-identically (`768 B`, SHA-256 `b680532601dde1e6...`) |

Total independent dual-mode physical source mutations killed: **`90 / 90`** (`0` survivors).

```sh
python -B -S verify_forman_szoke_2609_15673v1.py
python -B -S -O verify_forman_szoke_2609_15673v1.py --mutations
python -B -S verify_forman_szoke_2609_15673v1_referee.py
python -B -S -O verify_forman_szoke_2609_15673v1_referee.py
```

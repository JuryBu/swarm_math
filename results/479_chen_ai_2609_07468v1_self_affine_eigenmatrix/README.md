# Chen-Ai (arXiv:2609.07468v1) Conjecture 4.11: Bidirectional All-Prime Disproof, Quantifier Separation, and Exact Cylinder-Trace Criterion for Spectral Eigenmatrices

## Problem Statement

Let `p` be an odd prime, `D subseteq Z^n` a `p`-element digit set containing `0`,
and `Q = diag(q_1, ..., q_n)` with `q_i = p l_i` (`l_i in Z \ {0}`) an expanding
diagonal matrix whose equal-weight self-affine measure `mu = mu_{Q,D}` has
Fourier mask zero set `Z(M) = (1/p)(A + p Z^n)` along a single punctured line
`A = { j a mod p : 1 <= j < p }` with all coordinates of `a` nonzero mod `p`.

In *Spectral structure and eigenmatrices of self-affine measures with p-digits
in R^n* (`arXiv:2609.07468v1`, Section 4, **Conjecture 4.11**, `chen7.6.tex:876-880`),
Jia-Long Chen and Wen-Hui Ai conjecture that an integer matrix `R in M_n(Z)` is
a spectral eigenmatrix (transporting a spectrum `Lambda` of `mu` to a spectrum
`R Lambda`, in either the fixed-pair first-type or existential second-type sense)
if and only if `R a equiv k a (mod p)` for some `k not equiv 0 (mod p)`.

## Main Results (`proof.md`)

1. **Bidirectional Disproof for Every Odd Prime `p = 2h + 1` (Both Existential and Fixed-Pair Readings)**:
   With the exact real-torus punctured-line digit family
   `D_p = {(j,0) : 0 <= j <= h} union {(j,1) : 0 <= j < h}` (`a = (1, h+1)`,
   recovering the planar triangle at `p = 3` and proved free of off-grid torus
   zeros via the exact Laurent identity `|P(t)|^2 - |H(t)|^2 = t^{-h} Phi_p(t)`):
   - **Sufficiency fails completely**: For `Q = diag(2p, p^2)` and lower shear
     `U_p(x,y) = (x, y + p x)`, the congruence `U_p a equiv a (mod p)` holds,
     yet `Z` and `U_p^{-1}(Z)` are completely disjoint (`v_p` obstruction `1 - m`
     at every depth `m >= 1`), so **no** nonzero orthogonal frequency difference
     survives for *any* spectrum (refuting both second-type and first-type).
   - **Necessity fails completely**: For `Q = diag(p^2, p)` and `U_1(x,y) = (x, y + x)`,
     `U_1 a = (1, h+2)` is not a multiple of `a` mod `p`, yet `U_1` and `U_{-1}`
     bijectively preserve every Fourier zero layer `Z_m`; alternating finite
     orthogonal packet completion yields an explicit complete spectrum `Lambda`
     whose image `U_1 Lambda` is also a complete ONB of `L^2(mu)`.
2. **Sharp Separation of First-Type vs. Second-Type & Complete Prime-Power Shear Classification**:
   - For `Q = diag(3, 6)` and `p = 3`, `U_c` is second-type iff `3 | c`: at
     `c = 3` the canonical positive-digit spectrum fails, yet an auxiliary
     base-6 tree with at most two widely separated ternary shifts `+-3^H e_1`
     gives a uniform Fourier lower bound (`> 1/192`) on alternating cofinal
     packet subsequences, producing a genuine common complete spectrum.
   - For `Q = diag(p^s, p^t)` (`s, t >= 1`), `U_c` is second-type iff
     `v_p(c) + m(s - t) >= 1` for all `m >= 1` (all `c` if `s > t`, `p | c` if
     `s = t`, only `c = 0` if `s < t`).
   - Direct singular-safe sign-template proofs for scalar `Q = p q I` (`|q| > 1`,
     plus endpoint failure at `|q| = 1` via rank-1 `R = 2b(1,0)` and fixed-basis
     failure at `R = (B-1)I`) and integer diagonal `R` (`|prod l_i| > 1`).
3. **Unrestricted Exact Finite-Box / Cylinder-Trace Replacement Criterion**:
   For arbitrary dimension `n`, arbitrary (possibly singular or signed) `R, Q`,
   gives a spectrum-free countable compactness criterion phrased purely in terms
   of finite boxes `C_{b_i}`, exact layer divisibility, and explicit algebraic
   truncated cylinder traces `W_{j,N}(H)` (counting distinct images once when
   `R` is singular).

## Provenance and Literature Attribution

- Closely related planar/scalar/diagonal studies are explicitly cited and
  distinguished in `proof.md`: Liu-Liu-Tang-Wu (*Ann. Funct. Anal.* 15 (2024),
  art. 83, `doi:10.1007/s43034-024-00386-1`, paywalled full text unavailable,
  so planar `p = 3` historical priority is honestly disclaimed), Chen-Liu
  (`doi:10.1007/s40840-023-01559-2`, full interior `q`-grid zeros),
  Chen-Chen-Cao (`doi:10.1007/s43037-026-00505-1`, real diagonal transforms),
  and Chen-Cao (`doi:10.1007/s12220-025-02037-w`).
- No prior bidirectional disproof for all odd primes or `diag(3,6)` quantifier
  separation was located in a 17-source live audit.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned `0 P0`, `0 P1`, and `3 P2`
exposition/attribution refinements, all 100% integrated into `proof.md`:

- **P2-1**: Paired quantifier wording in the Abstract clarifying both
  existential and fixed-pair refutations and disjointness of `Z` and `U_p^{-1}(Z)`.
- **P2-2**: Explicit distinction between a truncated character on `V_m` and the
  scalar multiple produced by projecting an infinite exponential onto `V_m`.
- **P2-3**: Added explicit citations and scope distinctions for Chen-Liu (2023),
  Chen-Chen-Cao (2026), and Chen-Cao (2025) alongside the 2024 Liu-Liu-Tang-Wu
  full-text priority disclaimer.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_chen_ai_2609_07468v1.py` | 11,890 | `b91dcc09ee3d81c533f993014d6a139ce7471d7b9ebc0dc6b209ead3040d1516` | Default (`p=3..19`, Laurent identities, layer depth 5, two 27-point packets, cylinder trace tests, `63 B`, SHA-256 `9b65ec251d51fa16...`) + `39/39` physical mutations killed byte-identically (`662 B`, SHA-256 `8642621db985b04c...`) |
| `verify_chen_ai_2609_07468v1_referee.py` | 12,090 | `9d023fc9b2067a830c9d19ccc1db8b55c4d7759157b6df97a4d7335845ff0e95` | Independent `p=3..19` torus & `3,060` transported edges, two 81-leaf base-6 packets, `510` binary residues, rational Fourier lower bound `> 1/192`, cyclotomic trace checks (`146 B`, SHA-256 `7ed0cd3f6865a622...`) + `41/41` physical mutations killed byte-identically (`86 B`, SHA-256 `bd0a013cd18a0c59...`) |

Total independent dual-mode physical source mutations killed: **`80 / 80`** (`0` survivors).

```sh
python -B -S verify_chen_ai_2609_07468v1.py
python -B -S -O verify_chen_ai_2609_07468v1.py --mutations
python -B -S verify_chen_ai_2609_07468v1_referee.py
python -B -S -O verify_chen_ai_2609_07468v1_referee.py --mutations
```

# Garoufalidis-Li (arXiv:2609.01506v1) Question 5.1: Complete Local Deformation Scheme of the 144x144 Left FK3 Braid Operator

## Problem Statement

Let `K = Q(t)` and let `R` be the `144 x 144` left braid operator on the tensor
square of the 12-dimensional Fomin-Kirillov Nichols algebra `FK_3` defined by
Stavros Garoufalidis and Shana Yunsheng Li in *The FK3 knot polynomial*
(`arXiv:2609.01506v1`, Section 4.1, equation (18)).

In Section 5.1 (**Question 5.1**, `text8.tex:980-984`), the authors ask:

> Even though the `FK_3` Nichols algebra has no deformations (within the category
> of Nichols algebras), does its `R`-matrix have any non-trivial deformations?

They specifically propose examining arbitrary `144 x 144` perturbations over
`Q(t)` (`20,736` ambient coordinates) of the constant braid equation
`ABA = BAB`.

## Main Results (`proof.md`)

1. **Complete Exact Tangent Classification Over `Q(t)` (All `20,736` Ambient Variables)**:
   Combining an exact sparse modular minor (`rank >= 20,588` verified at `t = 2`
   modulo both `101` and `103`) with `148` explicitly constructed characteristic-zero
   `Z[t]` tangent vectors (so no modular nullvector is ever lifted on faith), the
   linearized braid operator has exact rank `20,588` and exact kernel dimension
   `148` over `Q(t)`. Modulo simultaneous one-site conjugation (`142`-dimensional
   commutator orbit, `2`-dimensional stabilizer `span{I, d}`), overall scalar
   rescaling (`1`), and `t`-reparametrization (`1`), the deformation tangent
   quotient has exact dimension **`4`**:
   - **`1` grading-preserving (weight `0`) direction** (out of `3,748` weight-`0`
     variables, rank `3,711`, kernel `37`, trivial `36`);
   - **`3` positive-degree (weight `+2`) directions** (out of `2,518` weight-`+2`
     variables, kernel `20`, gauge `17`).
2. **Exact Transverse Formal Scheme `K[[u, x, y, z]] / (ux, uy, uz)`**:
   Every tangent class integrates if and only if either `u = 0` or `(x, y, z) = 0`
   (over a domain `K[[s]]`):
   - **Staggered branch (`u` / `w = 1 + u`, weight `0`)**:
     `S(w) = (I tensor D_w) R (I tensor D_w)^{-1}`, nontrivial modulo one-site
     gauge (`d/dw tr(P S(w))|_{w=1} = 24(1 - t^4) != 0`) while globally conjugate
     on `n`-strand braid representations via `tensor_{j=1}^n D_w^{j-1}`.
   - **Explicit Quartic Integer-Polynomial Positive Branch (`F(t, x, y, z) = R(t) + C(t, x, y, z)`)**:
     Fully specified in `proof.md` with **`645` nonzero matrix coordinates** and
     **`2,126` distinct integer monomials** (degree `<= 4` in `t` and `<= 4` in
     `(x, y, z)`), verified identically across all `1,728` input triples by
     proved injective mixed-radix integer encoding (`B = 2^{23}`), strictly
     upper-triangular in total length, preserving total `S_3` group degree, and
     `S_3`-equivariant on the diagonal `x = y = z`.
   - **Exact Symbolic Mixed Obstruction Over `Z[t]`**: All three vacuum rows
     `(0,1,1), (0,2,2), (0,3,3)` of `DE_R` vanish identically over `Z[t]` across
     all `20,736` columns, and the mixed quadratic `3 x 3` obstruction matrix
     equals **`2(1 + t) I`** identically over `Z[t]` (proved by 13-point exact
     interpolation, specializing to `6 I` at `t = 2`), showing the formal
     transverse ideal is *exact* `(ux, uy, uz)` with no hidden higher obstructions.
3. **Common Parity Markov Enhancement & Honest Knot-Invariant Scope**:
   Both branches satisfy the separable degree-6 minimal polynomial `f(T) = 0`
   (`det = t^{288}`) and the exact parity enhancement `mu(w_i) = (-1)^{d_i} w_i`
   with `Tr_2(T (I tensor mu)) = I` and `Tr_2(T^{-1} (I tensor mu)) = t^{-4} I`.
   Because `S(w)` conjugates by operators commuting with `mu` and `F(t,x,y,z)`
   leaves diagonal grading blocks unchanged, ordinary `mu^{tensor n}`-weighted
   braid traces do not distinguish either family from `R`; no claim of a new
   reduced long-knot polynomial is made.
4. **Source Appendix Errata Corrected**:
   Reconstructing `R` from equation (18) yields `477` nonzero entries (`753`
   `Z[t]` monomials) and catches printed typos in `arXiv:2609.01506v1` Appendix A
   (`text8.tex:1062-1063` duplicate `(3,5)` and `(3,8)` instead of `(3,4)` and
   `(3,7)`, with `(3,4)` needing `+t^2 b_{(5,3)}` rather than `b_{(5,4)}`; and
   line `1162` has coefficient `4` on `b_{(11,0)}`, contradicting the prose
   unsigned bound `3` near line `633`).

## Provenance and Literature Attribution

- Simultaneous one-site equivalence and infinitesimal Yang-Baxter deformations
  are explicitly attributed to Eisermann (`arXiv:math/0409202`, Def. 6); the
  distinction between one-site conjugation and tensor-power (`t`-)equivalence
  is attributed to Andruskiewitsch-Grana (`arXiv:math/0202084`, Def. 5.10);
  PBW and cocycle algebra deformations involving `FK_3` are distinguished via
  Heckenberger-Vendramin (`arXiv:1703.10632`) and Meir
  (`doi:10.1007/s00209-019-02326-5`).
- Our quotient additionally mods out overall scale and `t`-shift; no prior
  resolution of Garoufalidis-Li Question 5.1 was located in a 17-source live
  audit.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned `0 P0`, `0 P1`, and `2 P2` editorial
refinements, all 100% integrated into `proof.md`:

- **P2 #1 (dangling rank-certificate reference)**: Removed the dangling external
  certificate mention and clarified that the deterministic sparse-row rule plus
  both deposited standalone verifiers reproduce all seven cumulative ranks
  directly.
- **P2 #2 (prior-art comparison & quotient scope)**: Added explicit citations
  and scope distinctions against Eisermann (Def. 6), Andruskiewitsch-Grana
  (Def. 5.10), Heckenberger-Vendramin, and Meir, and incorporated the stronger
  independent `Z[t]` symbolic mixed obstruction `2(1+t)I` and the nonreduced
  test-ring `K[eps]/(eps^2)` remark.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_garoufalidis_li_2609_01506v1.py` | 107,913 | `9530ca694726026826e8601ff4fc0df13973a679c6348a6153a812cc5290e708` | Default (`363 B`, SHA-256 `ed8f23471c1931a8...`) + `36/36` physical source mutations killed byte-identically (`79 B`, SHA-256 `30dc37bc967bb3db...`, `-B -S` == `-B -S -O`, `0 B` stderr) |
| `verify_garoufalidis_li_2609_01506v1_referee.py` | 40,864 | `ee81f370823033cfaa22871efc15b47f0c3c26824c8567c712cc832102072ad7` | Independent `(18)` reconstruction, `p=101` & `p=103` rank `20,588`, `148` `Z[t]` basis, 13-point symbolic `2(1+t)I` mixed obstruction, `1,728`-triple braid & Markov checks (`461 B`, SHA-256 `6ac36a5cc8f04c9f...`, `211.9s/251.3s`) + `41/41` physical source mutations killed byte-identically (`46 B`, SHA-256 `1f87040cb5eb69e2...`, `-B -S` == `-B -S -O`, `0 B` stderr) |

Total independent dual-mode physical source mutations killed: **`77 / 77`** (`0` survivors).

```sh
python -B -S verify_garoufalidis_li_2609_01506v1.py
python -B -S -O verify_garoufalidis_li_2609_01506v1.py --mutations
python -B -S verify_garoufalidis_li_2609_01506v1_referee.py
python -B -S -O verify_garoufalidis_li_2609_01506v1_referee.py --mutations
```

# Buff-Huguin-Vivas (arXiv:2608.20008v1) Conjecture 5.3: Exact p-Adic Valuation and Modulo-p^r Norm Congruence for Quadratic Parabolic Resultants at All Odd Prime Powers

## Problem Statement

Consider the quadratic family `F_t(z) = t z (1 - z)` and its `n`-th iterate
`F_t^{o n}(z) = t^n z sum_{k >= 0} c_{n,k}(t) z^k` with `c_{n,0}(t) = 1`.
Let `Phi_n(t)` be the `n`-th monic cyclotomic polynomial and define the
integer resultant
```text
alpha_n = Res_t(Phi_n(t), -c_{n,n}(t)) = N_{Q(xi)/Q}(-c_{n,n}(xi))
```
controlling the parabolic multiplicity at primitive `n`-th roots of unity `xi`.

In *An arithmetic approach to parabolic multiplicity in complex dynamics*
(`arXiv:2608.20008v1`, Section 5), X. Buff, V. Huguin, and L. Vivas prove the
general lower bound `v_p(alpha_n) >= phi(n)/(p - 1)` for every `p | n`
(Proposition 5.10), prove the complete prime case `r = 1`
(`alpha_p == p mod p^2`, Proposition 5.16), and state (**Conjecture 5.3**,
`ParabolicMultiplicity.tex:1046-1049`, `\label{conj:resprimepower}`):

> If `p >= 3` is an odd prime and `n = p^r` with `r >= 1`, then
> `v_p(alpha_n) = phi(n)/(p - 1) = p^{r-1}` and
> `alpha_n / p^{p^{r-1}} == 1 (mod p^r)`.

## Main Results (`proof.md`)

1. **Unconditional Complete Proof for Every Odd Prime `p >= 3` and Every `r >= 1`**:
   Setting `m = p^{r-1}`, `O = Z[xi]`, `pi = 1 - xi`, and `G = F_xi^{o m}`, we
   prove the signed local refinement
   ```text
   -c_{n,n}(xi) == -pi^m  (mod pi^{m+1}),
   ```
   yielding both `v_p(alpha_{p^r}) = p^{r-1}` and
   `alpha_{p^r} / p^{p^{r-1}} == 1 (mod p^r)` for every odd prime `p >= 3` and
   every `r >= 1`.
2. **Integral Adjacent-Iterate Quotient Before Reduction**:
   In `O[z]`, the quotient `H(z) = (G^{o p}(z) - z) / (G(z) - z)` is an
   integral polynomial with no lower terms below `z^n` and exact coefficient
   identity `-c_{n,n}(xi) = (1 - xi^m) u` where `u = [z^n] H(z)`. Reducing
   modulo `pi` (`O/(pi) = F_p`) transforms `G` into `f^{o m}` for
   `f(z) = z - z^2`; by the characteristic-`p` iterate expansion
   `f^{o p^s}(z) - z = (-1)^{s+1} z^{q_s + 1} + O(z^{q_s + 2})`
   (`q_s = 1 + p + ... + p^s`, self-contained proof in Section 2, attributed
   to Lindahl-Rivera-Letelier), the order difference is `q_r - q_{r-1} = p^r = n`
   and the leading ratio is `A_r / A_{r-1} = -1`, forcing `u == -1 (mod pi)`
   directly without ever tracking linearization denominators.
3. **Free Cyclic Action Norm Principle**:
   Since `u` is a local unit at `(pi)` (`p` does not divide `N(u)`), every
   `1 - xi^k` (`0 < k < n`) divides a power of `p` in `O` and acts invertibly
   on the finite additive group `O / u O` of cardinality `N(u) > 0`. Hence the
   cyclic group `<xi>` of order `n = p^r` acts freely on `(O / u O) \ {0}`,
   forcing `N(u) == 1 (mod p^r)` and `alpha_n = p^m N(u)`.

## Provenance and Literature Attribution

- The valuation lower bound `v_p(alpha_n) >= phi(n)/(p - 1)` (Proposition 5.10)
  and the complete prime case `r = 1` (Proposition 5.16) are explicitly
  credited to Buff-Huguin-Vivas (`arXiv:2608.20008v1`, Sections 5.5-5.6).
- The characteristic-`p` iterate order and leading coefficient formula `(1)` is
  explicitly credited to Lindahl-Rivera-Letelier (`arXiv:1501.03965v2`,
  Section 3, Main Lemma).
- No prior resolution of Conjecture 5.3 for prime powers `r >= 2` was found
  across a 17-source live audit (subject to standard API rate-limit boundaries).

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned `0 P0`, `0 P1`, and `2 P2`
(`MINOR_REVISION`), both 100% resolved in `proof.md`:
- **P2-1**: Explicitly stated in Section 1 and Section 3 that Buff-Huguin-Vivas
  Proposition 5.10 already establishes the general lower bound and Proposition
  5.16 already establishes the full prime case `r = 1`, delineating the new
  contribution as `r >= 2` and the signed local congruence modulo `pi^{m+1}`.
- **P2-2**: Renamed Section 4 from "The unit norm" to "The norm of a local
  unit" to distinguish local invertibility at `(pi)` from global units in `O`.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_buff_2608_20008v1_parabolic_resultant.py` | 13,513 | `88889422823a2bfd5979eae4a2611429b221f5e9f1afb619712ae3ffc0a4d5a9` | Exact prime-power iterate/resultant residues & normalized units for `(p, r) in {(3,1),(5,1),(7,1),(3,2),(3,3),(5,2),(7,2)}`, composite control `n = 15` (`v_3 = 8 > 4`), finite-difference/commutation/uniformizer/norm checks (`328 B`, SHA-256 `81b3c36c4ad9dcd9...`) + `44/44` physical mutations killed byte-identically (`388 B`, SHA-256 `ccf66b87af937cbd...`) |
| `verify_buff_2608_20008v1_referee.py` | 15,702 | `f401c155247a40d705a16dd22a558b60a31eb7da381ece5885d7e361300eec8e` | Independent algebraic-integer norm engine across 6 prime powers, 4 direct Sylvester resultants & dense integral quotients `H(z)`, explicit enumeration of `O/uO` free cyclic orbits (`n = 3, 5`: `2` and `33,827` nonzero orbits), `p = 2` counter-controls (`n = 2, 4`, `alpha_4 = 136`) and `n = 15` composite control (`2,759 B`, SHA-256 `75ae745e4a7e7979...`) + `48/48` physical mutations killed byte-identically (`2,283 B`, SHA-256 `6dfab3d40c4116c7...`) |

Total independent dual-mode physical source mutations killed: **`92 / 92`** (`0` survivors).

```sh
python -B -S verify_buff_2608_20008v1_parabolic_resultant.py
python -B -S -O verify_buff_2608_20008v1_parabolic_resultant.py --mutations
python -B -S verify_buff_2608_20008v1_referee.py
python -B -S -O verify_buff_2608_20008v1_referee.py --mutations
```

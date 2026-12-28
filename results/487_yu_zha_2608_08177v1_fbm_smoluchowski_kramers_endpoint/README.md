# Yu-Zha (arXiv:2608.08177v1) Conjecture 2.9: Sharp Uniform-in-Time Total Variation Endpoint Rate O(m^(2H-1)) and Additive O(m) Rate for Fractional Smoluchowski-Kramers Approximation

## Problem Statement

Consider the one-dimensional small-mass inertial Langevin / Smoluchowski-Kramers
system driven by fractional Brownian motion `B^H` with Hurst index
`H in (1/2, 1)` (interpreted in the Young sense) with fixed deterministic
initial data `(x0, y0)`:

```text
dX_m = Y dt,   m dY = (b(X_m) - Y) dt + sigma(X_m) dB^H,
dX   = b(X) dt + sigma(X) dB^H.
```

Under the hypotheses of Qian Yu and Jiaxin Zha, *Uniform-in-Time
Smoluchowski-Kramers Approximation in Total Variation for Fractional SDEs*
(`arXiv:2608.08177v1`, Theorem 2.6), where `sigma in C_b^4` is uniformly
elliptic (`0 < l <= sigma <= u`), `b in C^3` has at most linear growth with
bounded first three derivatives, and the Lamperti drift `a = (b/sigma) o G`
satisfies `-L <= a' <= -lambda < 0` with bounded `a'', a''', c, c', c''`
(`c = sigma' o G`), Theorem 2.6 proves
`sup_{t >= t0} d_TV(Law(X_m(t)), Law(X(t))) <= C_{t0, rho} m^rho` for every
subcritical `rho < 2H - 1`. Conjecture 2.9 (`conj:endpoint`) asks whether the
sharp generic estimate holds without epsilon-loss at the endpoint `m^(2H-1)`,
and predicts a faster rate when `sigma' == 0`.

## Main Results (`proof.md`)

For every fixed `H in (1/2, 1)`, fixed deterministic `(x0, y0)`, and fixed
`t0 > 0`, under the exact coefficient hypotheses of `[1, Theorem 2.6]`
(with zero extra derivative-moment assumptions):

1. **Unconditional Endpoint Upper Bound `O(m^(2H-1))` (Sections 2-4)**:
   - **Coarse moment closure via sublinear Holder interpolation**: Writing
     `b(x) = -k(x)(x - x*)` via the double-secant quotient
     `k(x) = -sigma(x) [(a(z)-a(z*))/(z-z*)] [(z-z*)/(G(z)-G(z*))]`
     (`l lambda / u <= k <= u L / l`), weighted `L^1` Lyapunov contraction on
     `(w, e) = (x + m y, m y)` plus deterministic Neumann inversion
     (`C eps / (1 - exp(-c)) < 1/2`) closes all finite-order unit-block
     moments independently without increasing-order moment bootstraps.
   - **Exact Gaussian fOU variance & compensation**: The first-Wiener-chaos
     fast velocity `I_t = m^(-1) int_0^t exp(-(t-s)/m) dB_s^H` has exact
     uniform variance bound `Var(m^(1-H) I_t) <= C_H = Gamma(2H + 1) / 2`,
     yielding `sup_t ||E_t||_p <= C m^(2H-1)`.
   - **Recent white-noise direction & localized 1D Gaussian IBP**: Taking
     `h = 1_{[t-delta, t]} / sqrt(delta)` in the Mandelbrot-Van Ness two-sided
     white-noise representation, using the exact fast integrating factor
     `exp(-(s-r)/m) (sigma(X_m(r))/sigma(X_m(s)))^2` and smooth cutoff
     `chi = psi(m int_{t-delta}^t U^2 ds)`, 1D Gaussian integration by parts
     proves `sup_{t >= t0} d_TV(Law(X_m(t)), Law(X(t))) <= C_{t0} m^(2H-1)`
     without needing negative kinetic covariance moments or second kinetic
     Malliavin derivatives. (An optional paragraph also recovers the full
     first Sobolev endpoint relative to `[1, Theorem 2.5]`.)
2. **Sharpness Lower Bound Without Independence Ansatz (Section 5)**:
   For `S(z) = exp(arctan z)`, `sigma(G(z)) = S(z)`, `b(G(z)) = -z S(z)`
   (`a(z) = -z`, `c(z) = 1/(1 + z^2)`), the bounded test `arctan z` yields
   `sup_{t >= t0} d_TV(Law(X_m(t)), Law(X(t))) >= m^(2H-1) / (576 * 65^2)`
   for small `m`, proving optimality of the exponent `2H - 1`.
3. **Sharp Additive-Noise Uniform TV Rate `O(m)` (Sections 6-7)**:
   When `sigma' == 0`, stripping the correlated Gaussian boundary layer
   `J_t = m I_t` from the strong error and deleting it at weak order via
   interpolation `S_theta = Z_t - theta J_t`, one `k`-direction IBP, and two
   `h`-direction IBPs proves `sup_{t >= t0} d_TV <= C_{t0} m` uniformly for
   **arbitrary admissible nonlinear dissipative drifts** (sharpening the
   strong-coupling `O(m^H)` boundary layer). For `a(z) = -kappa z`, the
   stationary Gaussian variance ratio `V_m / V_0 = 1 + (2 - 2H) kappa m + o(m)`
   certifies that `O(m)` cannot be improved.

## Provenance and Literature Attribution

- Yu-Zha (`arXiv:2608.08177v1`, Theorem 2.6, Conjecture 2.9, Section 7.2)
  proves the subcritical `rho < 2H - 1` uniform TV bound and poses the
  endpoint and additive-noise questions.
- Son (`J. Stat. Phys.` 181 (2020), DOI `10.1007/s10955-020-02643-8`)
  established finite-horizon additive TV bounds of order `C_T t^(-H) m^H`.
- **H. Tsai** (`Bernoulli` 15 (2009), 178-194, `arXiv:0902.1403`,
  DOI `10.3150/08-BEJ143`, Theorem 2(b), equations (12)-(13); see also
  Tsai-Chan JRSSB 2005) already gave the exact stationary variance formula
  `V_m(infinity) = C_H (alpha^(-2H) - beta^(-2H)) / D` as a special case of
  CARFIMA(2, H, 0); the new contribution here is its small-mass expansion
  establishing sharpness of the uniform half-line `O(m)` TV rate alongside
  the nonlinear additive `O(m)` and multiplicative `O(m^(2H-1))` theorems.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned **`0 P0`, `1 P1`, and `4 P2`**
(`MINOR_REVISION`, `PARTIAL_OVERLAP`), all 5 items 100% resolved in `proof.md`:
- **P1-1**: Explicitly cited Son (2020) for finite-horizon additive TV,
  Yu-Zha Section 7.2, and Tsai (2009, Theorem 2(b), eqs. (12)-(13)) plus
  Tsai-Chan (2005) for the exact linear stationary CARFIMA variance formula,
  separating formula attribution from the new nonlinear half-line TV and
  sharpness proofs.
- **P2-1**: Added a consolidated formal Theorem block spelling out the exact
  quantifier order (fixed deterministic `(x0, y0)`, fixed `H`, fixed `t0 > 0`,
  `0 < m <= m0`, no anticipating random initial data).
- **P2-2**: Displayed the explicit double-secant formula for `k(x)` and the
  deterministic Neumann absorption criterion `C eps / (1 - exp(-c)) < 1/2`.
- **P2-3**: Displayed the unabsorbed `D(U - I)` convolution equation
  explicitly, separating it from the `2 c U`-absorbed fast propagator.
- **P2-4**: Clarified that `D_h q_s = 0` for `s < l_t` while `D_h L(s, t)` is
  generally nonzero there, with early blocks still controlled by the
  exponential envelope `exp(-lambda(t - b))`.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_yu_zha_2608_08177v1_sk_endpoint.py` | 9,705 | `0f63489091d7332c2a7db76c00956ad9c999f14e87509fb3705fb768db3a9aed` | `225` rational exponent pairs, kernel/chain/coercivity/IBP/lower-witness rational checks (`81 B`, SHA-256 `56c95b5257b0bb3c...`) + `52/52` physical formula mutations killed byte-identically (`149 B`, SHA-256 `769a43f69e41c5e0...`) |
| `verify_yu_zha_2608_08177v1_referee.py` | 11,938 | `0e8b46b554a8d17b2bf3e71c48db25bf61041abd30da120e5845e4eab76cb32e` | Independent frozen drift, compensations (2)/(5), fast factor, polynomial Gaussian adjoints (3)/(6), `1/2433600` witness, covariance cancellation & first jet, `689` admissible `(H, g, theta)` triples (`332 B`, SHA-256 `a5e7ca4889b726c6...`) + `51/51` physical mutations killed byte-identically (`102` child runs) |

Total independent dual-mode physical source mutations killed: **`103 / 103`** (`0` survivors).

```sh
python -B -S verify_yu_zha_2608_08177v1_sk_endpoint.py
python -B -S -O verify_yu_zha_2608_08177v1_sk_endpoint.py --mutations
python -B -S verify_yu_zha_2608_08177v1_referee.py
python -B -S -O verify_yu_zha_2608_08177v1_referee.py
```

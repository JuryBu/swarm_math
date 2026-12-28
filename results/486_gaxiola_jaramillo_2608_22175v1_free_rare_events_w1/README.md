# Gaxiola-Jaramillo (arXiv:2608.22175v1) Theorem 3.1 & Remark 3.2: Sharp Two-Sided Intensity Factor S/sqrt(l) and Exact First-Order Constant 4/(3 pi) in Free Poisson Approximation

## Problem Statement

Let `p_1, ..., p_n in [0, 1]` be the traces of free Bernoulli projections
`B_{p_i} = (1 - p_i) delta_0 + p_i delta_1`, and put `l = sum p_i > 0`
(total intensity) and `S = sum p_i^2`. Let `mu = B_{p_1} \boxplus ... \boxplus B_{p_n}`
be their free additive convolution and `nu = Pi_l` the free Poisson
(Marchenko-Pastur) law of intensity `l` (all free cumulants equal to `l`,
zero atom `(1 - l)_+`, and density `sqrt(4l - (x - 1 - l)^2) / (2 pi x)` on
`[1 + l - 2 sqrt(l), 1 + l + 2 sqrt(l)]`).

In *Non-commutative law of rare events* (`arXiv:2608.22175v1`, Theorem 3.1
and Remark 3.2), M. T. Gaxiola and A. Jaramillo prove the free `1`-Wasserstein
upper bound `W_1(mu, nu) <= 3 sum p_i^(3/2)` (in contrast to the classical
tensor bound `S` and Boolean bound `2S / (1 + l)`) and ask in Remark 3.2
whether the exponent `3/2` in the free setting can be improved to `2`.

## Main Results (`proof.md`)

1. **Exact Non-Commutative / Scalar `W_1` Identification (Section 1)**:
   Using tracial cyclicity `d/dt tau f(A + tH) = tau(f'(A + tH) H)`, uniform
   polynomial approximation of smooth `1`-Lipschitz derivatives, mollification,
   scalar Kantorovich duality, and commuting quantile coupling, the tracial
   `C*`-coupling infimum `inf tau|A - B|` used in `[1, Def. 2.4]` equals the
   ordinary scalar `1`-Wasserstein distance `W = int |F_mu - F_nu| dx`.
2. **Global Two-Sided Sharp Rate for Every Finite Array (Sections 3-4)**:
   With `q = sqrt(l)`, for **every** finite array `(p_i)` with `l > 0`
   (allowing arbitrary heterogeneity, `p_i in {0, 1}`, and the hard edge
   `l = 1`):
   ```text
   S / (512 sqrt(l))  <=  W_1(mu, nu)  <=  30000 S / sqrt(l),
   ```
   (with the proof actually yielding the tighter lower bound `S / (320 sqrt(l))`).
   - Because `S / sqrt(l) <= sum p_i^(3/2)`, there is **no intensity-independent**
     replacement of exponent `3/2` by `2` (or any exponent `> 3/2`, already
     refuted by a single trial `W_1(B_p, Pi_p) = (8/(3 pi)) p^(3/2) + O(p^2)`).
   - At fixed positive intensity `l` (or `l >= l_0 > 0`), the quadratic rate
     `S = sum p_i^2` **does** hold uniformly for arbitrary unequal arrays,
     including the hard edge `l = 1`, with optimal intensity factor `l^(-1/2)`
     at both `l -> 0` and `l -> infinity`.
   - **Key method**: Reparametrizing `v = G / (1 - G)`, `w(v) = v / (1 + v)`,
     and interpolating the Catalan term in `K_t(v) = 1 + l + 1/v + lv + P_t(v)`
     (`K_0 = G_nu^{<-1>} o w`, `K_1 = G_mu^{<-1>} o w` near `v = 0`), a single
     logarithmic integration
     `L_mu(z) - L_nu(z) = -int_0^1 H_t(v_t(z)) dt`
     cancels the apparent `(1 + v)^(-2)` hard-edge pole completely (`H'_t` is
     regular at `v = -1`). The matching lower bound evaluates the logarithmic
     potential at `z = 1 + l + 64 i sqrt(l)` via Rouche's theorem and the
     complex-log Lipschitz bound `|L_mu - L_nu| <= W / Y` (constant `1`).
3. **Exact One-Trial Closed Form & Sharp First-Order Constant `4/(3 pi)` (Sections 2 & 5)**:
   - One-trial closed form for all `p in [0, 1]`, including `W(0) = 0`,
     `W(1) = 3 sqrt(3) / (2 pi)`, and `W(p) = (8/(3 pi)) p^(3/2) + O(p^2)`
     with explicit error `<= 10 p^2` for `sqrt(p) <= 1/4`.
   - Along any infinitesimal sequence with `m(q^(-1) + q^(-2)) -> 0` and
     `(S/l)(1 + q^(-1))^2 -> 0` (in particular fixed `l > 0`, `max p_i -> 0`,
     including `l = 1`):
     ```text
     W_1(mu, nu) = (4 / (3 pi) + o(1)) S / sqrt(l).
     ```
   - Exact homogeneous free binomial (`p = l/n`) comparisons (fixed `n` small
     `l`: `(8/(3 pi))(1 - sqrt(1 - 1/n)) l^(3/2)`) and high-intensity limit
     (`l -> infinity, S/l -> b`: `(8/(3 pi))(1 - sqrt(1 - b)) sqrt(l)`).
4. **General Heterogeneous Small-Intensity Shape Law (Section 6)**:
   For arbitrary small-intensity arrays `l -> 0` with ordered weights
   `p_j / l -> a_j` and diffuse dust `d = 1 - sum a_j >= 0`,
   `W / l^(3/2) -> W_1(eta, SC)` where `eta` is uniquely determined by
   `Z = 1/V + V[d + sum a_j C(a_j V^2)]`, `g(Z) = Z - 1/V`.

## Provenance and Literature Attribution

- Gaxiola-Jaramillo (`arXiv:2608.22175v1`, Theorem 3.1, Remark 3.2) supplies
  the baseline `3 sum p_i^(3/2)` bound and the open exponent-2 question.
- Standard free cumulants and free Poisson law follow Nica-Speicher (2006);
  homogeneous free binomial densities and atoms follow Ejsmont-Franz-Szpojankowski
  (`arXiv:1504.04736`, eqs. (9)-(10)); the iterative zero-atom theorem follows
  Bercovici-Voiculescu as presented in Belinschi (`arXiv:math/0603104`, Thm. 4.1(1)).
- The auxiliary `V`-equation in Section 6 for finitely many large weights
  coincides with the classical inverse Cauchy curve of free convolutions of
  symmetric two-point laws and a semicircle (also appearing in free-zonoid
  support curves, DataCite `10.5281/zenodo.25029194`, 2026-12-10); the
  conditioned nonzero Bernoulli scaling limit `g(Z) = Z - 1/V` with dust `d`,
  the global two-sided `S / sqrt(l)` theorem, and the exact `4 / (3 pi)`
  leading constant are the contributions here.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned **`0 P0`, `0 P1`, and `4 P2`**
(`MINOR_REVISION`, `PARTIAL_OVERLAP`), all 4 P2 items 100% resolved in `proof.md`:
- **P2-1**: Explicitly wrote `K_0 = G_nu^{<-1>} o w` and `K_1 = G_mu^{<-1>} o w`
  near `v = 0` so `w(v)` is unambiguously distinguished from `v`.
- **P2-2**: Explicitly stated the one-trial boundary endpoints `W(0) = 0` and
  `W(1) = 3 sqrt(3) / (2 pi)` without dividing by `1 - p = 0`.
- **P2-3**: Added the explicit countable-atom omission and per-point
  `epsilon_n -> 0` boundary CDF limit step before applying the compactly
  supported dominated-convergence bound in Section 5.
- **P2-4**: Explicitly attributed the auxiliary `V`-curve for finitely many
  weights to symmetric two-point + semicircle free convolutions (citing
  DataCite `10.5281/zenodo.25029194`) and explicitly cited Ejsmont-Franz-Szpojankowski
  eqs. (9)-(10) for the free binomial density.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_gaxiola_jaramillo_2608_22175v1_free_rare_events.py` | 10,186 | `f1b8e5f5535bcfa313914c0720cec3ca51aba536274ca29b6fbb6f818eed46e3` | 10-order NC cumulant/moment recursions, 5 binomial + unequal arrays, log-primitive cancellation, one-trial rational enclosures at `h=1/4,1/64,1/1024` (`266 B`, SHA-256 `d61a6c2cc163e0d5...`) + `42/42` physical mutations killed byte-identically (`2,981 B`, SHA-256 `808085019ba6eb0a...`) |
| `verify_gaxiola_jaramillo_2608_22175v1_referee.py` | 15,116 | `79f171193b0b525d3989c34d30d1837a8d7048999ca00bbb2c2aeeaea5fcc250` | Independent cumulants, transforms through `z^(-4)`, contour & non-regular/lower constants, adversarial edge arrays (`p=1, l=1, l=1e-3, 1e3`), independent 192-cell half-angle rational quadrature (`289 B`, SHA-256 `076c18edb7d17078...`) + `50/50` physical mutations killed byte-identically (`209 B`, SHA-256 `337a36d47e070735...`) |

Total independent dual-mode physical source mutations killed: **`92 / 92`** (`0` survivors).

```sh
python -B -S verify_gaxiola_jaramillo_2608_22175v1_free_rare_events.py
python -B -S -O verify_gaxiola_jaramillo_2608_22175v1_free_rare_events.py --mutations
python -B -S verify_gaxiola_jaramillo_2608_22175v1_referee.py
python -B -S -O verify_gaxiola_jaramillo_2608_22175v1_referee.py --mutations
```

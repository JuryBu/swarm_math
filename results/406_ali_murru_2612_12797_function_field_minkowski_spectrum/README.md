# No Gaps in the Positive Minkowski Spectrum Over a Function Field

**Abstract.** For unimodular polynomial lattices over the Laurent series field with finite residue field of size `q`, we prove that the positive multiplicative covering radii form an initial segment in the offset exponent. This settles Conjecture 13 of Alì, Murru, and Pintore (`arXiv:2612.12797v1`) for every prime power `q` and every dimension `d >= 2`. A positive-radius covering persists on an open neighborhood in `GL_d(K)`, enabling replacement of an arbitrary lattice by a Laurent-polynomial lattice without raising a prescribed positive threshold. Along a composition chain of polynomial sublattices of index `q`, the normalized radius drops by at most a factor of `q` per step, forcing every intermediate level to occur. We further identify the entire positive spectrum with the deficits `dim(R^d/L) - rho(R^d/L)` of finite nilpotent marked polynomial-module quotients (connecting the Laurent product radius to the ordered/NRT covering radius of `x`-shift-invariant linear codes). This reformulates, without resolving, the global boundedness question (Problem 14). Explicit witnesses include `2^{-14}` in dimension `9` (filling a missing entry in Table 1) and exact finite censuses over `29,224` ordered numerator pairs for three-dimensional shears.

---

## 1. Definitions and Main Statement

Write `R = F_q[x]`, `K = F_q((x^{-1}))`, `O = F_q[[x^{-1}]]`, `|f| = q^{deg f}` for `f != 0`, and `|0| = 0`. Here `K` is the *completed* field (denoted `\widetilde{\mathcal K}` in [1], which reserves `\mathcal K` for the rational function field `F_q(x)`). Set `N(v) = prod_{i=1}^d |v_i|`. For a full polynomial lattice `L = g R^d` (`g in GL_d(K)`), define
```
D(L) = |det g|,    M(L) = sup_{z in K^d} inf_{v in L} N(z - v),    H(L) = M(L) / D(L).
```
Since every change of `R`-basis has nonzero constant determinant, `D(L)` is well defined. For a diagonal matrix `B`, the product scales by `|det B|`, so `H(BL) = H(L)`. The lattice `L` is unimodular if `D(L) = 1`, in which case `M(L) = H(L) = mu(L)`. For every full lattice `L`, the value `H(L)` belongs to the unimodular Minkowski spectrum `S_{d,q}`: multiply the first coordinate by `(det g)^{-1}` (which has absolute value `D(L)^{-1}`).

By Mahler [3, §13, pp. 518–519] (and recalled in Soffer Aranov [2, Theorem 1.28]), every unimodular lattice in dimension `d` satisfies the sharp inhomogeneous product bound `mu(L) <= q^{-d}`, attained by the identity lattice `R^d` at the target `(x^{-1}, ..., x^{-1})`. In dimension two, Soffer Aranov [2, Theorem 1.29] proved that the spectrum is the singleton `S_{2,q} = {q^{-2}}`. Because every positive infimum of a nonempty subset of `{0} cup q^Z` is attained, and every finite positive supremum of such values is also attained, the **positive** spectrum `S_{d,q} cap (0, infty)` is contained in `{q^{-d-k} : k >= 0}`. This discreteness argument does not exclude `0`.

**Theorem 1 (No gaps in the positive spectrum).** For every prime power `q`, every `d >= 2`, and every integer `k >= 0`, if any unimodular lattice satisfies `mu(L) <= q^{-d-k}`, then every radius `q^{-d-j}` with `0 <= j <= k` is attained in `S_{d,q}`. Moreover, every attained positive radius is realized by a diagonal normalization of a sublattice `L <= R^d` whose finite quotient `R^d / L` is annihilated by a power of `x`.

Using `<=` rather than `=` in the hypothesis is crucial: the approximation step need not preserve an exact radius. Theorem 1 implies [1, Conjecture 13] and shows additionally that if a unimodular lattice of covering radius `0` exists, then `S_{d,q}` must contain infinitely many distinct positive radii `q^{-d-k}` for all `k >= 0`.

---

## 2. Positive-Threshold Stability and Index Interpolation

**Lemma 2 (Finite covering certificate).** For any positive threshold `r in q^Z`, the condition `M(g R^d) <= r` defines an open subset of `GL_d(K)`.

*Proof.* The compact product `C = (x^{-1} O)^d` is a complete set of representatives for `K^d / R^d`, so all targets take the form `g u` with `u in C`. For each `u in C`, there exists `a in R^d` with `N(g(u - a)) <= r`: otherwise discreteness of `q^Z` would force every approximant to give value `>= q r`, contradicting `inf <= r` (this covers zero infima as well). The product `N` is continuous everywhere, including on coordinate hyperplanes, and `N <= r` is equivalent to the strict open condition `N < q r`. Thus there exist open neighborhoods `V_u` of `g` and `U_u` of `u` on which the same polynomial vector `a` satisfies `N(h(w - a)) < q r` for all `(h, w) in V_u x U_u`. Extracting a finite subcover `{U_{u_m}}` of the compact set `C` and intersecting the corresponding `V_{u_m}` produces an open neighborhood `V` of `g` such that for every `h in V`, `h C` represents `K^d / h R^d` and `M(h R^d) <= r`. QED.

Lemma 2 is the positive discrete-threshold version of upper semicontinuity of `mu`, used in [2, proof of Theorem 1.29]; no uniform bound on all good approximants is claimed.

**Lemma 3 (Reduction to a single prime).** If a unimodular lattice has `M <= r` for a positive threshold `r = q^t` (`t in Z`), then there exists a sublattice `L <= R^d` with `H(L) <= r` and `x^e R^d <= L` for some integer `e >= 0`.

*Proof.* By a diagonal determinant adjustment of absolute value `1`, replace the lattice by one of the same radius generated by a matrix `g in SL_d(K)`. Let `A = F_q[x, x^{-1}]`. Over the field `K`, elementary transvections generate `SL_d(K)`: row additions perform Gaussian elimination, and determinant-one diagonal pairs arise from `w(u) w(-1) = diag(u, u^{-1})` where `w(u) = E_{12}(u) E_{21}(-u^{-1}) E_{12}(u)` also realizes signed row swaps. Since `A` is dense in `K` and matrix multiplication is continuous, truncating the finitely many Laurent-series parameters of an elementary factorization approximates `g` arbitrarily closely within `SL_d(A)`. Lemma 2 yields `h in SL_d(A)` with `M(h R^d) <= r`.

Choose `s >= 0` such that `B = x^s h` has all entries in `R`. Then `L = B R^d <= R^d`, `det B = x^{sd}`, and the adjugate identity `B adj(B) = x^{sd} I` gives `x^{sd} R^d <= L`. By diagonal invariance, `H(L) = M(h R^d) <= r`. QED.

**Lemma 4 (Index step).** If `L' <= L <= R^d` are full lattices with `[L : L'] = q`, then `H(L') >= q^{-1} H(L)`.

*Proof.* Restricting approximants from `L` to `L'` gives `M(L') >= M(L)`, while Smith normal form over the PID `R` shows `D(L') = |L / L'| D(L) = q D(L)`. Dividing yields `H(L') >= q^{-1} H(L)`. QED.

*Proof of Theorem 1.* For `L_0 = R^d`, polynomial parts yield `M(R^d) <= q^{-d}`, with equality at `(x^{-1}, ..., x^{-1})` (Mahler [3, §13]). For `L` given by Lemma 3, the finite `R`-module `R^d / L` is annihilated by a power of `x`, so multiplication by `x` is nilpotent on every simple composition factor, forcing each simple factor to be isomorphic to `R/(x)` (dimension `1` over `F_q`). Pulling back a composition series gives
```
R^d = L_0 > L_1 > ... > L_n = L,    [L_{i-1} : L_i] = q.
```
At the fixed target `(x^{-1}, ..., x^{-1})`, every polynomial vector in `R^d` has product distance at least `q^{-d}`, so every `M(L_i) >= q^{-d} > 0`. Writing `H(L_i) = q^{-d - k_i}` (with `k_i >= 0` by §1), we have `k_0 = 0`, `k_n >= k`, and Lemma 4 yields `k_i <= k_{i-1} + 1` (note that `(k_i)` need not be monotone: explicit non-monotone chains exist, e.g., offsets `0, 0, 1, 0` for `q = 2, d = 3`). For each `1 <= j <= k`, the first index `i` with `k_i >= j` satisfies `k_i = j`. Diagonal normalization (§1) produces the required unimodular lattices. QED.

---

## 3. Finite Marked-Module Reformulation and NRT Covering Connection

Let `Q = R^d / L` be a finite `R`-module killed by a power of `x`, with `n = dim_{F_q} Q`. Define `ell(0) = 0` and `ell(f) = 1 + deg f` for nonzero `f in R`, and set
```
rho(Q) = max_{s in Q} min_{h in R^d : h + L = s} sum_{i=1}^d ell(h_i).
```
Notice that modulo `x^e` (where `x^e Q = 0`), the coordinate length sum `sum_{i=1}^d ell(h_i)` is precisely the classical **Niederreiter–Rosenbloom–Tsfasman (NRT) ordered weight** [4, 5], and `rho(Q)` is the ordered covering radius of the linear code `L / x^e R^d <= (R / x^e)^d` of codimension `n`, with the extra algebraic constraint that the code is closed under simultaneous coordinatewise multiplication by `x` (an `R`-submodule). The ordered images of the standard basis vectors of `R^d` are part of the marked data: `rho` is not an invariant of the abstract module alone (for instance, on `Q = F_2^2` with `x = 0`, the markings `(e_1, e_2, 0)` and `(e_1, e_2, e_1 + e_2)` yield `rho = 2` and `rho = 1`, respectively). The contribution of Theorem 5 is not a new metric, but the exact bridge converting the Laurent multiplicative covering radius of every positive spectrum level into a finite marked `x`-primary quotient deficit.

**Theorem 5.** For every such marked quotient `Q = R^d / L`, the attained offset is `n - rho(Q)`. Conversely, every attained positive spectrum level arises in this way. In particular,
```
k_max(d, q) = sup_{L : x^e R^d <= L <= R^d for some e} (dim_{F_q}(R^d / L) - rho(R^d / L)).
```

*Proof.* Decompose any target `z in K^d` as `z = P + u` with `P in R^d` and `u in C`. For any `v in L`, setting `h = P - v` (representing `P + L`) gives `N(z - v) <= q^{-d + sum_i ell(h_i)}`: each nonzero coordinate `h_i` contributes `q^{deg h_i} = q^{-1 + ell(h_i)}`, while each zero coordinate contributes `|u_i| <= q^{-1}`. At the uniform tail `u = (x^{-1}, ..., x^{-1})`, equality holds simultaneously for every `h in R^d`. Taking `inf` over `v in L` and then `sup` over `z` yields `M(L) = q^{-d + rho(Q)}`. Since `D(L) = q^n`, the offset equals `n - rho(Q)`. Conversely, Theorem 1 at the exact threshold realizes every attained positive offset by an `x`-primary sublattice. Each minimization is finite and effective because reducing each coordinate modulo `x^e` preserves the coset in `Q` without increasing `ell`. QED.

Theorem 5 gives a finite representative for each attained positive level, without supplying a uniform bound on `n`; it neither proves `k_max(3, 2) < infty` nor proves it infinite.

**Length-dependent sphere-covering bound.** For a marked quotient of dimension `n` with `r = rho(Q)` and deficit `k = n - r`, the NRT ball of radius `r` must contain at least `q^n` elements before projection onto `Q`. At exact cost `t > 0` with `s` nonzero coordinates, there are `C(d, s) C(t - 1, s - 1) (q - 1)^s q^{t - s}` vectors. Summing over all `0 <= t <= r` (using at most `C(t + d - 1, d - 1)` weak compositions and `q^t` vectors per composition) gives the standard ordered-metric covering bound
```
(q - 1) q^k  <=  q * C(r + d - 1, d - 1)  <=  q * C(n + d - 1, d - 1),
```
using `r <= n` (`H(L) <= q^{-d}`). Thus fixed-dimensional deficits grow at most logarithmically in quotient length `n`, which does not bound `k` uniformly over all `n`.

---

## 4. Explicit Missing Entry `2^{-14}` in Dimension 9 and Source Alignment

In the official v1 of [1], the common-column formula is **Theorem 8** (p. 8, `thm:main2`, TeX lines 363–400): for the unit upper-triangular star lattice with `d - 1` identical entries `x^{-m}` in the last column, the exact offset is `sum_{j=1}^m floor((d - 1) / q^j)`, while **Corollary 9** (p. 9, `cor:spectrum`, lines 404–407) supplies offsets `0` through `floor((d - 1) / q)` and **Theorem 7** (p. 7) gives an upper bound for arbitrary unit columns `x^{-m} eta_i`. **Proposition 11** (p. 12, `prop:q2d3`, lines 578–582) treats the binary 3D shear `P = T(x^{-1} + x^{-4}, x^{-1} + x^{-2} + x^{-3}) R^3` of radius `2^{-5}`, and **Conjecture 13** / **Problem 14** appear on p. 17 (lines 866–880).

Let `T(i, j)` denote the `3 x 3` unit upper-triangular matrix whose last column has entries `(i, j, 1)^T`, and put `P = T(x^{-1} + x^{-4}, x^{-1} + x^{-2} + x^{-3}) R^3` (radius `2^{-5}`) and `S = T(x^{-1}, x^{-1}) R^3` (radius `2^{-4}`). By multiplicativity on independent direct sums ([1, Lemma 6, p. 6]),
```
mu(P oplus P oplus S) = 2^{-5} * 2^{-5} * 2^{-4} = 2^{-14}.
```
This directly fills the missing exponent `-14` (offset `5`) in Table 1 (p. 13) for `(d, q) = (9, 2)`. Together with Table 1 (which reaches offset `7`, i.e., `2^{-16}`) and Theorem 1, all offsets `0` through `7` lie in `S_{9,2}` (without asserting maximality of `7`).

---

## 5. Exact Finite Censuses in Dimension Three and Hankel Comparison

Consider the 3D rational shear lattice `T(A / x^m, B / x^m) R^3` with polynomial numerators `A, B` (`deg < m`). This rational-shear setting and its reduction to prefix-matching and dual Hankel linear systems were introduced by Soffer Aranov [2, §3.3, pp. 727–729, eqs. (3.10)–(3.15)]. Denoting multiplication modulo `x^m` by a bar and letting `p_m(u, v)` count the matching initial digits of degree-`< m` polynomials read from `x^{m-1}` down to `1` (including leading zeros), Theorem 5 gives the exact offset formula
```
k = min_{u, v mod x^m} max_{C mod x^m} { p_m(u, bar(A C)) + p_m(v, bar(B C)) - ell(C) },   (1)
```
where the zero polynomial `C = 0` contributes `ell(0) = 0` (not `1`). Indeed, multiplying the first two rows by `x^m` yields the submodule `{h in R^3 : h_1 - A h_3 = h_2 - B h_3 = 0 mod x^m}` of quotient dimension `2m`; minimizing over `C = h_3 mod x^m` with exact residual lengths `m - p_m` and the uniform tail `(x^{-1}, x^{-1}, x^{-1})` proves (1) exactly for the infinite Laurent-series lattice.

For an independent lower-radius verification via dual Hankel systems (cf. [2, §3.3, eqs. (3.10)–(3.15)]), write `C = sum_{j=0}^n c_j x^j` (`n >= 0`) and let `a_i, b_i` be the coefficients of `x^{-i}` in `A/x^m, B/x^m` (zero-padded). Matching `r` initial digits in the first coordinate and `s` in the second yields the Hankel rows `(a_{i+j})_{j=0}^n` (`1 <= i <= r`) and `(b_{i+j})_{j=0}^n` (`1 <= i <= s`). To improve a nonzero polynomial `C` of degree `n` from offset `k` to `k + 1`, the first mismatched digits at positions `r + 1` and `s + 1` yield product exponent `n - r - s - 2`, requiring `r + s = n + k + 2` (`0 <= r, s <= m`). We note a minor off-by-one boundary index discrepancy in the printed transition from (3.12) to (3.14) on p. 728 of [2]: condition `|E| <= q^{-l}` in (3.12) requires matching the first `l - 1` digits rather than `1 <= i <= l` (for `q = 2, N = 1, l = 1`, taking `theta = x^{-2}, alpha = x^{-1} + x^{-2}, phi = x^{-1}, beta = x^{-1} + x^{-3}` yields error product `2^{-4}` with `0` and `2` matched leading digits). Formula (1) and the threshold `r + s = n + k + 2` keep the exact index alignment and handle `C = 0` explicitly.

Testing every target `(u, v)` via finite cylinder unions over `C` gives the following exact census of **ordered numerator pairs `(A, B)`** (including zero and pairs already arising at smaller `m`; not isometry classes), totaling `29,224` pairs:

| `q` | `m` | Ordered pairs | Offset `>= 1` | Offset `>= 2` | Offset `>= 3` |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 4 | 1 | 0 | 0 |
| 2 | 2 | 16 | 7 | 0 | 0 |
| 2 | 3 | 64 | 41 | 0 | 0 |
| 2 | 4 | 256 | 185 | 2 | 0 |
| 2 | 5 | 1,024 | 849 | 10 | 0 |
| 2 | 6 | 4,096 | 3,631 | 76 | 0 |
| 2 | 7 | 16,384 | 15,327 | 456 | 0 |
| 3 | 1 | 9 | 0 | 0 | 0 |
| 3 | 2 | 81 | 0 | 0 | 0 |
| 3 | 3 | 729 | 32 | 0 | 0 |
| 3 | 4 | 6,561 | 696 | 0 | 0 |

Encoding polynomials by evaluating their canonical digits at `q`, the binary example `(m, A, B) = (4, 9, 14)` (`x^{-1} + x^{-4}, x^{-1} + x^{-2} + x^{-3}`) has worst target `(u, v) = (3, 8)` with offset `2`, and the ternary example `(3, 12, 10)` ([1, Theorem 10, p. 9]) has worst target `(3, 18)` with offset `1`. At these worst targets, every Hankel system with `r + s = n + k + 2` (14 systems for binary, 9 for ternary) has augmented rank strictly larger than coefficient rank (even without forcing the leading coefficient of `C` to be nonzero), independently certifying the lower bounds. Along the explicit index-2 congruence chain `(i, j) = (0,0), (1,0), ..., (4,0), (4,1), ..., (4,4)` for `(4, 9, 14)`, the offsets are `0, 0, 0, 0, 0, 0, 1, 1, 2`. All finite computations are independently certified with physical-source mutation testing in `verify_ali_murru_2612_12797_minkowski_spectrum.py`.

**Remaining problem.** In dimension `2`, `k_max(2, q) = 0` by [2]. In dimension `3`, `k_max(3, 2) >= 2` and `k_max(3, 3), k_max(3, 4) >= 1` by [1, Theorem 10, Propositions 11–12]. Determining whether `k_max(d, q)` is finite for `d >= 3` (Problem 14 of [1]) remains open.

---

### References

1. R. Alì, N. Murru, F. Pintore, *On the non-triviality of the Minkowski spectrum over function fields*, [arXiv:2612.12797v1](https://arxiv.org/abs/2612.12797v1), 8 December 2026. [Official PDF](https://arxiv.org/pdf/2612.12797v1); [versioned source](https://arxiv.org/src/2612.12797v1).
2. N. Soffer Aranov, *On covering radii in function fields*, Monatshefte für Mathematik **206** (2025), 705–734, [doi:10.1007/s00605-024-02049-8](https://doi.org/10.1007/s00605-024-02049-8).
3. K. Mahler, *An analogue to Minkowski's geometry of numbers in a field of series*, Annals of Mathematics **42** (1941), 488–522 (§13, pp. 518–519).
4. A. Barg and P. Purkayastha, *Bounds on ordered codes and orthogonal arrays*, Moscow Mathematical Journal **9** (2009), 211–243 ([arXiv:cs/0702033](https://arxiv.org/abs/cs/0702033)).
5. M. Firer, M. M. S. Alves, J. A. Pinheiro, and L. Panek, *Poset Codes: Partial Orders, Metrics and Coding Theory* (NRT ordered covering radius context).

# A Logarithmic Cutoff for the First Additive Hoffman Interval on Trees

**Target:** Section 5, Problem 1 (p. 20) of S. Sun, M. Guo, H. Ge, and K. C. Das, *Hoffman-type Results for the Sum of k Largest Eigenvalues of a Graph*, arXiv:2609.23707v1 (2026).

## Abstract

For fixed integer `k >= 2` and sufficiently large order `n`, we completely
classify the seven candidate tree families from Theorem 4.3 of Sun, Guo, Ge,
and Das [1] for membership in the first additive Hoffman interval
`[2k, 2k - 2 + eta)`, where `eta = sqrt(2 + sqrt(5))`. Five fixed-end or
tripod families always qualify for all sufficiently large `n`. In each of the
two mobile-branch families, the accepted branch distances form a terminal
integer interval whose first accepted integer is one of two explicitly located
consecutive integers (`h` or `h + 1`). A finite integer-coefficient algebraic
sign test in `Q(eta)`, depending only on `n` and the attachment sites and using
no numerical spectral input, decides the critical distance `d = h` with zero
undecided instances. The sharp cutoff arises from an exponentially small
reflected bound-state excess balanced against an `n^(-2)` band-edge deficit,
with distinct leading band constants depending on whether the far end is plain
(Dirichlet) or forked (half-integer Neumann).

## 1. Main Theorem and Attribution

All graphs are finite, simple, and undirected. Write `lambda_1 >= ... >= lambda_n`
for the adjacency eigenvalues counted with multiplicity, and
`S_k = sum_{i=1}^k lambda_i`. Denote by `Q(p; i:s, ...)` a spine path on `p`
vertices `0, ..., p - 1` extended at each listed internal site `i` by a fresh
pendant path of `s` additional vertices (translating the notation
`P^{m_1, ..., m_t}_{s_1, ..., s_t, p}` of [1, Sec. 2.1, p. 4]). A tripod
`T(i, j, l)` identifies one endpoint of paths of edge lengths `i, j, l`. Set
`U = 2k - 2 + eta`, where `eta = sqrt(2 + sqrt(5))` is the unique root in
`(2, 3)` of `X^4 - 4 X^2 - 1 = 0`.

**Theorem.** Fix `k >= 2`. For all sufficiently large `n` (depending only on
`k`), each of the following five tree families satisfies `2k <= S_k < U`:

    Q(n - 2; 2:1, n - 6:1),      Q(n - 2; 2:1, n - 5:1),
    Q(n - 3; 1:1, n - 6:2),      T(2, 2, n - 5),
    T(1, c, n - c - 2)           for 2 <= c <= n - 4.

For the two mobile-attachment families, define the branch distance `d` and
band-edge constant `B` by:

    Q(n - 2; 1:1, b:1),          4 <= b <= n - 5:
        d = b,                   B = B_P := pi^2 sum_{j=1}^{k-1} j^2;
    Q(n - 3; 1:1, a:1, n - 5:1), 4 <= a <= n - 8:
        d = min(a, n - 4 - a),   B = B_N := pi^2 sum_{j=1}^{k-1} (j - 1/2)^2.

Set `r = (eta - 1/eta)/2`, `C = 1 / (2 sqrt(5) eta)`, and

    x = log(n sqrt(C / B)) / log(1 / r),       h = floor(x + 1/2).

Then for all sufficiently large `n`: every distance `d < h` lies strictly above
`U` (`S_k > U`), and every distance `d > h` lies strictly inside `[2k, U)`. At
the single critical integer `d = h`, membership (`S_k < U` vs `S_k > U`) is
decided exactly by the following finite algebraic procedure (taking only the
integers `p` and attachment site set `J`; the two mirror sites in the
dual-fork row give isomorphic trees):

1. Set `D = binom(n, k)` and define path polynomials `P_0 = 1`, `P_1 = X`,
   `P_j = X P_{j-1} - P_{j-2}`. Form the exact integer characteristic
   polynomial

       f(X) = sum_{I subset J} (-1)^|I| X^(|J| - |I|) product_{H} P_{|H|}(X),

   where `H` ranges over the maximal consecutive integer intervals of
   `[0, p - 1] \ I`.
2. Let `M` be the `n x n` integer companion matrix of `f`, and let `L` be the
   induced `D x D` integer additive-compound matrix on the `k`-th exterior
   power (replacing one basis factor `e_i` by `M e_i` at a time and summing
   with permutation signs).
3. Accept `d = h` if and only if **every coefficient** of `det((Y + U) I_D - L)`
   (as a polynomial in `Y` over the ordered number field `Q(eta)`) is strictly
   positive. Thus the first accepted distance is `h` if the test passes and
   `h + 1` otherwise.

*Attribution and positioning relative to [1] and prior literature:* In [1, Sec. 5]
immediately after Problem 1, Sun, Guo, Ge, and Das already affirm membership
for the two tripod families `T(2, 2, n - 5)` and `T(1, c, n - c - 2)` and
anticipate membership for the other three fixed-end quipu rows, while
[1, Remark 4.4] already proves/anticipates exclusion at sufficiently small
attachment distances in both mobile families. Our Section 4 provides
self-contained independent proofs for the two tripod rows and confirms the
source paper's expectation for the three fixed-end quipus. Furthermore,
[1, Proof of Theorem 4.2, Steps 2-3] already uses an exponential-versus-`n^(-2)`
spectral tradeoff for a *unicyclic* family `U_n`, and Belardo, Li Marzi, and
Simic [4] studied single-eigenvalue (`lambda_1`) orderings for diameter-`n - 3`
two-branch trees (see also Brouwer-Neumaier [2] for single-radius
classifications). The distinct new contribution here is the uniform
distance-dependent mobile-attachment classification across all fixed `k >= 2`:
the exact reflected-state amplitude `C = 1/(2 sqrt(5) eta)`, the two distinct
far-boundary band constants `B_P` (plain end) and `B_N` (forked end), the
uniform cutoff strip `|d - x| < 1/4`, and the exact finite decision rule at
`d = h`. This answers Problem 1 of [1], not the broader question about higher
Hoffman limit points.

One can select the critical integer purely algebraically without logarithms:
replacing `pi^2` in `B` by `10` shifts `x` by less than `1/8` (since
`3.14 < pi < 3.15` and `0.78 < r < 0.79`), and our proof resolves every
distance with `|d - x| >= 1/4` for large `n`.

## 2. Path Responses and Uniform Preliminary Bounds

For `z > 2`, write `t = (z - sqrt(z^2 - 4))/2`, so `z = t + 1/t`. For a spine
arm of length `L` from a central vertex, let `R` be the diagonal entry of
`(z I - A_arm)^(-1)` at its former neighbor. A plain end has Dirichlet response
`D_L(z)` and a forked end (`L >= 3`, two interchangeable terminal leaves at
distance 1 from the tip) has Neumann-like response `N_L(z)`:

    D_L(z) = t (1 - t^(2L)) / (1 - t^(2L + 2)),
    N_L(z) = t (1 + t^(2L - 2)) / (1 + t^(2L)).

Deleting the central vertex leaves arm spectra with top eigenvalues
`2 cos(j pi / (L + 1))` (plain) and `2 cos((j - 1/2) pi / L)` (forked, symmetric
subspace of dimension `L`, plus one antisymmetric zero eigenvalue). Both arm
spectral radii lie strictly below `2 - c_0 / n^2` for an absolute constant
`c_0 > 0` whenever `L <= n`.

Every candidate tree contains `T(1, 2, 7)` as a subgraph for large `n`. The
central Schur residual of `T(1, 2, 7)` at `z = 2` is `2 - 1/2 - 2/3 - 7/8 < 0`,
so its spectral radius strictly exceeds `2`. Combined with an induced path of
length at least `(n - 4)/2` giving `lambda_k >= 2 - O_k(n^(-2))`, we obtain
`S_k > 2k` uniformly for all sufficiently large `n`.

At the mobile branch vertex, the secular equation for the unique outlier
`lambda_1 > 2` is

    F(z) = z - 1/z - R_left(z) - R_right(z) = 0,

with `F'(z) >= 1` on `z > 2`. At `z = eta`, `t = r`, `t^(-1) - t = 1/eta`,
`z - 1/z - 2 t = 0`, and

    N_L(z) - t =  (t^(-1) - t) t^(2L) / (1 + t^(2L)),
    D_L(z) - t = -(t^(-1) - t) t^(2L + 2) / (1 - t^(2L + 2)).

Deleting the mobile vertex and interlacing yields `lambda_2 <= 2 - c_0 / n^2`,
so the band deficit `Delta := sum_{i=2}^k (2 - lambda_i)` satisfies uniformly

    c_0 / n^2 <= Delta <= C_k / n^2.                               (1)

## 3. The Mobile-Attachment Cutoff

For the fork/plain row `L_left = b`, `L_right = n - 3 - b`; for the fork/fork
row `L_left = a`, `L_right = n - 4 - a`. From `F(eta)` and `F' >= 1`,

    lambda_1 - eta <= 2 (r^(-1) - r) r^(2d).                        (2)

If `d` stays bounded as `n -> inf`, the far response approaches `t`, forcing
`lambda_1 - eta` above a fixed positive constant while `Delta -> 0`, so
`S_k > U`. When `d -> inf` with `d = O(log n)`, the opposite arm has length
`n - O(log n)` and exponentially negligible correction relative to `r^(2d)`.
Dividing `-F(eta) = (r^(-1) - r) r^(2d) (1 + o(1))` by the limiting derivative
`eta^2 + eta^(-2)` of `sqrt(z^2 - 4) - 1/z` at `eta` yields

    lambda_1 - eta = C r^(2d) (1 + o(1)),      C = 1 / (2 sqrt(5) eta).  (3)

In the same regime, the short arm has top eigenvalue `<= 2 - Omega(d^(-2))`, so
the top `k - 1` band eigenvalues come solely from the long arm of length
`L = n - O(d + 1)`. Deleting the mobile vertex upper-bounds `lambda_{j+1}` by
mode `j` of the long arm; retaining an induced `T(1, 2, 7)` at the mobile
vertex (pointing the arm of length 7 into the long side) disjoint from the
remaining long arm of length `L - 8` lower-bounds `lambda_{j+1}` by mode `j` of
that shortened arm (with the identical far-end boundary condition). Expanding
the cosine formulas gives

    Delta = B / n^2 + O_k((d + 1) / n^3),                           (4)

with `B = B_P` (plain far end) or `B = B_N` (forked far end).

By subsequence extraction across the three regimes (`d - x -> +inf`,
`d - x -> -inf`, and bounded `d - x`), equations (1)-(4) yield

    n^2 (S_k - U) = B (r^(2(d - x)) - 1) + o(1).                    (5)

For every `|d - x| >= 1/4`, the leading sign in (5) is uniformly bounded away
from zero, settling all distances except at most the single integer `h` in the
strip `|d - x| < 1/4`. Moreover, near `|d - x| <= 1` the scaled error in (5) is
`O_k((log n)/n)`, so the exceptional sign ambiguity occurs on at most
`O_k(log N)` orders in `[N, 2N]`, and both outcomes (`h` accepted vs `h`
rejected) genuinely occur infinitely often (choosing `n` nearest to
`sqrt(B/C) r^(-m -/+ 1/3)` puts `d = m = h` on opposite sides of `U`).

## 4. The Five Unconditional Families

- `T(1, c, n - c - 2)` (`2 <= c <= n - 4`): at the degree-3 center both plain
  responses are strictly below `t` at `z = eta`, so `lambda_1 < eta` and center
  deletion gives `lambda_2 < 2`, hence `S_k < U`.
- `T(2, 2, n - 5)`: the two length-2 arms have response `d_2(z) = z/(z^2 - 1)`,
  and `eta - 2 d_2(eta) - r = 0` (equivalent to `r^4 + r^2 = 1`). Replacing `r`
  by a finite plain arm strictly lowers the root below `eta`, and `lambda_2 < 2`.
- `Q(n - 3; 1:1, n - 6:2)`: same two length-2 arms plus a forked long arm of
  length `L = n - 6`. The residual `z - 2 d_2(z) - N_L(z)` bounds
  `lambda_1 - eta <= (r^(-1) - r) r^(2L)`, which is dominated by the polynomial
  deficit `2 - lambda_2 >= c_0 / n^2`.
- `Q(n - 2; 2:1, n - 6:1)` and `Q(n - 2; 2:1, n - 5:1)`: bisect the spine
  between the two branch vertices and add a diagonal loop `1` at each cut
  endpoint; the adjacency matrix is dominated in quadratic-form order by the
  sum of the two capped blocks (`u^2 + v^2 - 2 u v = (u - v)^2 >= 0`). Each
  block has two short arms of lengths `(1, 2)` or `(1, 3)` plus a capped long
  arm whose Schur response decreases to `t` as its length grows. Testing
  `y = z - d_1(z) - d_i(z) > t(z)` at `z = 101/50` for `(1, 2)` and
  `z = 2037/1000` for `(1, 3)` bounds the two localized outlier modes by
  `101/50` and `2037/1000` respectively (at least one block is `(1, 2)`), while
  every remaining mode is `<= 2`. Thus
  `S_k <= 2(k - 2) + 101/50 + 2037/1000 < 2k - 2 + eta` because
  `2057/1000 < eta`.

## 5. Exactness at the Exceptional Distance `d = h`

Expanding `det(X I - A)` of a tree over matchings grouped by the selected
subset `I subset J` of pendant edges gives the exact integer polynomial `f(X)`.
Triangularizing its companion matrix `M` over `C` shows the additive compound
`L` on the `k`-th exterior power has diagonal entries equal to all sums of `k`
distinct eigenvalue indices, whose maximum is `S_k`. Because every eigenvalue
sum lies in a totally real splitting field whereas `eta` has a nonreal
conjugate (`sqrt(2 - sqrt(5))` under `sqrt(5) |-> -sqrt(5)`), strict equality
`S_k = U` is algebraically impossible. Therefore `S_k < U` holds if and only if
every factor `Y + U - s` of `det((Y + U) I_D - L)` has strictly positive
constant term, equivalently every coefficient of `det((Y + U) I_D - L)` in `Y`
is strictly positive in `Q(eta)`.

For practical computation, eliminating degree-1 pendant leaves gives a
tridiagonal spine matrix whose Sturm continuant sign changes count exact
eigenvalues above `z`, allowing fast dyadic isolation of `lambda_1, ..., lambda_k`
and `eta` to decide the sign of `S_k - U` in finitely many rational steps.

## 6. Computational Verification and Reproduction

Two independent pure-standard-library Python 3.9 exact rational/algebraic
verifiers accompany this proof (total 73 physical source-mutation tests, all
killed identically in `-B -S` and `-B -S -O` modes with empty stderr):

1. `verify_sun_2609_23707_hoffman_cutoff.py` (author verifier, 38/38 mutations
   killed): verifies the exact algebraic identities for `eta`, `r`, `C`,
   `T(1, 2, 7)` Schur residual, capped block bounds `101/50` and `2037/1000`,
   exact matching polynomial `f(X)`, exterior additive compound `L`, Sturm
   continuant dyadic isolation across all seven families, and `d = h - 1, h, h + 1`
   cutoff sign transitions.
2. `verify_sun_2609_23707_referee.py` (independent blind-referee verifier,
   35/35 mutations killed): independently implements integer matching
   polynomials, rational Sturm inertia, dyadic root enclosures, Machin bounds
   for `pi`, dense adjacency-vs-companion additive compounds for `k = 2, 3, 4`,
   66 unconditional fixed/tripod decisions at `n = 180, 241`, 30 mobile
   endpoint/mid-spine decisions, 10 near-cutoff triples `(h - 1, h, h + 1)` up
   to `n = 446` including hostile half-integer probes (`x` within `10^(-4)` of
   `15.5` and `12.5`) confirming both `O` and `I` outcomes at `d = h` and
   strictly separating `B_P` from `B_N`.

Reproduce both verifiers in standard and optimized bytecode modes:

```sh
python -B -S verify_sun_2609_23707_hoffman_cutoff.py --mutations
python -B -S -O verify_sun_2609_23707_hoffman_cutoff.py --mutations
python -B -S verify_sun_2609_23707_referee.py --mutations
python -B -S -O verify_sun_2609_23707_referee.py --mutations
```

## References

[1] S. Sun, M. Guo, H. Ge, and K. C. Das, *Hoffman-type Results for the Sum of
k Largest Eigenvalues of a Graph*, arXiv:2609.23707v1 (2026), especially
Theorem 4.2, Theorem 4.3, Remark 4.4, and Section 5, Problem 1.

[2] A. E. Brouwer and A. Neumaier, *The graphs with spectral radius between 2
and sqrt(2 + sqrt(5))*, Linear Algebra and its Applications 114/115 (1989),
273-276, doi:10.1016/0024-3795(89)90466-7.

[3] S. Sun, Y. Min, and K. C. Das, *Extremal graphs for the sum of two largest
eigenvalues*, AIMS Mathematics 11 (2026), 15028-15036,
doi:10.3934/math.2026618.

[4] F. Belardo, E. M. Li Marzi, and S. K. Simic, *Ordering graphs with index in
the interval (2, sqrt(2 + sqrt(5)))*, Discrete Applied Mathematics / Linear
Algebra and its Applications (2007), doi:10.1016/j.laa.2006.09.009.

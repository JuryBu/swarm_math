# Prescribed Coordinate Tangents and the Sharp Affine Tropical Defect Sum

## Abstract

Failure of the Hall-type capacity condition in the supercritical range of Cao's Question 5.16 (`arXiv:2612.18009v2`) does not force a strict excess over the Griffiths defect bound. For **complete prescribed incidence and tangent data** at all coordinate points of the tropical projective plane (`n = q = 2`, `d >= 2`), two regular forms suffice: requiring incidence only at `E_0` with tangent set `Theta_0 = {1}` yields a regular-realizable family that violates the capacity condition (`2 > 1`) in the supercritical regime (`2q = 4 > 3`), yet forces the sharp maximum total affine defect to be `2/d < 3/d` (specifically **`1 < 3/2`** for two regular conics `d = 2`) over *every* regular realization and *every* affine direction. This strict sub-Griffiths obstruction persists for arbitrary source dimension among finite real-valued tropical holomorphic maps.

For arbitrary prescribed coordinate tangent data (complete or partial), we give an exact, finite decision and optimization criterion depending only on `(n, d)` and the input tangent sets. One builds a universal finite direction table `R_{n,d}` from the lattice comparison arrangement and, for each row and ray, solves an independent lattice-slab problem incorporating the exact coherent unimodular upper-lifting constraint. The minimum slab-width sum gives the sharp defect sum `q - M/d` and constructs attaining regular forms and a rational direction. An equivalent fixed-tuple difference-body containment `c(Delta - Delta) <= sum_j (P_j - P_j)` also clarifies prior examples, including an explicit priority boundary: although Cao's Remarks 5.11 and 5.17 only evaluate one chosen cubic family and direction, the complete tangent data stated in Remark 5.11 already lock every completion and affine direction to total defect `<= 1 = (n+1)/d` via three forced difference-body vectors. Our contributions cleanly separate three layers: (i) that weak equality lock deduced from Cao's published cubic data, (ii) a **strictly sub-Griffiths** plane obstruction (`2/d < 3/d`, `1 < 3/2` for conics) for all `d >= 2`, and (iii) the general finite realizability-and-optimization criterion over unknown supports and coherent lifts.

---

## 1. Conventions and Question 5.16

We follow Tingbin Cao, *Griffiths' defect relation for tropical and exponential-sum-type maps of any source dimension* ([arXiv:2612.18009v2](https://arxiv.org/abs/2612.18009v2), [official PDF](https://arxiv.org/pdf/2612.18009v2), [source](https://arxiv.org/src/2612.18009v2)). The tangent sets are defined in equation (9), the Hall-type capacity condition in Definition 2.14, equation (10) (v2, p. 11), the defect relation in equation (20) (v2, p. 23), and Theorem 5.14, Example 5.15, Question 5.16, and Remark 5.17 on v2, p. 24. All statements below concerning maxima over *prescribed data* quantify over all regular realizations matching the prescribed data and all admissible directions, rather than a single pre-selected polynomial.

Write `K = {0, ..., n}`, `Delta = conv{e_k : k in K}`, and `L = d*Delta cap Z^{n+1}` with `n, d >= 1`. Tropical projective space is the quotient of `(R cup {-infty})^{n+1} \ {(-infty, ..., -infty)}` by uniform real translation. The coordinate point `E_k` has only its `k`-th coordinate finite. On a finite support `S <= L` with `|S| >= 2`, a tropical homogeneous polynomial of degree `d` is
```
Q(v) = max_{p in S} (c_p + p . v),   c_p in R,   P = conv(S).
```
Its hypersurface `V(Q)` is the locus where the maximum is attained at least twice, including points where every term equals `-infty`. Hence `E_k in V(Q)` if and only if `d*e_k not in S`. When `E_k in V(Q)`, its tangent set `Theta_k` (Cao, eq. (9)) consists of precisely those `i != k` with `(d-1)e_k + e_i in S`. A **complete data row** records at each coordinate point `E_k` either non-incidence (`d*e_k in S`) or the *exact* tangent set `Theta_k` (`d*e_k not in S`, prescribing membership of every neighbor `(d-1)e_k + e_i`). For `d in {1, 2}` distinct vertex tests may query the same exponent, and a single support `S` must satisfy all of them simultaneously. The capacity condition (Cao, Def. 2.14, eq. (10)) requires that for every `k in K` and every subset `U <= K \ {k}`, the number of incident rows with `Theta_k <= U` is at most `|U|`.

By Cao, Definition 2.7 (v2, p. 7), regularity of `Q` imposes three conditions:
1. **(R1)** the upper subdivision of `P` induced by the coefficients `c_p` is a triangulation into lattice simplices of normalized volume `1`, measured in their relative affine lattice;
2. **(R2)** `max_{p in S} p_k >= d - 1` for every `k in K`;
3. **(R3)** when `n >= 2`, `min_{p in S} p_k = 0` for every `k in K`.

Condition (R1) forces lattice saturation *inside `P`* (every lattice point in a unimodular simplex is a vertex), though it does not force `P = d*Delta`. Conversely, in dimension `n >= 3`, lattice saturation alone does not imply regular unimodular triangulability, so a genuine lifting test is indispensable.

A tropical holomorphic map is given by a reduced tuple of finite real-valued tropical entire functions `f = (f_0, ..., f_n)` with no common point of nondifferentiability (Cao, §§2.4–2.5). For a one-dimensional affine curve `f_i(t) = u_i t + b_i` (`t in R`), the direction is the real vector `u` with positive spread `s(u) = max_i u_i - min_i u_i > 0`. Set `G(t) = max_i f_i(t)`, `H(t) = Q(f(t))`, and `J_r g = (g(r) + g(-r))/2 - g(0)`. Then `T_f(r) = J_r G`, `N_f(r, V(Q)) = J_r H` (tropical Jensen formula), and `delta = 1 - limsup_{r -> infty} N_f(r, V(Q)) / (d T_f(r))`. Writing `w_P(u) = max_{p in P} (p . u) - min_{p in P} (p . u)`, the slopes at infinity yield
```
T_f(r) = r * s(u) / 2 + O(1),   N_f(r, V(Q)) = r * w_P(u) / 2 + O(1),   delta = 1 - w_P(u) / (d * s(u)).   (1)
```
Formula (1) is Cao's Remark 3.5 (v2, p. 13), not a new formula. Changing intercepts or coefficients while keeping `S` fixed moves finite breakpoints without altering the asymptotic ratio.

For a nonaffine one-dimensional finite-slope map, let `a_i = max S(f_i)` and `b_i = min S(f_i)` be the two end-slope vectors (`b_i <= a_i`), with `A = max_i a_i > B = min_i b_i`. By Cao's Corollary 3.4 (v2, p. 13), formula (1) holds with `A - B` replacing `s(u)` and `max_{p in P} (p . a) - min_{p in P} (p . b)` replacing `w_P(u)`. At an upper-extremal coordinate, either the pure power attains `dA` or (R2) supplies a neighbor with inner product at least `(d-1)A + B = dA - (A - B)`; similarly at a lower-extremal coordinate the minimum is at most `dB + (A - B)`. Dividing the gap sum by `d(A - B)` gives the unconditional single-divisor bound `delta <= 2/d` (and always `delta <= 1`). Hence `2q <= n + 1` rules out strict excess over `(n + 1)/d` regardless of capacity. In higher source dimension `s > 1`, Cao's Lemma 3.1 and Theorem 3.10 use normalized spherical means of `G(r*theta)` and `H(r*theta)` minus central values, with direction-dependent slope vector `sigma(theta)`; no conflation with the affine direction in Question 5.16 is made below.

---

## 2. A Strict Sub-Griffiths Counterexample in the Projective Plane

**Theorem 1.** Let `n = q = 2` and `d >= 2`. Prescribe **complete** incidence and tangent rows for both forms requiring incidence only at `E_0` (non-incidence at `E_1, E_2`) with exact tangent set `Theta_0 = {1}`. Then the data are regular-realizable, violate the capacity condition in the supercritical range (`2q = 4 > 3`), and have sharp maximum total affine defect
```
2/d  <  3/d = (n + 1)/d
```
over all regular completions and all nonconstant affine directions. In particular, for two regular conics (`d = 2`), the sharp total defect is **`1 < 3/2`**.

**Proof.** Both forms are incident at `E_0` with `Theta_0 = {1} <= {1}`, so the capacity count is `2 > 1 = |{1}|`, while `2q = 4 > 3 = n + 1`. In *any* realization matching this complete row, non-incidence at `E_1, E_2` forces `de_1, de_2 in S`, while `1 in Theta_0` forces `(d-1)e_0 + e_1 in S`. Hence the Newton polytope `P = conv(S)` contains the triangle
```
P_* = conv{ (d-1)e_0 + e_1,  de_1,  de_2 }.
```
The edge between `de_1` and `de_2` contains the lattice point `e_1 + (d-1)e_2`. Together with `(d-1)e_0 + e_1 = e_1 + (d-1)e_0` and `de_1 = e_1 + (d-1)e_1`, this gives the translated simplex containment
```
e_1 + (d - 1)Delta  <=  P_*  <=  P.
```
Since width is translation-invariant and monotone under inclusion, `w_P(u) >= (d-1)s(u)` for every real direction `u`. By (1), each form satisfies `delta <= 1/d`, so the total defect is at most `2/d < 3/d` for every completion and every direction.

Conversely, take `S = P_* cap Z^3`. Its face with `p_0 = d - 1` is the single vertex `(d-1)e_0 + e_1` (so `de_0 not in S` and `Theta_0 = {1}`), while `de_1, de_2 in S`. Its coordinate maxima are `(d-1, d, d)` and minima are `(0, 0, 0)`, satisfying (R2) and (R3). Assign initial heights `c_p = -||p||^2`. Each `p in S` is strictly exposed from above because the tangent affine majorant at `p` has slack `||p - p'||^2 > 0` at every `p' != p`. A sufficiently small generic rational perturbation keeps every point of `S` exposed and refines the upper subdivision into a triangulation. Every maximal projected triangle in the 2D affine lattice `{p_0 + p_1 + p_2 = d}` then contains no other lattice points in its interior or on its edges, so Pick's theorem makes every triangle unimodular. For `u = e_0 = (1, 0, 0)`, `s(u) = 1` and `w_{P_*}(u) = d - 1`, attaining total defect `2/d`. Distinct generic perturbations produce distinct regular divisors. QED.

### Explicit Conic Witness (`n = q = d = 2`) and Complete Enumeration

For `n = d = 2`, there are `|L| = 6` lattice points and `2^6 = 64` subsets. Complete data at `E_0, E_1, E_2` force `110, 020, 002 in S` and exclude `200, 101`, leaving only `011` free. Thus exactly **2** subsets are data-admissible:
1. `{110, 020, 002}`: omits the edge midpoint `011`, so its unique projected triangle has normalized lattice area `2`; no height vector produces a unimodular triangulation.
2. `S_2 = {(1,1,0), (0,2,0), (0,1,1), (0,0,2)}`: the unique regular-realizable support in this fiber. A height vector `(c_{110}, c_{020}, c_{011}, c_{002})` induces a unimodular upper triangulation if and only if `2 c_{011} > c_{020} + c_{002}` (strict inequality; equality yields a non-simplicial quadrilateral). Choosing `(0, 0, h, 0)` for `h = 1, 2` gives upper triangles `123` and `134` (1-based), each of normalized area `1`.

Along `f(t) = [t : 0 : 0]` (`u = (1, 0, 0)`), `H_h(t) = max(t, h)` has a single corner of mass `1` at `t = h` (distinct divisors since `h = 1` bends at `t = 1` while `h = 2` does not). Exactly, for every `r >= 0`,
```
T_f(r) = r / 2,   N_h(r) = (r - h)_+ / 2,   delta_h = 1 / 2,   delta_1 + delta_2 = 1 < 3/2.
```
The comparison arrangement for `(n, d) = (2, 2)` has **6** walls and **12** normalized directed extreme rays (represented below by primitive nonnegative integer triples with minimum entry `0`):

| Total defect `2(1 - w/(2s))` | Normalized width `w/s` | Primitive ray representatives `(u_0, u_1, u_2)` |
|---:|---:|---|
| `1` | `1` | `(0,1,1), (0,2,1), (1,0,0), (2,0,1)` |
| `1/2` | `3/2` | `(0,1,2), (2,1,0)` |
| `0` | `2` | `(0,0,1), (0,1,0), (1,0,1), (1,0,2), (1,1,0), (1,2,0)` |

Appending any number of additional regular rows non-incident at all coordinate points adds polytopes forced to equal `d*Delta` (width `d*s(u)`, affine defect `0`), so arbitrarily large supercritical margin `2q - (n + 1)` still fails to force excess.

### Persistence in Higher Source Dimension (Finite Real-Valued Components)

Let `f = (f_0, ..., f_n)` be a reduced tuple of **finite real-valued** tropical entire functions on `R^s` (`s >= 1`) with diverging characteristic `T_f(r) -> infty` in Cao's framework (Cao, §§2.5, 3). By `e_1 + (d-1)Delta <= P`, every finite vector `v in R^3` satisfies
```
Q(v) >= v_1 + (d - 1) max_{i in K} v_i + min_{p in S} c_p.
```
Evaluating at `f(r*theta)`, taking normalized spherical means over `S^{s-1}`, and subtracting the central value, convexity of `f_1` gives `mean(f_1(r*theta)) >= f_1(0)`, so Jensen's formula yields `N_f(r, V(Q)) >= (d - 1) T_f(r) + O(1)` and hence `delta <= 1/d` independently of `s`. Pulling back the attaining conic curve via the first source coordinate scales both integrals by `mean(|theta_1|) > 0`, showing `2/d` remains sharp for every `s >= 1`. Note that this statement applies to finite real-valued components as in Cao §§2.5–3; if one instead relaxes the model to allow an identically `-infty` coordinate component, then `f = [t : -infty : 0]` collapses both conics on `S_2` to the single term `(0,0,2)` (`N = 0, T = r/2`, total defect `2`), outside Question 5.16.

### Complete Data vs. Single-Vertex Partial Data

The phrase "complete data row" in Theorem 1 is essential in dimension `n = 2`. If one prescribes *only* `E_0 in V(Q)` with `Theta_0 = {1}` while leaving `E_1, E_2` unconstrained, then the 2-point support `S_free = {(1,1,0), (0,0,2)}` satisfies (R1) (the primitive edge `(1, 1, -2)` has normalized relative volume `1`), (R2) (`max = (1, 1, 2) >= 1`), and (R3) (`min = (0, 0, 0)`). Along `u = (0, 2, 1)`, both points have inner product `2`, so `w_{S_free}(u) = 0`; taking two distinct constant intercepts gives total defect `2 > 3/2`.

Even under the weaker single-vertex reading, however, a general positive answer still fails in dimension `n = 1`: for `n = 1, d = q = 2`, prescribing incidence at `E_0` alone excludes `(2,0)` and requires at least two lattice points, forcing `S = {(1,1), (0,2)}` (primitive segment, (R2) holds, (R3) vacuous for `n = 1`). Every nonconstant direction gives defect `1/2` per divisor and total defect `1 = (n + 1)/d`, not strictly greater. As noted in Cao's Lemma 6.2 (v2, p. 26), this one-dimensional boundary-incidence count is already present in Cao's paper and is cited here only to settle the single-vertex reading.

---

## 3. Exact Finite Criterion for Arbitrary Tangent Data

We now give a finite algorithm **in the integers `(n, d)` and the prescribed (complete or partial) tangent sets alone**, including an exact realizability decision. No efficiency bound is claimed.

**Universal direction table `R_{n,d}`.** Working in the quotient `R^{n+1} / R*1` (e.g., gauge `u_0 = 0`), consider all comparison hyperplanes
```
(p - p') . u = 0   (p, p' in L,  p != p').
```
For each `(n - 1)`-tuple of linearly independent comparison hyperplanes, take both orientations of their 1-dimensional intersection line (for `n = 1`, take both orientations of the quotient line). Translate and positively scale each nonzero vector so that `min_i u_i = 0` and `max_i u_i = 1`, and deduplicate. This produces a finite rational set `R_{n,d}`.

**Exact row oracle.** Given a data row `j` and a normalized ray `v in R_{n,d}`, list all distinct ordinates `p . v` for `p in L`. Iterate over pairs `l <= h` from this list in nondecreasing order of `h - l`, testing each slab `{p in L : l <= p . v <= h}` as follows:
1. Enumerate subsets `S` of the slab with `|S| >= 2` satisfying every prescribed pure-power membership/non-membership, every prescribed neighbor membership/non-membership at incident vertices, and conditions (R2) and (R3). Unspecified entries impose no constraint.
2. For each surviving `S`, let `r = dim aff(S)`. For every affine basis `C <= S` (`|C| = r + 1`), let `H_C` be the unique affine interpolant on `aff(S)` of unknown height variables `(c_p)_{p in S}`. Enumerate strict sign patterns for the nonzero rational linear forms `H_C(p) - c_p` (`p in S \ C`). Each pattern is tested by exact rational linear feasibility, replacing every strict inequality `> 0` by `>= 1` (valid by positive homogeneity; empty constraint set vacuous).
3. A feasible pattern certifies the slab if every basis `C` with all tested outer slacks positive has relative normalized lattice volume `1`, computed as the `gcd` of the absolute `r x r` minors of its integer edge matrix (lattice index via Smith normal form). Retain a rational feasible height vector and support.

Let `m_j(v)` be the width `h - l` of the first certified slab (including `0`-width slabs), or `+infty` if none exists. Every certified pattern yields an actual generic rational height vector whose upper faces are precisely the unimodular simplices with all outer slacks positive (a simplex with no outer points is included vacuously). Conversely, if *any* height vector induces a unimodular triangulation of `P = conv(S)`, then every point of `S` is a vertex and every maximal simplex has strictly positive slacks at all outside points of `S` (an extra point on its supporting plane would either enlarge the cell or lie as a non-vertex lattice point inside it). These finitely many strict inequalities persist on an open neighborhood in which a small perturbation avoids the finitely many coplanarity hyperplanes of non-face bases without altering the maximal upper cells. Hence the oracle neither misses degenerate-but-regular lifts nor admits non-unimodular supports.

**Theorem 2 (Sharp affine threshold).** If any row is unrealizable, no regular family matches the data. Otherwise set
```
M = min_{v in R_{n,d}} sum_{j=1}^q m_j(v).
```
The exact maximum total affine defect over all regular completions and all nonconstant affine directions is
```
q - M / d.
```
In particular, strict excess over `(n + 1)/d` is possible **if and only if** `M < d*q - (n + 1)`. A minimizing ray `v` and the retained certified supports and lifts construct attaining regular forms and an attaining rational affine curve.

**Proof.** The comparison arrangement is essential (differences of pure powers include all coordinate comparison walls `u_i = u_k`), so its closed full-dimensional chambers are pointed cones in `R^{n+1}/R*1`. On each closed chamber every subset of `L` has a fixed weak ordering of its ordinates (ties along boundary walls cause no ambiguity), so both `w_P(u)` and `s(u)` are linear. The section `s(u) = 1` of a chamber is a compact polytope (in gauge `u_0 = 0`, all entries lie in `[-1, 1]`) whose vertices are the normalized extreme rays of the chamber, all contained in `R_{n,d}`. Thus for any fixed tuple of regular supports, the sum of widths attains its minimum over `s(u) = 1` at some `v in R_{n,d}`. Since the chambers cover all directions, optimizing globally over families and directions reduces to minimizing over `v in R_{n,d}`. At fixed `v`, distinct rows optimize independently to `m_j(v)`, and tiny independent affine perturbations `c_p -> c_p + a_j . p + b_j` separate duplicate divisors without changing upper subdivisions or widths. Substituting into (1) completes the proof. QED.

### Fixed-Tuple Difference-Body Test and Priority Boundary with Cao Remarks 5.11 / 5.17

For a fixed tuple of Newton polytopes `(P_1, ..., P_q)` and `c = d*q - (n + 1) > 0`, put `B = sum_{j=1}^q (P_j - P_j)`. The support function of `B` is `sum_j w_{P_j}(u)` while that of `Delta - Delta` is `s(u)`. Hence no affine direction yields strict excess for this fixed tuple if and only if
```
c (Delta - Delta)  <=  B,   equivalently   c(e_i - e_k) in B   for all i != k.
```
(When `c <= 0`, the individual bound `delta <= 1` already prevents strict excess.) While Theorem 2 goes beyond this fixed-tuple support-function equivalence by optimizing over unknown supports and coherent lifts, the difference-body criterion clarifies an important **priority boundary** regarding Cao's own cubic example in Remarks 5.11 and 5.17 (v2, pp. 23–24, `n = q = 2, d = 3`):

- In Remark 5.11, Cao specifies two complete rows violating Hall at `E_1` for `U = {0}`: Row 1 is non-incident at `E_2` with `Theta_0 = {1}, Theta_1 = {0}` (forcing `A = {(0,0,3), (1,2,0), (2,1,0)} <= P_1`), and Row 2 is non-incident at `E_0` with `Theta_1 = {0}, Theta_2 = {1}` (forcing `B = {(3,0,0), (1,2,0), (0,1,2)} <= P_2`).
- Cao explicitly checks only one chosen polynomial family and one direction `u = (0, 2, 1)` (giving total defect `1 = (n+1)/d`) and does not prove a universal bound over all completions. Nevertheless, the forced minimal subsets `A, B` already satisfy three exact difference-body decompositions (and their negatives):
  ```
  3(e_0 - e_1) = ((2,1,0) - (1,2,0)) + ((3,0,0) - (1,2,0))  in (A - A) + (B - B),
  3(e_0 - e_2) = ((1,2,0) - (0,0,3)) + ((3,0,0) - (1,2,0))  in (A - A) + (B - B),
  3(e_1 - e_2) = ((2,1,0) - (0,0,3)) + ((1,2,0) - (3,0,0))  in (A - A) + (B - B).
  ```
- Consequently `3(Delta - Delta) <= (P_1 - P_1) + (P_2 - P_2)` for **every** completion `(P_1, P_2)`, locking `w_{P_1}(u) + w_{P_2}(u) >= 3 s(u)` and hence `delta_1 + delta_2 <= 2 - 3/3 = 1 = (n + 1)/d` over all completions and directions. Furthermore, giving Cao's two original supports the height function `-||p||^2` yields `3` and `4` unimodular upper triangles respectively, realizing equality `1` at `u = (0, 2, 1)`.
- Therefore, Cao's published Remark 5.11 data *already implicitly determine a weak negative answer* (sharp maximum equal to the Griffiths bound `1 = 3/3`, never strictly greater), though Cao did not state or prove that completion-wide lock. Theorem 1 strengthens this to a **strict gap** `2/d < 3/d` (`1 < 3/2` for conics) for all `d >= 2`, and Theorem 2 resolves arbitrary prescribed tangent data.

### Optional Extension: Finite-Slope Nonlinear Tropical Sources

Within the finite-slope setting of Cao's §3 (finite support / finite slopes, without extrapolating to arbitrary growth orders), the analogous sharp maximum over nonaffine sources is likewise finitely computable, and in general strictly larger than the affine maximum. For each pair `k, l in K` (including `k = l`), cut the bounded polytope
```
0 <= b_i <= a_i <= 1,   a_k = 1,   b_l = 0
```
by all comparison hyperplanes for `a` and for `b` separately, and collect all vertices `(a, b)` of the resulting cells. For each row and each tabulated pair `(a, b)`, run the same realization oracle over slabs `{p in L : p . a <= h, p . b >= l'}` minimizing `h - l'`. The sharp nonlinear maximum is `q - M'/d`. In dimension `1`, every tabulated pair is realized by the reduced tuple `f_i(t) = max{a_i t, b_i t + (a_i - b_i) t_i}` with distinct `t_i` (no bend if `a_i = b_i`). For higher source dimension `s > 1`, using the spherical-mean asymptotics of Cao's Lemma 3.1 and Theorem 3.10 (v2, TeX lines 962–992), pairing opposite unit vectors `theta` and `-theta` with `a = sigma(theta)` and `b = -sigma(-theta)` (`b <= a`) expresses the integrated counting-to-characteristic slope ratio as a `t`-weighted average (with `t = max a - min b`) of the paired ratios, yielding the same sharp bound `q - M'/d`, attained by pulling back a maximizing 1D map along the first coordinate.

---

## 4. Explicit Certificates for Cao Example 5.15 and Exact Enumeration

All computational certificates below are self-contained and verified in `verify_cao_2612_18009_tropical_griffiths_hall.py`.

For [Cao, Example 5.15, v2, p. 24] (`n = 3, d = 3, u = (0, 1, 2, 1)`), the `10` support exponents (numbered `1..10`) and the good and bad height vectors are:
```
1: (0,0,0,3)   2: (0,0,1,2)   3: (0,1,0,2)   4: (0,2,0,1)   5: (0,3,0,0)
6: (1,0,0,2)   7: (1,0,1,1)   8: (1,0,2,0)   9: (1,1,1,0)  10: (2,0,1,0)

c_good = (-898, -463, -490, -473, -860, -375, -168, -377, -166, -72)
c_bad  = (-8976, -4966, -4994, -4964, -8985, -4000, -1954, -3987, -1974, -983)
```
Coordinate maxima are `(2, 3, 2, 3)`, minima are `(0, 0, 0, 0)`, and the two incident coordinate points are `E_0, E_2` with `Theta_0 = {2}, Theta_2 = {0}`. Dropping the homogeneous 0-th coordinate and evaluating signed `4 x 4` determinants `det(p_1, p_2, p_3, 1)` over all `C(10, 4) = 210` quadruples together with exact Cramer outer slacks yields **15** upper tetrahedra for `c_good`, every one unimodular (`|det| = 1`):
```
(1,2,3,6): -1   (2,3,4,7): +1   (2,3,6,7): -1   (2,4,5,8): +1   (2,4,7,9): -1
(2,4,8,9): +1   (2,7,8,9): -1   (3,4,6,7): -1   (4,5,6,10): -1  (4,5,8,9): +1
(4,5,9,10): +1  (4,6,7,9): -1   (4,6,9,10): -1  (6,7,9,10): -1  (7,8,9,10): -1
```
Under `c_bad`, the upper tetrahedron `(4, 6, 7, 10)` has signed determinant **`-2`** (normalized volume `2`), demonstrating why genericity cannot replace exact unimodularity verification.

Grouping by slope along `u = (0, 1, 2, 1)` gives `H(t) = max(2t - 72, 3t - 166, 4t - 377)`, whose upper envelope bends at `t = 94` and `t = 211` with unit mass each (the non-adjacent intersection `305/2` lies strictly below the envelope). Shifted lifts `c_{s,p} = c_p + s(p . u)` (`s = 0, 1, 2`) preserve the upper triangulation and shift the bends to `(94 - s, 211 - s)`, giving distinct divisors with `T_f(r) = r` and `N_s(r) = ((r - |94 - s|)_+ + (r - |211 - s|)_+)/2`, hence `delta_s = 2/3`. Two shifted copies reproduce Cao's critical equality `4/3 = (n + 1)/d`; taking three copies gives `2 > 4/3` as a direct shift amplification of Cao's witness (not an independent priority claim). Moreover, across all `14` nonconstant binary directions `w in {0, 1}^4`, the width is at least `2` (`spread = 1`), capping three defects at `<= 1`, so intermediate slope levels are necessary.

For `(n, d) = (3, 3)`, the full comparison arrangement has **`61`** walls and **`1,010`** normalized directed extreme rays in `R_{3,3}`, of which **`6`** rays attain the minimum width `1` (maximum 3-divisor defect `2`) on Cao's support. Ordering the `1,010` primitive nonnegative integer ray representatives lexicographically and encoding them as comma-separated coordinates joined by `;` (no trailing `;`) yields SHA-256 digest:
```
4cd65349a1255e744b958c5fc82b7377be2ba5e91823319e4fc18f74a748eb21
```

All results concern the tropical defect problem of Cao (`arXiv:2612.18009v2`) and do not make claims about the classical holomorphic Griffiths conjecture.

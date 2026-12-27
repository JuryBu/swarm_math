# A Global Jacobi Criterion for Periodically Driven Nonlinear Exclusion Chains (`arXiv:2610.10602v1`)

## Abstract

For a path with nonlinear nearest-neighbor exclusion, we characterize when periodic transition rates can never increase the mean terminal current relative to constant rates of the same means. For each fixed path length the criterion is positive semidefiniteness of the equilibrium Jacobi matrix **at every interior state**. It is also equivalent to concavity of the static current in the rates, and to a two-point chord inequality on its unit level surface. The sufficiency proof uses different current-weighted probability measures on different edges: the two edges incident to each interior site share the same marginal at that site, and worst-case Riccati pivots select site-dependent coordinates making the inverse edge factors jointly convex. Necessity has a direct nonlinear proof using periodic retracings of a line segment. A rational exclusion law separates the sharp condition from convexity of the inverse square root of the free-space profile in every dimension.

## 1. Setting and Theorem

Let $I = (0, 1)$, $g \in C^2([0, 1])$, $g(0) = 0$, $g(1) = 1$, and $g' > 0$ in $I$. Write $h = 1 - g$. Fix $n \ge 1$, $x_0 = 1$, $x_{n+1} = 0$, and set
\[
 c_i(x) = x_i h(x_{i+1}), \quad F_i(x) = c_i(x)^{-1}, \quad
 q_i = u_i c_i(x), \quad \dot x_j = q_{j-1} - q_j.
\]
Here $0 \le i \le n$, $1 \le j \le n$. The rates are positive continuous functions of a common period $T$. On an interior periodic solution all edge currents have the same mean $J > 0$; angular brackets denote time average. Denote by $R(\lambda)$ the static current for constant positive rates $\lambda$. At unit current the rate vector corresponding to $e \in I^n$ is exactly $F(e)$. For these dynamics the attracting interior periodic solution exists and is unique (as restated and proved in [1, Theorem 2.6], where an earlier thesis is cited for the nonlinear stability/entrainment foundation); the argument below applies to *every* interior periodic solution and does not use its attraction. In particular, for our constructed solutions no approximation to an attracting cycle is required.

Define the two scalar invariants
\[
 \theta(x) = x g'(x)/h(x) > 0, \qquad
 \chi(x) = 1 + \theta(x) + x g''(x)/(2g'(x)).
\]
Let $K(e)$ be the symmetric tridiagonal matrix with $K_{jj} = \chi(e_j)$ and $K_{j-1,j} = -\sqrt{\theta(e_j)}/2$ for $2 \le j \le n$. This is the normalized Jacobi matrix of [1]. The quantification over *heterogeneous* states is essential.

**Theorem.** The following properties are equivalent.

1. For all positive periodic rates of all periods, $J \le R(\langle u \rangle)$.
2. For all $a, b \in I^n$ and $0 \le s \le 1$,
   \[
       R((1 - s) F(a) + s F(b)) \ge 1. \tag{1}
   \]
3. $R$ is concave on the positive rate orthant.
4. $K(e) \succeq 0$ for every $e \in I^n$.
5. There exist finite constants $t_1, \dots, t_n$ with $t_j > 0$ for $j < n$ and $t_n = 0$, satisfying for every $x \in I$
   \[
   t_1 \le 2\chi(x), \qquad
   t_{j+1} + \theta(x)/t_j \le 2\chi(x) \quad (1 \le j < n). \tag{2}
   \]

It suffices in (1) to test midpoints. If the conditions fail, smooth state retracings with continuous positive rates exhibit positive gain. This is a classification for a fixed **dimension and law**, with *all* mean-rate vectors allowed; no assertion that testing a single matrix settles the global problem at its single fixed mean is needed.

### Elementary Facts about the Static Current

For a trial current $r$, solve backwards by $y_{n+1} = 0$, $y_i = r/(\lambda_i h(y_{i+1}))$, down to $i = 0$. As $r$ grows from zero, all $y_i$ increase strictly and continuously as long as the interior entries stay below one. An interior entry cannot be the first obstruction before $y_0$ reaches one: if it tended to one at a finite positive endpoint, its predecessor would become unbounded, so some entry would already have crossed one. More explicitly, $y_n$ first reaches one at $\lambda_n$; recursively each $y_i$ reaches one strictly before $y_{i+1}$, by divergence as the latter tends to one. The unique root $y_0 = 1$ is $R(\lambda)$ and determines the equilibrium. The recursion gives smoothness up to the regularity of $h$ by the implicit function theorem (the $r$ derivative is positive), and homogeneity of degree one.

For a differential at $(r, e)$ put $d_i = d e_i / e_i$ for $1 \le i \le n$ and suppress the boundary terms. Logarithmic differentiation gives
\[
 d\log \lambda_i = d\log r - d_i + \theta(e_{i+1}) d_{i+1}.
\]
Choose $p_0 > 0$, $p_j = p_{j-1} \theta(e_j)$, $\sum_{i=0}^n p_i = 1$. Telescoping yields
\[
 d\log R = \sum_{i=0}^n p_i \, d\log \lambda_i. \tag{3}
\]
In particular $R$ is strictly increasing in each rate. These are precisely the weights of the nonlinear edge-dissipation identity of [1].

## 2. Necessity, and an Exact Two-State Reduction

First, concavity implies the chord inequality (1), since $R(F(a)) = R(F(b)) = 1$. Conversely, normalize any $\lambda, \kappa$ by their respective currents $r_\lambda, r_\kappa$ to obtain unit-level vectors $F(a), F(b)$. Dividing $(1 - s)\lambda + s\kappa$ by $(1 - s)r_\lambda + s r_\kappa$ produces a convex combination of those unit-level vectors. Thus the chord condition implies concavity by homogeneity.

We next prove that the universal periodic bound implies every chord inequality. Join $a, b$ by $x = a + (b - a)\sigma(t)$, where $\sigma$ is a smooth periodic scalar taking values in $[0, 1]$. Fix $C > 0$ and choose the period large enough that the following currents are positive:
\[
   q_n = C, \qquad q_i = C + \dot\sigma \sum_{j=i+1}^n (b_j - a_j), \qquad
   u_i = q_i F_i(x).
\]
These are actual rates of the prescribed orbit, and its terminal current is exactly $C$. Crucially,
\[
    \langle u_i \rangle = C \langle F_i(a + (b - a)\sigma) \rangle. \tag{4}
\]
The discarded term is the derivative of a primitive in the single scalar $\sigma$, not a heuristic small-frequency error. Take $\sigma$ constant at zero and one on plateaux, with connecting arcs of total relative duration tending to zero and limiting plateau proportions $1 - s, s$. One can use two fixed smooth flat-ended ramps rescaled in time, or first choose the profile on the unit circle and stretch its period. Continuity on the compact segment gives the endpoint mixture in (4). The universal bound, continuity, and homogeneity of $R$ give (1). Conversely any strictly negative chord margin is retained by an actual continuous finite-period control for sufficiently small, nonzero relative ramp duration. A time dilation with the common inverse rescaling of all rates changes the period without changing the sign.

Now assume just the midpoint inequalities. Fix $e$ and any real vector $w$. Let $e_j^\pm = e_j(1 \pm z w_j)$ for small $z$, $w_0 = 0$, and interpret absent right-end terms as zero. Direct reciprocal expansion gives
\[
 \frac{F_i(e^+) + F_i(e^-)}{2F_i(e)}
 = 1 + z^2 \left[ w_i^2 - \theta_j w_i w_j +
 \left( \theta_j^2 + \frac{e_j^2 g''(e_j)}{2h(e_j)} \right) w_j^2 \right] + o(z^2),
 \qquad j = i + 1. \tag{5}
\]
For $i = n$ the square bracket is just $w_n^2$. Apply (3) at $F(e)$ and collect adjacent terms. With $P = \operatorname{diag}(p_1, \dots, p_n)$ the second-order coefficient of the **static midpoint current** is
\[
 Q_e(w) = \sum_{j=1}^n p_j \chi_j w_j^2 - \sum_{j=2}^n p_j w_{j-1} w_j
       = w^T P^{1/2} K(e) P^{1/2} w. \tag{6}
\]
Indeed $p_j = p_{j-1}\theta_j$, so the combined squared coefficient is
$p_j + p_{j-1}(\theta_j^2 + e_j^2 g''_j / (2h_j)) = p_j \chi_j$.
The midpoint inequality forces (6) nonnegative. A negative direction gives an actual bad midpoint for all sufficiently small nonzero $z$. This derivation is independent of a periodic-orbit second variation (cf. the first-order insensitivity of [5] for weakly contractive bilinear systems and the dynamic second-variation analysis in [1, Section 5]) and only uses $C^2$ regularity. Its quadratic form agrees with the one obtained from dynamic edge dissipation in [1, Section 5].

## 3. From All Local Matrices to Convex Edge Factors

The pivots of $2K$ on a given chain are
\[
 d_1 = 2\chi_1, \qquad d_{j+1} = 2\chi_{j+1} - \theta_{j+1}/d_j.
\]
Note that these pivots and their worst-case recursion already appear in Zhou [1, Theorem 6.1 and proof of Theorem 6.2, Eq. (6.6)] (scaled by $r_j = d_j/2$), together with the all-length positive-definiteness curvature barrier of [1, Proposition 6.4], formulated there for compact state intervals and strict positive definiteness across all chain lengths. Here we handle each **fixed** length $n$ on the **open** interval $I = (0, 1)$, allow a singular final pivot $t_n = 0$ under semidefiniteness, and promote the site barriers $t_j$ to exponents in convex coordinates yielding a **global finite-amplitude dynamic** equivalence.

If the full matrix is positive semidefinite, every proper leading block is positive definite: a null vector of a singular leading block, extended by zero, has zero quadratic form and must be killed by the full matrix. The first appended row and the nonzero off-diagonals force every component to vanish backwards. Hence the final pivot may be zero, but no proper pivot can vanish.

Under property 4, for $j < n$ take $t_j$ to be the infimum of the $j$th pivot over all prefixes of length $j$. This infimum is finite from above by evaluation at a fixed prefix. It is bounded strictly away from zero: append one fixed $y \in I$ to any prefix, and extend to length $n$ if necessary. The next pivot is nonnegative, so $2\chi(y) > 0$ and $d_j \ge \theta(y)/(2\chi(y)) > 0$. Now $t_1 = \inf 2\chi$ if $n > 1$. For $j + 1 < n$ take the infimum over prefixes and the independent last coordinate. Monotonicity and continuity in $d_j$, with the positive lower bound just proved, give
\[
 t_{j+1} = \inf_{y \in I} (2\chi(y) - \theta(y)/t_j).
\]
For the final site use $t_n = 0$; the same expression is nonnegative there. This proves (2), without compactifying the state domain or requiring attained infima. For $n = 1$ the condition is just $0 \le 2\chi$. Conversely, induction with (2) gives $d_j \ge t_j > 0$ for $j < n$, $d_n \ge 0$, proving property 4. No inversion of a zero final pivot occurs.

Use the increasing site coordinate
\[
 z_j = k_j(x_j) := \int_{1/2}^{x_j} v^{t_j - 2} \, dv.
\]
It can be logarithmic and need not stay bounded at zero. A periodic interior orbit has compact range in $I^n$. Let $L(y) = g'(y)/h(y) > 0$. For an internal edge put $f = 1/[x h(y)]$, and take its Hessian in the coordinates $z = k_i(x)$ and $v = k_{i+1}(y)$. Divide by $f$ and apply diagonal congruence with $\operatorname{diag}(x k_i'(x), k_{i+1}'(y)/L(y))$. The result is
\[
 \begin{pmatrix}
 t_i & -1 \\
 -1 & (2\chi(y) - t_{i+1})/\theta(y)
 \end{pmatrix}. \tag{7}
\]
For clarity, the normalized second derivative in an increasing coordinate $k$ is obtained from $f_{xx}/f - (k''/k')f_x/f$, divided by $(k')^2$. Here $2 + x k''/k' = t_i$; for $B = 1/h$, $B''/B' = 2L + g''/g'$. The mixed term follows from $f_x/f = -1/x$, $f_y/f = L$. Equation (2) makes (7) positive semidefinite. On the entrance edge the relevant entry is $(2\chi - t_1)/\theta \ge 0$ and on the exit edge it is $t_n \ge 0$. Thus *each* $F_i$, expressed in these coordinates, is convex on its interval or product of intervals.

## 4. From Convexity to a Finite-Amplitude Estimate

The weighted energy behind the edge identity in [1] uses sitewise tests of $\dot x_j = q_{j-1} - q_j$. Instead of fixing a quadratic test at one reference equilibrium, retain all one-site tests. With $d\mu_i = q_i(t)\,dt/(TJ)$ the key observation is
\[
  \int \psi(x_j)\,d\mu_{j-1} = \int \psi(x_j)\,d\mu_j \tag{8}
\]
for all continuous $\psi$ on the orbit range: the difference is the integral of an exact derivative divided by $TJ$. Thus the neighbors need not share their time measures or joint distributions; only the marginal of the **shared site $x_j$** agrees between the two incident edges $j - 1$ and $j$.

Define $b_j$ by $k_j(b_j) = \int k_j(x_j)\,d\mu_j$. This is well-defined inside $I$, and (8) gives the same value from the incoming edge. Jensen on each edge separately now gives
\[
    \frac{\langle u_i \rangle}{J} = \int F_i(x)\,d\mu_i \ \ge \ F_i(b).
\]
The right side is one *consistent* vector of unit-current rates, not a collection of independent edge optima. By monotonicity, $R(\langle u \rangle) \ge J R(F(b)) = J$. This proves property 1. Together with Sections 2 and 3 it closes the equivalence, including the semidefinite case. In particular it rules out a finite-amplitude gain when all heterogeneous equilibrium Jacobi matrices are positive definite; no waveform or timescale restriction enters this implication.

An exact nonnegative remainder is also available. Write $\Delta_i = \int F_i\,d\mu_i - F_i(b)$, with the functions understood in the convex coordinates. This is the mean Bregman remainder at the shared-coordinate mean, since the linear Taylor term integrates to zero. Writing $\ell(s) = F(b) + s\Delta$, the fundamental theorem of calculus and (3) give
\[
 R(\langle u \rangle) - J
 = J \sum_{i=0}^n \Delta_i \int_0^1
       \frac{R(\ell(s)) p_i(\ell(s))}{\ell_i(s)} \, ds. \tag{9}
\]
Here the weights in the integrand are formed at the equilibrium of $\ell(s)$. They are positive, so equality holds precisely when every edge Jensen remainder vanishes. This is not an assertion of strict convexity of the transformed exit factor, which can in fact be affine. Formula (9) provides a nonlinear alternative to the original reference-equilibrium quadratic energy without interpreting a negative individual original edge remainder as gain. For comparison, Massas and Margaliot [7, Theorem 2] also decompose entrainment gain via locally weighted Jensen gaps and Bregman divergences, but for feedforward cascades of stable filters with static nonlinearities rather than bidirectional site-occupancy exclusion chains; their measures and weights are distinct from the current-weighted measures in (8)-(9).

## 5. Consequences and Checks

In one dimension $\Phi = x/h$ satisfies $\Phi'' = 2g'\chi/h^2$, so the result reduces to the scalar criterion from [1, Theorem 4.1]. In two dimensions the test is exactly
\[
 \chi(x) \ge 0, \quad 4\chi(x)\chi(y) \ge \theta(y) \qquad (x, y \in I).
\]
By $\theta > 0$ these inequalities force strictly positive individual diagonals. If $W = h^{-1/2}$ is convex, then
$\chi - 1 - \theta/4 = x(3(g')^2 + 2hg'')/(4hg') \ge 0$ (matching the curvature barrier identity in [1, Proposition 6.4]).
Choosing $t_j = 2$ for $j < n$ and $t_n = 0$ recovers global no-gain in all dimensions ([1, Theorem 3.5]).

**Strict containment.** For $c > 3$ put $g(x) = (1 + c)x/(1 + cx)$. Then
\[
 \theta = \frac{(1 + c)x}{(1 + cx)(1 - x)}, \qquad \chi = \frac{1}{1 - x}, \qquad
 2\chi - 1 - \theta = \frac{1 + cx^2}{(1 + cx)(1 - x)} > 0.
\]
Thus the constant choice $t_j = 1$ for $j < n$ and $t_n = 0$ works for every length, and all actual pivots are strictly positive, including the last. Yet
\[
 3(g')^2 + 2hg'' = \frac{(1 + c)(3 - c + 4cx)}{(1 + cx)^4}
\]
is negative on $0 < x < (c - 3)/(4c)$. For $c = 5$ the interval is $(0, 1/10)$. Failure of the stronger edgewise curvature certificate of [1] is therefore not indicative of a finite-amplitude gap.

**A certified finite chord in the gain regime.** As a check on orientation and strictness, take the cubic law $g = 3x^3 - 9x^2/2 + 5x/2$, $n = 3$, and homogeneous equilibrium $e_j = 1/3$ from [1, Example 6.7] (where Zhou exhibits the negative normalized eigendirection proportional to $(1, \sqrt{2}, 1)$). Here $\theta = \chi = 3/10$; for exact rational arithmetic we choose a distinct rational negative test direction $w = (1, 2, 4)$, which satisfies $Q_e(w) = -342/7085 < 0$. Using $e_j^\pm = e_j(1 \pm w_j/16)$ gives the exact unit-rate midpoint
\[
 L = (7634944/4245109, \quad 3956736/733975, \quad 20992/3913, \quad 16/5).
\]
One can verify $9999/10000 < R(L) < 19999/20000$ by the backward recursion of Section 1: its terminal test $y_0$ is less than one at the lower endpoint and greater than one at the upper. For an explicit finite-period instance of (4) set $C = 1$, $T = 10^7$, take two equal plateaux with two five-time-unit connections, and use the globally $C^1$ piecewise-cubic profile $3s^2 - 2s^3$ on $0 \le s \le 1$ on each connection, reflected on the return (giving continuous positive rates, which is all that is required; smooth flat-ended ramps can be substituted if $C^\infty$ profiles are desired). Its derivative in physical time is at most $3/10$ in magnitude; $\sum_j |e_j^+ - e_j^-| = 7/24$, so every $q_i \ge 73/80$. All site states lie in $[1/4, 5/12]$ and $g(1/2) = 1/2$. Thus $F_i \le 8$ and $L_i > 1$; with $\eta = 10^{-6}$ the total relative connection time, the actual mean rates are componentwise at most $(1 + 8\eta)L$. Homogeneity and monotonicity give
\[
 J - R(\langle u \rangle) > 1 - (1 + 8\eta)(19999/20000) = 105001/2500000000 > 1/25000.
\]
This example verifies a finite margin when the global Jacobi hypothesis **fails**; it is not a counterexample to sufficiency. The cubic law, equilibrium, and dimension-three negative-mode phenomenon originate in [1, Example 6.7], whereas the rational direction $(1, 2, 4)$, chord midpoint, and explicit finite-period margin serve here as a self-contained rational illustration.

### A Long-Time Consequence with Explicit Hypotheses

Under the equivalent conditions above, suppose a not necessarily periodic solution remains in a compact subset of $I^n$ after a finite transient, the rates are bounded and uniformly positive, and the rate means converge to $\lambda$ on $[0, S]$ as $S \to \infty$. Then the limsup of the mean terminal current is at most $R(\lambda)$. Indeed take a sequence attaining the limsup. All edge currents have the same limiting mean $J$ by the integrated balance, and $J > 0$ by persistence. Discard the fixed transient. The weighted state distributions with densities $q_i / \int q_i$ have a jointly convergent subsequence in the space of probabilities on the compact state range. On that range the primitive of every continuous one-site test is bounded. The error in (8) therefore tends to zero by integrated balance and the common limiting normalization. Also $\int F_i\,d\mu_i = \lambda_i / J$ in the limit, by continuity and the assumed means. The Jensen proof now applies unchanged. This statement is an upper bound, not a proof of recurrent entrainment, existence of a current mean, or optimal forcing for nonperiodic controls.

## 6. Scope and Prior Results

For the classical law $g(x) = x$, periodic entrainment was established by Margaliot, Sontag, and Tuller [2]; Poker, Zarai, Margaliot, and Tuller [3] studied concavity of the static current map. Ofir et al. [4] treated periodic gain under structural restrictions, Katz et al. [5] established vanishing first-order variation for weakly contractive bilinear systems under zero-mean perturbations, and Massas and Margaliot [6] obtained the unrestricted classical no-gain theorem and its equality characterization (see also [7] for Jensen-gap/Bregman decompositions in feedforward nonlinear cascades). Zhou [1] derived the nonlinear edge identity, the $W$-convexity sufficient condition (Theorem 3.5), the exact scalar criterion (Theorem 4.1), the local Jacobi test with realizability (Theorems 5.3-5.4), and the Riccati pivot recursion and compact-interval all-length barrier (Theorems 6.1-6.2, Eq. (6.6), Proposition 6.4). Our contribution is to close the arbitrary-amplitude equivalence for each fixed length $n$ and open interval $I$ (including singular final pivot $t_n = 0$) by lifting the full heterogeneous family of local Jacobi inequalities to convex reciprocal edge factors with compatible current-weighted one-site marginals, paired with the direct line-segment retracing converse. Static concavity is sufficient here through that path-specific structure, not by a general assertion that the state equals its instantaneous equilibrium.

No optimization under exogenous rate-amplitude or energy bounds, general recurrent entrainment or optimization theorem, finite-pool network result, or equality classification for all borderline laws is claimed.

## Independent Verification

Two completely independent, zero-float Python 3.9+ standard-library verification suites accompany this entry (both verified byte-identically under `-B -S` and `-B -S -O`, with 0 stderr and 63/63 total isolated physical source-file subprocess mutations killed across both suites):

1. `verify_zhou_2610_10602_nonlinear_rfm_goe.py` (31/31 physical mutations killed in both modes): checks exact bivariate polynomial identities in $\mathbb{Q}[c, x]$ for the rational family $g(x) = (1+c)x/(1+cx)$, 128 normalized Hessians, 324 leading principal minors, 81 exact second-order chord jets, and the certified 3D cubic finite-period positive-GOE margin.
2. `verify_zhou_2610_10602_referee.py` (32/32 physical mutations killed via `--mutations`): independent adversarial referee verifier implementing sparse bivariate polynomial arithmetic, 864 pulled-back Hessians (including boundary $t_n = 0$ and unattained infimum stress tests), 40 midpoint jets computed via implicit backward shooting without using the claimed gradient, 18 exact polynomial pullback cancellations with unequal leg durations, and exact rational verification of $Q = -342/7085$ and $\mathrm{GOE} > 105001/2500000000 > 1/25000$.

```bash
python -B -S verify_zhou_2610_10602_nonlinear_rfm_goe.py
python -B -S -O verify_zhou_2610_10602_nonlinear_rfm_goe.py
python -B -S verify_zhou_2610_10602_referee.py --mutations
python -B -S -O verify_zhou_2610_10602_referee.py --mutations
```

## References

1. Hui Zhou, *Gain of Entrainment in Ribosome Flow Models with Nonlinear Steric Hindrance: Global Rigidity and Dimension-Induced Gain*, arXiv:2610.10602v1 [math.DS], 7 October 2026. https://arxiv.org/abs/2610.10602v1
2. Michael Margaliot, Eduardo D. Sontag, and Tamir Tuller, *Entrainment to periodic initiation and transition rates in a computational model for gene translation*, PLoS ONE **9** (2014), no. 5, e96039. https://doi.org/10.1371/journal.pone.0096039
3. Gilad Poker, Yoram Zarai, Michael Margaliot, and Tamir Tuller, *Maximizing protein translation rate in the non-homogeneous ribosome flow model: a convex optimization approach*, Journal of the Royal Society Interface **11** (2014), no. 100, 20140713. https://doi.org/10.1098/rsif.2014.0713
4. Ron Ofir, Thomas Kriecherbauer, Lars Grune, and Michael Margaliot, *On the gain of entrainment in the n-dimensional ribosome flow model*, Journal of the Royal Society Interface **20** (2023), no. 201, 20220763. https://doi.org/10.1098/rsif.2022.0763
5. Rami Katz, Thomas Kriecherbauer, Lars Grune, and Michael Margaliot, *Gain of entrainment in weakly contractive bilinear systems*, arXiv:2307.03568, 2023/2024. https://arxiv.org/abs/2307.03568
6. Roie Massas and Michael Margaliot, *On the Cost of Entrainment in Protein Translation*, arXiv:2607.25435, 2026. https://arxiv.org/abs/2607.25435
7. Roie Massas and Michael Margaliot, *Entrainment in cascades of stable filters with static nonlinearities*, arXiv:2608.15214, 2026. https://arxiv.org/abs/2608.15214

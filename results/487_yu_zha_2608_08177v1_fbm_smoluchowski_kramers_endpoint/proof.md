# The endpoint mass rate for fractional Smoluchowski--Kramers approximation

## Abstract

In one dimension with fractional Brownian noise of index 1/2 < H < 1, the
position marginal of a small-mass kinetic equation converges in total
variation at rate O(m^(2H-1)), uniformly away from the initial time. A smooth
elliptic example gives a matching bounded-test lower bound. For constant
noise the sharp uniform rate in the same class is O(m), extending the
finite-horizon additive results of Son [3] to arbitrary admissible nonlinear
drifts on the half-line; the linear stationary variance check uses a special
case of Tsai's CARFIMA formula [4]. A recent Gaussian direction suffices: no
negative kinetic covariance moment or second kinetic Malliavin derivative
estimate is required.

## Statement and notation

Use Young integration and fixed deterministic initial values x0, y0. Write
X_m' = Y, m dY = (b(X_m) - Y) dt + sigma(X_m) dB, and dX = b(X) dt +
sigma(X) dB with the same initial position. Assume the hypotheses of Yu and
Zha [1, Theorem 2.6]: sigma in C_b^4 takes values in [l, u] with l > 0; b in
C^3 grows at most linearly, with its first three derivatives bounded. Put
F' = 1/sigma, F(0) = 0, G = F^{-1}, a = (b/sigma) o G, c = sigma' o G. Then
-L <= a' <= -lambda < 0 and a'', a''', c, c', c'' are bounded. Let
Z_m = F(X_m), U = Y/sigma(X_m), Z = F(X), E = Z_m - Z, d = 2H - 1. Total
variation (supremum over Borel events) is invariant under F.

**Theorem (Sharp uniform-in-time total variation rates).** Fix H in (1/2, 1),
fixed deterministic initial values (x0, y0), and t0 > 0. Under the hypotheses
of [1, Theorem 2.6], there exist m0 > 0 and C_{t0} > 0 (depending on H, t0,
(x0, y0), and the coefficient bounds, not uniform as H -> 1/2 or t0 -> 0)
such that for all 0 < m <= m0:
1. sup_{t >= t0} d_TV(Law(X_m(t)), Law(X(t))) <= C_{t0} m^(2H-1).
2. Within the same admissible coefficient class there exists a smooth
   uniformly elliptic nonconstant sigma (and drift b) such that for all
   sufficiently small m, sup_{t >= t0} d_TV(Law(X_m(t)), Law(X(t))) >=
   m^(2H-1) / (576 * 65^2).
3. If sigma' == 0 (constant noise), then sup_{t >= t0} d_TV(Law(X_m(t)),
   Law(X(t))) <= C_{t0} m, and this linear rate is sharp for the linear
   dissipative drift a(z) = -kappa z.

This theorem settles Yu and Zha [1, Conjecture 2.9] for fixed deterministic
initial data; we do not assert extensions to anticipating random initial data
or to independent stationary initializations. All moment bounds below hold
for each finite p >= 2 at each deterministic time with constants independent
of time and small mass. They do not bound the supremum over the whole noise
path. Set K(s) = exp(-s/m) for s >= 0 and zero otherwise, and
Af(t) = int_0^t K(t-s) f(s) ds / m. Young's chain and product rules, with no
quadratic variation term, give

    Z_m' = U,  m dU = (a(Z_m) - U - m c(Z_m) U^2) dt + dB,
    dZ = a(Z) dt + dB.                                                (1)

## A coarse bound with no bootstrap at increasing moment orders

Fix 1/2 < g < H. We first prove
sup_t ||X_m||_p + sup_j ||[X_m]_(g;[j,j+1])||_p +
m^(1-g) sup_t ||Y||_p <= C_p. Brackets denote a Holder seminorm.
Let z* be the unique zero of a and x* = G(z*). Along any trajectory, for
x = X_m != x* with z = F(x), b(x) = -k(x)(x - x*) where the double-secant
quotient is

    k(x) = -sigma(x) [(a(z) - a(z*)) / (z - z*)] [(z - z*) / (G(z) - G(z*))].

Since -L <= a' <= -lambda < 0 and l <= G' = sigma o G <= u, this gives
k0 = l lambda / u <= k(x) <= k1 = u L / l everywhere, including at x = x* by
continuity (where k(x*) = -a'(z*)), without assuming b' <= -lambda. Freeze
k(t) = k(X_m(t)) in the following deterministic linear input estimate; no
derivative of k is taken. Write x = X_m - x*, y = Y, N = int sigma(X_m) dB.
Then x' = y, m dy = (-kx - y) dt + dN.

For the homogeneous system w = x + my, e = my satisfy w' = -kw + ke,
e' = -kw + (k - 1/m) e. With b* = k0 / (2 k1), the upper right derivative of
|w| + b* |e| is at most (-k0 + b* k1) |w| + [k1 + b* (k1 - 1/m)] |e|. For
small m (in particular 1/m >= k1 + k1/b* + k0/2) this gives uniform
exponential decay C exp(-c t) in |x| + m|y|. Variation of constants in y then
gives decay in |x| + m^(1-g) |y| as well: the free term is exp(-s/m) y(0),
and the other term is bounded by C exp(-c s) (|x(0)| + m|y(0)|), decreasing c
if needed. On a unit interval the homogeneous position seminorm is bounded by
the incoming scaled norm: integrate the free velocity using
m(1 - exp(-h/m)) <= m^(1-g) h^g and treat the drift velocity by its supremum.

On one block with zero incoming data let M = [N]_g. The free filtered
velocity has sup norm C M m^(g-1) by exponential integration by parts. Its
time integral is the convolution of the increments N_s - N_left, extended by
zero to the past, with K/m; its g-seminorm is at most M. Adding the drift
gives a Volterra equation for x with bounded kernel 1 - K multiplying -kx.
Ordinary Gronwall gives sup |x| <= C M on that block. The drift contribution
to velocity is then bounded by C M, proving the same C M bound for the
position seminorm and the outgoing scaled norm. Superpose blocks for the
frozen linear equation. With I_j = [j, j+1] and
S_j = sup_(I_j) (|x| + m^(1-g) |y|) + [x]_(g; I_j), the preceding estimates
give

    S_j <= C exp(-c j) (|x(0)| + |y(0)|)
           + C sum_(i <= j) exp(-c (j - i)) [N]_(g; I_i).

This is deterministic even for path-dependent k. Boundedness and Lipschitz
continuity give [sigma(X_m)]_(theta g) <= C [X_m]_g^theta for any
(1 - g)/g < theta < 1. Young's increment bound for the integral gives on I_i
[N]_g <= C [B]_g (1 + S_i^theta) <= eps S_i + C_eps (1 + [B]_g^(1/(1-theta)))
with a deterministic eps independent of the sample path. Choose eps small
enough that the nonnegative geometric convolution kernel Q_n = C eps exp(-c n)
multiplying S satisfies sum_{n >= 0} Q_n = C eps / (1 - exp(-c)) < 1/2. Its
Neumann convolution series has finite L^1 mass at most 2; the inequality can
be inverted on each finite prefix pathwise (the remainder Q^{*r} * S vanishes
as r -> infinity since max_{i <= j} S_i is finite). Minkowski and the
stationary unit-increment moments prove the coarse bound. The limit position
has uniform moments too: subtract the local noise increment on a unit block
and use scalar dissipative comparison at its endpoint to iterate a
contraction exp(-lambda) plus C (1 + sup |B_s - B_j|). Its local g-seminorm
has bounded moments by the integral equation. No auxiliary kinetic derivative
moment hypothesis has been used.

## Gaussian improvement and compensation

Put I_t = int_0^t K(t-s) dB_s / m. From the canonical covariance inner product
with density H(2H - 1) |s - r|^(2H - 2), the variance of m^(1-H) I_t is

    H(2H - 1) int_[0, t/m]^2 exp(-u - v) |u - v|^(2H - 2) du dv <= C_H
    = H Gamma(2H) = Gamma(2H + 1) / 2.

In the full quadrant split into two triangles and put u = v + w. The factor
2 int exp(-2v) dv equals one. The same variance is the squared canonical
Hilbert norm of the deterministic scaled noise integrand. At t >= m its
lower bound is exp(-2) by restriction to the unit square. At fixed positive t
the variance tends to C_H. Thus the Gaussian moment bounds have no loss: in
particular ||m I||_p = O(m^H), with the very same order for its Hilbert
gradient, and its Hessian vanishes. Exactly,

    U = exp(-t/m) u0 + I + A a(Z_m) - m A(c(Z_m) U^2).

The last two terms are O(1) + O(m^(2g - 1)) by the coarse bound just proved.
Thus U - I = O(1), U = O(m^(H - 1)); substituting sharpens the last term to
O(m^d). Let W = E + m U and q = -int_0^1 a'(Z + v E) dv in [lambda, L]. Then

    W' = -q W + m q U - m c(Z_m) U^2,   W(0) = m u0.                   (2)

The resolvent integrates to at most 1/lambda. The transport costs O(m^H) and
the quadratic force O(m^d), giving sup_t ||E||_p <= C m^d.

## Total variation using a recent direction

Realize B via the moving average of two-sided white noise [2] with kernel
C [(s - r)_+^(H - 1/2) - (-r)_+^(H - 1/2)]. For each t >= t0 take the unit
white-noise direction h = 1_[l_t, t] / sqrt(delta), l_t = t - delta,
delta = min(1, t0/2). Write a dot for D_h and xi for the standard normal
coordinate W_noise(h). Translation by h adds to B a deterministic path eta,
zero through l_t, with velocity f_s = C delta^(-1/2) (s - l_t)^(H - 1/2) on
the last window. In particular f is uniformly bounded and
int exp(-L(t - s)) f_s ds >= b0 > 0 there. Thus v = dot Z_t >= b0 and
v, dot v are deterministically bounded by the first and second variational
equations of the additive limit. In the full canonical norm one also has
||D Z_t||^2 >= exp(-2 L delta) delta^(2H), since
D_r Z_t = 1_(r <= t) exp(int_r^t a'(Z) ds) > 0.

Put P_s = dot Z_m(s), V_s = dot U_s; both vanish through l_t. Here P' = V and
m V' = (a' - m c' U^2) P - (1 + 2 m c U) V + f. The fast integrating factor
from r to s is exactly K(s - r) {sigma(X_m(r)) / sigma(X_m(s))}^2 because
(log sigma(X_m))' = c U. It is bounded by a deterministic multiple of K. Let
A* = m int_(l_t)^t U^2 ds and chi = psi(A*) where smooth 0 <= psi <= 1 equals
one on [0, 1] and zero on [2, infinity). Markov gives
Pr(A* > 1) <= C_n m^(n d) for every integer n >= 1. Integrating the formula
for V once using int K <= m, deterministic Gronwall gives
sup |P| <= C exp(C delta + C A*) on the window. On A* <= 2 this is bounded.
On that event the fast formula gives
|V_s| <= C [1 + int_(l_t)^s K(s - r) U_r^2 dr]. Thus
||1_(A* <= 2) V_s||_p <= C(1 + m^d) and
||dot chi||_p <= C m int ||U_s||_(2p) ||1_(A* <= 2) V_s||_(2p) ds = O(m^H).
No large derivative is discarded merely because an event is rare.

For T = P - dot Z + m V the compensated directional error equation reads

    T' = a'(Z_m) T - m a'(Z_m) V + [a'(Z_m) - a'(Z)] dot Z
         - m c'(Z_m) P U^2 - 2 m c(Z_m) U V.

At l_t its initial value is zero. Multiply its integral estimate at all
integration times by the single terminal event indicator 1_(A* <= 2). The
four forcing terms are respectively O(m), O(m^d), O(m^d), O(m^H) in every
L^p; the drift propagator is at most one. Subtract m V to get
1_(A* <= 2) (P_t - v) = O(m^d). The terminal-window direction sees a bounded
forcing, rather than a point impulse; this is why no global kinetic Sobolev
error estimate is necessary.

For a smooth test 0 <= phi <= 1, let Phi' = phi. If S is the reference
variable, v = dot S >= b0 and T1 the comparison, one-dimensional Gaussian
integration by parts gives, by differentiating the difference of primitives,

    E[chi (phi(S) - phi(T1))]
     = E[(Phi(S) - Phi(T1)) {xi chi / v - D_h(chi / v)}]
       + E[chi phi(T1) (dot T1 - v) / v].                              (3)

Condition on the independent orthogonal Gaussian coordinates and integrate in
the remaining normal coordinate. Young solutions vary differentiably under
these shifts: in (1) subtract the shifted noise divided by m from the
velocity, then differentiate ordinary integral equations on bounded
trajectory ranges. Global existence on each finite interval follows in
original coordinates from the Young equation with Lipschitz coefficients of
linear growth (or the coarse path estimate above, under shifted noise). First
insert compact cutoffs in the normal coordinate and remove them using the
indicated moment bounds and the Lipschitz primitive. No global derivative
integrability of the unlocalized kinetic law is required. Smooth compact
tests suffice by regularity of the two Borel measures. Use S = Z_t,
T1 = Z_m(t), (2), the localized derivative estimate, and pay Pr(A* > 1)
outside the cutoff. This proves the first total variation bound.

**Optional full first derivative estimate.** The preceding proof stands
without any kinetic derivative bound from [1]. If one additionally invokes
the subcritical first Sobolev approximation of [1, Theorem 2.5], its
immediate consequence is sup ||D Z_m||_(L^p(Hilbert)) < infinity: use the
deterministic exponential envelope for D Z. This yields the full first
Sobolev endpoint. First, in the absorbed fast propagator equation for D_r U_t
(where 2 c U is absorbed into the integrating factor), the free term is
1_(r <= t) K(t - r) / m times the same squared ratio of sigmas; its Hilbert
norm is bounded by C m^(H - 1) because the canonical double-integral kernel
is positive and the ratio is bounded. The remaining forcing terms are bounded
in L^p(Hilbert) by a constant times the integral of
K(t - s) (1/m + ||U_s||_(4p)^2) ||D Z_m(s)||_(2p; Hilbert), hence by O(1),
yielding ||D U||_(L^p(Hilbert)) = O(m^(H - 1)). Separately, in the unabsorbed
variation-of-constants formula for U - I (where the 2 c U term is kept on
the right-hand side rather than inside the propagator), the diagonal impulse
D I cancels identically:

    D(U - I) = A(a'(Z_m) D Z_m)
               - m A(c'(Z_m) D Z_m U^2 + 2 c(Z_m) U D U).

The remaining drift convolution has size O(1), including O(m^d) from the
terms involving (D Z_m) U^2 and U D U. For the full derivative of the
compensated error in (2), use the same four-term equation as for T above, now
with the canonical gradients. The four terms cost O(m^H), O(m^d), O(m^d),
O(m^d), using ||D I|| = O(m^(H - 1)), not its pointwise height 1/m. The
additive diagonal impulses in the compensated equation cancel. This proves
O(m^d) in the first Sobolev norm relative to that cited input. No claim of a
global second kinetic Sobolev error is necessary for, or used in, the theorem.

## A bounded-test obstruction without any independence ansatz

Compare the heuristic fast-OU scaling mechanism in [1, Section 7.2]; the
argument below avoids any factorization of slow coefficients and fast
squares. Define S(z) = exp(arctan z), G(z) = int_0^z S(w) dw,
sigma(G(z)) = S(z), and b(G(z)) = -z S(z). Thus a(z) = -z and
c(z) = 1 / (1 + z^2). The map G is bi-Lipschitz since
exp(-pi/2) <= S <= exp(pi/2). Differentiation in x is S^{-1} d/dz. In
particular sigma'(G) = c, b'(G) = -1 - z c, and boundedness of the required
higher derivatives follows by further differentiating these rational
functions and S^{-1} (its logarithmic derivative is -c). The drift grows at
most linearly. Take x0 = y0 = 0. Let T = max(t0, 1) and g0(z) = arctan z. By
(2), Taylor with bounded second derivative, and the moment bounds, with
B_s* = m^(1-H) I_s,

    m^(-d) E[g0(Z_T) - g0(Z_m(T))]
       = int_0^T exp(-(T - s)) E[g0'(Z_T) c(Z_s) (B_s*)^2] ds + o(1).   (4)

Indeed the terminal velocity and linear forcing terms, after normalization,
are O(m^(1 - H)); replacing U by I in the square costs O(m^(1 - H)), since
U - I = O(1). Replacing c(Z_m) by c(Z) costs O(m^d) by Holder and the fourth
Gaussian moment. The normalized Taylor error is O(m^d). There is no
factorization of a random slow coefficient and a random fast square.

Here Var(Z_s) <= C_H <= 1 by log convexity of Gamma between 2 and 3. On the
event |Z_s|, |Z_T| <= 8 the two positive multipliers in (4) are >= 1/65 each.
The complement has probability <= 2/64; Cauchy--Schwarz and the exact
Gaussian fourth moment show that it carries at most sqrt(6)/8 < 1/2 of
E[(B_s*)^2]. For s in [T - 1/2, T] and m <= 1/2 this second moment is at
least exp(-2) > 1/9. The integrand is everywhere nonnegative; the weight on
that interval is > 1/2. The liminf in (4) is at least 1 / (72 * 65^2). For
small mass the TV lower bound is at least m^d / (576 * 65^2), since the
oscillation of arctan is pi < 4. This is an example of generic optimality,
not a lower bound for every choice of coefficients.

## Constant noise: a weak order missed by the coupling norm

In the finite-horizon additive setting, Son [3] established total variation
bounds of order C_T t^(-H) m^H. We show that for arbitrary admissible
nonlinear dissipative drifts on the half-line t >= t0, the uniform total
variation rate is in fact O(m), strictly sharper than the strong-coupling
boundary layer O(m^H).

In Lamperti coordinates set c = 0 and J_t = m I_t, so m U = J + m B0, where
B0_s = exp(-s/m) u0 + A a(Z_m)(s) has uniformly bounded moments. The exact
compensation with q as in (2) reads

    R_t = E_t + J_t = m [u0 L(0, t) + int_0^t L(s, t) q_s dZ_m(s) - B0_t],
    L(s, t) = exp(-int_s^t q_r dr).                                    (5)

Unlike a bound by absolute velocity, the Young integral here is bounded in
L^p uniformly on the half-line. On a block [a, b] of length <= 1 the sup norm
and g-seminorm of L q are bounded by C exp(-lambda (t - b)) (1 + [Z]_g +
[Z_m]_g); L as a function of s has derivative q_s L. The two positions have
uniform unit-block sup and seminorm moments from the coarse estimate and the
bi-Lipschitz transform. Sum the Young estimates on the integer blocks and the
last partial block.

Moreover dot R_t = O(m) for the terminal h used in (3). Here P, V = 0 before
l_t; on the window the fast formula (now c = 0) gives uniform deterministic
bounds on P, V by Gronwall and bounded f. Both P and dot Z have bounded
Lipschitz norms (the latter satisfies (dot Z)' = a'(Z) dot Z + f).
Consequently dot q = D_h q vanishes identically for s < l_t, is uniformly
bounded on [l_t, t], and has g-seminorm on each block bounded by
C(1 + [Z]_g + [Z_m]_g) by the averaged definition of q and bounded a'', a'''.
Differentiating L gives D_h L(s, t) = -L(s, t) int_{max(s, l_t)}^t dot q_r dr:
although dot q is supported on [l_t, t], D_h L(s, t) is generally nonzero for
s < l_t (with the integral supported on [l_t, t] of length <= delta), so
earlier blocks still carry the exponential envelope exp(-lambda(t - b)) and
are summable across all blocks. Differentiate (5) under the integral: the
terms are the Young integral of D_h(L q) against Z_m and that of L q against
P, with dot B0 = A(a'(Z_m) P) bounded. On finite horizons differentiation can
also be done in the ordinary integral with Z_m' = U, P' = V. This proves the
claim.

Compare Z_m(t) first with S = Z_t - J_t using (3) and chi = 1. We have
dot J_t = int K(t - s) f_s ds = O(m), ddot J_t = 0. Hence dot S >= b0/2 for
small m and ddot S is bounded. Equation (5) controls both the value and
single directional error by O(m). This gives TV O(m) for this comparison.

It remains to delete the correlated Gaussian J_t at weak, not strong, order.
Interpolate S_theta = Z_t - theta J_t, 0 <= theta <= 1, and denote by k the
isonormal vector representing J_t (canonical integrand K(t - s) on [0, t], or
its isometric white-noise image). For smooth compact phi, Gaussian
integration by parts in k gives

    E[J_t phi'(S_theta)] = E[phi''(S_theta) A_theta],
    A_theta = D_k Z_t - theta ||k||^2.                                 (6)

Uniformly for u <= t, |D_k Z_u| <= C m. Indeed it is the canonical inner
product of 1_(r <= u) exp(int_r^u a'(Z) dv) with k. For any s the integral
int_0^u exp(-lambda (u - r)) |s - r|^(2H - 2) dr is bounded uniformly: split
|s - r| <= 1 from its complement. Now integrate K(t - s) ds <= m. Also
||k||^2 <= C_H m^(2H). The first two h-derivatives of A_theta are O(m)
deterministically: differentiation of the displayed inner product preserves
its integrable envelope up to a constant, since dot Z and ddot Z are
uniformly bounded and supported on the recent window; the derivatives of
int_r^u a'(Z) involve only a'', a''' over length <= delta. Similarly S_theta
has uniformly bounded h-derivatives through order three by differentiating
the additive ODE, and v = dot S_theta >= b0/2. Define
T(w) = xi w / v - D_h(w / v). Twice integrating by parts in h transforms the
last expectation in (6) into E[phi(S_theta) T(T(A_theta))]. Its absolute
value is <= C m ||phi||_infty: expand the two derivatives, using dot xi = 1
and the preceding deterministic bounds, which leave at most C m (1 + xi^2).
Now integrate in theta. This proves TV O(m) uniformly for arbitrary
admissible additive drift, not merely in the Gaussian example. For clarity,
the identity for D_k Z_u follows first for deterministic Cameron--Martin
shifts from the linearized additive equation (the forcing has derivative
H(2H - 1) int k(s) |s - r|^(2H - 2) ds); its finite integrals justify (6).

## Exact Gaussian check and sharp additive rate

Take a(z) = -kappa z, constant sigma and zero data. Put
D = sqrt(1 - 4 kappa m), alpha = (1 - D)/(2 m), beta = (1 + D)/(2 m). For
m < 1/(4 kappa) the kinetic position impulse response is
(exp(-alpha s) - exp(-beta s))/D; the limit response is exp(-kappa s). Both
positions are centered Gaussians. Their finite-time variances are the
canonical squared norms of these kernels on [0, t], and converge as t tends
to infinity by exponential integrability. For positive rates u, v the full
positive-quadrant cross inner product of the two exponentials is
C_H (u^(1 - 2H) + v^(1 - 2H)) / (u + v), by splitting into two triangles.
Using (beta - alpha)/(beta + alpha) = D therefore gives

    V_m(infinity) = C_H [alpha^(-2H) - beta^(-2H)] / D,
    V_0(infinity) = C_H kappa^(-2H),
    V_m / V_0 = 1 + (2 - 2H) kappa m + o(m).

Note that the closed-form stationary variance V_m(infinity) is itself a
special case of Tsai's stationary CARFIMA(2, H, 0) variance formula [4,
Theorem 2(b), equations (12)-(13)] (with autoregressive polynomial
p(z) = (z + alpha)(z + beta), moving-average polynomial 1, innovation scale
1/m, and lag 0; see also [5] for earlier CARFIMA covariance background); the
new implication here is its small-mass asymptotic expansion certifying
sharpness of the uniform O(m) total variation rate.

Here alpha = kappa + kappa^2 m + O(m^2), beta^(-2H) = O(m^(2H)) = o(m). The
interval [-sqrt(V_0), sqrt(V_0)] has Gaussian probability
2 Phi_std(sqrt(V_0 / V)) - 1. Its derivative in the variance ratio at one is
minus the standard normal density at one, nonzero. Passing to t = infinity in
that single event bounds the supremum from below by a positive multiple of m,
without any stationary-initial-data assumption. For two centered Gaussians
with variances V1 < V2 the exact event maximizing the discrepancy is [-r, r],
r^2 = V1 V2 log(V2 / V1) / (V2 - V1), by crossing of their densities. Thus
neither the strong m^H boundary layer nor an m^(2H) variance of that layer
alone is the sharp uniform marginal rate.

## References

[1] Q. Yu and J. Zha, Uniform-in-Time Smoluchowski-Kramers Approximation
in Total Variation for Fractional SDEs, arXiv:2608.08177v1 (2026),
Theorem 2.6, Conjecture 2.9, and Section 7.2.

[2] B. B. Mandelbrot and J. W. Van Ness, Fractional Brownian motions,
fractional noises and applications, SIAM Rev. 10 (1968), 422-437,
DOI 10.1137/1010093.

[3] T. C. Son, Smoluchowski-Kramers approximation for stochastic differential
equations with fractional Brownian motion, J. Stat. Phys. 181 (2020),
1561-1583, DOI 10.1007/s10955-020-02643-8.

[4] H. Tsai, On continuous-time autoregressive fractionally integrated moving
average processes, Bernoulli 15 (2009), 178-194, arXiv:0902.1403,
DOI 10.3150/08-BEJ143 (Theorem 2(b), equations (12)-(13)).

[5] H. Tsai and K. S. Chan, A note on non-negative continuous time processes,
J. R. Stat. Soc. Ser. B 67 (2005), 589-597,
DOI 10.1111/j.1467-9868.2005.00522.x.

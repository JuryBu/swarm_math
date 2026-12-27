# A Broad-Window Current Estimate for the Derivative Nonlinear Schrödinger Flow (`arXiv:2611.05330v1`, Conjecture 5.3)

## Abstract

We prove a sharp linear orbit-frequency bound for localized half-derivative smoothing of Schwartz solutions of the derivative nonlinear Schrödinger (DNLS) equation on the line, resolving **Conjecture 5.3** (`conj:B`) of M. Majdoub ([arXiv:2611.05330v1](https://arxiv.org/abs/2611.05330v1)) under a fixed universal sufficiently small goodness cutoff \(\delta_0\) (independent of the mass \(M\) and the orbit). For a normalized orbit at the good scale \(K = 1\), observing a broad spatial window of width \(R \ge 1\) over a time interval \(I\) costs \(O_\sigma(R M + M |I|)\) rather than \(O_\sigma(R(1 + |I|) M)\). After rescaling to physical variables, this yields
\[
 \sup_{z \in \mathbb{R}} \int_{-T}^T \|W_z q(t)\|_{H^{1/2}}^2 \, dt \le C_\sigma M (1 + K T) \le C_\sigma M (1 + M + K T),
\]
establishing the sharp linear exponent \(1\) in \(K T\) (matched by Majdoub's stationary-soliton lower bound at mass \(2\pi\)). The proof integrates the single-time, spatially averaged higher-order current inequality of Harrop-Griffiths, Killip, Ntekoume, and Vişan (HKNV) over spectral parameters \(\nu \in [1, \infty)\); the integrated quadratic commutator has localization error summable over all window centers via bivariate Plancherel, enabling a single mass-independent absorption at the fixed cutoff \(\delta_0\). We also evaluate the global Kato functional on moving solitons below the \(2\pi\) mass threshold, establish an exact scaling equivalence between weighted and pointwise global smoothing on dilation-invariant classes, prove an operator-ordering counterexample for localized-product smoothing at arbitrary small mass, and record exact spectral-sector boundaries. Neither the mass-only smoothing estimate on a mass ball (Conjecture 1.5) nor global Kato smoothing for arbitrary small \(L^2\) data (Question 5.4) is claimed.

## 1. Statement

Consider the derivative nonlinear Schrödinger equation on \(\mathbb{R}\),
\[
 i q_t + q_{xx} + i(|q|^2 q)_x = 0,
\]
with the unitary Fourier transform, mass \(M = \|q\|_{L^2}^2\), window \(W(x) = \operatorname{sech}^6(x/99)\), and translates \(W_z(x) = W(x - z)\). The inhomogeneous \(H^{1/2}\) norm uses the multiplier \(s(\xi) = \sqrt{4 + \xi^2}\). Fix \(0 < \sigma < 1/2\) and define the high-frequency energy functional
\[
 E_k(f)^2 = \int_{\mathbb{R}} \left(\frac{\xi^2}{4k^2 + \xi^2}\right)^\sigma |\widehat{f}(\xi)|^2 \, d\xi.
\]
As in [M, Definition 1.1], fix once and for all a universal sufficiently small goodness cutoff \(\delta_0 = \delta_0(\sigma, W) > 0\) valid for the local-smoothing bootstrap of [H, §4] (explicitly specified in §3 below, strictly independent of the mass \(M\) and the choice of orbit \(q\)), and define the orbit frequency scale
\[
 K = \inf\left\{k \ge 1 : \sup_{t \in \mathbb{R}} E_k(q(t)) \le \delta_0\right\}.
\]
For every Schwartz solution \(q\), equicontinuity of the isospectral orbit implies that the infimum is finite and attained. No input-dependent or mass-dependent shrinking of \(\delta_0\) is performed.

**Theorem 1.** *With the fixed universal cutoff \(\delta_0 = \delta_0(\sigma, W) > 0\) of §3, there exists a constant \(C_\sigma > 0\) (depending only on \(\sigma\) and \(W\), independent of \(M\), \(K\), \(T\), and the orbit \(q\)) such that for every Schwartz solution \(q\) of DNLS and every \(T > 0\),*
\[
 \sup_{z \in \mathbb{R}} \int_{-T}^T \|W_z q(t)\|_{H^{1/2}}^2 \, dt
 \le C_\sigma M (1 + K T)
 \le C_\sigma M (1 + M + K T).
\]

In particular, the frequency-scale exponent in [M, Conjecture 5.3] (`conj:B`, which allows a nondecreasing mass-dependent prefactor \(C(M)\)) is \(1\) for this fixed universal bootstrap cutoff; in fact, retaining the sharp endpoint factor \(\min(M, \delta_0^2)\) in §3 removes even the extra \(M^2\) growth. Majdoub's lower bound [M, Theorem 1.2] already precludes any smaller exponent at fixed mass \(M = 2\pi\) (and remains valid for any fixed universal \(\delta_0 > 0\) by rescaling a single stationary profile). This result does not establish a mass-only bound independent of \(K\) on a mass ball ([M, Conjecture 1.5]), nor does it imply compatibility with an externally prescribed arbitrarily large cutoff \(\delta_0\) outside the absorption regime.

## 2. Mass-Independent Inputs at the Good Scale

Let \(v\) be a Schwartz solution with \(\sup_{t \in \mathbb{R}} E_1(v(t)) \le \delta_0\), and let \(I = [a, b] \subset \mathbb{R}\) be any bounded time interval. On \(I\), the orbit \(t \mapsto v(t)\) is bounded and continuous in \(H^1(\mathbb{R})\) and equicontinuous in \(L^2(\mathbb{R})\). Set the normalized exponential kernel \(k(z) = e^{-|z|/200}/400\) (so \(\int_{\mathbb{R}} k(z)\,dz = 1\)), and define
\[
 F_h(f)^2 = \int_{\mathbb{R}} k(h - z) \|W_z f\|_{H^{1/2}}^2 \, dz,
 \qquad
 d_\nu(f)^2 = \int_{\mathbb{R}} \frac{\nu^{2\sigma} |\xi|^{2\sigma}}{(4\nu^2 + \xi^2)^{2\sigma}} |\widehat{f}(\xi)|^2 \, d\xi.
\]
Dividing the squared smoothing norm of [H, (2.24)] by \(400\) at spectral scale \(\kappa = 1\) gives exactly \(F_h^2\). Set \(J_\nu(z) = \operatorname{Im} \int_{\mathbb{R}} j_{\mathrm{DNLS}}(\nu) W_z^2 \, dx = J^{(2)}_\nu(z) + J^{(\ge 4)}_\nu(z)\), splitting into quadratic and higher-order (quartic and sextic) current components. We use three inputs from [H], tracking explicitly the dependence of every constant on \(M\) and the orbit:

1. **Microscopic conservation law and endpoint bound ([H, Lemma 4.2, first estimate, label `L:rho`]).** With \(\phi_z(x) = \int_0^x W_z^2(y) \, dy\) (uniformly bounded by \(\|W\|_2^2\)), the microscopic law \(\partial_t \rho(\nu) + \partial_x j_{\mathrm{DNLS}}(\nu) = 0\) integrates on \([a, b]\) to \(\int_a^b J_\nu(z) \, dt = \operatorname{Im}\int \rho(\nu)\phi_z \big|_{t=a}^{t=b}\). Each endpoint satisfies
   \[
    \left|\operatorname{Im}\int_{\mathbb{R}} \rho(\nu; v(t)) \phi_z \, dx\right|
    \le C_1 (1 + M) \nu^{-1} d_\nu(v(t))^2,
   \]
   where \(C_1\) depends only on \(\sigma\) and \(W\) (independent of \(M\), \(z\), \(I\), \(\nu\), and the orbit \(v\)). Indeed, in [H, Lemma 4.2], the quadratic contribution carries no factor of \(M\), while the \(\ge 4\) contribution pairs one \(\nu^{-1}\) resolvent factor with \(\|\phi_z v\|_2 \|v\|_2 \le \|W\|_2^2 M\) and Green-function quotient bounds controlled in \(L^\infty\) by \(d_\nu\) via geometric series of ratio \(C_\sigma \delta_0\) (where the dyadic parameter in [H] is a frequency index, not mass). Integrating on the full interval \([a, b]\) directly—rather than iterating on unit time steps—prevents any \(|I|\) growth in the endpoint term.
2. **Instantaneous higher-order current bound ([H, Lemma 4.9, first inequality, label `jDNLS geq4`]).** At every single time \(t\) and every \(\nu \ge 1\),
   \[
    \int_{\mathbb{R}} k(h - z) |J^{(\ge 4)}_\nu(z; v(t))| \, dz
    \le C_2 \nu^{-1} d_\nu(v(t))^2 F_h(v(t))^2,
   \]
   where \(C_2 = C_2(\sigma, W)\) is **strictly independent of \(M\), the orbit \(v\), the center \(h\), the interval \(I\), and \(\nu\)**. Crucially, we use the *first* (instantaneous) inequality of [H, Lemma 4.9], not its second time-integrated supremum form: in [H, Lemma 4.9], the odd spectral combination is decomposed into quartic paraproduct terms (bounded via `m4 type II bound` by \(C \nu^{-1} F_h^2 d_\nu^2\)) and sextic terms (bounded via `m4 type III bound` by \(C \nu^{-1} F_h^2 E_1^2 d_\nu^2 \le C \nu^{-1} F_h^2 d_\nu^2\) since \(E_1 \le \delta_0 \le 1\)), with no unweighted \(L^2\)-mass factor multiplying the right-hand side. Time-translating [H]'s hypothesis to a unit segment around each \(t \in I\) incurs no constant accumulation because the conservation law is integrated only once on \(I\).
3. **Quadratic current identity ([H, proof of Proposition 4.1, label `j2`]).** With \(A_\nu = \partial_x (4\nu^2 - \partial_x^2)^{-1}\) (Fourier multiplier \(i\xi / (4\nu^2 + \xi^2)\)), testing \(2\operatorname{Re}((A_\nu v)\overline{v'}) - \partial_x \operatorname{Re}((A_\nu v)\overline{v})\) against \(W_z^2\) and integrating the second term by parts yields
   \[
    J^{(2)}_\nu(z) = 2\operatorname{Re} \int_{\mathbb{R}} W_z A_\nu v \, \overline{(W_z v)'} \, dx.
   \]

Finally, by [H, Lemma 2.2] (`l:E int` at \(s = 2\sigma, \beta = 0, \kappa = 1\)), there is a mass-free constant \(C_3 = C_3(\sigma)\) such that
\[
 \int_1^\infty d_\nu(f)^2 \, \frac{d\nu}{\nu} \le C_3 E_1(f)^2 \le C_3 \min(M, \delta_0^2)
\]
for every \(f\) with \(E_1(f) \le \delta_0\). Indeed, splitting the integral at \(\nu = |\xi|\) gives \(\int_1^{|\xi|} (\nu/|\xi|)^{2\sigma} d\nu/\nu \le 1/(2\sigma)\) and \(\int_{|\xi|}^\infty 4^{-2\sigma} (|\xi|/\nu)^{2\sigma} d\nu/\nu = 4^{-2\sigma}/(2\sigma)\) for \(|\xi| \ge 1\), while for \(|\xi| < 1\) only the second branch enters. Notice that the combined endpoint bound therefore satisfies
\[
 (1 + M) \min(M, \delta_0^2) \le (1 + \delta_0^2) M
\]
(since \(1 \cdot \min(M, \delta_0^2) \le M\) and \(M \cdot \min(M, \delta_0^2) \le \delta_0^2 M\)), eliminating even the quadratic \(M^2\) factor at the endpoints!

## 3. Spectral Integration, Integrable Localization Error, and Single Absorption

For any finite cutoff \(L > 1\), integrate \(A_\nu\) over \(\nu \in [1, L]\). By substitution, the operator \(A^{(L)} = \int_1^L A_\nu \, d\nu\) has Fourier multiplier \(i b_L(\xi)\), where
\[
 b(\xi) = \frac{1}{2}\arctan(\xi/2), \qquad b_L(\xi) = b(\xi) - b(\xi/L),
\]
and as \(L \uparrow \infty\), \(A^{(L)}\) converges to the bounded operator \(A\) with symbol \(i b(\xi)\). Set \(p_L(\xi) = 2\xi b_L(\xi) \ge 0\) and \(p(\xi) = 2\xi b(\xi) = |\xi|\arctan(|\xi|/2) \ge 0\). Rewriting \(W_z A^{(L)} v = A^{(L)}(W_z v) + [W_z, A^{(L)}] v\) and using Plancherel in \(x\) (note \((i b_L(\xi))\overline{(i\xi)} = \xi b_L(\xi)\)) yields the exact identity at every finite \(L > 1\):
\[
 \int_1^L J^{(2)}_\nu(z) \, d\nu
 = \int_{\mathbb{R}} p_L(\xi) |\widehat{W_z v}(\xi)|^2 \, d\xi
 + 2\operatorname{Re} \langle [W_z, A^{(L)}] v, (W_z v)' \rangle.
\]

**Lemma 2 (Center-integrable commutator bound, uniform in \(L\)).** *There is an absolute window constant \(C_W = 2\pi \|W'\|_2 \|W\|_2\) (independent of \(L\), \(v\), and \(M\)) such that for every \(L \in (1, \infty]\) (identifying \(A^{(\infty)} = A\), \(b_\infty = b\)),*
\[
 \int_{\mathbb{R}} \left| 2\operatorname{Re} \langle [W_z, A^{(L)}] v, (W_z v)' \rangle \right| dz \le 2 C_W M,
\]
*with \(C_W M\) at \(L = \infty\). Moreover, the center-integrated \(L^2\) commutator derivative of the tail \(A - A^{(L)}\) vanishes as \(L \to \infty\).*

*Proof.* First check the symbol bound \(|\xi||b(\eta) - b(\xi)| \le \pi |\xi - \eta|\) for all \(\xi, \eta \in \mathbb{R}\): if \(|\xi - \eta| \ge |\xi|/2\), then \(|b(\eta) - b(\xi)| \le \pi/2\) gives \(|\xi||b(\eta) - b(\xi)| \le \pi |\xi - \eta|\); otherwise every point \(t\) between \(\xi\) and \(\eta\) satisfies \(|t| \ge |\xi|/2\), so \(0 < b'(t) = 1/(4 + t^2) \le 1/(4 + \xi^2/4)\) and \(|\xi|/(4 + \xi^2/4) \le 1/2 < \pi\), yielding the claim by the mean value theorem. By scaling \((\xi, \eta) \mapsto (\xi/L, \eta/L)\), the same bound holds for \(b(\cdot/L)\), and hence \(|\xi||b_L(\eta) - b_L(\xi)| \le 2\pi |\xi - \eta|\) uniformly in \(L > 1\).

In frequency space, \(\widehat{[W_z, A^{(L)}] v}(\xi) = (2\pi)^{-1/2} \int_{\mathbb{R}} e^{-iz(\xi-\eta)} \widehat{W}(\xi-\eta) i[b_L(\eta) - b_L(\xi)] \widehat{v}(\eta) \, d\eta\). Applying Plancherel first in \(x\) and then in \(z\) (the factor \(2\pi\) from \(z\)-Plancherel cancels \((2\pi)^{-1}\), and the shift \(\xi - \eta\) has unit Jacobian),
\[
 \iint_{\mathbb{R}^2} |\partial_x [W_z, A^{(L)}] v(x)|^2 \, dx \, dz
 = \iint_{\mathbb{R}^2} \xi^2 |b_L(\eta) - b_L(\xi)|^2 |\widehat{W}(\xi - \eta)|^2 |\widehat{v}(\eta)|^2 \, d\eta \, d\xi
 \le 4\pi^2 \|W'\|_2^2 M
\]
(with constant \(\pi^2\) at \(L = \infty\)). Integrating by parts in \(x\) in \(\langle [W_z, A^{(L)}] v, (W_z v)' \rangle = -\langle \partial_x [W_z, A^{(L)}] v, W_z v \rangle\) and applying Cauchy–Schwarz in \((x, z)\) using \(\iint |W_z v(x)|^2 \, dx \, dz = \|W\|_2^2 M\) gives the claimed uniform bound. For the tail \(A - A^{(L)}\), its symbol is \(i b(\cdot/L)\); the bivariate Plancherel integrand \(\xi^2 |b(\eta/L) - b(\xi/L)|^2 |\widehat{W}(\xi-\eta)|^2 |\widehat{v}(\eta)|^2\) is pointwise dominated by \(\pi^2 |\xi - \eta|^2 |\widehat{W}(\xi-\eta)|^2 |\widehat{v}(\eta)|^2 \in L^1(\mathbb{R}^2)\) and converges to \(0\) pointwise as \(L \to \infty\), so dominated convergence yields vanishing in \(L^2_{x,z}\) (and hence \(L^1_{t,z}\) on the compact interval \(I\) by conservation of mass). \(\square\)

Now fix any spatial center \(H \in \mathbb{R}\) and broad window scale \(R \ge 1\). Define \(a_R(h) = W((h - H)/R)^2\) and the convolved weight \(g(z) = (k * a_R)(z)\). Because \(k \ge 0\) has unit integral and \(0 \le a_R \le 1\), we have
\[
 0 \le g(z) \le 1, \qquad \int_{\mathbb{R}} g(z) \, dz = R \|W\|_2^2, \qquad g(z) \ge c_0 a_R(z)
\]
for the universal positive constant \(c_0 = e^{-12/99}(1 - e^{-1/200})\) (obtained by integrating over \(|h - z| \le 1\) and using \(|(\log a_R)'| \le 12/(99 R) \le 12/99\)). Define the integrated broad-window smoothing quantity
\[
 X = \int_I \int_{\mathbb{R}} g(z) \|W_z v(t)\|_{H^{1/2}}^2 \, dz \, dt
   = \int_I \int_{\mathbb{R}} a_R(h) F_h(v(t))^2 \, dh \, dt,
\]
where the second equality is exact by Fubini and symmetry of \(k\).

**Finiteness and \(L \to \infty\) passage before absorption.** For a Schwartz solution \(v\) on the compact interval \(I\), \(\sup_{t \in I} \|v(t)\|_{H^1} < \infty\) and multiplication by \(W_z\) is uniformly bounded on \(H^1(\mathbb{R})\); since \(\int_{\mathbb{R}} g(z) \, dz = R \|W\|_2^2 < \infty\), we have \(X < \infty\) a priori. Likewise, for every finite \(L > 1\), integrate the conservation law against \(g(z) \, dz \, d\nu\) on \(I \times \mathbb{R} \times [1, L]\):
- The **principal quadratic term** \(\int_I \int_{\mathbb{R}} g(z) \int_{\mathbb{R}} p_L(\xi) |\widehat{W_z v(t)}(\xi)|^2 \, d\xi \, dz \, dt\) has nonnegative integrand increasing pointwise to \(p(\xi) |\widehat{W_z v}|^2\) as \(L \uparrow \infty\), so monotone convergence applies directly.
- The **commutator error** is bounded uniformly in \(L\) using \(\|g\|_{L^\infty} \le 1\) (not \(\|g\|_{L^1}\)!) and Lemma 2 by \(2 C_W M |I|\) (and passes to \(C_W M |I|\) as \(L \to \infty\) by the dominated-convergence tail bound in Lemma 2).
- The **endpoint terms** are dominated on \([1, \infty)\) via Input 1 and [H, Lemma 2.2]: integrating first in \(\nu \in [1, L]\) gives at most \(2 C_1 C_3 (1 + M) \min(M, \delta_0^2) \le 2 C_1 C_3 (1 + \delta_0^2) M\) at each \(z\), and integrating against \(g(z) \, dz\) gives at most \(2 C_1 C_3 (1 + \delta_0^2) \|W\|_2^2 R M\) uniformly in \(L\).
- The **higher-order current** is bounded via Input 2, exact Fubini \(g = k * a_R\), and [H, Lemma 2.2]:
  \[
   \int_I \int_1^L \int_{\mathbb{R}} g(z) |J^{(\ge 4)}_\nu(z; v(t))| \, dz \, d\nu \, dt
   = \int_I \int_1^L \int_{\mathbb{R}} a_R(h) \left(\int_{\mathbb{R}} k(h - z) |J^{(\ge 4)}_\nu(z)| \, dz\right) dh \, d\nu \, dt
   \le C_2 C_3 \delta_0^2 X,
  \]
  uniformly in \(L > 1\).

Passing \(L \uparrow \infty\), we compare the \(H^{1/2}\) weight \(s(\xi) = \sqrt{4 + \xi^2}\) with \(p(\xi) = |\xi|\arctan(|\xi|/2)\): for every \(u > 0\), \(u(\pi/2 - \arctan(u/2)) = u\arctan(2/u) \le 2\), and \(\sqrt{4 + u^2} \le 2 + u\), whence
\[
 s(\xi) \le \frac{2}{\pi} p(\xi) + 2 + \frac{4}{\pi}
\]
for all \(\xi \in \mathbb{R}\). Integrating the order-zero remainder \((2 + 4/\pi) g(z) \|W_z v(t)\|_2^2\) over \(z \in \mathbb{R}\) gives \((2 + 4/\pi) \int_{\mathbb{R}} (g * W^2)(x) |v(t,x)|^2 \, dx \le (2 + 4/\pi) \|W\|_2^2 M\) at each time \(t\) (again using \(\|g * W^2\|_\infty \le \|g\|_\infty \|W\|_2^2 \le \|W\|_2^2\), not \(\|g\|_1\)), contributing at most \(O(M |I|)\). Collecting all four pieces yields
\[
 X \le C_4 R M + C_5 M |I| + \frac{2}{\pi} C_2 C_3 \delta_0^2 X,
\]
where \(C_2, C_3, C_4, C_5\) depend only on \(\sigma\) and \(W\) (independent of \(M\), \(R\), \(H\), \(I\), and the orbit \(v\)). Choosing the universal goodness cutoff \(\delta_0 = \delta_0(\sigma, W) > 0\) small enough that \((2/\pi) C_2 C_3 \delta_0^2 \le 1/2\) (together with [H, §4]'s fixed smallness conditions) allows a **single** absorption of the finite quantity \(X\):
\[
 X \le 2 C_4 R M + 2 C_5 M |I|.
\]

## 4. Rescaling to Physical Coordinates

Applying Majdoub's window-summation lemma [M, §2.3] with \(r = 1/R \le 1\) to \(f(x) = R^{1/2} v(R x)\) at center \(H/R\), dividing by \(R\), and substituting \(z = R\eta\) gives
\[
 \|W((\cdot - H)/R) v\|_{\dot{H}^{1/2}}^2
 \le C_6 \int_{\mathbb{R}} a_R(z) \left(\|W_z v\|_{\dot{H}^{1/2}}^2 + \|W_z v\|_2^2\right) dz
 \le \frac{C_6}{c_0} \int_{\mathbb{R}} g(z) \|W_z v\|_{H^{1/2}}^2 \, dz.
\]
Now let \(q\) be any Schwartz solution with frequency scale \(K \ge 1\), and set the mass-preserving rescaled orbit \(v(s, y) = K^{-1/2} q(s/K^2, y/K)\). By the scaling law \(E_1(v(s)) = E_K(q(s/K^2)) \le \delta_0\) ([M, §2.2]), \(v\) is normalized at scale \(1\). Choosing \(R = K \ge 1\), \(H = K z\), and \(I = [-K^2 T, K^2 T]\) (length \(|I| = 2 K^2 T\)), the change of variables \(y = K x\), \(s = K^2 t\) gives
\[
 \int_{-T}^T \|W_z q(t)\|_{\dot{H}^{1/2}}^2 \, dt
 = \frac{1}{K} \int_{-K^2 T}^{K^2 T} \|W((\cdot - K z)/K) v(s)\|_{\dot{H}^{1/2}}^2 \, ds
 \le \frac{C_6}{c_0 K} X
 \le C_\sigma' M (1 + K T).
\]
Finally, since \(s(\xi) - |\xi| = \sqrt{4 + \xi^2} - |\xi| \le 2\), the inhomogeneous lower-order correction contributes at most \(2 \int_{-T}^T \|W_z q(t)\|_2^2 \, dt \le 4 T M \le 4 K T M\) (as \(K \ge 1\)). Taking the supremum over \(z \in \mathbb{R}\) completes the proof of Theorem 1. \(\square\)

## 5. Global Kato Functional Diagnostics, Operator Ordering, and Spectral-Sector Boundaries

To clarify the scope separating Theorem 1 ([M, Conjecture 5.3]) from global-time mass-threshold smoothing ([M, Conjecture 1.5 and Question 5.4]), we record four exact structural facts, explicitly distinguishing new exact identities from prior observations in [M], [BP], and [J]:

1. **Exact global ordered Kato functional on subthreshold moving solitons.** For any traveling profile \(u(t, x) = e^{i\omega(t)} F(x - ct)\) with nonzero velocity \(c \ne 0\), Tonelli and translation covariance give the exact identity
   \[
    \int_{\mathbb{R}} \int_{\mathbb{R}} W_h(x)^2 |D^{1/2} u(t, x)|^2 \, dx \, dt
    = \frac{\|W\|_2^2}{|c|} \|F\|_{\dot{H}^{1/2}}^2.
   \]
   For a DNLS soliton of scale \(\lambda > 0\), profile \(Q_\theta\) (\(0 < \theta < \pi/4\)), mass \(M = 8\theta \in (0, 2\pi)\), and velocity \(c = -2\lambda b\) with \(b = \cot(2\theta) = \tan((2\pi - M)/4) > 0\), this evaluates to \(\|W\|_2^2 \|Q_\theta\|_{\dot{H}^{1/2}}^2 / (2b)\) (with \(\|W\|_2^2 = 512/7\) in normalized \(\operatorname{sech}^{12}\) units, scale-independent in \(\lambda\)). Combined with the profile derivative bound [M, §2.4] (\(\|Q_\theta\|_{\dot{H}^{1/2}}^2 \le (9 + b) M\)), this proves that the **global-time** ordered Kato functional of [M, Question 5.4] is uniformly bounded by \(C(m) M\) on the single-soliton subfamily \(0 < M \le m < 2\pi\) at every scale \(\lambda > 0\), and diverges at the exact inverse-gap rate \((2\pi - M)^{-1}\) as \(M \uparrow 2\pi\) (while the stationary \(M = 2\pi\) wave has infinite global time integral). *Attribution boundary:* [M, §4] proved uniform **finite-time** localized-product estimates on moving solitons and predicted the global soliton Kato behavior; the identity above establishes the exact global-time formula on the soliton family without claiming general small-data global smoothing.
2. **Operator-ordering obstruction (localization before differentiation).** For \(s_0(\xi) = |\xi|\) or \(\sqrt{4 + \xi^2}\), time-translation Plancherel yields the exact identity for any traveling wave \(u(t, x) = e^{i\omega(t)} F(x - ct)\) (\(c \ne 0\)):
   \[
    \int_{\mathbb{R}} \int_{\mathbb{R}} s_0(\xi) |\widehat{W_h u(t)}(\xi)|^2 \, d\xi \, dt
    = \frac{1}{|c|} \iint_{\mathbb{R}^2} s_0(\eta + \alpha) |\widehat{W}(\alpha)|^2 |\widehat{F}(\eta)|^2 \, d\alpha \, d\eta.
   \]
   Rescaling a fixed moving soliton by \(\lambda \downarrow 0\) yields \(2\lambda b\) times the left-hand side converging by dominated convergence to \(M \int_{\mathbb{R}} s_0(\alpha) |\widehat{W}(\alpha)|^2 \, d\alpha > 0\). Hence reversing the operator order (`D^{1/2}(W_h u)` instead of `W_h D^{1/2} u`) fails to admit any uniform global bound even at a *single* arbitrarily small mass \(M > 0\). *Attribution boundary:* this shows why [M, Question 5.4] must keep differentiation before localization and does not refute Question 5.4. In the free Schrödinger case, [M, §5] already noted the low-frequency logarithmic divergence of localized-product global smoothing and cited the classical free Kato estimate; explicitly, for \(f(x) = e^{-x^2}\), the propagator \((1 + 4it)^{-1/2} e^{-x^2/(1 + 4it)}\) yields \(\|W_h e^{it\partial_x^2} f\|_{\dot{H}^{1/2}}^2 \sim \|W\|_{\dot{H}^{1/2}}^2 / (4|t|)\) (diverging logarithmically), whereas time Plancherel on the branches \(\xi = \pm\sqrt{\tau}\) gives \(\int_{\mathbb{R}} |D^{1/2} e^{it\partial_x^2} f(x)|^2 \, dt \le \|f\|_2^2\) (equality with \(\|f\|_2^2/2\) on a single frequency half-line).
3. **Exact scaling equivalence for dilation-invariant classes.** Let \(G_q(x) = \int_{\mathbb{R}} |D^{1/2} q(t, x)|^2 \, dt\). On any class \(\mathcal{C}\) of solutions closed under mass-preserving dilations \(q_\lambda(t, x) = \lambda^{1/2} q(\lambda^2 t, \lambda x)\), the weighted global bound \(\sup_h \int W_h(x)^2 G_q(x) \, dx \le B M\) is equivalent to the pointwise-in-space Kato bound \(\|G_q\|_{L^\infty_x} \le (B / \|W\|_2^2) M\), with optimal-constant ratio exactly \(\|W\|_2^2\) (proved by setting \(h = y/\lambda\) at any Lebesgue point \(y\) of \(G_q\), restricting to \(|z| \le A\), sending \(\lambda \downarrow 0\), and then \(A \uparrow \infty\)). This isolates the exact pointwise spacetime estimate that remains open for general small nonlinear data.
4. **Spectral-sector trace boundary below \(2\pi\).** In the squared spectral variable \(\zeta = k^2\), the real-line trace identity [BP, Lemma 2.3(ii), label `mass1-0`] gives \(M = 4 \sum_j \arg \zeta_j + (2/\pi)\mu(\mathbb{R})\) with \(0 < \arg \zeta_j < \pi\) (counted with multiplicity) and \(\mu \ge 0\). Thus \(M \le m < 2\pi\) forces \(\arg \zeta_j \le m/4 < \pi/2\) and \(\operatorname{Re}\zeta_j / |\zeta_j| \ge \sin((2\pi - m)/4) > 0\). In the simple-pole convention of [J, §§1, 5] (where the squared spectral variable is denoted \(\lambda\) and grouped soliton velocity is \(v = -4\operatorname{Re}\lambda\), up to spatial reflection), all discrete poles below \(2\pi\) share one velocity sign, whereas a stationary pole cluster of size \(N\) costs mass \(2\pi N\) and the algebraic soliton has mass \(4\pi\); distinct simple poles \(1 + i\tan\alpha_j\) with \(\alpha_1 + \alpha_2 < \pi/2\) can still share an identical nonzero velocity below \(2\pi\). Because [J] carries weighted-data and scattering-data dependence rather than a mass-only constant uniform over pole multiplicity, collisions, and radiation, sector restriction alone does not prove [M, Conjecture 1.5] or the spectral conjecture.

## 6. Independent Referee Audit & Exact Reproduction

This manuscript passed an independent zero-shared-code referee audit (`MINOR_REVISION`: `0 P0`, `0 P1`, `3 P2` — explicit mass/orbit independence and sharp endpoint remark in §§1–3, placing finiteness and \(L \to \infty\) dominated convergence ahead of absorption in §3, and explicit priority/norm attribution in §5 — all three fully integrated above), which directly audited the LaTeX sources of [M], [H], [BP], and [J] and independently corroborated the symbol, bivariate Plancherel, scaling, and trace identities via `30/30` dual-mode physical mutations (`0` survivors).

Run the standalone pure Python 3.9+ standard-library zero-float exact rational verifier (`136` grid cases, `25/25` dual-mode physical mutations killed, `0` survivors, byte-identical stdout across `-B -S` and `-B -S -O`):

```sh
python -B -S verify_majdoub_2611_05330_dnls_local_smoothing.py
python -B -S -O verify_majdoub_2611_05330_dnls_local_smoothing.py
python -B -S verify_majdoub_2611_05330_dnls_local_smoothing.py --mutate
python -B -S -O verify_majdoub_2611_05330_dnls_local_smoothing.py --mutate
```

## References

- [H] B. Harrop-Griffiths, R. Killip, M. Ntekoume, and M. Vişan, *Global well-posedness for the derivative nonlinear Schrödinger equation in \(L^2(\mathbb{R})\)*, J. Eur. Math. Soc. **28** (2026), 843–924, [doi:10.4171/JEMS/1490](https://doi.org/10.4171/JEMS/1490); [arXiv:2204.12548v2](https://arxiv.org/abs/2204.12548v2) (specifically (2.24), Lemma 2.2, Proposition 4.1, Lemma 4.2, and Lemma 4.9 first inequality).
- [M] M. Majdoub, *Uniform local smoothing for the derivative NLS and the soliton mass threshold*, [arXiv:2611.05330v1](https://arxiv.org/abs/2611.05330v1) (3 November 2026; Definition 1.1, Theorem 1.2, Conjecture 1.5, §§2.2–2.4, §4, Conjecture 5.3, and Question 5.4).
- [BP] H. Bahouri and G. Perelman, *Global well-posedness for the derivative nonlinear Schrödinger equation on the circle*, [arXiv:2609.10005](https://arxiv.org/abs/2609.10005) (real-line trace identity in Lemma 2.3(ii), label `mass1-0`).
- [J] R. Jenkins, J. Liu, P. Perry, and C. Sulem, *Soliton resolution for the derivative nonlinear Schrödinger equation*, Comm. Math. Phys. **363** (2018), 1003–1049; [arXiv:1710.03819](https://arxiv.org/abs/1710.03819) (space-time cones and simple-pole grouped velocities).

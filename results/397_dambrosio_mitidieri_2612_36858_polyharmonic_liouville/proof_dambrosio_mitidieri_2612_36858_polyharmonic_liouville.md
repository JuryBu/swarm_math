# A Mellin phase criterion for coercive polyharmonic Liouville theorems

## Abstract

We study real classical entire solutions of \( (-\Delta)^m u+|u|^{q-1}u=0\), with \(q>1\) and no condition at infinity. Beyond the classical energy range \(N\le 2m\) (which vanishes for every \(q>1\) directly by energy estimates), we classify the supercritical-dimension range \(N>2m\) in which the singular dilation multiplier works for every exponent. For \(m=3,4,5,6,7\!-\!8,9\!-\!12,13\!-\!28,\ge29\) the respective upper dimensions are \(2m+24,2m+13,2m+9,2m+8,2m+7,2m+6,2m+5,2m+4\). Allowing the power of the radial weight to vary gives a larger, exponent-dependent theorem in every dimension. In dimension 31 the sixth-order result holds up to an explicit open exponent threshold between 241 and 242; at exponent 3 it holds through dimension 76, and at exponent 2 through dimension 121. The underlying test is a sum of differences of arguments of first-degree indicial factors (matching, under explicit linear change of variables, the two-variable linear self-adjointness phase geometry of Newton). The radial harmonic controls all harmonics. Passing the negative real axis obstructs *every* affine dilation multiplier at the given power, not merely the centered one. The obstruction is to the specified method of proof, not a nonexistence or existence threshold for the differential equation.

## 1. Statements and provenance

Write
\[
 p=q+1,\qquad h=\frac{2m}{q-1},\qquad k=N-2m,\qquad D=\partial_t,\quad t=\log |x|.
\]
The solution class throughout is \(C^{2m}(\mathbb R^N;\mathbb R)\). No symmetry, stability, sign, decay, or a priori global norm is assumed. For \(k\le0\) or \(0<k\le 2h\) the conclusion \(u=0\) follows from the energy argument below. Call \(k>2h\) the supercritical case. For \(0<a<k/2\), \(x>0\), define
\[
 \Phi_{m,k}(a,x)=\sum_{j=0}^{m-1}
 \left(\arg(a+2j+ix)-\arg(k-a+2j+ix)\right),
 \qquad S_{m,k}(a)=\sup_{x>0}\Phi_{m,k}(a,x).
 \tag{1}
\]
Use arguments in \((0,\pi)\). The same expression is defined at \(a=0\).

**Theorem 1 (power-weight criterion).** In the supercritical case every solution vanishes if
\[
                       S_{m,k}(h)<\pi.                         \tag{2}
\]
This is the exact existence criterion for a single power times an affine dilation multiplier in the following sense. Take a power \(\beta=k-2a\) with \(a<h\), and a real multiplier \(r^{-\beta}(e\,r\partial_r+\gamma)\), allowing either orientation. Require a nonnegative integrated linear form for every smooth annular test and a strictly positive coefficient on the nonlinear potential. Such a multiplier, with cutoffs removable by the estimates proved here, exists if and only if (2) holds. Necessity remains true even if one tries negative \(a\). At the borderline \(a=h\) the natural potential and energy bounds per logarithmic annulus need not be summable; the theorem does not assert failure of other limiting arguments. Powers above \(h\) are not excluded algebraically: without the integrability requirement, even the unweighted energy test is positive in every dimension. These distinctions are essential.

**Theorem 2 (uniform exponent window).** Let \(m\ge3\). For \(N\le 2m\) (\(k\le 0\)), every solution vanishes for every \(q>1\) directly by the energy estimate of Section 2 (the unshifted singular multiplier itself does not have a nonnegative high-frequency radial symbol when \(k<0\)). For \(N>2m\), let \(K\) be the maximum positive integer \(k=N-2m\) for which the unshifted singular multiplier \(-r^{-k}r\partial_r\) has nonnegative linear form. Every solution vanishes in every dimension \(N\le2m+K\) for every \(q>1\).

| Order parameter \(m\) | \(K\) | First failed dimension for the standard multiplier |
|---:|---:|---:|
| 3 | 24 | 31 |
| 4 | 13 | 22 |
| 5 | 9 | 20 |
| 6 | 8 | 21 |
| 7–8 | 7 | \(2m+8\) |
| 9–12 | 6 | \(2m+7\) |
| 13–28 | 5 | \(2m+6\) |
| \(m\ge29\) | 4 | \(2m+5\) |

For fixed \(m\), this is also the maximal **all-exponent** dimension window for the cutoff-compatible affine family in Theorem 1. Above it there still are supercritical exponents satisfying (2). For \(m=1,2\) there is no such dimensional wall.

**Context.** D'Ambrosio and Mitidieri, [*Entire solutions of semilinear biharmonic equations without conditions at infinity*, v1](https://arxiv.org/abs/2612.36858v1), formulate the classical conjecture on p. 7 (source label \(\mathtt{conj:polyharmonic}\)). Their Theorems 1.1 and 1.2 settle \(m=2\), with a distributional theorem beyond the class used here. They test first with a high power of a cutoff times \(u\). The resulting estimates give dyadically summable fourth-order weighted energy. Testing with a twice-truncated field \(x r^{4-N}\) cancels the top radial energy and, on the cylinder, leaves the sum of the squared second time derivative, the squared angular derivative of the time derivative and \((N-2)\) times the squared first time derivative. The positive potential then vanishes. Their distributional argument needs additional stationarity/regularity; we do not transfer that argument to higher orders.

[Brezis (1984)](https://doi.org/10.1007/BF01449045) treats the second order. [Bernis (1989)](https://doi.org/10.1007/BF00281214), Corollary 1.1 and Remark 1.1 (pp. 217–218), covers \(k\le0\) and \(0<k\le 2h\); moreover, **Bernis (1989), p. 223, Lemma 4.2** already establishes the arbitrary-order ball energy and potential bound of the exact scaling \(R^{N-2m-4m/(q-1)}\) for the difference of two solutions with common right-hand side (setting the second solution and data to zero recovers (4) below, including the positive supercritical exponent \(k-2h>0\)). We include a self-contained ordered-tensor derivation in Section 2 to obtain the uniform intermediate-derivative bounds (3)–(5) needed for dyadic annular summability and two-sided cutoff removal, without claiming novelty for the local ball energy scaling itself. The weighted positivity studied by [Maz'ya (2002)](https://doi.org/10.1215/S0012-7094-02-11533-6), p. 481, is for the *zeroth-order* fundamental-solution weight: for \(m\ge3,\ N>2m\) its dimensions are \(2m+1,2m+2\), and at fourth order 5, 6, 7, which is not a sharp limit on a dilation test. D'Ambrosio and Mitidieri's [earlier fourth-order work](https://doi.org/10.1515/anona-2021-0217) already varies the power on a zeroth-order multiplier. Logarithmic polar factorization itself is classical; see also [Mayboroda and Maz'ya](https://arxiv.org/abs/1411.4202) in a boundary-value setting.

**Exact linear spectral precedent (Newton; Gesztesy–Hunziker).** In the linear setting of essential self-adjointness for \((-\Delta)^m + c r^{-2m}\) on the punctured space, [Gesztesy and Hunziker](https://arxiv.org/abs/2403.07160) study the indicial-root reduction and exhibit the \((m,N)=(5,20)\) phenomenon, and [T. Newton, *Phase Geometry and Essential Self-Adjointness*, 25 November 2026](https://doi.org/10.5281/zenodo.24540688), defines the exact same two-variable continuous phase \(\Theta(X,y)\) via effective dimension \(d=N+2\ell\), \(\nu_j=|d/2-m+2j|\), and \(P(w)=\prod_j(\nu_j^2-w^2)\). Under the exact linear change of variables \(X=k/2-a\) and \(y=x\), in our supercritical regime \(\nu_j=\ell+k/2+2j\) one has factor-by-factor identity \(\nu_j^2-(X+iy)^2=(A_j-iy)(B_j+iy)=x^2+A_jB_j-i(k-2a)x\) with (10) below; Newton's vertical slice \(X=m\) coincides with \(S_{m,k}(k/2-m)\) for \(N\ge4m\), and his \((m,N)=(5,20)\) crossing at \(a=0,y=6\) already yields a negative centered symbol \(-49\,766\,400\) (so \((5,20)\) is not an unprecedented negative corner). Likewise, the unweighted-in-cylinder sixth-order symbol, its dimension-30 conclusion, and its dimension-31 countertest serve as preliminary observations to which no priority is claimed here. Our distinct contributions concern the **nonlinear** coercive polyharmonic PDE with no conditions at infinity: coupling the spectral phase geometry with the two-sided dyadic cutoff-removal and Plancherel closure of Section 3, characterizing all cutoff-compatible single-power affine dilation multipliers (Theorem 1, including the general affine-family necessity), establishing the complete all-order standard-multiplier staircase \(K(m)\) across all \(m\ge3\) (Theorem 2, with the \(k=4\) telescoping tail), and proving the new exponent-dependent nonlinear Liouville windows beyond \(N=2m+K(m)\) (such as \(m=3, N=31, 1<q\le 241\) and \(q=2, N\le 121\)). We make no global priority claim.

## 2. A priori estimates at all orders

Use the full ordered gradient tensor \(D_x^j\); its squared symbol is \(|\zeta|^{2j}\). All constants in this section depend only on \(m,N,q\) and the chosen cutoff. They are uniform in radius and center. Choose \(0\le\phi\le1\), supported in \(B_{2R}(z)\), equal to one on \(B_R(z)\), with derivatives bounded by \(C_iR^{-i}\). Choose an integer \(L>2m+2mp/(p-2)\). Set
\[
 I_j=R^{-2(m-j)}\int \phi^{L-2(m-j)} |D_x^j u|^2,\quad
 J=\int\phi^L|u|^p.
\]
For \(1\le j<m\), put \(b=L-2(m-j)\). Integrate one index of the ordered gradient by parts against \(\phi^b D_x^j u\). The terms are bounded by constants times the integrals of \(\phi^b|D_x^{j-1}u||D_x^{j+1}u|\) and \(R^{-1}\phi^{b-1}|D_x^{j-1}u||D_x^j u|\), respectively. In the first product split \(b=(b-2)/2+(b+2)/2\), in the second \(b-1=(b-2)/2+b/2\). Restoring the powers of \(R\) gives
\[
 I_j\le C\sqrt{I_{j-1} I_{j+1}}+ C\sqrt{I_{j-1} I_j}
       \le \delta I_{j+1}+\tfrac12 I_j+C_\delta I_{j-1}.
\]
After absorption and relabeling \(\delta\), one has \(I_j\le\delta I_{j+1}+C_\delta I_{j-1}\). Inductively, for every \(\delta>0\),
\(I_j\le \delta I_{j+1}+C_{j,\delta}I_0\): apply the preceding inequality with \(\delta/2\) and the induction hypothesis to \(I_{j-1}\) with coefficient \(1/(2C_{\delta/2})\); absorb \(I_j/2\). Descending substitution from \(m-1\) to 1, with \(\delta\le1\) arbitrarily small, yields
\[
                 \sum_{j<m} I_j\le\epsilon I_m+C_\epsilon I_0. \tag{3}
\]
For \(m=1\) this last statement is immediate.

Testing the equation with \(\phi^L u\) gives \(\int D_x^m u:D_x^m(\phi^L u)+J=0\): expanding ordered indices and integrating by parts \(m\) times gives exactly \((-\Delta)^m\). A term having \(m-j\) derivatives on the weight is bounded by
\(C R^{j-m}\int \phi^{L-m+j}|D_x^m u||D_x^ju|\le C\sqrt{I_m I_j}\).
Here \(|D_x^i\phi^L|\le C R^{-i}\phi^{L-i}\) by the product rule. Separating the no-derivative term and using (3) and Young's inequality gives \(I_m+J\le C I_0\). Hölder gives
\[
 I_0\le R^{-2m}J^{2/p}
       \left(\int_{\operatorname{supp}\phi}\phi^{L-2mp/(p-2)}\right)^{1-2/p}
 \le C R^{N(1-2/p)-2m}J^{2/p}.
\]
If \(J=0\) the bounds hold directly; otherwise divide and raise to \(p/(p-2)\). Substitution back bounds \(I_0,I_m\) and then every \(I_j\) by \(CR^{k-2h}\). Thus (recovering the arbitrary-order ball energy scaling of [Bernis (1989), Lemma 4.2, p. 223](https://doi.org/10.1007/BF00281214) together with all intermediate ordered derivatives)
\[
 \int_{B_R(z)} (|u|^p+|D_x^m u|^2)\le C R^{k-2h},\qquad
 \int_{B_R(z)} |D_x^ju|^2\le C R^{N-2j-2h}\quad (0\le j\le m).
 \tag{4}
\]
If \(k<2h\), send \(R\) to infinity. If \(k=2h\), the top energy is finite globally. In the tested equation all errors have a derivative of \(\phi\); they are bounded by \(C\|D_x^m u\|_{L^2(B_{2R}\setminus B_R)}\sum_{j<m}\sqrt{I_j}\). The second factor stays bounded, and the first tends to zero. Hence \(J\to0\) and the solution vanishes also at criticality.

For all remaining dimensions write \(A_\rho=\{\rho<r<2\rho\}\). On \(A_\rho,\ \rho\ge1\), each of
\[
 r^{2m-N}|u|^p,\qquad r^{2j-N}|D_x^ju|^2,\quad 0\le j\le m,
 \tag{5}
\]
has integral at most \(C\rho^{-2h}\) by (4); factors \(r/\rho\) lie in \([1,2]\). Multiplying (5) by \(r^{2a}\) changes this to \(C\rho^{-2(h-a)}\). The dyadic series converges for every \(a<h\). On \(A_\rho,\ \rho<1/2\), smoothness gives bounds \(C_u \rho^{2m+2a}\) for the potential and \(C_u\rho^{2j+2a}\) for the \(j\)-th term. Thus for \(a=0\) the potential and every derivative of positive order are integrable at both ends, exactly as required; the \(j=0\) term need not be integrable at zero. For \(0<a<h\) all terms are integrable. No local boundedness uniform over all solutions near zero was needed.

The upper cutoff condition on \(a\) is not cosmetic. In the supercritical case the smooth model profile \((1+r^2)^{-h/2}\), not asserted to solve the equation, satisfies all the powers in (4), uniformly in the center. Indeed \(|D_x^j u|\le C_j(1+r)^{-h-j}\); for balls near the origin integrate on \(B_{3R}\), for balls far away use the supremum bound with \(r\ge R\), and for \(R\le1\) use boundedness. Yet the weighted potential has a divergent dyadic sum at infinity whenever \(a\ge h\). Energy bounds alone do not allow one to pass to the limit at such a power.

## 3. Conjugation, truncation and the Plancherel identity

Put \(V(t,\theta)=u(e^t\theta)\), \(W=e^{at}V\), \(b=2m-(q-1)a\). The polar identity for the Laplacian, applied successively, gives
\[
 P_a W+e^{bt}|W|^{p-2}W=0,\qquad
 P_a=(-1)^m\prod_{j=0}^{m-1}\big[(D-a-2j)(D-a-2j+N-2)+\Delta_S\big].
 \tag{6}
\]
For example, multiplication by \(r^{-2}\) before the next Laplacian shifts \(D\) by \(-2\); \(e^{-at}\) shifts it by \(-a\). The potential integral is \(\int e^{bt}|W|^p\,dt\,d\theta=\int r^{-\beta}|u|^p dx\), where \(\beta=k-2a\). On compact supports, pairing with \(eDW+cW\) represents \(r^{-\beta}(e r\partial_r+\gamma)u\), \(\gamma=c+ea\), and yields the potential coefficient
\[
 c-\frac{e b}{p}=\gamma-e\frac{N-\beta}{p}.                    \tag{7}
\]
In particular take \(e=-1,c=0\), giving \(b/p>0\). Positivity does not require making the coefficient \(\gamma-(N-\beta)/p\) positive in the opposite orientation.

Here is the actual removal of the cutoffs; it does not require a global derivative of order \(m+1\). Let \(\eta=\chi(t/T)\) equal one on \([-T,T]\), zero off \((-2T,2T)\), with fixed smooth \(0\le\chi\le1\), and put \(W_T=\eta W\). These are simultaneous radial cutoffs tending to zero and infinity. For a compact field let \(Q(Z)=\operatorname{Re}\int (P_a Z)\overline{-DZ}\). Expand:
\[
 Q(W_T)-\operatorname{Re}\int \eta^2(P_aW)\overline{-DW}
 =-\operatorname{Re}\int \eta\eta'(P_aW)\overline W
   -\operatorname{Re}\int [P_a,\eta]W\,\overline{D(\eta W)}.   \tag{8}
\]
Both errors are supported on the two transition strips. In a fixed finite angular atlas, a mixed cylinder derivative of \(W\) of total order \(i\le m\) is bounded by \(C e^{at}\sum_{j=0}^{i}r^j|D_x^j u|\) with bounded coefficients; for \(a=0,i>0\) the sum starts at \(j=1\). This follows by induction: \(D=r\partial_r\), and every angular vector field differentiates \(u(r\theta)\) by a vector of size \(O(r)\), with bounded angular derivatives of its coefficient after the factor \(r\) is removed. Thus (5), using \(dt\,d\theta=r^{-N}dx\), bounds the squared \(H^m\) norms on the positive strip by \(C\sum_{2^j\gtrsim e^T}2^{-2j(h-a)}=o(1)\). For \(0<a<h\) the negative strip has norm squared \(O(e^{-2aT})\).

For clarity, the estimates also handle the high derivatives that appear superficially in (8). Each commutator term differentiates \(\eta\) at least once and differentiates \(W\) at most \(2m-1\) times. Its other factor has order at most 1. The first term on the right of (8) has orders \(2m,0\) or lower. In any product of orders \(i,j\) with \(i+j\le2m,\ i>m\), integrate \(i-m\) derivatives off the first factor. The second receives at most \(i-m\) and thus has order at most \(m\); derivatives hitting a coefficient, coordinate density, chart partition, or temporal cutoff only lower that order. All coefficient derivatives are uniformly bounded for \(T\ge1\); there remains at least one differentiated cutoff, so estimates use only the respective strip. There are no boundary fluxes: differentiated cutoffs vanish smoothly at both strip ends, and use a finite partition on the compact sphere. Cauchy–Schwarz bounds each product by the strip \(H^m\) norm squared. This proves convergence to zero on the positive strip, and also on the negative strip for \(a>0\).

At \(a=0\) the constant at the inner end must *not* be put in \(L^2\). On the negative strip \(W=u(0)+O(e^{-T})\), with every positive cylinder derivative through order \(2m\) of size \(O(e^{-T})\), by smoothness. The operator \(P_0\) kills constants. Consequently \(P_0 W=O(e^{-T})\), \([P_0,\eta]W=O(T^{-1})\), \(D(\eta W)=O(T^{-1}+e^{-T})\). Multiplication by the strip length \(T\) in (8) gives an \(O(T^{-1}+T e^{-T})\) error. This broad logarithmic cutoff avoids a spurious atom at the origin.

Multiply (6) by \(-\eta^2 DW\). Integration by parts in the potential gives \(\frac1p\int(b\eta^2+2\eta\eta')e^{bt}|W|^p\); its \(\eta'\) term tends to zero by integrability, and dominated convergence applies to the remainder. We have proved
\[
               \lim_{T\to\infty} Q(W_T)+
               \frac b p\int e^{bt}|W|^p=0.                   \tag{9}
\]
In particular positivity of the compact-test form suffices.

Take orthonormal spherical harmonics, of degree \(\ell\) and multiplicity index \(\nu\), and the unitary Fourier transform in \(t\). The eigenvalue of \(-\Delta_S\) is \(\lambda_\ell=\ell(\ell+N-2)\). The polynomial \(P_{a,\ell}(z)\) from (6) re-pairs its real linear roots as
\[
 P_{a,\ell}(ix)=\prod_{j=0}^{m-1}(A_j-ix)(B_j+ix)
 =\prod_{j=0}^{m-1}(s+A_j B_j-i d x),                       \tag{10}
\]
where \(s=x^2,\ A_j=\ell+a+2j,\ B_j=\ell+k-a+2j,\ d=k-2a\).
Indeed the negative root in each factor in (6) has its index reversed to pair with the corresponding positive root. For compact \(Z\), Plancherel gives
\[
 Q(Z)=\sum_{\ell,\nu}\int_{\mathbb R}
      \operatorname{Re}\{ ix P_{a,\ell}(ix)\}\,|\widehat Z_{\ell,\nu}(x)|^2 dx.
 \tag{11}
\]
The test need not have \(2m+1\) square-integrable derivatives. For smooth compact tests the leading self-adjoint order \(2m\) term times \(ix\) is imaginary. The real multiplier is bounded by \(C(1+x^2+\lambda_\ell)^m\), by expansion of (6) keeping only odd powers of \(ix\) before multiplication by \(ix\); its degree counting \(x\) as one and \(\lambda\) as two is at most \(2m\). Thus (11) extends as a quadratic form on \(H^m\); one can first smooth \(W_T\) on its compact support. For \(a>0\) the fields \(W_T\) converge in \(H^m\) by the estimates above. For \(a=0\), the positive angular harmonics are in \(H^m\) (subtract the spherical average, using the spherical Poincaré inequality for the zeroth norm); the radial mode has \(DW_0\in H^{m-1}\). In that mode the symbol has a factor \(s\); divide it out and apply Plancherel to \(DW_0\). The derivatives \(D(\eta W_0)\) converge in \(H^{m-1}\): at the inner end derivatives hitting the limiting constant have squared norm \(O(T^{-1})\), and all other discarded derivatives have vanishing tail norm. This gives the full-cylinder interpretation of (9) without transforming the nonintegrable constant as an \(L^2\) field.

## 4. The half-plane crossing and optimality

For \(x>0\) the argument of (10), followed continuously, is \(-\Phi_\ell\), where \(\Phi_\ell=\sum_j(\arg(A_j+ix)-\arg(B_j+ix))\). Its modulus \(\rho_\ell\) is strictly positive. For a multiplier \(eD+c\) the real symbol is
\[
             \rho_\ell(c\cos\Phi_\ell-e x\sin\Phi_\ell).        \tag{12}
\]
For \(0\le a<k/2\) each summand is positive and decreases with \(\ell\): its derivative in a continuous displacement of both endpoints is
\[
 -x/(A_j^2+x^2)+x/(B_j^2+x^2)<0.
\]
Consequently \(0<\Phi_\ell\le\Phi_0=\Phi_{m,k}\). For fixed \(x>0\) this radial phase is strictly increasing in \(k\), strictly increasing under adding a factor, and strictly decreasing in \(a\); indeed
\[
 \partial_a\Phi_{m,k}=-\sum_j\left[
       \frac{x}{(a+2j)^2+x^2}+\frac{x}{(k-a+2j)^2+x^2}\right]<0. \tag{13}
\]
The last derivative is valid even for negative \(a\) with the stated branch of the argument. For \(a>0\), the phase tends to zero at \(x=0,\infty\), uniformly for \(a\) in any compact subinterval of \((0,k/2)\); this follows directly from the arctangents or from the endpoint bounds on \(A_j,B_j\). The supremum is attained in the interior and is continuous in these parameters. If \(S(h)<\pi\), some \(0<a<h\) close to \(h\) has \(S(a)<\pi\); (12) for \(e=-1,c=0\) is nonnegative and (9) proves \(u=0\). This proves sufficiency.

If \(S(h)\ge\pi\), there is a positive frequency with \(\Phi_{m,k}(h,x)\ge\pi\). For **every** \(a<h\), (13) gives a strictly greater value than \(\pi\) at that frequency. At infinity the phase tends to zero regardless of the sign of \(a\). A compact-test nonnegative quadratic form would require (12) to be nonnegative at every frequency of every harmonic: test a fixed harmonic with \(T^{-1/2}\chi(t/T)e^{ixt}\) and let \(T\to\infty\) (or take its real and imaginary parts). Differentiation of the envelope supplies a factor \(T^{-1}\) on all errors; the limit is the symbol times a positive squared norm. First use \(x=0\) and a large \(\ell\) so all \(A_j,B_j>0\). This forces \(c\ge0\). At a radial crossing \(\Phi_0=\pi\), (12) is \(-\rho_0 c\); hence \(c=0\). But on the way from a phase greater than \(\pi\) back to zero there are phases just to either side of \(\pi\), forcing opposite signs for (12) whenever \(e\ne0\). For \(e=c=0\) the potential coefficient vanishes. This proves the claimed necessity without assuming an ansatz for the optimal \(\gamma\). It gives a genuine negative open frequency interval, and hence rational-frequency negative tests, for any nonzero proposed linear form in the obstructed regime (if \(c\ne0\), use the strictly negative test at one of the two sign checks).

At the critical power \(a=h\), a strict overshoot gives the same obstruction, even to mere nonnegativity of the linear part. A contact with \(\pi\) there forces \(c=0\), and then (7) vanishes. This does not rule out a rigidity proof using only a degenerate quadratic form and finer behavior at the ends. A related exact model explains the difficulty: at a crossing \(P_{h,0}(ix)=-\rho_0\), \(r^{-h}\cos(x\log r)\) solves \((-\Delta)^m v+\rho_0 r^{-2m}v=0\) on the *punctured* space. This is neither an entire solution nor the prescribed nonlinear potential.

**Dimension and exponent as variables.** For fixed \(m,k\) with a standard radial overshoot, there is a unique \(a_*\in(0,k/2)\) at which \(S(a_*)=\pi\). Indeed (13) and attainment give strict decrease on this interval. For small \(a>0\) an overshoot at a fixed standard frequency persists, and \(S(a)\to0\) at \(k/2\) (all \(A_j,B_j\) stay positive there). Thus in the supercritical regime (2) is exactly \(h>a_*\), or \(q<1+2m/a_*\). If the standard maximum is below \(\pi\), all exponents pass. For fixed \(m\ge3\) and fixed \(h>0\), the maximum is strictly increasing in \(k>2h\), begins at zero and eventually exceeds \(\pi\) (set \(x=\sqrt{k}\) and let \(k\to\infty\)). There is a unique *real* contact in \(k\), with the supercritical integers strictly below it admissible. Together with the critical and subcritical energy cases this specifies an exact dimension window for every exponent, not a finite numerical sweep.

**An explicit region in every dimension.** The maximum over \(x\) of \(\arg(A+ix)-\arg(B+ix)\), \(0<A<B\), occurs at \(x=\sqrt{AB}\) and equals \(\arcsin((B-A)/(B+A))\), by differentiation. At the radial harmonic the first term is maximal and the others have strictly smaller maxima. For \(m\ge3\) this gives the sufficient, endpoint-inclusive bound
\[
 q\ \le\ 1+\frac{4m}{k(1-\sin(\pi/m))}\qquad(k>0).           \tag{14}
\]
In fact in the supercritical range \(0<h<k/2\), (14) says \(m\arcsin((k-2h)/k)\le\pi\); the strict improvement from \(j\ge1\) gives (2) even at equality. This covers an interval beyond the energy exponent for every dimension. Its leading high-dimensional coefficient is optimal for this family. For fixed \(0<\tau<1/2\), set \(a=k\tau\). The upper estimate gives \(S\le m\arcsin(1-2\tau)\); evaluating all \(m\) terms at \(x=k\sqrt{\tau(1-\tau)}\) gives this same limit since \(2j/k\to0\). Sandwiching the contact between any two fixed \(\tau\)'s on opposite sides yields
\[
             a_*(k)/k\longrightarrow (1-\sin(\pi/m))/2 .
\]

## 5. Exact finite verification for all orders

For radial tests set \(R_0=1,H_0=0\), \(b_j=(a+2j)(k-a+2j)\), and iterate
\[
 R_{j+1}=(s+b_j)R_j-d^2sH_j,\qquad H_{j+1}=R_j+(s+b_j)H_j.
 \tag{15}
\]
Then \(P_{a,0}(ix)=R_m-i d x H_m\) and the centered symbol is \(d s H_m\). At \(0<a<k/2\), \(H_m(0)>0\), the leading coefficient is \(m\), and positive real zeros of \(H_m\) are precisely the frequencies squared at which some integral multiple of \(\pi\) is reached. By continuity from the high-frequency end, (2) is equivalent to \(H_m(s)>0\) for all \(s>0\) at \(a=h\). This allows an exact polynomial test (and a terminating integer dimension search) for any rational exponent. For *fixed* \(a<h\), a tangency with \(\pi\) but no overshoot is allowed for nonnegativity; the strict test at \(h\) already accounts for that distinction. The proofs in this paper are self-contained and do not depend on external software; an accompanying pure-standard-library script `verify_dambrosio_mitidieri_2612_36858_polyharmonic_liouville.py` reproduces every finite Sturm chain, negative rational witness, and cutoff window tabulated below.

For \(a=0\) it suffices to certify the following seven maximal finite positive corners. Each row gives the Sturm variations at \(0^+\) and \(+\infty\) for the degree \(m-1\) polynomial \(H_m\); in every case the last nonzero remainder is constant and \(H_m(0)>0\).

| \(m,k\) | \(3,24\) | \(4,13\) | \(5,9\) | \(6,8\) | \(8,7\) | \(12,6\) | \(28,5\) |
|---|---|---|---|---|---|---|---|
| \(V(0^+),V(+\infty)\) | 1,1 | 1,1 | 1,1 | 1,1 | 1,1 | 1,1 | 1,1 |
| number of chain elements | 3 | 4 | 5 | 6 | 8 | 12 | 28 |

For reproducibility, the following integer pseudocode specifies the complete finite certificate. Polynomials are coefficient vectors in increasing degree. Evaluation at \(0^+\) means the sign of the first nonzero coefficient; evaluation at \(+\infty\) means the sign of the last. Sign variations omit zero entries.
~~~
form H by (15) at a=0
A = H; B = derivative(H); chain = [A,B]
while degree(B)>0:
    U = A
    while U != 0 and degree(U)>=degree(B):
        v = leading(B); c = leading(U)*sign(v)
        U = abs(v)*U - c*s^(degree(U)-degree(B))*B
        trim zeros at the high end
        if U != 0: divide U by the positive gcd of its integer coefficients
    require U != 0
    append -U to chain; A,B = B,-U
count changes of the two endpoint sign sequences
~~~
Only positive factors are removed in forming the pseudo-remainder, so this is precisely Sturm's rule. For the general rational-parameter routine first clear denominators by a positive common multiple; if a remainder is zero, stop at the gcd (Sturm's distinct-root count still applies away from endpoint roots). The table implies \(H_m>0\) on the positive ray. Since the phase tends to zero at infinity, \(\Phi_0<\pi\) everywhere. The endpoint limits are \(\pi/2\) at zero and zero at infinity, so the maximum stays strictly below \(\pi\).

At \(k=4\) write \(\alpha_j=\arg(2j+ix)\). The sum telescopes to \(\alpha_0+\alpha_1-\alpha_m-\alpha_{m+1}<\pi\) for every \(m\ge2\). It also stays strictly below \(\pi\) in supremum for each fixed \(m\) by the endpoint limits. Monotonicity covers all \(0<k\le4\). For \(m=1\) each angle is less than \(\pi/2\); for \(m=2\) the sum is always less than \(\pi\) for finite \(k>0\), again with endpoint limits at most \(\pi/2\). These are also consistent with the lower-order literature.

In the opposite direction the eight minimal failed corners below have strictly negative centered symbol \(k x^2 H_m(x^2)\) at the indicated rational \(x\). These signs follow just by substituting \(s=x^2\) in the two scalar recurrences (15), starting at \((1,0)\).

| \(m\) | 3 | 4 | 5 | 6 | 7 | 9 | 13 | 29 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(k\) | 25 | 14 | 10 | 9 | 8 | 7 | 6 | 5 |
| \(x\) | 7 | 6 | \(17/3\) | 6 | 6 | 6 | 7 | 9 |

For example the first three values are \(-610050\), \(-99864576\), and \(-15404952049150/59049\) (note that for \((m,k)=(5,10)\), i.e. \(N=20\), the integer frequency \(x=6\) already yields the negative crossing \(-49\,766\,400\) in Newton's linear phase geometry [Zenodo `10.5281/zenodo.24540688`]). Each sign gives \(\Phi_0>\pi\). Increasing \(m\) or \(k\) preserves an overshoot at that same frequency; the *numeric sign at that particular frequency* need not persist if the phase winds further. By continuity from infinity there is always some open interval with negative centered symbol. If an explicit rational point for any larger integer pair is desired, enumerate the positive rationals by increasing numerator-plus-denominator and evaluate (15), stopping at the first strict negative value; the open interval proves termination. Conversely decreasing \(m\) or \(k\) preserves every positive corner's phase bound. The two finite staircases and the telescoping tail cover all positive integers \(k\) for every \(m\ge3\), proving Theorem 2. Strict overshoots persist at small positive \(a=h\) and thus exclude all-exponent coverage by the larger affine class beyond the same staircase.

## 6. The sixth-order formula and dimension 31

For \(m=3\), put \(t_0=a(k-a)\) (not logarithmic time), \(\lambda=\ell(\ell+k+4)\). A direct multiplication gives
\[
 H_3=3s^2+B_\ell s+C_\ell,\quad
 B_\ell=6\lambda+10t_0-k^2+12k+40,
\]
\[
 C_\ell=3\lambda^2+[12(k+2)+6t_0]\lambda+
          3t_0^2+(12k+40)t_0+8(k+2)(k+4).
\]
One check is to set \(b_j=A_jB_j\). The imaginary part of three factors in (10), after division by \(-d x\), is \(\sum_{i<j}(s+b_i)(s+b_j)-d^2s\). Expansion gives precisely these coefficients, including the \(10t_0\) term. In particular at \(a=0\) the result is the stipulated sixth-order starting symbol. At \(a=h<k/2\), \(C_0>0\) and the strict criterion (2) is simply
\[
                 B_0\ge0 \quad\hbox{or}\quad 12C_0>B_0^2.     \tag{16}
\]
Indeed if \(B_0<0\), the minimum on the positive ray occurs at \(s=-B_0/6\).

At \(k=25\) let \(t_*=a_*(25-a_*)\). The contact is the **smaller** positive root of
\[
         -64t_*^2+9780t_*-6057=0,\qquad 0<a_*<25/2.
\]
Here \(B_0=10t_0-285<0\) at the first root; the other discriminant zero is irrelevant. The exact exponent supremum is \(q_*=1+6/a_*\); the existence of the weights, not the PDE itself, has a strict endpoint there. For \(a=1/40\), \(12C_0-B_0^2=977499/40000>0\). By continuity a slightly smaller \(a\) works, so in dimension 31 even \(q=241\) is covered. At \(h=6/241\), corresponding to \(q=242\), the margin is \(-2255307201/3373402561\), and the centered symbol at \(x=681/100,\ell=0\) is already strictly negative. All smaller admissible powers overshoot by (13). Together these give \(241<q_*<242\) without needing rounded roots.

The following dimensions are exact maxima **for this method** at the stated exponents; in each case evaluate (16) at \(k=N-6\) and at the next integer. Monotonicity in Section 4 covers all smaller/larger dimensions. The conclusion that the PDE has no nonzero classical entire solution is unconditional in the passing range.

| \(q\) | 2 | 3 | 4 | 5 | 7 | 11 | 17 | 25 | 51 | 101 | 241 | 242 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| maximum \(N\) | 121 | 76 | 61 | 53 | 45 | 39 | 36 | 34 | 32 | 31 | 31 | 30 |

The all-order test gives the following further exact examples; entries are largest certified \(N\). No additional hypothesis is put on the solutions.

| \(m\) | \(q=2\) | \(q=3\) | \(q=5\) |
|---:|---:|---:|---:|
| 4 | 76 | 49 | 35 |
| 5 | 69 | 45 | 32 |
| 8 | 76 | 50 | 36 |
| 13 | 101 | 67 | 49 |

## 7. Why an odd higher derivative is not a free improvement

Even with a constant nonlinear weight, \(\int f(w) w'''=\frac12\int f''(w)(w')^3\), when \(f\) is smooth and \(w\) compactly supported. Take \(q=3\), \(f(w)=w^3\). Choose a smooth monotone rise \(\psi\) from 0 to 1 on \([0,1]\), constant to infinite order at the ends, and follow it by its reversed copy on an interval of length \(L\ne1\), extended by zero on the outside. The integral equals \(3(1-L^{-2})\int_0^1\psi(\psi')^3\), with either sign possible. This persists with any fixed positive exponential weight \(e^{bt}\): dilate the test into a small interval about a fixed time, factor out the positive scale and apply dominated convergence in the rescaled variable. Angular derivatives do nothing to this radial countertest. Thus a third derivative cannot simply be added on the premise that its nonlinear pairing has a prescribed sign. This does not classify all nonlocal multipliers or all combinations of higher derivatives.

## 8. Scope

The proofs establish a classical real-valued Liouville theorem in the stated windows. The sharp boundaries are sharp *multiplicative power and dilation symbol* boundaries with the two-sided energy cutoff specified in Theorem 1. Outside those windows the supercritical sign-changing conjecture is not resolved here. Neither an annular negative quadratic-form test nor the punctured linear inverse-power model gives a counterexample to the nonlinear conjecture. No distributional higher-order theorem, published acceptance, exhaustive novelty certification, or global solution of the conjecture is asserted.

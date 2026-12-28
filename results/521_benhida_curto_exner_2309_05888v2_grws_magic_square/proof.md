# Which quantity is interpolated? A classification of geometrically regular shifts

**Abstract.** For a geometrically regular unilateral shift, the words “weights” and “squared weights” lead to different Bernstein interpolation problems. The squared-weight classification is due to Salazar. For the weights themselves, in the increasing case the exact condition is \(N+3D\le0\), not \(D\le0\). More generally we determine the exact interval of powers \(0<\theta\le1\) of the squared weights that admit a Bernstein interpolant; while the nonpositive region \(N<D\le0\) is inherited by composition with \(u\mapsto u^\theta\), the mixed-sign threshold \((1-\theta)N+(1+\theta)D\le0\) for \(D>0\) and its sharp exclusions are new. Alongside this distinction we give a single boundary-inclusive table for subnormality, moment infinite divisibility, and complete hyperexpansivity. A signed logarithmic moment expansion decides infinite divisibility; for complete hyperexpansivity, while the affirmative region is due to Benhida, Curto and Exner and the exclusion region follows in two lines from their published Berger-type charges, we provide a direct certificate via a single two-by-two minor of the unscaled moment increments. These arguments complete the contextually supported squared-weight classification of Conjecture 1.3 of Benhida, Curto and Exner, while its first assertion, with its displayed symbol \(\alpha\) read literally, has counterexamples.

## 1. Statement and provenance

Fix \(p>1\), put \(q=p^{-1}\), and intersect all parameter sets below with \(S=(-1,1)^2\). Write
\[
 w_n=\alpha_n^2=\frac{1+Nq^n}{1+Dq^n},\quad
 T e_n=\alpha_n e_{n+1},\quad \gamma_0=1,\quad \gamma_{n+1}=w_n\gamma_n .
\]
An interpolant here agrees at every \(n\ge0\), with the value at zero understood as the right limit. A Bernstein function is nonnegative and has completely monotone derivative; no *complete Bernstein function* hypothesis is imposed. A shift is subnormal (SN) if it has a normal extension; it is moment infinitely divisible (MID) if the shift with weights \(\alpha_n^s\) is subnormal for every real \(s>0\). Write CHE for completely hyperexpansive.

**Theorem 1 (whole square).** All four properties below hold on \(N=D\). Off that diagonal the necessary and sufficient conditions are:

| Property | Parameter condition |
|---|---|
| Bernstein interpolation of \(w\) | \(N<D\le0\) |
| MID | \(N<D\) and \(N+D\le0\) |
| SN | \(N<D\) and either \(N\le0\), or \(N>0\) and \(D=p^kN\) for an integer \(k\ge1\) |
| CHE | \(D<N\) and \(pN\le D\) |

**Theorem 2 (powers and the literal reading).** Let \(0<\theta\le1\). The sequence \(w_n^\theta\) has a Bernstein interpolant exactly when
\[
 N=D\quad\text{or}\quad
 N<D\ \text{ and }\ (1-\theta)N+(1+\theta)D\le0 .
\]
In the region \(N<D\le0\), sufficiency for all \(0<\theta\le1\) is already inherited from the \(\theta=1\) interpolant by composition with the Bernstein function \(u\mapsto u^\theta\) (cf. [11, proof of Thm. 2.4] and [12, Cor. 3]); the nontrivial new regime is the mixed-sign half \(D>0\) with its sharp critical line and exact exclusions. In particular, the criterion for \(\alpha_n\), not its square, is \(N=D\) or \(N<D,\ N+3D\le0\). For example \(N=-3/5,\ D=1/5\) (on the threshold) and \(N=-4/5,\ D=1/5\) (strictly inside) belong to Sector II but not Sector I, for every \(p>1\). Their **weights** have a Bernstein interpolant, whereas their **squared weights** do not.

In [1, Thm. 1.2] the diagonal, the positive assertions in I, II, III and VIIIA, the positive-quadrant finite-atomic rays, and—via [1, Thm. 1.2(5)]—the failure of MID off the diagonal in the relatively closed sector IV (which already covers the positive \(D\)-axis, also recorded explicitly in [4]) are established. In [1, Thm. 1.5] every open strip between adjacent positive resonance rays is already separated by its exact degree of hyponormality; in particular failure of subnormality there is not new. The notation of [1] is not completely uniform: [1, Thm. 1.2(2),(3)] refer to squared weights in prose while printing the symbol \(\alpha\), and [1, Thm. 1.2] and [1, Conj. 1.3] immediately define \(\alpha_n\) via a square root, whereas [1, Cor. 2.6] explicitly prints \(\alpha^2\) and the discussion at the end of Sect. 2.1 treats the squared weights. Reading [1, Conj. 1.3(1)] as referring to squared weights is therefore a contextually supported interpretation rather than verified author intent. Under that squared-weight interpretation, part (1) is precisely a case of Salazar [2, Thm. 7.1], including its signed-atom obstruction, and is not a new conclusion here. Theorem 2 distinguishes the literal and squared-weight readings rather than silently changing the symbol.

Part (2) needs no new proof of subnormality; what needs to be settled is the universal failure of MID throughout III away from the II/III boundary (extending the negative verdict in IV from [1, Thm. 1.2(5)] and [4]). Part (3) likewise rests on substantial known structure. Specifically, the affirmative CHE region VIIIA is [1, Thm. 2.10], and the signed masses used below are the Berger-type charges of [1,3]; as noted explicitly in Section 6, the CHE exclusion for \(D<pN\) is already a two-line consequence of the published charge formulas of [3] (independent of [3]'s distinct scaled conditional positive definiteness results). Our contribution in Section 6 is a direct necessary-and-sufficient certificate using a single \(2\times2\) minor of the unscaled moment increments. A later repository description [5] states the same positive-parameter resonance condition even for positive integer powers, but the repository record was removed; no argument here depends on that unverified claim. We make no priority claim for the preexisting classifications or the signed-measure method.

## 2. Sequence tests and uniqueness

Use \(E u_n=u_{n+1}\), \(\nabla=I-E\), \(\Delta=E-I\). A sequence is completely monotone if \(\nabla^j u_n\ge0\) for all \(j,n\ge0\). By Hausdorff's theorem [6], this is equivalent to being the moment sequence of a finite positive measure on \([0,1]\). Two finite signed measures there with the same moments agree: they integrate polynomials identically, hence all continuous functions by uniform approximation. Thus **one strictly negative mass at a distinct support point suffices** to exclude a positive representing measure. Possible accumulation of the support at zero does not affect uniqueness.

The classical Berger criterion identifies the moments of a subnormal weighted shift with the moments of a probability on \([0,\|T\|^2]\); see [1, Sect. 1.1] and [7]. Here \(\gamma_n\) converges to a finite positive number, since \(\sum_n |w_n-1|<\infty\) and all \(w_n>0\). Any positive representing measure is therefore carried on \([0,1]\): positive mass on \([1+\varepsilon,\infty)\) would force unbounded moments. This observation also applies to every fixed positive power of the moments.

For CHE the operator inequalities are \(\sum_{j=0}^k(-1)^j {k\choose j}T^{*j}T^j\le0\), \(k\ge1\). These operators are diagonal here, with \(n\)-th entry \(\nabla^k\gamma_n/\gamma_n\). Thus CHE is equivalent to complete monotonicity of \(h=\Delta\gamma\). This is the standard alternating-sequence criterion in the hyperexpansivity theory of Athavale and the analytic-operator setting of Aleman; see [1,3,8]. It differs from the positivity test for \(\gamma\).

For the Bernstein interpolation tests we use the following bounded form. If a nonnegative Bernstein function \(F\) interpolates positive data tending to 1, it is increasing and its limit at infinity is 1. Hence \(1-F\) is completely monotone (including order zero). Restriction to the integers yields a positive Hausdorff moment sequence: derivative signs give the finite difference signs by repeated integration, or one may sample the Laplace representation [9]. Endpoint zero follows by a right limit. Conversely, in all positive cases below one has explicit convergent sums \(1-F(x)=\sum_{m\ge1}d_m q^{mx}\) with \(d_m\ge0\) and \(1-\sum_m d_m>0\). These give nonnegative Bernstein interpolants on \([0,\infty)\). We do **not** treat an arbitrary abstract Hausdorff mass at zero as if it were a finite Laplace frequency continuous at the origin.

## 3. Interpolation and its dependence on the power

For \(N=D\) take \(F=1\). If \(N>D\), \(w_n\), and therefore \(w_n^\theta\), strictly decreases and has no Bernstein interpolant. Suppose \(N<D\). For the square itself,
\[
 1-w_n=\sum_{m\ge1}(D-N)(-D)^{m-1}q^{mn}.
\]
The series is absolutely summable at \(n=0\). If \(D>0\) the mass at \(q^2\) is negative; if \(D\le0\) the explicit rational function of \(q^x\) interpolates. This is the bounded-deficit version of [2, Thm. 7.1]; that theorem uses increments, multiplying each mass by \(1-q^m>0\).

For the fractional-power classification put \(H(t)=((1+Nt)/(1+Dt))^\theta\), using the branch real and positive at zero. All series used below have radius greater than one, since \(|N|,|D|<1\) (a zero parameter imposes no radius constraint). Write \(1-H(t)=\sum_{m\ge1}d_m t^m\). Direct differentiation gives
\[
 -H'(t)=\theta(D-N)(1+Nt)^{-(1-\theta)}(1+Dt)^{-(1+\theta)}.
\]
In particular
\[
 d_1=\theta(D-N),\qquad
 d_2=-\frac{\theta(D-N)}2\big((1-\theta)N+(1+\theta)D\big).
\]
If the inequality in Theorem 2 fails, \(d_2<0\); the unique signed measure for \(1-w_n^\theta\) places this mass at \(q^2\). No other interpolating function can repair it.

For sufficiency, note first that when \(D\le0\) the positive conclusion for every \(0<\theta\le1\) already follows by composing the \(\theta=1\) Bernstein interpolant \(x\mapsto(1+Nq^x)/(1+Dq^x)\) with the Bernstein function \(u\mapsto u^\theta\) (and, more generally, admissible exponents are downward closed by the same composition; compare the analogous sequence-level preservation of complete alternation under powers in \([0,1]\) used in [11, proof of Thm. 2.4], citing [12, Cor. 3]). Directly in power-series form, which also captures the genuinely new mixed-sign regime \(D>0\), the logarithm of \(-H'/[\theta(D-N)]\) has coefficient
\[
 \frac{(1-\theta)(-N)^j+(1+\theta)(-D)^j}{j}
\]
at \(t^j\). If \(D\le0\), both bases are nonnegative. If \(D>0\), the stated inequality forces \(\theta<1,\ A=-N\ge D\) and \((1-\theta)A\ge(1+\theta)D\); multiplying by \(A^{j-1}\ge D^{j-1}\) proves the required sign for every odd \(j\), while the even ones are nonnegative. Exponentiating a power series with zero constant term and nonnegative coefficients preserves nonnegativity of all coefficients. Thus \(-H'(t)\), and by integration \(1-H(t)\), have nonnegative coefficients. Substitution \(t=q^x\) gives the claimed interpolant. Absolute convergence on a larger disk justifies termwise differentiation, including at \(x=0\). This proves Theorem 2. In particular, when \(D>0\) and \(N<D\), the admissible exponents in \((0,1]\) are exactly those not exceeding \(-(N+D)/(D-N)\). At the upper-left boundary \(N=-D<0\) this interval is empty although MID still holds. Interpolation of positive powers and subnormality of the shifts obtained by taking powers are distinct questions. On the threshold \(d_2=0\) the positive conclusion still applies; rejecting that ray gives the wrong answer for the displayed square root.

## 4. Infinite divisibility

In the contractive region \(N<D\), put \(b_n=-\log w_n\). If \(T\) is MID, then for each \(s>0\), \(\gamma^s\) has nonnegative Hausdorff differences. At every positive order the difference of the constant 1 vanishes. Dividing by \(s\) and passing to \(s\downarrow0\) in each finite sum gives \(\nabla^k\log\gamma_n\ge0\) for \(k\ge1\). Since \(b=\nabla\log\gamma\), \(b\) must be completely monotone. This is the necessity direction of the contractive log-weight criterion in [10].

Here the logarithmic series gives a particularly simple exact test:
\[
 b_n=\sum_{m\ge1} B_m q^{mn},\qquad B_m=\frac{(-N)^m-(-D)^m}{m}.
\]
Absolute summability is immediate. The odd-index coefficients are positive because \(-N>-D\). All even-index coefficients are nonnegative precisely when \(|N|\ge|D|\), equivalently \(N+D\le0\) under \(N<D\). In particular \(B_2=(N^2-D^2)/2<0\) on the other side, including \(N=0<D\). Hausdorff uniqueness excludes MID there; positivity of low-order numerical differences could not prove otherwise.

For clarity, sufficiency can also be seen without invoking [10]. If \(B_m\ge0\), put \(L_m=B_m/(1-q^m)\); their sum \(L\) is finite. Summing \(-b_j\) from \(j=0\) to \(n-1\) yields \(\log\gamma_n=\sum_m L_m(q^{mn}-1)\). For \(s>0\), take the finite positive measure \(\lambda=\sum_m L_m\delta_{q^m}\) and the probability
\[
 e^{-sL}\sum_{r=0}^{\infty}\frac{s^r}{r!}\lambda^{\diamond r},
\]
where \(\diamond\) denotes multiplicative convolution and \(\lambda^{\diamond0}=\delta_1\). Its moments are \(\gamma_n^s\); normalization follows by the exponential series. This proves MID, including equality \(D=-N\) on the upper-left ray, where all even coefficients vanish. For \(N>D\), failure of hyponormality below rules out even \(s=1\).

## 5. Subnormality and resonances

Define the recurrence factors (multipliers) \(m_j=(Dq^{j-1}-N)/(1-q^j)\) for \(j\ge1\), and their unnormalised prefix-product masses \(c_0=1\) and
\[
 c_j=\prod_{i=1}^{j} m_i = c_{j-1} m_j \quad(j\ge1),\qquad C(t)=\sum_{j\ge0}c_jt^j .
\]
Here \(m_j\) are the recurrence multipliers of [1, Prop. 2.7] and \(c_j\) are the corresponding unnormalised signed masses (extended beyond the positive cone as in [3]). If the series terminates at some zero factor \(m_{k+1}=0\), then \(c_j=0\) for all \(j>k\) (so later quotients \(c_j/c_{j-1}\) are undefined and \(C\) is a polynomial). Otherwise no factor vanishes and \(|c_j/c_{j-1}|=|m_j|\to|N|<1\), so in either case \(C\) is analytic on a disk containing \([0,1]\). Coefficient comparison gives \((1+Dt)C(qt)=(1+Nt)C(t)\). Iterating, using \(C(0)=1\), gives \(C(1)=\prod_{i\ge0}(1+Dq^i)/(1+Nq^i)>0\). Thus
\[
 \gamma_n=C(q^n)/C(1),\qquad
 \mu=C(1)^{-1}\sum_{j\ge0} c_j\delta_{q^j}.
\]
This finite signed measure is the unique possible Berger measure. In the contractive half \(N<D\), if \(N\le0\) every numerator is positive: for \(D\ge0\) this is immediate, and if \(D<0\), \(Dq^{j-1}\ge D>N\). This gives SN on I--III, including the axis \(N=0<D\), as already known.

If \(0<N<D\) and \(D=p^kN\), \(k\ge1\), then \(c_0,\ldots,c_k>0\), \(c_{k+1}=c_{k+2}=\cdots=0\). There are exactly \(k+1\) atoms. Otherwise let \(k\ge1\) satisfy \(p^{k-1}N<D<p^kN\). Then \(c_0,\ldots,c_k>0\) but \(c_{k+1}<0\); determinacy forbids SN. More sharply, [1, Thm. 1.5] proves \(k\)- but not \((k+1)\)-hyponormality on that open strip. A universal three-by-three certificate here would be false: strips with \(k\ge2\) pass the two-hyponormality test.

For an explicit low-order check, let \(H_r(n)=(\gamma_{n+i+j})_{0\le i,j<r}\), \(x=p^n\). Direct expansion (also [1, Lem. 2.15, Eq. (10)]) gives
\[
 \frac{\det H_3(n)}{\gamma_n^3}=
 \frac{p^2x^3(p-1)^2(p^2-1)(D-N)^2(D-pN)(N+x)^2(N+px)}
 {(D+x)^3(D+px)^3(D+p^2x)^2(D+p^3x)} .
\]
Thus the first open IV strip already fails at size three, the boundary \(D=pN>0\) has determinant zero and rank two, and the higher strips need larger matrices.

If \(D<N\), then \(w_{n+1}-w_n=(D-N)(1-q)q^n/[(1+Dq^n)(1+Dq^{n+1})]<0\). The Hankel minor \(\gamma_n\gamma_{n+2}-\gamma_{n+1}^2=\gamma_n^2w_n(w_{n+1}-w_n)\) is negative. The shift is not even hyponormal, hence neither SN nor MID. On the diagonal \(\gamma_n=1\) and the measure is \(\delta_1\), irrespective of the sign of \(N\).

## 6. Complete hyperexpansivity: prior charge implication and a single-minor certificate

If \(N<D\) then \(h_n=\gamma_n(w_n-1)<0\); CHE fails at order one. If \(N=D\) then \(h=0\); CHE holds. Now suppose \(N>D\), so \(h_n>0\).

We first record that the full CHE parameter classification is already implicit in [1, Thm. 2.10] together with the published Berger-type charges of [3, Introduction and Sect. 3.1]. Specifically, passing from \(\gamma\) to \(h=\Delta\gamma\) multiplies the signed charge \(\mu=C(1)^{-1}\sum_{j\ge0}c_j\delta_{q^j}\) of Section 5 by \(t-1\), placing mass \((q^j-1)c_j/C(1)\) at \(q^j\) for \(j\ge1\) (and \(0\) at \(1\)). When \(N>D\), one has \(c_1=(D-N)/(1-q)<0\), while for \(D<pN\) one has \(qD-N<0\) and hence
\[
 c_2=\frac{(D-N)(qD-N)}{(1-q)(1-q^2)}>0,
\]
so the mass \((q^2-1)c_2/C(1)\) of the increment charge at \(q^2\) is strictly negative (including when the charge terminates at some higher index); Hausdorff uniqueness immediately excludes CHE. Conversely, if \(pN\le D<N\), then \(D<0\), every factor \(m_j\) for \(j\ge2\) is nonnegative (vanishing at \(j=2\) when \(D=pN\)), so all nonconstant masses \(c_j\) (\(j\ge1\)) are nonpositive and \((q^j-1)c_j\ge0\), recovering the affirmative VIIIA region of [1, Thm. 2.10].

To give a self-contained exclusion certificate that avoids Berger-type charges and acts directly on the unscaled moment increments \(h=\Delta\gamma\), observe via the ratio simplification (also used for sufficiency in [1, Thm. 2.10]) that
\[
 r_n=\frac{h_{n+1}}{h_n}
   =q\,\frac{1+Nq^n}{1+Dq^{n+1}},\qquad
 r_{n+1}-r_n
   =\frac{q(1-q)q^n(qD-N)}{(1+Dq^{n+1})(1+Dq^{n+2})}.
\]
If \(h\) is a positive Hausdorff moment sequence its two-by-two Hankel minors must be nonnegative by Cauchy--Schwarz. But \(h_nh_{n+2}-h_{n+1}^2=h_n^2r_n(r_{n+1}-r_n)\). This single unscaled increment minor excludes **every** point with \(D<pN\), including the nonnegative \(N\) part of the strict lower half, without appealing to signed charges or undetermined higher differences.

Conversely, \(pN\le D<N\) forces \(N<0\) and \(N\le qD<0\). The normalized sequence \(h_n/h_0\) is \(q^n\) times the moment sequence for parameters \((N,qD)\), by the ratio identity. That sequence is a Hausdorff moment sequence by Section 5 (or is identically one at equality). Pushing its measure forward under \(t\mapsto qt\) and multiplying by \(h_0\) represents \(h\), recovering [1, Thm. 2.10] including the boundary \(D=pN<0\) where \(h_n=h_0q^n\). The reciprocal-weight connection alone would not prove this converse classification. Theorem 1 follows.

## 7. Reading the diagram without edge conventions

All sectors in [1, Fig. 1] are **relatively closed** in \(S\). In the table, diagonal points are omitted from the last column; each of them has all four properties, and is included in every sector whose defining inequalities it satisfies. B denotes squared-weight Bernstein interpolation. Properties not listed in a row are absent; conditions following a property qualify only that property.

| Sector | Closed inequalities in \(S\) | Off-diagonal properties |
|---|---|---|
| I | \(N\le D\le0\) | B, MID, SN |
| II | \(0\le D\le -N\) | B only at \(D=0\); MID, SN everywhere |
| III | \(0\le -N\le D\) | MID only at \(D=-N\); SN everywhere |
| IV | \(0\le N\le D\) | SN only at \(N=0\) or \(D=p^kN,\ k\ge1\) |
| V | \(0\le D\le N\) | none |
| VI | \(0\le -D\le N\) | none |
| VII | \(0\le N\le -D\) | none |
| VIII | \(D\le N\le0\) | CHE only at \(pN\le D\) |
| VIIIA | \(pN\le D\le N\le0\) | CHE |

For emphasis, all points of \(D=N\), including the common vertex \((0,0)\), yield the same isometric shift. On \(D=0,N<0\) the answer is B, MID, SN; on \(D=0,N>0\) there is none. On \(N=0,D>0\) only SN holds (infinitely many positive atoms; failure of MID there is already covered by [1, Thm. 1.2(5)] on the closed sector IV as well as explicitly noted in [4]); on \(N=0,D<0\) none holds. On \(D=-N>0\) the answer is MID and SN; on \(D=-N<0\) none. On the positive rays \(D=p^kN,\ k\ge1\), only SN holds; on the negative rays with the same equation, \(k=1\) gives only CHE, and \(k\ge2\) gives none. No edge of the closed ambient square, in particular no corner at \((\pm1,\pm1)\), is in the problem. Within II, the additional literal-weight ray \(D=-N/3\) belongs on the affirmative side of Theorem 2 and is not a sector boundary of [1, Fig. 1].

As small exact illustrations take \(p=2\). At \((N,D)=(1/2,2/3)\) the leading two- and three-dimensional moment determinants are respectively \(27/800\) and \(-19683/521830400\). At \((-1/3,-3/4)\) the leading moment and increment two-by-two determinants are \(-32/9\) and \(-32/1053\). At \((-3/4,1/2)\), \(\nabla^4(1-w)_0=-7/561\); at \((-1/2,1/8)\), \(\nabla^6(1-w)_0=-6534920/13781735253\), even though the literal weights interpolate. For \(N=0,D=3/4\),
\[
 \exp\{\nabla^5(-\log w)_0\}
 =\frac{8277706487337664709707}{8314136012552412109375}<1.
\]
These are certificates at representative points; it is the signed measures and the exact sign identities, not finite testing, that establish the universal statements.

## References

1. C. Benhida, R. E. Curto and G. R. Exner, *Geometrically regular weighted shifts*, RACSAM **119**, 54 (2025), [journal](https://doi.org/10.1007/s13398-025-01719-y); theorem numbers and notation follow [arXiv:2309.05888v2](https://arxiv.org/abs/2309.05888v2).
2. D. S. P. Salazar, *Determinacy Witnesses in the Completely Monotone--Stieltjes--Bernstein Hierarchy*, [arXiv:2607.09868](https://arxiv.org/abs/2607.09868), Theorem 7.1 (2026).
3. C. Benhida, R. E. Curto and G. R. Exner, *Signed representing measures (Berger-type charges) in subnormality and related properties of weighted shifts*, Results Math. **81**, 17 (2026), [journal](https://doi.org/10.1007/s00025-025-02574-4), [preprint](https://arxiv.org/abs/2405.15000).
4. C. Benhida, R. E. Curto and G. R. Exner, *MID and subnormal safe quotients for geometrically regular weighted shifts*, J. Math. Anal. Appl. **538**, 128443 (2024), [journal](https://doi.org/10.1016/j.jmaa.2024.128443), [preprint](https://arxiv.org/abs/2312.06390).
5. Z. He, *Schur squares in the nonexceptional H-Toeplitz family are never subnormal*, metadata description indexed by [DataCite](https://api.datacite.org/dois/10.5281/zenodo.24800442); [version tombstone](https://zenodo.org/api/records/24800443) (2026). The deposition is no longer available.
6. F. Hausdorff, *Summationsmethoden und Momentfolgen*, I and II, Math. Z. **9** (1921), 74--109, 280--299; see also C. Berg, J. P. R. Christensen and P. Ressel, *Harmonic Analysis on Semigroups*, Springer, 1984.
7. R. Gellar and L. J. Wallen, *Subnormal weighted shifts and the Halmos--Bram criterion*, Proc. Japan Acad. **46** (1970), 375--378; R. E. Curto, *Quadratically hyponormal weighted shifts*, Integral Equations Operator Theory **13** (1990), 49--66.
8. A. Athavale, *On completely hyperexpansive operators*, Proc. Amer. Math. Soc. **124** (1996), 3745--3752; A. Aleman, *The multiplication operator on Hilbert spaces of analytic functions*, Hagen (1993). For the related but different CPD problem see Z. J. Jabłoński, I. B. Jung, E. Y. Lee and J. Stochel, *Conditionally positive definite unilateral weighted shifts*, Linear Algebra Appl. **671** (2023), 1--37.
9. R. L. Schilling, R. Song and Z. Vondraček, *Bernstein Functions: Theory and Applications*, 2nd ed., de Gruyter, 2012, [DOI](https://doi.org/10.1515/9783110269338).
10. C. Benhida, R. E. Curto and G. R. Exner, *Moment infinitely divisible weighted shifts*, Complex Anal. Oper. Theory **13** (2019), 241--255, [preprint](https://arxiv.org/abs/1710.10683); the same authors, *Moment infinite divisibility of weighted shifts: sequence conditions*, Complex Anal. Oper. Theory **16**, 5 (2022).
11. C. Benhida, G. R. Exner, J. E. Lee and J. Lee, *Subnormality and complete hyperexpansivity of weighted Toeplitz operators*, Banach J. Math. Anal. **19**, 43 (2025), [journal](https://doi.org/10.1007/s43037-025-00422-9), [preprint](https://arxiv.org/abs/2409.12395), proof of Theorem 2.4.
12. A. Athavale and A. Ranjekar, *Bernstein functions, complete hyperexpansivity and subnormality -- I*, Integral Equations Operator Theory **43** (2002), 253--263, [journal](https://doi.org/10.1007/BF01255562), Corollary 3.

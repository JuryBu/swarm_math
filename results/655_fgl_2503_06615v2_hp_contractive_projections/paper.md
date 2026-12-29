# A Hilbert-space restriction for contractive Hardy projections

**Abstract.** Let \(0<p<1\). A complex-linear contractive projection on the classical Hardy space \(H^p\) that fixes the constant one is either the identity or evaluation at zero. This answers the conjecture of Fu, Guo and Li following their Theorem 3.8. The missing implication is boundedness of the images of monomials. Following the one-sided half of Forelli's angular second-order comparison yields a contractive restriction to \(H^2\). Self-adjointness there transfers the boundedness question to the \(H^p\)-norms of the Szegő kernels, which are uniformly bounded for \(p<1\), removing the monomial boundedness hypothesis of Fu–Guo–Li's Theorem 3.8.

## 1. The restriction to the Hilbert space

Write \(m\) for normalized arc length on the unit circle \(\mathbb T\), and \(\mathbb D\) for the open disk. For \(0<s<\infty\), the Hardy space \(H^s\) consists of analytic functions \(f\) with
\[
 \|f\|_s^s=\sup_{0<\rho<1}\int_{\mathbb T}|f(\rho\zeta)|^s\,dm(\zeta)<\infty .
\]
We identify functions with their radial boundary values. We use the standard Hardy-space facts that the boundary integral equals this supremum and analytic polynomials are dense for finite \(s\). The Hilbert inner product on \(H^2\) is linear in the first variable: \(\langle f,h\rangle=\int f\bar h\,dm\).

**Lemma 1.** If \(0<p<1\) and \(T:H^p\to H^p\) is a linear contraction with \(T1=1\), then \(T(H^2)\subseteq H^2\) and \(\|Tf\|_2\le\|f\|_2\) for every \(f\in H^2\). Idempotence is not required.

*Proof.* First take an analytic polynomial \(q\) and put \(g=Tq\). For a fixed \(0<\rho<1\), every real \(s>0\) and every \(\omega\in\mathbb T\), the definition of the Hardy norm and contractivity give
\[
 \int |1+s\omega g(\rho\zeta)|^p\,dm(\zeta)
 \ \le\ \|1+s\omega g\|_p^p
 \ \le\ \int |1+s\omega q(\zeta)|^p\,dm(\zeta).
\]
Put \(b=p/2\). For \(0\le x<1\) the binomial expansion and angular integration give
\[
 \Phi_p(x):=\int |1+x\omega|^p\,dm(\omega)
    =\sum_{k\ge0}\binom{b}{k}^{\!2}x^{2k}
    =1+b^2x^2+O_p(x^4).
\]
Indeed \((1+x\omega)^b\) has its convergent binomial series in this disk; in the square of its modulus, precisely the equal indices survive averaging. Now average the preceding inequality over \(\omega\). Both \(q\) on the circle and \(g(\rho\,\cdot)\) there are bounded, the latter **with \(\rho\) fixed**. Thus for all sufficiently small \(s\) the expansion is uniform on each side. Subtract 1, divide by \(b^2s^2\), and let \(s\downarrow0\). This gives
\[
 \int |g(\rho\zeta)|^2\,dm(\zeta)\ \le\ \int |q(\zeta)|^2\,dm(\zeta).
\]
Taking the supremum in \(\rho\) proves the assertion for polynomials; at no point was \(g\) assumed bounded on the boundary. Finally \(H^2\) embeds contractively into \(H^p\) by the probability-measure norm inequality. If \(q_j\to f\) in \(H^2\), the \(Tq_j\) converge in \(H^2\) by the polynomial estimate and converge to \(Tf\) in \(H^p\) by continuity. The two limits therefore agree. (The underlying second-order angular-averaging comparison with coefficient \(p^2/4\) already appears in the one-sided half of Forelli's proof of [2, Proposition 1, pp. 722–723]; here the fixed interior radius \(\rho<1\) avoids boundary unboundedness of \(Tq\) while directly yielding \(H^2\)-contractivity for contractions fixing \(1\).) ∎

## 2. Monomials, kernels and rigidity

For \(a\in\mathbb D\) set \(K_a(z)=(1-\bar a z)^{-1}\). For fixed \(a\), \(K_a\in H^2\) and \(\langle f,K_a\rangle=f(a)\), by the geometric series and orthonormality of the monomials.

**Lemma 2.** If \(0<p<1\), then
\[
 \sup_{a\in\mathbb D}\|K_a\|_p^p\le (1-p)^{-1}.
\]
For each \(n\ge0\) the Taylor coefficient \(c_n(f)=[z^n]f\) satisfies
\[
 |c_n(f)|\le 2^n3^{1/p}\|f\|_p .
\]

*Proof.* After rotation put \(t\in[-\pi,\pi]\), \(r=|a|\). Since \(1-r\le |1-r e^{it}|\), the triangle inequality gives \(2|1-r e^{it}|\ge |1-e^{it}|\ge 2|t|/\pi\). The integral of \((\pi/|t|)^p\) against \(dt/(2\pi)\) is \(1/(1-p)\). For the coefficient bound, use subharmonicity to majorize \(|f(z)|^p\) by the Poisson integral from a larger circle of radius \(R>|z|\). Its kernel maximum is \((R+|z|)/(R-|z|)\); let \(R\uparrow1\). Thus for \(|z|=1/2\), \(|f(z)|^p\le 3\|f\|_p^p\). Cauchy's formula on that circle gives the claim. ∎

**Theorem.** Let \(0<p<1\). Every contractive projection \(P:H^p\to H^p\) with \(P1=1\) is either \(P f=f(0)1\) for all \(f\), or \(P=I\). In particular, \(P(H^\infty)\subseteq H^\infty\).

*Proof.* Lemma 1 gives a contractive projection \(S=P|_{H^2}\) on \(H^2\). It is orthogonal: if \(u\in\operatorname{ran}S\), \(v\in\ker S\), then \(\|u\|_2\le\|u+t v\|_2\) for every complex \(t\). Expanding the square forces \(\langle u,v\rangle=0\), and \(H^2=\operatorname{ran}S\oplus\ker S\) by idempotence. In particular \(S=S^*\). (For related tangential Hilbert-space orthogonalization of contractive projections via complex-circle perturbations in the Banach/\(C^2\)-plurisubharmonic setting, see also Arhancet [3, Section 4.3, Proposition 4.2]; those regularity hypotheses do not apply directly to quasi-Banach \(H^p\) with \(0<p<1\) or to directions not known a priori to lie in \(L^2\).) For every \(n\ge1\) and \(a\in\mathbb D\), this yields
\[
 (Pz^n)(a)=\langle S z^n,K_a\rangle
 =\langle z^n,S K_a\rangle
 =\overline{c_n(PK_a)}.
\]
Lemmas 1 and 2 are used for different purposes: orthogonality gives the equality, while **the original \(H^p\) contractivity** gives the uniform estimate
\[
 |(Pz^n)(a)|
 \ \le\ 2^n3^{1/p}\|P K_a\|_p
 \ \le\ 2^n\left(\frac{3}{1-p}\right)^{1/p}.
\]
Only a bound for each fixed \(n\) is needed; no uniformity in \(n\) is asserted.

Now apply the conditional rigidity theorem of Fu, Guo and Li [1, Theorem 3.8]: for a contractive projection fixing 1, boundedness of every \(Pz^n\), \(n\ge1\), implies precisely the two alternatives of the theorem. To recall its reasoning, on bounded functions with bounded image, [1, Theorem 1.1] identifies \(P\) with a single conditional expectation. This class now contains all polynomials. Polynomial approximation in \(H^1\) and \(L^1\)-continuity of conditional expectation show that the expectation preserves \(H^1\) and agrees there with \(P\) (limits also agree in \(H^p\)). By Aleksandrov's theorem [1, Theorem 3.1], the conditioning algebra is trivial or generated by an inner function \(\eta\) vanishing at zero. The trivial case gives evaluation at zero. In the other case [1, Theorem 1.2 and Proposition 3.5] imply that \(\eta\) is a finite Blaschke product with \(\|\eta'\|_\infty^{1/p-1}=1\) and degree at most \(\|\eta'\|_\infty\). Hence \(\eta=cz\) with \(|c|=1\), and the expectation is the identity. Density extends either formula to all \(H^p\). Both alternatives fix constants, are contractive (for evaluation use the submean inequality), and preserve bounded functions. ∎

**Why averaging rotations is not a counterexample.** For \(k\ge2\), let \(Q_k\) average the \(k\) rotations through multiples of \(2\pi/k\). The test \(1+z\) does *not* show failure: its \(p\)-moment is strictly larger than 1 (in the series for \(\Phi_p\), keep the first two terms and pass to \(x\uparrow1\)). Instead take \(q(z)=z^k+\varepsilon(z^{k-1}+z^{k+1})\), \(0<\varepsilon<1/2\). Then \(Q_kq=z^k\). On the circle \(|q(e^{it})|=1+2\varepsilon\cos t>0\), nonconstant with mean one. Strict concavity gives \(\|q\|_p^p<1=\|Q_kq\|_p^p\). This witness uses concavity on positive real arguments, not on complex values.

## References

1. X. Fu, K. Guo and D. Li, *Contractive projections, conditional expectations, and idempotent coefficient multipliers on \(H^p\) spaces \((0<p<1)\)*, [arXiv:2503.06615v2](https://arxiv.org/abs/2503.06615v2), 15 September 2025. The conjecture follows Theorem 3.8.
2. F. Forelli, *The isometries of \(H^p\)*, *Canadian Journal of Mathematics* **16** (1964), 721–728, [DOI](https://doi.org/10.4153/CJM-1964-068-3), Section 2, Proposition 1.
3. Cédric Arhancet, *A modular theory of contractive projections on Banach spaces with applications to noncommutative $\mathrm{L}^p$-spaces*, [arXiv:2610.03375v1](https://arxiv.org/abs/2610.03375v1) (2026), Section 4.3, Proposition 4.2.

# Moments do not determine the constant term in the mean real-zero count of a Kac polynomial

## Abstract

For every \(D>0\) there are two symmetric unit-variance coefficient laws with strictly positive real-analytic densities and identical moments of every nonnegative integer order, all absolutely finite whose Kac real-zero constants differ by more than \(D\). The constants are also unbounded above among symmetric compactly supported smooth densities. Records among small coefficient scales produce sign changes near the origin, while a conditional Gaussian estimate bounds the loss near the unit circle. An infinite product of rare dilations then matches every higher moment without erasing the separation. The boundary estimate also supplies a quantitative proof of the corresponding assertion for laws with an atom at zero.

## 1. The constant and the statements

For independent copies \(X_k\) of a centered unit-variance real variable with a finite absolute moment of some order greater than two, set \(P_n(x)=\sum_{k=0}^nX_kx^k\). Write \(C_X\) for the constant in
\[
 {\bf E}N(P_n;\mathbb R)=(2/\pi)\log n+C_X+o(1),
\]
counting multiplicities. Its existence is [LN, Theorem 1.2]. Put \(c_X=C_{X,(0,1]}\); subscript \(g\) denotes the standard Gaussian. A common nonzero deterministic rescaling of the coefficients preserves all zero counts; we sometimes specify laws before normalization. The zero polynomial contributes zero, consistently with [LN, equation (6)]; any convention bounding its contribution by \(O(n)\) gives the same constants here.

**Theorem 1.** The supremum of \(C_X\) over symmetric unit-variance compactly supported \(C^\infty\) densities is infinite.

**Theorem 2.** For every \(D>0\) there are symmetric unit-variance, everywhere positive real-analytic densities with identical moments of every nonnegative integer order, all absolutely finite, whose constants differ by more than \(D\).

In particular the non-universality assertion of [LN, Conjecture 1.1] holds even for smooth laws with no atoms. The full sequence of nonnegative integer moments does not determine the constant on all-moment laws, answering [LN, Question 1.7] in that sense. Neither statement asserts that every non-Gaussian law differs from the Gaussian in its constant, or that moments fail to determine it inside a moment-determinate subclass.

We use two results of [LN]. First, applying [LN, Corollary 1.4] (via [LN, Theorem 1.3], whose small-ball condition (3) holds automatically with comparator equal to the same fixed normalized i.i.d. law and \(c=1\)) and subtracting [LN, equation (5)] for two individual laws gives
\[
 c_X-c_g=\lim_{r\uparrow1}\big({\bf E}N(F;(0,r))-H(r)\big),\qquad
 H(r)=\frac1{2\pi}\log\frac{1+r}{1-r},                         \tag{1}
\]
where \(F(x)=\sum_{k\ge0}X_kx^k\) and \(H\) is the Gaussian infinite-series expectation (also derived below). Second, by [LN, Theorem 1.5], weak convergence of normalized laws gives convergence of \(C_X\) if their masses at zero converge to that of the limit, which is less than one, and their absolute moments of some common order \(2+\varepsilon\) are uniformly bounded.

For the symmetric laws used here, reflection \(x\mapsto-x\) and reversal of the finite coefficient vector give the same expected count in each of the four open intervals cut out by \(-1,0,1\). On the nonzero-polynomial event there is almost surely no root at either unit endpoint: conditionally on the scales the value there has positive Gaussian variance, or the coefficients have densities. The origin contributes only once. Thus \(C_X=4c_X\) for the densities considered here, and \(C_X=4c_X+(1-q)/q\) for the Gaussian diluted by independent Bernoulli retention of probability \(q\). Indeed the first nonzero coefficient has geometric index of mean \((1-q)/q\), and its finite-truncation contribution tends to this mean.

## 2. A quantitative lower bound near one

Let \(G_k\) be independent standard Gaussians, independent of i.i.d. weights \(0\le W_k\le1\) with \(\lambda={\bf E}W_k\ge q>0\). Take \(X_k=\sqrt{W_k}G_k\); its unit-variance normalization is \(\sqrt{W_k/\lambda}\,G_k\) (which satisfies [LN, Theorem 1.3] and [LN, Corollary 1.4] individually for each fixed law, with no uniform \((2+\varepsilon)\)-moment bound claimed across varying \(q\) or outer parameters), and the common nonzero rescaling has no effect on zero counts. Assume \(q\le1/2\), and put \(b=\sqrt{1-q}\).

**Lemma 3.** For \(b<r<1\),
\[
 {\bf E}N(F;(b,r))\ \ge\ H(r)-H(b)-\sqrt{13}.                 \tag{2}
\]

*Proof.* Almost surely infinitely many weights are positive. Condition on such a sequence. The Gaussian series is almost surely analytic on the open unit disk, since \(\sum |G_k|R^k\) has finite mean for \(R<1\). On each compact subinterval of \((0,1)\), its variance is bounded away from zero, so point densities are uniformly bounded. Double zeros there have probability zero: on the event that the supremum of the absolute second derivative is at most \(K\), a double zero would give a mesh value \(O(Kh^2)\) in absolute value on a mesh of size \(h\). The union bound gives \(O(Kh)\); send \(h\) to zero and then \(K\) to infinity. Endpoints are not zeros almost surely.

Form \(v(x)=(\sqrt{W_k}x^k)_{k\ge0}\) in \(\ell^2\). The conditional mean zero density is \(\pi^{-1}\|(v/\|v\|)'(x)\|\). Indeed the probability of opposite signs at two points is the angle between their coefficient vectors divided by \(\pi\), by rotation invariance of the two Gaussian projections onto their span. On nested dyadic meshes the number of sign changes increases to the number of zeros, since the zeros are simple and isolated. By monotone convergence its expectation is the limit of the sums of angles divided by \(\pi\). That limit is the normalized curve's arc length divided by \(\pi\): the curve is \(C^1\) on each such interval by termwise differentiation, and small angles are uniformly asymptotic to their chords. This is the geometric Gaussian formula [EK].

Put \(z=x^2\), \(p_k=(1-z)z^k\), \(m=z/(1-z)\), \(\sigma=\sqrt z/(1-z)\), \(u_k=(k-m)/\sigma\), and \(h_k=(1,u_k)^t\). Define
\[
 T=\sum_k p_k(W_k/\lambda)h_kh_k^t,\qquad {\bf E}T=I_2 .
\]
The squared speed of the normalized curve is \(x^{-2}\) times the variance of \(k\) under probabilities proportional to \(W_k z^k\) (differentiate \(v'_k=kv_k/x\)). That variance is \(\sigma^2\det T/T_{11}^2\). The conditional zero density is consequently
\[
 \frac1{\pi(1-x^2)}\,\frac{\sqrt{\det T}}{T_{11}}.             \tag{3}
\]
For constant weights \(T=I_2\), giving \(H\). If \(e=\|T-I_2\|_{\rm op}\), the ratio is at least \(1-2e\): for \(e<1\) use the eigenvalue interval \([1-e,1+e]\) and \((1-e)/(1+e)\ge1-2e\); for \(e\ge1\) use nonnegativity.

Independence, the Frobenius norm, \(p_k\le1-z\), and \({\rm Var}(W)/\lambda^2\le1/\lambda\) give
\[
 {\bf E}e^2\le {\bf E}\|T-I_2\|_F^2
 \le\frac{1-z}{q}\sum_k p_k(1+u_k^2)^2
 \le 13(1-z)/q\quad(z\ge1/2).
\]
Indeed the centered independent matrix summands are pairwise orthogonal in mean square, and their squared Frobenius norms sum integrably. Under \(p_k\) the standardized fourth moment is \(9+(1-z)^2/z\): differentiate \((1-z)/(1-zt)\) four times at \(t=1\) to obtain factorial moments \(j![z/(1-z)]^j\), then expand the centered fourth power. Thus the sum above is \(12+(1-z)^2/z\le13\). Average (3) by Tonelli and apply Cauchy–Schwarz. The integrated shortfall is bounded by
\[
 \frac{2\sqrt{13}}{\pi\sqrt q}\int_b^1\frac{dx}{\sqrt{1-x^2}}
 =\frac{2\sqrt{13}}{\pi\sqrt q}\arcsin\sqrt q\le\sqrt{13},
\]
using the chord bound for the convex arcsine on \([0,1]\). This proves (2). \(\square\)

Since \((1+b)/(1-b)=(1+b)^2/q\le4/q\), equations (1) and (2), keeping the two disjoint root intervals, give
\[
 c_X\ge c_g+{\bf E}N(F;(0,1/2))-\frac{\log(4/q)}{2\pi}-\sqrt{13}. \tag{4}
\]
There is no joint cutoff limit: (1) is applied to each fixed law.

**Corollary 4 (the atom at zero).** For \(W\) Bernoulli with parameter \(q\), \(c_X\ge c_g-\log(4/q)/(2\pi)-\sqrt{13}\). Both closed half-interval constants are \(c_X+(1-q)/q\), while the full-line constant is \(4c_X+(1-q)/q\). All three tend to \(+\infty\) as \(q\downarrow0\). This proves [LN, Lemma 1.6]. Its Section 8 compares the multiplicity with the logarithm of a cutoff only known to depend on a moment bound. If \(p=1-q\) is the mass at zero and the variance equals one, conditional Jensen gives \({\bf E}|X|^{2+\varepsilon}\ge q^{-\varepsilon/2}\). Thus the comparison does not follow from the stated uniformity alone. Here the loss is explicitly logarithmic.

## 3. An atomless source of extra positive roots

Fix an integer \(m\ge2\), put \(q=1/(4m)\), and for \(L>1\) choose the scale
\[
 S=1\text{ with probability }q,\qquad
 S=\exp(-L^U)\text{ otherwise},\quad U\text{ uniform on }(0,1).
\]
Use independent scales and set \(X_k=S_kG_k\). Since \(W=S^2\) has mean at least \(q\), (4) applies uniformly in \(L\) for this \(m\). Each normalized coefficient law is a positive Gaussian scale mixture with standard deviations bounded above and bounded away from zero for fixed \(L\). All its moments exist.

**Lemma 5.** With \(H_m=\sum_{i=1}^m1/i\),
\[
 \liminf_{L\to\infty}{\bf E}N(F;(0,1/2))
 \ge (1-q)^m(H_m-1)/2\ge 3(H_m-1)/8.                        \tag{5}
\]

*Proof.* Couple all \(L\) using the same Gaussians, Bernoulli choices and uniforms. On the event \(E\) that no scale-one choice occurs in the first \(m\) positions, examine records of strictly decreasing \(U\), including index 0. At a record \(k\), put \(d=L^{U_k}\) and \(x_k=\exp(-2d)\). These points lie in \((0,1/2)\) and increase strictly along the records. The value at \(x_k\) divided by \(e^{-d}x_k^k\) tends almost surely to \(G_k\). Indeed for \(i<k\) the logarithm of the multiplier of \(G_i\) after division is
\[
 -L^{U_i}+(1+2(k-i))d\longrightarrow-\infty
\]
because \(U_i>U_k\). For \(i=k+j\) with \(j\ge1\) its multiplier is at most \(e^{-(2j-1)d}\), regardless of subsequent scales. The sum of these absolute Gaussian contributions tends to zero by domination by the almost surely finite \(\sum_{j\ge1}|G_{k+j}|e^{-j}\). There are finitely many records and the corresponding \(G_k\)'s are nonzero almost surely. Thus eventually the successive record tests give their Gaussian signs. Opposite signs force distinct intermediate roots.

Conditionally on \(E\) the expected number of records is \(H_m\), by exchangeability of the first \(i\) continuous ranks for each \(i\). Given the ranks, the signs are independent and fair. Fatou's lemma along any sequence \(L\to\infty\) gives the first inequality. The second follows from \((1-q)^m\ge1-mq=3/4\). \(\square\)

For each \(m\) choose finite \(L\) so the lower bound in (5) holds up to a loss of one. The resulting one-sided constant is at least
\[
 c_g+\tfrac38(H_m-1)-1-\tfrac1{2\pi}\log(16m)-\sqrt{13},
\]
which tends to infinity since \(3/8>1/(2\pi)\) and \(H_m\ge\log(m+1)\). Reflection and reversal give unbounded full-line constants. Each such mixture has a positive density extending to an entire function: on every complex disk the Gaussian densities with standard deviations bounded below by \(a>0\) have a common bound \((\sqrt{2\pi}a)^{-1}\exp(|z|^2/(2a^2))\). Integration preserves holomorphy by local domination.

For compact support, fix one normalized mixture with density \(f\). Multiply \(f\) by an even smooth cutoff \(\chi(x/R)\), with \(\chi=1\) on \([-1,1]\), zero off \([-2,2]\), and between zero and one. Normalize mass and variance. These symmetric smooth laws converge weakly to the fixed mixture; their third absolute moments stay bounded by dominated convergence and the normalization factors tend to one. All masses at zero vanish. The continuity theorem preserves any prescribed strict lower bound for sufficiently large \(R\). This proves Theorem 1.

## 4. Matching all moments without losing the gap

Euler products with prescribed geometric zeros are classical in the construction of discrete Stieltjes classes; see [OT]. Here the dilation parity is used to couple two prescribed base laws while preserving weak convergence to each. Let \(A,B\) be symmetric unit-variance laws with all moments and no atoms. Choose \(R\ge2\). For finite subsets \(J\) of \(\{2,3,\ldots\}\) set \(w_J=R^{-2\sum_{j\in J}j}\), \(d_J=R^{|J|}\); the empty set contributes \(w=d=1\). Write \(D_d\) for dilation by \(d\), and put
\[
 Z_t=\sum_J w_J d_J^t=\prod_{j\ge2}(1+R^{t-2j})<\infty
\]
for every fixed real \(t\). The identity follows by monotone convergence of finite products and convergence of the geometric tail. Construct two probability measures:
\[
 A_R'=\frac1{Z_0}\left(\sum_{|J|\ {\rm even}}w_JD_{d_J}A+
                         \sum_{|J|\ {\rm odd}}w_JD_{d_J}B\right),
 \quad B_R'=\text{the same expression with } A,B\text{ interchanged}.
\]
Both have variance \(v_R=Z_2/Z_0\). For each nonnegative integer \(k\ge0\), the difference of their \(k\)-th moments equals
\[
 \frac{{\bf E}_A X^k-{\bf E}_B X^k}{Z_0}
 \prod_{j\ge2}(1-R^{k-2j}).                                  \tag{6}
\]
Expansion and passage to the limit are justified by the absolute bound \(Z_k\max({\bf E}_A|X|^k,{\bf E}_B|X|^k)/Z_0\) for each positive mixture. The prefactor is zero for \(k=0,2\) and every odd \(k\). For every even \(k\ge4\) the factor indexed by \(j=k/2\) vanishes. Thus the unit-variance rescalings \(A_R,B_R\) of \(A_R',B_R'\) are exactly isomoment.

As \(R\to\infty\), \(Z_t\to1\) for \(t=0,2,3\): use \(\log Z_t\le R^{t-4}/(1-R^{-2})\). The empty-set mass \(1/Z_0\) tends to one, and \(v_R\to1\), so \(A_R\Rightarrow A\), \(B_R\Rightarrow B\). Their third absolute moments are uniformly bounded by
\[
 v_R^{-3/2}(Z_3/Z_0)\max({\bf E}_A|X|^3,{\bf E}_B|X|^3).
\]
Neither law acquires an atom. By [LN, Theorem 1.5], their constants converge to those of their respective base laws.

Take \(A\) standard Gaussian and \(B\) one of the normalized mixtures of Section 3, with \(C_B>C_A+D+1\). For some finite \(R\), \(C_{B_R}-C_{A_R}>D\). Both are centered Gaussian scale mixtures whose standard deviations are bounded below by a positive constant since \(d_J\ge1\) and \(v_R<\infty\). The same disk bound as in Section 3, which needs no upper variance bound, proves that both densities are entire and strictly positive on the real line. This proves Theorem 2. For a fixed pair their whole convex segment has the same moments; continuity implies that its constants contain the interval between the two endpoint values. The common moment sequence may depend on \(D\).

This failure differs from the elementary absence of higher moments on the original domain. A symmetric density proportional to \((1+|x|)^{-4}\), rescaled to variance one, has finite moment of order \(5/2\) but infinite absolute third moment. In Theorem 2 every nonnegative integer moment is finite and matches identically.

## References

[EK] A. Edelman and E. Kostlan, *How many zeros of a random polynomial are real?*, Bull. Amer. Math. Soc. 32 (1995), 1–37. https://arxiv.org/abs/math/9501224

[LN] P. Lam and O. Nguyen, *On the First Non-Universal Term in Random Polynomial Real Zeros*, arXiv:2509.12170v1 (2025), Conjecture 1.1, Theorems 1.2 and 1.5, Corollary 1.4, Lemma 1.6, Question 1.7, and Section 8. https://arxiv.org/abs/2509.12170v1

[OT] S. Ostrovska and M. Turan, *Stieltjes classes for discrete distributions of logarithmic type*, Filomat 34 (2020), 2533–2540. https://doi.org/10.2298/FIL2008533O

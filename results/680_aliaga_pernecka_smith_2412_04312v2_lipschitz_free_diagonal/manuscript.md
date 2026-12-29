# Diagonal elements on bi-Lipschitz curve fragments

## Abstract

Let \(K\) be a bi-Lipschitz image of a compact subset of the real line of positive Lebesgue measure. We construct a nonzero element of its Lipschitz-free space for which every optimal de Leeuw representation gives zero mass to genuine pairs of distinct points. This answers Question 1 of Aliaga, Pernecká and Smith affirmatively. The construction compensates for the difference between chords and arc length by removing periodic open strips at chosen scales on a compact piece of uniform metric speed. A scalar Lipschitz function calibrates the resulting element but is strictly short on each individual pair. In fact the calibration extends with this property to any ambient metric space.

## 1. Statement

All spaces are real. For a pointed metric space \((M,o)\), let \(\mathrm{Lip}_0(M)\) be the Lipschitz functions \(M\to\mathbb R\) vanishing at \(o\), with their Lipschitz constant as norm. Write \(\delta(x)\) for evaluation at \(x\) and \(\mathcal F(M)\) for the closed linear span of these evaluations in \(\mathrm{Lip}_0(M)^*\). The map \(x\mapsto\delta(x)\) is isometric: the upper bound follows from the definition and the lower bound by testing a normalized distance function. Every bounded functional on \(\mathcal F(M)\) arises from a function in \(\mathrm{Lip}_0(M)\), by evaluating the functional on \(\delta(x)\).

Put \(\widetilde M=\{(x,y)\in M^2:x\ne y\}\), \(m_{xy}=(\delta(x)-\delta(y))/d(x,y)\), and \(\Phi f(x,y)=(f(x)-f(y))/d(x,y)\). An optimal de Leeuw representation of \(m\in\mathcal F(M)\) is a positive Radon measure \(\pi\) on \(\beta\widetilde M\), of mass \(\|m\|\), such that \(\langle f,m\rangle=\int\Phi f\,d\pi\) for all \(f\); here \(\Phi f\) denotes also its continuous extension to the Stone–Čech compactification. In a complete space \(\widetilde M\) is an open subset of the complete metric space \(M\times M\), hence Čech-complete and an absolute \(G_\delta\) set, and therefore Borel in \(\beta\widetilde M\) without any separability assumption (compare [1, §1.2]). An optimal representation concentrated on \(\widetilde M\) is precisely what is required for a convex integral of molecules [1, §4]. A diagonal element is one for which every optimal representation gives zero mass to \(\widetilde M\) [1, §5].

**Theorem.** Suppose a complete metric space \(M\) contains a bi-Lipschitz image of a compact \(E\subset\mathbb R\) with \(|E|>0\). There are \(0\ne m\in\mathcal F(M)\) and \(f\in\mathrm{Lip}_0(M)\) such that
\[
 \|f\|_{\rm Lip}=1,\qquad \langle f,m\rangle=\|m\|,\qquad
 |f(x)-f(y)|<d(x,y)\quad(x\ne y\text{ in }M).
\]
In particular \(m\) is diagonal, not a convex integral of molecules.

This is a statement about the given metric, not the transport of an optimal representation by a linear isomorphism. The isometric real-subset case was established in [2, Theorem 4.1]. Chiclana [3, Theorems 1.1–1.2] already constructed positive-measure sets of arbitrary prescribed low-density decay and used chord-to-arc ratios with the cumulative length integral to build strictly short calibrations on \(C^1\) curves. The argument below adapts this mechanism to an arbitrary positive-measure bi-Lipschitz subfragment (without smoothness), extends the strict calibration to any ambient metric space, and constructs a nonzero attaining diagonal element in \(\mathcal F(M)\). For the role of McShane envelopes in prescribing extremal incremental quotients see [2, §5].

## 2. A calibrated compact piece

**Lemma 1 (metric speed).** If \(V:[a,b]\to X\) is Lipschitz into a metric space, its length on \([u,v]\) is \(\int_u^v h\), where almost everywhere
\[
 h(t)=\lim_{s\to t}\frac{d(V(s),V(t))}{|s-t|}.
\]

*Proof.* Choose \(z_i\) countable dense in the image and put \(h=\sup_i |h_i'|\), where \(h_i(t)=d(V(t),z_i)\); discard the common null exceptional set. The distance between any two image points is the supremum of the absolute differences of their distances from \(z_i\). Absolute continuity therefore gives \(d(V(u),V(v))\le\int_u^v h\). At every common differentiability point which is a Lebesgue point of \(h\), the upper limit of the difference quotient of \(V\) is at most \(h(t)\), and its lower limit is at least \(|h_i'(t)|\) for every \(i\). For the length formula let \(\ell(t)\) be the length up to \(t\), defined by suprema of partition sums. It is Lipschitz and additive on adjacent intervals in the sense of increments. The integral bound gives \(\ell(v)-\ell(u)\le\int_u^v h\); its increments dominate the distance, so \(\ell'\ge h\) almost everywhere. Integration proves the identity. \(\square\)

Let \(\phi:E\to M\) satisfy \(c|s-t|\le d(\phi(s),\phi(t))\le L|s-t|\) with \(c>0\). On \(E\) set \(V(t)=\delta(\phi(t))\); interpolate affinely on each complementary interval of \(J=[\min E,\max E]\), in the Banach space \(\mathcal F(M)\). This is \(L\)-Lipschitz: inside a gap it is immediate; for points not in the same gap use the first and last points of \(E\) between them and add the three bounds. For almost every \(t\in E\) the metric speed exists and \(t\) is a density point. Approaching through \(E\) shows \(h(t)\ge c\). Inside any gap its constant speed is at least \(c\) by the endpoint bound. Hence
\[
 c(v-u)\le\ell(v)-\ell(u)\le L(v-u).
\]
In particular \(E'=\ell(E)\) is compact of positive measure (the inverse is Lipschitz). Define \(W=V\circ\ell^{-1}\) on \([0,S]\), \(S=\ell(\max E)\). It is 1-Lipschitz and the length of every restriction is its parameter length, by invariance of partition sums. Lemma 1 gives it metric speed one almost everywhere. At \(s\in E'\), \(W(s)=\delta(\psi(s))\) with \(\psi=\phi\circ\ell^{-1}\); for \(s,t\in E'\), the norm of the chord is exactly \(d(\psi(s),\psi(t))\).

**Lemma 2 (thinning to strict chord inequalities).** There is a compact \(D\subset E'\), \(|D|>0\), for which every \(s<t\) in \(D\) satisfies
\[
 |D\cap[s,t]|<\|W(t)-W(s)\|.
\]

*Proof.* On the full-measure set of parameters with metric speed one the quantities
\[
 b_k(s)=\sup_{0<|u-s|<1/k}\left(1-\frac{\|W(u)-W(s)\|}{|u-s|}\right)
\]
tend to zero, \(u\in[0,S]\). They are measurable: take the supremum over a countable dense subset, including endpoints, with value zero for an empty supremum. Egorov's theorem and inner regularity give a compact \(H\subset E'\) of positive measure on which convergence is uniform. Let \(p_j=2^{-j-2}\), \(j\ge1\). Choose \(r_j\downarrow0\), with \(r_{j+1}<r_j/2\), so that for \(s\in H\) and \(0<|u-s|\le r_j\),
\[
 \|W(u)-W(s)\|\ge(1-p_j/4)|u-s|.
\]
Take a compact \(H_0\subset H\) of positive measure and diameter at most \(r_1\) by intersecting with one member of a finite closed interval cover.

For each \(j\) remove a periodic open set \(U_j\) of period \(h_j=r_{j+1}/8\), consisting in each period of one open interval of length \(p_j h_j\). Choose its phase so that \(|U_j\cap H_0|\le p_j|H_0|\); indeed the average over a uniform phase is precisely this last quantity, by Tonelli. The compact set \(D=H_0\setminus\bigcup_j U_j\) has measure at least \((1-\sum_jp_j)|H_0|=3|H_0|/4\). If \(r_{j+1}<r=t-s\le r_j\), all but at most \(2h_j\) of \([s,t]\) is covered by whole periods. Thus
\[
 |D\cap[s,t]|\le r-p_j(r-2h_j)
 \le (1-3p_j/4)r < (1-p_j/4)r\le\|W(t)-W(s)\|.
\]
These bands cover all nonzero distances in \(H_0\). No interval in \(E\), or in \(D\), was needed. \(\square\)

The free choice of phase is useful even when \(H_0\) has very small measure. Alternatively, once the uniform-speed piece \(H_0\) and its chord-ratio lower envelope are fixed, one could obtain a suitable thinned set \(D\) by translating a low-density set from [3, Theorem 1.1] to intersect \(H_0\) in positive measure; the periodic phase-averaging construction above keeps the proof self-contained. Merely obtaining distortion \(1+\varepsilon\) on a piece at a single scale would not suffice: the density of \(D\) must tend to one at almost every one of its points.

## 3. Extension and the free-space element

**Lemma 3 (extension of strict chord bounds).** Let \(N\) be a nonempty compact subset of a metric space \(M\). If \(g:N\to\mathbb R\) satisfies \(|g(a)-g(b)|<d(a,b)\) for all distinct \(a,b\), then it has a 1-Lipschitz extension \(G\) to \(M\) with the same strict inequalities on every distinct pair.

*Proof.* Put \(l(x)=\max_{a\in N}(g(a)-d(x,a))\), \(u(x)=\min_{a\in N}(g(a)+d(x,a))\). Both are 1-Lipschitz, \(l\le u\), and both equal \(g\) on \(N\). For \(x\ne y\) we have \(l(x)-u(y)<d(x,y)\): at maximizing \(a\) and minimizing \(b\), use \(g(a)-g(b)<d(a,b)\le d(a,x)+d(x,y)+d(y,b)\) when \(a\ne b\); when \(a=b\) the left side is nonpositive. Interchanging \(x,y\) gives the other inequality. The distance between the closed intervals \([l(x),u(x)]\) and \([l(y),u(y)]\) is therefore less than \(d(x,y)\).

Let \(G_q(x)=\max(l(x),\min(q,u(x)))\), the projection of the constant \(q\) onto the first interval. It is 1-Lipschitz in \(x\) and continuous in \(q\). For the fixed pair \(x,y\), take \(q\) in the common intersection of the two intervals, or between their nearest endpoints if disjoint. Then \(|G_q(x)-G_q(y)|<d(x,y)\), and this still holds throughout an open interval about \(q\). Average \(G_q\) against any probability law on \(\mathbb R\) positive on every open interval, for example masses \(2^{-n}\) at an enumeration of the rationals (\(n\ge1\)). Each value lies in a bounded interval for fixed \(x\). The average extends \(g\) and for each distinct pair the averaged difference has absolute value strictly less than the distance. \(\square\)

*Proof of the theorem.* Set \(A(t)=|D\cap[0,t]|\). On the compact set \(N=\psi(D)\), define \(g(\psi(t))=A(t)\), well defined since \(\psi\) is injective. By Lemma 2 this is strictly short on every chord of \(N\), including all gap-endpoint pairs. Extend it by Lemma 3 to \(G\) on \(M\), and put \(f=G-G(o)\). In particular no pair using a point outside \(N\) can attain the Lipschitz bound either.

Define a bounded linear operator \(T:L^1[0,S]\to\mathcal F(M)\) by sending each interval indicator \(\mathbf1_{(a,b]}\) to \(W(b)-W(a)\). Subdivision gives a well-defined linear map on interval step functions; the triangle inequality and the 1-Lipschitz bound give operator norm at most one. The dense step-function subspace thus determines \(T\) on all of \(L^1\). For any functional \(k\in\mathrm{Lip}_0(M)\),
\[
 \langle k,Tv\rangle=\int_0^S v(t)\,(\langle k,W(t)\rangle)'\,dt.
\]
Indeed the scalar path is Lipschitz, and the formula holds first on interval indicators by absolute continuity, then by continuity on \(L^1\). This argument never takes a Banach-valued derivative of \(W\).

Take \(m=T\mathbf1_D\). The scalar path \(\langle f,W(t)\rangle\) and \(A(t)-G(o)\) agree on \(D\). Their derivatives agree almost everywhere there: at a common differentiability point which is a density point of \(D\), take nonzero increments ending in \(D\). Since \(A'=\mathbf1_D\) almost everywhere, it follows that
\[
 |D|=\langle f,m\rangle\le\|f\|_{\rm Lip}\|m\|\le\|m\|\le|D|.
\]
Thus \(m\ne0\) and all inequalities are equalities. If \(\pi\) is any optimal representation, \(\int(1-\Phi f)\,d\pi=0\), with nonnegative integrand. On every genuine pair the integrand is strictly positive. Therefore \(\pi(\widetilde M)=0\); in particular it cannot be concentrated on \(\widetilde M\). \(\square\)

Combining this theorem with [1, Theorem 4.1] gives the characterization for every complete pointed metric space \(M\): every element of \(\mathcal F(M)\) is a convex integral of molecules if and only if \(M\) is purely 1-unrectifiable. Here we use the characterization by absence of curve fragments recalled in [1, §4] (see [4, Corollary 1.12]). The calibrated function also gives the norm-attaining but not strongly norm-attaining function of [1, Question 2] for every complete \(M\) whose free space \(\mathcal F(M)\) fails the Radon–Nikodým property, by [4, Theorem C] (which for an arbitrary metric space concerns the pure 1-unrectifiability of its completion). Neither conclusion asserts failure of norm density of strongly norm-attaining functions on every such \(M\).

## References

1. R. J. Aliaga, E. Pernecká and R. J. Smith, *A solution to the extreme point problem and other applications of Choquet theory to Lipschitz-free spaces*, Transactions of the American Mathematical Society, electronically published 19 November 2026, [DOI](https://doi.org/10.1090/tran/9778); [preprint, version 2](https://arxiv.org/abs/2412.04312v2). The theorem and question numbers above refer to that version.
2. R. J. Aliaga, E. Pernecká and R. J. Smith, *Convex integrals of molecules in Lipschitz-free spaces*, Journal of Functional Analysis **287** (2024), 110560, [DOI](https://doi.org/10.1016/j.jfa.2024.110560).
3. R. Chiclana, *Cantor sets of low density and Lipschitz functions on \(C^1\) curves*, Journal of Mathematical Analysis and Applications **516** (2022), 126489, [DOI](https://doi.org/10.1016/j.jmaa.2022.126489).
4. R. J. Aliaga, C. Gartland, C. Petitjean and A. Procházka, *Purely 1-unrectifiable metric spaces and locally flat Lipschitz functions*, Transactions of the American Mathematical Society **375** (2022), no. 5, 3529–3567, [DOI](https://doi.org/10.1090/tran/8591).

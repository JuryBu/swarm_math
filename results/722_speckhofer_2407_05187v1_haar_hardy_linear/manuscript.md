# Linear-depth stabilization by staggered dyadic copies

## Abstract

For every Haar system Hardy space, a bounded operator on the Haar levels through depth \(N\) admits a norm-one projectional compression to within a prescribed operator-norm error of a scalar on the levels through depth \(n\), provided \(N\) grows linearly with \(n\). This gives an affirmative answer to Question 4.3 of Speckhofer [1]. Whereas Speckhofer established linear-depth bounds under unconditionality and discussed endpoint spaces ([1, Proposition 4.1 and Remark 4.2]), the present bound holds uniformly across all conditional and unconditional Haar system Hardy spaces with a constant independent of the space. Building on Speckhofer's linear-depth near-diagonalization and faithful-retraction machinery, we introduce a single faithful Haar system whose starting frequency is staggered across equal dyadic cells to realize a moving average of the level symbols. A total-variation bound via summation by parts, rather than unconditionality, controls the norm of the compressed multiplier.

## 1. Setting and statement

All spaces are real. Write \(\mathcal D_k\) for the dyadic intervals of length \(2^{-k}\) in \([0,1)\), and \(h_I=\mathbf1_{I^+}-\mathbf1_{I^-}\) for the unnormalized Haar function. Write \(\langle f,g\rangle=\int_0^1fg\). The full dyadic step space includes the constant function. A Haar system space \(X\) is its completion under a norm invariant under equidistribution of absolute values and normalized by \(\|\mathbf1\|_X=1\). The spaces \(Y=X_0(\mathbf r)\) considered here are the completions of the *mean-zero* Haar span for the norm
\[
 \Big\|\sum_I a_I h_I\Big\|_Y
 =\Big\|\,s\longmapsto\int_0^1\Big|\sum_I r_I(u)a_Ih_I(s)\Big|\,du\Big\|_X .
\]
The family \(\mathbf r\) consists either of independent Rademacher functions or of the same Rademacher function at every index. Put \(Y_n=\operatorname{span}\{h_I:I\in\mathcal D_k,\ 0\le k\le n\}\). We use the word depth for \(n\), not for the vector-space dimension \(2^{n+1}-1\).

Speckhofer [1, Proposition 4.1] obtained a quadratic depth bound \(N \asymp n^2\) for general Haar system Hardy spaces and a linear bound \(N \ge C(\Gamma,\delta,\eta,K)n\) when the Haar system is \(K\)-unconditional (see also [1, Remark 4.2] for endpoint spaces), asking in Question 4.3 whether a linear depth threshold \(N \ge C(\Gamma,\delta,\eta,Y)n\) holds for every Haar system Hardy space \(Y\).

**Theorem.** Fix \(\Gamma,\delta,\eta>0\), set \(t=\eta\delta\), and let \(n\ge1\). Choose \(L=2^g\) to be the least power of two at least \(\max(1,2\Gamma n/t)\), and set
\[
 m=g+L-1+n .
\]
A sufficient ambient depth is
\[
 N\ \ge\ 21(m+1)+\max\{0,\lfloor4\log_2(\Gamma/t)\rfloor\}.
 \tag{1}
\]
For each operator \(T:Y_N\to Y_N\) of norm at most \(\Gamma\), there are contractions \(B:Y_n\to Y_N\), \(A:Y_N\to Y_n\) and a scalar \(c\) such that
\[
 AB=I_{Y_n},\qquad |c|\le\|T\|,\qquad \|ATB-cI_{Y_n}\|\le 3t .
\]
If \(\langle h_I,Th_I\rangle\ge\delta|I|\) for every original Haar interval through depth \(N\), then \(c\ge(1-\eta)\delta\).

In particular (1) is implied by \(N\ge C(\Gamma,\delta,\eta)n\) with a constant independent of \(Y\). Indeed \(g\le L\), \(L\le2\max(1,2\Gamma n/t)\), and \(n\ge1\). For \(n=0\), no growth condition is required: use the original root Haar function and its normalized coefficient functional to compress \(T\) exactly. Their norms have product one, by [1, Proposition 2.4(iii)].

## 2. A faithful realization of a moving average

A finite faithful Haar system assigns a block \(\hat h_I=\sum_{K\in\mathcal B_I}\theta_Kh_K\) to each target interval. The supporting intervals within a block are disjoint; different blocks share no Haar index. The root covers the unit interval; the two children cover the two sign sets of their parent exactly. Unlike a system *with specified frequencies*, faithfulness does not require all members of a block to have the same length [1, Definition 2.5].

**Lemma.** Let \(L=2^g\), \(m=g+L-1+n\), and let \(M:Y_m\to Y_m\) be the multiplier with symbol \(a_k\) on level \(k\). There is a single faithful system with associated contractions \(A_1,B_1\) and \(A_1B_1=I_{Y_n}\) for which \(A_1MB_1\) is a level multiplier with symbols
\[
 b_i=\frac1L\sum_{j=0}^{L-1}a_{g+j+i},\qquad 0\le i\le n .
 \tag{2}
\]

*Proof.* Enumerate the level-\(g\) cells as \(Q_0,\ldots,Q_{L-1}\). In \(Q_j\), take **all** \(2^j\) of its level-\((g+j)\) subintervals \(R\), not just one of them. These seed intervals \(R\) (for \(0\le j\le L-1\)) partition \([0,1)\), with each cell \(Q_j\) contributing total seed mass \(\sum_{R\subseteq Q_j}|R|=2^j\cdot 2^{-(g+j)}=1/L\). Let \(\phi_R\) be the increasing affine bijection from \([0,1)\) onto \(R\). For a target interval \(I\in\mathcal D_i\) put
\[
 \mathcal B_I=\{\phi_R(I):R\text{ a seed interval}\},
 \qquad \hat h_I=\sum_{K\in\mathcal B_I}h_K .
\]
Each image is a dyadic interval, of depth \(g+j+i\) when \(R\subseteq Q_j\). Within each seed \(R\), \(\phi_R\) reproduces an exact dyadic tree, and images from different seeds are spatially disjoint; hence all faithfulness conditions hold (including full root coverage, disjoint indices across distinct blocks, and exact child sign-set equalities), with maximum index depth \(g+(L-1)+n=m\).

Proposition 2.6 of [1] applies to every finite faithful Haar system, with no common-frequency restriction. It gives \(B_1h_I=\hat h_I\) and \(A_1y=\sum_I |I|^{-1}\langle\hat h_I,y\rangle h_I\), both of norm one, with \(A_1B_1=I_{Y_n}\). (Explicitly, defining \(\pi(s)=\phi_R^{-1}(s)\) on each seed \(R\), the measure-preserving map \(\pi\) satisfies \(|\pi^{-1}E|=|E|\), so \(B_1\) preserves the randomized-modulus distribution on \(Y_n\) under either sign law, while \(A_1\) is controlled by the seed-weighted rearrangement-invariant average \(Ug(x)=\sum_R |R|\,g(\phi_Rx)\) together with conditional expectation and Jensen's inequality.) Haar orthogonality and disjointness of **indices** across blocks eliminate all off-diagonal entries of \(A_1MB_1\). Its \(I\)-th coefficient equals \(\sum_{K\in\mathcal B_I}|K|a_{\operatorname{depth}(K)}/|I|\). The mass from \(Q_j\) in this sum before division by \(|I|\) is \(|I|\sum_{R\subseteq Q_j}|R|=|I|/L\), where the sum is over its seeds. This gives (2). \(\square\)

Let \(S_i\) be the projection onto the first \(i+1\) Haar levels in \(Y_n\), and put \(S_{-1}=0\). By monotonicity of the Haar basis [1, Proposition 2.4(i)], \(\|S_i\|\le1\). For the multiplier \(M_b\) in (2), subtract the **last** symbol. Summation by parts gives
\[
 M_b-b_nI=\sum_{i=0}^{n-1}(b_i-b_{i+1})S_i,\qquad
 b_{i+1}-b_i=L^{-1}(a_{g+L+i}-a_{g+i}).
\]
Thus if \(|a_k|\le G\) then \(\|M_b-b_nI\|\le 2Gn/L\). This requires no variation bound on the original sequence. In particular, alternating or irregular original symbols cause no accumulation beyond the two endpoints of each moving window.

## 3. From a general operator to the scalar

By Proposition 3.2 of the journal version of [1] (Proposition 3.1 of `arXiv:2407.05187v1`) at target depth \(m\), condition (1) gives a Haar multiplier \(D\) on \(Y_m\) and maps \(A_0,B_0\) with \(A_0B_0=I_{Y_m}\), \(\|A_0\|\|B_0\|\le1\), and \(\|D-A_0TB_0\|\le t\). Its symbols satisfy \(|d_K|\le\|T\|\) and \(|d_K-d_{K'}|\le 8^{-m}t\) on each common level. In the positive-diagonal case every \(d_K\ge(1-\eta)\delta\). The maps may be taken to be contractions (as in the faithful construction of [1], or by reciprocal rescaling).

Take \(a_k=d_{[0,2^{-k})}\) and define \(M\) from this level sequence. On each individual level the Haar functions form a 1-unconditional family in \(Y\), since their supports are disjoint and the norm there agrees with that in \(X\). The single-level projection is a contraction [1, Proposition 2.4(iv),(v)]. Applying these facts separately on \(m+1\) levels gives
\[
  \|D-M\|\le(m+1)8^{-m}t\le t.
\]
Apply the lemma and let \(c=b_n\). It is a convex average of original representatives, so \(|c|\le\|T\|\) and the asserted positive lower bound is preserved. Since \(L\ge2\Gamma n/t\), the preceding total-variation estimate gives \(\|A_1MB_1-cI\|\le t\). Now \(A=A_1A_0,\ B=B_0B_1\) are contractions with \(AB=I_{Y_n}\), and the three errors add to at most \(3t\). This proves the theorem.

**Factorization consequence.** Given \(\varepsilon>0\), take \(\eta=\varepsilon/(6(1+\varepsilon))\) as in [1, Theorem 1.2]. With positive diagonal, \(ATB\) differs from \(cI\) by at most \(3\eta\delta\) and \(c\ge(1-\eta)\delta\). It is invertible with inverse norm at most \(1/((1-4\eta)\delta)\le(1+\varepsilon)/\delta\). Absorb the inverse into \(A\). For arbitrary \(T\), apply the theorem with \(\delta=1\). At least one of \(|c|\), \(|1-c|\) is at least \(1/2\); since \(A(I-T)B=I-ATB\), the corresponding compression is invertible with inverse norm at most \(1/(1/2-3\eta)=2(1+\varepsilon)\). These are exactly the two factorizations in [1, Theorem 1.2]. No improvement is asserted here for the distinct reduction from a large diagonal of unrestricted sign in [1, Section 5].

## Reference

[1] T. Speckhofer, *Dimension dependence of factorization problems: Haar system Hardy spaces*, Studia Math. **281** (2025), no. 2, 171–198. DOI: 10.4064/sm240706-24-11. Preprint: arXiv:2407.05187v1. (Note: the near-diagonalization result appears as Proposition 3.2 in the journal edition and Proposition 3.1 in arXiv v1.)

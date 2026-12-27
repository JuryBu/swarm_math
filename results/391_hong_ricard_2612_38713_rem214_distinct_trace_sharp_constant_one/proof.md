# A sharp distinct-index trace inequality in every integer degree

**Abstract.** Let \(f_1,\ldots,f_n\geq0\) belong to \(L_r(\mathcal M,\tau)\) for a semifinite von Neumann algebra \((\mathcal M,\tau)\) with a normal semifinite faithful trace and an integer \(r\geq2\). The absolute value of the sum of the traces of their ordered, repetition-free products of length \(r\) is at most \(\tau((\sum_i f_i)^r)\). The constant \(1\) is optimal in each degree, even for scalars. This gives a complete two-sided answer in arbitrary semifinite tracial algebras to the constant-one question in Hong–Ricard, arXiv:2612.38713v1, Section 2.4, Remark 2.14. The proof reduces to simple cycles of a positive block Gram operator affiliated with an amplified algebra. For spectral projections at possibly different thresholds, a random diagonal sign and a product of reflections turn the cycle sum into the leading coefficient of a bounded univariate polynomial. Anchoring the trace at a smallest-trace projection makes the sharp bound survive integration across spectral layers without dimensional loss. In degree three the exact signed range, in the sense of infimum and supremum, is \([-1/8,1]\), with the lower endpoint attained by an integer tetrahedral frame. Three fixed \(2\times2\) integer positive semidefinite matrices, padded by labeled identities, give negative examples in every degree \(r\geq3\).

## 1. Statement and normalization

Write \(S=\sum_{i=1}^n f_i\), \(T_r=\tau(S^r)\), and
\[
D_r=\sum_{i_1,\ldots,i_r\ {\rm pairwise\ distinct}}\tau(f_{i_1}\cdots f_{i_r}).
\]
The sum is over **ordered** labels; equal operators with distinct labels are allowed. Reversing the order conjugates the trace, so \(D_r\) is real. If \(n<r\), the sum is empty and \(D_r=0\). All trace words lie in \(L_1(\mathcal M,\tau)\) by the noncommutative Hölder inequality. We work with an arbitrary normal semifinite faithful trace \(\tau\); no matricial approximation property of \(\mathcal M\) is assumed.

**Theorem 1.** For every integer \(r\ge2\) and every finite family \(f_1,\ldots,f_n\in L_r^+(\mathcal M,\tau)\),
\[
 -(1-2/r)\,T_r\ \le D_r\ \le T_r,\qquad |D_r|\le T_r.
\]
In particular \(C_r=\sup_{T_r>0}|D_r|/T_r=1\) for every integer \(r\ge2\). For \(r=3\) the exact signed interval, in the sense of infimum and supremum over all nonzero finite families, is \([-1/8,1]\).

The target question is Hong–Ricard, [arXiv:2612.38713v1](https://arxiv.org/abs/2612.38713v1), Section 2.4, Theorem 2.13, equation (21), and Remark 2.14 (labels `thm:01`, `01`, and `rem:01` in the v1 source). The quantity is the signed sum of traces of ordered distinct-index words—not an alternating-sign sum and not a sum of absolute values. In the partition notation of Section 2.1 of that paper, \(D_r=\Phi(\dot0)\) and \(T_r=\Psi(\dot0)\). Their proof estimates the non-singleton terms via Möbius inversion, free Khintchine inequalities, and square-function interpolation, yielding an \(O(r)^r\) constant (explicitly \(1+2^r r!e^{1/2}\), with the intermediate sum already giving \(73\) at \(r=3\) and \(625\) at \(r=4\)). Remark 2.14 asks whether there is an easier proof and whether the constant can be taken to be \(1\); it does not assert nonnegativity or address nonintegral word lengths, and Theorem 1 does not concern the signed Fourier multipliers in the final section of that paper.

## 2. A bounded leading coefficient

Let \((\mathcal N,\sigma)\) be a semifinite tracial von Neumann algebra, and let \(E_1,\ldots,E_n\) be mutually orthogonal projections in \(\mathcal N\) summing to \(1\). For arbitrary finite-trace projections \(P_1,\ldots,P_r\in\mathcal N\), define
\[
 K(P_1,\ldots,P_r)=
 \sum_{i_1,\ldots,i_r\ {\rm pairwise\ distinct}}\sigma(P_1 E_{i_1}P_2 E_{i_2}\cdots P_r E_{i_r}).
\]
This expression is cyclically invariant in its slots, though for general non-commuting projections it need not be real.

**Lemma 2 (anchored coefficient).** \(|K(P_1,\ldots,P_r)|\le m=\min_j\sigma(P_j)\). When the projections \(P_1,\ldots,P_r\) form a chain under operator inclusion (in any cyclic order), \(\operatorname{Re}K(P_1,\ldots,P_r)\ge-(1-2/r)m\).

**Proof.** Cyclically rotate the slots so that \(P_1\) achieves the minimum trace \(m=\min_j\sigma(P_j)\). For \(x\in[-1,1]\), let \(\varepsilon_1,\ldots,\varepsilon_n\in\{\pm1\}\) be independent Rademacher signs with common mean \(\mathbb E_x[\varepsilon_i]=x\), and put \(Z=\sum_{i=1}^n\varepsilon_i E_i\). Then \(Z^*=Z\) and \(Z^2=\sum_{i=1}^n E_i=1\). Set \(R_j=2P_j-1\) for \(2\le j\le r\), and define
\[
 F(x)=\mathbb E_x\,\sigma(P_1 Z R_2 Z R_3\cdots Z R_r Z).
\]
There are \(r\) factors of \(Z\); for \(r=2\) the product is \(P_1 Z R_2 Z\). Each \(R_j\) and each realization of \(Z\) is a self-adjoint unitary, so \(P_1 U\in L_1(\mathcal N,\sigma)\) with \(|\sigma(P_1 U)|\le\|P_1\|_1\|U\|_\infty=\sigma(P_1)=m\). Averaging over the finite sample space gives \(|F(x)|\le m\) for all \(x\in[-1,1]\), with no dependence on the ambient dimension or on \(\sigma(1)\) (which may be infinite).

In any monomial of the signs \(\varepsilon_i\), expectation produces \(x^a\), where \(a\) is the number of labels appearing with odd multiplicity. Hence \(F\) is a complex polynomial of degree at most \(r\). Expand each \(R_j=2P_j-1\). Whenever the scalar \(-1\) is chosen in any slot \(j\ge2\), the two adjacent copies of the *same* realization of \(Z\) satisfy \(Z(-1)Z=-1\), eliminating two factors of \(Z\) and leaving a polynomial of degree at most \(r-2\). In the remaining term \((2P_2)\cdots(2P_r)\) there are \(r\) factors of \(Z\), and its expectation has degree \(r\) precisely on words where all \(r\) labels \(i_1,\ldots,i_r\) are pairwise distinct. Consequently,
\[
 [x^r]F(x)=2^{r-1}K(P_1,\ldots,P_r).
\]

For completeness, let \(x_k=\cos(k\pi/r)\) for \(0\le k\le r\), with weights \(w_0=w_r=1/(2r)\) and \(w_k=1/r\) for \(0<k<r\). Every complex polynomial \(p\) of degree at most \(r\) satisfies
\[
 2^{1-r}[x^r]p=\sum_{k=0}^r w_k(-1)^k p(x_k).
\]
Indeed, by complex linearity it suffices to test the Chebyshev basis \(T_j(\cos\theta)=\cos(j\theta)\), \(0\le j\le r\). By even symmetry, the right-hand side is the average of \((-1)^k\cos(jk\pi/r)\) over \(0\le k<2r\); writing the cosine as a sum of two exponentials gives frequencies \(r\pm j\), whose geometric sums vanish for \(0\le j<r\) and average to \(1\) for \(j=r\). The recurrence \(T_{j+1}=2xT_j-T_{j-1}\) gives \([x^r]T_r=2^{r-1}\). Since \(w_k>0\) and \(\sum_{k=0}^r w_k=1\), the triangle inequality gives \(|K|\le m\).

When \(P_1,\ldots,P_r\) form a chain under inclusion, choose the anchor \(P_1\) to be a minimal projection in the chain (ties are harmless). Then \(P_1\le P_j\) for every \(2\le j\le r\), so \(R_j P_1=P_1 R_j=P_1\); that is, every \(R_j\) acts as the identity on \(\mathrm{ran}(P_1)\). At the deterministic endpoints \(x=\pm1\) we have \(Z=\pm1\), so \(F(1)=m\) and \(F(-1)=(-1)^r m\). In the leading-coefficient formula, the two endpoints \(k=0\) and \(k=r\) together contribute \(w_0 m + w_r(-1)^r(-1)^r m = m/r\), while the real part of the interior sum is at least \(-(1-1/r)m\). Adding the two yields \(\operatorname{Re}K\ge-(1-2/r)m\). \(\square\)

## 3. Returning from projections to the trace inequality

Define \(K(G,\ldots,G)\) by the same cyclic sum for any \(G\in L_r^+(\mathcal N,\sigma)\). First suppose \(G=\sum_\ell a_\ell P_\ell\) with \(a_\ell>0\) and nested finite-trace projections \(P_\ell\). Every positive simple spectral operator of finite-trace support admits this representation by taking successive differences of its ordered positive spectral values and their upper level projections. Multilinearity and Lemma 2 apply slot by slot. The bound integrates *without loss* because, for every tuple of levels, the projections form a chain and
\[
 \min_{1\le j\le r}\sigma(P_{\ell_j})=\sigma(P_{\ell_1}\cdots P_{\ell_r}).
\]
Summing these minima with coefficients \(a_{\ell_1}\cdots a_{\ell_r}\) recovers \(\sigma(G^r)\) exactly. Hence \(|K(G,\ldots,G)|\le\sigma(G^r)\) and \(\operatorname{Re}K(G,\ldots,G)\ge-(1-2/r)\sigma(G^r)\) for every positive simple spectral operator of finite-trace support.

For an arbitrary \(G\in L_r^+(\mathcal N,\sigma)\), approximate \(G\) in \(L_r\) by its own positive spectral step functions: for \(h>1\), restrict \(G\) to the spectral window \([1/h,h]\) and refine partitions of that interval. By Markov's inequality, \(\sigma(\mathbf 1_{[1/h,\infty)}(G))\le h^r\sigma(G^r)<\infty\), so each upper level projection has finite trace. The discarded tails tend to \(0\) in \(L_r\) as \(h\to\infty\) by integrability of \(G^r\). Telescoping each word and applying noncommutative Hölder passes to the limit, because the insertions \(E_i\) have operator norm at most \(1\) and the number of words is finite. This step takes place entirely within \(\mathcal N\), without assuming matricial approximability.

Now embed the column \(X=\sum_{i=1}^n e_{i0}\otimes f_i^{1/2}\) in the rectangular corner of the amplified semifinite von Neumann algebra \(\mathcal N = M_{n+1}(\mathcal M)\) equipped with the unnormalized trace \(\sigma=\operatorname{Tr}_{n+1}\otimes\tau\). Since \(f_i^{1/2}\in L_{2r}(\mathcal M,\tau)\) for each \(i\), \(X\) is a \(\sigma\)-measurable operator affiliated with \(M_{n+1}(\mathcal M)\) belonging to \(L_{2r}(\mathcal N,\sigma)\) (for unbounded \(f_i\), neither \(X\) nor \(XX^*\) need lie in the bounded algebra \(M_{n+1}(\mathcal M)\)). We have \(X^*X=e_{00}\otimes S\), so polar decomposition \(X=u|X|\) shows that the Gram operator \(G=XX^*=u|X|^2 u^*\) is affiliated with \(M_{n+1}(\mathcal M)\), belongs to \(L_r^+(\mathcal N,\sigma)\), and satisfies \(G^r=u|X|^{2r}u^*\) and \(\sigma(G^r)=\tau(S^r)\). Letting \(E_i=e_{ii}\otimes 1_{\mathcal M}\) (\(1\le i\le n\)) and \(E_0=e_{00}\otimes 1_{\mathcal M}\), we have mutually orthogonal projections summing to \(1_{\mathcal N}\) and \(X^* E_i X = e_{00}\otimes f_i\) for \(1\le i\le n\). Cyclicity of \(\sigma\) on Hölder-conjugate products (splitting \(X\in L_{2r}\) against the remaining product in \(L_{2r/(2r-1)}\); equivalently, first truncating each \(f_i^{1/2}\) to bounded finite-trace support, taking the finite union of supports, and passing to the limit by Hölder) yields
\[
 \sigma(G E_{i_1}\cdots G E_{i_r})=\tau(f_{i_1}\cdots f_{i_r})
\]
for every tuple \((i_1,\ldots,i_r)\in\{1,\ldots,n\}^r\), while any word containing \(E_0\) vanishes because \(E_0 X=0\). Hence \(D_r=K(G,\ldots,G)\) (the sum over distinct indices in \(\{0,1,\ldots,n\}\) equals the sum over \(\{1,\ldots,n\}\)), proving the inequalities of Theorem 1.

To verify optimality of \(C_r=1\), take \(n\ge r\) scalar entries all equal to \(1\); then \(D_r/T_r=(n)_r/n^r=\prod_{j=0}^{r-1}(1-j/n)\to1\) as \(n\to\infty\) for each fixed integer \(r\ge2\). Thus the optimal uniform absolute constant is \(C_r=1\) in every integer degree \(r\ge2\), with no growth in \(r\).

## 4. Cubic signed extrema and negativity criterion

For \(r=3\) abbreviate \(T=\tau(S^3)\), \(A=\sum_i\tau(f_i^3)\), and \(B=\sum_i\tau(f_i^2 S)\). Cyclicity and inclusion-exclusion on the three possible equalities of positions give \(D_3=T-3B+2A\). Also \(B-A=\sum_{i\ne j}\tau(f_i f_j f_i)\ge0\) by cyclicity and positivity. Thus \(T-D_3=A+3(B-A)\ge A>0\) whenever the family is nonzero, so the upper endpoint \(1\) is a supremum rather than a maximum for finite nonzero families.

The key exact sum-of-squares identity is
\[
 8D_3+T=\sum_{i=1}^n\big\|(4f_i-3S)f_i^{1/2}\big\|_2^2=:\Delta.
\]
Indeed \(4f_i-3S\in L_3\) and \(f_i^{1/2}\in L_6\), so \((4f_i-3S)f_i^{1/2}\in L_2\) by Hölder, and expanding under the trace gives \(16A-24B+9T\) on both sides. For any nonzero family this gives:

* \(D_3<0\) if and only if \(\Delta<T\), and \(D_3=0\) if and only if \(\Delta=T\). This criterion uses only the individual operators and their sum \(S\), without enumerating triples.
* \(D_3/T=-1/8\) if and only if \((4f_i-3S)f_i^{1/2}=0\) for every \(i\); more generally, \(D_3/T + 1/8 = \Delta/(8T)\).
* For matrices, equality holds if and only if \(f_i=(3/4)S p_i\) for every \(i\), where \(p_i=\operatorname{supp}(f_i)\) reduces \(S\). Indeed \((4f_i-3S)p_i=0\) forces \(S\) to preserve \(\mathrm{ran}(p_i)\), hence to reduce it by self-adjointness, with \(4f_i=3S p_i\); summing on \(\operatorname{supp}(S)\) gives \(\sum_i p_i=(4/3)I_{\operatorname{supp}(S)}\), and conversely these relations imply \(\Delta=0\).

Take the four tetrahedral vectors \(v_1=(1,1,1)^\top\), \(v_2=(1,-1,-1)^\top\), \(v_3=(-1,1,-1)^\top\), \(v_4=(-1,-1,1)^\top\), and let \(f_i=v_i v_i^\top\in M_3(\mathbb Z)\). Then \(\sum_{i=1}^4 f_i=4I_3\), \(f_i^2=3f_i\), and \(\Delta=0\). Each of the \(24\) ordered distinct triples has trace \((-1)^3=-1\), giving \(D_3=-24\), \(T=3\cdot 4^3=192\), and \(D_3/T=-1/8\). Hence the exact cubic signed range (infimum and supremum) is \([-1/8,1]\), strictly sharper than the general degree-\(r\) lower bound \(-(1-2/3)=-1/3\). Commutativity rules out negativity, while noncommutativity alone does not force it, as the criterion \(\Delta<T\) quantifies.

## 5. Explicit sign failure in every degree \(r\ge3\)

For any integer \(r\ge3\), take \(r\) labeled \(2\times2\) integer PSD matrices: \(aa^\top,bb^\top,cc^\top\) together with \(r-3\) labeled copies of \(I_2\), where \(a=(1,0)^\top\), \(b=(1,2)^\top\), \(c=(1,-2)^\top\). The cyclic inner products around the triangle are \(a^\top b=1\), \(b^\top c=-3\), \(c^\top a=1\). In every permutation of the \(r\) labels, dropping the \(r-3\) identity factors leaves the three rank-one factors in cyclic order with product trace \(1\cdot(-3)\cdot1=-3\). Summing over all \(r!\) permutations gives
\[
 D_r=-3r!,\qquad T_r=r^r+(r+5)^r,
\]
since \(S=aa^\top+bb^\top+cc^\top+(r-3)I_2=\operatorname{diag}(r,r+5)\). In particular, \(D_3/T_3=-18/539\) for three \(2\times2\) integer matrices. These families are explicit sign witnesses (not claimed minimizers for \(r\ge4\)). By continuity and clearing denominators, for each fixed \(r\ge3\) a sufficiently small rational scalar perturbation yields strictly positive definite integer matrices with \(D_r<0\).

## 6. Related work, attribution, and scope

* **Target paper**: G. Hong and É. Ricard, *A noncommutative Ionescu-Wainger multiplier theorem*, [arXiv:2612.38713v1](https://arxiv.org/abs/2612.38713v1), Section 2.4, Theorem 2.13, equation (21), and Remark 2.14.
* **Prior one-sided finite-dimensional statement**: T. Ahle ([Math.SE post 5056729, rev. 1, 2025-04-16](https://math.stackexchange.com/posts/5056729/revisions)) stated the one-sided finite-matrix upper trace bound \(\operatorname{Tr}(\sum_{\rm distinct} A_{i_1}\cdots A_{i_k})\le\operatorname{Tr}((\sum_i A_i)^k)\) for PSD matrices and remarked that an induction proof should exist (without exhibiting a proof, and with the index map direction printed reversed); that note does not treat the lower bound \(-D_r\), the exact cubic lower endpoint \(-1/8\), or arbitrary semifinite von Neumann algebras.
* **Normalized operator-mean and Chebyshev-extraction literature**: B. Recht and C. Ré (COLT 2012) formulated the normalized noncommutative AM-GM conjecture comparing without- and with-replacement operator means; Z. Lai and L.-H. Lim (ICML 2020) disproved the general conjecture at degree \(5\) and established low-degree operator cases; C. De Sa (NeurIPS 2020) provided explicit operator counterexamples; A. Israel, F. Krahmer, and R. Ward ([arXiv:1411.0333](https://arxiv.org/abs/1411.0333)) studied three-factor sums of operator norms rather than traces. R. Zhong (*Frontiers in Applied Mathematics* **2** (2026), 25–48, [doi:10.3934/fam.2026008](https://doi.org/10.3934/fam.2026008); [arXiv:2610.04874](https://arxiv.org/abs/2610.04874)) proved two-sided normalized Loewner/spectral-norm bounds under the summand threshold \(n\ge 2\lceil r/2\rceil^2\) using Boolean coefficient extraction and Chebyshev nodes (and its November 2026 formalization record also retains endpoints to sharpen normalized lower bounds). **Accordingly, neither Boolean reflection / Chebyshev extraction of distinct words, nor endpoint retention, nor identity padding is claimed as new here.** Padding a spectral-norm bound can yield an operator norm of \(\|S\|_\infty^r\), but passing directly to the trace introduces the ambient dimension \(d\) (or fails when \(\tau(1)=\infty\)) and does not produce \(\tau(S^r)\). The distinguishing ingredient of Sections 2–3 is anchoring each reflection word at a minimum-trace spectral projection so that summing the per-layer trace minima over nested spectral thresholds reproduces \(\tau(S^r)\) exactly in any semifinite tracial algebra, with no summand threshold and no dimensional loss.
* **Scope**: Theorem 1 resolves the integer-degree constant-one question in Hong–Ricard Remark 2.14 in full semifinite generality. Beyond \(r=2\) (where \(D_2\ge0\)) and \(r=3\) (where \(-1/8\) is sharp), we make no optimality claim for the signed lower constant \(-(1-2/r)\), nor any claim concerning nonintegral powers, fixed-\(n\) optimal constants, other interpolation estimates in Section 2 of Hong–Ricard, or global priority. The mathematical proofs above—not the finite computational companion—establish the universal statements.

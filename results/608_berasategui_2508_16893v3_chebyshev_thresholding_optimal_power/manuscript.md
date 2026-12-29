# Ordered cuts and the optimal power for Chebyshev thresholding

**Abstract.** For a Schauder basis of a real or complex \(p\)-Banach space, \(0<p\le1\), both the quasi-greedy and the squeeze-symmetry parameters through order \(m\) are bounded linearly by the Chebyshev–Lebesgue constant of exact order \(m\). The proof cuts the original witness instead of comparing it to a remote auxiliary vector twice. For Markushevich bases in Banach spaces the answer changes: we construct a single normalized system on which no power below two works, even with two adjacent Chebyshev constants. Both parameters separately witness the failure. For nonlocally convex Markushevich bases the stronger negative conclusion is already due to Berná.

## 1. Statement and conventions

Write \(f_i=e_i^*(f)\), \(P_Af=\sum_{i\in A}f_i e_i\), \(E_A=\mathrm{span}\{e_i:i\in A\}\), and \(1_{\epsilon,A}=\sum_{i\in A}\epsilon_i e_i\) for unimodular signs. The system and its biorthogonal functionals are bounded and the system has dense span. A set is greedy for \(f\) if its smallest coefficient modulus dominates all moduli outside it. Write
\[
 \sigma_m(f)=\inf_{|B|\le m}\mathrm{dist}(f,E_B),\qquad
 \mathrm{dist}(f,E_A)\le L_m^{ch}\sigma_m(f)\quad(A\ \text{greedy},\ |A|=m).
\]
Parameters denote least constants. In this paper Markushevich means fundamental and point-separating, as in [5]; all systems used below satisfy that condition (in particular, a vector of finite support is exactly its corresponding finite sum). The finite-dimensional distance is attained: restrict to bounded competitors using the \(p\)-triangle inequality, then use compactness and continuity. Testing all ties gives the same constant as the natural-order rule in [1]: increase the moduli on the prescribed greedy set by arbitrarily small amounts and pass to the limit. Distances to a fixed set, raised to power \(p\), change by at most \(\|f-h\|^p\); the same holds for \(\sigma_m^p\). The zero-threshold case has zero residual. In the infinite systems here \(L_m^{ch}\ge1\): a vector on \(m+1\) nonzero coordinates has positive best error, by the coordinate functionals.

The parameters \(g_m,\lambda_m\) are defined by
\[
 \|P_Bf\|\le g_m\|f\|,\qquad
 \min_{i\in B}|f_i|\ \|1_{\epsilon,A}\|\le\lambda_m\|f\|
\]
for every greedy \(B\) with \(1\le|B|\le m\); in the second inequality \(A\) ranges over **all** sets of size \(|B|\), without disjointness.

**Theorem.** In Question 1.14 of Berasategui, Berná, Chu and García [1], put \(J_m=\max(L_m^{ch},L_{m+1}^{ch})\).

1. Every Schauder basis in a \(p\)-Banach space satisfies \(\max(g_m,\lambda_m)\le C(p,K)L_m^{ch}\), where \(K=\sup_n\|P_{[1,n]}\|\).
2. There is a Banach space with a normalized Markushevich basis and normalized coordinate functionals such that, for every \(0\le s<2\),
   \(\limsup_{m\to\infty}\min(g_m,\lambda_m)/J_m^s=\infty\).
   Combined with the published quadratic upper bound [1, preceding Question 1.14; 2], this gives the optimal **power**. We do not assert a positive limsup at exponent two for this fixed system.
3. For general Markushevich bases of \(p\)-Banach spaces with any fixed \(0<p<1\), even an arbitrary fixed power of \(J_m\) need not bound \(g_m\), by Berná [5, Theorem 1.1(1),(4)]. This is prior work.

Theorem 1.12 of [1] bounds the Chebyshev parameter in the opposite direction. In the Banach Schauder case our first conclusion yields an equivalence. We do not improve that theorem's exponent \(1+1/p\) for \(p<1\).

## 2. One Chebyshev test per side

Let \(H=2^{1/p}K\). Every finite interval projection has norm at most \(H\), by subtraction of two partial sums. Suppose \(u,v\) are supported in \([1,n]\), \(D\subset[1,n]\) is greedy for \(u\) of size \(b\le m\), \(|\mathrm{supp}(v)|\le b\), and an interval \(I\subset[1,n]\) misses \(D\). Then
\[
                       \|P_Iu\|\le H L_m^{ch}\|u-v\|.                 \tag{1}
\]
Indeed put \(m-b\) equal, strictly larger coefficients on new indices beyond \(n\). Add the very same padding to \(v\). The projection onto \(I\) annihilates the entire padded greedy subspace, whereas the padded competitor has unchanged error. This proves (1) at exact order \(m\), without assuming monotonicity of \(L_m^{ch}\).

**Greedy projections.** Take \(f\) supported in \([1,n]\) and \(B\subset[1,n]\), with \(B\) greedy and \(|B|=2b>0\). Cut \([1,n]=I\sqcup J\) into consecutive intervals each containing \(b\) points of \(B\). Write \(T=f-P_Bf\). In (1) take
\[
 u=P_I T+P_Jf,\quad D=B\cap J,\quad v=-P_{B\cap I}f.
\]
The set \(D\) is greedy since all retained coefficients on the opposite side come from outside \(B\). The identity \(u-v=f\) eliminates the second comparison factor. Thus \(\|P_I T\|\le HL_m^{ch}\|f\|\), and the same holds on \(J\) by interchanging the intervals. Taking \(p\)-powers gives
\(\|P_Bf\|^p\le(1+2H^p(L_m^{ch})^p)\|f\|^p\).
For odd cardinality, remove a smallest-modulus member of \(B\). The rest remains greedy, and the discarded singleton projection has norm at most \(H\). The empty even case costs zero. Therefore \(g_m\le(1+3H^p)^{1/p}L_m^{ch}\).

**Squeeze symmetry.** Let \(|A|=|B|=k\le m\), \(t=\min_{i\in B}|f_i|>0\). Sweep a prefix of \([1,n]\), counting memberships in \(A\) and \(B\) separately. If some prefix has tally \(k\), cut there into left and right intervals \(I,J\). If the tally jumps over \(k\), it goes from \(k-1\) to \(k+1\) at a common point \(i_0\); omit that point and take the intervals strictly to its left and right. In both cases
\[
 |A\cap I|=|B\cap J|,\qquad |A\cap J|=|B\cap I|.
\]
Use (1) with \(u=t1_{\epsilon,A\cap I}+P_Jf,\ D=B\cap J,\ v=t1_{\epsilon,A\cap I}\). Again \(D\) is greedy, possibly tied, and \(\|u-v\|\le H\|f\|\). An empty signed vector costs nothing. Interchange \(I,J\) for the opposite side. At a common pivot \(t\|e_{i_0}\|\le\|P_{\{i_0\}}f\|\le H\|f\|\). Taking \(p\)-powers gives \(\lambda_m\le(2H^{2p}+H^p)^{1/p}L_m^{ch}\).

For general \(f\), apply the finite-support conclusions to \(P_{[1,n]}f\) with \(n\) beyond \(A\cup B\). The fixed greedy set remains greedy under truncation, and partial sums converge. No duality or local convexity was used.

**The linear power cannot be lowered uniformly even for a fixed Schauder basis.** Interleave the canonical bases of \(c_0\oplus_\infty\ell_p\). This basis is suppression-unconditional with constant one. Taking a vector of \(m\) ones in \(c_0\) and testing a sign vector in \(\ell_p\) gives \(\lambda_m\ge m^{1/p}\). Conversely \(L_M^{ch}\le(1+M)^{1/p}\): for a greedy support \(A\) and competitor \(y\) on \(B\) of the same size, let \(z=f-y\). The raw residual off \(A\cup B\) is a suppression of \(z\). If \(B\setminus A\ne\varnothing\), the entries on it have modulus at most \(\min_{i\in A}|f_i|\le\|z\|\) since \(A\setminus B\ne\varnothing\). Sum \(p\)-powers, then minimize over competitors. Thus no power smaller than one of \(J_m\) suffices for this Schauder basis. For \(p<1\) the \(\ell_p\) summand is genuinely nonlocally convex.

## 3. One lacunary Markushevich system

Partition \(\mathbb N\) into successive intervals \(H_k\). Recursively set \(d_k=1+\sum_{j<k}|H_j|,\ R_k=2(2d_k)^k,\ |H_k|=N_k=R_k^2\). Write \(S>H_j\) for a set lying strictly after \(H_j\). Complete \(c_{00}\) in the norm
\[
 \|x\|=\max\{\|x\|_\infty,\sup_j Q_j(x),\sup_j D_j(x)\},\qquad
 Q_j(x)=d_j^{-1}|\sum_{i\in H_j}x_i|,\quad
 D_j(x)=d_j^{-1}\sup_{\substack{S>H_j\\ |S|\le R_j}}\sum_{i\in S}|x_i|.       \tag{2}
\]
The tests are seminorms and the coordinate tests separate \(c_{00}\). Unit vectors and coordinate functionals all have norm one. The canonical vectors are fundamental and their functionals are total in the completion: (2) is a supremum of moduli of finite-coordinate linear forms (use phases for the last tests). The evaluation into \(\ell_\infty\) on these forms extends isometrically to the completion. A vector with all coordinates zero consequently maps to zero. This proves (2) on the completion and weak-star density of the coordinate span in its dual (its preannihilator is zero). Thus this is a Markushevich basis over either scalar field.

Fix \(k\) and abbreviate \(H=H_k,d=d_k,R=R_k,N=R^2\). Let \(v\) have entries \(+1\) on the first half of \(H\), \(-1\) on its second half, zero elsewhere. The active sum vanishes. Earlier tail tests cost at most \(d\), since \(R_j/d_j\le R_j\le d\) for \(j<k\); all other non-coordinate tests vanish. Thus \(\|v\|\le d\). Its positive half is greedy and the projection there has \(Q_k=N/(2d)\). The entire block is greedy of order \(N\), and the all-positive sign vector on it costs \(N/d\). Hence
\[
                    g_N\ge N/(2d^2),\qquad \lambda_N\ge N/d^2.       \tag{3}
\]
The half-block prefix also shows directly that the partial-sum projections are unbounded.

We prove at both exact orders
\[
                         L_M^{ch}\le7dR,\qquad M=N,N+1.             \tag{4}
\]
Let \(A\) be greedy of order \(M\) for \(f\), and \(y\) a competitor on \(B\), enlarging \(B\) with zero coefficients to size \(M\). Set \(z=f-y\) and normalize to \(\|z\|=1\). If \(z=0\) the greedy error is zero. If \(A=B\) use \(z\) itself. Otherwise \(r=|A\setminus B|=|B\setminus A|>0\) and \(t=\min_{i\in A}|f_i|\le1\), since \(f_i=z_i\) on \(A\setminus B\).

Construct a residual \(w\) equal to \(f\) off \(A\), so \(f-w\in E_A\). Off \(H\), start from \(z\) and change only \(B\setminus A\) to \(f_i\). Thus all entries off \(H\) have modulus at most one, and changes from \(z\) cost at most two per entry. Put \(h=|A\cap H|\).

* If \(r\le 2R+d\), use the same starting rule on \(H\). Then \(\|w|_H\|_\infty\le1\) and \(Q_k(w)\le1+2r/d\le3+4R/d\le7R\).
* If \(r>2R+d\) and \(h\ge R\), leave \(f\) on \(H\setminus A\), put \(S=\sum_{H\setminus A}f_i\), and use residual coefficient \(-S/h\) at each index of \(A\cap H\). Then \(Q_k(w)=0\), while the new coefficients have modulus at most \(Nt/h\le R\).
* If \(r>2R+d\) and \(h<R\), more than \(R\) points of \(A\setminus B\) lie after \(H\), since there are only \(d-1\) earlier indices. On these points \(|z_i|=|f_i|\ge t\), so \(D_k(z)\ge Rt/d\) and \(t\le d/R\). Use zero on \(A\cap H\) and retain \(f\) on the rest of \(H\). Then \(Q_k(w)\le Nt/d\le R\).

These modifications are finite. In every case \(\|w\|_\infty\le R\). For \(j<k\), all entries of \(H_j\) are off \(H\), so \(Q_j(w)\le |H_j|/d_j\le d\) and \(D_j(w)\le R_jR/d_j\le dR\). The active tail costs at most \(R/d\). For \(j>k\) neither test sees \(H\), and its increase over the value on \(z\) is at most \(2M/d_j\le2\), since \(d_j\ge N+1\). Thus (4) holds for every input, competitor and tie.

At \(N_k\) our quotient is at least \(R_k^{2-s}/(2\cdot7^s d_k^{2+s})\), which tends to infinity for each \(s<2\). This proves the second assertion.

**One-scale calibration.** Retain just one block \(H=[1,R^2]\), with \(d=1\), and its two tests in (2), for any even \(R\ge2\). The same proof gives \(J_{R^2}\le7R,\ g_{R^2}\ge R^2/2,\ \lambda_{R^2}=R^2\) (the matching upper bound follows from normalization). Also \(L_{R^2}^{ch}\ge R\): add to \(v\) a vector on \(R^2\) later coordinates with equal coefficient \(0<a<1\). Greedy selection takes \(H\). Every greedy residual costs at least \(aR\) by the tail test; deleting the later coordinates instead leaves \(v\) of norm one. Let \(a\uparrow1\). This works even with only \(2R^2+1\) coordinates. The Schauder constants of these one-scale systems are not uniformly bounded; the infinite construction is needed to refute an inequality with a constant allowed to depend on the basis.

## Sources and boundaries

1. M. Berasategui, P. M. Berná, H. V. Chu and A. García, *Lebesgue-type estimates for greedy algorithms in quasi-Banach spaces*, [arXiv:2508.16893v3](https://arxiv.org/abs/2508.16893v3), [journal DOI](https://doi.org/10.1007/s13163-026-00587-3). Their Theorem 1.20 concerns the **almost-greedy** parameter; their lacunary localized seminorms for separating symmetry parameters are an important precedent for (2).
2. M. Berasategui and S. Lassalle, *Weak weight-semi-greedy Markushevich bases*, [arXiv:2111.00693v9](https://arxiv.org/abs/2111.00693v9), Propositions 6.5 and 6.11.
3. F. Albiac, J. L. Ansorena and P. M. Berná, *New parameters and Lebesgue-type estimates in greedy approximation*, Forum Math. Sigma 10 (2022), e113, [DOI](https://doi.org/10.1017/fms.2022.102). Source of the squeeze-symmetry framework.
4. S. J. Dilworth, N. J. Kalton and D. Kutzarova, *On the existence of almost greedy bases in Banach spaces*, Studia Math. 159 (2003), 67–101. The semi-greedy algorithm and the qualitative finite-cotype result are distinct from a pointwise comparison.
5. P. M. Berná, *A semi-greedy Markushevich basis which is not quasi-greedy*, [arXiv:2610.05052v1](https://arxiv.org/abs/2610.05052v1), Theorem 1.1 and Proposition 5.3. Bounded \(L_m^{ch}\) and unbounded \(g_m\) rule out every power on this nonlocally convex example. No ordering of that system is Schauder.
6. P. M. Berná, Ó. Blasco, G. Garrigós, E. Hernández and T. Oikhberg, *Lebesgue inequalities for Chebyshev thresholding greedy algorithms*, [arXiv:1811.04268](https://arxiv.org/abs/1811.04268), Remark 3.5 and Theorem 5.2. Ordered comparisons of signed indicators and a median cut for super-democracy already occur there. The tests in Section 2 use the entire opposite part of the input and, for \(g_m\), a negative coordinate competitor; the claim is not that ordered cuts themselves are new.
